"""Check what each downloaded structure exposes before and after a public lookup."""

import gzip
from pathlib import Path

import pytest

from rfproteina.disease import hotspot_preview
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import HotspotPreview
from rfproteina.disease.structures import StructureOption, structure_selector
from tests.helpers.hotspot_archive import archive_cif


def test_pending_public_cards_show_file_citations_and_merge_matching_papers(tmp_path, monkeypatch):
    fixtures = Path(__file__).parent / "fixtures" / "hotspot_preview"
    target = StructureOption("protein", "P04637", "1YCR", "B", "Human p53", False, "rcsb")
    ligand = StructureOption("ligand", "", "9XYZ", "L", "Ligand", False, "rcsb")
    target_path = tmp_path / "1YCR.cif"
    target_path.write_bytes(gzip.decompress((fixtures / "1YCR.cif.gz").read_bytes()))
    ligand_path = tmp_path / "9XYZ.cif"
    ligand_path.write_text(
        "data_9XYZ\n_entry.id 9XYZ\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O\n"
        "_citation.id primary\n_citation.title 'File reference'\n_citation.pdbx_database_id_DOI 10.5555/file-only\n",
        encoding="utf-8",
    )
    preview = HotspotPreview([target, ligand], [target_path, ligand_path], "protein")
    pending = {}
    (paper,) = sources._articles((fixtures / "pubmed.xml").read_bytes(), {"8875929"}, inspect_text=True)

    def lookup(entry, *, inspect_text, selected_chains=(), reference_pmids=(), deposited_primary=None):
        # Capture the actual publicly visible card before this lookup has returned.
        option = target if entry == target.entry_id else ligand
        pending[entry] = preview.snapshot()[structure_selector(option)]
        if entry == target.entry_id:
            assert inspect_text
            assert deposited_primary is not None and deposited_primary.pmid == paper.pmid
            assert deposited_primary.sha256 == pending[entry].sha256
            return sources.PublicationLookup(primary=paper.citation, publications=(paper,))
        assert entry == ligand.entry_id and not inspect_text
        assert deposited_primary is None
        return sources.PublicationLookup(problems=("RCSB entry or primary citation unavailable",))

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    preview.run()
    cards = preview.snapshot()
    before = pending[target.entry_id]
    after = cards[structure_selector(target)]
    (early,) = [item for item in before.evidence if item.citation and item.citation.url == paper.citation.url]
    (final,) = [item for item in after.evidence if item.citation and item.citation.url == paper.citation.url]
    assert early.source == "Cited in this file" and early.choice_id is None
    assert final.source == "Supported by a study" and final.choice_id
    assert (before.selector, before.sha256, before.chain) == (after.selector, after.sha256, after.chain)

    before = pending[ligand.entry_id]
    after = cards[structure_selector(ligand)]
    assert before.chain is None and after.status == "Search incomplete"
    (reference,) = before.evidence
    assert reference.source == "Cited in this file" and reference.citation.url == "https://doi.org/10.5555/file-only"
    assert after.evidence == (reference,) and reference.choice_id is None
    assert before.primary_reference == after.primary_reference == reference.citation
    assert reference.citation.locator == "mmCIF primary citation"


@pytest.mark.parametrize(("rows", "expected_pmid"), [
    ("other First 101\nPrImArY Second 202", "202"),
    ("other First 101\nprimary ? 101", "101"),
    ("? First 101\n. Second 202", None),
    ("primary First 101\nPRIMARY Second 202", None),
    ("primary First 101\nPRIMARY Second 101", None),
    ("primary First 101\nprimary Unknown ?", None),
    ("other First 101\nprimary Unknown ?", None),
])
def test_only_an_unambiguous_primary_row_recommends_a_paper_on_an_upload(tmp_path, monkeypatch, rows, expected_pmid):
    path = tmp_path / "local.cif"
    path.write_text(
        "data_local\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O\nloop_\n"
        "_citation.id\n_citation.title\n_citation.pdbx_database_id_PubMed\n" + rows + "\n",
        encoding="utf-8",
    )
    option = StructureOption("ligand", "", "local", "L", "Uploaded ligand", False, "upload")
    monkeypatch.setattr(sources, "lookup_publications", lambda *args, **kwargs: pytest.fail("expected local review"))
    preview = HotspotPreview([option], [path], "ligand")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    citations = [item.citation for item in card.evidence]
    assert citations and len(citations) == len({citation.url for citation in citations})
    assert all(item.patch is None and item.choice_id is None for item in card.evidence)
    primary = [citation for citation in citations if citation.locator == "mmCIF primary citation"]
    if expected_pmid:
        assert primary == [card.primary_reference]
        assert card.primary_reference.url == f"https://pubmed.ncbi.nlm.nih.gov/{expected_pmid}/"
        assert card.primary_reference.title == ("First" if expected_pmid == "101" else "Second")
    else:
        assert primary == [] and card.primary_reference is None


def test_malformed_or_incomplete_citation_tables_do_not_block_other_downloads(tmp_path, monkeypatch):
    options = [
        StructureOption("ligand", "", name, "L", name, False, "upload") for name in ("broken", "no-row-id", "good")
    ]
    paths = [tmp_path / (option.entry_id + ".cif") for option in options]
    prefix = (
        "data_local\n_atom_site.group_PDB HETATM\n_atom_site.label_atom_id O\nloop_\n"
        "_citation.id\n_citation.pdbx_database_id_PubMed\n"
    )
    paths[0].write_text(prefix + "primary 12345\nextra\n#\n", encoding="utf-8")
    paths[1].write_text(prefix.replace("_citation.id\n", "") + "12345\n#\n", encoding="utf-8")
    paths[2].write_text(prefix + "primary 67890\n#\n", encoding="utf-8")
    monkeypatch.setattr(sources, "lookup_publications", lambda *args, **kwargs: pytest.fail("expected local review"))
    preview = HotspotPreview(options, paths, "ligand")
    preview.run()
    cards = preview.snapshot()
    broken, no_id, good = (cards[structure_selector(option)] for option in options)
    assert broken.primary_reference is None and not broken.evidence
    assert no_id.primary_reference is None
    assert [item.citation.locator for item in no_id.evidence] == ["mmCIF citation table"]
    assert good.primary_reference.url == "https://pubmed.ncbi.nlm.nih.gov/67890/"


def test_batch_completes_each_card_after_parser_provider_and_chain_failures(tmp_path, monkeypatch, caplog):
    fixtures = Path(__file__).parent / "fixtures" / "hotspot_preview"
    options = [
        StructureOption("protein", "", entry, chain, entry, False, "rcsb")
        for entry, chain in (("6YZC", "A"), ("7GY4", "A"), ("1YCR", "A"), ("1YCR", "B"))
    ]
    paths = []
    for option in options:
        path = tmp_path / f"{option.entry_id}_{option.chain}.cif"
        raw = (gzip.decompress((fixtures / "1YCR.cif.gz").read_bytes()) if option.entry_id == "1YCR"
               else archive_cif(option.entry_id))
        path.write_bytes(raw)
        paths.append(path)
    papers = sources._articles((fixtures / "pubmed.xml").read_bytes(), {"8875929", "20226197"}, inspect_text=True)
    inspect_input, finish = hotspot_preview._local, hotspot_preview._finish
    detail = "private diagnostic from the provider"
    lookups = []

    def inspect_one(card, option, *args, **kwargs):
        if option.entry_id == "6YZC":
            raise TypeError(detail)
        return inspect_input(card, option, *args, **kwargs)

    def lookup(entry, **kwargs):
        lookups.append(entry)
        if entry == "7GY4":
            raise RuntimeError(detail)
        return sources.PublicationLookup(publications=tuple(papers))

    def finish_one(local, lookup, binder_kind):
        if local.card.chain == "A":
            raise IndexError(detail)
        return finish(local, lookup, binder_kind)

    monkeypatch.setattr(hotspot_preview, "_local", inspect_one)
    monkeypatch.setattr(sources, "lookup_publications", lookup)
    monkeypatch.setattr(hotspot_preview, "_finish", finish_one)
    monkeypatch.setattr(hotspot_preview.log(), "propagate", True)
    preview = HotspotPreview(options, paths, "protein")
    preview.run()
    assert sorted(lookups) == ["1YCR", "7GY4"]
    failed_input, failed_lookup, failed_chain, good = [preview.snapshot()[structure_selector(o)] for o in options]
    for card, stage in ((failed_input, "input annotations"), (failed_lookup, "public evidence lookup"),
                        (failed_chain, "this chain")):
        assert card.recommendation["state"] == "incomplete" and stage in card.explanation
        assert detail not in str(card.record()) and not any(item.choice_id for item in card.evidence)
    assert failed_lookup.primary_reference and failed_chain.primary_reference
    assert good.recommendation["state"] == "recommended" and good.recommendation["choice_id"]
    assert all(name in caplog.text for name in ("TypeError", "RuntimeError", "IndexError"))
    assert detail not in caplog.text


@pytest.mark.parametrize("interrupt", ["change_file", "stop"])
def test_late_lookup_failure_respects_changed_file_or_stopped_preview(tmp_path, monkeypatch, interrupt):
    path = tmp_path / "7GY4.cif"
    path.write_bytes(archive_cif("7GY4"))
    option = StructureOption("protein", "", "7GY4", "A", "7GY4", False, "rcsb")
    preview = HotspotPreview([option], [path], "protein")
    selector = structure_selector(option)
    pending = []

    def fail_late(*args, **kwargs):
        pending.append(preview.snapshot()[selector])
        if interrupt == "stop":
            preview.stop()
        else:
            path.write_bytes(path.read_bytes() + b"\n# edited\n")
        raise OSError("The public lookup failed")

    monkeypatch.setattr(sources, "lookup_publications", fail_late)
    preview.run()
    card = preview.snapshot()[selector]
    if interrupt == "stop":
        assert card is pending[0]
    else:
        assert card.status == "Input changed or is unavailable" and card.sha256 is None
        assert not card.evidence and card.primary_reference is None
