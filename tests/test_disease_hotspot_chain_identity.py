"""Bind an archive selection to the same chain in preview and in the saved condition spec."""

import pytest
import yaml

from rfproteina.disease import cli
from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_preview import HotspotPreview
from rfproteina.disease.structures import StructureOption, structure_selector


@pytest.fixture
def collision_cif(tmp_path, monkeypatch):
    # B comes first and is longer. A is an author ID on B, a label ID on A,
    # and entity 1 contains two copies. Each choice is distinguishable.
    chains = [("B", "2", "A", range(41, 47)), ("A", "1", "X", range(3, 5)), ("C", "1", "Y", range(3, 5))]
    fields = ("group_PDB", "id", "label_atom_id", "label_comp_id", "label_asym_id", "label_entity_id", "label_seq_id",
              "auth_asym_id", "pdbx_PDB_model_num", "Cartn_x", "Cartn_y", "Cartn_z")
    lines = ["data_9XYZ", "_entry.id 9XYZ", "loop_", "_entity.id", "_entity.type", "1 polymer", "2 polymer", "#",
             "loop_", "_entity_poly.entity_id", "_entity_poly.type", "1 polypeptide(L)", "2 polypeptide(L)", "#",
             "loop_", *(f"_atom_site.{name}" for name in fields)]
    serial = 0
    for label, entity, author, numbers in chains:
        for number in numbers:
            for atom in ("N", "CA", "C", "O"):
                serial += 1
                lines.append(f"ATOM {serial} {atom} ALA {label} {entity} {number} {author} 1 {serial} 0 0")
    path = tmp_path / "fixture.cif"
    path.write_text("\n".join([*lines, "#", ""]), encoding="utf-8")
    monkeypatch.setattr(sources, "lookup_publications", lambda *args, **kwargs: sources.PublicationLookup())
    return path


def _card(path, option):
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    return preview.snapshot()[structure_selector(option)]


def _archive(chain):
    return StructureOption("protein", "target", "9XYZ", chain, "Synthetic deposit", False, "rcsb")


@pytest.mark.parametrize(("requested", "chain", "span"), [
    ("A", "A", "A3-4"),  # Exact archive label wins over B's author ID.
    ("Y", "C", "C3-4"),  # Older rows may supply an unambiguous author ID.
    ("2", "B", "B41-46"),  # A single-chain entity still addresses its only copy.
])
def test_archive_selection_resolves_same_chain_in_preview_and_job(collision_cif, requested, chain, span):
    path = collision_cif
    option = _archive(requested)
    card = _card(path, option)
    assert card.chain == chain
    assert cli._write_jobs([path], [option], path.parent, binder_kind="protein", cards={card.selector: card}) == [option]
    spec = yaml.safe_load(path.with_suffix(".yaml").read_text())["binder"]
    assert spec["contig"].endswith(f"/0, {span}")
    assert spec["conditions"]["C_SEQ"][True] == [{"select": f"sel('{chain}')"}]


@pytest.mark.parametrize("upload", [False, True], ids=["multi-copy-entity", "ambiguous-upload-default"])
def test_ambiguous_chain_selection_does_not_acquire_a_site(collision_cif, upload):
    path = collision_cif
    if upload:
        option, _ = cli._uploaded_target(path)
    else:
        option = _archive("1")
    card = _card(path, option)
    assert card.chain is None and card.recommendation["choice_id"] is None
    assert "ambiguous" in card.explanation.lower()
    assert not any(evidence.choice_id for evidence in card.evidence)
    with pytest.raises(ValueError, match="ambiguous" if upload else "1YCR"):
        cli._write_jobs([path], [option], path.parent, binder_kind="protein", hotspots=((3, "CA"),))
    assert not path.with_suffix(".job.json").exists()


@pytest.mark.parametrize("unobserved", [False, True], ids=["partial-backbone", "declared-without-coordinates"])
def test_unusable_deposited_label_cannot_borrow_a_different_chains_backbone(collision_cif, unobserved):
    path = collision_cif
    if unobserved:
        rows = [line for line in path.read_text().splitlines() if " ALA A 1 " not in line]
        rows += ["loop_", "_struct_asym.id", "_struct_asym.entity_id", "A 1", "B 2", "C 1", "#"]
    else:
        rows = [line for line in path.read_text().splitlines() if " O ALA A 1 " not in line]
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    option = _archive("A")
    card = _card(path, option)
    assert card.chain is None and card.recommendation["choice_id"] is None
    # The colliding chain B really has this residue. Conditioning it would
    # silently substitute author A for the deposited chain the user selected.
    with pytest.raises(ValueError):
        cli._write_jobs([path], [option], path.parent, binder_kind="protein", hotspots=((41, "CA"),))
    assert not path.with_suffix(".job.json").exists()
    cli._write_jobs([path], [option], path.parent, binder_kind="protein", cards={card.selector: card})
    assert not path.with_suffix(".yaml").exists()
