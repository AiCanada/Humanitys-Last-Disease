"""Apply the same coordinate prerequisite to every structure selected for a protein binder."""

import gzip
from pathlib import Path

import pytest

from rfproteina.disease import hotspot_sources as sources
from rfproteina.disease.hotspot_partners import (
    CoordinatePartners,
    assembly_context,
    coordinate_partners,
    deposited_assemblies,
)
from rfproteina.disease.hotspot_preview import HotspotPreview, read_cif
from rfproteina.disease.structures import StructureOption, structure_selector
from rfproteina.disease.ui import _render_hotspot_evidence


def _coordinates(extra: str = "", *, target: str = "A", entry: str = "9XYZ") -> str:
    return (
        f"data_example\n_entry.id {entry}\nloop_\n_entity.id\n_entity.type\n"
        "1 polymer\n2 water\n3 polymer\n4 polymer\n5 non-polymer\n#\n"
        "loop_\n_entity_poly.entity_id\n_entity_poly.type\n"
        "1 polypeptide(L)\n3 polydeoxyribonucleotide\n4 other\n#\n"
        "loop_\n_atom_site.group_PDB\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n"
        "_atom_site.auth_asym_id\n_atom_site.label_seq_id\n_atom_site.label_atom_id\n"
        "_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        + "".join(f"ATOM {target} 1 {target} 1 {atom} 1 0 0 0\n" for atom in ("N", "CA", "C", "O"))
        + extra + "\n#\n"
    )


@pytest.mark.parametrize(("extra", "state", "others"), [
    ("HETATM W 2 W . O 1 0 0 0\nATOM D 3 D 1 P 1 1 1 1", "absent", ()),
    ("ATOM B 1 B 1 CA 2 1 1 1", "absent", ()),
    ("ATOM B 1 B 1 CA 1 1 1 1\nATOM C 1 C 1 CA 2 1 1 1", "present", ("B",)),
    ("ATOM B 4 B 1 CA 1 1 1 1", "unknown", ()),
    ("ATOM B 1 B 1 CA 1 1 ? 1", "unknown", ()),
    ("ATOM B 1 B 1 CA 1 1 ? 1\nATOM B 1 B 1 N 1 1 1 1", "present", ("B",)),
    ("ATOM B 1 B 1 CA 1 1 1 1\nHETATM B 5 B . O 1 2 2 2", "unknown", ()),
])
def test_chain_count_requires_typed_chains_in_the_same_coordinate_model(extra, state, others):
    check = coordinate_partners(read_cif(_coordinates(extra)), "A")
    assert check.state == state
    assert check.protein_chains == others


@pytest.mark.parametrize("problems", [(), ("PubMed search unavailable",)])
def test_single_chain_public_download_keeps_its_decision_across_literature_outcomes(tmp_path, monkeypatch, problems):
    option = StructureOption("protein", "", "9XYZ", "A", "Monomer fixture", False, "rcsb")
    path = tmp_path / "monomer.cif"
    path.write_text(_coordinates(), encoding="utf-8")
    paper = sources.Citation("Deposition paper", "https://pubmed.ncbi.nlm.nih.gov/123/")
    calls = []

    def lookup(entry, *, inspect_text, selected_chains=(), reference_pmids=(), deposited_primary=None):
        calls.append(entry)
        return sources.PublicationLookup(primary=paper, publications=(sources.Publication("123", paper),),
                                         problems=problems)

    monkeypatch.setattr(sources, "lookup_publications", lookup)
    preview = HotspotPreview([option], [path], "protein")
    preview.run()
    card = preview.snapshot()[structure_selector(option)]
    assert calls == ["9XYZ"]
    assert card.record()["coordinate_partner_check"] == {"state": "absent", "co_modelled_protein_chains": []}
    assert card.recommendation == {"state": "none", "choice_id": None, "reason": card.explanation}
    assert card.status == "No protein partner in coordinates"
    html = _render_hotspot_evidence(card, manual=False)
    assert "No second protein chain" in html and card.record()["literature_problems"] == list(problems)
    assert ("Literature search incomplete" in html) == bool(problems)
    assert card.reading_recommendations[0].citation.url == paper.url


def test_reviewed_reference_uses_the_same_deposited_chain_check():
    path = Path(__file__).parent / "fixtures" / "hotspot_preview" / "1YCR.cif.gz"
    check = coordinate_partners(read_cif(gzip.decompress(path.read_bytes()).decode()), "B")
    assert check.state == "present" and check.protein_chains == ("A",)


@pytest.mark.parametrize(("selected", "copy", "linked"), [("A", "C", "B"), ("B", "D", "A")])
def test_deposited_insulin_distinguishes_chain_copies_and_covalently_linked_chains(selected, copy, linked):
    path = Path(__file__).parent / "fixtures" / "hotspot_preview" / "2TCI.cif.gz"
    check = coordinate_partners(read_cif(gzip.decompress(path.read_bytes()).decode()), selected)
    assert check.state == "present" and set(check.protein_chains) == set("ABCD") - {selected}
    assert check.record()["same_entity_chains"] == [copy]
    assert check.record()["deposited_disulfide_chains"] == [linked]
    assert f"between {selected} and {linked}" in check.explanation(selected)


def test_disulfide_annotation_uses_deposited_chains_and_explicit_identity_symmetry():
    coords = _coordinates("ATOM A 1 A 1 SG 1 0 0 0\nATOM B 1 B 1 SG 1 1 1 1\n"
                          "ATOM C 1 C 1 SG 2 1 1 1\nHETATM W 2 W . O 1 0 0 0")
    conn = ("loop_\n_struct_conn.conn_type_id\n_struct_conn.ptnr1_label_asym_id\n"
            "_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr1_symmetry\n_struct_conn.ptnr2_symmetry\n")
    rows = (
        "disulf A A 1_555 1_555\ndisulf A B 1_555 2_555\ndisulf B A 1_555 1_455\n"
        "disulf A B ? 1_555\nmetalc A B 1_555 1_555\ndisulf A W 1_555 1_555\n"
        "disulf A C 1_555 1_555\n"
    )
    check = coordinate_partners(read_cif(coords + conn + rows), "A")
    assert check.protein_chains == check.same_entity_chains == ("B",)
    assert not check.deposited_disulfide_chains
    reversed_bond = coordinate_partners(read_cif(coords + conn + rows + "disulf B A 1_555 1_555\n"), "A")
    assert reversed_bond.deposited_disulfide_chains == ("B",)


def test_assembly_descriptions_remain_chain_and_source_specific():
    # The same pattern occurs in 3V42: separate author-assigned monomers and
    # a software-assigned dimer assembled with different coordinate operations.
    assembly = (
        "loop_\n_pdbx_struct_assembly.id\n_pdbx_struct_assembly.details\n"
        "_pdbx_struct_assembly.oligomeric_details\n_pdbx_struct_assembly.oligomeric_count\n"
        "1 author_defined_assembly monomeric 1\n2 author_defined_assembly monomeric 1\n"
        "3 software_defined_assembly dimeric 2\n#\nloop_\n_pdbx_struct_assembly_gen.assembly_id\n"
        "_pdbx_struct_assembly_gen.oper_expression\n_pdbx_struct_assembly_gen.asym_id_list\n"
        "1 1 A,C\n2 1 B,AA\n3 1 A,C\n3 2 B,AA\n#\n"
    )
    cif = read_cif(_coordinates() + assembly)
    author, software = deposited_assemblies(cif, "A")
    assert (author.identifier, author.assigned_by, author.subunit_count) == ("1", "author assigned", 1)
    assert (software.identifier, software.assigned_by, software.subunit_count) == ("3", "software assigned", 2)
    assert software.record()["chain_operations"] == ["1"]
    assert assembly_context(CoordinatePartners("present", ("B",)), (author, software)) == (
        "The authors assign a monomer in assembly 1. Software assigns 2 subunits in assembly 3."
    )
    assert assembly_context(CoordinatePartners("absent"), (software,)) == "The archive lists 2 subunits in assembly 3."
    assert not assembly_context(CoordinatePartners("unknown"), (author, software))
    assert [a.operations for a in deposited_assemblies(cif, "AA")] == [("1",), ("2",)]
    assert not deposited_assemblies(cif, "missing")
