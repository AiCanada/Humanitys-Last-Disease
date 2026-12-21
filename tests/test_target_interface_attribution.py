"""Exact source-construct attribution of a designed protein interface."""

import pytest

from rfproteina.disease.target_interface_attribution import CARRIER_BLOCKER, measure


def _cif(*atoms, reference=True, malformed=False):
    result = [
        "data_test",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.label_asym_id",
        "_atom_site.auth_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.auth_seq_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_atom_id",
        "_atom_site.type_symbol",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
    ]
    result.extend(f"ATOM {chain} {chain} {res} {res} {code} CA C {x} 0 0 1" for chain, res, code, x in atoms)
    if reference:
        result.extend(
            [
                "loop_",
                "_struct_ref.id",
                "_struct_ref.db_name",
                "_struct_ref.pdbx_db_accession",
                "1 UNP P0AEX9",
                "2 UNP P42858",
                "loop_",
                "_struct_ref_seq.ref_id",
                "_struct_ref_seq.pdbx_strand_id",
                "_struct_ref_seq.pdbx_db_accession",
                "_struct_ref_seq.seq_align_beg",
                "_struct_ref_seq.seq_align_end",
                "1 T P0AEX9 1 1",
                f"2 T P42858 {1 if malformed else 3} 3",
            ]
        )
    return "\n".join(result) + "\n"


TARGET = (("T", 1, "GLY", 0), ("T", 2, "GLY", 10), ("T", 3, "ALA", 20))


@pytest.mark.parametrize(
    "x, status, blocked",
    [
        (2, "carrier_contact_only", True),
        (18, "intended_contact_observed", False),
        (9, "unmapped_contacts", False),
        (40, "no_contacts_at_4_angstrom", False),
    ],
)
def test_exact_reference_contact_classes(x, status, blocked):
    record = measure(
        _cif(*TARGET), _cif(*TARGET, ("B", 1, "GLY", x), reference=False), "P42858", binders=["B"], targets=["T"]
    )
    assert record["status"] == "reported"
    assert record["qualification_status"] == status
    assert record["corpus_provenance"]["overlap"] == "no_training_corpus"
    assert (record.get("qualification_blocker") == CARRIER_BLOCKER) is blocked
    assert sum(record["heavy_atom_pairs"].values()) == (0 if x == 40 else 1)
    assert record["chains"][0]["groups"]["fusion_carrier"]["modeled_residues"] == 1
    assert record["chains"][0]["groups"]["intended"]["min_distance_angstrom"] == abs(x - 20)


def test_missing_or_ambiguous_reference_and_changed_target_do_not_gate():
    design = _cif(*TARGET, ("B", 1, "GLY", 2), reference=False)
    for source, blocker in (
        (_cif(*TARGET, reference=False), "target_interface_intended_reference_unmapped"),
        (_cif(*TARGET, malformed=True), "target_interface_reference_mapping_ambiguous"),
        (_cif(*TARGET[:-1], ("T", 3, "ARG", 20)), "target_interface_source_residue_mismatch"),
    ):
        result = measure(source, design, "P42858", binders=["B"], targets=["T"])
        assert result["status"] == "untested"
        assert result["blocker"] == blocker
        assert "qualification_blocker" not in result
    assert measure(_cif(*TARGET), design, "HTT", binders=["B"], targets=["T"])["status"] == "not_applicable"


def _numbered_sources():
    source = _cif(("T", 5, "GLY", 0), ("T", 7, "ALA", 20), reference=False) + """
_struct_asym.id T
_struct_asym.entity_id 1
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 5 GLY
1 6 GLY
1 7 ALA
_entity_src_gen.entity_id 1
_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id 9606
_entity_src_gen.pdbx_gene_src_gene 'HTT, HD'
_struct_ref.id 2
_struct_ref.entity_id 1
_struct_ref.db_name UNP
_struct_ref.pdbx_db_accession P42858
_struct_ref_seq.ref_id 2
_struct_ref_seq.pdbx_strand_id T
_struct_ref_seq.pdbx_db_accession P42858
_struct_ref_seq.seq_align_beg 7
_struct_ref_seq.seq_align_end 7
"""
    design = _cif(*TARGET, ("B", 1, "GLY", 18), reference=False)
    design = design.replace("_atom_site.occupancy", "_atom_site.occupancy\n_atom_site.annotation_src-component_1_atom")
    for pos, x in enumerate((0, 10, 20), 1):
        design = design.replace(f"C {x} 0 0 1", f"C {x} 0 0 {int(pos != 2)} T{pos}")
    return source, design.replace("C 18 0 0 1", "C 18 0 0 1 .")


def test_annotated_dense_positions_use_source_ranges_and_exclude_zero_occupancy():
    source, design = _numbered_sources()
    for target in ("P42858", "HTT"):
        result = measure(source, design, target, binders=["B"], targets=["T"])
        assert result["qualification_status"] == "intended_contact_observed"
        assert result["intended_accession"] == "P42858"
        chain, = result["chains"]
        assert chain["residue_mapping"] == "annotated_whole_chain" and chain["source_label_offset"] == 4
        assert chain["groups"]["intended"]["heavy_atom_pairs"] == 1
        assert chain["groups"]["unmapped"]["modeled_residues"] == 1
    assert measure(source, design, "HD", binders=["B"], targets=["T"])["status"] == "not_applicable"
    for bad in (source.replace("9606", "10090"), source.replace("_struct_ref.entity_id 1", "_struct_ref.entity_id 2")):
        assert measure(bad, design, "HTT", binders=["B"], targets=["T"])["status"] == "not_applicable"


def test_renumbering_requires_all_annotations_and_exact_source_polymer():
    source, design = _numbered_sources()
    for bad_source, bad_design in (
        (source.replace("1 6 GLY", "1 6 ALA"), design),
        (source.replace("1 6 GLY", "1 6 GLY\n1 6 ALA"), design),
        (source.replace("T T 7 7 ALA", "T T 7 7 GLY"), design),
        (source, design.replace("1 T3", "1 T2")),
        (source, design.replace("0 T2", "1 T2")),
        (source, design.replace("T T 1 1 GLY", "T T 1 2 GLY")),
    ):
        answer = measure(bad_source, bad_design, "P42858", binders=["B"], targets=["T"])
        assert answer["status"] == "untested"
        assert answer["blocker"] == "target_interface_source_residue_mismatch"
    wrong_entity = source.replace("_struct_ref.entity_id 1", "_struct_ref.entity_id 2")
    result = measure(wrong_entity, design, "P42858", binders=["B"], targets=["T"])
    assert result["blocker"] == "target_interface_reference_mapping_ambiguous"
