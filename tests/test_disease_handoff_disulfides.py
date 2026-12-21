"""Wet-lab pairing records retain only explicitly identified CIF disulfides."""

import pytest

from rfproteina.disease.handoff_molecules import identify


def _cif(*, annotations: str = "", shared_author: bool = False) -> str:
    chains = {"T": "AA", "B": "CAC", "C": "CC", "D": "C"}
    lines = [
        "data_pairing",
        "loop_",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
    ]
    for entity, (chain, sequence) in enumerate(chains.items(), 1):
        author = "B" if shared_author and chain == "C" else chain
        for pos, aa in enumerate(sequence, 1):
            monomer, atom = ("CYS", "SG") if aa == "C" else ("ALA", "CA")
            # Even SG atoms that share coordinates do not establish bonding.
            lines.append(f"{chain} {entity} {pos} {atom} {monomer} {author} {pos + 100} 0 0 0")
    if annotations:
        lines.extend(annotations.splitlines())
    return "\n".join(lines) + "\n"


_LABEL_CONNECTIONS = """loop_
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_symmetry
"""


def _components(tmp_path, annotations="", *, shared_author=False):
    identity = identify(
        _cif(annotations=annotations, shared_author=shared_author), tmp_path, "example", "protein", fixed=["T"]
    )
    assert not identity.blocker
    return {component.chain: component for component in identity.components}


def test_disulfides_require_explicit_annotations(tmp_path):
    components = _components(tmp_path, _LABEL_CONNECTIONS + "metalc B 1 CYS SG 1_555 B 3 CYS SG 1_555")
    assert components["T"].disulfide_basis == "no_cysteine"
    for chain in ("B", "C", "D"):
        assert components[chain].disulfide_basis == "unrecorded"
        assert components[chain].disulfide_pairs == ()
    components = _components(tmp_path, _LABEL_CONNECTIONS + "disulf B 1 CYS SG 1_555 B 3 CYS SG 1_555")
    assert components["B"].disulfide_basis == "cif_annotated"
    assert components["C"].disulfide_basis == components["D"].disulfide_basis == "unrecorded"


def test_disulfide_deduplication_and_crosschain_pairing(tmp_path):
    annotations = _LABEL_CONNECTIONS + (
        "disulf B 1 CYS SG 1_555 B 3 CYS SG 1_555\n"
        "disulfide B 3 CYS SG 1_555 B 1 CYS SG 1_555\n"
        "covale C 1 CYS SG 1_555 D 1 CYS SG 1_555\n"
    )
    components = _components(tmp_path, annotations)
    assert components["B"].disulfide_pairs == ((("B", 1), ("B", 3)),)
    assert components["B"].disulfide_basis == "cif_annotated"
    assert components["C"].disulfide_pairs == components["D"].disulfide_pairs == ((("C", 1), ("D", 1)),)
    assert components["C"].disulfide_basis == components["D"].disulfide_basis == "cif_annotated"


@pytest.mark.parametrize(
    "row",
    [
        "disulf B 1 CYS SG 1_555 B 2 CYS SG 1_555",  # non-cysteine position
        "disulf B 1 CYS SG 1_555 B 99 CYS SG 1_555",  # missing residue
        "disulf B 1 CYS SG 1_555 B 3 CYS SG 2_555",  # symmetry copy
        "disulf B 1 CYS SG 1_555 B 3 CYS SG ?",  # unresolved symmetry
        "disulf B 1 CYS CA 1_555 B 3 CYS SG 1_555",  # non-sulfur atom
        "disulf B 1 CYS SG 1_555 B 1 CYS SG 1_555",  # self bond
    ],
)
def test_invalid_or_nonlocal_disulfides_are_ambiguous(tmp_path, row):
    components = _components(tmp_path, _LABEL_CONNECTIONS + row)
    assert components["B"].disulfide_basis == "ambiguous"
    assert components["B"].disulfide_pairs == ()
    assert components["C"].disulfide_basis == "unrecorded"


def test_conflicting_disulfide_partners_are_not_delivered_as_pairs(tmp_path):
    annotations = _LABEL_CONNECTIONS + (
        "disulf B 1 CYS SG 1_555 B 3 CYS SG 1_555\n"
        "disulf B 1 CYS SG 1_555 C 1 CYS SG 1_555\n"
        "disulf C 2 CYS SG 1_555 D 1 CYS SG 1_555\n"
    )
    components = _components(tmp_path, annotations)
    assert components["B"].disulfide_basis == components["C"].disulfide_basis == "ambiguous"
    assert components["B"].disulfide_pairs == ()
    assert components["C"].disulfide_pairs == components["D"].disulfide_pairs == ((("C", 2), ("D", 1)),)
    assert components["D"].disulfide_basis == "cif_annotated"


@pytest.mark.parametrize("kind", ["disulf", "covale"])
def test_author_only_bonds_resolve_to_native_label_positions(tmp_path, kind):
    annotation = f"""_struct_conn.conn_type_id {kind}
_struct_conn.ptnr1_auth_asym_id B
_struct_conn.ptnr1_auth_seq_id 101
_struct_conn.ptnr1_auth_comp_id CYS
_struct_conn.ptnr1_auth_atom_id SG
_struct_conn.ptnr2_auth_asym_id B
_struct_conn.ptnr2_auth_seq_id 103
_struct_conn.ptnr2_auth_comp_id CYS
_struct_conn.ptnr2_auth_atom_id SG
"""
    assert _components(tmp_path, annotation)["B"].disulfide_pairs == ((("B", 1), ("B", 3)),)
    components = _components(tmp_path, annotation, shared_author=True)
    assert components["B"].disulfide_basis == components["C"].disulfide_basis == "ambiguous"
    assert not components["B"].disulfide_pairs and not components["C"].disulfide_pairs
