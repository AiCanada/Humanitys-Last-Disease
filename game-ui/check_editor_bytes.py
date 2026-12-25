"""Gemmi reads PDB and mmCIF bytes written by the structure editor.

Prints the measured rounding and which bond records Gemmi keeps. The
output names no file path.
"""
from __future__ import annotations

import sys
from pathlib import Path

import gemmi


def main() -> None:
    pdb_text = Path(sys.argv[1]).read_text(encoding="utf-8")
    cif_text = Path(sys.argv[2]).read_text(encoding="utf-8")
    structure = gemmi.read_pdb_string(pdb_text)
    edited = [
        atom.pos
        for model in structure
        for chain in model
        for residue in chain
        for atom in residue
        if atom.name.strip() == "NC"
    ]
    if len(edited) != 1:
        raise SystemExit(f"Gemmi found {len(edited)} edited PDB atoms")
    position = edited[0]
    rounded = (1.123, 9.125, 2.790)
    if any(abs(getattr(position, axis) - value) > 0.00051 for axis, value in zip("xyz", rounded)):
        raise SystemExit(
            f"PDB coordinate was not the three-decimal value: {position.x} {position.y} {position.z}"
        )
    if abs(position.x - 1.123456789) < 1e-5:
        raise SystemExit("PDB kept the unrounded coordinate")
    block = gemmi.cif.read_string(cif_text).sole_block()
    coordinates = [str(value) for value in block.find_values("_atom_site.Cartn_x")]
    if not any(abs(float(value) - 17.123456789) < 1e-6 for value in coordinates):
        raise SystemExit("mmCIF lost the full coordinate")
    connections = list(block.find_values("_struct_conn.details"))
    if "retained" not in connections:
        raise SystemExit("Gemmi dropped the mmCIF connection table")
    human = list(block.find_values("_human_bond.value_order"))
    remarks = pdb_text.count("REMARK 950 HUMAN BOND")
    conect = sum(1 for line in pdb_text.splitlines() if line.startswith("CONECT"))
    parsed = len(structure.connections)
    human_text = (
        f"Gemmi kept {len(human)} custom mmCIF bond rows."
        if human
        else "This mmCIF had no custom _human_bond rows."
    )
    print(
        "PDB rounded the edited coordinate to three decimals. "
        f"The file has {conect} CONECT rows and Gemmi parsed {parsed} connections. "
        f"{remarks} custom PDB bond remarks stay text and are not connections. "
        f"mmCIF kept the full coordinate and {len(connections)} connection rows. {human_text}"
    )


if __name__ == "__main__":
    main()
