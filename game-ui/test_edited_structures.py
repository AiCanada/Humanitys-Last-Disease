"""Exercise the save boundary and both the display and download readers with tiny local files."""

from __future__ import annotations

import json
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from shutil import which
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import gemmi
import pytest
import serve
from library import scan_library

from rfproteina.disease import edited_structures as copies
from rfproteina.disease.secondary_structure import secondary_structure_view
from rfproteina.disease.structure_edit import export_atom_edits
from rfproteina.disease.structure_view import _VIEWER_SCRIPT, editor_asset

CIF = """data_test
_entry.id original
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
#
loop_
_entity.id
_entity.type
1 polymer
2 polymer
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.extra
ATOM 11 C CA ALA A X 1 . 1 0.0 1.0 2.0 original
ATOM 12 N N GLY B X 1 . 1 1.0 1.0 2.0 keep
ATOM 13 C CA GLY B X 1 . 1 2.4 1.0 2.0 keep
ATOM 14 C CA ALA A X 1 . 2 0.1 1.0 2.0 original
ATOM 15 N N GLY B X 1 A 2 1.1 1.0 2.0 keep
ATOM 16 C CA GLY B X 1 B 2 2.5 1.0 2.0 keep
#
loop_
_atom_site_anisotrop.id
_atom_site_anisotrop.U[1][1]
11 0.01
13 0.02
#
loop_
_human_bond.atom_id_1
_human_bond.atom_id_2
_human_bond.value_order
11 12 1
12 13 2
15 16 0
#
"""
PDB = """HEADER    SYNTHETIC TEST FILE
REMARK 950 HUMAN BOND 2 1 2 0
MODEL        1
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 22.00           N
ATOM      2  CA  ALA A   1       1.450   0.000   0.000  1.00 23.00           C
CONECT    1    2    2
ENDMDL
MODEL        2
ATOM      1  N   ALA A   1       2.000   0.000   0.000  1.00 22.00           N
ATOM      2  CA  ALA A   1       3.450   0.000   0.000  1.00 23.00           C
ENDMDL
END
"""


@pytest.mark.parametrize("name", ["", "a/b", ".secret", "..", "trailing.", "A:B", "bad\\path", "CON.pdb",
                                  "LPT1", "one\u0000two", "x" * 81, "😀", 42, None])
def test_copy_names_cannot_escape_or_hide_the_destination(name: object) -> None:
    with pytest.raises(ValueError):
        copies.copy_name(name, "cif")


def test_validating_models_with_noncontiguous_site_ids_and_explicit_removed_bonds() -> None:
    assert copies.validate_copy(CIF, "cif") == CIF.encode()
    assert copies.validate_copy(PDB, "pdb") == PDB.encode()
    assert secondary_structure_view(CIF)["component_bonds"] == [[0, 1, 1], [1, 2, 2], [4, 5, 0]]
    assert secondary_structure_view(PDB)["component_bonds"] == [[0, 1, 2], [2, 3, 0]]
    assert secondary_structure_view(CIF)["coordinate_models"] == [["1", [0, 2]], ["2", [3, 5]]]


@pytest.mark.parametrize("text", [
    PDB.replace("1.450", "  nan"), PDB.replace("ATOM      2", "ATOM      1"),
    PDB.replace("2 1 2 0", "2 2 2 0"), PDB.replace("2 1 2 0", "9 1 2 0"),
    PDB.replace("2 1 2 0", "1 1 2 4"), PDB.replace("    1    2    2", "    1    3    3"),
    PDB.replace("ENDMDL", ""), PDB.replace("MODEL        2", "MODEL        1"),
    CIF, "HEADER    no coordinate records", "\x00" + PDB,
])
def test_invalid_pdb_does_not_create_a_file(tmp_path: Path, text: str) -> None:
    with pytest.raises(ValueError):
        copies.save_edited_structure(tmp_path, {"name": "trial", "format": "pdb", "content": text})
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("text", [
    CIF.replace("ATOM 11", "ATOM 12"), CIF.replace("0.0 1.0", "nan 1.0"), CIF.replace("0.0 1.0", "1e50 1.0"),
    CIF.replace("12 13 2", "12 14 2"), CIF.replace("12 13 2", "12 13 5"), CIF.replace("15 16 0", "15 99 0"),
    CIF.replace("12 13 2", "12 13 2\n13 12 0"), CIF.replace("C CA ALA", "C . ALA"),
    CIF + "data_second\n_entry.id second\n", "data_empty\n", PDB,
])
def test_invalid_cif_cannot_be_saved(text: str) -> None:
    with pytest.raises(ValueError):
        copies.validate_copy(text, "cif")


def test_exclusive_save_and_index_do_not_replace_a_copy_or_follow_links(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    payload = {"name": "E\u0301dition.mmcif", "format": "cif", "content": CIF}
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(copies.save_edited_structure, tmp_path, payload) for _ in range(2)]
        assert sum(isinstance(job.exception(), FileExistsError) for job in jobs) == 1
    directory = tmp_path / "disease_runs" / "edited_structures"
    assert (directory / "Édition.cif").read_bytes() == CIF.encode()
    (directory / "link.cif").symlink_to(directory / "Édition.cif")
    (directory / "unrelated.txt").write_text("ignore", encoding="utf-8")
    other = tmp_path / "second"
    other.mkdir()
    (other / "disease_runs").symlink_to(directory.parent, target_is_directory=True)
    with pytest.raises(ValueError):
        copies.save_edited_structure(other, {**payload, "name": "second"})
    catalog, files = scan_library(tmp_path)
    assert [item["name"] for item in catalog["structures"]] == ["Édition.cif"]
    assert catalog["structures"][0]["category"] == "edited"
    assert next(iter(files.values())).path == directory / "Édition.cif"
    assert not scan_library(other)[0]["structures"]
    monkeypatch.setattr(copies, "STRUCTURE_LIMIT", 16)
    with pytest.raises(ValueError, match="12 MiB"):
        copies.save_edited_structure(tmp_path, {**payload, "name": "large"})
    with pytest.raises(ValueError, match="Expected"):
        copies.save_edited_structure(tmp_path, {**payload, "overwrite": True})


def test_local_http_save_is_same_origin_json_only_and_immediately_searchable(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(serve, "REPOSITORY", tmp_path)
    with serve.GameServer(0) as server:
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        endpoint = server.origin + "/api/structures/save"
        payload = {"name": "my model", "format": "pdb", "content": PDB}
        headers = {"Origin": server.origin, "Content-Type": "application/json", "X-Game-UI": "1"}

        def post(code: int, data: dict = payload, **overrides: str) -> dict:
            request = Request(endpoint, data=json.dumps(data).encode(), headers={**headers, **overrides})
            try:
                reply = urlopen(request, timeout=10)
            except HTTPError as error:
                reply = error
            with reply:
                assert reply.status == code
                return json.load(reply)

        try:
            post(403, Origin="https://example.invalid")
            post(403, **{"X-Game-UI": "0"})
            post(415, **{"Content-Type": "text/plain"})
            post(422, {**payload, "name": "../escape"})
            post(422, {**payload, "content": "not a structure"})
            post(422, {**payload, "path": "another/dir"})
            assert not list(tmp_path.iterdir())
            assert post(201) == {"name": "my model.pdb"}
            post(409, {**payload, "content": PDB.replace("0.000", "5.123")})
            with urlopen(server.origin + "/api/library", timeout=10) as reply:
                [item] = json.load(reply)["structures"]
            assert item["category"] == "edited"
            assert item["name"] == "my model.pdb"
            with urlopen(server.origin + "/api/view/" + item["id"], timeout=10) as reply:
                saved = json.load(reply)
            assert saved["pdb"] == PDB
            assert saved["component_bonds"] == [[0, 1, 2], [2, 3, 0]]
        finally:
            server.shutdown()
            thread.join(timeout=10)


def test_edited_document_download_respects_registered_binder_sites_and_other_models() -> None:
    source = CIF.encode()
    changed = CIF.replace("2.4 1.0", "2.123456 1.0").replace("12 13 2", "12 13 3")
    payload = {"version": 2, "model": "1", "cif": changed}
    kind, data = export_atom_edits(source, payload, binder_chains=frozenset({"B"}))
    assert kind == "cif"
    saved = gemmi.cif.read_string(data.decode()).sole_block()
    assert list(saved.find_values("_atom_site.id")) == ["12", "13", "15", "16"]
    assert list(saved.find_values("_struct_asym.id")) == ["B"]
    assert list(saved.find_values("_entity.id")) == ["2"]
    assert list(saved.find_values("_atom_site_anisotrop.id")) == ["13"]
    assert list(saved.find_values("_atom_site.Cartn_x")) == ["1.0", "2.123456", "1.1", "2.5"]
    assert copies.edited_bonds(saved) == [[0, 1, 3], [2, 3, 0]]
    assert export_atom_edits(source, payload) == ("cif", changed.encode())
    assert source == CIF.encode()
    for bad in [
        changed.replace("0.0 1.0", "0.2 1.0"), changed.replace("2.5 1.0", "2.6 1.0"),
        changed.replace("11 12 1", "11 12 0"), changed.replace("15 16 0", "15 16 3"),
        changed.replace("13 C CA GLY B", "13 C CA GLY A"), changed.replace("original\nATOM", "changed\nATOM"),
        changed.replace("B 2\n#", "B 1\n#"), changed.replace("GLY B X 1 . 1", "GLY B X 1 A 1"),
        changed.replace("11 0.01", "11 0.50"), changed.replace("_entry.id original", "_entry.id other"),
        changed + "loop_\n_struct_conn.id\n_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr2_label_asym_id\nx A A\n",
    ]:
        with pytest.raises(ValueError):
            export_atom_edits(source, {**payload, "cif": bad}, binder_chains=frozenset({"B"}))
    for args in [{**payload, "model": "4"}, {**payload, "chains": ["A"]}]:
        with pytest.raises(ValueError):
            export_atom_edits(source, args, binder_chains=frozenset({"B"}))
    with pytest.raises(ValueError, match="missing"):
        export_atom_edits(source, payload, binder_chains=frozenset({"Z"}))


def test_binder_download_keeps_other_models_when_a_global_connection_is_split() -> None:
    table = (
        "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
        "_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_atom_id\n"
        "_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_atom_id\n"
        "_struct_conn.pdbx_value_order\n_struct_conn.details\n"
    )
    frames = "_struct_conn.pdbx_ptnr1_PDB_model_num\n_struct_conn.pdbx_ptnr2_PDB_model_num\n"
    source = CIF + table + "link1 covale B N B CA sing retained\n"
    changed = CIF + table + frames + (
        "link1 covale B N B CA trip retained 1 1\nedit1 covale B N B CA sing retained 2 2\n"
    )
    payload = {"version": 2, "model": "1", "cif": changed}
    _, data = export_atom_edits(source.encode(), payload, binder_chains=frozenset({"B"}))
    block = gemmi.cif.read_string(data.decode()).sole_block()
    assert list(block.find_values("_struct_conn.details")) == ["retained", "retained"]
    assert list(block.find_values("_struct_conn.pdbx_value_order")) == ["trip", "sing"]
    for damaged in [changed.replace("sing retained 2", "trip retained 2"), changed.split("edit1")[0]]:
        with pytest.raises(ValueError):
            export_atom_edits(source.encode(), {**payload, "cif": damaged}, binder_chains=frozenset({"B"}))


def test_standalone_results_offers_the_same_script_styles_and_locale() -> None:
    scripts, mime = editor_asset("/viewer/structure-editor.js")
    assert mime == "application/javascript"
    assert b"window.StructureEditor =" in scripts
    assert scripts.index(b"window.StructureLighting =") < scripts.index(b"window.StructureView =")
    assert scripts.index(b"window.StructureView =") < scripts.index(b"window.StructureCanvas =")
    styles, mime = editor_asset("/viewer/structure-editor.css")
    assert b"#structure-editor" in styles and mime == "text/css"
    catalog, _ = editor_asset("/viewer/structure-editor.fr-CA.json")
    fr = json.loads(catalog)
    assert fr["Home"] == "Accueil" and fr["Edit Structure"] == "Modifier la structure"
    assert fr["Camera"] == "Caméra" and fr["Full screen"] == "Plein écran"
    assert fr["Default"] == "Par défaut" and fr["Edit atoms"] == "Modifier les atomes"
    assert fr["Coil"] == "Pelote" and fr["Element {0}"] == "Élément {0}"
    assert editor_asset("/viewer/../other") is None
    if node := which("node"):
        # Check Python's actual emitted string, not just its source spelling.
        subprocess.run([node, "--check"], input=_VIEWER_SCRIPT.encode(), check=True)
        subprocess.run([node, "--check"], input=scripts, check=True)
