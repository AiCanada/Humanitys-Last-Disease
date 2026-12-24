"""The finished page draws the disease structure, the complex, and the binder."""

import http.client
import json
import logging
import re
import socket
import urllib.error
import urllib.request
from pathlib import Path

import gemmi
import pytest

from rfproteina.disease.structure_edit import export_atom_edits
from rfproteina.disease.structure_view import StructureTrio, render_structure_views, structure_trios
from rfproteina.disease.ui import VALIDATION_SCOPE_ACTION, BrowserSession, OptionPanel, RestartFreshError

_ATOM_HEADER = """\
data_fixture
#
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.type_symbol
"""
_SPEC = """\
binder:
  input: disease-mark.cif
  conditions:
    C_SEQ:
      true:
        - select: "sel('C')"
"""


def _atoms(rows: list[tuple[str, str, str]]) -> str:
    body = "".join(f"ATOM {atom} {label} {auth} C\n" for atom, label, auth in rows)
    return _ATOM_HEADER + body + "#\n"


def _polymer(label: str, auth: str, mark: str = "") -> list[tuple[str, str, str]]:
    atoms = ["N", "CA", "C", "O"]
    if mark:
        atoms.append(mark)
    return [(atom, label, auth) for atom in atoms]


def _ligand(label: str, auth: str) -> list[tuple[str, str, str]]:
    return [("C1", label, auth)]


def _prepare(root: Path, name: str) -> tuple[Path, Path]:
    output = root / name
    output.mkdir()
    disease = root / "disease-mark.cif"
    disease.write_text(
        _atoms([*_polymer("C", "D", "ZZMARK"), *_polymer("B", "C"), *_ligand("J", "J")]),
        encoding="utf-8",
    )
    (root / f"{name}.yaml").write_text(_SPEC, encoding="utf-8")
    generated = _atoms([*_polymer("A", "A", "BBMARK"), *_polymer("C", "C"), *_ligand("L", "L")])
    for sample in ("binder_0", "binder_1"):
        folder = output / "inference_samples" / sample
        folder.mkdir(parents=True)
        (folder / f"{sample}_generated.cif").write_text(generated, encoding="utf-8")
    return output, disease


def _catalog(page: str) -> list[dict[str, object]]:
    match = re.search(r'<script type="application/json" id="atom-catalog">(.*?)</script>', page)
    assert match is not None
    loaded = json.loads(match.group(1))
    assert isinstance(loaded, list)
    return loaded


def _expect_missing(url: str) -> None:
    try:
        urllib.request.urlopen(url, timeout=5)
    except urllib.error.HTTPError as exc:
        assert exc.code == 404
        assert exc.read() == b"Not found."
        return
    raise AssertionError(url)


def test_atom_edit_download_uses_the_same_cif_snapshot_and_retains_other_rows(tmp_path: Path) -> None:
    source = tmp_path / "ensemble.cif"
    original = b"""data_fixture
_struct.title 'Two frames'
loop_
_atom_site.id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
_atom_site.C_SEQ
101 1 2 3 1 1
203 4 5.000(11) 6 2 0
42 7 8 9 2 0
loop_
_struct_conn.id
_struct_conn.conn_type_id
bond1 covale
"""
    source.write_bytes(original)
    session = BrowserSession(opener=lambda _url: None)
    session.note_structures([StructureTrio("test", "", source, ("A",), source, ("A",), ("B",))])
    token = _catalog(session.done_page())[0]["complex_token"]
    session._ensure()
    try:
        assert session._server is not None
        url = f"http://127.0.0.1:{session._server.server_address[1]}/structure/edit/{token}"
        view = session.structure_view(token)
        assert view is not None
        assert view["cif"].encode() == original
        source.write_bytes(b"The file on disk subsequently changed.")
        request = urllib.request.Request(
            url,
            json.dumps({"edits": [{"row": 1, "original": [4, 5, 6], "x": 11.25, "y": 5, "z": 13}]}).encode(),
            {"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=5) as response:
            assert response.headers.get_content_type() == "chemical/x-mmcif"
            assert response.headers["Content-Disposition"] == 'attachment; filename="edited-structure.cif"'
            result = gemmi.cif.read_string(response.read().decode()).sole_block()
        assert [list(row) for row in result.find_mmcif_category("_atom_site.")] == [
            ["101", "1", "2", "3", "1", "1"],
            ["203", "11.25", "5.000(11)", "13.0", "2", "0"],
            ["42", "7", "8", "9", "2", "0"],
        ]
        assert result.find_value("_struct.title") == "'Two frames'"
        assert list(result.find_values("_struct_conn.conn_type_id")) == ["covale"]
        assert source.read_bytes() == b"The file on disk subsequently changed."
        assert session.structure_bytes(token) == original
        oversized_row = urllib.request.Request(
            url,
            b'{"edits":[{"row":99,"original":[4,5,6],"x":1,"y":2,"z":3}]}',
            {"Content-Type": "application/json"},
        )
        with pytest.raises(urllib.error.HTTPError) as rejected:
            urllib.request.urlopen(oversized_row, timeout=5)
        assert rejected.value.code == 422
        mismatched_row = urllib.request.Request(
            url,
            b'{"edits":[{"row":1,"original":[1,2,3],"x":11.25,"y":5,"z":13}]}',
            {"Content-Type": "application/json"},
        )
        with pytest.raises(urllib.error.HTTPError) as rejected:
            urllib.request.urlopen(mismatched_row, timeout=5)
        assert rejected.value.code == 422
        assert b"does not match its source coordinates" in rejected.value.read()
        conn = http.client.HTTPConnection("127.0.0.1", session._server.server_address[1], timeout=5)
        try:
            assert request.data is not None
            conn.request(
                "POST",
                f"/structure/edit/{token}",
                request.data,
                {"Content-Type": "application/json", "Content-Length": str(len(request.data) + 1)},
            )
            assert conn.sock is not None
            conn.sock.shutdown(socket.SHUT_WR)
            assert conn.getresponse().status == 400
        finally:
            conn.close()
        session.clear_closing()
        with pytest.raises(urllib.error.HTTPError) as stale:
            urllib.request.urlopen(request, timeout=5)
        assert stale.value.code == 404
    finally:
        session.close()


def test_pdb_atom_edit_changes_only_coordinates_in_the_selected_model() -> None:
    first = b"ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\r\n"
    second = b"ATOM      1  CA  ALA A   1       7.000  +8.000   9.000  1.00 20.00           C\r\n"
    neighbor = b"ATOM      2  CB  ALA A   1       7.900   9.200   9.000  1.00 20.00           C\r\n"
    source = (
        b"MODEL        1\r\n"
        + first
        + b"ENDMDL\r\nMODEL        2\r\n"
        + second
        + neighbor
        + b"CONECT    1    2\r\nENDMDL\r\nEND\r\n"
    )
    edit = {"row": 1, "original": [7, 8, 9], "x": 1.5, "y": 8, "z": -4.25}
    extension, edited = export_atom_edits(source, {"edits": [edit]})
    assert extension == "pdb"
    assert edited == source.replace(second, second[:30] + b"   1.500  +8.000  -4.250" + second[54:])
    with pytest.raises(ValueError, match="field width"):
        export_atom_edits(source, {"edits": [{**edit, "x": 10_000}]})
    with pytest.raises(ValueError, match="does not match its source coordinates"):
        export_atom_edits(source, {"edits": [{**edit, "row": 0}]})


def test_binder_edit_download_uses_registered_label_chains_and_models(tmp_path: Path) -> None:
    source = tmp_path / "complex.cif"
    original = """data_complex
loop_
_entity.id
_entity.type
1 polymer
2 polymer
3 polymer
loop_
_struct_asym.id
_struct_asym.entity_id
T 1
B 2
L 3
loop_
_atom_site.id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_entity_id
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
11 T X 1 . 1 1.0 2.0 3.0
12 'B' X 2 . 1 2.0 2.0 3.0
13 B X 2 A 2 3.0 2.0 3.0
14 B X 2 B 2 4.0 2.0 3.0
15 L Y 3 . 2 5.0 2.0 3.0
loop_
_atom_site_anisotrop.id
_atom_site_anisotrop.U[1][1]
11 1.0
13 2.0
loop_
_struct_conn.id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr2_label_asym_id
within B L
cross T B
target T T
"""
    source.write_text(original, encoding="utf-8")
    session = BrowserSession(opener=lambda _url: None)
    session.note_structures([StructureTrio("test", "", source, ("T",), source, ("T",), ("B", "L"))])
    token = _catalog(session.done_page())[0]["complex_token"]
    session._ensure()
    try:
        assert session._server is not None
        base = f"http://127.0.0.1:{session._server.server_address[1]}/structure/edit/{token}"
        edit = {"row": 2, "original": [3, 2, 3], "x": 4.25, "y": 2, "z": 3}
        headers = {"Content-Type": "application/json"}
        data = json.dumps({"edits": [edit]}).encode()
        binder_url = f"{base}?scope=binder"
        request = urllib.request.Request(binder_url, data, headers)
        with urllib.request.urlopen(request, timeout=5) as response:
            assert response.headers.get_content_type() == "chemical/x-mmcif"
            assert response.headers["Content-Disposition"] == 'attachment; filename="edited-binder.cif"'
            result = gemmi.cif.read_string(response.read().decode()).sole_block()
        assert [list(row) for row in result.find_mmcif_category("_atom_site.")] == [
            ["12", "'B'", "X", "2", ".", "1", "2.0", "2.0", "3.0"],
            ["13", "B", "X", "2", "A", "2", "4.25", "2.0", "3.0"],
            ["14", "B", "X", "2", "B", "2", "4.0", "2.0", "3.0"],
            ["15", "L", "Y", "3", ".", "2", "5.0", "2.0", "3.0"],
        ]
        assert list(result.find_values("_struct_conn.id")) == ["within"]
        assert list(result.find_values("_atom_site_anisotrop.id")) == ["13"]
        assert list(result.find_values("_struct_asym.id")) == ["B", "L"]
        assert list(result.find_values("_entity.id")) == ["2", "3"]
        with urllib.request.urlopen(urllib.request.Request(base, data, headers), timeout=5) as response:
            complex_copy = gemmi.cif.read_string(response.read().decode()).sole_block()
        assert list(complex_copy.find_values("_atom_site.id")) == ["11", "12", "13", "14", "15"]
        assert list(complex_copy.find_values("_struct_conn.id")) == ["within", "cross", "target"]
        assert source.read_text(encoding="utf-8") == original

        target = json.dumps({"edits": [{**edit, "row": 0, "original": [1, 2, 3]}]}).encode()
        with pytest.raises(urllib.error.HTTPError) as rejected:
            urllib.request.urlopen(urllib.request.Request(binder_url, target, headers), timeout=5)
        assert rejected.value.code == 422
        assert b"every edited atom to be on a binder chain" in rejected.value.read()
        with pytest.raises(urllib.error.HTTPError) as rejected:
            urllib.request.urlopen(urllib.request.Request(f"{binder_url}&scope=other", data, headers), timeout=5)
        assert rejected.value.code == 400
        session.note_structures([StructureTrio("ambiguous", "", source, ("B",), source, ("B",), ("T",))])
        with pytest.raises(urllib.error.HTTPError) as rejected:
            urllib.request.urlopen(request, timeout=5)
        assert rejected.value.code == 422
        assert b"No unambiguous binder chains" in rejected.value.read()
    finally:
        session.mark_sent()
        session.close()


def test_pdb_source_pane_includes_its_ligand_and_excludes_other_author_chains(tmp_path: Path) -> None:
    output, disease = _prepare(tmp_path, "pdb-source")
    source = disease.with_suffix(".PDB")
    source.write_text(
        "ATOM      1  CA  ALA C   1       1.000   2.000   3.000  1.00 20.00           C\nTER\n"
        "HETATM    7 CA    CA C 201      12.000  13.000  14.000  1.00 20.00          CA\n"
        "HETATM    8 ZN    ZN D 202      22.000  23.000  24.000  1.00 20.00          ZN\nEND\n",
        encoding="ascii",
    )
    (tmp_path / "pdb-source.yaml").write_text(_SPEC.replace(disease.name, source.name), encoding="utf-8")
    trio = structure_trios(output, entry_id="fixture", chain="C")[0]
    assert trio.disease_file == source and len(trio.disease_chains) == 2
    session = BrowserSession(opener=lambda _url: None)
    session.note_structures([trio])
    token = _catalog(session.done_page())[0]["disease_token"]
    assert session.structure_bytes(token) == source.read_bytes()
    view = session.structure_view(token)
    assert view is not None
    visible = {row[6] for row in view["component_residues"] if row[2] in trio.disease_chains}
    assert visible == {"CA"}


def test_reset_revokes_structures_during_annotation(monkeypatch: pytest.MonkeyPatch) -> None:
    session = BrowserSession(opener=lambda _url: None)
    pasted = _atoms(_polymer("B", "B"))
    token = session.token_for_text(pasted)
    assert token is not None

    def reset_during_annotation(text: str) -> dict[str, list[object]]:
        assert text == pasted
        session.clear_closing()
        return {"secondary_structure": [], "secondary_residues": []}

    monkeypatch.setattr("rfproteina.disease.ui.secondary_structure_view", reset_during_annotation)
    assert session.structure_view(token) is None
    assert session.structure_bytes(token) is None


def test_the_disease_view_uses_the_conditioned_label_chain(tmp_path: Path) -> None:
    output, disease = _prepare(tmp_path, "hidden-output")
    trios = structure_trios(output, entry_id="1EGF", chain="1")

    assert [trio.sample for trio in trios] == ["binder_0", "binder_1"]
    assert trios[0].title == "1EGF chain 1"
    assert trios[0].disease_file.resolve() == disease.resolve()
    assert trios[0].disease_chains == ("C",)
    assert trios[0].target_chains == ("C",)
    assert trios[0].binder_chains == ("A",)
    assert trios[1].disease_file == trios[0].disease_file
    assert trios[0].complex_file != trios[1].complex_file
    assert "L" not in trios[0].binder_chains
    assert "L" not in trios[0].target_chains

    session = BrowserSession(opener=lambda _url: None)
    session.note_structures(trios)
    page = session.done_page()
    assert "Return to the terminal." not in page
    assert ">Close</button>" in page
    assert ">Disease structure</figcaption>" in page
    assert ">Disease structure with binder</figcaption>" in page
    assert ">Binder</figcaption>" in page


@pytest.mark.parametrize(
    "candidate_id, status, linked",
    [
        ("binder_0", "reported", True),
        ("binder_0", "partial", True),
        ("unmatched", "reported", False),
        (None, "reported", False),
        ("binder_0", "untested", False),
    ],
)
def test_atomic_view_links_cellgemma_evidence_only_to_its_run_and_candidate(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    candidate_id: str | None,
    status: str,
    linked: bool,
) -> None:
    from rfproteina.disease import catalogue_history, screen_panel, screen_selection

    first, _ = _prepare(tmp_path, "first")
    second, _ = _prepare(tmp_path, "second")
    method = next(method for method in screen_selection.METHODS if method.key == "cellgemma")
    choice = screen_selection.Choice(method, False, False, False, "No local inference assets.")
    monkeypatch.setattr(screen_panel, "choices_for", lambda *_: (choice,))
    monkeypatch.setattr(screen_panel, "_kind", lambda _directory: "protein")
    measurement = {
        "method": "cellgemma",
        "status": status,
        "dataset": "sciplex",
        "genes": [{"symbol": "ALPHA", "direction": "up", "model_rank": 0}],
    }
    if candidate_id is not None:
        measurement["candidate_id"] = candidate_id
    catalogue_history.save(second, None, [{"id": "cellgemma", "status": status, "measurement": measurement}])

    session = BrowserSession(opener=lambda _url: None)
    session.note_structures(
        [
            *structure_trios(first, entry_id="first", chain="C"),
            *structure_trios(second, entry_id="second", chain="C"),
        ]
    )
    session.note_validation_runs((second, first))
    page = session.done_page()
    displayed, matched = _catalog(page)[::2]
    assert displayed["sample"] == matched["sample"] == "binder_0"
    assert displayed["complex_token"] != matched["complex_token"]
    link = re.search(r'<a\b[^>]*\bid="atom-cellgemma-result"[^>]*>', page)
    if linked:
        assert link is not None
        assert f'data-structure-token="{matched["complex_token"]}"' in link[0]
        assert 'href="#screen-cellgemma-result"' in link[0]
        assert " hidden" in link[0]
        assert 'id="screen-cellgemma-result"' in page
    else:
        assert link is None

    session.run_results_action(VALIDATION_SCOPE_ACTION, ["validation_scope=1"])
    assert 'id="atom-cellgemma-result"' not in session.done_page()


def test_the_generated_target_is_used_when_the_input_lacks_that_chain(tmp_path: Path) -> None:
    output = tmp_path / "fallback-run"
    output.mkdir()
    (tmp_path / "disease-mark.cif").write_text(_atoms(_polymer("B", "C", "ZZMARK")), encoding="utf-8")
    (tmp_path / "fallback-run.yaml").write_text(_SPEC, encoding="utf-8")
    generated = output / "inference_samples" / "binder_0" / "binder_0_generated.cif"
    generated.parent.mkdir(parents=True)
    generated.write_text(_atoms([*_polymer("A", "A", "BBMARK"), *_polymer("C", "C")]), encoding="utf-8")

    trios = structure_trios(output, entry_id="1EGF", chain="1")
    assert len(trios) == 1
    assert trios[0].disease_file.resolve() == generated.resolve()
    assert trios[0].disease_chains == ("C",)
    assert trios[0].binder_chains == ("A",)


def test_metrics_keep_only_the_named_binder(tmp_path: Path) -> None:
    output = tmp_path / "metrics-run"
    output.mkdir()
    (tmp_path / "metrics-run.yaml").write_text(_SPEC, encoding="utf-8")
    folder = output / "inference_samples" / "binder_0"
    folder.mkdir(parents=True)
    (folder / "binder_0_generated.cif").write_text(
        _atoms([*_polymer("A", "A"), *_polymer("C", "C"), *_polymer("D", "D")]),
        encoding="utf-8",
    )
    metrics = output / "inference_metrics"
    metrics.mkdir()
    (metrics / "per_example_metrics.csv").write_text(
        "example_id,chain_of_interest\nbinder_0,A_1\n",
        encoding="utf-8",
    )

    trios = structure_trios(output, entry_id="1EGF", chain="1")
    assert trios[0].target_chains == ("C",)
    assert trios[0].binder_chains == ("A",)
    assert trios[0].disease_chains == ("C",)


def test_a_metrics_chain_is_the_binder_when_no_sequence_is_fixed(tmp_path: Path) -> None:
    output = tmp_path / "plain-run"
    output.mkdir()
    folder = output / "inference_samples" / "binder_0"
    folder.mkdir(parents=True)
    generated = folder / "binder_0_generated.cif"
    generated.write_text(_atoms([*_polymer("A", "A"), *_polymer("D", "D")]), encoding="utf-8")
    metrics = output / "inference_metrics"
    metrics.mkdir()
    (metrics / "per_example_metrics.csv").write_text(
        "example_id,chain_of_interest\nbinder_0,A_1\n",
        encoding="utf-8",
    )

    trios = structure_trios(output, entry_id="1EGF", chain="1")
    assert trios[0].binder_chains == ("A",)
    assert trios[0].disease_chains == ("D",)
    assert trios[0].disease_file.resolve() == generated.resolve()


def test_an_unreadable_sample_is_left_out(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    output, _disease = _prepare(tmp_path, "hidden-output")
    bad = output / "inference_samples" / "binder_2" / "binder_2_generated.cif"
    bad.parent.mkdir(parents=True)
    bad.write_text("not a structure\n", encoding="utf-8")
    caplog.set_level(logging.WARNING, logger="Humanitys-Last-Disease")

    trios = structure_trios(output, entry_id="1EGF", chain="1")
    assert [trio.sample for trio in trios] == ["binder_0", "binder_1"]
    messages = [record.message for record in caplog.records]
    assert "a generated structure could not be drawn" in messages
    assert "hidden-output" not in " ".join(messages)


def test_one_design_hides_the_sample_menu() -> None:
    page = render_structure_views(
        [
            {
                "sample": "binder_0",
                "title": "1EGF chain 1",
                "disease_token": "0123456789abcdef",
                "disease_chains": ["C"],
                "complex_token": "fedcba9876543210",
                "target_chains": ["C"],
                "binder_chains": ["A"],
            }
        ]
    )
    assert 'id="atom-sample"' not in page
    assert ">Disease structure</figcaption>" in page
    assert ">Disease structure with binder</figcaption>" in page
    assert ">Binder</figcaption>" in page
    assert "0123456789abcdef" not in page.split('id="atom-catalog">', 1)[0]


def test_the_finished_page_serves_three_atomic_views(tmp_path: Path) -> None:
    output, disease = _prepare(tmp_path, "hidden-output")
    trios = structure_trios(output, entry_id="1EGF", chain="1")
    ghost = StructureTrio(
        sample="ghost",
        title="gone",
        disease_file=tmp_path / "no-such.cif",
        disease_chains=("C",),
        complex_file=trios[0].complex_file,
        target_chains=("C",),
        binder_chains=("A",),
    )
    session = BrowserSession(opener=lambda _url: None)
    session.note_structures([*trios, ghost])
    session.note_closing(
        ["Screen 1EGF chain 1: untested."],
        [{"entry_id": "1EGF", "chain": "1", "screen": {"call": "untested"}}],
    )
    page = session.done_page()
    section = page.split('<section class="atom-views">', 1)[1].split("</section>", 1)[0]
    catalog = _catalog(page)

    assert page.index("<h2>Structures</h2>") < page.index("<h2>Panel closed</h2>")
    assert ">Disease structure</figcaption>" in page
    assert ">Disease structure with binder</figcaption>" in page
    assert ">Binder</figcaption>" in page
    assert 'id="atom-sample"' in page
    assert "Every heavy atom is drawn." in section
    assert 'href="#original-structure-folding"' in section
    assert ">Folding tools</a>" in section
    assert "Folding tools for original structures" not in page
    assert "Folding tools use the original structures listed on this page." not in page
    assert "finished Proteina sequence from an edited structure" in page
    assert 'id="original-structure-folding"' in page
    assert "Dark green carbon is the binder." in section
    assert ".lchain" in section
    assert "{chain:" not in section
    assert "grayCarbon" in section
    assert "darkgreenCarbon" in section
    assert '"greenCarbon"' not in section
    assert "orangeCarbon" in section
    assert 'altLoc: "*"' in section
    assert "selectedAtoms" in section
    assert "Point at an atom to name it." in section
    assert "getView" in section
    assert "setView" in section
    assert "zoom(0.85, 0)" in section
    assert "function blank" in section
    assert "viewers[name].clear()" in section
    assert "cartoon" not in section
    assert 'type="submit"' not in section
    assert 'type="button"' in section
    assert "atom-reset" in section
    assert "Reset view" in section
    assert section.count('class="atom-atomic-detail"') == 7
    assert section.count('aria-pressed="false" hidden>Default</button>') == 7
    assert section.count('<details class="atom-preview" hidden>') == 3
    for figure in section.split("<figure>")[1:]:
        pane = figure.partition("</figure>")[0]
        assert pane.index("Default</button>") < pane.index('class="atom-stage"')
        if 'id="atom-af' in pane:
            assert "Edit atom preview" not in pane
        else:
            assert "Edit atom preview" in pane
            assert "Atom in view" in pane
            assert 'class="atom-index" type="range" min="0" max="0" step="1"' in pane
            assert "Download a copy of the full structure before switching designs or models." in pane
            for axis in "xyz":
                assert f'class="atom-{axis}" type="text" inputmode="decimal"' in pane
            for label in ("Move atom", "Undo", "Redo", "Discard edits", "Download edited structure"):
                assert f"disabled>{label}</button>" in pane
            assert "Advanced tools" in pane
            assert "Add listed atoms" in pane
            assert "Line from pinned atom" in pane
            if 'id="atom-disease"' in pane:
                assert "Sequence edited structure with Proteina" not in pane
                assert "Refine geometry" not in pane
                assert "Diversify variants" not in pane
                assert "Redesign sequence and side chains" not in pane
            else:
                assert "disabled>Sequence edited structure with Proteina</button>" in pane
                assert "Optional refold after the sequence" in pane
                assert "Prepare an AlphaFold 3 request" in pane
                assert "Prepare a local refold request" in pane
                assert "Read designed sequence" in pane
                assert "Refine geometry" in pane
                assert "Diversify variants" in pane
                assert "Redesign sequence and side chains" in pane
    assert "127.0.0.1:4187" not in section
    assert '<option value="secondary">Protein secondary structure</option>' in section
    assert 'id="atom-color-mode"' in section
    assert 'id="atom-representation"><option value="ribbons">Ribbons</option>' in section
    assert '<option value="both" selected>Ribbons and atoms</option>' in section
    assert '<option value="role" selected>Structure role</option>' in section
    assert '<p class="atom-legend" data-role-colors>' in section
    assert '<div data-secondary-colors hidden>' in section
    assert '<option value="atoms">Atoms</option>' in section
    assert section.index('value="secondary"') < section.index('value="role"')
    assert "#a9a9a9" in section
    assert "#006400" in section
    assert "#ffa500" in section
    assert "This structure could not be loaded." in section
    assert "This view has no atoms to draw." in section
    assert "The 3D viewer did not load." in section
    assert "hidden-output" not in page
    assert "disease-mark" not in page
    assert "ZZMARK" not in page
    assert "ghost" not in page
    assert "gone" not in page
    assert 'class="axis-panel"' in page
    # The user asked cure wording out of this flow on 2026-10-31, and the closing
    # board is part of it. This pins the absence rather than the sentence that was here.
    assert "cure" not in page.casefold()
    assert page.rindex(">Close</button>") > page.rindex(">Restart Server</button>")
    assert len(catalog) == 2
    assert catalog[0]["disease_chains"] == ["C"]
    assert catalog[0]["target_chains"] == ["C"]
    assert catalog[0]["binder_chains"] == ["A"]
    assert catalog[0]["disease_token"] == catalog[1]["disease_token"]
    assert catalog[0]["complex_token"] != catalog[1]["complex_token"]
    for item in catalog:
        for value in item.values():
            if isinstance(value, str):
                assert "/" not in value
                assert "\\" not in value

    session._ensure()
    try:
        assert session._server is not None
        base = f"http://127.0.0.1:{session._server.server_address[1]}"
        disease_token = str(catalog[0]["disease_token"])
        complex_token = str(catalog[0]["complex_token"])
        with urllib.request.urlopen(f"{base}/structure/{disease_token}", timeout=5) as response:
            assert response.headers["Content-Type"] == "chemical/x-mmcif"
            disease_body = response.read()
        assert disease_body == disease.read_bytes()
        assert b"ZZMARK" in disease_body
        assert b"BBMARK" not in disease_body
        with urllib.request.urlopen(f"{base}/structure/view/{disease_token}", timeout=5) as response:
            assert response.headers.get_content_type() == "application/json"
            view = json.load(response)
        assert view["cif"] == disease_body.decode("utf-8")
        assert isinstance(view["secondary_structure"], list)
        with urllib.request.urlopen(f"{base}/structure/{complex_token}", timeout=5) as response:
            complex_body = response.read()
        assert b"BBMARK" in complex_body
        assert b"ATOM C1 L L C" in complex_body
        with urllib.request.urlopen(f"{base}/viewer/3dmol.js", timeout=5) as response:
            assert response.headers["Content-Type"] == "application/javascript"
            script = response.read()
        if b"3Dmol" not in script:
            raise AssertionError("viewer script did not contain 3Dmol")
        assert session.structure_bytes("../secret") is None
        assert session.structure_bytes("A" * 16) is None
        _expect_missing(f"{base}/structure/not-a-token")
        _expect_missing(f"{base}/structure/abcdef0123456789")
        _expect_missing(f"{base}/structure/view/not-a-token")
        _expect_missing(f"{base}/structure/view/abcdef0123456789")
        session.clear_closing()
        cleared = session.done_page()
        assert "Return to the terminal." in cleared
        assert "Disease structure" not in cleared
        assert session.structure_bytes(disease_token) is None
        _expect_missing(f"{base}/structure/{disease_token}")
        _expect_missing(f"{base}/structure/view/{disease_token}")
    finally:
        session.mark_sent()
        session.close()


def test_structures_noted_before_the_session_clear_on_restart(tmp_path: Path) -> None:
    output, _disease = _prepare(tmp_path, "hidden-output")
    trios = structure_trios(output, entry_id="1EGF", chain="1")
    panel = OptionPanel(lambda _page: {"__nav": ["fresh"]})
    panel.note_structures(trios)
    assert len(panel._pending_structures) == 2
    with pytest.raises(RestartFreshError):
        panel.ask("<p>later</p>")
    panel.prepare_fresh_start()
    assert panel._pending_structures == []

    waiting = OptionPanel(lambda _page: {})
    waiting.note_structures(trios)
    session = BrowserSession(opener=lambda _url: None)
    waiting._session = session
    waiting._flush_structures()
    assert waiting._pending_structures == []
    assert ">Binder</figcaption>" in session.done_page()
    waiting._clear_closing()
    assert "Return to the terminal." in session.done_page()


def test_structures_are_kept_when_the_archive_copy_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    from rfproteina.disease.cli import _save_finished_generations
    from rfproteina.disease.dispatch import GenerationRequest, RunResult
    from rfproteina.disease.lookup import Disease
    from rfproteina.disease.structures import StructureOption

    output, disease = _prepare(tmp_path, "gene_1EGF_A")
    calls = {"n": 0}

    def _boom(*_args: object, **_kwargs: object) -> None:
        calls["n"] += 1
        raise OSError("disk full")

    monkeypatch.setattr("rfproteina.disease.cli.screen_generation", lambda *_args, **_kwargs: None)
    monkeypatch.setattr("rfproteina.disease.cli.save_generation", _boom)
    request = GenerationRequest(
        host="local",
        argv=["rfd4-generate", f"out_dir={output}"],
        local_input=output.parent / "gene_1EGF_A.yaml",
        remote_input="gene_1EGF_A.yaml",
        remote_out_dir="gene_1EGF_A",
    )
    option = StructureOption(
        group="gene",
        accession="P00000",
        entry_id="1EGF",
        chain="A",
        title="fixture",
        predicted=False,
        source="fixture",
    )
    disease_row = Disease(name="Fixture", disease_id="MONDO_0000000")
    lines, screens, trios = _save_finished_generations(
        [RunResult(host="local", argv=list(request.argv), returncode=0)],
        [request],
        [option],
        tmp_path / "kept-out",
        disease_row,
        "protein",
    )
    assert lines == []
    assert screens == []
    assert calls["n"] == 1
    assert len(trios) == 2
    assert trios[0].disease_file.resolve() == disease.resolve()
    assert trios[0].disease_chains == ("C",)
    assert trios[0].binder_chains == ("A",)
    captured = capsys.readouterr()
    assert "Generation archive was not saved for 1EGF chain A: disk full" in captured.out
    assert "hidden-output" not in captured.out

    skipped, _skipped_screens, skipped_trios = _save_finished_generations(
        [RunResult(host="local", argv=list(request.argv), returncode=1)],
        [request],
        [option],
        tmp_path / "kept-out",
        disease_row,
        "protein",
    )
    assert skipped == []
    assert skipped_trios == []
    assert calls["n"] == 1


def test_browser_chooses_screens_only_for_finished_runs_with_samples(tmp_path, monkeypatch, capsys):
    from rfproteina.disease import cli
    from rfproteina.disease.dispatch import GenerationRequest, RunResult
    from rfproteina.disease.lookup import Disease
    from rfproteina.disease.structures import StructureOption

    ready, _ = _prepare(tmp_path, "gene_1EGF_A")
    failed, _ = _prepare(tmp_path, "gene_2EGF_A")
    empty = tmp_path / "gene_3EGF_A"
    (empty / "inference_samples").mkdir(parents=True)
    (empty / "inference_samples" / "unfinished_generated.cif").touch()
    results, requests, options = [], [], []
    for output in (empty, failed, ready):
        argv = ["rfd4-generate", f"out_dir={output}"]
        requests.append(GenerationRequest(
            host="local", argv=argv, local_input=output.with_suffix(".yaml"),
            remote_input=output.name + ".yaml", remote_out_dir=output.name,
        ))
        results.append(RunResult(host="local", argv=argv, returncode=int(output == failed)))
        options.append(StructureOption(
            group="gene", accession="P00000", entry_id=output.name.split("_")[1],
            chain="A", title="fixture", predicted=False, source="fixture",
        ))

    events, validation_runs = [], []

    def choose(directory, kind):
        assert "Generation complete for 1EGF chain A." in capsys.readouterr().out
        events.append(("choose", directory))
        return ("ca_rmsd",)

    def record(directory, kind, option, **kwargs):
        assert kwargs["screen_selection"] == "explicit"
        assert kwargs["screen_methods"] == ("ca_rmsd",)
        events.append(("screen", directory))

    monkeypatch.setattr(cli, "_record_screen", record)
    monkeypatch.setattr(cli, "write_research_traces", lambda directory, **kwargs: events.append(("trace", directory)))
    monkeypatch.setattr(cli, "save_generation", lambda root, directory, **kwargs: directory)
    lines, _, _ = cli._save_finished_generations(
        results, requests, options, tmp_path, Disease(name="Fixture", disease_id="MONDO_0000000"), "protein",
        choose_screens=choose, validation_runs=validation_runs,
    )
    assert events == [("trace", empty), ("choose", ready), ("screen", ready), ("trace", ready)]
    assert validation_runs == [ready]
    assert any("Screening skipped for 3EGF" in line for line in lines)


def _coordinate_cif() -> str:
    lines = [
        "data_fixture",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.auth_asym_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
    ]
    serial = 1
    for asym, count in (("A", 2), ("B", 2)):
        for seq in range(1, count + 1):
            for atom in ("N", "CA", "C", "O"):
                lines.append(
                    f"ATOM {serial} {atom} ALA {asym} 1 {seq} {asym} {float(serial):.3f} 0.000 0.000"
                )
                serial += 1
    return "\n".join(lines) + "\n"


def _record_start(monkeypatch: pytest.MonkeyPatch) -> list[tuple[list[str], Path]]:
    calls: list[tuple[list[str], Path]] = []

    def start(argv: list[str], *, cwd: Path) -> int:
        calls.append((argv, cwd))
        return 4242

    monkeypatch.setattr("rfproteina.disease.ui.start_local", start)
    return calls


def test_an_edited_complex_prepares_a_proteina_sequence_without_starting_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = tmp_path / "complex.cif"
    source.write_text(_coordinate_cif(), encoding="utf-8")
    session = BrowserSession(opener=lambda _url: None)
    session.note_structures([StructureTrio("test", "", source, ("B",), source, ("B",), ("A",))])
    token = _catalog(session.done_page())[0]["complex_token"]
    session._ensure()
    started = _record_start(monkeypatch)
    try:
        assert session._server is not None
        url = f"http://127.0.0.1:{session._server.server_address[1]}/structure/sequence/{token}"
        body = json.dumps({
            "edits": [{"row": 0, "original": [1.0, 0.0, 0.0], "x": 2.0, "y": 0.0, "z": 0.0}],
            "refold": ["af3"],
        }).encode()
        request = urllib.request.Request(url, body, {"Content-Type": "application/json"})
        with urllib.request.urlopen(request, timeout=5) as response:
            assert response.headers.get_content_type() == "text/plain"
            sentence = response.read().decode()
        assert "ready for chain A" in sentence
        assert "generation=inverse_folding" in sentence
        assert "Proteina started, process 4242" in sentence
        assert started and started[0][1].name == "edited-inverse-fold"
        assert "generation=inverse_folding" in started[0][0]
        assert "AlphaFold 3" in sentence
        assert "not started" in sentence
        assert "Users" not in sentence and "\\" not in sentence
        folder = source.parent / "edited-inverse-fold"
        text = (folder / "inverse_folding.yaml").read_text(encoding="utf-8")
        assert "C_CRDGRP" in text and "C_SEQ" in text
        assert "generation=inverse_folding" in (folder / "command.txt").read_text(encoding="utf-8")
        waiting = urllib.request.Request(
            url, json.dumps({"action": "read"}).encode(), {"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(waiting, timeout=5) as response:
            assert "No designed sequence yet" in response.read().decode()
        generated = folder / "run" / "inference_samples" / "binder_0" / "binder_0_generated.cif"
        generated.parent.mkdir(parents=True)
        generated.write_text(
            "data_gen\n"
            "_entity_poly.entity_id A\n"
            "_entity_poly.type polypeptide(L)\n"
            "_entity_poly.pdbx_strand_id A\n"
            "_entity_poly.pdbx_seq_one_letter_code_can ACDE\n",
            encoding="utf-8",
        )
        found = urllib.request.Request(
            url, json.dumps({"action": "read"}).encode(), {"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(found, timeout=5) as response:
            read = response.read().decode()
        assert "Designed sequence for chain A" in read and "ACDE" in read
        fasta = (folder / "refold" / "edited.fasta").read_text(encoding="utf-8")
        assert "ACDE" in fasta and "design" in fasta
        refused = urllib.request.Request(
            url,
            json.dumps({"edits": [{"row": 0, "original": [1.0, 0.0, 0.0], "x": 2.0, "y": 0.0, "z": 0.0}], "refold": ["nope"]}).encode(),
            {"Content-Type": "application/json"},
        )
        with pytest.raises(urllib.error.HTTPError) as rejected:
            urllib.request.urlopen(refused, timeout=5)
        assert rejected.value.code == 422
    finally:
        session.mark_sent()
        session.close()


def test_added_atoms_are_written_after_the_existing_coordinates(tmp_path: Path) -> None:
    source = tmp_path / "complex.cif"
    source.write_text(_coordinate_cif(), encoding="utf-8")
    _kind, data = export_atom_edits(
        source.read_bytes(),
        {"additions": [{
            "element": "C", "name": "CB", "chain": "A", "seq": 1, "comp": "ALA",
            "x": 9.5, "y": 1.25, "z": -0.5,
        }]},
    )
    text = data.decode()
    assert text.count("ATOM") == 17
    assert "CB" in text and "9.500" in text and "1.250" in text
    refused = {"additions": [{"element": "carbon", "name": "CB", "chain": "A", "seq": 1, "comp": "ALA", "x": 1, "y": 2, "z": 3}]}
    with pytest.raises(ValueError, match="cannot be written"):
        export_atom_edits(source.read_bytes(), refused)


def test_folding_tools_use_a_finished_proteina_sequence(tmp_path: Path) -> None:
    source = tmp_path / "complex.cif"
    source.write_text(_coordinate_cif(), encoding="utf-8")
    session = BrowserSession(opener=lambda _url: None)
    session.note_structures([StructureTrio("test", "", source, ("B",), source, ("B",), ("A",))])
    session.done_page()
    before = session.run_results_action("results-fasta")
    assert "No binder sequence could be read" in before
    generated = source.parent / "edited-inverse-fold" / "run" / "inference_samples" / "binder_0"
    generated.mkdir(parents=True)
    (generated / "binder_0_generated.cif").write_text(
        "data_gen\n"
        "_entity_poly.entity_id A\n"
        "_entity_poly.type polypeptide(L)\n"
        "_entity_poly.pdbx_strand_id A\n"
        "_entity_poly.pdbx_seq_one_letter_code_can ACDE\n",
        encoding="utf-8",
    )
    after = session.run_results_action("results-fasta")
    assert "4 residues" in after
    assert "ACDE" in session._payload
    session.close()


def test_a_finished_complex_prepares_partial_diffusion_and_in_model_repack(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = tmp_path / "complex.cif"
    source.write_text(_coordinate_cif(), encoding="utf-8")
    session = BrowserSession(opener=lambda _url: None)
    session.note_structures([StructureTrio("test", "", source, ("B",), source, ("B",), ("A",))])
    token = _catalog(session.done_page())[0]["complex_token"]
    session._ensure()
    _record_start(monkeypatch)
    try:
        assert session._server is not None
        url = f"http://127.0.0.1:{session._server.server_address[1]}/structure/refine/{token}"
        for mode, marker in (
            ("refine", "partial_t_backbone=0.8"),
            ("diversify", "partial_t_backbone=0.3"),
        ):
            request = urllib.request.Request(
                url, json.dumps({"mode": mode}).encode(), {"Content-Type": "application/json"},
            )
            with urllib.request.urlopen(request, timeout=5) as response:
                sentence = response.read().decode()
            assert marker in sentence and "partial_t_latent" in sentence
            assert "Proteina started, process 4242" in sentence
            assert "Users" not in sentence and "\\" not in sentence
        folder = source.parent / "post-design"
        assert (folder / "structure.cif").is_file()
        refine_yaml = (folder / "partial-refine.yaml").read_text(encoding="utf-8")
        assert "sel('B')" in refine_yaml and "sel('A')" not in refine_yaml
        assert "inputs=partial-refine.yaml" in (folder / "refine-command.txt").read_text(encoding="utf-8")
        assert "out_dir=partial-diversify" in (folder / "diversify-command.txt").read_text(encoding="utf-8")
        repack = urllib.request.Request(
            url, json.dumps({"mode": "sequence"}).encode(), {"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(repack, timeout=5) as response:
            sentence = response.read().decode()
        assert "generation=inverse_folding" in sentence
        assert (source.parent / "edited-inverse-fold" / "inverse_folding.yaml").is_file()
        refused = urllib.request.Request(
            url, b'{"mode":"pack"}', {"Content-Type": "application/json"},
        )
        with pytest.raises(urllib.error.HTTPError) as rejected:
            urllib.request.urlopen(refused, timeout=5)
        assert rejected.value.code == 422
    finally:
        session.mark_sent()
        session.close()
