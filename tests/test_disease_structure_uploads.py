"""Exercise file selection and the browser's import handoff without live services."""

import re
from pathlib import Path

import pytest

from rfproteina.disease import cli, sources, ui
from rfproteina.disease.structure_csv import csv_structure_options


def _post(directory, parts):
    body = bytearray()
    for field, name, data in parts:
        filename = f'; filename="{name}"' if name is not None else ""
        body.extend(f'--upload\r\nContent-Disposition: form-data; name="{field}"{filename}\r\n\r\n'.encode())
        body.extend(data + b"\r\n")
    body.extend(b"--upload--\r\n")
    return ui.parse_submission(bytes(body), "multipart/form-data; boundary=upload", directory)


def test_multiple_files_and_csv_round_trip_through_retries_and_flags(tmp_path):
    page = ui.render_options(ui.OptionForm(), include_saved_results=False)
    assert 'name="target_structure" accept=".pdb,.cif,.PDB,.CIF" multiple' in page
    assert 'type="file" name="structures_csv"' in page
    files = _post(
        tmp_path,
        [
            ("target_structure", "sample.cif", b"data_A\n"),
            ("target_structure", "sample.cif", b"data_B\n"),
            ("target_structure", "model.PDB", b"HEADER mixed\n"),
            ("target_structure", None, b"previous.cif"),
            ("structures_csv", "entries.csv", b"ID,comment\n1YCR,ok\n"),
            ("structures_csv", None, b"previous.csv"),
        ],
    )
    form = ui.form_from_fields(files)
    assert [Path(p).read_bytes() for p in form.target_structures] == [b"data_A\n", b"data_B\n", b"HEADER mixed\n"]
    assert ui.draft_from_fields(files).target_structures == form.target_structures
    assert form.structures_csv == str(tmp_path / "entries.csv")
    saved = ui.render_options(form, include_saved_results=False)
    assert saved.count('type="hidden" name="target_structure"') == 3
    assert saved.count('type="hidden" name="structures_csv"') == 1
    args = cli.build_parser().parse_args(ui.to_argv(form))
    restored = ui._form_from_namespace(args)
    assert restored.target_structures == form.target_structures
    assert restored.structures_csv == form.structures_csv
    cleared = ui.form_from_fields({**files, "clear_target_structure": ["yes"], "clear_structures_csv": ["yes"]})
    assert not cleared.target_structures and cleared.structures_csv is None


def test_empty_file_inputs_retain_prior_selection(tmp_path):
    fields = _post(
        tmp_path,
        [
            ("target_structure", "", b""),
            ("target_structure", None, b"first.cif"),
            ("target_structure", None, b"second.pdb"),
        ],
    )
    assert ui.form_from_fields(fields).target_structures == ("first.cif", "second.pdb")
    with pytest.raises(ValueError, match="wrong.txt"):
        ui.form_from_fields({"target_structure": ["valid.cif", "wrong.txt"]})


def test_sanitized_upload_names_keep_their_extensions(tmp_path):
    first = ui.save_upload(tmp_path, "模型.cif", b"data_one")
    second = ui.save_upload(tmp_path, "構造.cif", b"data_two")
    assert first.name == "upload.cif" and second.name == "upload-2.cif"
    assert first.read_bytes() == b"data_one" and second.read_bytes() == b"data_two"


def test_csv_requests_deduplicate_aliases_and_preserve_explicit_fragments(tmp_path):
    path = tmp_path / "list.CSV"
    path.write_text("ID\n1YCR\nP00533\naf-p00533-f1\nAF-P00533-F2\nP00533-4\n", encoding="utf-8")
    rows = csv_structure_options(path)
    assert [row.entry_id for row in rows] == ["1YCR", "AF-P00533-F1", "AF-P00533-F2", "AF-P00533-4-F1"]
    assert rows[0].source == "rcsb" and not rows[0].methodology_known
    assert all(row.predicted and row.source == "alphafold" for row in rows[1:])
    assert rows[-1].accession == "P00533-4"


@pytest.mark.parametrize("invalid", [b"invalid", b"???"])
def test_invalid_csv_can_be_replaced_without_losing_other_uploads(tmp_path, invalid):
    rejected = b"ID\n1YCR\n" + invalid + b"\n"
    fields = _post(
        tmp_path,
        [
            ("target_structure", "local.cif", b"data_A\n"),
            ("structures_csv", "list.csv", rejected),
        ],
    )
    with pytest.raises(ValueError, match="row 3"):
        ui.form_from_fields(fields)
    draft = ui.draft_from_fields(fields)
    assert draft.target_structures == (str(tmp_path / "local.cif"),)
    updated = _post(
        tmp_path,
        [
            ("target_structure", None, draft.target_structure.encode()),
            ("structures_csv", None, draft.structures_csv.encode()),
            ("structures_csv", "list.csv", b"ID\n1YCR\n"),
        ],
    )
    corrected = ui.form_from_fields(updated)
    assert corrected.target_structures == draft.target_structures
    assert corrected.structures_csv != draft.structures_csv
    assert Path(draft.structures_csv).read_bytes() == rejected
    assert Path(corrected.structures_csv).read_bytes() == b"ID\n1YCR\n"


def test_imported_selection_survives_a_form_retry_without_rechecking_cleared_rows(tmp_path, monkeypatch):
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    fields = _post(tmp_path / "incoming", [("structures_csv", "list.csv", b"Gene ID\nIL17A\n1YCR\n")])
    selections = []

    def exchange(page):
        if 'name="binder_kind"' in page:
            return {**fields, "out_dir": [str(tmp_path / "out")], "binder_kind": ["protein"]}
        assert 'name="pick"' in page and "1ABC" in page and "1YCR" in page
        selections.append(re.findall(r'name="pick" value="(\d+)" checked', page))
        if len(selections) == 1:
            return {"pick": ["2"], "next": ["ask"]}
        if len(selections) == 2:
            return {"next": ["download"]}
        raise cli.DesktopClosedError()

    def unused(*args, **kwargs):
        pytest.fail("Unexpected lookup, download, prompt or job")

    result = cli.main(
        ["--ui"],
        exchange=exchange,
        post=lambda url, query: {"result_set": [{"identifier": "1ABC_A"}]},
        get=lambda url: {"struct": {"title": "Example"}},
        read_json=unused,
        read_line=unused,
        fetch=unused,
        runner=unused,
    )
    assert result == 0
    assert selections == [["1", "2"], ["2"], []]


def test_local_name_cannot_shadow_a_csv_download(tmp_path):
    path = tmp_path / "list.csv"
    path.write_text("1YCR\n", encoding="utf-8")
    local = tmp_path / "1ycr.cif"
    local.write_bytes(b"data_custom\n")
    uploads = cli._read_uploads([local], csv_structure_options(path))
    (row,) = uploads
    assert row.source == "upload" and row.entry_id == row.accession == "1ycr-2"
    assert uploads[row] == (tmp_path / "1ycr-2.cif", b"data_custom\n")
    assert local.is_file()


def test_mixed_imports_without_disease_reach_review_before_any_run(tmp_path, monkeypatch):
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    fields = _post(
        tmp_path / "incoming",
        [
            ("target_structure", "local.cif", b"data_first\n#\n"),
            ("target_structure", "local.pdb", b"HEADER second\n"),
            ("structures_csv", "list.csv", b"ID,ignore\n1ycr,some text\nP00533,other\nAF-P00533-F1,duplicate\n"),
        ],
    )
    out = tmp_path / "out"
    steps, fetched = [], []
    model_url = "https://alphafold.ebi.ac.uk/files/AF-P00533-F1-model_v6.cif"

    def exchange(page):
        if 'name="binder_kind"' in page:
            if steps == ["landing", "choose"]:
                assert page.count('type="hidden" name="target_structure"') == 2
                assert 'type="hidden" name="structures_csv"' in page
                assert 'name="__nav" value="forward"' in page
                steps.append("forward")
                return {"__nav": ["forward"]}
            steps.append("landing")
            return {**fields, "out_dir": [str(out)], "binder_kind": ["protein"]}
        if 'name="pick"' in page:
            steps.append("choose")
            assert not fetched
            assert not (out / "uploads").exists()
            assert page.count('type="checkbox" name="pick"') == 4
            assert "1YCR" in page and "AF-P00533-F1" in page
            if steps == ["landing", "choose"]:
                assert 'name="__nav" value="back"' in page
                return {"__nav": ["back"]}
            return {"pick": ["1", "2", "3", "4"]}
        assert 'name="generate_with"' in page and 'name="generations_per_structure"' in page
        steps.append("review")
        return {"accept": ["count"], "generations_per_structure": ["0"]}

    def read(url):
        fetched.append(url)
        return b"data_test\n#\n"

    def metadata(url):
        fetched.append(url)
        return [{"entryId": "AF-P00533-F1", "cifUrl": model_url}]

    def fetch(row):
        return sources.fetch_structure_cif(row, read=read, read_json=metadata)

    def unused(*args, **kwargs):
        pytest.fail("Unexpected live lookup, terminal prompt or job")

    lookups = []

    def public_entities(url, payload):
        assert url == "https://data.rcsb.org/graphql"
        assert payload["variables"] == {"ids": ["1YCR"]}
        lookups.append("1YCR")
        return {"data": {"entries": [{"rcsb_id": "1YCR", "polymer_entities": []}]}}

    def annotations(url):
        assert url == "https://alphafold.ebi.ac.uk/api/kinase-annotations/P00533?confidence_threshold=high"
        lookups.append("P00533")
        return {"results": []}

    result = cli.main(
        ["--ui"],
        exchange=exchange,
        post=public_entities,
        get=unused,
        read_json=annotations,
        read_line=unused,
        fetch=fetch,
        runner=unused,
    )
    assert result == 0
    assert lookups == ["1YCR", "P00533"]
    assert steps == ["landing", "choose", "forward", "choose", "review"]
    assert fetched == [
        "https://files.rcsb.org/download/1YCR.cif",
        "https://alphafold.ebi.ac.uk/api/prediction/P00533",
        model_url,
    ]
    assert (out / "protein_local_A.cif").read_bytes() == b"data_first\n#\n"
    assert (out / "uploads" / "local-2.pdb").read_bytes() == b"HEADER second\n"
    assert not list(out.glob("*.annotated.cif"))
