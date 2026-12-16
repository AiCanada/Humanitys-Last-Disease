"""Synthetic file contracts for the EPA httk saved reader. No worker or scientific evidence."""

import hashlib
import json

import pytest

from rfproteina.disease import (
    httk,
    httk_identity,
    httk_quality,
    httk_review,
    mcp_api,
    screen,
    screen_decisions,
    screen_panel,
    screen_selection,
)
from rfproteina.disease.corpus_provenance import declare

_MANIFEST = "httk_review.json"
_RESULTS = "httk_results.json"
_TABLE = "ligand_candidates.tsv"
_NAMES = ("candidate_a", "candidate_b")
_SMILES = ("CC(=O)Nc1ccc(O)cc1", "Cn1c(=O)c2c(ncn2C)n(C)c1=O")
_INDEX = {
    ("103-90-2", "DTXSID2020006"): "RZVAJINKPMORJF-UHFFFAOYSA-N",
    ("58-08-2", "DTXSID0020232"): "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
}


def _write(path, value):
    path.write_bytes(json.dumps(value).encode())


@pytest.fixture
def archive(tmp_path, monkeypatch):
    chem = pytest.importorskip("rdkit.Chem")

    def unexpected(*args, **kwargs):
        pytest.fail("The saved reader reached the simulation path")

    monkeypatch.setattr(httk, "measure", unexpected)
    monkeypatch.setattr(httk, "_run", unexpected)
    monkeypatch.setattr(httk, "asset_available", lambda: True)
    monkeypatch.setattr(httk_identity, "load_index", lambda: _INDEX.copy())
    monkeypatch.setattr(httk_quality, "load_index", lambda: {})
    monkeypatch.setattr(screen, "_sample_measurements", lambda *args, **kwargs: ([], [], []))
    _write(tmp_path / "generation.json", {"binder_kind": "ligand"})
    samples = tmp_path / "inference_samples"
    samples.mkdir()
    table = ["candidate_id\tsmiles"]
    candidates = {}
    members = []
    for name, smiles, ((cas, dtxsid), key) in zip(_NAMES, _SMILES, _INDEX.items(), strict=True):
        (samples / f"{name}_generated.cif").write_bytes(f"data_{name}\n".encode())
        candidates[name] = {"cas": cas, "dtxsid": dtxsid}
        table.append(f"{name}\t{smiles}")
        graph = chem.MolToSmiles(chem.MolFromSmiles(smiles), isomericSmiles=True)
        members.append({
            "candidate_id": name, "cas": cas, "dtxsid": dtxsid, "reference_inchikey": key,
            "compound_id": "smiles_sha256_" + hashlib.sha256(graph.encode()).hexdigest(),
            "status": "reported", "p05": 0.0, "median": 0.1, "p95": 0.2,
            "human_in_vitro": {
                "clint_ul_min_per_million_hepatocytes": 1.0, "clint_reference": "Paini 2020",
                "fraction_unbound_plasma": 0.5, "fraction_unbound_plasma_reference": "Paini 2020",
            },
        })
    (tmp_path / _TABLE).write_bytes(("\n".join(table) + "\n").encode())
    _write(tmp_path / _MANIFEST, {"scenario": httk.SCENARIO, "candidates": candidates})
    report = {
        "method": httk.METHOD, "endpoint": httk.ENDPOINT, "unit": httk.UNIT, "scenario": httk.SCENARIO,
        "reference_intake_mg_kg_day": 1, "scope": "run", "status": "reported", "attempted": 2, "reported": 2,
        "members": members, "provider": dict(httk.PROVIDER), "corpus_provenance": declare(httk.METHOD),
        "manifest_sha256": hashlib.sha256((tmp_path / _MANIFEST).read_bytes()).hexdigest(),
    }
    _write(tmp_path / _RESULTS, report)
    return report


def _plan(root, example=None):
    choice, = screen_selection.plan(root, "ligand", example=example, available={httk.METHOD_ID: True})
    return choice


def _reject(root, example):
    choice = _plan(root, example)
    assert not choice.applicable and not choice.recommended
    result = httk_review.read(root, example)
    assert result["status"] == "untested" and not result.get("members")


def _partial(root, report, blocker="httk_human_inputs_unavailable"):
    row = report["members"][1]
    for field in ("p05", "median", "p95", "human_in_vitro"):
        del row[field]
    row.update(status="untested", blocker=blocker)
    report.update(status="partial", reported=1)
    _write(root / _RESULTS, report)


def _folder(root):
    return screen.screen_generation(root, binder_kind="ligand", target_id="", screen_methods=[httk.METHOD_ID])


def _panel(root, name):
    candidate, = (item for item in screen_panel.candidates_for(root) if item.example_id == name)
    result, = screen_panel.run(root, candidate.key, "explicit", (httk.METHOD_ID,))
    assert result["id"] == httk.METHOD_ID
    return result


@pytest.fixture
def quality_record(tmp_path, archive, monkeypatch):
    _partial(tmp_path, archive)
    first, second = _INDEX
    assays = {
        first: ("1", "Paini 2020", "0.05", "0.5", "Paini 2020"),
        second: ("1,0,2,0.051", "Paini 2020", "", "0.5", "Paini 2020"),
    }
    monkeypatch.setattr(httk_quality, "load_index", assays.copy)
    _folder(tmp_path)
    return json.loads((tmp_path / "screen.json").read_bytes())


def _assert_recorded_quality(record, expected):
    assert screen_decisions.recorded(record) == expected
    public = mcp_api._verdict(record, include_record=True)
    for view in (public, public["record"]):
        assert view["method_selection"].get("candidate_decisions", {}) == expected


def test_input_quality_is_separate_from_simulation_status_in_folder_and_panel(tmp_path, quality_record):
    key = httk.METHOD_ID
    selection = quality_record["method_selection"]
    report = selection["prepared_measurements"][key]
    rows = selection["candidate_decisions"][key]
    assert report["status"] == "partial" and report["reported"] == 1
    assert [(r["candidate_id"], r["decision"]) for r in rows] == [(_NAMES[0], "pass"), (_NAMES[1], "fail")]
    assert all(r["basis"] == "approved" and r["endpoint"] == "httk_input_quality" for r in rows)
    assert "0.05" in rows[0]["reason"] and "0.051" in rows[1]["reason"]
    _assert_recorded_quality(quality_record, {key: rows})
    for i, name in enumerate(_NAMES):
        result = _panel(tmp_path, name)
        measurement = result["measurement"]
        assert result["status"] == measurement["status"] == ("reported" if i == 0 else "untested")
        assert measurement["members"] == [report["members"][i]]
        if i == 1:
            assert measurement["members"][0]["blocker"] == "httk_human_inputs_unavailable"
            assert "median" not in measurement["members"][0]
        decisions = result["candidate_decisions"]
        assert decisions == [rows[i]]
        assert screen_decisions.replay(key, measurement, decisions, example=name) == decisions
        assert not screen_decisions.replay(key, measurement, decisions, example=_NAMES[1 - i])
        assert not screen_decisions.replay(key, report, rows, example=name)


@pytest.mark.parametrize("missing", ["assays", "identity", "second_assay"])
def test_unavailable_evidence_never_inherits_a_previous_input_quality_call(quality_record, monkeypatch, missing):
    key = httk.METHOD_ID
    report = quality_record["method_selection"]["prepared_measurements"][key]
    assert screen_decisions.recorded(quality_record)[key][1]["decision"] == "fail"

    def unavailable():
        raise httk_identity.IdentityReferenceError("httk_identity_reference_unavailable")

    if missing == "identity":
        monkeypatch.setattr(httk_identity, "load_index", unavailable)
    else:
        assays = httk_quality.load_index() if missing == "second_assay" else {}
        assays.pop(tuple(_INDEX)[1], None)
        monkeypatch.setattr(httk_quality, "load_index", assays.copy)
    rows = screen_decisions.evaluate(key, report)
    assert [row["decision"] for row in rows] == ["pass" if missing == "second_assay" else "undecided", "undecided"]
    assert rows[1]["basis"] == "none" and rows[1]["endpoint"] == httk_quality.ENDPOINT
    _assert_recorded_quality(quality_record, {})


@pytest.mark.parametrize("edit", ["reference_key", "missing_report", "outcome", "endpoint", "wrong_scope"])
def test_stale_input_quality_records_cannot_be_replayed(quality_record, edit):
    key = httk.METHOD_ID
    selection = quality_record["method_selection"]
    assert screen_decisions.recorded(quality_record)[key][0]["decision"] == "pass"
    if edit == "reference_key":
        members = selection["prepared_measurements"][key]["members"]
        members[1]["reference_inchikey"] = members[0]["reference_inchikey"]
    elif edit == "missing_report":
        del selection["prepared_measurements"][key]
    elif edit == "outcome":
        selection["candidate_decisions"][key][1]["decision"] = "pass"
    elif edit == "endpoint":
        selection["candidate_decisions"][key][0]["endpoint"] = httk.ENDPOINT
    else:
        selection["candidate_id"] = _NAMES[0]
    _assert_recorded_quality(quality_record, {})


@pytest.mark.parametrize("partial", [False, True])
def test_folder_replays_and_attests_inputs_without_running_the_provider(tmp_path, archive, partial):
    if partial:
        _partial(tmp_path, archive)
    record = _folder(tmp_path)
    saved = json.loads((tmp_path / "screen.json").read_bytes())
    for document in (record, saved):
        selection = document["method_selection"]
        choice, = selection["choices"]
        assert choice["operation"] == "native_result_reader" and choice["recommended"]
        assert selection["attempted"] == [httk.METHOD_ID]
        assert selection["prepared_measurements"][httk.METHOD_ID] == archive
        inputs = {item["file"]: item for item in document["inputs"]}
        for name in (_MANIFEST, _RESULTS, _TABLE):
            data = (tmp_path / name).read_bytes()
            assert inputs[name]["bytes"] == len(data)
            assert inputs[name]["digest"] == hashlib.sha256(data).hexdigest()[:16]
        assert httk.MANIFEST not in inputs


def test_panel_projects_both_members_without_replacing_the_folder_record(tmp_path, archive):
    _partial(tmp_path, archive)
    _folder(tmp_path)
    original = (tmp_path / "screen.json").read_bytes()
    for name, member in zip(_NAMES, archive["members"], strict=True):
        result = _panel(tmp_path, name)
        report = result["measurement"]
        assert result["status"] == report["status"] == member["status"]
        assert report["scope"] == "candidate" and report["attempted"] == 1
        assert report["manifest_sha256"] == archive["manifest_sha256"]
        assert report["members"] == [member]
        if member["status"] == "untested":
            assert report["reported"] == 0 and report["blocker"] == "httk_no_usable_results"
            assert "provider" not in report
        else:
            assert report["reported"] == 1 and report["provider"] == archive["provider"]
    assert (tmp_path / "screen.json").read_bytes() == original


@pytest.mark.parametrize("filename, limit", [
    (_MANIFEST, httk.MAX_MANIFEST_BYTES), (_RESULTS, httk_review.MAX_RESULT_BYTES),
])
def test_review_attestation_honors_the_same_size_limit_as_the_reader(tmp_path, archive, monkeypatch, filename, limit):
    generic = screen._file_digest

    def digest(path):
        assert path.name not in (_MANIFEST, _RESULTS)
        return generic(path)

    monkeypatch.setattr(screen, "_file_digest", digest)
    path = tmp_path / filename
    data = path.read_bytes().ljust(limit, b" ")
    path.write_bytes(data)
    if filename == _MANIFEST:
        archive["manifest_sha256"] = hashlib.sha256(data).hexdigest()
        _write(tmp_path / _RESULTS, archive)
    assert httk_review.read(tmp_path) == archive
    path.write_bytes(data + b" ")
    _reject(tmp_path, None)
    _reject(tmp_path, _NAMES[0])
    _folder(tmp_path)
    saved = json.loads((tmp_path / "screen.json").read_bytes())
    item, = (entry for entry in saved["inputs"] if entry["file"] == filename)
    assert item == {"file": filename, "bytes": limit + 1, "digest": "httk_review_size_limit"}
    assert httk.METHOD_ID in saved["method_selection"]["skipped"]
    assert httk.METHOD_ID not in saved["method_selection"]["prepared_measurements"]


@pytest.mark.parametrize("surface", ["folder", "panel"])
def test_replacing_review_with_compute_manifest_after_selection_never_runs_provider(
    tmp_path, archive, monkeypatch, surface,
):
    plan = screen_selection.execution_plan

    def swap_after_plan(*args, **kwargs):
        choices, selected = plan(*args, **kwargs)
        choice, = choices
        assert choice.applicable and choice.method.operation == "native_result_reader"
        assert selected == (httk.METHOD_ID,)
        (tmp_path / _RESULTS).unlink()
        (tmp_path / _MANIFEST).rename(tmp_path / httk.MANIFEST)
        return choices, selected

    monkeypatch.setattr(screen_selection, "execution_plan", swap_after_plan)
    if surface == "folder":
        report = _folder(tmp_path)["method_selection"]["prepared_measurements"][httk.METHOD_ID]
    else:
        report = _panel(tmp_path, _NAMES[0])["measurement"]
    assert report == {"status": "untested", "blocker": "httk_record_invalid"}


@pytest.mark.parametrize("missing", ["structure", "nomination"])
def test_incomplete_generation_match_blocks_folder_but_preserves_matched_candidate(tmp_path, archive, missing):
    samples = tmp_path / "inference_samples"
    if missing == "structure":
        (samples / f"{_NAMES[1]}_generated.cif").unlink()
        unmatched = _NAMES[1]
    else:
        (samples / "foreign_generated.cif").write_bytes(b"data_foreign\n")
        unmatched = "foreign"
    _reject(tmp_path, None)
    _reject(tmp_path, unmatched)
    result = _panel(tmp_path, unmatched)
    assert result["status"] == "inapplicable" and "measurement" not in result
    assert _panel(tmp_path, _NAMES[0])["measurement"]["members"] == [archive["members"][0]]


@pytest.mark.parametrize("partial", [False, True])
def test_recommended_reader_validates_the_batch_before_projecting_members(tmp_path, archive, partial):
    if partial:
        _partial(tmp_path, archive)
    for example in (None, *_NAMES):
        choice = _plan(tmp_path, example)
        assert choice.applicable and choice.recommended
        assert choice.method.operation == "native_result_reader"
        expected = archive.copy()
        if example is not None:
            member = archive["members"][_NAMES.index(example)]
            expected.update(scope="candidate", attempted=1, members=[member], status=member["status"])
            if member["status"] == "reported":
                expected.update(reported=1)
            else:
                expected.pop("provider")
                expected.update(reported=0, blocker="httk_no_usable_results")
        saved = httk_review.read(tmp_path, example)
        assert saved == expected == mcp_api._httk_view(saved)
    _reject(tmp_path, "unknown")


@pytest.mark.parametrize("filename", [_MANIFEST, _RESULTS, _TABLE])
def test_missing_or_replaced_review_input_never_starts_a_simulation(tmp_path, archive, filename):
    assert _plan(tmp_path).recommended
    path = tmp_path / filename
    path.unlink()
    _reject(tmp_path, None)
    path.write_bytes(b"{")
    _reject(tmp_path, None)


def test_save_and_compute_inputs_cannot_be_mixed(tmp_path, archive):
    (tmp_path / httk.MANIFEST).write_bytes((tmp_path / _MANIFEST).read_bytes())
    _reject(tmp_path, None)
    _reject(tmp_path, _NAMES[0])
    (tmp_path / _RESULTS).unlink()
    (tmp_path / _MANIFEST).unlink()
    manual = _plan(tmp_path)
    assert manual.applicable and not manual.recommended and manual.method.operation == "compute"


@pytest.mark.parametrize("filename", [_MANIFEST, _RESULTS])
def test_duplicate_keys_rejected_even_with_matching_manifest_digest(tmp_path, archive, filename):
    path = tmp_path / filename
    path.write_bytes(b'{"scenario":"other",' + path.read_bytes()[1:])
    if filename == _MANIFEST:
        archive["manifest_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        _write(tmp_path / _RESULTS, archive)
    _reject(tmp_path, None)


@pytest.mark.parametrize("filename", [_MANIFEST, _RESULTS])
def test_identical_bytes_behind_a_link_are_not_a_local_review_file(tmp_path, archive, filename):
    path = tmp_path / filename
    target = tmp_path / "copy.json"
    target.write_bytes(path.read_bytes())
    path.unlink()
    try:
        path.symlink_to(target)
    except OSError:
        pytest.skip("Symlinks unavailable")
    _reject(tmp_path, None)


def test_missing_local_identity_reference_prevents_a_new_review(tmp_path, archive, monkeypatch):
    def unavailable():
        raise httk_identity.IdentityReferenceError("httk_identity_reference_unavailable")

    monkeypatch.setattr(httk_identity, "load_index", unavailable)
    _reject(tmp_path, None)


@pytest.mark.parametrize("change", ["missing", "extra", "duplicate", "foreign", "graph"])
def test_bad_second_nomination_also_blocks_the_first(tmp_path, archive, change):
    path = tmp_path / _TABLE
    header, first, second = path.read_text().splitlines()
    others = {
        "missing": [], "extra": [second, "foreign\tCCO"], "duplicate": [second, second],
        "foreign": ["foreign\t" + _SMILES[1]], "graph": [_NAMES[1] + "\tCCO"],
    }
    path.write_text("\n".join([header, first, *others[change]]) + "\n")
    _reject(tmp_path, None)
    _reject(tmp_path, _NAMES[0])


@pytest.mark.parametrize(("part", "changes"), [
    ("report", {"method": "epa_httk_human_css_v1"}), ("report", {"manifest_sha256": "0" * 64}),
    ("report", {"scope": "candidate"}), ("report", {"scenario": "other"}), ("report", {"unit": "nM"}),
    ("report", {"reference_intake_mg_kg_day": True}), ("report", {"corpus_provenance": {}}),
    ("report", {"status": "partial"}), ("report", {"reported": 1}), ("report", {"attempted": 2.0}),
    ("report", {"blocker": "httk_worker_failed"}), ("report", {"unexpected": 1}),
    ("provider", {"version": "other"}), ("provider", {"in_vitro_uncertainty": 0}),
    ("provider", {"extra": True}), ("member", {"candidate_id": "foreign"}),
    ("member", {"candidate_id": _NAMES[0]}), ("member", {"reference_inchikey": next(iter(_INDEX.values()))}),
    ("member", {"compound_id": "smiles_sha256_" + "0" * 64}), ("member", {"cas": "103-90-2"}),
    ("member", {"status": "untested"}), ("member", {"blocker": "httk_human_inputs_unavailable"}),
    ("member", {"p05": False}), ("member", {"p05": -1}), ("member", {"median": "0.1"}),
    ("member", {"p95": float("nan")}), ("member", {"p95": float("inf")}), ("member", {"median": 0.3}),
    ("member", {"extra": 0}), ("assays", {"fraction_unbound_plasma": True}),
    ("assays", {"clint_reference": "unknown"}), ("assays", {"extra": False}),
])
def test_edited_report_is_not_repaired_by_projection(tmp_path, archive, part, changes):
    other = archive["members"][1]
    target = {"report": archive, "provider": archive["provider"], "member": other, "assays": other["human_in_vitro"]}
    target[part].update(changes)
    _write(tmp_path / _RESULTS, archive)
    _reject(tmp_path, None)
    _reject(tmp_path, _NAMES[0])


@pytest.mark.parametrize("blocker", ["httk_worker_failed", "httk_simulation_failed", "httk_invalid_draws", "other"])
def test_worker_errors_are_not_completed_input_unavailability(tmp_path, archive, blocker):
    _partial(tmp_path, archive, blocker)
    _reject(tmp_path, None)
    _reject(tmp_path, _NAMES[0])


@pytest.mark.parametrize("fault", ["bool_count", "unexpected_score", "missing_member"])
def test_malformed_partial_result_cannot_be_sliced(tmp_path, archive, fault):
    _partial(tmp_path, archive)
    if fault == "bool_count":
        archive["reported"] = True
    elif fault == "unexpected_score":
        archive["members"][1]["p05"] = 0
    else:
        archive.update(members=archive["members"][:1], status="reported", attempted=1)
    _write(tmp_path / _RESULTS, archive)
    _reject(tmp_path, _NAMES[0])
