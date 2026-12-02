"""No-signal screens cannot start through current selection or legacy inputs."""

import json

import pytest

from rfproteina.disease import cli, mcp_api, screen_assays, screen_inventory, screen_panel, screen_retirement
from rfproteina.disease import screen_selection as selection


def test_retirement_removes_data_and_compute_screens_from_live_rosters(tmp_path, monkeypatch):
    retired = screen_retirement.RETIRED_METHOD_IDS
    assert retired == {"ablang2", "tnp_profile", "aggrescan", "instability", "metfrag", "boltz_affinity", "openmm"}
    assert retired.isdisjoint(selection.METHOD_IDS)
    assert retired.isdisjoint(selection.NATIVE_IDS)
    assert retired.isdisjoint(screen_assays.FILES)
    assert {"aggrescan3d", "gravy", "prodigy_affinity", "openfe"} <= set(selection.METHOD_IDS)

    def no_probe(*_args, **_kwargs):
        pytest.fail("retired providers must not be probed")

    monkeypatch.setattr(screen_inventory, "_provider", no_probe)
    monkeypatch.setattr(selection, "_modules", no_probe)
    assert selection.installations(set(retired)) == dict.fromkeys(retired, False)
    assert selection.plan(tmp_path, "protein", available=dict.fromkeys(retired, True)) == ()
    stale = selection.Choice(selection.Method("openmm", "OpenMM", (), (), "historical", "historical"),
                             True, True, True, "from an older roster")
    assert selection.select((stale,), "recommended") == ()
    assert selection.select((stale,), "all_installed") == ()
    for key in retired:
        assert screen_assays.safe_measure(tmp_path, key, None)["blocker"] == "retired_no_signal"


def test_stale_explicit_request_is_rejected_before_any_screen_starts(tmp_path, monkeypatch):
    (tmp_path / "generation.json").write_text(json.dumps({"binder_kind": "ligand"}))
    samples = tmp_path / "inference_samples"
    samples.mkdir()
    (samples / "binder_0_generated.cif").write_text("data_example\n")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))

    def no_probe(*_args, **_kwargs):
        pytest.fail("a mixed request must fail before probing even its active methods")

    monkeypatch.setattr(selection, "installations", no_probe)
    request = ["ligand_ames", "metfrag"]
    with pytest.raises(ValueError, match=r"Retired screening methods.*metfrag"):
        selection.execution_plan(tmp_path, "ligand", "explicit", request)
    with pytest.raises(ValueError, match=r"Retired screening methods.*metfrag"):
        screen_panel.run(tmp_path, None, "explicit", request)
    with pytest.raises(ValueError, match=r"Retired screening methods.*metfrag"):
        mcp_api.call_tool("run_selected_screens", {"directory": str(tmp_path), "methods": request})
    with pytest.raises(ValueError, match=r"Retired screening methods.*metfrag"):
        mcp_api.screen_directory({"directory": str(tmp_path), "screen_methods": request})


def test_cli_rejects_retired_ids_but_keeps_active_screens():
    parser = cli.build_parser()
    assert parser.parse_args(["--screen-method", "gravy"]).screen_methods == ["gravy"]
    with pytest.raises(SystemExit) as refused:
        parser.parse_args(["--screen-method", "boltz_affinity"])
    assert refused.value.code == 2
