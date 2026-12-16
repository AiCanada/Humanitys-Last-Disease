"""No-signal screens cannot start through current selection or legacy inputs."""

import json

import pytest

from rfproteina.disease import cli, mcp_api, screen_assays, screen_inventory, screen_panel, screen_retirement
from rfproteina.disease import screen_selection as selection

PREVIOUSLY_RETIRED = {
    "ablang2", "tnp_profile", "aggrescan", "instability", "metfrag", "boltz_affinity", "openmm",
    "anarcii", "bindingdb_fingerprint",
}
RETIRED_STANDALONE = {
    "aggrescan3d", "antibody_chemistry", "bindingdb_forest", "canagliflozin_pbpk", "cellprofiler",
    "deepsp", "deepviscosity", "flps", "gtopdb", "hpa", "ligand_dili", "ocular_toxicity_qsar",
    "openantigens", "p2rank", "peptide_rbc_evidence", "pksim", "pmx", "prodigy_affinity", "prolif",
    "propka", "psea", "sequence_diversity", "string_network", "vina_pose",
}


def test_retired_antibody_readers_do_not_probe_the_shared_numbering_provider(tmp_path, monkeypatch):
    from rfproteina.disease import screen_criteria

    probes = []

    def available(provider):
        probes.append(provider)
        return True

    monkeypatch.setattr(screen_inventory, "_provider", available)
    assert screen_inventory.installations({"anarcii"}) == {"anarcii": False}
    assert not probes
    keys = {"anarcii", "antibody_chemistry"}
    assert selection.installations(keys) == dict.fromkeys(keys, False)
    assert not probes
    assert keys.isdisjoint(screen_criteria.RECORDED_REVIEWS)
    assert {"antibody_chemistry", "deepsp", "deepviscosity"}.isdisjoint(selection.METHOD_IDS)
    assert "delphi_psr" in selection.METHOD_IDS
    # Even a legacy attachment and a stale installation cache cannot re-enable this screen.
    (tmp_path / screen_inventory.ATTACHMENT).write_text(json.dumps({
        "anarcii": [{"candidate_id": "old", "endpoint": "numbered", "unit": "positions", "value": 12}],
    }))
    assert selection.plan(tmp_path, "protein", example="old", available={"anarcii": True}) == ()


@pytest.mark.parametrize(("method", "slot"), [
    ("anarcii", "recorded_evidence"),
    ("bindingdb_fingerprint", "recorded_evidence"),
    ("bindingdb_fingerprint", "prepared_measurements"),
    *((key, "recorded_evidence") for key in sorted(RETIRED_STANDALONE & screen_inventory.BY_KEY.keys()
                                                 - screen_retirement.RETIRED_STRUCTURAL)),
    *((key, "prepared_measurements") for key in sorted(screen_retirement.RETIRED_PREPARED - {
        "bindingdb_fingerprint", "flps", "ocular_toxicity_qsar",
    })),
    *((key, "structure_measurements") for key in sorted(screen_retirement.RETIRED_STRUCTURAL)),
])
def test_retired_readings_stay_visible_without_new_decisions(method, slot):
    from rfproteina.disease import screen_decisions

    report = {"method": method, "status": "recorded", "observations": [
        {"candidate_id": "old", "endpoint": "numbered", "unit": "positions", "value": 12,
         "source": screen_inventory.ATTACHMENT},
    ]}
    if slot != "recorded_evidence":
        report = {"method": method, "status": "reported", "samples": [{"candidate_id": "old"}]}
    saved = {"method_selection": {"selected": [method], "attempted": [method], slot: {method: report}}}
    view = mcp_api._verdict(saved, include_record=True)
    # Public views apply method-specific validation and redaction to prepared reports.
    assert screen_decisions.cli_measurement(saved, method) == report
    assert not screen_decisions.from_screen(saved)
    for item in (view, view["record"]):
        if method not in RETIRED_STANDALONE or slot != "prepared_measurements":
            assert screen_decisions.cli_measurement(item, method) == report
        assert method not in screen_decisions.from_screen(item)
        assert method not in screen_decisions.recorded(item)


def test_fingerprint_lookup_cannot_dispatch_as_exact_lookup(tmp_path):
    key = "bindingdb_fingerprint"
    assert {"bindingdb_exact", "bindingdb_chemprop"} <= set(selection.METHOD_IDS)
    assert key not in screen_assays.PURPOSE
    assert key not in screen_assays.MOLECULAR_QUERIES
    assert key not in screen_assays.READERS
    with pytest.raises(ValueError, match="Retired screening methods.*bindingdb_fingerprint"):
        screen_assays._lookup(key, "CCO")
    with pytest.raises(ValueError, match="Retired screening methods.*bindingdb_fingerprint"):
        screen_assays.measure(tmp_path, key, None)


def test_retirement_removes_data_and_compute_screens_from_live_rosters(tmp_path, monkeypatch):
    retired = screen_retirement.RETIRED_METHOD_IDS
    assert retired == PREVIOUSLY_RETIRED | RETIRED_STANDALONE
    assert retired.isdisjoint(selection.METHOD_IDS)
    assert retired.isdisjoint(selection.NATIVE_IDS)
    assert retired.isdisjoint(screen_assays.FILES)
    assert retired.isdisjoint(screen_assays.MOLECULAR_QUERIES | screen_assays.READERS | screen_assays.PURPOSE.keys())
    assert retired.isdisjoint(selection.screen_criteria.CONDITIONAL_REVIEWS | selection.screen_physical.METHODS)
    assert retired.isdisjoint(selection.catalogue_methods.BY_KEY)
    assert retired.isdisjoint(selection._CRITERIA)
    assert {
        "gravy", "openfe", "alchemlyb", "solubility", "plasma_fold", "geometric_fingerprint", "cellgemma",
        "bindingdb_exact", "bindingdb_chemprop", "ligand_ames", "ligand_microsomal_clearance", "ligand_solubility",
        "delphi_psr", "qupkake", "foldseek_search",
    } <= set(selection.METHOD_IDS)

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


@pytest.mark.parametrize("retired", sorted(PREVIOUSLY_RETIRED | RETIRED_STANDALONE))
def test_stale_explicit_request_is_rejected_before_any_screen_starts(tmp_path, monkeypatch, retired):
    (tmp_path / "generation.json").write_text(json.dumps({"binder_kind": "ligand"}))
    samples = tmp_path / "inference_samples"
    samples.mkdir()
    (samples / "binder_0_generated.cif").write_text("data_example\n")
    monkeypatch.setenv("RFD4_MCP_ROOTS", str(tmp_path))

    def no_probe(*_args, **_kwargs):
        pytest.fail("a mixed request must fail before probing even its active methods")

    monkeypatch.setattr(selection, "installations", no_probe)
    request = ["ligand_ames", retired]
    message = rf"Retired screening methods.*{retired}"
    with pytest.raises(ValueError, match=message):
        selection.execution_plan(tmp_path, "ligand", "explicit", request)
    with pytest.raises(ValueError, match=message):
        screen_panel.run(tmp_path, None, "explicit", request)
    with pytest.raises(ValueError, match=message):
        mcp_api.call_tool("run_selected_screens", {"directory": str(tmp_path), "methods": request})
    with pytest.raises(ValueError, match=message):
        mcp_api.screen_directory({"directory": str(tmp_path), "screen_methods": request})


def test_cli_rejects_retired_ids_but_keeps_active_screens():
    parser = cli.build_parser()
    assert parser.parse_args(["--screen-method", "gravy"]).screen_methods == ["gravy"]
    for key in PREVIOUSLY_RETIRED | RETIRED_STANDALONE:
        with pytest.raises(SystemExit) as refused:
            parser.parse_args(["--screen-method", key])
        assert refused.value.code == 2


@pytest.mark.parametrize(("script", "commands"), [
    ("screen_extras", ("prodigy", "cellprofiler", "pksim", "canagliflozin_pbpk", "p2rank", "propka", "openantigens")),
    ("screen_pose_safety", ("vina", "pmx-bar")),
    ("screen_antibody", ("liabilities", "sap", "viscosity")),
])
def test_retired_subcommands_do_not_appear_in_help_or_run(script, commands, capsys):
    from importlib import import_module

    main = import_module(f"scripts.{script}").main
    with pytest.raises(SystemExit) as help_exit:
        main(["--help"])
    assert help_exit.value.code == 0
    help_text = capsys.readouterr().out
    for command in commands:
        assert command not in help_text
        with pytest.raises(SystemExit) as refused:
            main([command])
        assert refused.value.code == 2
        error = capsys.readouterr().err
        assert "was retired" in error or "invalid choice" in error


def test_pose_cli_keeps_the_native_engine_only(capsys, monkeypatch):
    from scripts import screen_pose_safety

    monkeypatch.setattr(screen_pose_safety, "_ifp", lambda args: 0 if args.engine == "native" else 1)
    command = ["ifp", "protein", "ligand"]
    assert screen_pose_safety.main(command) == 0
    assert screen_pose_safety.main([*command, "--engine", "native"]) == 0
    with pytest.raises(SystemExit) as refused:
        screen_pose_safety.main([*command, "--engine", "prolif"])
    assert refused.value.code == 2 and "invalid choice" in capsys.readouterr().err
