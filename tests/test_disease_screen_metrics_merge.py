"""Check the join between generation and evaluation metrics using synthetic rows."""

from __future__ import annotations

from pathlib import Path

from rfproteina.disease.screen import (
    _ABSENT,
    _design_join_key,
    _metrics_path,
    _metrics_table,
    _ppi_blocker,
    _refold_present,
    _with_refold_columns,
)

_GENERATION = "example_id,chain_of_interest,designed_structure_path,ckpt_name\n"
_EVALUATION = "example_id,designed_structure_path,ppi.pass,oracle_ppi.ptm_coi\n"


def _run(root: Path, *, evaluation: str | None = None, generation: str | None = None) -> Path:
    run = root / "gene_1ABC_1"
    (run / "inference_metrics").mkdir(parents=True)
    (run / "inference_metrics" / "per_example_metrics.csv").write_text(
        generation
        if generation is not None
        else _GENERATION
        + "binder_0,A,/abs/path/to/run/inference_samples/binder_0/binder_0_generated.cif,model.safetensors\n",
        encoding="utf-8",
    )
    if evaluation is not None:
        (run / "evaluation_metrics").mkdir(parents=True)
        (run / "evaluation_metrics" / "per_example_metrics.csv").write_text(evaluation, encoding="utf-8")
    return run


def _merged(run: Path) -> dict[str, str]:
    path = _metrics_path(run)
    rows, blocker = _metrics_table(run, path)
    assert blocker is None, blocker
    return _with_refold_columns(run, path, rows)[0]


def test_the_refold_verdict_reaches_the_screen_through_the_generation_table():
    """The bug: ppi.pass existed, and the screen read the one table without it."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        run = _run(
            Path(tmp),
            evaluation=_EVALUATION
            + "binder_0_generated_aaaaaaaa,run/inference_samples/binder_0/binder_0_generated.cif,1.0,50.0\n",
        )
        # The generation table is still the one chosen...
        assert _metrics_path(run).parent.name == "inference_metrics"
        row = _merged(run)
        # ...but the refold columns are now in front of the screen.
        assert row["ppi.pass"] == "1.0"
        assert row["oracle_ppi.ptm_coi"] == "50.0"
        # and the generation table stays authoritative for what it measured
        assert row["ckpt_name"] == "model.safetensors"
        assert row["chain_of_interest"] == "A"


def test_the_join_survives_the_two_tables_naming_a_design_differently():
    """``example_id`` differs between the tables, so the join cannot use it.

    Generation writes ``binder_0``; the evaluator writes
    ``binder_0_generated_aaaaaaaa``. Joining on example_id matched nothing,
    which is the quiet version of the same bug.
    """
    generation = {"designed_structure_path": "/example/inference_samples/binder_0/binder_0_generated.cif"}
    evaluation = {"designed_structure_path": "disease_runs/x/inference_samples/binder_0/binder_0_generated.cif"}
    assert _design_join_key(generation) == _design_join_key(evaluation)
    assert _design_join_key({"designed_structure_path": ""}) is None
    assert _design_join_key({}) is None


def test_two_evaluation_rows_claiming_one_design_overlay_neither():
    """Ambiguity is refused, not resolved by position.

    Picking the first would staple another design's refold onto this one --
    the same failure as scoring every refold against ``designs[0]``.
    """
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        shared = "run/inference_samples/binder_0/binder_0_generated.cif"
        run = _run(
            Path(tmp),
            evaluation=_EVALUATION
            + f"binder_0_generated_aaaa,{shared},1.0,50.0\n"
            + f"binder_0_generated_bbbb,{shared},0.0,20.0\n",
        )
        row = _merged(run)
        assert "ppi.pass" not in row, "an ambiguous key must not be overlaid"


def test_a_run_with_no_evaluation_table_is_left_exactly_as_it_was():
    """The merge must not invent a column, and absent must not read as failure."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        run = _run(Path(tmp))
        path = _metrics_path(run)
        rows, _ = _metrics_table(run, path)
        before = dict(rows[0])
        assert _with_refold_columns(run, path, rows)[0] == before
        assert "ppi.pass" not in before


def test_an_unreadable_evaluation_table_does_not_degrade_the_generation_row():
    """A partial merge is worse than none: the guarded reader's refusal wins."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        run = _run(Path(tmp), evaluation="example_id,ppi.pass\n")  # header only, no rows
        path = _metrics_path(run)
        rows, _ = _metrics_table(run, path)
        before = dict(rows[0])
        assert _with_refold_columns(run, path, rows)[0] == before


def test_the_blocker_stops_blaming_af3_when_another_oracle_did_the_work():
    """Recognize a completed refold even when the current environment has no oracle."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        run = _run(Path(tmp))
        # No refold anywhere: "not configured" is the honest answer, unchanged.
        assert not _refold_present(run)
        assert _ppi_blocker(_ABSENT, run) == "oracle_not_configured"

        # A refold on disk settles it for this run, whichever oracle wrote it.
        sample = run / "evaluation_samples" / "binder_0"
        sample.mkdir(parents=True)
        (sample / "binder_0_generated_boltz2_ppi_refolded.cif").write_text("data_x\n", encoding="utf-8")
        assert _refold_present(run)
        assert _ppi_blocker(_ABSENT, run) == "metrics_incomplete"

        # A recorded verdict always outranks both.
        assert _ppi_blocker(True, run) == "recorded"
        assert _ppi_blocker(False, run) == "recorded"


def test_the_blocker_keeps_its_old_answer_when_no_run_is_supplied():
    """The output_dir argument is optional, so existing callers are unchanged."""
    assert _ppi_blocker(True) == "recorded"
    assert _ppi_blocker(_ABSENT) in {"oracle_not_configured", "not_requested"}
