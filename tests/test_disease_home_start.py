"""Home starts one Proteina run, one screen, or one refold, and does not name this machine."""

from pathlib import Path

import pytest

from rfproteina.disease.home_start import (
    checkpoint_choices,
    offerings,
    plan_for,
    start_design,
    start_proteina,
    start_refold,
    start_results,
    start_screen,
    usable_checkpoint,
)


def test_offerings_split_screens_from_refolds():
    listed = offerings()
    assert listed["proteina"] == {"id": "proteina", "label": "Proteina"}
    screen_ids = {row["id"] for row in listed["screens"]}
    refold_ids = [row["id"] for row in listed["refolds"]]
    assert refold_ids == ["esmfold2", "boltz2_msa", "opendde"]
    assert screen_ids.isdisjoint(refold_ids)
    assert "ligand_alerts" in screen_ids
    assert listed["screens"]
    assert all(row["label"] for row in listed["screens"])
    assert [row["id"] for row in listed["designs"]] == ["refine", "diversify", "sequence"]
    assert "results-fasta" in {row["id"] for row in listed["results"]}
    assert "structure_files" in {row["id"] for row in listed["validation"]}
    assert screen_ids.isdisjoint({row["id"] for row in listed["results"]})


def test_proteina_starts_from_the_one_condition_spec(tmp_path, monkeypatch):
    run = tmp_path / "run"
    run.mkdir()
    (run / "binder.yaml").write_text("name: binder\n", encoding="utf-8")
    (run / "notes.txt").write_text("not a spec\n", encoding="utf-8")
    seen = {}

    def fake_start(argv, *, cwd):
        seen["argv"] = argv
        seen["cwd"] = Path(cwd)
        return 99

    monkeypatch.setattr("rfproteina.disease.home_start.start_local", fake_start)
    receipt = start_proteina(run)
    sentence = receipt.sentence
    assert receipt.state == "running"
    assert receipt.job is None
    assert seen["cwd"] == run.resolve()
    assert seen["argv"] == [
        "rfd4-generate",
        "inference_experiment=inference_on_user_inputs",
        "inputs=binder.yaml",
        "out_dir=home-proteina",
        "+disease.host=local",
    ]
    assert "Original RFD4" in sentence
    assert "process 99" in sentence
    assert "home-proteina" in sentence
    assert str(tmp_path) not in sentence
    assert "Users" not in sentence


def test_modified_checkpoint_generates_only_when_the_file_is_present(tmp_path, monkeypatch):
    run = tmp_path / "run"
    run.mkdir()
    (run / "binder.yaml").write_text("name: binder\n", encoding="utf-8")
    missing = tmp_path / "absent.ckpt"
    assert usable_checkpoint(missing) is None
    assert checkpoint_choices(missing)["choices"][1]["available"] is False
    with pytest.raises(ValueError, match="Original RFD4 is the model"):
        start_proteina(run, model="modified", modified_ckpt=missing)
    linked = tmp_path / "linked.ckpt"
    linked.symlink_to(missing)
    assert usable_checkpoint(linked) is None
    ckpt = tmp_path / "low-toxic.ckpt"
    ckpt.write_bytes(b"weights")
    listed = checkpoint_choices(ckpt)
    assert listed["choices"][1]["available"] is True
    assert listed["note"] == "Modified Low Toxic uses low-toxic.ckpt."
    assert str(tmp_path) not in listed["note"]
    seen = {}

    def fake_start(argv, *, cwd):
        seen["argv"] = argv
        seen["cwd"] = Path(cwd)
        return 41

    monkeypatch.setattr("rfproteina.disease.home_start.start_local", fake_start)
    receipt = start_proteina(run, model="modified", modified_ckpt=ckpt)
    sentence = receipt.sentence
    assert receipt.state == "running"
    assert seen["cwd"] == run.resolve()
    assert seen["argv"][:5] == [
        "rfd4-generate",
        "inference_experiment=disease_binder",
        "hf_ckpt_path=null",
        f"ckpt_path={ckpt.resolve().parent}",
        "ckpt_name=low-toxic.ckpt",
    ]
    assert "inputs=binder.yaml" in seen["argv"]
    assert "Modified Low Toxic" in sentence
    assert "ckpt_name=low-toxic.ckpt" in sentence
    assert "hf_ckpt_path=null" in sentence
    assert not any(part.startswith("ckpt_path=") for part in sentence.split())
    assert str(tmp_path) not in sentence
    assert "Users" not in sentence


def test_proteina_uses_the_generation_page_count(tmp_path, monkeypatch):
    run = tmp_path / "run"
    run.mkdir()
    (run / "binder.yaml").write_text("name: binder\n", encoding="utf-8")
    seen = {}

    def fake_start(argv, *, cwd):
        seen["argv"] = argv
        return 7

    monkeypatch.setattr("rfproteina.disease.home_start.start_local", fake_start)
    receipt = start_proteina(run, generations=7)
    sentence = receipt.sentence
    assert receipt.state == "running"
    assert seen["argv"] == [
        "rfd4-generate",
        "inference_experiment=inference_on_user_inputs",
        "num_replicates=7",
        "inputs=binder.yaml",
        "out_dir=home-proteina",
        "+disease.host=local",
    ]
    assert "7 generations per structure" in sentence
    assert str(tmp_path) not in sentence
    with pytest.raises(ValueError, match="positive whole number"):
        start_proteina(run, generations=0)
    with pytest.raises(ValueError, match="positive whole number"):
        start_proteina(run, generations=True)


def test_proteina_refuses_a_run_without_exactly_one_spec(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    with pytest.raises(ValueError, match="one condition spec"):
        start_proteina(run)
    (run / "a.yaml").write_text("a: 1\n", encoding="utf-8")
    (run / "b.yaml").write_text("b: 1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="one condition spec"):
        start_proteina(run)


def test_proteina_ignores_a_linked_spec(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    other = tmp_path / "elsewhere.yaml"
    other.write_text("name: elsewhere\n", encoding="utf-8")
    (run / "binder.yaml").symlink_to(other)
    with pytest.raises(ValueError, match="one condition spec"):
        start_proteina(run)


def test_a_run_plan_keeps_recommendations_and_drops_paths(tmp_path, monkeypatch):
    class Method:
        key = "ligand_alerts"

    class Choice:
        method = Method()
        installed = True
        applicable = False
        recommended = True
        reason = f"Missing {tmp_path / 'complex.cif'}"

    class Check:
        key = "structure_files"
        installed = True
        recommended = True
        reason = "Plain files found."

    monkeypatch.setattr("rfproteina.disease.screen_panel.choices_for", lambda *_args, **_kwargs: (Choice(),))
    monkeypatch.setattr(
        "rfproteina.disease.validation_checks.plan_validation_checks", lambda *_args, **_kwargs: (Check(),)
    )
    run = tmp_path / "run"
    run.mkdir()
    listed = plan_for(run)
    assert listed["screens"] == [{
        "id": "ligand_alerts",
        "installed": True,
        "applicable": False,
        "recommended": False,
        "reason": "",
    }]
    assert listed["validation"][0]["recommended"] is True
    assert str(tmp_path) not in str(listed)


def test_refinement_starts_from_the_one_generated_structure(tmp_path, monkeypatch):
    run = tmp_path / "run"
    run.mkdir()
    structure = run / "sample_generated.cif"
    structure.write_text("data_sample\n", encoding="utf-8")
    monkeypatch.setattr("rfproteina.disease.screen.designed_chain", lambda _folder: "B")
    monkeypatch.setattr("rfproteina.disease.screen.sample_cifs", lambda _folder: {"sample": structure})
    seen = {}

    def prepare(data, destination, *, mode, designed_chain):
        seen["mode"] = mode
        seen["chain"] = designed_chain
        seen["data"] = data
        return ("Partial diffusion will refine the binder.", "rfd4-generate inputs=partial-refine.yaml out_dir=post-design")

    monkeypatch.setattr("rfproteina.disease.design_spec.prepare_partial_diffusion", prepare)
    monkeypatch.setattr("rfproteina.disease.home_start.start_local", lambda argv, *, cwd: seen.update(argv=argv, cwd=cwd) or 7)
    receipt = start_design(run, "refine")
    sentence = receipt.sentence
    assert receipt.state == "running"
    assert seen["mode"] == "refine"
    assert seen["chain"] == "B"
    assert seen["argv"][0] == "rfd4-generate"
    assert "process 7" in sentence
    assert str(tmp_path) not in sentence
    monkeypatch.setattr("rfproteina.disease.screen.sample_cifs", lambda _folder: {})
    with pytest.raises(ValueError, match="exactly one"):
        start_design(run, "refine")


def test_a_results_action_keeps_its_text_inside_the_run(tmp_path, monkeypatch):
    run = tmp_path / "run"
    run.mkdir()

    class Done:
        sentence = "Prepared the binder sequence."
        payload = ">binder\nACDE\n"
        payload_name = "binder.fasta"

    monkeypatch.setattr("rfproteina.disease.results_actions.perform", lambda *_args, **_kwargs: Done())
    receipt = start_results(run, "results-fasta")
    sentence = receipt.sentence
    assert receipt.state == "finished"
    assert receipt.job is None
    assert (run / "home-results" / "binder.fasta").read_text(encoding="utf-8") == ">binder\nACDE\n"
    assert "home-results" in sentence
    assert str(tmp_path) not in sentence
    with pytest.raises(ValueError, match="listed results action"):
        start_results(run, "not-a-button")


def test_a_screen_start_uses_only_that_method(tmp_path, monkeypatch):
    seen = {}

    def fake_run(directory, candidate, mode, methods):
        seen["directory"] = directory
        seen["candidate"] = candidate
        seen["mode"] = mode
        seen["methods"] = methods
        return [{"id": methods[0], "status": "reported"}]

    monkeypatch.setattr("rfproteina.disease.screen_panel.run", fake_run)
    receipt = start_screen(tmp_path, "ligand_alerts")
    sentence = receipt.sentence
    assert receipt.state == "finished"
    assert seen == {
        "directory": tmp_path.resolve(),
        "candidate": None,
        "mode": "explicit",
        "methods": ("ligand_alerts",),
    }
    assert sentence == "RDKit assay-interference alerts and descriptors finished with status reported."
    assert str(tmp_path) not in sentence


def test_a_refold_start_is_not_offered_as_a_screen(tmp_path, monkeypatch):
    def refuse(*_args, **_kwargs):
        raise AssertionError("a refold must not run as a screen")

    monkeypatch.setattr("rfproteina.disease.screen_panel.run", refuse)
    with pytest.raises(ValueError, match="listed screen"):
        start_screen(tmp_path, "esmfold2")
    with pytest.raises(ValueError, match="listed refold"):
        start_refold(tmp_path, "ligand_alerts")


def test_an_inapplicable_refold_names_the_reason_without_a_path(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "rfproteina.disease.screen_panel.run",
        lambda *_args, **_kwargs: [{
            "status": "inapplicable",
            "reason": f"Missing {tmp_path / 'complex.cif'}",
        }],
    )
    receipt = start_refold(tmp_path, "boltz2_msa")
    sentence = receipt.sentence
    assert receipt.state == "failed"
    assert sentence == "Boltz-2 binder refold with MSA was not started."
    assert str(tmp_path) not in sentence
    assert "Users" not in sentence


def test_a_failed_screen_is_not_a_successful_start(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "rfproteina.disease.screen_panel.run",
        lambda *_args, **_kwargs: [{"status": "failed", "reason": "The provider refused the request."}],
    )
    receipt = start_screen(tmp_path, "ligand_alerts")
    assert receipt.state == "failed"
    assert receipt.job is None
    assert receipt.sentence.endswith("finished as failed. The provider refused the request.")


def test_a_missing_program_does_not_report_a_path_or_a_key(tmp_path, monkeypatch):
    run = tmp_path / "run"
    run.mkdir()
    (run / "binder.yaml").write_text("name: binder\n", encoding="utf-8")
    secret = "sk-" + "a" * 16

    def explode(argv, *, cwd):
        raise OSError(2, f"missing /home/secret {secret}")

    monkeypatch.setattr("rfproteina.disease.home_start.start_local", explode)
    receipt = start_proteina(run)
    assert receipt.state == "failed"
    assert receipt.job is None
    assert receipt.sentence == "That did not start."
    assert "secret" not in receipt.sentence
    assert secret not in receipt.sentence
    assert str(tmp_path) not in receipt.sentence


def test_a_safe_launch_error_keeps_its_short_detail(tmp_path, monkeypatch):
    run = tmp_path / "run"
    run.mkdir()
    (run / "binder.yaml").write_text("name: binder\n", encoding="utf-8")

    def explode(argv, *, cwd):
        raise OSError(2, "The program could not be started")

    monkeypatch.setattr("rfproteina.disease.home_start.start_local", explode)
    receipt = start_proteina(run)
    assert receipt.sentence == "That did not start. The program could not be started"


def test_a_local_child_is_watched_until_it_exits(tmp_path):
    import sys
    import time

    from rfproteina.disease.dispatch import local_job_status, local_job_token, start_local

    hold = [sys.executable, "-c", "import time; time.sleep(0.4)"]
    pid = start_local(hold, cwd=tmp_path)
    token = local_job_token(hold, cwd=tmp_path)
    assert token
    assert local_job_status(token) == "running"
    assert start_local(hold, cwd=tmp_path) == pid
    assert local_job_token(hold, cwd=tmp_path) == token
    deadline = time.time() + 5
    while time.time() < deadline and local_job_status(token) == "running":
        time.sleep(0.02)
    assert local_job_status(token) == "finished"
    assert local_job_status("not-a-real-token") is None

    failed = [sys.executable, "-c", "import sys; sys.exit(1)"]
    start_local(failed, cwd=tmp_path)
    failed_token = local_job_token(failed, cwd=tmp_path)
    deadline = time.time() + 5
    state = "running"
    while time.time() < deadline:
        state = local_job_status(failed_token)
        if state != "running":
            break
        time.sleep(0.02)
    assert state == "failed"
    again = start_local(failed, cwd=tmp_path)
    assert local_job_token(failed, cwd=tmp_path) != failed_token
    assert again
