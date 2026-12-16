"""Home starts one Proteina run, one screen, or one refold, and does not name this machine."""

from pathlib import Path

import pytest

from rfproteina.disease.home_start import offerings, start_proteina, start_refold, start_screen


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
    sentence = start_proteina(run)
    assert seen["cwd"] == run.resolve()
    assert seen["argv"] == [
        "rfd4-generate",
        "inference_experiment=inference_on_user_inputs",
        "inputs=binder.yaml",
        "out_dir=home-proteina",
        "+disease.host=local",
    ]
    assert "process 99" in sentence
    assert "home-proteina" in sentence
    assert str(tmp_path) not in sentence
    assert "Users" not in sentence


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


def test_a_screen_start_uses_only_that_method(tmp_path, monkeypatch):
    seen = {}

    def fake_run(directory, candidate, mode, methods):
        seen["directory"] = directory
        seen["candidate"] = candidate
        seen["mode"] = mode
        seen["methods"] = methods
        return [{"id": methods[0], "status": "reported"}]

    monkeypatch.setattr("rfproteina.disease.screen_panel.run", fake_run)
    sentence = start_screen(tmp_path, "ligand_alerts")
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
    sentence = start_refold(tmp_path, "boltz2_msa")
    assert sentence == "Boltz-2 binder refold with MSA was not started."
    assert str(tmp_path) not in sentence
    assert "Users" not in sentence
