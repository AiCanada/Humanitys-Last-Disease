import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import pytest

from rfproteina.disease.archive import save_generation


def _save(out_dir: Path, generation: Path) -> Path:
    return save_generation(
        out_dir,
        generation,
        disease_name="example",
        disease_id="example",
        target_id="fixture",
        group="gene",
        entry_id="TEST",
        chain="A",
        binder_kind="protein",
    )


def test_concurrent_saves_reserve_separate_archives(tmp_path, monkeypatch):
    out_dir = tmp_path / "runs"
    generation = out_dir / "live"
    generation.mkdir(parents=True)
    (generation / "sample.cif").write_text("data_example\n", encoding="utf-8")
    first_choice = out_dir / "generations" / "example" / "fixture" / "gene_TEST_A"
    contenders = Barrier(4)
    mkdir = Path.mkdir

    def synchronized_mkdir(path, *args, **kwargs):
        if path == first_choice:
            contenders.wait(timeout=5)
        return mkdir(path, *args, **kwargs)

    monkeypatch.setattr(Path, "mkdir", synchronized_mkdir)
    with ThreadPoolExecutor(max_workers=4) as workers:
        saves = [workers.submit(_save, out_dir, generation) for _ in range(4)]
        destinations = {save.result(timeout=10) for save in saves}

    assert destinations == {first_choice, *(first_choice.with_name(f"gene_TEST_A-{i}") for i in range(2, 5))}
    for dest in destinations:
        assert (dest / "sample.cif").read_text(encoding="utf-8") == "data_example\n"
        assert json.loads((dest / "generation.json").read_text(encoding="utf-8"))["entry_id"] == "TEST"


def test_save_omits_links_to_files_and_directories_outside_the_run(tmp_path):
    out_dir = tmp_path / "runs"
    generation = out_dir / "live"
    samples = generation / "inference_samples"
    samples.mkdir(parents=True)
    (samples / "sample.cif").write_text("data_example\n", encoding="utf-8")
    outside = tmp_path / "outside"
    outside.mkdir()
    outside_file = outside / "private.txt"
    outside_file.write_text("outside the run\n", encoding="utf-8")
    try:
        (out_dir / "gene_TEST_A.cif").symlink_to(outside_file)
        (generation / "generation.json").symlink_to(outside_file)
        (generation / "linked-folder").symlink_to(outside, target_is_directory=True)
        (samples / "linked-file.txt").symlink_to(outside_file)
    except OSError as exc:
        pytest.skip(f"Cannot create symlinks for this test: {exc}")

    dest = _save(out_dir, generation)

    assert (dest / "inference_samples" / "sample.cif").is_file()
    assert not (dest / "gene_TEST_A.cif").is_symlink()
    assert not (dest / "gene_TEST_A.cif").exists()
    assert not (dest / "linked-folder").is_symlink()
    assert not (dest / "linked-folder").exists()
    assert not (dest / "inference_samples" / "linked-file.txt").is_symlink()
    assert not (dest / "inference_samples" / "linked-file.txt").exists()
    assert json.loads((dest / "generation.json").read_text(encoding="utf-8"))["entry_id"] == "TEST"
    assert outside_file.read_text(encoding="utf-8") == "outside the run\n"
