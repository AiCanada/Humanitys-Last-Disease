"""Check native examples through the program's normal inputs before enabling a screen."""

import argparse
import json
import resource
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

from rfproteina.disease import catalogue_history, local_screens
from rfproteina.disease.catalogue_screen import InputError
from rfproteina.disease.publish import scrubbed_json, write_text_atomically

EXAMPLE_COUNTS = {
    "bbbscope": 26, "flps": 8, "liability_predictor": 3, "metapredict": 5, "amesformer": 2,
    "aiki_sol": 1, "carcpnu": 2, "lilly_medchem_rules": 5, "picalculax": 2,
}
FLPS_LINES = {
    "YEAST.9130": 64157, "YEAST.9406": 375, "YEAST.9298": 308993,
    "YEAST.9490": 56649, "human.promoters.9455": 126201,
}


def matches_flps_release(files: dict) -> bool:
    """Any first_difference or missing file fails, even when line counts are identical."""
    return files == {name: {"expected": lines, "observed": lines} for name, lines in FLPS_LINES.items()}


def require(condition: object, message: str) -> None:
    if not condition:
        raise ValueError(message)


def examples(directory: Path, cases: list[dict]) -> list[str]:
    names = [f"case_{i:04}" for i in range(len(cases))]
    if cases[0]["kind"] == "ligand":
        table = "candidate_id\tsmiles\n" + "".join(
            f"{name}\t{case['value']}\n" for name, case in zip(names, cases, strict=True)
        )
        (directory / "ligand_candidates.tsv").write_text(table)
    else:
        metrics = directory / "inference_metrics"
        metrics.mkdir()
        (metrics / "per_example_metrics.csv").write_text(
            "example_id,chain_of_interest\n" + "".join(f"{name},A\n" for name in names)
        )
        samples = directory / "inference_samples"
        samples.mkdir()
        for name, case in zip(names, cases, strict=True):
            polymer = "polydeoxyribonucleotide" if case["kind"] == "dna" else "polypeptide(L)"
            (samples / f"{name}_generated.cif").write_text(
                "data_design\n#\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n"
                "_entity_poly.pdbx_strand_id\n_entity_poly.pdbx_seq_one_letter_code_can\n"
                f"1 {polymer} A {case['value']}\n#\n"
            )
    return names


def check_source(screen: local_screens.LocalScreen) -> None:
    git = ["git", "-C", str(screen.root / "source")]
    revision = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    require(revision == screen.revision, "Source revision mismatch")
    subprocess.run([*git, "diff", "--quiet", "HEAD", "--"], check=True)


def compare(screen: local_screens.LocalScreen, identity: dict, record: dict) -> int:
    check_source(screen)
    cases = screen.invoke([], reference=True)
    if screen.key == "flps":
        require(cases and isinstance(cases[0].get("reference_files"), dict), "Missing fLPS reference checks")
        record["reference_files"] = cases.pop(0)["reference_files"]
    require(len(cases) == EXAMPLE_COUNTS[screen.key], "Incomplete native example set")
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        ids = examples(directory, cases)
        rows = screen.inputs(directory, None)
        require([row.name for row in rows] == ids, "Candidate order or identity changed")
        require(screen.inputs(directory, ids[0]) == rows[:1], "Single-candidate selection mismatch")
        try:
            screen.inputs(directory, "foreign")
        except InputError:
            pass
        else:
            raise ValueError("Accepted a foreign candidate")
        require(all(row.value == case["value"] and row.kind == case["kind"] and not row.blocker
                    for row, case in zip(rows, cases, strict=True)), "Native input changed")
        result = screen.evaluate(rows)
        for item, case in zip(result["samples"], cases, strict=True):
            require(item["status"] == "reported" and item["values"] == case["expected"],
                    f"Native comparison failed for {item['candidate_id']}")
        saved = {"id": screen.key, "status": result["status"], "measurement": {**identity, **result}}
        catalogue_history.save(directory, None, [saved])
        restored, = catalogue_history.latest(directory, None)
        require(restored["measurement"] == saved["measurement"], "History replay mismatch")
        if cases[0]["kind"] == "ligand":
            (directory / "ligand_candidates.tsv").write_text(f"candidate_id\tsmiles\n{ids[0]}\tinvalid\n")
        else:
            (directory / "inference_samples" / f"{ids[0]}_generated.cif").write_text("data_missing\n")
        try:
            screen.inputs(directory, ids[0])
        except InputError:
            pass
        else:
            raise ValueError("Accepted an incompatible candidate")
    require(identity == screen.identity(), "Installation changed during verification")
    return len(cases)


def save_record(screen: local_screens.LocalScreen, record: dict, start: float, *, audit: bool = False) -> None:
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    record.update(
        elapsed_seconds=round(time.monotonic() - start, 3),
        child_cpu_seconds=round(usage.ru_utime + usage.ru_stime, 3),
        peak_child_rss_kib=usage.ru_maxrss, recorded_at=datetime.now(timezone.utc).isoformat(),
    )
    data = scrubbed_json(record, indent=2)
    folder = screen.root / ("audits" if audit else "verification")
    folder.mkdir(exist_ok=True)
    write_text_atomically(folder / f"{time.time_ns()}.json", data)
    write_text_atomically(screen.root / ("reference-audit.json" if audit else "verified.json"), data)
    print(data)


def audit_ocular(screen: local_screens.LocalScreen) -> None:
    """Reference integrity is never a native comparison, even if every published field agrees."""
    if not screen.python.is_file() or not (screen.root / "source").is_dir():
        raise SystemExit(f"{screen.blocked}. Install the reference bundle to audit the archived files.")
    start = time.monotonic()
    record = {"method": screen.key, "revision": screen.revision, "model": screen.model,
              "status": "untested", "comparisons": 0, "blocker": screen.blocked, "reference_audit": "failed"}
    try:
        check_source(screen)
        script = Path(local_screens.__file__).with_name("ocular_release.py").resolve()
        raw = subprocess.check_output([str(screen.python), "-I", script], cwd=screen.root, timeout=180)
        record["reference_audit"] = json.loads(raw)
    finally:
        save_record(screen, record, start, audit=True)
    raise SystemExit(screen.blocked)


def verify(screen: local_screens.LocalScreen) -> None:
    if screen.blocked:
        if screen.key == "ocular_toxicity_qsar":
            audit_ocular(screen)
        raise SystemExit(screen.blocked)
    start = time.monotonic()
    identity = screen.identity()
    record = {"identity": identity, "status": "failed", "comparisons": 0}
    try:
        count = compare(screen, identity, record)
        if screen.key == "flps" and not matches_flps_release(record["reference_files"]):
            record.update(native_cases_matched=count, history_replay=True, blocker=screen.requirement)
            raise SystemExit(screen.requirement)
        record.update(status="verified", comparisons=count)
    finally:
        save_record(screen, record, start)
    require(screen.installed(), "Verification could not be reopened")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=local_screens.BY_KEY)
    try:
        verify(local_screens.BY_KEY[parser.parse_args().method])
    except subprocess.CalledProcessError as exc:
        if exc.stderr:
            print(exc.stderr.decode(errors="replace")[-1800:], file=sys.stderr)
        raise
