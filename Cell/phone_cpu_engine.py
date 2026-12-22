"""Run the regular Game UI and Proteina generation on a phone's Linux CPU runtime."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import math
import os
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout, suppress
from datetime import UTC, datetime
from pathlib import Path
from threading import Lock, Thread
from time import monotonic, time

ROOT = Path(__file__).resolve().parent.parent
PORT = 4181
RELEASE = "nvidia/RFD4-Proteina"
REVISION = "a06e2509c7033b010fc43614e9fd840303588502"
MODEL_HASHES = {
    "config.json": "154ea927ab8005b7eac2d047a792147fb4606ab4878e496aa8414b6b40dad368",
    "model.safetensors": "5b549dd61adb2f6c6b5cb95bda13f40f5e31556b4e6c755edc0ca6f011c68fb0",
}
BENCHMARK = ROOT / "data/benchmarks/monomer/monomer-short.cif.zst"
TEST_EXAMPLES = {100: "monomer-short", 200: "monomer-200"}
SEED = 443426702
CPU_SETTINGS = {
    "hardware.accelerator": "cpu",
    "hardware.ngpus_per_node_": "1",
    "hardware.nnodes_": "1",
    "precision": "32-true",
    "compile_lengths": "null",
    "num_workers": "0",
    "nn.tri_mult_backend": "torch",
    "nn.attention_type": "torch",
}


def _override_key(argument: str) -> str:
    return argument.partition("=")[0].lstrip("+~")


def cpu_arguments(arguments: list[str], bundle: Path) -> list[str]:
    """Keep the requested design settings and replace the device-specific settings."""
    values = {
        _override_key(argument): argument.partition("=")[2].strip('"\'')
        for argument in arguments if "=" in argument
    }
    settings = dict(CPU_SETTINGS)
    if values.get("hf_ckpt_path", RELEASE) == RELEASE:
        if values.get("hf_ckpt_revision", REVISION) != REVISION:
            raise ValueError("The requested release revision differs from the installed phone checkpoint.")
        settings["hf_ckpt_path"] = json.dumps(str(bundle))
        settings["hf_ckpt_revision"] = REVISION
    retained = [argument for argument in arguments if _override_key(argument) not in settings]
    return [*retained, *(f"{name}={value}" for name, value in settings.items())]


def _generate(arguments: list[str]) -> None:
    # Hold the lock in the actual inference process so phone requests queue and
    # a stopped or failed process automatically releases its slot.
    import fcntl

    bundle = Path(os.environ["HUMAN_PHONE_CPU_BUNDLE"])
    executable = os.environ["HUMAN_PHONE_CPU_GENERATOR"]
    descriptor = os.open(os.environ["HUMAN_PHONE_CPU_LOCK"], os.O_CREAT | os.O_RDWR, 0o600)
    fcntl.flock(descriptor, fcntl.LOCK_EX)
    os.set_inheritable(descriptor, True)
    os.execv(executable, [executable, *cpu_arguments(arguments, bundle)])


def _prepare_monomer_input(path: Path, residues: int) -> None:
    """Author a fixed-length expandable chain from the unconditional monomer benchmark."""
    import numpy as np
    from atomworks.io import parse
    from atomworks.io.utils.atom_array_plus import as_atom_array_plus
    from atomworks.io.utils.io_utils import to_cif_file
    from atomworks.io.utils.standard_annotations import S_SEGMAX, S_SEGMIN

    import rfproteina.conditions  # noqa: F401 -- register the RFProteina annotations
    from rfproteina.conditions_reporting import (
        check_index_group_molecule_consistency,
        check_index_group_res_id_gaps,
        run_pipeline_validation,
    )
    from rfproteina.utils.parse_presets import ANNOTATED_CIF

    array = as_atom_array_plus(parse(str(BENCHMARK), config=ANNOTATED_CIF)["assemblies"]["1"][0])
    if (array.array_length() != 1 or array.res_name[0] != "100-100"
            or S_SEGMIN.annotation(array)[0] != 100 or S_SEGMAX.annotation(array)[0] != 100):
        raise ValueError("The unconditional monomer template has changed.")
    array.res_name[:] = f"{residues}-{residues}"
    S_SEGMIN.set_annotation(array, np.full(1, residues, dtype=int))
    S_SEGMAX.set_annotation(array, np.full(1, residues, dtype=int))
    checks = (run_pipeline_validation, check_index_group_res_id_gaps, check_index_group_molecule_consistency)
    violations = [message for check in checks for message in check(array)]
    if violations:
        raise ValueError("Monomer input validation failed: " + "; ".join(violations))
    to_cif_file(array, str(path), save_standard_annotations=True, chain_disambiguation="chain_iid")
    reloaded = as_atom_array_plus(parse(str(path), config=ANNOTATED_CIF)["assemblies"]["1"][0])
    violations = [message for check in checks for message in check(reloaded)]
    if violations or reloaded.array_length() != 1 or not all(
        annotation.annotation(reloaded)[0] == residues for annotation in (S_SEGMIN, S_SEGMAX)
    ):
        raise ValueError("The saved monomer input failed round-trip validation: " + "; ".join(violations))


def _test_input(residues: int) -> Path:
    if type(residues) is not int or residues not in TEST_EXAMPLES:
        raise ValueError("Select a 100- or 200-residue monomer test.")
    if residues == 100:
        return BENCHMARK
    path = ROOT / "outputs" / "phone-cpu" / "inputs" / f"{TEST_EXAMPLES[residues]}.cif"
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as directory:
            staged = Path(directory) / path.name
            _prepare_monomer_input(staged, residues)
            staged.replace(path)
    return path


def _check_monomer(path: Path, expected_residues: int = 100) -> dict:
    import gemmi

    table = gemmi.cif.read(str(path)).sole_block().find(
        "_atom_site.", ["Cartn_x", "Cartn_y", "Cartn_z", "label_asym_id", "label_seq_id"]
    )
    residues = set()
    for row in table:
        if not all(math.isfinite(float(row[i])) for i in range(3)):
            raise ValueError("The generated structure has nonfinite coordinates.")
        residues.add((row[3], row[4]))
    if len(residues) != expected_residues or len({chain for chain, _ in residues}) != 1 or len(table) == 0:
        raise ValueError(f"The generation test did not produce one {expected_residues}-residue monomer.")
    return {"residues": len(residues), "atoms": len(table)}


def _verified_test_result(run: Path, residues: int = 100) -> tuple[Path, dict]:
    outputs = list((run / "inference_samples").rglob("*_generated.cif"))
    if len(outputs) != 1:
        raise ValueError("Expected exactly one generated CIF.")
    counts = _check_monomer(outputs[0], residues)
    metrics = run / "inference_metrics"
    with (metrics / "per_example_metrics.csv").open(encoding="utf-8", newline="") as source:
        rows = list(csv.DictReader(source))
    if (len(rows) != 1 or rows[0].get("example_id") != TEST_EXAMPLES[residues]
            or float(rows[0].get("seed", "nan")) != SEED
            or float(rows[0].get("generation.args.nsteps", "nan")) != 60
            or rows[0].get("ckpt_name") != "model.safetensors"
            or Path(rows[0].get("designed_structure_path", "")).name != outputs[0].name):
        raise ValueError("The recorded generation metrics do not match the requested test.")
    with (metrics / "aggregation_sources.csv").open(encoding="utf-8", newline="") as source:
        receipts = {row["source"]: row["sha256"] for row in csv.DictReader(source) if row["kind"] == "report"}
    for name in ("per_example_metrics.csv", "aggregated_metrics.csv"):
        with (metrics / name).open("rb") as report:
            if hashlib.file_digest(report, "sha256").hexdigest() != receipts.get(name):
                raise ValueError("The generation metrics aggregation receipt does not match its reports.")
    return outputs[0], counts


def _generator_memory(status: Path) -> dict[str, int]:
    """RSS of this process only, in Linux KiB. Missing values stay unreported."""
    values = {}
    with suppress(OSError, UnicodeError):
        for line in status.read_text(encoding="utf-8").splitlines():
            fields = line.split()
            if len(fields) != 3 or fields[2] != "kB" or not fields[1].isdecimal():
                continue
            key = {"VmRSS:": "sampledRssKiB", "VmHWM:": "peakRssKiB"}.get(fields[0])
            if key and int(fields[1]) > 0:
                values[key] = int(fields[1])
    return values


class PhoneCpuEngine:
    """One benchmark run at a time; all ordinary generation also uses the CPU wrapper."""

    def __init__(self, generator: Path, threads: int, model_sha256: str):
        self.generator = generator
        self.threads = threads
        self.model_sha256 = model_sha256
        self._lock = Lock()
        self._tools_lock = Lock()
        self._process: subprocess.Popen | None = None
        self._started = 0.0
        self._test = {"state": "idle"}

    def restore_test(self) -> None:
        """Reopen a verified result after app restart without repeating the job or archiving twice."""
        from library import Structure

        from rfproteina.disease.archive import generation_archive_root
        from rfproteina.disease.archive_redaction import redact_cif_author

        try:
            runs = ROOT / "runs" / "phone-cpu-tests"
            receipts = runs.glob("monomer-*/phone-cpu-run.json")
            latest = max(receipts, key=lambda file: file.stat().st_mtime_ns, default=None)
            if latest is None or latest.is_symlink() or latest.parent.is_symlink():
                return
            run = latest.parent
            request = json.loads(latest.read_text(encoding="utf-8"))
            if not isinstance(request, dict):
                return
            residues = request.get("requested_residues")
            if (residues not in TEST_EXAMPLES or request.get("model_sha256") != self.model_sha256
                    or request.get("revision") != REVISION or request.get("seed") != SEED):
                return
            output, counts = _verified_test_result(run, residues)
            root = generation_archive_root(ROOT / "disease_runs")
            saved = root / "Phone CPU test" / "Monomer" / f"phone-cpu_{run.name}_A"
            archived = saved / output.relative_to(run)
            if (not output.resolve(strict=True).is_relative_to(run.resolve())
                    or not archived.resolve(strict=True).is_relative_to(root.resolve())):
                return
            entry = json.loads((saved / "generation.json").read_text(encoding="utf-8"))
            if (not isinstance(entry, dict) or entry.get("entry_id") != run.name
                    or entry.get("group") != "phone-cpu" or entry.get("target_id") != "Monomer"):
                return
            expected = redact_cif_author(output.read_bytes().decode("utf-8")).encode("utf-8")
            if archived.read_bytes() != expected:
                return
            finished = (run / "inference_metrics" / "aggregation_sources.csv").stat().st_mtime
            elapsed = max(0, int(finished - latest.stat().st_mtime))
            stats = {}
            profile = run / "phone-cpu-profile.json"
            if profile.is_file() and not profile.is_symlink():
                with suppress(OSError, ValueError):
                    record = json.loads(profile.read_text(encoding="utf-8"))
                    if (isinstance(record, dict) and record.get("run") == run.name
                            and record.get("receipt") == hashlib.sha256(latest.read_bytes()).hexdigest()):
                        stats = {key: record[key] for key in ("sampledRssKiB", "peakRssKiB", "elapsedSeconds")
                                 if type(record.get(key)) is int and 0 < record[key] < 2**48}
            with self._lock:
                if self._test["state"] == "idle":
                    self._test = {"state": "complete", "run": run.name, "requestedResidues": residues,
                                  "sampleId": Structure(root, archived).identifier, "sampleName": archived.name,
                                  "elapsedSeconds": elapsed, "exitStatus": None, "restored": True, **counts, **stats}
        except (ImportError, KeyError, OSError, RuntimeError, TypeError, ValueError):
            # A deleted, interrupted or edited run must never become a successful test.
            return

    @staticmethod
    def _probe_tools() -> dict:
        """Inspect local dependencies without running any models or scoring a candidate."""
        from rfproteina.disease.home_start import offerings
        from rfproteina.disease.screen_selection import installations
        from rfproteina.disease.validation_checks import plan_validation_checks

        catalog = offerings()
        providers = installations()
        checks = {item.key: item.installed for item in plan_validation_checks(())}
        return {
            kind: [{**row, "installed": available.get(row["id"])} for row in catalog[kind]]
            for kind, available in (("screens", providers), ("refolds", providers), ("validation", checks))
        }

    def installed_tools(self) -> dict:
        """Let the OS release large imported libraries as soon as probing ends."""
        with self._tools_lock:
            try:
                report = subprocess.run(
                    [sys.executable, "-B", str(Path(__file__).resolve()), "tools"], cwd=ROOT,
                    stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                    check=True, timeout=300,
                )
            except subprocess.SubprocessError as error:
                raise RuntimeError("Phone installation check failed.") from error
            return json.loads(report.stdout)

    def status(self) -> dict:
        with self._lock:
            test = dict(self._test)
            if test["state"] == "running":
                test["elapsedSeconds"] = int(monotonic() - self._started)
            return {"mode": "phone-cpu", "architecture": platform.machine(), "threads": self.threads, "test": test}

    def start_test(self, residues: int = 100) -> dict:
        with self._lock:
            if self._test["state"] != "running":
                benchmark = _test_input(residues)
                run_root = ROOT / "runs" / "phone-cpu-tests"
                run_root.mkdir(parents=True, exist_ok=True)
                run = Path(tempfile.mkdtemp(prefix="monomer-", dir=run_root))
                argv = [
                    str(self.generator), f"inputs={benchmark}", "num_replicates=1", "batch_size=1",
                    f"seed={SEED}", f"out_dir={run}", "recycle_strategy=thinking_medium", "~metrics",
                    "verbose=true",
                ]
                (run / "phone-cpu-run.json").write_text(json.dumps({
                    "input": benchmark.relative_to(ROOT).as_posix(), "requested_residues": residues,
                    "input_sha256": hashlib.sha256(benchmark.read_bytes()).hexdigest(), "model": RELEASE,
                    "revision": REVISION, "model_sha256": self.model_sha256, "seed": SEED, "threads": self.threads,
                    "accelerator": "cpu", "startedAt": datetime.now(UTC).isoformat(),
                    "sampling": "thinking_medium", "num_replicates": 1, "batch_size": 1,
                    "precision": "32-true", "cpu_settings": CPU_SETTINGS,
                    "engine_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    "generator_source_sha256": hashlib.sha256(
                        (ROOT / "src/rfproteina/generate.py").read_bytes()
                    ).hexdigest(),
                }, indent=2) + "\n", encoding="utf-8")
                with (run / "generation.log").open("wb") as log:
                    process = subprocess.Popen(argv, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
                self._process = process
                self._started = monotonic()
                self._test = {"state": "running", "pid": process.pid, "run": run.name, "requestedResidues": residues}
                Thread(target=self._finish_test, args=(process, run, residues), daemon=True).start()
        return self.status()

    def _finish_test(self, process: subprocess.Popen, run: Path, residues: int) -> None:
        memory: dict[str, int] = {}
        while True:
            for key, value in _generator_memory(Path("/proc") / str(process.pid) / "status").items():
                memory[key] = max(memory.get(key, 0), value)
            with self._lock:
                self._test.update(memory)
            try:
                exit_code = process.wait(timeout=2)
                break
            except subprocess.TimeoutExpired:
                continue
        self._record_result(run, exit_code, residues=residues, memory=memory)

    def attach_test(self, run: Path, pid: int) -> None:
        """Attach a phone-side benchmark that was already started in this runtime."""
        import fcntl

        import psutil

        run = run.resolve(strict=True)
        relative = run.relative_to(ROOT)
        if not relative.parts or relative.parts[0] != "runs" or not (run / "generation.log").is_file():
            raise ValueError("Select an existing phone generation run.")
        try:
            process = psutil.Process(pid)
            arguments = process.cmdline()
            if (not any(Path(argument).name == "rfd4-generate" for argument in arguments[:2])
                    or f"out_dir={relative.as_posix()}" not in arguments
                    or "hardware.accelerator=cpu" not in arguments):
                raise ValueError("The selected process does not own this CPU generation run.")
        except psutil.NoSuchProcess:
            process = None
        descriptor = os.open(os.environ["HUMAN_PHONE_CPU_LOCK"], os.O_CREAT | os.O_RDWR, 0o600)
        fcntl.flock(descriptor, fcntl.LOCK_EX)
        started = (run / "run-provenance.json")
        if not started.is_file():
            started = run / "phone-cpu-run.json"
        if not started.is_file():
            started = run / "generation.log"
        started_at = started.stat().st_mtime
        with self._lock:
            self._started = monotonic() - max(0, time() - started_at)
            self._test = {"state": "running", "run": run.name, "pid": pid}

        def follow() -> None:
            try:
                if process is not None:
                    with suppress(psutil.NoSuchProcess):
                        process.wait()
                with (run / "generation.log").open("rb") as log:
                    size = log.seek(0, os.SEEK_END)
                    log.seek(max(0, size - 65_536))
                    completed = b"Generation complete!" in log.read()
                # A disconnected ADB session can lose the final console lines.
                # Validate the saved design and aggregation receipt when the
                # original process exit status is unavailable.
                self._record_result(run, 0 if completed else None, started_at=started_at)
            except (OSError, psutil.Error):
                logging.exception("Could not follow the existing phone generation process")
                self._record_result(run, 1)
            finally:
                os.close(descriptor)

        Thread(target=follow, daemon=True).start()

    def _record_result(self, run: Path, returncode: int | None, *, residues: int = 100,
                       started_at: float | None = None, memory: dict[str, int] | None = None) -> None:
        elapsed = int(monotonic() - self._started)
        try:
            if returncode is not None and returncode != 0:
                raise RuntimeError(f"Generation exited with status {returncode}.")
            output, counts = _verified_test_result(run, residues)
            if started_at is not None:
                finished_at = (run / "inference_metrics" / "aggregation_sources.csv").stat().st_mtime
                elapsed = int(max(0, finished_at - started_at))
            if memory:
                with suppress(OSError):
                    receipt = hashlib.sha256((run / "phone-cpu-run.json").read_bytes()).hexdigest()
                    with (run / "phone-cpu-profile.json").open("x", encoding="utf-8") as profile:
                        json.dump({"run": run.name, "receipt": receipt, "elapsedSeconds": elapsed,
                                   "sampleIntervalSeconds": 2, **memory}, profile, indent=2)
            from library import Structure

            from rfproteina.disease.archive import generation_archive_root, save_generation

            archive = ROOT / "disease_runs"
            saved = save_generation(
                archive, run, disease_name="Phone CPU test", disease_id="phone-cpu", target_id="Monomer",
                group="phone-cpu", entry_id=run.name, chain="A", binder_kind="protein",
            )
            structure = saved / output.relative_to(run)
            result = Structure(generation_archive_root(archive), structure)
            test = {"state": "complete", "run": run.name, "sampleId": result.identifier,
                    "sampleName": structure.name, "exitStatus": returncode, **counts}
        except (OSError, ValueError, RuntimeError, ImportError) as error:
            test = {"state": "failed", "run": run.name, "message": str(error)}
        except Exception:
            logging.exception("Phone CPU generation test could not be recorded")
            test = {"state": "failed", "run": run.name, "message": "The generation result could not be recorded."}
        with self._lock:
            self._test = {**test, "requestedResidues": residues, "elapsedSeconds": elapsed, **(memory or {})}


def _watch_app_session(server, stream) -> None:
    """Android keeps the input pipe open for as long as the user wants the engine."""
    try:
        stream.read(1)
    finally:
        server.shutdown()


def _verify_bundle(bundle: Path, *, pinned: bool) -> str:
    """Verify the installed phone model on every launch, before accepting any requests."""
    if not all((bundle / name).is_file() for name in ("config.json", "model.safetensors")):
        raise ValueError("Supply the installed RFD4-Proteina model bundle.")
    raw_config = (bundle / "config.json").read_bytes()
    if pinned and hashlib.sha256(raw_config).hexdigest() != MODEL_HASHES["config.json"]:
        raise ValueError("The installed model configuration failed verification.")
    config = json.loads(raw_config)
    if config.get("model_type") != "rfd4_proteina" or config.get("format_version") != 1:
        raise ValueError("The installed checkpoint is not an RFD4-Proteina bundle.")
    with (bundle / "model.safetensors").open("rb") as weights:
        model_sha256 = hashlib.file_digest(weights, "sha256").hexdigest()
    if pinned and model_sha256 != MODEL_HASHES["model.safetensors"]:
        raise ValueError("The installed model weights failed verification.")
    return model_sha256


def serve(bundle: Path, threads: int, attach_run: Path | None = None, attach_pid: int | None = None,
          *, phone_session: str | None = None, verify_release: bool = False) -> None:
    bundle = bundle.resolve(strict=True)
    model_sha256 = _verify_bundle(bundle, pinned=phone_session is not None or verify_release)
    if not BENCHMARK.is_file():
        raise ValueError("The short monomer benchmark is missing.")
    generator = shutil.which("rfd4-generate")
    if generator is None:
        raise ValueError("Activate the installed Proteina Python environment.")
    os.chdir(ROOT)
    work = ROOT / "outputs" / "phone-cpu"
    work.mkdir(parents=True, exist_ok=True)
    data = ROOT / "data_path"
    data.mkdir(exist_ok=True)
    os.environ.update({
        "CLUSTER": "local", "DATA_PATH": str(data), "DISABLE_CUEQUIVARIANCE": "1",
        "OMP_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": str(threads), "MKL_NUM_THREADS": str(threads),
        "WANDB_MODE": "disabled", "PYTHONUNBUFFERED": "1",
        "HUMAN_PHONE_CPU_BUNDLE": str(bundle), "HUMAN_PHONE_CPU_GENERATOR": generator,
        "HUMAN_PHONE_CPU_LOCK": str(work / "generation.lock"),
    })
    with tempfile.TemporaryDirectory(prefix="bin-", dir=work) as directory:
        wrapper = Path(directory) / "rfd4-generate"
        wrapper.write_text(
            "#!/bin/sh\nexec " + shlex.join([sys.executable, str(Path(__file__).resolve()), "generate"]) + ' "$@"\n',
            encoding="utf-8",
        )
        wrapper.chmod(0o700)
        os.environ["PATH"] = directory + os.pathsep + os.environ["PATH"]
        sys.path.insert(0, str(ROOT / "game-ui"))
        from serve import GameServer

        engine = PhoneCpuEngine(wrapper, threads, model_sha256)
        if attach_run is not None and attach_pid is not None:
            engine.attach_test(attach_run, attach_pid)
        else:
            engine.restore_test()
        with GameServer(4184 if phone_session is not None else PORT,
                        phone_engine=engine, phone_session=phone_session) as server:
            if phone_session is not None:
                Thread(target=_watch_app_session, args=(server, sys.stdin), daemon=True).start()
            print(f"H.U.M.A.N Phone CPU engine · {server.origin}/ · {threads} threads", flush=True)
            server.serve_forever(poll_interval=0.2)


def main() -> None:
    if sys.argv[1:] == ["tools"]:
        with redirect_stdout(sys.stderr):
            inventory = PhoneCpuEngine._probe_tools()
        print(json.dumps(inventory))
        return
    if len(sys.argv) > 1 and sys.argv[1] == "generate":
        _generate(sys.argv[2:])
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-bundle", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--android-app", action="store_true", help="Use the installed Android app session on stdin.")
    parser.add_argument("--verify-release", action="store_true", help="Require the packaged release and settings.")
    parser.add_argument("--attach-run", type=Path, help="Existing phone test output directory")
    parser.add_argument("--attach-pid", type=int, help="Existing phone generation process ID")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    if (args.attach_run is None) != (args.attach_pid is None):
        parser.error("--attach-run and --attach-pid must be supplied together")
    session = sys.stdin.readline(66).strip() if args.android_app else None
    if args.android_app and (len(session) != 64 or any(c not in "0123456789abcdef" for c in session)):
        parser.error("Start this engine through the installed H.U.M.A.N app.")
    serve(args.model_bundle, args.threads, args.attach_run, args.attach_pid,
          phone_session=session, verify_release=args.verify_release)


if __name__ == "__main__":
    main()
