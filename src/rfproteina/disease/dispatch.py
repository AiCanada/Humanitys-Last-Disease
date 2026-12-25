"""Run planned generation commands on this machine and on remote machines.

Nothing here caps the number of *machines*. How many requests run at once is
capped on each side separately and only when asked: ``local_workers`` bounds the
processes started here, ``remote_workers`` bounds the requests in flight across
all remote machines at once. Unset, either side starts every request of its kind
at once. ``local`` and ``localhost`` run on this machine. Every other host is
reached with ``ssh``.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import secrets
import shlex
import shutil
import subprocess
import sys
import threading
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from rfproteina.disease.design_spec import prepare_design_spec
from rfproteina.disease.hotspot_input import has_file_hotspots
from rfproteina.disease.hotspots import HotspotPatch
from rfproteina.disease.shards import WorkerShard, generation_commands

Runner = Callable[[list[str]], int]
Transfer = Callable[[str, Path, str], None]
Retrieve = Callable[[str, str, Path], None]
LOCAL_HOSTS = frozenset({"local", "localhost"})
#: Generation children started by this process and not yet finished, so that a
#: caller asked to stop has something to act on. Held here rather than returned
#: because ``Runner`` is one injected call returning an exit code, and every
#: caller of it would otherwise have to thread a handle back out.
_running: set[subprocess.Popen[bytes]] = set()
_running_lock = threading.Lock()
#: Finished local starts kept so a later status read can see the exit code.
#: A running child is not counted against this limit and is not dropped.
_FINISHED_JOBS = 64
_jobs: dict[str, _LocalJob] = {}
_job_order: list[str] = []
_key_token: dict[tuple[str, tuple[str, ...]], str] = {}
_PINNED_CIF = re.compile(r"hotspot-input-([0-9a-f]{64})\.cif", re.ASCII)
_SHA256 = re.compile(r"[0-9a-f]{64}", re.ASCII)


@dataclass(frozen=True)
class GenerationRequest:
    """One ``rfd4-generate`` invocation and the files it needs.

    ``companions`` are files that must sit beside a remote condition spec.
    The spec's ``input:`` path is relative to the spec file. Selected hotspot
    jobs also carry the exact condition spec digest from their receipt.
    """

    host: str
    argv: list[str]
    local_input: Path
    remote_input: str
    remote_out_dir: str
    companions: tuple[tuple[Path, str], ...] = ()
    hotspot_spec_sha256: str | None = None
    hotspot_receipt_sha256: str | None = None


@dataclass(frozen=True)
class RunResult:
    """The command that was launched and the code it returned."""

    host: str
    argv: list[str]
    returncode: int


@dataclass
class _LocalJob:
    """One child started from the page, then its exit code after it ends."""

    process: subprocess.Popen[bytes] | None
    returncode: int | None = None


def is_local_host(host: str) -> bool:
    """Whether ``host`` means this machine."""
    return host.strip().casefold() in LOCAL_HOSTS


def generation_requests(
    shards: list[WorkerShard],
    out_dir: str,
    modified_ckpt: Path | None = None,
    remote_dir: str = "disease_runs",
    binder_kind: str | None = None,
    *,
    num_replicates: int | None = None,
) -> list[GenerationRequest]:
    """Pair each planned command with its local input and remote paths.

    ``binder_kind`` is forwarded into the command only when ``modified_ckpt``
    is an existing file, matching ``generation_commands``. A remote directory
    is required only when a request leaves this machine.
    """
    commands = generation_commands(
        shards,
        out_dir,
        modified_ckpt=modified_ckpt,
        binder_kind=binder_kind,
        num_replicates=num_replicates,
    )
    assigned = [(shard.host, structure) for shard in shards for structure in shard.structures]
    if len(commands) != len(assigned):
        raise RuntimeError("Each assigned structure needs one generation command.")
    if any(not is_local_host(host) for host, _structure in assigned) and not remote_dir.strip():
        raise ValueError("A remote directory is required for generation on other machines.")
    requests: list[GenerationRequest] = []
    root = remote_dir.rstrip("/")
    for command, (host, structure) in zip(commands, assigned, strict=True):
        filename = _command_input_name(command)
        local_input = Path(out_dir) / filename
        verified = _selected_hotspot_plan(local_input)
        inputs_root = root
        if verified and not is_local_host(host):
            # Keep the relative-CIF bundle together without letting another
            # request truncate a file this one may already be reading.
            inputs_root = f"{root}/.hotspot-inputs/{secrets.token_hex(16)}"
        companions = _companions(local_input, inputs_root)
        if verified:
            expected_cif, digest, receipt_digest = verified
            if not companions or companions[0][0] != local_input.with_name(expected_cif):
                raise ValueError(
                    f"The verified hotspot spec {local_input.name} names a different CIF. Prepare it again."
                )
        else:
            digest = None
            receipt_digest = None
            if companions and _PINNED_CIF.fullmatch(companions[0][0].name):
                raise ValueError(f"The verified hotspot spec {local_input.name} is missing its job receipt.")
        request = GenerationRequest(
            host=host,
            argv=command,
            local_input=local_input,
            remote_input=f"{inputs_root}/{filename}",
            remote_out_dir=f"{root}/{structure.group}_{structure.entry_id}_{structure.chain}",
            companions=companions,
            hotspot_spec_sha256=digest,
            hotspot_receipt_sha256=receipt_digest,
        )
        _check_generation_inputs(request)
        requests.append(request)
    return requests


def execution_argv(request: GenerationRequest) -> list[str]:
    """Argv for this machine, or an ``ssh`` argv that carries the remote paths."""
    if is_local_host(request.host):
        return list(request.argv)
    remote = [_rewrite(part, request) for part in request.argv]
    return ["ssh", request.host, shlex.join(remote)]


def execute_generation(
    requests: list[GenerationRequest],
    *,
    runner: Runner,
    transfer: Transfer,
    retrieve: Retrieve | None = None,
    local_workers: int | None = None,
    remote_workers: int | None = None,
    before_start: Callable[[GenerationRequest], None] | None = None,
) -> list[RunResult]:
    """Start every request. Local and remote requests run at the same time.

    ``local_workers`` limits only this machine. ``remote_workers`` limits how
    many requests are in flight on remote machines **at once, across all of
    them**. ``None`` on either side starts every request of that kind at once,
    which is what both did before the remote limit existed, so an unset limit
    changes nothing.

    The two counts are separate because they bound different things. Local
    workers bound processes competing for one machine's CPU and GPU. Remote
    workers bound the fan-out itself -- the concurrent ssh sessions and file
    transfers this machine opens -- which is why the remote slot is held for the
    whole leg, transfers included, and not just for the run.

    A per-machine remote limit is a different question and is not this: the host
    list already answers it, because a name repeated in that list is a second
    worker on that machine.

    ``before_start`` runs immediately before each runner, after checking inputs
    and completing transfers. A rejected job does not call it.
    """
    if local_workers is not None and local_workers < 1:
        raise ValueError("Local workers must be at least 1. Omit the limit to start every local request.")
    if remote_workers is not None and remote_workers < 1:
        raise ValueError("Remote workers must be at least 1. Omit the limit to start every remote request.")
    for request in requests:
        _check_generation_inputs(request, verify_receipt=True)
    local_count = sum(1 for request in requests if is_local_host(request.host))
    remote_count = len(requests) - local_count
    slots = threading.Semaphore(local_workers if local_workers is not None else max(local_count, 1))
    remote_slots = threading.Semaphore(remote_workers if remote_workers is not None else max(remote_count, 1))

    def launch(request: GenerationRequest) -> RunResult:
        argv = execution_argv(request)
        # A queued request may acquire its slot long after the batch was checked.
        # Recheck the approved inputs before they are used or transferred.
        if is_local_host(request.host):
            with slots:
                _check_generation_inputs(request)
                if before_start is not None:
                    before_start(request)
                code = runner(argv)
        else:
            with remote_slots:
                _check_generation_inputs(request)
                transfer(request.host, request.local_input, request.remote_input)
                for local_path, remote_path in request.companions:
                    transfer(request.host, local_path, remote_path)
                if request.hotspot_spec_sha256 is not None:
                    _check_generation_inputs(request)
                if before_start is not None:
                    before_start(request)
                code = runner(argv)
                if code == 0 and retrieve is not None:
                    retrieve(request.host, request.remote_out_dir, request.local_input.parent)
        return RunResult(host=request.host, argv=argv, returncode=code)

    if not requests:
        return []
    with ThreadPoolExecutor(max_workers=len(requests)) as pool:
        return list(pool.map(launch, requests))


_local_jobs: dict[tuple[str, tuple[str, ...]], subprocess.Popen[bytes]] = {}


def _local_key(argv: list[str], cwd: Path) -> tuple[str, tuple[str, ...]]:
    return (str(Path(cwd).resolve()), tuple(argv))


def _remember_exit_locked(token: str, code: int) -> None:
    """Store an exit and keep that token among the most recent finished records."""
    job = _jobs.get(token)
    if job is None or job.returncode is not None:
        return
    job.returncode = code
    job.process = None
    if token in _job_order:
        _job_order.remove(token)
        _job_order.append(token)
    _evict_finished_locked()


def _evict_finished_locked() -> None:
    """Drop the earliest finished records past :data:`_FINISHED_JOBS`.

    A running child stays where it was registered. Finishing moves that token
    to the end of ``_job_order``, so the records dropped here finished first.
    """
    finished = [
        token for token in _job_order
        if (job := _jobs.get(token)) is not None and job.returncode is not None
    ]
    overflow = len(finished) - _FINISHED_JOBS
    if overflow <= 0:
        return
    drop = set(finished[:overflow])
    _job_order[:] = [token for token in _job_order if token not in drop]
    for token in drop:
        _jobs.pop(token, None)
    for key, token in list(_key_token.items()):
        if token in drop:
            del _key_token[key]


def local_job_token(argv: list[str], cwd: Path) -> str | None:
    """The token for the latest ``start_local`` of this folder and command."""
    with _running_lock:
        return _key_token.get(_local_key(argv, cwd))


def local_job_status(token: str) -> str | None:
    """``running``, ``finished``, or ``failed`` for a known token.

    ``None`` means this process no longer has that start. The result names no
    folder, command, or exit text.
    """
    if not isinstance(token, str) or not token:
        return None
    with _running_lock:
        job = _jobs.get(token)
        if job is None:
            return None
        if job.returncode is None and job.process is not None:
            code = job.process.poll()
            if code is None:
                return "running"
            _remember_exit_locked(token, code)
            job = _jobs.get(token)
            if job is None:
                return None
        if job.returncode == 0:
            return "finished"
        return "failed"


def start_local(argv: list[str], *, cwd: Path) -> int:
    """Start ``argv`` in ``cwd`` and return the child pid without waiting.

    A second request with the same folder and command returns the pid of the
    child that is still running. The child is registered with :func:`stop_running`
    until it exits. Its exit code stays available through :func:`local_job_status`.
    """
    if not argv:
        raise ValueError("A generation command needs a program to run.")
    folder = Path(cwd).resolve()
    if not folder.is_dir():
        raise OSError(f"The Proteina input folder is missing: {folder.name}")
    key = _local_key(argv, folder)
    program = local_program(argv[0])
    with _running_lock:
        existing = _local_jobs.get(key)
        if existing is not None and existing.poll() is None:
            return existing.pid
        process = subprocess.Popen([program, *argv[1:]], cwd=folder)
        token = secrets.token_urlsafe(16)
        while token in _jobs:
            token = secrets.token_urlsafe(16)
        _jobs[token] = _LocalJob(process)
        _job_order.append(token)
        _key_token[key] = token
        _running.add(process)
        _local_jobs[key] = process
        _evict_finished_locked()

    def _wait() -> None:
        code = 1
        try:
            code = process.wait()
        finally:
            with _running_lock:
                job = _jobs.get(token)
                if job is not None and job.returncode is None:
                    _remember_exit_locked(
                        token, process.returncode if process.returncode is not None else code,
                    )
                _running.discard(process)
                if _local_jobs.get(key) is process:
                    _local_jobs.pop(key, None)
                _evict_finished_locked()

    threading.Thread(target=_wait, name="proteina-page", daemon=True).start()
    return process.pid


def subprocess_runner(argv: list[str]) -> int:
    """Run ``argv`` on this machine and return its exit code.

    The child is held in :data:`_running` while it runs, so :func:`stop_running`
    can end it. Generation is the long step -- hours -- and with no handle on the
    child a caller that has been asked to stop can only wait for it. Remote
    requests come through here too: their ``argv`` is the ``ssh`` command.

    An interrupt kills the child and is re-raised, which is what
    ``subprocess.run`` did and what Ctrl-C at the panel still expects.
    """
    if not argv:
        raise ValueError("A generation command needs a program to run.")
    process = subprocess.Popen([local_program(argv[0]), *argv[1:]])
    with _running_lock:
        _running.add(process)
    try:
        return process.wait()
    except BaseException:
        process.kill()
        process.wait()
        raise
    finally:
        with _running_lock:
            _running.discard(process)


def stop_local(token: str) -> str | None:
    """Stop the one local child named by ``token``.

    Other children keep running. A child that has already exited keeps that
    result. ``None`` means this process has no such start. The result names no
    folder, command, or exit text. This does not take the start lock.
    """
    if not isinstance(token, str) or not token:
        return None
    with _running_lock:
        job = _jobs.get(token)
        if job is None:
            return None
        process = job.process if job.returncode is None else None
    if process is not None:
        try:
            process.terminate()
        except OSError:
            pass
        try:
            process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            try:
                process.kill()
            except OSError:
                pass
            try:
                process.wait(timeout=2)
            except subprocess.TimeoutExpired:
                return local_job_status(token)
    return local_job_status(token)


def stop_running() -> int:
    """End every generation child this process started, and say how many there were.

    ``terminate`` rather than ``kill``, so the child can close what it was
    writing. A terminated child makes ``wait`` return a negative code, which
    reaches the caller as an ordinary failed request rather than an exception.

    This is best effort by nature: for a remote host the signal reaches the local
    ``ssh``, not the job on the other machine, and a file copy already in flight
    is not held here at all.
    """
    with _running_lock:
        processes = list(_running)
    for process in processes:
        try:
            process.terminate()
        except OSError:
            continue
    return len(processes)


def local_program(name: str) -> str:
    """``name`` as something this machine can start.

    ``rfd4-generate`` is a console script of the environment that installed this
    package, so it is on ``PATH`` only while that environment is activated. The
    panel is normally started by its own path instead -- ``.venv/bin/human``, or
    ``.venv/bin/python -m`` -- and neither puts ``.venv/bin`` on ``PATH``. The
    script is then sitting beside the running interpreter and is still not found,
    which is the reported "No such file or directory: 'rfd4-generate'".

    A name carrying a directory is already a path and is left alone, as is one
    ``PATH`` resolves. A name found nowhere is left alone too, so the error still
    names what is missing rather than a path it guessed at. Only this machine's
    own commands come through here: a command for another machine is carried by
    ``ssh``, and that machine's ``PATH`` is the one that has to find it.
    """
    if os.sep in name or (os.altsep is not None and os.altsep in name):
        return name
    found = shutil.which(name)
    if found is not None:
        return found
    beside = Path(sys.executable).parent / name
    for candidate in (beside, beside.with_name(f"{beside.name}.exe")):
        if candidate.is_file():
            return str(candidate)
    return name


def scp_transfer(host: str, local_path: Path, remote_path: str) -> None:
    """Copy one generation file to ``host`` before generation."""
    parent = str(Path(remote_path).parent).replace("\\", "/")
    if parent in {"", "."}:
        parent = "."
    subprocess.run(["ssh", host, f"mkdir -p {shlex.quote(parent)}"], check=True)
    subprocess.run(["scp", "-q", str(local_path), f"{host}:{remote_path}"], check=True)


def scp_retrieve(host: str, remote_out_dir: str, local_out_dir: Path) -> None:
    """Copy a finished remote output directory back to this machine."""
    local_out_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run(["scp", "-q", "-r", f"{host}:{remote_out_dir}", str(local_out_dir)], check=True)


def _command_input_name(command: list[str]) -> str:
    for part in command:
        if part.startswith("inputs="):
            return Path(part.split("=", 1)[1]).name
    raise RuntimeError("Each generation command needs an inputs path.")


def _companions(local_input: Path, root: str) -> tuple[tuple[Path, str], ...]:
    if not local_input.name.endswith(".yaml"):
        return ()
    companion = _condition_spec_input(local_input)
    return ((companion, f"{root}/{companion.name}"),)


def _selected_hotspot_plan(path: Path, *, verify_contents: bool = True) -> tuple[str, str, str] | None:
    """Read the receipt even if the chosen input fell back from YAML to a CIF."""
    name = path.name.removesuffix(".annotated.cif") if path.name.endswith(".annotated.cif") else path.stem
    receipt = path.with_name(f"{name}.job.json")
    if not receipt.is_file():
        return None
    job = json.loads(receipt.read_text(encoding="utf-8"))
    if not isinstance(job, dict):
        raise ValueError(f"Invalid generation job receipt {receipt.name}.")
    selection = job.get("hotspot_selection")
    if not isinstance(selection, dict) or selection.get("mode") not in {"manual", "selected"}:
        if "hotspot_conditioning" in job:
            raise ValueError(f"The receipt for {name} lacks verified hotspot inputs. Prepare the job again.")
        return None
    if path.suffix != ".yaml":
        raise ValueError(f"The verified hotspot spec {name}.yaml is missing. Prepare the job again.")
    cif, spec_digest = selection.get("generation_input_cif"), selection.get("generation_spec_sha256")
    input_digest = selection.get("input_sha256")
    if (
        not isinstance(spec_digest, str) or not _SHA256.fullmatch(spec_digest)
        or not isinstance(input_digest, str) or not _SHA256.fullmatch(input_digest)
        or cif != f"hotspot-input-{input_digest}.cif"
    ):
        raise ValueError(f"The receipt for {name} lacks verified hotspot inputs. Prepare the job again.")
    # Metadata unrelated to conditioning, such as a sibling job's progress, can
    # change independently. Bind the scientific evidence that was actually checked.
    proof = [selection, job.get("hotspot_conditioning"), job.get("binder_kind")]
    receipt_digest = hashlib.sha256(json.dumps(proof, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if not verify_contents:
        return cif, spec_digest, receipt_digest
    # Hashes in an old or edited receipt can agree with each other without
    # describing an approved structure. Reconstruct the effective public spec
    # from its exact input and atom record before accepting a generation plan.
    _check_bound_file(path, spec_digest, "spec")
    source = path.with_name(cif)
    _check_bound_file(source, input_digest, "input")
    try:
        record = job["hotspot_conditioning"]
        request = tuple((row["label_seq_id"], atom) for row in record["residues"] for atom in row["label_atom_ids"])
        if not request or not isinstance(job["binder_kind"], str) or not isinstance(record["label_asym_id"], str):
            raise ValueError("Missing hotspot atoms, chain or binder kind.")
        chain = record["label_asym_id"]
        if selection["mode"] == "selected":
            patch = HotspotPatch(chain, tuple((row["label_seq_id"], tuple(row["label_atom_ids"]))
                                              for row in record["residues"]))
            expected = prepare_design_spec(
                source, path.parent, chain=chain, binder_kind=job["binder_kind"], hotspot_patch=patch,
                study_selection=selection, prefer_label_chain=True,
            )
        else:
            expected = prepare_design_spec(
                source, path.parent, chain=chain, binder_kind=job["binder_kind"], hotspots=request,
                prefer_label_chain=True,
            )
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid verified hotspot receipt for {name}: {exc}") from exc
    if (
        expected is None or expected.hotspot_patch is None or expected.hotspot_patch.record() != record
        or hashlib.sha256(expected.text.encode()).hexdigest() != spec_digest
    ):
        raise ValueError(f"The verified hotspot receipt for {name} does not match its generated spec.")
    return cif, spec_digest, receipt_digest


def _has_unsealed_hotspots(path: Path) -> bool:
    if not path.is_file():
        return False
    text = path.read_text(encoding="utf-8")
    if path.suffix != ".yaml":
        return has_file_hotspots(text)
    import yaml

    data = yaml.safe_load(text)
    return isinstance(data, dict) and any(
        isinstance(job, dict) and isinstance(job.get("conditions"), dict) and "C_HOT" in job["conditions"]
        for job in data.values()
    )


def _check_generation_inputs(request: GenerationRequest, *, verify_receipt: bool = False) -> None:
    for path, _ in request.companions:
        if expected := _PINNED_CIF.fullmatch(path.name):
            _check_bound_file(path, expected[1], "input")
    if request.hotspot_spec_sha256 is None:
        if _has_unsealed_hotspots(request.local_input):
            raise ValueError(f"The verified hotspot input {request.local_input.name} is missing its job receipt.")
        return
    _check_bound_file(request.local_input, request.hotspot_spec_sha256, "spec")
    plan = _selected_hotspot_plan(request.local_input, verify_contents=verify_receipt)
    if plan is None or len(request.companions) != 1:
        raise ValueError(f"The verified hotspot spec {request.local_input.name} is missing its job receipt or input.")
    expected_name, digest, receipt_digest = plan
    if request.hotspot_receipt_sha256 != receipt_digest:
        raise ValueError(f"The verified hotspot receipt for {request.local_input.name} changed after planning.")
    local_path, remote_path = request.companions[0]
    expected_remote = f"{request.remote_input.rsplit('/', 1)[0]}/{expected_name}"
    if (
        digest != request.hotspot_spec_sha256 or local_path != request.local_input.with_name(expected_name)
        or (not is_local_host(request.host) and remote_path != expected_remote)
    ):
        raise ValueError(f"The verified hotspot spec {request.local_input.name} does not match its receipt.")
    inputs = [Path(part.removeprefix("inputs=")) for part in request.argv if part.startswith("inputs=")]
    if inputs != [request.local_input]:
        raise ValueError(f"The verified hotspot command must use the reviewed spec {request.local_input.name}.")


def _check_bound_file(path: Path, digest: str, kind: str) -> None:
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"The verified hotspot {kind} {path.name} is no longer a regular file.")
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != digest:
            raise ValueError(f"The verified hotspot {kind} {path.name} changed. Prepare the job again.")


def _condition_spec_input(spec_path: Path) -> Path:
    for line in spec_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped.startswith("input:"):
            continue
        raw = stripped.split(":", 1)[1].strip()
        if len(raw) >= 2 and raw[0] == raw[-1] and raw[0] in {'"', "'"}:
            raw = raw[1:-1]
        if not raw:
            break
        path = Path(raw) if Path(raw).is_absolute() else spec_path.parent / raw
        if not path.is_file():
            raise ValueError(f"Condition spec {spec_path.name} names missing input {raw}.")
        return path
    raise ValueError(f"Condition spec {spec_path.name} has no input file.")


def _rewrite(part: str, request: GenerationRequest) -> str:
    if part.startswith("inputs="):
        return f"inputs={request.remote_input}"
    if part.startswith("out_dir="):
        return f"out_dir={request.remote_out_dir}"
    return part
