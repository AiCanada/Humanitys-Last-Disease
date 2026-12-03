"""The verified hotspot conditioning and coordinates remain together at launch."""

import gzip
import hashlib
import json
import shlex
import threading
from pathlib import Path, PurePosixPath

import pytest

from rfproteina.disease import cli
from rfproteina.disease.dispatch import execute_generation, generation_requests
from rfproteina.disease.hotspot_preview import HotspotPreview
from rfproteina.disease.shards import shard_for_hosts
from rfproteina.disease.structures import StructureOption, structure_selector

_REFERENCE = Path(__file__).parent / "fixtures" / "hotspot_preview" / "1YCR.cif.gz"
_TARGETS = [
    StructureOption("protein", "P04637", "1YCR", "B", "Human p53", False, "rcsb"),
    StructureOption("protein", "Q00987", "1YCR", "A", "Human MDM2", False, "rcsb"),
]


@pytest.fixture
def approved(tmp_path):
    raw = gzip.decompress(_REFERENCE.read_bytes())
    paths = [tmp_path / f"protein_1YCR_{target.chain}.cif" for target in _TARGETS]
    for path in paths:
        path.write_bytes(raw)
    preview = HotspotPreview(_TARGETS, paths, "protein")
    posted = {}
    for target in _TARGETS:
        selector = structure_selector(target)
        view = preview.viewer_payload(selector)
        serial = next(row[0] for row in view["atoms"] if row[2] == "CA")
        posted[selector] = f"{view['view_id']}|{serial}"
    choices = preview.apply_viewer_choices(posted)
    cli._write_jobs(
        paths, _TARGETS, tmp_path, binder_kind="protein", hotspot_choices=choices, cards=preview.snapshot(),
    )
    return tmp_path


@pytest.mark.parametrize(
    ("defect", "notice"),
    [
        ("edited", "verified hotspot spec.*changed"),
        ("missing", "verified hotspot spec.*missing"),
        ("no_receipt", "missing its job receipt"),
        ("preseal_receipt", "lacks verified hotspot inputs"),
    ],
)
def test_plan_refuses_unverified_yaml_instead_of_falling_back(approved, defect, notice):
    spec = approved / "protein_1YCR_B.yaml"
    job = spec.with_suffix(".job.json")
    receipt = json.loads(job.read_text(encoding="utf-8"))
    assert receipt["hotspot_selection"]["generation_spec_sha256"] == hashlib.sha256(spec.read_bytes()).hexdigest()
    if defect == "edited":
        spec.write_bytes(spec.read_bytes().replace(b"C_HOT:", b"C_RASA:"))
    elif defect == "missing":
        spec.unlink()
        assert spec.with_suffix(".annotated.cif").is_file()
    elif defect == "no_receipt":
        job.unlink()
    else:
        del receipt["hotspot_selection"]["generation_spec_sha256"]
        job.write_text(json.dumps(receipt), encoding="utf-8")
    with pytest.raises(ValueError, match=notice):
        generation_requests(shard_for_hosts(_TARGETS, ["local"]), str(approved))


@pytest.mark.parametrize("defect", ["legacy-receipt", "changed-snapshot"])
def test_direct_manual_job_launch_requires_its_verified_input(tmp_path, defect):
    from rfproteina.disease.hotspots import parse_hotspots
    from rfproteina.disease.jobs import write_job

    target = _TARGETS[0]
    source = tmp_path / "protein_1YCR_B.cif"
    raw = gzip.decompress(_REFERENCE.read_bytes())
    source.write_bytes(raw)
    receipt = write_job(source, tmp_path, chain=target.chain, hotspots=parse_hotspots("3:CA", "peptide"))
    manual = receipt["hotspot_selection"]
    assert manual["mode"] == "manual" and receipt["hotspot_conditioning"]["label_asym_id"] == target.chain
    assert manual["input_sha256"] == hashlib.sha256(raw).hexdigest()
    snapshot = tmp_path / manual["generation_input_cif"]
    assert snapshot != source and snapshot.read_bytes() == raw
    assert manual["generation_spec_sha256"] == hashlib.sha256(source.with_suffix(".yaml").read_bytes()).hexdigest()
    source.write_bytes(raw + b"\n# changed after preparation\n")
    shards = shard_for_hosts([target], ["local"])
    assert len(generation_requests(shards, str(tmp_path))) == 1
    if defect == "legacy-receipt":
        del manual["generation_spec_sha256"]
        source.with_suffix(".job.json").write_text(json.dumps(receipt), encoding="utf-8")
    else:
        snapshot.write_bytes(raw + b"\n# changed after approval\n")
    with pytest.raises(ValueError, match="verified hotspot"):
        generation_requests(shards, str(tmp_path))
    assert not json.loads(source.with_suffix(".job.json").read_bytes())["generation_started"]


def test_queued_local_requests_recheck_the_spec_and_mark_only_jobs_that_launch(approved):
    planned = generation_requests(shard_for_hosts(_TARGETS, ["local"]), str(approved))
    launched = []

    def runner(argv):
        source = next(arg.removeprefix("inputs=") for arg in argv if arg.startswith("inputs="))
        launched.append(Path(source))
        # The other job has passed batch preflight, but is still waiting for the slot.
        other = next(request.local_input for request in planned if request.local_input != launched[0])
        other.write_bytes(other.read_bytes() + b"\n# changed while queued\n")
        return 0

    with pytest.raises(ValueError, match="verified hotspot spec.*changed"):
        execute_generation(
            planned, runner=runner, transfer=lambda *args: pytest.fail("local job must not transfer"),
            local_workers=1, before_start=cli._mark_generation_started,
        )
    assert len(launched) == 1
    for request in planned:
        job = json.loads(request.local_input.with_suffix(".job.json").read_text(encoding="utf-8"))
        assert job["generation_started"] is (request.local_input == launched[0])


def test_same_host_jobs_reuse_local_bytes_but_get_separate_remote_bundles(approved):
    shards = shard_for_hosts(_TARGETS, ["worker", "worker"])
    planned = generation_requests(shards, str(approved), remote_dir="runs")
    assert planned[0].companions[0][0] == planned[1].companions[0][0]
    assert len({PurePosixPath(request.remote_input).parent for request in planned}) == 2
    assert [request.remote_out_dir for request in planned] == ["runs/protein_1YCR_B", "runs/protein_1YCR_A"]
    barrier = threading.Barrier(2, timeout=10)
    remote_files = {}
    lock = threading.Lock()

    def transfer(host, local, remote):
        assert host == "worker"
        with lock:
            assert remote not in remote_files
            remote_files[remote] = local.read_bytes()

    def runner(argv):
        assert argv[:2] == ["ssh", "worker"]
        remote_spec = next(arg.removeprefix("inputs=") for arg in shlex.split(argv[2]) if arg.startswith("inputs="))
        request = next(candidate for candidate in planned if candidate.remote_input == remote_spec)
        # Both runners can enter concurrently without an input upload touching the other bundle.
        barrier.wait()
        with lock:
            assert remote_files[remote_spec] == request.local_input.read_bytes()
            local_cif, remote_cif = request.companions[0]
            assert PurePosixPath(remote_spec).parent == PurePosixPath(remote_cif).parent
            assert remote_files[remote_cif] == local_cif.read_bytes()
        return 0

    assert [result.returncode for result in execute_generation(planned, runner=runner, transfer=transfer)] == [0, 0]


def test_plain_jobs_keep_existing_remote_paths(tmp_path):
    target = _TARGETS[0]
    source = tmp_path / "protein_1YCR_B.cif"
    source.write_bytes(gzip.decompress(_REFERENCE.read_bytes()))
    cli._write_jobs([source], [target], tmp_path, binder_kind="protein")
    request, = generation_requests(shard_for_hosts([target], ["worker"]), str(tmp_path), remote_dir="runs")
    assert request.remote_input == "runs/protein_1YCR_B.yaml"
    assert request.remote_out_dir == "runs/protein_1YCR_B"
    assert request.companions == ((source, "runs/protein_1YCR_B.cif"),)
    assert request.hotspot_spec_sha256 is None


def test_an_interrupted_transfer_does_not_mark_a_remote_job_as_started(approved):
    planned = generation_requests(shard_for_hosts(_TARGETS[:1], ["worker"]), str(approved))

    def transfer(*args):
        raise OSError("copy stopped")

    with pytest.raises(OSError, match="copy stopped"):
        execute_generation(
            planned, runner=lambda argv: pytest.fail("an incomplete upload must not launch"), transfer=transfer,
            before_start=cli._mark_generation_started,
        )
    receipt = json.loads(planned[0].local_input.with_suffix(".job.json").read_text(encoding="utf-8"))
    assert receipt["generation_started"] is False


def test_remote_launch_rechecks_spec_after_transfer(approved):
    planned = generation_requests(shard_for_hosts(_TARGETS[:1], ["worker"]), str(approved))
    spec = planned[0].local_input

    def transfer(host, local, remote):
        if local == spec:
            spec.write_bytes(spec.read_bytes() + b"\n# changed during the transfer\n")

    with pytest.raises(ValueError, match="verified hotspot spec.*changed"):
        execute_generation(
            planned, runner=lambda argv: pytest.fail("a changed input must not launch"), transfer=transfer,
            before_start=cli._mark_generation_started,
        )
    receipt = json.loads(spec.with_suffix(".job.json").read_text(encoding="utf-8"))
    assert receipt["generation_started"] is False
