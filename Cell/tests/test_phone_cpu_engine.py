"""Check the local phone generation route without starting a model."""

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from Cell.phone_cpu_engine import (
    MODEL_HASHES, REVISION, SEED, PhoneCpuEngine, _generator_memory, _verified_test_result, _verify_bundle,
    _watch_app_session, cpu_arguments,
)

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "game-ui"))
from serve import GameServer  # noqa: E402


class PhoneCpuArgumentsTest(unittest.TestCase):
    def test_packaged_model_and_settings_are_checked_on_reopen(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            bundle = Path(temp)
            config = bundle / "config.json"
            model = bundle / "model.safetensors"
            config.write_text('{"model_type":"rfd4_proteina","format_version":1}', encoding="utf8")
            model.write_bytes(b"test weights")
            pinned = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in [config, model]}
            with patch.dict(MODEL_HASHES, pinned):
                self.assertEqual(_verify_bundle(bundle, pinned=True), pinned[model.name])
                model.write_bytes(b"changed")
                with self.assertRaisesRegex(ValueError, "weights failed verification"):
                    _verify_bundle(bundle, pinned=True)
                config.write_bytes(config.read_bytes() + b" ")
                with self.assertRaisesRegex(ValueError, "configuration failed verification"):
                    _verify_bundle(bundle, pinned=True)

    def test_local_cpu_keeps_requested_design_and_pinned_weights(self) -> None:
        bundle = Path("/root/model-bundle")
        args = cpu_arguments([
            "inputs=design.cif", "num_replicates=2", "seed=12", "recycle_strategy=medium/flat",
            "hardware.accelerator=gpu", "nn.tri_mult_backend=cuequivariance", "metrics_tags=[design]",
        ], bundle)
        self.assertIn("inputs=design.cif", args)
        self.assertIn("seed=12", args)
        self.assertIn("num_replicates=2", args)
        self.assertIn("recycle_strategy=medium/flat", args)
        self.assertIn("metrics_tags=[design]", args)
        self.assertIn("hardware.accelerator=cpu", args)
        self.assertIn("nn.tri_mult_backend=torch", args)
        self.assertIn("precision=32-true", args)
        self.assertIn(f"hf_ckpt_path={json.dumps(str(bundle))}", args)
        self.assertIn(f"hf_ckpt_revision={REVISION}", args)
        self.assertNotIn("hardware.accelerator=gpu", args)

    def test_explicit_native_checkpoint_and_other_revision(self) -> None:
        args = cpu_arguments(["hf_ckpt_path=null", "ckpt_name=selected.ckpt"], Path("bundle"))
        self.assertIn("hf_ckpt_path=null", args)
        self.assertIn("ckpt_name=selected.ckpt", args)
        with self.assertRaisesRegex(ValueError, "revision differs"):
            cpu_arguments(["hf_ckpt_revision=another"], Path("bundle"))


class PhoneCpuRoutesTest(unittest.TestCase):
    def test_close_control_pipe_ends_only_its_phone_session(self) -> None:
        with GameServer(0) as server:
            reader, writer = os.pipe()
            with os.fdopen(reader, "r") as pipe:
                serve = threading.Thread(target=server.serve_forever, daemon=True)
                watcher = threading.Thread(target=_watch_app_session, args=(server, pipe), daemon=True)
                serve.start()
                watcher.start()
                try:
                    with urlopen(server.origin + "/", timeout=3) as response:
                        self.assertEqual(response.status, 200)
                    self.assertTrue(serve.is_alive())
                finally:
                    os.close(writer)
                watcher.join(timeout=4)
                serve.join(timeout=4)
                self.assertFalse(watcher.is_alive())
                self.assertFalse(serve.is_alive())

    def test_phone_tools_are_local_and_do_not_run_a_screen(self) -> None:
        engine = PhoneCpuEngine(Path("unused"), 4, "abc")
        with GameServer(0, phone_engine=engine) as server:
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                with patch("serve.discover_remote_machines") as discovery:
                    with urlopen(server.origin + "/api/machines", timeout=3) as response:
                        machines = json.load(response)
                    discovery.assert_not_called()
                self.assertEqual(machines["hosts"], [])
                self.assertEqual(machines["system"], "Phone CPU")
                req = Request(server.origin + "/api/machines/browse", b"{}", {
                    "Content-Type": "application/json", "Origin": server.origin, "X-Game-UI": "1",
                })
                with self.assertRaises(HTTPError) as error:
                    urlopen(req, timeout=3)
                self.assertEqual(error.exception.code, 403)
                with patch("rfproteina.disease.screen_selection.installations", return_value={}) as probes:
                    report = engine._probe_tools()
                    probes.assert_called_once_with()
                process = subprocess.CompletedProcess([], 0, stdout=json.dumps(report).encode())
                with patch("Cell.phone_cpu_engine.subprocess.run", return_value=process) as run:
                    with urlopen(server.origin + "/api/phone-engine/tools", timeout=10) as response:
                        tools = json.load(response)
                    self.assertEqual(run.call_args.args[0][-1], "tools")
                    self.assertEqual(run.call_args.kwargs["stdin"], subprocess.DEVNULL)
                self.assertTrue(tools["refolds"])
                self.assertTrue(tools["validation"])
                self.assertTrue(tools["screens"])
                self.assertTrue(all(row["installed"] is None for row in tools["screens"]))
                self.assertEqual(engine.status()["test"]["state"], "idle")
            finally:
                server.shutdown()
                thread.join(timeout=5)

    def test_phone_refuses_remote_workers_even_with_a_saved_form(self) -> None:
        from rfproteina.disease.ui import _hosts_from_fields

        with patch.dict("os.environ", {"HUMAN_PHONE_CPU_BUNDLE": "/test/model"}):
            self.assertIsNone(_hosts_from_fields({"where": ["local"]}))
            for value in ["remote", "local-and-remote", "local"]:
                with self.assertRaisesRegex(ValueError, "this phone"):
                    _hosts_from_fields({"where": [value], "hosts": ["worker"]})

    def test_installed_engine_accepts_only_its_own_session(self) -> None:
        class Engine:
            calls = 0

            def status(self) -> dict:
                return {"mode": "phone-cpu", "test": {"state": "idle"}}

            def start_test(self, residues: int = 100) -> dict:
                self.calls += 1
                return self.status()

        engine = Engine()
        for invalid in ("", "a" * 63, "g" * 64):
            with self.assertRaises(ValueError):
                GameServer(0, phone_engine=engine, phone_session=invalid)
        token = "7b" * 32
        with self.assertRaises(ValueError):
            GameServer(0, phone_session=token)
        with GameServer(0, phone_engine=engine, phone_session=token) as server:
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                url = server.origin + "/api/phone-engine"
                headers = {"Content-Type": "application/json", "Origin": server.origin, "X-Game-UI": "1"}
                for cookie in ("", "Other=" + token, "HumanPhone=" + "9" * 64):
                    headers["Cookie"] = cookie
                    for req in (Request(url, headers=headers), Request(url + "/test", b"{}", headers)):
                        with self.assertRaises(HTTPError) as error:
                            urlopen(req, timeout=3)
                        self.assertEqual(error.exception.code, 403)
                        self.assertNotIn(token.encode(), error.exception.read())
                self.assertEqual(engine.calls, 0)
                headers["Cookie"] = "HumanPhone=" + token
                for extra in ({"Origin": "http://127.0.0.1:4177"}, {"Sec-Fetch-Site": "cross-site"},
                              {"Cookie": "HumanMirror4182=" + token},
                              {"Cookie": "HumanPhone=" + token + "; HumanPhone=" + token}):
                    denied = {**headers, **extra}
                    for req in (Request(url, headers=denied), Request(url + "/test", b"{}", denied)):
                        with self.assertRaises(HTTPError) as error:
                            urlopen(req, timeout=3)
                        self.assertEqual(error.exception.code, 403)
                        self.assertNotIn(token.encode(), error.exception.read())
                self.assertEqual(engine.calls, 0)
                with urlopen(Request(url, headers=headers), timeout=3) as response:
                    self.assertEqual(json.load(response)["mode"], "phone-cpu")
                with urlopen(Request(url + "/test", b"{}", headers), timeout=3) as response:
                    self.assertEqual(response.status, 200)
                self.assertEqual(engine.calls, 1)
            finally:
                server.shutdown()
                thread.join(timeout=5)

    def test_only_selected_phone_engine_starts_local_test(self) -> None:
        class Engine:
            calls = 0

            def status(self) -> dict:
                return {"mode": "phone-cpu", "test": {"state": "idle"}}

            def start_test(self, residues: int = 100) -> dict:
                self.calls += 1
                return {"mode": "phone-cpu", "test": {"state": "running", "requestedResidues": residues}}

        engine = Engine()
        with GameServer(0, phone_engine=engine) as server:
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                url = server.origin + "/api/phone-engine"
                with urlopen(url, timeout=3) as response:
                    self.assertEqual(json.load(response)["mode"], "phone-cpu")
                missing_origin = Request(url + "/test", b"{}", {"Content-Type": "application/json"})
                with self.assertRaises(HTTPError) as error:
                    urlopen(missing_origin, timeout=3)
                self.assertEqual(error.exception.code, 403)
                headers = {"Content-Type": "application/json", "Origin": server.origin, "X-Game-UI": "1"}
                bad = Request(url + "/test", b'{"command":"unexpected"}', headers)
                with self.assertRaises(HTTPError) as error:
                    urlopen(bad, timeout=3)
                self.assertEqual(error.exception.code, 400)
                self.assertEqual(engine.calls, 0)
                with urlopen(Request(url + "/test", b"{}", headers), timeout=3) as response:
                    self.assertEqual(json.load(response)["test"]["requestedResidues"], 100)
                self.assertEqual(engine.calls, 1)
                with urlopen(Request(url + "/test", b'{"residues":200}', headers), timeout=3) as response:
                    self.assertEqual(json.load(response)["test"]["requestedResidues"], 200)
                self.assertEqual(engine.calls, 2)
                with self.assertRaises(HTTPError) as error:
                    urlopen(Request(url + "/test", b'{"residues":201}', headers), timeout=3)
                self.assertEqual(error.exception.code, 400)
                self.assertEqual(engine.calls, 2)
            finally:
                server.shutdown()
                thread.join(timeout=5)


class PhoneCpuResultTest(unittest.TestCase):
    def test_generator_memory_keeps_samples_and_peak_separate(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "status"
            self.assertEqual(_generator_memory(path), {})
            path.write_text("VmRSS:\t1024 kB\nVmHWM:\t4096 kB\nVmSize: 8192 kB\n")
            self.assertEqual(_generator_memory(path), {"sampledRssKiB": 1024, "peakRssKiB": 4096})
            path.write_text("VmRSS: 240 MB\nVmHWM: invalid kB\n")
            self.assertEqual(_generator_memory(path), {})

    def test_reopen_saved_result_requires_same_archive_and_weights(self) -> None:
        with tempfile.TemporaryDirectory() as temp, patch("Cell.phone_cpu_engine.ROOT", Path(temp)):
            root = Path(temp)
            run = root / "runs" / "phone-cpu-tests" / "monomer-example"
            output = run / "inference_samples" / "monomer-short_generated.cif"
            output.parent.mkdir(parents=True)
            output.write_bytes(b"data_saved\n")
            (run / "phone-cpu-run.json").write_text(json.dumps({
                "requested_residues": 100, "revision": REVISION, "seed": SEED, "model_sha256": "abc",
            }), encoding="utf-8")
            (run / "inference_metrics").mkdir()
            (run / "inference_metrics" / "aggregation_sources.csv").touch()
            saved = (root / "disease_runs" / "generations" / "Phone CPU test" / "Monomer"
                     / f"phone-cpu_{run.name}_A")
            archived = saved / output.relative_to(run)
            archived.parent.mkdir(parents=True)
            archived.write_bytes(output.read_bytes())
            (saved / "generation.json").write_text(json.dumps({
                "entry_id": run.name, "group": "phone-cpu", "target_id": "Monomer",
            }), encoding="utf-8")
            with patch("Cell.phone_cpu_engine._verified_test_result", return_value=(
                    output, {"atoms": 866, "residues": 100})) as verify:
                engine = PhoneCpuEngine(Path("unused"), 4, "abc")
                engine.restore_test()
                verify.assert_called_once_with(run, 100)
                restored = engine.status()["test"]
                self.assertTrue(restored["restored"])
                self.assertIsNone(restored["exitStatus"])
                self.assertEqual(restored["state"], "complete")
                self.assertEqual(restored["sampleName"], output.name)
                different = PhoneCpuEngine(Path("unused"), 4, "changed")
                different.restore_test()
                self.assertEqual(different.status()["test"]["state"], "idle")
                archived.write_bytes(b"data_edited\n")
                edited = PhoneCpuEngine(Path("unused"), 4, "abc")
                edited.restore_test()
                self.assertEqual(edited.status()["test"]["state"], "idle")

    def test_saved_reports_verify_without_a_console_completion_line(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            sample = run / "inference_samples" / "monomer-short" / "monomer-short_generated.cif"
            sample.parent.mkdir(parents=True)
            sample.write_text(
                "data_monomer\nloop_\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
                "_atom_site.label_asym_id\n_atom_site.label_seq_id\n"
                + "".join(f"{index} 0.0 1.0 A {index}\n" for index in range(1, 101)),
                encoding="utf-8",
            )
            reports = run / "inference_metrics"
            reports.mkdir()
            per_example = reports / "per_example_metrics.csv"
            per_example.write_text(
                "example_id,seed,generation.args.nsteps,ckpt_name,designed_structure_path\n"
                f"monomer-short,{SEED}.0,60.0,model.safetensors,{sample.name}\n",
                encoding="utf-8",
            )
            aggregate = reports / "aggregated_metrics.csv"
            aggregate.write_text("example_id\n", encoding="utf-8")
            (reports / "aggregation_sources.csv").write_text(
                "kind,source,mtime_ns,sha256\n"
                + "".join(f"report,{path.name},,{hashlib.sha256(path.read_bytes()).hexdigest()}\n"
                          for path in (per_example, aggregate)),
                encoding="utf-8",
            )
            self.assertEqual(_verified_test_result(run), (sample, {"residues": 100, "atoms": 100}))
            with self.assertRaisesRegex(ValueError, "200-residue monomer"):
                _verified_test_result(run, 200)
            aggregate.write_text("example_id\nchanged\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "receipt does not match"):
                _verified_test_result(run)
