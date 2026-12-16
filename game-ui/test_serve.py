"""Regression checks for the game's separate local settings interface."""

from __future__ import annotations

import http.client
import json
import os
import tempfile
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from library import RECORD_LIMIT
from serve import AI_SYSTEM_MESSAGE, STRUCTURE_EVIDENCE_SYSTEM, GameServer
from workflow import WorkflowError

from rfproteina.disease.key_store import (
    KeySlot,
    key_directory,
    load_key_slots,
    load_model_choices,
    save_api_keys,
    save_key_slots,
    save_model_choices,
)
from rfproteina.disease.lookup import Disease
from rfproteina.disease.research import MISSING_PROMPT, RANK_PROMPT, _missing_prompt, _rank_prompt, model_choices, panel_model
from rfproteina.disease.structures import StructureOption


class SettingsTest(unittest.TestCase):
    def setUp(self) -> None:
        directory = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(patch.dict(os.environ, {"RFD4_KEY_DIR": directory}))
        self.server = self.enterContext(GameServer(0))
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()
        self.addCleanup(self.thread.join)
        self.addCleanup(self.server.shutdown)

    def request(self, path: str, body: dict | None = None, *, origin: str | None = None) -> tuple[int, dict]:
        headers = {}
        data = None
        if body is not None:
            headers = {
                "Content-Type": "application/json",
                "X-Game-UI": "1",
                "Origin": origin or self.server.origin,
            }
            data = json.dumps(body, ensure_ascii=False).encode()
        request = Request(self.server.origin + path, data=data, headers=headers)
        try:
            reply = urlopen(request, timeout=4)
        except HTTPError as error:
            reply = error
        with reply:
            return reply.status, json.load(reply)

    def test_key_updates_preserve_existing_slots_and_hide_secrets(self) -> None:
        save_api_keys({"grok": "test-legacy-secret", "openai": "test-other-secret"})
        _, started = self.request("/api/settings")
        self.assertEqual(started["keys"]["grok"]["slots"], [{"model": ""}])
        add = {
            "mode": "add",
            "provider": "grok",
            "secret": "test-added-secret",
            "revision": started["keys"]["grok"]["revision"],
        }
        status, answer = self.request("/api/keys", add)
        self.assertEqual(status, 200)
        self.assertNotIn("test-added-secret", json.dumps(answer))
        self.assertNotIn(b"test-added-secret", (key_directory() / "api_keys.json").read_bytes())
        self.assertEqual(load_key_slots()["openai"], (KeySlot("test-other-secret", ""),))
        self.assertEqual(self.request("/api/keys", add)[0], 409)
        self.assertEqual(len(load_key_slots()["grok"]), 2)

        grok = next(provider for provider in started["providers"] if provider["id"] == "grok")
        chosen = grok["choices"][1]["id"]
        edit = {
            "mode": "edit",
            "provider": "grok",
            "index": 0,
            "model": chosen,
            "revision": answer["keys"]["grok"]["revision"],
        }
        status, edited = self.request("/api/keys", edit)
        self.assertEqual(status, 200)
        self.assertEqual(load_key_slots()["grok"][0], KeySlot("test-legacy-secret", chosen))

        remove = {"mode": "remove", "provider": "grok", "index": 1, "revision": edited["keys"]["grok"]["revision"]}
        self.assertEqual(self.request("/api/keys", remove)[0], 200)
        self.assertEqual(load_key_slots()["grok"], (KeySlot("test-legacy-secret", chosen),))

    def test_model_save_requires_same_origin_and_valid_choice(self) -> None:
        _, settings = self.request("/api/settings")
        provider = settings["providers"][0]
        chosen = provider["choices"][1]["id"]
        update = {provider["id"]: chosen}
        self.assertEqual(self.request("/api/models", update, origin="http://127.0.0.1:9999")[0], 403)
        self.assertEqual(load_model_choices(), {})
        self.assertEqual(self.request("/api/models", {provider["id"]: "not-offered"})[0], 400)
        self.assertEqual(self.request("/api/models", update)[0], 200)
        self.assertEqual(load_model_choices(), update)
        _, after = self.request("/api/settings")
        self.assertEqual(after["providers"][0]["selected"], chosen)

    def test_ai_lists_configured_defaults_and_sends_with_the_matching_key(self) -> None:
        settings = {"RFD4_KEY_DIR": str(key_directory()), "OPENAI_API_KEY": "test-env-only"}
        self.enterContext(patch.dict(os.environ, settings, clear=True))
        model = model_choices("grok")[1][0]
        save_model_choices({"grok": model})
        save_key_slots({"grok": (KeySlot("test-general-key", ""), KeySlot("test-model-key", model))})
        complete = self.enterContext(
            patch("rfproteina.disease.research._request_completion", return_value="Reply: test-model-key")
        )

        status, catalog = self.request("/api/ai/providers")
        self.assertEqual(status, 200)
        self.assertEqual(
            catalog,
            {
                "providers": [
                    {"id": "grok", "label": "Grok", "model": model},
                    {"id": "openai", "label": "OpenAI", "model": panel_model("openai")},
                ]
            },
        )
        complete.assert_not_called()

        message = "  Review this message.\nLeave the formatting intact.  "
        status, answer = self.request("/api/ai/message", {"provider": "grok", "model": model, "message": message})
        self.assertEqual(status, 200)
        self.assertEqual(answer, {"provider": "grok", "model": model, "reply": "Reply: [redacted]"})
        complete.assert_called_once_with("grok", "test-model-key", AI_SYSTEM_MESSAGE, message, {"grok": model})

    def test_ai_rejects_untrusted_requests_oversized_text_and_stale_choices(self) -> None:
        self.enterContext(patch.dict(os.environ, {"RFD4_KEY_DIR": str(key_directory())}, clear=True))
        save_api_keys({"grok": "test-general-key"})
        complete = self.enterContext(patch("rfproteina.disease.research._request_completion"))
        message = {"provider": "grok", "model": panel_model("grok"), "message": "Hello"}
        self.assertEqual(self.request("/api/ai/message", message, origin="http://127.0.0.1:9999")[0], 403)
        for payload, expected in (
            ({**message, "message": " \t "}, 400),
            ({**message, "run": "local-record"}, 400),
            ({**message, "provider": "invalid"}, 400),
            ({**message, "model": "invalid"}, 400),
            ({**message, "model": model_choices("grok")[1][0]}, 409),
            ({**message, "message": "é" * 6_001}, 413),
            ({**message, "provider": "openai", "model": panel_model("openai")}, 409),
        ):
            with self.subTest(expected=expected):
                self.assertEqual(self.request("/api/ai/message", payload)[0], expected)
        complete.assert_not_called()

    def test_ai_discovery_preset_keeps_original_prompt_and_role(self) -> None:
        save_api_keys({"grok": "test-general-key"})
        complete = self.enterContext(
            patch("rfproteina.disease.research._request_completion", return_value="{}")
        )
        status, catalog = self.request("/api/ai/presets")
        self.assertEqual(status, 200)
        self.assertEqual(
            [item["id"] for item in catalog["presets"]],
            ["find-missing-structures", "rank-structures", "rank-structure-evidence"],
        )
        preset = catalog["presets"][0]
        self.assertEqual(preset["label"], "First search: find structures the program search missed")
        fields = {
            "[Disease name]": "Example condition",
            "[Disease ID]": "TEST:1",
            "[Target accessions]": "P12345",
            "[Already found structure IDs and chains]": "- PDB 1ABC UniProt P12345 AlphaFold - chain A P12345",
        }
        self.assertEqual(preset["placeholders"], list(fields))
        message = preset["message"]
        for field, value in fields.items():
            self.assertIn(field, message)
            message = message.replace(field, value)
        row = StructureOption("Example", "P12345", "1ABC", "A", "Example record", False, "rcsb")
        self.assertEqual(message, _missing_prompt(Disease("Example condition", "TEST:1"), [row]))
        model = panel_model("grok")
        request = {"provider": "grok", "model": model, "preset": preset["id"], "message": message}
        self.assertEqual(self.request("/api/ai/message", {**request, "message": preset["message"]})[0], 400)
        self.assertEqual(self.request("/api/ai/message", {**request, "preset": "not-a-search"})[0], 400)
        complete.assert_not_called()
        self.assertEqual(
            self.request("/api/ai/message", request), (200, {"provider": "grok", "model": model, "reply": "{}"})
        )
        complete.assert_called_once_with("grok", "test-general-key", MISSING_PROMPT, message, {"grok": model})

    def test_ai_ranking_preset_is_the_structures_page_message(self) -> None:
        save_api_keys({"grok": "test-general-key"})
        complete = self.enterContext(
            patch("rfproteina.disease.research._request_completion", return_value="{}")
        )
        _status, catalog = self.request("/api/ai/presets")
        preset = catalog["presets"][1]
        self.assertEqual(preset["id"], "rank-structures")
        self.assertEqual(
            preset["label"],
            "Research: All found structures by highest value targets for generation",
        )
        self.assertNotIn("system", preset)
        self.assertEqual(preset["placeholders"], ["[All found structures]"])
        rows = [
            StructureOption("Example", "P12345", "1ABC", "A", "First deposit", False, "rcsb"),
            StructureOption("Example", "Q99999", "2XYZ", "B", "Second deposit", False, "rcsb"),
        ]
        expected = _rank_prompt(rows)
        found = "\n".join(expected.splitlines()[1:-1])
        self.assertEqual(preset["message"].replace("[All found structures]", found), expected)
        model = panel_model("grok")
        request = {"provider": "grok", "model": model, "preset": preset["id"], "message": preset["message"]}
        self.assertEqual(self.request("/api/ai/message", request)[0], 400)
        complete.assert_not_called()
        request["message"] = preset["message"].replace("[All found structures]", found)
        self.assertEqual(
            self.request("/api/ai/message", request), (200, {"provider": "grok", "model": model, "reply": "{}"})
        )
        complete.assert_called_once_with("grok", "test-general-key", RANK_PROMPT, request["message"], {"grok": model})

    def test_ai_evidence_review_uses_its_own_prepared_message(self) -> None:
        save_api_keys({"grok": "test-general-key"})
        complete = self.enterContext(
            patch("rfproteina.disease.research._request_completion", return_value="Evidence review")
        )
        status, catalog = self.request("/api/ai/presets")
        self.assertEqual(status, 200)
        preset = catalog["presets"][2]
        self.assertEqual(preset["id"], "rank-structure-evidence")
        self.assertEqual(preset["label"], "Rank all found structures by evidence quality")
        self.assertNotIn("system", preset)
        self.assertEqual(preset["placeholders"], ["[All found structures and supporting evidence]"])

        model = panel_model("grok")
        request = {"provider": "grok", "model": model, "preset": preset["id"], "message": preset["message"]}
        self.assertEqual(self.request("/api/ai/message", request)[0], 400)
        complete.assert_not_called()
        request["message"] = preset["message"].replace(
            preset["placeholders"][0],
            "Record A: experimental structure with a reported validation table.\n"
            "Record B: predicted structure with no confidence values supplied.",
        )
        self.assertEqual(
            self.request("/api/ai/message", request),
            (200, {"provider": "grok", "model": model, "reply": "Evidence review"}),
        )
        complete.assert_called_once_with(
            "grok", "test-general-key", STRUCTURE_EVIDENCE_SYSTEM, request["message"], {"grok": model}
        )

    def test_ai_message_scrub_is_local_and_cleans_title_and_body(self) -> None:
        complete = self.enterContext(patch("rfproteina.disease.research._request_completion"))
        fake_key = "sk-" + "r" * 32
        private_path = "/home/" + "fixture-user"
        payload = {"label": " Notes from " + private_path, "message": "  Review \n" + fake_key + "\n"}
        route = "/api/ai/scrub-message"
        self.assertEqual(self.request(route, payload, origin="http://127.0.0.1:9999")[0], 403)
        status, answer = self.request(route, payload)
        self.assertEqual(status, 200)
        self.assertNotIn(private_path, answer["label"])
        self.assertNotIn(fake_key, answer["message"])
        self.assertTrue(answer["message"].startswith("  Review \n"))
        self.assertTrue(answer["message"].endswith("\n"))
        self.assertEqual(self.request(route, {**payload, "label": "x" * 81})[0], 400)
        self.assertEqual(self.request(route, {**payload, "message": " "})[0], 400)
        self.assertEqual(self.request(route, {**payload, "message": "é" * 6001})[0], 413)
        self.assertEqual(list(key_directory().iterdir()), [])
        complete.assert_not_called()

    def test_ai_send_limits_concurrency_and_keeps_provider_errors_private(self) -> None:
        self.enterContext(patch.dict(os.environ, {"RFD4_KEY_DIR": str(key_directory())}, clear=True))
        save_api_keys({"grok": "test-general-key"})
        model = panel_model("grok")
        message = {"provider": "grok", "model": model, "message": "Hello"}
        complete = self.enterContext(
            patch("rfproteina.disease.research._request_completion", side_effect=ValueError("Private upstream detail"))
        )
        with self.server.ai_lock:
            self.assertEqual(self.request("/api/ai/message", message)[0], 429)
        complete.assert_not_called()
        status, answer = self.request("/api/ai/message", message)
        self.assertEqual(status, 502)
        self.assertNotIn("Private upstream detail", json.dumps(answer))
        complete.side_effect = None
        complete.return_value = "Next reply"
        self.assertEqual(
            self.request("/api/ai/message", message),
            (200, {"provider": "grok", "model": model, "reply": "Next reply"}),
        )

    def test_library_serves_the_tracked_example_without_a_client_path(self) -> None:
        with tempfile.TemporaryDirectory() as temp, patch("library.generation_archive_root", return_value=Path(temp)):
            status, catalog = self.request("/api/library")
        self.assertEqual(status, 200)
        specimen = next(item for item in catalog["structures"] if item["name"] == "cam_resolved.cif.gz")
        self.assertEqual(specimen["format"], "cif")
        self.assertEqual(specimen["runId"], "")
        with urlopen(f"{self.server.origin}/api/structure/{specimen['id']}", timeout=4) as reply:
            self.assertIn(b"_atom_site.", reply.read())
        self.assertEqual(self.request("/api/structure/unlisted")[0], 404)

    def test_catalog_groups_same_named_runs_and_reports_omitted_structures(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch("serve.REPOSITORY", root))
        self.enterContext(patch("library.ARCHIVE_LIMIT", 2))
        disease = root / "disease_runs/generations/example"
        saved = "2026-01-02T03:04:05+00:00"
        for target in ("first", "second"):
            run = disease / target / "run"
            samples = run / "inference_samples"
            samples.mkdir(parents=True)
            (samples / "sample.cif").touch()
            record = {"binder_kind": "protein", "saved_at": saved, "source": "private"}
            (run / "generation.json").write_text(json.dumps(record), encoding="utf-8")
        status, catalog = self.request("/api/library")
        self.assertEqual(status, 200)
        self.assertFalse(catalog["truncated"])
        self.assertEqual(len(catalog["runs"]), 2)
        self.assertEqual(len({run["id"] for run in catalog["runs"]}), 2)
        self.assertEqual(len(catalog["structures"]), 2)
        for item, run in zip(catalog["structures"], catalog["runs"], strict=True):
            self.assertEqual(item["runId"], run["id"])
            self.assertRegex(run["id"], r"^[0-9a-f]{24}$")
            self.assertEqual(
                run,
                {
                    "id": run["id"],
                    "name": "run",
                    "target": item["target"],
                    "disease": "example",
                    "binder": "protein",
                    "savedAt": saved,
                },
            )
        third = disease / "third/run"
        third.mkdir(parents=True)
        (third / "sample.pdb").touch()
        _, limited = self.request("/api/library")
        self.assertTrue(limited["truncated"])
        self.assertEqual(limited["structures"], catalog["structures"])
        self.assertEqual(len(limited["runs"]), 3)
        self.assertEqual(limited["runs"][:2], catalog["runs"])

    def test_saved_records_and_pdf_require_indexed_runs(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch("serve.REPOSITORY", root))
        run = root / "disease_runs/generations/example/target/run"
        run.mkdir(parents=True)
        (run / "generation.json").write_text('{"disease_name":"Example"}', encoding="utf-8")
        _, library = self.request("/api/library")
        run_id = library["runs"][0]["id"]
        route = "/api/reports/" + run_id
        _, index = self.request(route)
        record = index["reports"][0]
        self.assertEqual(record["category"], "generation")
        self.assertEqual(self.request(route + "/" + record["id"])[1]["disease_name"], "Example")
        self.assertEqual(self.request(route + "/generation.json")[0], 404)
        self.assertEqual(self.request("/api/reports/unlisted")[0], 404)
        body = {"runs": [run_id], "benchmarks": False}
        self.assertEqual(self.request("/api/pdf", body, origin="http://127.0.0.1:9999")[0], 403)
        self.assertEqual(self.request("/api/pdf", {"runs": [str(run)]})[0], 404)
        self.assertEqual(self.request("/api/pdf", {"runs": [run_id, run_id]})[0], 400)
        self.assertEqual(self.request("/api/pdf", {"runs": [run_id], "review": "false"})[0], 400)
        headers = {"Content-Type": "application/json", "X-Game-UI": "1", "Origin": self.server.origin}
        request = Request(self.server.origin + "/api/pdf", data=json.dumps(body).encode(), headers=headers)
        with urlopen(request, timeout=30) as reply:
            self.assertEqual(reply.headers.get_content_type(), "application/pdf")
            self.assertTrue(reply.read().startswith(b"%PDF-"))
        self.assertEqual([path.name for path in run.iterdir()], ["generation.json"])

    def test_catalog_ignores_unreadable_metadata_and_links(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch("serve.REPOSITORY", root))
        target = root / "disease_runs/generations/example/target"
        valid = '{"binder_kind":"peptide"}'
        for name, data in (
            ("broken", "{"),
            ("oversize", valid + " " * RECORD_LIMIT),
            ("invalid", '{"binder_kind":"other","saved_at":"abc"}'),
        ):
            run = target / name
            run.mkdir(parents=True)
            (run / "generation.json").write_text(data, encoding="utf-8")
        external = root / "external"
        external.mkdir()
        (external / "generation.json").write_text(valid, encoding="utf-8")
        (external / "sample.cif").touch()
        (target / "outside").symlink_to(external, target_is_directory=True)
        linked = target / "linked"
        linked.mkdir()
        (linked / "generation.json").symlink_to(external / "generation.json")
        (linked / "sample.cif").symlink_to(external / "sample.cif")
        status, catalog = self.request("/api/library")
        self.assertEqual(status, 200)
        self.assertEqual([item["name"] for item in catalog["runs"]], ["broken", "invalid", "linked", "oversize"])
        self.assertTrue(all(item["binder"] == item["savedAt"] == "" for item in catalog["runs"]))
        self.assertEqual(catalog["structures"], [])

    def test_home_start_buttons_launch_only_the_selected_saved_run(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch("serve.REPOSITORY", root))
        run = root / "disease_runs/generations/example/target/run"
        run.mkdir(parents=True)
        (run / "generation.json").write_text("{}", encoding="utf-8")
        (run / "binder.yaml").write_text("name: binder\n", encoding="utf-8")
        _, listed = self.request("/api/starts")
        self.assertEqual(listed["proteina"]["label"], "Proteina")
        self.assertEqual([item["id"] for item in listed["refolds"]], ["esmfold2", "boltz2_msa", "opendde"])
        self.assertTrue(listed["screens"])
        self.assertNotIn("esmfold2", {item["id"] for item in listed["screens"]})
        points = listed["checkpoints"]
        self.assertEqual(points["selected"], "original")
        self.assertEqual([item["id"] for item in points["choices"]], ["original", "modified"])
        self.assertTrue(points["choices"][0]["available"])
        self.assertFalse(points["choices"][1]["available"])
        self.assertNotIn(str(root), json.dumps(points))
        self.assertNotIn("\\", json.dumps(points))
        self.assertEqual([item["id"] for item in listed["designs"]], ["refine", "diversify", "sequence"])
        self.assertIn("results-fasta", {item["id"] for item in listed["results"]})
        self.assertIn("structure_files", {item["id"] for item in listed["validation"]})
        self.assertEqual(self.request("/api/plan")[0], 400)
        _, library = self.request("/api/library")
        run_id = library["runs"][0]["id"]
        with patch("serve.plan_for", return_value={"screens": [], "refolds": [], "validation": []}) as planned:
            status, plan = self.request("/api/plan?runId=" + run_id)
        self.assertEqual(status, 200)
        self.assertEqual(plan["screens"], [])
        planned.assert_called_once()
        with patch("serve.start_design", return_value="Proteina started, process 7.") as designed:
            status, answer = self.request(
                "/api/start",
                {"kind": "design", "method": "refine", "runId": run_id, "checkpoint": "original"},
            )
        self.assertEqual(status, 200)
        self.assertIn("process 7", answer["sentence"])
        self.assertEqual(designed.call_args.kwargs["model"], "original")
        self.assertNotIn(str(root), answer["sentence"])
        self.assertEqual(self.request("/api/start", {"kind": "proteina", "runId": run_id}, origin="http://127.0.0.1:9")[0], 403)
        self.assertEqual(self.request("/api/start", {"kind": "proteina", "runId": "missing"})[0], 404)
        self.assertEqual(self.request("/api/start", {"kind": "proteina", "method": "esmfold2", "runId": run_id})[0], 400)
        self.assertEqual(self.request("/api/start", {"kind": "screen", "method": "esmfold2", "runId": run_id})[0], 400)
        self.assertEqual(
            self.request("/api/start", {"kind": "screen", "method": "ligand_alerts", "runId": run_id, "checkpoint": "original"})[0],
            400,
        )
        modified = self.request("/api/start", {"kind": "proteina", "runId": run_id, "checkpoint": "modified"})
        self.assertEqual(modified[0], 400)
        self.assertIn("Original RFD4", modified[1]["error"])
        self.assertNotIn(str(root), modified[1]["error"])
        self.server.start_lock.acquire()
        try:
            status, busy = self.request("/api/start", {"kind": "proteina", "runId": run_id})
        finally:
            self.server.start_lock.release()
        self.assertEqual(status, 409)
        self.assertEqual(busy["error"], "A start is already running.")
        with patch("serve.start_proteina", return_value="Proteina started, process 99. Output goes to home-proteina in that run.") as started:
            status, answer = self.request("/api/start", {"kind": "proteina", "runId": run_id})
        self.assertEqual(status, 200)
        self.assertIn("process 99", answer["sentence"])
        self.assertNotIn(str(root), answer["sentence"])
        self.assertNotIn("Users", answer["sentence"])
        started.assert_called_once()
        self.assertEqual(started.call_args.args[0].resolve(), run.resolve())
        self.assertEqual(started.call_args.kwargs["generations"], 1)
        with patch("serve.start_proteina", return_value="Proteina started, process 7.") as counted:
            status, answer = self.request(
                "/api/start", {"kind": "proteina", "runId": run_id, "generations": 7},
            )
        self.assertEqual(status, 200)
        self.assertIn("process 7", answer["sentence"])
        self.assertEqual(counted.call_args.kwargs["generations"], 7)
        self.assertEqual(
            self.request("/api/start", {"kind": "proteina", "runId": run_id, "generations": 0})[0],
            400,
        )
        self.assertEqual(
            self.request("/api/start", {"kind": "screen", "method": "ligand_alerts", "runId": run_id, "generations": 2})[0],
            400,
        )
        empty = root / "disease_runs/generations/example/other/plain"
        empty.mkdir(parents=True)
        (empty / "generation.json").write_text("{}", encoding="utf-8")
        _, refreshed = self.request("/api/library")
        plain = next(item["id"] for item in refreshed["runs"] if item["name"] == "plain")
        status, refused = self.request("/api/start", {"kind": "proteina", "runId": plain})
        self.assertEqual(status, 400)
        self.assertIn("one condition spec", refused["error"])
        self.assertNotIn(str(root), refused["error"])

    def test_a_present_checkpoint_can_be_selected_for_generation(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch("serve.REPOSITORY", root))
        ckpt = root / "low-toxic.ckpt"
        ckpt.write_bytes(b"weights")
        server = self.enterContext(GameServer(0, ckpt))
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(server.shutdown)
        run = root / "disease_runs/generations/example/target/run"
        run.mkdir(parents=True)
        (run / "generation.json").write_text("{}", encoding="utf-8")
        (run / "binder.yaml").write_text("name: binder\n", encoding="utf-8")

        def ask(path: str, body: dict | None = None) -> tuple[int, dict]:
            headers = {}
            data = None
            if body is not None:
                headers = {"Content-Type": "application/json", "X-Game-UI": "1", "Origin": server.origin}
                data = json.dumps(body).encode()
            request = Request(server.origin + path, data=data, headers=headers)
            try:
                with urlopen(request, timeout=8) as reply:
                    return reply.status, json.loads(reply.read().decode())
            except HTTPError as error:
                return error.code, json.loads(error.read().decode())

        _, listed = ask("/api/starts")
        self.assertTrue(listed["checkpoints"]["choices"][1]["available"])
        self.assertEqual(listed["checkpoints"]["note"], "Modified Low Toxic uses low-toxic.ckpt.")
        self.assertNotIn(str(root), json.dumps(listed["checkpoints"]))
        _, library = ask("/api/library")
        run_id = library["runs"][0]["id"]
        with patch(
            "serve.start_proteina",
            return_value="Proteina started, process 41. Output goes to home-proteina in that run.",
        ) as started:
            status, answer = ask("/api/start", {"kind": "proteina", "runId": run_id, "checkpoint": "modified"})
        self.assertEqual(status, 200)
        self.assertIn("process 41", answer["sentence"])
        self.assertNotIn(str(root), answer["sentence"])
        started.assert_called_once()
        self.assertEqual(started.call_args.kwargs["model"], "modified")
        self.assertEqual(started.call_args.kwargs["generations"], 1)
        self.assertEqual(started.call_args.kwargs["modified_ckpt"], ckpt.resolve())

    def test_disease_page_opens_the_panel_workflow(self) -> None:
        with urlopen(self.server.origin + "/", timeout=4) as reply:
            page = reply.read().decode()
        self.assertIn("Open disease workflow", page)
        self.assertIn("disease or biological condition", page)
        self.assertIn("Life Extensions/Longevity Search", page)
        self.assertIn("mechanism of action", page)
        self.assertIn('id="workflow-frame"', page)
        self.server.workflow.open = lambda: {"running": True, "ready": True, "url": "http://127.0.0.1:9/"}
        self.server.workflow.stop = lambda: {"running": False, "ready": False, "url": ""}
        status, opened = self.request("/api/workflow", {})
        self.assertEqual(status, 200)
        self.assertEqual(opened["url"], "http://127.0.0.1:9/")
        self.assertEqual(self.request("/api/workflow/stop", {})[1]["running"], False)
        self.assertEqual(self.request("/api/workflow", {}, origin="http://127.0.0.1:9")[0], 403)

        def unavailable() -> dict:
            raise WorkflowError("The disease workflow did not open.")

        self.server.workflow.open = unavailable
        status, refused = self.request("/api/workflow", {})
        self.assertEqual(status, 503)
        self.assertEqual(refused["error"], "The disease workflow did not open.")
        self.assertNotIn("\\", refused["error"])

    def test_disease_workflow_is_shown_through_this_server(self) -> None:
        class Panel(BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                path = self.path.split("?", 1)[0]
                if path == "/":
                    self.send_response(303)
                    self.send_header("Location", "/step/0")
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                body = (
                    b'<form method="post" action="/"></form>'
                    b'<script>window.location.replace("/step/" + next);'
                    b'readPollJSON("/progress", poll.controller);</script>'
                )
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def do_POST(self) -> None:
                length = int(self.headers.get("Content-Length", "0"))
                posted = self.rfile.read(length)
                self.server.posted = (self.path, posted)
                self.send_response(303)
                self.send_header("Location", "http://127.0.0.1:%s/step/1" % self.server.server_address[1])
                self.send_header("Content-Length", "0")
                self.end_headers()

            def log_message(self, format: str, *args: object) -> None:
                return

        panel = ThreadingHTTPServer(("127.0.0.1", 0), Panel)
        panel.posted = None
        thread = threading.Thread(target=panel.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(panel.server_close)
        self.addCleanup(panel.shutdown)
        self.server.workflow.upstream = lambda: ("127.0.0.1", panel.server_address[1])
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=5)
        self.addCleanup(connection.close)
        connection.request("GET", "/workflow/live/?open=1")
        opened = connection.getresponse()
        self.assertEqual(opened.status, 303)
        self.assertEqual(opened.getheader("Location"), "/workflow/live/step/0")
        self.assertIsNone(opened.getheader("Content-Security-Policy"))
        opened.read()
        connection.request("GET", "/workflow/live/step/0")
        page = connection.getresponse()
        body = page.read()
        self.assertEqual(page.status, 200)
        self.assertIn(b'action="/workflow/live/"', body)
        self.assertIn(b'replace("/workflow/live/step/" + next)', body)
        self.assertIn(b'"/workflow/live/progress"', body)
        self.assertNotIn(str(panel.server_address[1]).encode(), body)
        self.assertIsNone(page.getheader("Content-Security-Policy"))
        connection.request(
            "POST",
            "/workflow/live/",
            b"disease=a",
            {"Content-Type": "application/x-www-form-urlencoded", "Origin": self.server.origin, "Content-Length": "9"},
        )
        posted = connection.getresponse()
        posted.read()
        self.assertEqual(posted.status, 303)
        self.assertEqual(posted.getheader("Location"), "/workflow/live/step/1")
        self.assertEqual(panel.posted, ("/", b"disease=a"))
        connection.request("POST", "/workflow/live/", b"disease=a", {"Content-Length": "9", "Origin": "http://127.0.0.1:9"})
        blocked = connection.getresponse()
        blocked.read()
        self.assertEqual(blocked.status, 403)
        self.server.workflow.upstream = lambda: None
        connection.request("GET", "/workflow/live/")
        closed = connection.getresponse()
        closed_body = closed.read()
        self.assertEqual(closed.status, 503)
        self.assertIn(b"The disease workflow is not open.", closed_body)
        self.assertNotIn(b"\\", closed_body)


if __name__ == "__main__":
    unittest.main()
