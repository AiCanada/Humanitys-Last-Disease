"""Regression checks for the game's separate local settings interface."""

from __future__ import annotations

import http.client
import json
import os
import re
import socket
import sys
import tempfile
import threading
import unittest
from concurrent.futures import ThreadPoolExecutor
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from io import BytesIO
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from library import RECORD_LIMIT
from pypdf import PdfReader
from serve import (
    AI_SYSTEM_MESSAGE,
    BUNDLES,
    STATIC,
    STRUCTURE_EVIDENCE_SYSTEM,
    DisplayCache,
    GameServer,
    Handler,
    RequestError,
)
from workflow import WorkflowError

from rfproteina.disease import custom_llms, key_store
from rfproteina.disease.generation_report_controls import ReportForm
from rfproteina.disease.home_start import StartReceipt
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
from rfproteina.disease.machines import MACHINE_LIMIT
from rfproteina.disease.research import (
    MISSING_PROMPT,
    RANK_PROMPT,
    _missing_prompt,
    _rank_prompt,
    ask_checked_models,
    model_choices,
    panel_model,
)
from rfproteina.disease.structures import StructureOption


@unittest.skipUnless(os.name == "posix", "Managed panels use private sockets on POSIX")
class IndependentWorkflowTest(unittest.TestCase):
    """Exercise the actual launcher routes with two inert forms and no TCP listeners."""

    def setUp(self) -> None:
        with patch.object(ThreadingHTTPServer, "__init__", lambda server, *_: setattr(server, "server_port", 4176)):
            self.server = GameServer(4176)
        script = (
            "import sys\n"
            "from rfproteina.disease.ui import BrowserSession\n"
            "BrowserSession(embedded=True).exchange('<form action=\"/\">' + sys.argv[1] + '</form>')\n"
        )
        for owner in ("disease", "longevity"):
            workflow = self.server.workflow_for(owner)
            workflow.command = [sys.executable, "-B", "-c", script, owner, "--panel-embed"]
            self.addCleanup(workflow.stop)

    def request(self, path: str, data: dict | None = None, status: int = 200) -> str | dict:
        client, server = socket.socketpair()
        with client, server:
            request = http.client.HTTPConnection(self.server.host)
            request.sock = client
            headers = {"Origin": self.server.origin, "Content-Type": "application/json", "X-Game-UI": "1"}
            body = None if data is None else json.dumps(data)
            request.request("GET" if data is None else "POST", path, body, headers)
            Handler(server, ("127.0.0.1", 0), self.server)
            with request.getresponse() as reply:
                self.assertEqual(reply.status, status)
                if status == 303:
                    return reply.getheader("Location")
                if reply.headers.get_content_type() == "application/json":
                    return json.load(reply)
                return reply.read().decode()

    def test_disease_reopens_separately_while_longevity_is_live(self) -> None:
        api = "/api/workflow"
        self.request(api, {"owner": "other"}, 400)
        self.request(api + "?owner=disease&owner=longevity", status=400)
        longevity = self.request(api, {"owner": "longevity"})
        self.assertFalse(self.request(api)["running"])
        disease = self.request(api, {"owner": "disease"})
        self.assertNotEqual(longevity["session"], disease["session"])
        for result in (longevity, disease):
            owner, token = result["owner"], result["session"]
            self.assertEqual(self.request(api, {"owner": owner}), result)
            self.assertEqual(self.request(api + "?owner=" + owner)["session"], token)
            self.assertIsInstance(self.server.workflow_for(owner).upstream(), str)
            url = self.request(result["url"] + "?session=" + token, status=303)
            self.assertEqual(url, f"/workflow/live/{token}/step/0")
            self.assertIn(f'action="/workflow/live/{token}/">{owner}', self.request(url))
        self.assertEqual(self.request(api, {"owner": "disease", "transfer": longevity["session"]}), disease)
        self.request(api + "/stop", {"owner": "disease", "session": longevity["session"]}, 409)
        self.request(api + "/stop", {"owner": "disease", "session": disease["session"]})
        self.request(url, status=409)
        self.assertEqual(self.request(api + "?owner=longevity")["session"], longevity["session"])
        self.request(api, {"owner": "disease", "transfer": disease["session"]}, 409)
        moved = self.request(api, {"owner": "disease", "transfer": longevity["session"]})
        self.assertEqual(moved["session"], longevity["session"])
        self.assertFalse(self.request(api + "?owner=longevity")["running"])
        self.assertEqual(self.request(api)["session"], moved["session"])


class SettingsTest(unittest.TestCase):
    def setUp(self) -> None:
        directory = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(patch.dict(os.environ, {"RFD4_KEY_DIR": directory}))
        self.server = self.enterContext(GameServer(0))
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()
        self.addCleanup(self.thread.join)
        self.addCleanup(self.server.shutdown)

    def request(self, path: str, body: dict | None = None, *, origin: str | None = None,
                timeout: float = 4) -> tuple[int, dict]:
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
            reply = urlopen(request, timeout=timeout)
        except HTTPError as error:
            reply = error
        with reply:
            return reply.status, json.load(reply)

    def test_reserved_server_ports_fail_before_creating_a_socket(self) -> None:
        with patch.object(ThreadingHTTPServer, "__init__", side_effect=AssertionError("unexpected bind")):
            for port in (4174, 4175):
                with self.subTest(port=port), self.assertRaisesRegex(ValueError, "reserved"):
                    GameServer(port)

    def test_running_server_identifies_its_workflow_protocol_independently_of_page_files(self) -> None:
        for path in ("/", "/api/workflow"):
            with self.subTest(path=path), urlopen(self.server.origin + path, timeout=4) as response:
                self.assertEqual(response.headers["X-Game-UI-Protocol"], "7")
                self.assertEqual(response.headers["X-Game-UI-Editor"], "1")
                self.assertEqual(response.headers["Cross-Origin-Resource-Policy"], "same-origin")
                self.assertEqual(response.headers["X-Frame-Options"], "DENY")
                self.assertEqual(response.headers["Permissions-Policy"],
                                 "camera=(), microphone=(), geolocation=(), payment=()")

    def test_handoff_download_checksum_covers_headers_and_each_block_without_consuming_the_file(self) -> None:
        from hashlib import sha256

        path = Path(self.enterContext(tempfile.TemporaryDirectory())) / "test.zip"
        block = b"x" * (4 * 1024 * 1024)
        inventory = {"manifest": 1, "other": 2}
        for chunks in ((b"short",), (block,), (block, b"partial")):
            with self.subTest(length=sum(map(len, chunks))):
                path.write_bytes(b"".join(chunks))
                handler = object.__new__(Handler)
                handler.requestline = "GET /test.zip HTTP/1.1"
                handler.request_version = "HTTP/1.1"
                handler.wfile = BytesIO()
                handler._send_file(path, "application/zip", note=(1, 2, 1), inventory=inventory)
                headers, body = handler.wfile.getvalue().split(b"\r\n\r\n", 1)
                self.assertEqual(body, b"".join(chunks))
                self.assertIn(f"Content-Length: {len(body)}".encode(), headers)
                self.assertIn(b'X-Handoff-Inventory: {"manifest":1,"other":2}', headers)
                self.assertIn(b"X-Handoff-Note: 1,2,1", headers)
                data = b'{"manifest":1,"other":2}\n1,2,1\n' + b"".join(sha256(part).digest() for part in chunks)
                self.assertIn(b"X-Handoff-Checksum: v1=" + sha256(data).hexdigest().encode(), headers)

    def test_wet_lab_handoff_inventory_counts_future_artifacts(self) -> None:
        from zipfile import ZipFile

        from wet_lab_handoff import package_inventory

        path = Path(self.enterContext(tempfile.TemporaryDirectory())) / "handoff.zip"
        with ZipFile(path, "w") as archive:
            archive.writestr("refold.json", "{}")
            archive.writestr("nomination.smi", "C\n")
            archive.writestr("future.json", "{}")
            archive.writestr(
                "artifacts.csv",
                "path,kind,status\n"
                "refold.json,refold_record,available\n"
                "nomination.smi,matched_saved_molecular_graph,available\n"
                "future.json,future_artifact_kind,available\n"
                ",saved_ligand_nomination,missing\n",
            )
        inventory = package_inventory(path)
        self.assertEqual(inventory["refold_record"], 1)
        self.assertEqual(inventory["matched_saved_molecular_graph"], 1)
        self.assertEqual(inventory["saved_ligand_nomination"], 0)
        self.assertEqual(inventory["other_verified_artifacts"], 1)
        self.assertEqual(inventory["manifest"], 1)
        self.assertNotIn("future_artifact_kind", inventory)
        self.assertEqual(sum(inventory.values()), 4)

    def test_handoff_inventory_reconciles_paths_even_when_file_counts_match(self) -> None:
        from zipfile import ZipFile

        from wet_lab_handoff import package_inventory

        path = Path(self.enterContext(tempfile.TemporaryDirectory())) / "sample.zip"
        header = "path,kind,status,size\n"
        first = "one.txt,other,available,1\n"
        second = "two.txt,other,available,2\n"
        for label, csv in {
            "duplicate": header + first + first,
            "wrong name": header + first + second.replace("two", "new"),
            "self reference": header + first + second.replace("two.txt", "artifacts.csv"),
            "wrong size": header + first + second.replace(",2", ",3"),
            "wrong status": header + first + second + "extra.txt,other,missing,0\n",
            "ambiguous heading": "path,kind,status,path\n" + first + second,
            "extra field": header + first + second.rstrip() + ",3\n",
            "missing field": header + first + second.replace(",2", ""),
            "reserved kind": header + first + second.replace("other", "manifest"),
        }.items():
            with ZipFile(path, "w") as archive:
                archive.writestr("one.txt", "1")
                archive.writestr("two.txt", "22")
                archive.writestr("artifacts.csv", csv)
            with self.subTest(label=label), self.assertRaisesRegex(ValueError, "inventory could not be verified"):
                package_inventory(path)

    def test_wet_lab_handoff_local_selection_revision_and_zip_download(self) -> None:
        import csv
        from collections import Counter
        from io import StringIO
        from zipfile import ZipFile

        from test_wet_lab_handoff import archive_run, source_run

        root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.enterContext(patch("serve.REPOSITORY", root))
        run = archive_run(root, source_run(root, "source"), "TARGET1")
        _, catalog = self.request("/api/library")
        ids = [catalog["runs"][0]["id"]]
        route = "/api/wet-lab-handoff"
        self.assertEqual(self.request(route + "/preview", {"runs": ids}, origin="https://example.invalid")[0], 403)
        self.assertEqual(self.request(route + "/preview", {"runs": ["unknown"]})[0], 404)
        for invalid in ("yes", 1, None, {}):
            with self.subTest(lookup=invalid):
                self.assertEqual(self.request(route + "/preview", {
                    "runs": ids, "lookup_missing_references": invalid,
                })[0], 400)
        self.assertEqual(self.request(route + "/preview", {
            "runs": ids, "lookup_missing_references": True, "reference_url": "https://example.invalid",
        })[0], 400)
        status, preview = self.request(route + "/preview", {"runs": ids}, timeout=60)
        self.assertEqual(status, 200)
        body = {
            "runs": ids, "candidates": [preview["candidates"][0]["candidate_id"]],
            "archive_revision": preview["archive_revision"], "review": False, "benchmarks": False, "language": "fr-CA",
        }
        preflight_route = route + "/preflight"
        preflight_body = {
            "runs": ids, "candidates": body["candidates"], "archive_revision": body["archive_revision"],
            "coding_host": "cho", "coding_excluded_sites": [" gggc "],
        }
        for invalid in (
            {**preflight_body, "candidates": ["unknown"]},
            {**preflight_body, "candidates": body["candidates"] * 2},
            {**preflight_body, "coding_host": "unknown"},
            {**preflight_body, "coding_excluded_sites": ["GGNC"]},
            {**preflight_body, "language": "en"},
        ):
            with self.subTest(invalid_preflight=invalid):
                self.assertEqual(self.request(preflight_route, invalid, timeout=60)[0], 400)
        self.assertEqual(self.request(preflight_route, {
            **preflight_body, "archive_revision": "0" * 64,
        }, timeout=60)[0], 409)
        status, blocked = self.request(preflight_route, {
            **preflight_body, "coding_excluded_sites": ["ATGG"],
        }, timeout=60)
        self.assertEqual(status, 200)
        self.assertEqual((blocked["eligible_count"], blocked["ready_count"], blocked["blocked_count"]), (1, 0, 1))
        self.assertEqual(blocked["components"][0]["status"], "infeasible")
        status, checked = self.request(preflight_route, preflight_body, timeout=60)
        self.assertEqual(status, 200)
        self.assertEqual((checked["eligible_count"], checked["ready_count"], checked["blocked_count"]), (1, 1, 0))
        self.assertEqual(checked["coding_host"], "cho")
        self.assertEqual(checked["coding_excluded_sites"], ["GGGC"])
        self.assertEqual(self.request(route, {**body, "candidates": ["unknown"]})[0], 400)
        self.assertEqual(self.request(route, {**body, "lookup_missing_references": "true"})[0], 400)
        for invalid_host in ("unknown", None, 1, []):
            with self.subTest(coding_host=invalid_host):
                self.assertEqual(self.request(route, {**body, "coding_host": invalid_host})[0], 400)
        for invalid_sites in (None, "GGGC", ["ATG"], ["GGNC"], ["GGGC", " gggc "], ["ATGC"] * 13):
            with self.subTest(coding_excluded_sites=invalid_sites):
                self.assertEqual(self.request(route, {**body, "coding_excluded_sites": invalid_sites})[0], 400)
        body["coding_host"] = "cho"
        body["coding_excluded_sites"] = [" gggc "]
        status, error = self.request(route, {**body, "coding_excluded_sites": ["ATGG"]}, timeout=60)
        self.assertEqual(status, 422)
        self.assertIn("No coding insert satisfies", error["error"])
        remote = Request(self.server.origin + route, data=json.dumps(body).encode(), headers={
            "Content-Type": "application/json", "Origin": "https://example.invalid", "X-Game-UI": "1"})
        with self.assertRaises(HTTPError) as blocked:
            urlopen(remote, timeout=60)
        with blocked.exception as reply:
            self.assertEqual(reply.code, 403)
            self.assertIsNone(reply.headers.get("X-Handoff-Inventory"))
        request = Request(self.server.origin + route, data=json.dumps(body).encode(), headers={
            "Content-Type": "application/json", "Origin": self.server.origin, "X-Game-UI": "1"})
        with urlopen(request, timeout=60) as reply:
            self.assertEqual(reply.headers.get_content_type(), "application/zip")
            self.assertEqual(reply.headers.get_filename(), "Wet-Lab-Handoff.zip")
            inventory = json.loads(reply.headers["X-Handoff-Inventory"])
            with ZipFile(BytesIO(reply.read())) as archive:
                self.assertIn("Lab-Submission.xlsx", archive.namelist())
                self.assertIsNone(archive.testzip())
                manifest = list(csv.DictReader(StringIO(archive.read("artifacts.csv").decode("utf-8"))))
                counts = Counter(row["kind"] for row in manifest if row["path"])
                expected = (
                    "candidate_index", "component_index", "generated_design", "designed_sequence",
                    "proposed_production_sequences", "cif_derived_molecular_graph", "isomeric_smiles",
                    "proposed_coding_insert_fasta", "proposed_coding_insert_genbank", "proposed_cloning_plan",
                    "proposed_synthesis_request_draft",
                    "saved_ligand_nomination", "matched_saved_molecular_graph",
                    "laboratory_workbook", "package_guide", "full_run_generation_report", "evidence_status",
                    "recorded_metrics", "candidate_assessments", "experimental_records", "method_evidence",
                    "conditioning_input",
                    "run_provenance", "refold_record", "refold_prediction",
                    "refold_confidence", "research_trace", "submission_note", "handoff_summary", "recipient_guide",
                    "other_verified_artifacts",
                )
                self.assertLessEqual(set(counts), set(expected))
                self.assertEqual(inventory, {**{kind: counts[kind] for kind in expected}, "manifest": 1})
                self.assertEqual(sum(inventory.values()), len(archive.namelist()))
                self.assertEqual(inventory["generated_design"], len(body["candidates"]))
                self.assertEqual(inventory["designed_sequence"], 1)
                self.assertEqual(inventory["proposed_production_sequences"], 1)
                self.assertEqual(inventory["proposed_coding_insert_fasta"], 1)
                self.assertEqual(inventory["proposed_coding_insert_genbank"], 1)
                self.assertEqual(inventory["proposed_cloning_plan"], 1)
                self.assertEqual(inventory["proposed_synthesis_request_draft"], 1)
                cloning_name = next(name for name in archive.namelist() if name.endswith("-cloning.json"))
                cloning = json.loads(archive.read(cloning_name))
                self.assertEqual(cloning["expression_host_profile"], "cho")
                self.assertTrue(cloning["route_review_flags"])
                self.assertIn("E. coli pET", cloning["saved_run_production_route"])
                self.assertRegex(cloning["codon_profile_sha256"], r"^[0-9a-f]{64}$")
                self.assertEqual(cloning["coding_excluded_sites"], [
                    {"motif": "GGGC", "reverse_complement": "GCCC"},
                ])
                self.assertEqual(cloning["coding_excluded_sites_scope"], "coding_insert_only")
                self.assertTrue(cloning["coding_excluded_sites_verified_absent"])
                (request_row,) = csv.DictReader(StringIO(archive.read("Synthesis-Request-Draft.csv").decode()))
                self.assertEqual(request_row["status"], "proposed_insert_not_ordered")
                self.assertEqual(request_row["coding_dna_sha256"], cloning["coding_dna_sha256"])
                self.assertEqual(request_row["cloning_plan_file"], cloning_name)
                self.assertEqual(request_row["coding_host_profile"], "cho")
                self.assertEqual(request_row["excluded_coding_dna_motifs"], "GGGC")
                self.assertEqual(request_row["coding_dna_sha256"], checked["components"][0]["coding_dna_sha256"])
                self.assertEqual(request_row["vendor"], "")
                self.assertEqual(request_row["order_reference"], "")
                coding_name = next(name for name in archive.namelist() if name.endswith("-coding.fasta"))
                dna = "".join(archive.read(coding_name).decode("ascii").splitlines()[1:])
                self.assertNotIn("GGGC", dna)
                self.assertNotIn("GCCC", dna)
                self.assertEqual(inventory["cif_derived_molecular_graph"], 0)
                self.assertEqual(inventory["isomeric_smiles"], 0)
                self.assertGreater(inventory["run_provenance"], 0)
                self.assertEqual(inventory["experimental_records"], 1)
                self.assertEqual(inventory["candidate_assessments"], 1)
                assessed = json.loads(archive.read("evidence/candidate_assessments.json"))
                self.assertEqual(assessed["archive_revision"], body["archive_revision"])
                self.assertEqual(assessed["candidates"], [preview["candidates"][0]["computational_review"]])
                self.assertTrue(any(not row["path"] for row in manifest))
                pdf = PdfReader(BytesIO(archive.read("Full-Run-Generation-Report.pdf")))
                self.assertEqual(pdf.root_object["/Lang"], "fr-CA")
        brief = {"mode": "workbook", "task": "Check records", "return_to": "Review team",
                 "channel": "Team inbox", "fields": ["Review.review_notes"]}
        bad = {**brief, "channel": "/home/fixture-private/notes"}
        code, error = self.request(route, {**body, "brief": bad})
        self.assertEqual(code, 400)
        self.assertNotIn("fixture-private", error["error"])
        self.assertEqual(self.request(route + "/preview", {"runs": ids, "brief": brief})[0], 400)
        request = Request(self.server.origin + route, data=json.dumps({**body, "brief": brief}).encode(), headers={
            "Content-Type": "application/json", "Origin": self.server.origin, "X-Game-UI": "1"})
        with urlopen(request, timeout=60) as reply:
            offset, length, cover = map(int, reply.headers["X-Handoff-Note"].split(","))
            self.assertEqual(json.loads(reply.headers["X-Handoff-Inventory"]), inventory)
            data = reply.read()
        with ZipFile(BytesIO(data)) as archive:
            note = archive.read("Submission-Note.txt")
            self.assertEqual(data[offset:offset + length], note)
            message = note[:cover].decode("utf-8")
            self.assertTrue(message.startswith("PROJECT H.U.M.A.N."))
            self.assertIn("Travail demandé · Check records", message)
            self.assertIn("Team inbox", message)
            self.assertIn("Champs requis · Review · Review notes", message)
            self.assertNotIn(body["candidates"][0], message)
            self.assertTrue(note[cover:].decode("utf-8").startswith("\nPRÉSÉLECTION\n"))
            self.assertIn(body["candidates"][0], note[cover:].decode("utf-8"))
            guide = archive.read("Start-Here.html").decode("utf-8")
            self.assertIn('href="./Submission-Note.txt"', guide)
            self.assertIn("Team inbox", guide)
            self.assertIn("Vérifier le classeur enregistré", guide)
            self.assertNotIn("Team inbox", archive.read("candidates.csv").decode("utf-8"))
        (run / "experimental_validation.json").write_text('{"status":"changed"}', encoding="utf-8")
        self.assertEqual(self.request(route, body)[0], 409)

    def test_bundled_quebec_french_is_a_fixed_local_resource(self) -> None:
        status, labels = self.request("/api/locale/fr-CA")
        self.assertEqual(status, 200)
        self.assertEqual(labels["Home"], "Accueil")
        self.assertEqual(labels["Choose structures"], "Choisir des structures")
        self.assertEqual(labels["File checksums"], "Sommes de contrôle des fichiers")
        self.assertEqual(labels["Download PDF"], "Télécharger le PDF")
        self.assertEqual(labels["Review notes"], "Notes de révision")
        self.assertEqual(self.request("/api/locale/unknown")[0], 404)

    def test_running_launcher_serves_the_full_workbook_glossary(self) -> None:
        # A long-running server still has the list it loaded before the workbook update.
        from handoff_request import _workbook_french

        with patch("serve.LANGUAGE_CATALOGS", ("forms", "handoff")):
            status, labels = self.request("/api/locale/fr-CA")
        self.assertEqual(status, 200)
        self.assertEqual(labels["Wet Lab Handoff"], "Transfert au laboratoire")
        for heading, translation in _workbook_french().items():
            self.assertEqual(labels[heading], translation)

    def test_only_unchanged_static_resources_reuse_bytes(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        path = root / "locales" / "test.fr-CA.json"
        path.parent.mkdir()
        self.enterContext(patch("serve.UI", root))
        self.enterContext(patch("serve.LANGUAGE_CATALOGS", ("test",)))
        self.enterContext(patch.dict(STATIC, {"/test.json": (path, "application/json")}))
        urls = ("/test.json", "/api/locale/fr-CA")
        original = Path.read_bytes
        with patch.object(Path, "read_bytes", autospec=True, side_effect=original) as read:
            for generation, label in enumerate(("Test", "Edit"), 1):
                data = {"Home": label}
                path.write_text(json.dumps(data), encoding="utf-8")
                os.utime(path, (generation, generation))
                for url in urls:
                    self.assertEqual(self.request(url), (200, data))
                    self.assertEqual(self.request(url), (200, data))
                self.assertEqual(read.call_count, 2 * generation)
            path.unlink()
            for url in urls:
                self.assertEqual(self.request(url)[0], 404)

    def test_public_bundles_and_assets_revalidate_without_bodies(self) -> None:
        with urlopen(self.server.origin + "/", timeout=4) as response:
            page = response.read().decode("utf-8")
            self.assertEqual(response.headers["Cache-Control"], "no-store")
            self.assertIsNone(response.headers.get("ETag"))
        scripts = ["/" + source for source in re.findall(r'<script src="([^"]+)" defer></script>', page)]
        self.assertEqual(scripts, ["/locale.js", "/bundles/engine.js", "/bundles/workspace.js"])
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=4)
        self.addCleanup(connection.close)
        paths = (*scripts, "/bundles/optional.js", "/assets/secondary.js", "/game.css", "/workflow.css",
                 "/assets/plex-mono.woff2", "/assets/atomic-view.webp", "/api/locale/fr-CA")
        for path in paths:
            with self.subTest(path=path):
                connection.request("GET", path)
                response = connection.getresponse()
                self.assertEqual(response.status, 200)
                self.assertEqual(response.getheader("Cache-Control"), "private, no-cache")
                etag = response.getheader("ETag")
                self.assertTrue(etag)
                data = response.read()
                self.assertTrue(data)
                if path in BUNDLES:
                    parts = []
                    for source in BUNDLES[path]:
                        with urlopen(self.server.origin + source, timeout=4) as component:
                            parts.append(component.read())
                    self.assertEqual(data, b"\n;\n".join(parts))
                connection.request("GET", path, headers={"If-None-Match": '"obsolete", W/' + etag})
                unchanged = connection.getresponse()
                self.assertEqual(unchanged.status, 304)
                self.assertEqual(unchanged.read(), b"")
                self.assertEqual(unchanged.getheader("ETag"), etag)
                self.assertEqual(unchanged.getheader("Cache-Control"), "private, no-cache")
                self.assertEqual(unchanged.getheader("X-Content-Type-Options"), "nosniff")
        for path in ("/", "/api/settings", "/api/workflow", "/api/generation-report"):
            with self.subTest(private=path):
                connection.request("GET", path, headers={"If-None-Match": "*"})
                response = connection.getresponse()
                self.assertEqual(response.status, 200)
                self.assertEqual(response.getheader("Cache-Control"), "no-store")
                self.assertIsNone(response.getheader("ETag"))
                self.assertTrue(response.read())

    def test_bundle_revalidates_components_after_edit_and_removal(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        first, second = root / "one.js", root / "two.js"
        first.write_bytes(b"one()")
        second.write_bytes(b"two()")
        self.enterContext(patch.dict(STATIC, {"/one.js": (first, "application/javascript"),
                                             "/two.js": (second, "application/javascript")}))
        self.enterContext(patch.dict(BUNDLES, {"/bundles/test.js": ("/one.js", "/two.js")}))
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=4)
        self.addCleanup(connection.close)
        original = Path.read_bytes

        def get(tag: str | None = None) -> tuple[int, str | None, bytes]:
            connection.request("GET", "/bundles/test.js", headers={"If-None-Match": tag} if tag else {})
            response = connection.getresponse()
            return response.status, response.getheader("ETag"), response.read()
        with patch.object(Path, "read_bytes", autospec=True, side_effect=original) as read:
            status, original_tag, body = get()
            self.assertEqual((status, body), (200, b"one()\n;\ntwo()"))
            self.assertEqual(get(original_tag), (304, original_tag, b""))
            self.assertEqual(read.call_count, 2)
            before = second.stat()
            replacement = root / "replacement.js"
            replacement.write_bytes(b"new()")
            os.utime(replacement, ns=(before.st_atime_ns, before.st_mtime_ns))
            replacement.replace(second)
            status, changed_tag, body = get(original_tag)
            self.assertEqual((status, body), (200, b"one()\n;\nnew()"))
            self.assertNotEqual(changed_tag, original_tag)
            self.assertEqual(get(changed_tag), (304, changed_tag, b""))
            self.assertEqual(read.call_count, 4)
            second.unlink()
            status, tag, _ = get(changed_tag)
            self.assertEqual(status, 404)
            self.assertIsNone(tag)

    def test_workflow_proxy_revalidates_viewer_and_keeps_session_pages_uncached(self) -> None:
        requests = []
        tag = '"sample-viewer"'

        class Panel(BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                validator = self.headers.get("If-None-Match")
                requests.append((self.path, validator))
                viewer = self.path == "/viewer/3dmol.js"
                unchanged = viewer and validator == tag
                body = b"sample()" if viewer else b"<p>Private form</p>"
                self.send_response(304 if unchanged else 200)
                self.send_header("Cache-Control", "public, max-age=3600")
                self.send_header("ETag", tag)
                if not unchanged:
                    self.send_header("Content-Type", "application/javascript" if viewer else "text/html")
                    self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                if not unchanged:
                    self.wfile.write(body)

            def log_message(self, *_) -> None:
                pass

        panel = self.enterContext(ThreadingHTTPServer(("127.0.0.1", 0), Panel))
        thread = threading.Thread(target=panel.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(panel.shutdown)
        self.server.workflow.upstream = lambda: panel.server_address
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=4)
        self.addCleanup(connection.close)
        for path, expected_status, expected_cache, expected_body in (
            ("/viewer/3dmol.js", 304, "private, no-cache", b""),
            ("/step/1", 200, "no-store", b"<p>Private form</p>"),
        ):
            connection.request("GET", "/workflow/live" + path, headers={"If-None-Match": tag})
            response = connection.getresponse()
            self.assertEqual(response.status, expected_status)
            self.assertEqual(response.getheader("Cache-Control"), expected_cache)
            self.assertEqual(response.getheader("X-Frame-Options"), "SAMEORIGIN")
            self.assertEqual(response.getheader("Cross-Origin-Resource-Policy"), "same-origin")
            self.assertEqual(response.getheader("Permissions-Policy"),
                             "camera=(), microphone=(), geolocation=(), payment=()")
            self.assertEqual(response.getheader("ETag"), tag if expected_status == 304 else None)
            self.assertEqual(response.read(), expected_body)
        self.assertEqual(requests, [("/viewer/3dmol.js", tag), ("/step/1", None)])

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

    def test_key_changes_leave_unknown_stores_untouched(self) -> None:
        _, settings = self.request("/api/settings")
        revision = settings["keys"]["openai"]["revision"]
        change = {"mode": "add", "provider": "openai", "secret": "sample", "revision": revision}
        path = key_directory() / "api_keys.json"
        for document in (
            {"version": 3, "slots": {}},
            {"version": 2, "slots": {}, "metadata": []},
            {"version": 2, "slots": {"unrecognized": []}},
            {"version": 2, "slots": {"openai": [{"model": "sample"}]}},
            {"version": 2, "slots": {"openai": [{"secret": "sample", "extra": 1}]}},
            {"openai": ["unsupported"]},
        ):
            with self.subTest(document=document):
                key_store._write_store(document)
                before = path.read_bytes()
                status, settings = self.request("/api/settings")
                self.assertEqual(status, 200)
                self.assertIsNone(settings["keys"])
                self.assertTrue(settings["keyError"])
                self.assertEqual(self.request("/api/keys", change)[0], 500)
                self.assertEqual(path.read_bytes(), before)

    def test_key_save_echoes_only_a_valid_request_id_alongside_the_public_metadata(self) -> None:
        _, settings = self.request("/api/settings")
        self.assertIs(settings["keySaveReceipts"], True)
        identifier = "e74c9437-06de-44e3-b5d1-16bf27bc2ce4"
        edit = {"mode": "edit", "provider": "openai", "index": 0, "revision": "sample"}
        with patch.object(self.server, "update_key", return_value=settings["keys"]) as write:
            for invalid in (None, 7, [], "unknown", identifier + " "):
                with self.subTest(invalid=invalid):
                    self.assertEqual(self.request("/api/keys", {**edit, "requestId": invalid})[0], 400)
            write.assert_not_called()
            status, reply = self.request("/api/keys", {**edit, "requestId": identifier})
            self.assertEqual(status, 200)
            self.assertEqual(reply, {"keys": settings["keys"], "requestId": identifier})
            write.assert_called_once_with(edit)
            self.assertEqual(self.request("/api/keys", edit), (200, {"keys": settings["keys"]}))
            unchanged = {**edit, "requestId": identifier, "revision": settings["keys"]["openai"]["revision"]}
            self.assertEqual(self.request("/api/keys", unchanged), (200, {**reply, "unchanged": True}))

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

    def test_model_defaults_reject_a_stale_batch_but_merge_independent_edits(self) -> None:
        _, settings = self.request("/api/settings")
        self.assertIs(settings["conditionalModelUpdates"], True)
        original = {row["id"]: row["selected"] for row in settings["providers"]}
        first, second = [name for name, _ in model_choices("openai") if name != original["openai"]][:2]
        other = next(name for name, _ in model_choices("grok") if name != original["grok"])

        def submit(**changes: str) -> tuple[int, dict]:
            return self.request("/api/models", {
                "changes": changes,
                "expected": {key: original[key] for key in changes},
            })

        self.assertEqual(submit(openai=first)[0], 200)
        self.assertEqual(submit(grok=other, openai=second)[0], 409)
        self.assertEqual(load_model_choices(), {"openai": first})
        self.assertEqual(submit(grok=other)[0], 200)
        with patch("rfproteina.disease.key_store._write_private") as write:
            self.assertEqual(submit(openai=first)[0], 200)
            write.assert_not_called()
        self.assertEqual(load_model_choices(), {"openai": first, "grok": other})

    def test_model_defaults_validate_the_whole_request(self) -> None:
        chosen = model_choices("openai")[0][0]
        change = {"openai": chosen}
        for value in (None, [], {}, {"openai": []}, {"openai": None}, {"openai": ""},
                      {"grok": chosen}, {**change, "grok": chosen}):
            with self.subTest(value=value):
                for left, right in ((change, value), (value, change)):
                    self.assertEqual(self.request("/api/models", {"changes": left, "expected": right})[0], 400)
        for invalid in ({"openai": []}, {"changes": change}, {"expected": change},
                        {"changes": change, "expected": change, "extra": True}):
            self.assertEqual(self.request("/api/models", invalid)[0], 400)
        self.assertEqual(self.request("/api/models", {"changes": {"openai": "removed"}, "expected": change})[0], 409)
        self.assertEqual(load_model_choices(), {})

    def test_model_defaults_two_launchers_cannot_both_win_a_conflict(self) -> None:
        # Independent server locks, same isolated preferences directory.
        other = self.enterContext(GameServer(0))
        base = panel_model("openai")
        choices = [name for name, _ in model_choices("openai") if name != base][:2]
        barrier = threading.Barrier(2, timeout=4)

        def save(server: GameServer, choice: str) -> int:
            barrier.wait()
            try:
                server.update_models({"expected": {"openai": base}, "changes": {"openai": choice}})
            except RequestError as error:
                return error.status
            return 200

        with ThreadPoolExecutor(max_workers=2) as pool:
            results = list(pool.map(save, (self.server, other), choices))
        self.assertCountEqual(results, [200, 409])
        self.assertEqual(load_model_choices(), {"openai": choices[results.index(200)]})

    def test_model_defaults_never_overwrite_unreadable_preferences(self) -> None:
        path = key_directory() / "models.json"
        update = {"openai": model_choices("openai")[0][0]}
        for original in (
            b"{", b"null", b'{"models":[]}', b'{"version":2,"models":{}}', b'{"version":true,"models":{}}',
            b'{"models":{"openai":42}}', b'{"models":{},"future":true}', b'{"models":{},"models":{}}', b"\xff",
        ):
            with self.subTest(original=original):
                path.write_bytes(original)
                self.assertEqual(load_model_choices(), {})
                status, response = self.request("/api/settings")
                self.assertEqual(status, 500)
                self.assertIn("saved model defaults", response["error"])
                self.assertEqual(self.request("/api/models", update)[0], 500)
                self.assertEqual(path.read_bytes(), original)
        with patch.object(custom_llms, "register") as register:
            self.assertEqual(self.request("/api/custom-models", {"provider": "openai", "model": "example"})[0], 500)
            register.assert_not_called()

    def test_model_defaults_short_write_and_interrupted_replace_preserve_existing_files(self) -> None:
        path = key_directory() / "models.json"
        other = path.with_name(".models.json.tmp")
        other.write_bytes(b"other pending write")
        payload = b'{"models":{"openai":"sample"}}'
        with patch.object(key_store, "os", wraps=os) as system:
            system.write.side_effect = lambda fd, data: os.write(fd, data[:4])
            key_store._write_private(path, payload)
            self.assertGreater(system.write.call_count, 1)
            system.fsync.assert_called_once()
            self.assertEqual(path.read_bytes(), payload)
        for step in ("write", "fsync", "replace"):
            with self.subTest(step=step), patch.object(key_store, "os", wraps=os) as system:
                if step == "write":
                    system.write.return_value = 0
                else:
                    getattr(system, step).side_effect = OSError("interrupted")
                with self.assertRaises(OSError):
                    key_store._write_private(path, b'{"models":{}}')
                self.assertEqual(path.read_bytes(), payload)
                self.assertEqual(other.read_bytes(), b"other pending write")
                self.assertCountEqual(path.parent.iterdir(), [path, other])

    def test_model_defaults_catalog_and_key_changes_share_a_writer_lock(self) -> None:
        update = {"openai": model_choices("openai")[0][0]}
        lock_type = key_store.FileLock

        def immediate(path: Path, *, timeout: float, mode: int) -> key_store.FileLock:
            self.assertGreater(timeout, 0)
            self.assertLess(timeout, 15)
            return lock_type(path, timeout=0, mode=mode)

        with key_store.settings_write_lock(), patch.object(key_store, "FileLock", immediate):
            for route, data in (
                ("/api/models", update),
                ("/api/custom-models", {"provider": "openai", "model": "pending"}),
                ("/api/keys", {"provider": "openai", "mode": "edit", "index": 0, "revision": "outdated"}),
            ):
                with self.subTest(route=route):
                    status, response = self.request(route, data)
                    self.assertEqual(status, 503)
                    self.assertIn("Another window", response["error"])
            self.assertEqual(self.request("/api/settings")[0], 200)
            self.assertEqual(load_model_choices(), {})
            self.assertEqual(custom_llms.catalog(), [])
        self.assertEqual(self.request("/api/models", update)[0], 200)
        self.assertEqual(load_model_choices(), update)

    def test_model_tab_offers_and_saves_added_models_without_changing_defaults(self) -> None:
        self.enterContext(patch.dict(os.environ, {"RFD4_OPENAI_MODEL": "", "RFD4_GROK_MODEL": ""}))
        _, settings = self.request("/api/settings")
        providers = {provider["id"]: provider for provider in settings["providers"]}
        self.assertEqual(providers["openai"]["selected"], "gpt-6.1-terra")
        self.assertEqual(providers["grok"]["selected"], "grok-4.7")
        for provider, model, label in (
            ("openai", "gpt-6.3-astra", "Astra 6.3"),
            ("openai", "gpt-6.2-sol", "Sol 6.2"),
            ("openai", "gpt-6.2-astra", "Astra 6.2"),
            ("grok", "grok-4.8", "Grok 4.8"),
        ):
            with self.subTest(model=model):
                self.assertIn({"id": model, "label": label}, providers[provider]["choices"])
                self.assertEqual(self.request("/api/models", {provider: model})[0], 200)
                _, saved = self.request("/api/settings")
                selected = {item["id"]: item["selected"] for item in saved["providers"]}
                self.assertEqual(selected[provider], model)
        self.assertEqual(load_model_choices(), {"openai": "gpt-6.2-astra", "grok": "grok-4.8"})
        self.assertEqual(self.request("/api/models", {"grok": "gpt-6.3-astra"})[0], 400)

    def test_power_ups_custom_ids_are_persistent_provider_scoped_and_removable(self) -> None:
        model = "example/new-chat:free"
        body = {"provider": "openrouter", "model": model}
        self.assertEqual(self.request("/api/custom-models", body, origin="https://example.org")[0], 403)
        self.assertEqual(self.request("/api/custom-models", {**body, "model": "invalid|choice"})[0], 400)
        self.assertEqual(self.request("/api/custom-models", {**body, "model": "grok-4.8", "provider": "grok"})[0], 409)
        status, saved = self.request("/api/custom-models", body)
        self.assertEqual(status, 200)
        self.assertIn((model, model), model_choices("openrouter"))
        self.assertEqual(self.request("/api/custom-models", body)[0], 409)
        self.assertEqual(self.request("/api/models", {"claude": model})[0], 400)
        self.assertEqual(self.request("/api/models", {"openrouter": model})[0], 200)
        remove = {"remove": saved["customModels"][0]["id"]}
        self.assertEqual(self.request("/api/custom-models", remove)[0], 409)
        self.assertEqual(self.request("/api/models", {"openrouter": model_choices("openrouter")[0][0]})[0], 200)
        self.assertEqual(self.request("/api/custom-models", remove)[0], 200)
        self.assertNotIn(model, dict(model_choices("openrouter")))

    def test_custom_model_save_confirms_the_request_without_storing_the_receipt(self) -> None:
        _, settings = self.request("/api/settings")
        self.assertIs(settings["customModelReceipts"], True)
        model = {"provider": "custom", "model": "local", "url": "https://sample.invalid/", "label": "Sample"}
        change = {**model, "secret": "catalog-test-value"}
        identifier = "22cd560b-a1f4-4178-bc44-14f9c0853172"
        for invalid in (None, 7, [], "unknown", identifier + " "):
            with self.subTest(invalid=invalid):
                self.assertEqual(self.request("/api/custom-models", {**change, "requestId": invalid})[0], 400)
        self.assertEqual(custom_llms.catalog(), [])
        status, saved = self.request("/api/custom-models", {**change, "requestId": identifier})
        self.assertEqual(status, 200)
        self.assertEqual(saved["requestId"], identifier)
        self.assertNotIn(change["secret"], json.dumps(saved))
        self.assertNotIn(identifier, json.dumps(key_store.load_secret("custom_llms")))
        (item,) = saved["customModels"]
        self.assertEqual(item["url"], "https://sample.invalid/v1/chat/completions")
        self.assertIs(item["hasKey"], True)
        second = "497dde15-5782-4073-8b14-9ec6db526fd8"
        status, removed = self.request("/api/custom-models", {"requestId": second, "remove": item["id"]})
        self.assertEqual(status, 200)
        self.assertEqual(removed["requestId"], second)
        self.assertEqual(removed["customModels"], [])
        self.assertNotIn("requestId", self.request("/api/settings")[1])

    def test_custom_server_uses_only_its_own_key_and_never_follows_redirects(self) -> None:
        from rfproteina.disease.ui import research_from_fields

        calls = []

        class Chat(BaseHTTPRequestHandler):
            def log_message(self, *args) -> None:
                pass

            def do_POST(self) -> None:
                body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
                calls.append((self.path, self.headers.get("Authorization"), body))
                if body["model"] == "redirect":
                    self.send_response(307)
                    self.send_header("Location", "/unexpected")
                    self.end_headers()
                    return
                self.send_response(200)
                self.end_headers()
                self.wfile.write(b'{"choices":[{"message":{"content":"Hello demo-credential"}}]}')

        local = self.enterContext(ThreadingHTTPServer(("127.0.0.1", 0), Chat))
        thread = threading.Thread(target=local.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(local.shutdown)
        save_api_keys({"openai": "unrelated-provider-value"})
        base = f"http://127.0.0.1:{local.server_port}"
        connection = {"provider": "custom", "model": "test-local", "label": "Test", "url": base}
        for url in [
            "file:///tmp",
            "http://example.org",
            "https://a:b@example.org",
            base + "/?token=value",
            "http://169.254.169.254",
            "https://example.org/#data",
        ]:
            self.assertEqual(self.request("/api/custom-models", {**connection, "url": url})[0], 400)
        for model in ["test-local", "test-key", "redirect"]:
            data = {**connection, "model": model, "secret": "demo-credential" if model == "test-key" else ""}
            self.assertEqual(self.request("/api/custom-models", data)[0], 200)
        self.assertEqual(calls, [])
        _, settings = self.request("/api/settings")
        self.assertNotIn("demo-credential", json.dumps(settings))
        self.assertNotIn(b"demo-credential", (key_directory() / "custom_llms.enc.json").read_bytes())
        items = settings["customModels"]
        self.assertEqual(len(items), 3)
        _, available = self.request("/api/ai/providers")
        self.assertTrue(all(row["id"] in {item["id"] for item in available["providers"]} for row in items))
        providers, plan = research_from_fields({"all_models": ["yes"]}, saved=("openai",))
        self.assertNotIn("custom", providers)
        self.assertNotIn("custom", plan)
        providers, plan = research_from_fields({"custom_model": [items[0]["id"], "unknown"]})
        self.assertEqual((providers, plan), (["custom"], {"custom": (items[0]["id"],)}))
        reply = ask_checked_models("Hello", providers=providers, search_models=plan)
        self.assertIn("Test", reply)
        self.assertIn("Hello demo-credential", reply)
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls.pop()[2]["model"], "test-local")
        for item in items:
            message = {"provider": item["id"], "model": item["model"], "message": "Hello"}
            self.assertEqual(self.request("/api/ai/message", {**message, "url": base})[0], 400)
            status, result = self.request("/api/ai/message", message)
            self.assertEqual(status, 502 if item["model"] == "redirect" else 200)
            if item["model"] == "test-key":
                self.assertEqual(result["reply"], "Hello [redacted]")
            self.assertEqual(self.request("/api/custom-models", {"remove": item["id"]})[0], 200)
            self.assertEqual(self.request("/api/ai/message", message)[0], 409)
        self.assertEqual([path for path, _, _ in calls], ["/v1/chat/completions"] * 3)
        self.assertEqual([auth for _, auth, _ in calls], [None, "Bearer demo-credential", None])
        self.assertEqual([body["model"] for _, _, body in calls], ["test-local", "test-key", "redirect"])
        self.assertEqual(load_key_slots()["openai"][0].secret, "unrelated-provider-value")

    def test_list_account_models_uses_the_selected_provider_and_follows_claude_pages(self) -> None:
        save_api_keys({"openai": "sample-account", "claude": "sample-claude"})
        with patch.object(
            custom_llms,
            "_json",
            side_effect=[
                {"data": [{"id": "first"}, {"id": "second"}]},
                {"data": [{"id": "alpha"}], "has_more": True, "last_id": "alpha"},
                {"data": [{"id": "beta"}], "has_more": False},
            ],
        ) as read:
            self.assertEqual(
                self.request("/api/account-models", {"provider": "openai"}), (200, {"models": ["first", "second"]})
            )
            self.assertEqual(
                self.request("/api/account-models", {"provider": "claude"}), (200, {"models": ["alpha", "beta"]})
            )
            self.assertEqual(read.call_args_list[0].args[0], "https://api.openai.com/v1/models")
            self.assertEqual(read.call_args_list[-1].args[0], "https://api.anthropic.com/v1/models?after_id=alpha")
            self.assertEqual(self.request("/api/account-models", {"provider": "custom"})[0], 400)
        self.assertEqual(custom_llms.catalog(), [])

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

    def test_catalog_reuses_bytes_but_display_revalidates_even_with_unchanged_timestamps(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch("serve.REPOSITORY", root))
        folder = root / "disease_runs/generations/example/test/run"
        folder.mkdir(parents=True)
        source = folder / "sample.cif"
        source.write_bytes(b"first")
        info = source.stat()
        body = self.server.library_response()
        url = "/api/view/" + json.loads(body)["structures"][0]["id"]
        with patch("serve.secondary_structure_view", side_effect=lambda text: {"display": text.upper()}) as view:
            self.assertEqual(self.request(url), (200, {"cif": "first", "display": "FIRST"}))
            self.assertEqual(self.request(url)[1]["display"], "FIRST")
            view.assert_called_once()
            source.write_bytes(b"other")
            os.utime(source, ns=(info.st_atime_ns, info.st_mtime_ns))
            self.assertIs(self.server.library_response(), body)
            self.assertEqual(self.request(url)[1]["display"], "OTHER")
            self.assertEqual(view.call_count, 2)
            source.unlink()
            self.assertEqual(self.request(url)[0], 404)
            self.assertIsNot(self.server.library_response(), body)

    def test_display_cache_evicts_oldest_and_retries_failed_reads(self) -> None:
        cache = DisplayCache(limit=24)
        with patch("serve.secondary_structure_view", side_effect=[ValueError(), {}, {}, {}, {}]) as view:
            with self.assertRaises(ValueError):
                cache.response(b"a")
            cache.response(b"a")
            cache.response(b"b")
            cache.response(b"a")
            cache.response(b"c")
            self.assertEqual(list(cache.entries), [b"a", b"c"])
            cache.response(b"x" * 30)
            self.assertEqual(view.call_count, 5)
            self.assertLessEqual(cache.size, cache.limit)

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

    def test_generation_report_defaults_and_stateless_validation(self) -> None:
        route = "/api/generation-report"
        status, defaults = self.request(route)
        self.assertEqual(status, 200)
        self.assertEqual(defaults, {"enabled": False, "rows": list(ReportForm.initial().row_dicts())})
        rows = defaults["rows"]
        self.assertTrue(rows)
        self.assertEqual(set(rows[0]), {"name", "method", "passed", "total", "source", "targets"})
        self.assertTrue(all(isinstance(value, str) for value in rows[0].values()))
        self.assertIn(" | ", rows[0]["targets"])
        large = [{**rows[0], "name": f"Comparison {i}"} for i in range(100)]
        with patch.object(self.server.workflow, "open") as start:
            for comparisons in (rows, [], large):
                self.assertEqual(self.request(route, {"rows": comparisons}), (200, {"valid": True}))
            start.assert_not_called()
        self.assertEqual(self.request(route), (200, defaults))

    def test_generation_report_rejects_untrusted_or_invalid_edits_without_echoing_fields(self) -> None:
        route = "/api/generation-report"
        self.assert_only_local_posts(route, get_status=200)
        row = {
            "name": "Private example",
            "method": "Example method",
            "passed": "2",
            "total": "3",
            "source": "Example study",
            "targets": "First | 1 | 2\nSecond | 1 | 1",
        }
        self.assertEqual(self.request(route, {"rows": [row]}), (200, {"valid": True}))
        for body, reason in (
            ({"rows": [], "other": True}, "list"),
            ({"rows": None}, "list"),
            ({"rows": [None]}, "fields"),
            ({"rows": [{"name": "Private example"}]}, "fields"),
            ({"rows": [{**row, "total": 3}]}, "fields"),
            ({"rows": [{**row, "passed": "4"}]}, "whole numbers"),
            ({"rows": [{**row, "passed": "1"}]}, "add up"),
            ({"rows": [{**row, "targets": "Missing counts"}]}, "per line"),
            ({"rows": [row, row]}, "distinct name"),
            ({"rows": [{**row, "source": "/private/example.pdf"}]}, "local paths"),
        ):
            with self.subTest(reason=reason):
                status, result = self.request(route, body)
                self.assertEqual(status, 400)
                self.assertIn(reason, result["error"])
                self.assertNotIn("Private example", result["error"])
                self.assertNotIn("/private/", result["error"])

    def test_explicit_saved_table_request_stays_within_the_indexed_run(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch("serve.REPOSITORY", root))
        run = root / "disease_runs/generations/example/target/run"
        (run / "inference_metrics").mkdir(parents=True)
        (run / "generation.json").write_text('{"disease_name":"Example"}', encoding="utf-8")
        table = run / "inference_metrics/per_example_metrics.csv"
        table.write_bytes(b"id,account\n" + b"first,private\n" * 50 + b"last,private\n")
        _, library = self.request("/api/library")
        route = "/api/reports/" + library["runs"][0]["id"]
        _, index = self.request(route)
        paths = {record["name"]: route + "/" + record["id"] for record in index["reports"]}
        path = next(value for name, value in paths.items() if name.endswith(".csv"))
        self.assertTrue(self.request(path)[1]["moreRows"])
        with urlopen(self.server.origin + path + "/table", timeout=4) as response:
            data = response.read()
        self.assertIn(b"last,[redacted]", data)
        self.assertNotIn(b"private", data)
        self.assertEqual(self.request(paths["generation.json"] + "/table")[0], 404)
        self.assertEqual(self.request(path + "/extra/table")[0], 404)
        table.unlink()
        self.assertEqual(self.request(path + "/table")[0], 404)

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
        self.assertEqual(self.request("/api/pdf", {**body, "language": "unsupported"})[0], 400)
        headers = {"Content-Type": "application/json", "X-Game-UI": "1", "Origin": self.server.origin}
        for options, title, section in (
            ({"language": "fr-CA"}, "Rapport de génération de liants", "CRIBLAGE PAR EXÉCUTION"),
            ({}, "Binder generation report", "SCREENING BY RUN"),
        ):
            with self.subTest(options=options):
                data = json.dumps({**body, **options}).encode()
                request = Request(self.server.origin + "/api/pdf", data=data, headers=headers)
                with urlopen(request, timeout=30) as reply:
                    self.assertEqual(reply.headers.get_content_type(), "application/pdf")
                    self.assertEqual(reply.headers.get_filename(), "generation-report.pdf")
                    raw = reply.read()
                    self.assertTrue(raw.startswith(b"%PDF-"))
                reader = PdfReader(BytesIO(raw))
                self.assertEqual(reader.metadata.title, f"Example - {title}")
                self.assertIn(section, reader.pages[-1].extract_text())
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
        with patch(
            "serve.start_design",
            return_value=StartReceipt("Proteina started, process 7.", "running", "job-7-example-token")
        ) as designed:
            status, answer = self.request(
                "/api/start",
                {"kind": "design", "method": "refine", "runId": run_id, "checkpoint": "original"},
            )
        self.assertEqual(status, 200)
        self.assertEqual(answer["state"], "running")
        self.assertEqual(answer["job"], "job-7-example-token")
        self.assertIn("process 7", answer["sentence"])
        self.assertEqual(designed.call_args.kwargs["model"], "original")
        self.assertNotIn(str(root), answer["sentence"])
        self.assertEqual(
            self.request("/api/start", {"kind": "proteina", "runId": run_id}, origin="http://127.0.0.1:9")[0], 403,
        )
        self.assertEqual(self.request("/api/start", {"kind": "proteina", "runId": "missing"})[0], 404)
        self.assertEqual(
            self.request("/api/start", {"kind": "proteina", "method": "esmfold2", "runId": run_id})[0], 400,
        )
        self.assertEqual(self.request("/api/start", {"kind": "screen", "method": "esmfold2", "runId": run_id})[0], 400)
        self.assertEqual(
            self.request(
                "/api/start", {"kind": "screen", "method": "ligand_alerts", "runId": run_id, "checkpoint": "original"},
            )[0],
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
        message = "Proteina started, process 99. Output goes to home-proteina in that run."
        with patch(
            "serve.start_proteina",
            return_value=StartReceipt(message, "running", "job-99-example-token")
        ) as started:
            status, answer = self.request("/api/start", {"kind": "proteina", "runId": run_id})
        self.assertEqual(status, 200)
        self.assertEqual(answer["state"], "running")
        self.assertEqual(answer["job"], "job-99-example-token")
        self.assertIn("process 99", answer["sentence"])
        self.assertNotIn(str(root), answer["sentence"])
        self.assertNotIn("Users", answer["sentence"])
        started.assert_called_once()
        self.assertEqual(started.call_args.args[0].resolve(), run.resolve())
        self.assertEqual(started.call_args.kwargs["generations"], 1)
        with patch(
            "serve.start_proteina",
            return_value=StartReceipt("Proteina started, process 7.", "finished")
        ) as counted:
            status, answer = self.request(
                "/api/start", {"kind": "proteina", "runId": run_id, "generations": 7},
            )
        self.assertEqual(status, 200)
        self.assertEqual(answer["state"], "finished")
        self.assertNotIn("job", answer)
        self.assertIn("process 7", answer["sentence"])
        self.assertEqual(counted.call_args.kwargs["generations"], 7)
        self.assertEqual(
            self.request("/api/start", {"kind": "proteina", "runId": run_id, "generations": 0})[0],
            400,
        )
        self.assertEqual(
            self.request(
                "/api/start", {"kind": "screen", "method": "ligand_alerts", "runId": run_id, "generations": 2},
            )[0],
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
        secret = "sk-" + "a" * 16
        with patch(
            "rfproteina.disease.home_start.start_local",
            side_effect=OSError(2, "missing /home/secret " + secret),
        ):
            status, answer = self.request("/api/start", {"kind": "proteina", "runId": run_id})
        self.assertEqual(status, 200)
        self.assertEqual(answer, {"sentence": "That did not start.", "state": "failed"})
        encoded = json.dumps(answer)
        self.assertNotIn("secret", encoded)
        self.assertNotIn(secret, encoded)
        self.assertNotIn(str(root), encoded)

    def test_start_status_reads_a_finished_child_without_another_submission(self) -> None:
        import time

        from rfproteina.disease.dispatch import local_job_status, local_job_token, start_local

        folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        argv = [sys.executable, "-c", "import sys; sys.exit(0)"]
        start_local(argv, cwd=folder)
        token = local_job_token(argv, cwd=folder)
        self.assertIsNotNone(token)
        deadline = time.time() + 5
        state = "running"
        while time.time() < deadline:
            state = local_job_status(token)
            if state != "running":
                break
            time.sleep(0.02)
        self.assertEqual(state, "finished")
        with patch("serve.start_proteina") as started:
            status, body = self.request("/api/start-status?job=" + token)
        self.assertEqual((status, body), (200, {"state": "finished", "sentence": "Finished."}))
        started.assert_not_called()
        self.assertEqual(self.request("/api/start-status?job=" + "n" * 16)[0], 404)
        self.assertEqual(self.request("/api/start-status")[0], 404)
        foreign = Request(
            self.server.origin + "/api/start-status?job=" + token,
            headers={"Origin": "http://127.0.0.1:9"},
        )
        with self.assertRaises(HTTPError) as rejected:
            urlopen(foreign, timeout=4)
        self.assertEqual(rejected.exception.code, 403)
        rejected.exception.close()
        failed = [sys.executable, "-c", "import sys; sys.exit(1)"]
        start_local(failed, cwd=folder)
        failed_token = local_job_token(failed, cwd=folder)
        deadline = time.time() + 5
        state = "running"
        while time.time() < deadline:
            state = local_job_status(failed_token)
            if state != "running":
                break
            time.sleep(0.02)
        self.assertEqual(state, "failed")
        status, body = self.request("/api/start-status?job=" + failed_token)
        self.assertEqual(status, 200)
        self.assertEqual(body["state"], "failed")
        self.assertEqual(body["sentence"], "The run stopped before it finished.")
        self.assertNotIn("\\", json.dumps(body))
        self.assertNotIn("/", json.dumps(body["sentence"]))

    def test_start_status_is_readable_while_a_start_holds_the_lock(self) -> None:
        from rfproteina.disease.dispatch import local_job_token, start_local, stop_running

        folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        argv = [sys.executable, "-c", "import time; time.sleep(30)"]
        self.addCleanup(stop_running)
        start_local(argv, cwd=folder)
        token = local_job_token(argv, cwd=folder)
        self.assertIsNotNone(token)
        self.server.start_lock.acquire()
        try:
            status, body = self.request("/api/start-status?job=" + token)
            self.assertTrue(self.server.start_lock.locked())
        finally:
            self.server.start_lock.release()
        self.assertEqual(status, 200)
        self.assertEqual(body, {"state": "running"})
        self.assertNotIn("/", json.dumps(body))
        self.assertNotIn("\\", json.dumps(body))
        self.assertNotIn(folder.name, json.dumps(body))

    def test_stop_waiting_cancels_one_child_and_leaves_another_running(self) -> None:
        from rfproteina.disease.dispatch import local_job_status, local_job_token, start_local, stop_running

        folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.addCleanup(stop_running)
        first_argv = [sys.executable, "-c", "import time; time.sleep(30)", "first"]
        second_argv = [sys.executable, "-c", "import time; time.sleep(30)", "second"]
        start_local(first_argv, cwd=folder)
        start_local(second_argv, cwd=folder)
        first = local_job_token(first_argv, cwd=folder)
        second = local_job_token(second_argv, cwd=folder)
        self.assertIsNotNone(first)
        self.assertIsNotNone(second)
        rejected, denial = self.request("/api/start-cancel", {"job": first}, origin="http://127.0.0.1:9")
        self.assertEqual(rejected, 403)
        self.assertEqual(local_job_status(first), "running")
        self.assertNotIn(folder.name, json.dumps(denial))
        self.server.start_lock.acquire()
        try:
            status, body = self.request("/api/start-cancel", {"job": first})
            self.assertTrue(self.server.start_lock.locked())
        finally:
            self.server.start_lock.release()
        self.assertEqual(status, 200)
        self.assertEqual(body, {"state": "failed", "sentence": "The run stopped before it finished."})
        encoded = json.dumps(body)
        self.assertNotIn("/", encoded)
        self.assertNotIn("\\", encoded)
        self.assertNotIn(folder.name, encoded)
        self.assertEqual(local_job_status(first), "failed")
        self.assertEqual(local_job_status(second), "running")
        missing, gone = self.request("/api/start-cancel", {"job": "n" * 16})
        self.assertEqual(missing, 404)
        self.assertNotIn(folder.name, json.dumps(gone))
        self.assertEqual(local_job_status(second), "running")

    def test_a_running_child_outlives_the_finished_record_cap(self) -> None:
        import time

        from rfproteina.disease.dispatch import (
            _FINISHED_JOBS,
            local_job_status,
            local_job_token,
            start_local,
            stop_running,
        )

        folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        flag = folder / "release"
        self.addCleanup(stop_running)
        self.addCleanup(flag.write_text, "x", encoding="utf-8")
        script = (
            "import pathlib, sys, time\np = pathlib.Path(sys.argv[1])\n"
            "while not p.exists():\n    time.sleep(0.05)\n"
        )
        held_argv = [sys.executable, "-c", script, str(flag)]
        start_local(held_argv, cwd=folder)
        held = local_job_token(held_argv, cwd=folder)
        self.assertIsNotNone(held)
        self.assertEqual(local_job_status(held), "running")
        tokens = []
        for index in range(_FINISHED_JOBS + 1):
            argv = [sys.executable, "-c", "import sys; sys.exit(0)", str(index)]
            start_local(argv, cwd=folder)
            token = local_job_token(argv, cwd=folder)
            self.assertIsNotNone(token)
            deadline = time.time() + 10
            while time.time() < deadline and local_job_status(token) == "running":
                time.sleep(0.01)
            tokens.append(token)
        first, last = tokens[0], tokens[-1]
        self.assertIsNone(local_job_status(first))
        self.assertEqual(local_job_status(last), "finished")
        self.assertEqual(local_job_status(held), "running")
        self.server.start_lock.acquire()
        try:
            status, body = self.request("/api/start-status?job=" + held)
            self.assertTrue(self.server.start_lock.locked())
        finally:
            self.server.start_lock.release()
        self.assertEqual((status, body), (200, {"state": "running"}))
        flag.write_text("x", encoding="utf-8")
        deadline = time.time() + 10
        while time.time() < deadline and local_job_status(held) == "running":
            time.sleep(0.02)
        status, body = self.request("/api/start-status?job=" + held)
        self.assertEqual(status, 200)
        self.assertEqual(body, {"state": "finished", "sentence": "Finished."})
        encoded = json.dumps(body)
        self.assertNotIn("/", encoded)
        self.assertNotIn("\\", encoded)
        self.assertNotIn(folder.name, encoded)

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
            return_value=StartReceipt(
                "Proteina started, process 41. Output goes to home-proteina in that run.",
                "running",
                "job-41-example-token",
            ),
        ) as started:
            status, answer = ask("/api/start", {"kind": "proteina", "runId": run_id, "checkpoint": "modified"})
        self.assertEqual(status, 200)
        self.assertEqual(answer["state"], "running")
        self.assertEqual(answer["job"], "job-41-example-token")
        self.assertIn("process 41", answer["sentence"])
        self.assertNotIn(str(root), answer["sentence"])
        started.assert_called_once()
        self.assertEqual(started.call_args.kwargs["model"], "modified")
        self.assertEqual(started.call_args.kwargs["generations"], 1)
        self.assertEqual(started.call_args.kwargs["modified_ckpt"], ckpt.resolve())

    def assert_only_local_posts(self, route: str, *, get_status: int = 404) -> None:
        self.assertEqual(self.request(route)[0], get_status)
        self.assertEqual(self.request(route, {}, origin="http://127.0.0.1:9")[0], 403)
        missing_header = Request(
            self.server.origin + route,
            data=b"{}",
            headers={"Origin": self.server.origin, "Content-Type": "application/json"},
        )
        with self.assertRaises(HTTPError) as rejected:
            urlopen(missing_header, timeout=4)
        self.assertEqual(rejected.exception.code, 403)
        rejected.exception.close()

    def test_directory_paths_only_skips_scanning_and_reuses_the_archive(self) -> None:
        with (
            patch("directories.list_output_entries") as listing,
            patch("rfproteina.disease.screen.screen_reports_for_directory") as history,
        ):
            status, defaults = self.request("/api/directories", {"paths_only": True})
            self.assertEqual(status, 200)
            self.assertTrue(defaults["out_dir"].endswith("/disease_runs"))
            self.assertEqual(defaults["download_dir"], defaults["out_dir"])
            self.assertEqual(defaults["generation_archive"], defaults["out_dir"] + "/generations")
            self.assertEqual(defaults["entries"], [])
            self.assertEqual(defaults["hint"], "")

            data = {"paths_only": True, "out_dir": "/mnt/a/Test Folder/generations", "download_dir": " "}
            status, paths = self.request("/api/directories", data)
            self.assertEqual(status, 200)
            for name in ("out_dir", "download_dir", "generation_archive"):
                self.assertEqual(paths[name], "A:/Test Folder/generations")
            listing.assert_not_called()
            history.assert_not_called()

    def test_directory_search_and_picks_keep_the_download_choice(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        nested = root / "Nested Folder"
        nested.mkdir()
        document = nested / "Example.cif"
        document.write_text("private file body", encoding="utf-8")
        separate = root / "separate"
        route = "/api/directories"
        data = {"out_dir": str(root), "query": "EXAMP"}
        status, found = self.request(route, data)
        self.assertEqual(status, 200)
        self.assertEqual(
            found["entries"],
            [
                {"kind": "parent", "path": root.parent.as_posix()},
                {"kind": "file", "path": document.as_posix()},
            ],
        )
        status, chosen = self.request(
            route, {**data, "download_dir": str(separate), "pick": found["entries"][1]["path"]}
        )
        self.assertEqual(status, 200)
        self.assertEqual(chosen["out_dir"], nested.as_posix())
        self.assertEqual(chosen["download_dir"], separate.as_posix())
        self.assertEqual(chosen["selected"], document.as_posix())
        self.assertEqual(chosen["query"], "EXAMP")
        self.assertNotIn("private file body", json.dumps(chosen))

        for download in ("", str(root / "Nested Folder" / "..")):
            status, opened = self.request(route, {**data, "download_dir": download, "pick": str(nested)})
            self.assertEqual(status, 200)
            self.assertEqual(opened["out_dir"], nested.as_posix())
            self.assertEqual(opened["download_dir"], opened["out_dir"])
            self.assertEqual((opened["selected"], opened["query"]), ("", ""))
        self.assertFalse(separate.exists())
        self.assertFalse((nested / "generations").exists())

    def test_directory_listing_keeps_parent_and_first_forty_results(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        (root / "Folder").mkdir()
        for i in range(45):
            (root / f"entry-{i:02}").touch()
        status, view = self.request("/api/directories", {"out_dir": str(root)})
        self.assertEqual(status, 200)
        self.assertEqual(len(view["entries"]), 41)
        self.assertEqual(view["entries"][0], {"kind": "parent", "path": root.parent.as_posix()})
        self.assertEqual(view["entries"][1], {"kind": "dir", "path": (root / "Folder").as_posix()})
        self.assertIn("first 40", view["hint"])

    def test_directory_history_is_explicit_and_separates_listing_notices(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        with (
            patch("directories.list_output_entries") as listing,
            patch(
                "rfproteina.disease.screen.screen_reports_for_directory",
                return_value=[("run", ["Result", "Listing: more"])],
            ) as history,
        ):
            status, response = self.request("/api/directories", {"out_dir": str(root), "history_only": True})
            self.assertEqual(status, 200)
            expected = [{"label": "run", "lines": ["Result"]}, {"label": "", "lines": ["Listing: more"]}]
            self.assertEqual(response, {"reports": expected})
            history.assert_called_once_with(root)
            listing.assert_not_called()

    def test_directory_requests_require_local_post_and_hide_error_paths(self) -> None:
        route = "/api/directories"
        with patch("serve.directory_view") as view:
            self.assert_only_local_posts(route)
            view.assert_not_called()

        for bad in (
            {"extra": ""},
            {"out_dir": 3},
            {"download_dir": None},
            {"pick": []},
            {"query": "\x00"},
            {"paths_only": 1},
            {"history_only": "true"},
            {"history_only": True, "paths_only": True},
        ):
            with self.subTest(bad=bad):
                self.assertEqual(self.request(route, bad)[0], 400)
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        status, missing = self.request(route, {"out_dir": str(root), "pick": str(root / "missing")})
        self.assertEqual(status, 400)
        self.assertNotIn(str(root), missing["error"])
        with patch("directories.list_output_entries", side_effect=PermissionError(str(root))):
            status, denied = self.request(route, {"out_dir": str(root)})
        self.assertEqual(status, 500)
        self.assertNotIn(str(root), denied["error"])

    def test_machine_search_filters_before_limiting_results(self) -> None:
        directory = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.dict(os.environ, {"RFD4_SSH_DIR": str(directory)}))
        hosts = [f"node-{i:04}" for i in range(MACHINE_LIMIT)]
        (directory / "config").write_text("Host " + " ".join(hosts), encoding="utf-8")
        (directory / "known_hosts").write_text("z-last ssh-ed25519 example\n", encoding="utf-8")

        status, machines = self.request("/api/machines")
        self.assertEqual(status, 200)
        self.assertEqual(machines["hosts"], hosts)
        status, filtered = self.request("/api/machines?q=%2DLAS")
        self.assertEqual(status, 200)
        self.assertEqual(
            filtered, {"system": machines["system"], "processors": machines["processors"], "hosts": ["z-last"]}
        )

    def test_machine_browser_requires_a_local_post_and_reports_picker_outcomes(self) -> None:
        route = "/api/machines/browse"
        picker = self.enterContext(patch("serve.pick_remote_machine", return_value="example-node"))
        self.assert_only_local_posts(route)
        picker.assert_not_called()

        self.assertEqual(self.request(route, {}), (200, {"host": "example-node"}))
        picker.assert_called_once_with()
        picker.return_value = ""
        self.assertEqual(self.request(route, {}), (200, {"host": ""}))
        picker.side_effect = ValueError("Choose a computer in Network.")
        self.assertEqual(self.request(route, {}), (400, {"error": "Choose a computer in Network."}))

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

    def _panel_fixture(self, handler: type[BaseHTTPRequestHandler]) -> int:
        panel = self.enterContext(ThreadingHTTPServer(("127.0.0.1", 0), handler))
        thread = threading.Thread(target=panel.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(panel.shutdown)
        return panel.server_port

    def test_stale_tabs_cannot_submit_to_or_stop_a_replacement_on_the_same_port(self) -> None:
        received = []

        class Panel(BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                received.append(self.path)
                if self.path.startswith("/?"):
                    self.send_response(303)
                    self.send_header("Location", "/step/0")
                    self.end_headers()
                else:
                    self.send_response(200)
                    self.send_header("Content-Type", "text/html")
                    self.end_headers()
                    self.wfile.write(b'<form action="/"></form>')

            def do_POST(self) -> None:
                received.append((self.path, self.rfile.read(int(self.headers["Content-Length"]))))
                self.send_response(303)
                self.send_header("Location", "/step/1")
                self.end_headers()

            def log_message(self, *args: object) -> None:
                pass

        port = self._panel_fixture(Panel)
        # Two inert children announce the same fixture port in succession.
        self.server.workflow.command = [
            sys.executable,
            "-B",
            "-c",
            f"import time; print('Option panel: http://127.0.0.1:{port}/', flush=True); time.sleep(30)",
        ]
        self.addCleanup(self.server.workflow.stop)
        api = "/api/workflow"
        first = self.request(api, {})[1]["session"]
        self.assertEqual(self.request(api)[1]["session"], first)
        self.assertEqual(self.request(api, {})[1]["session"], first)
        self.assertEqual(self.request(api + "/stop", {})[0], 409)

        # An upload can span a restart. Begin it under the first session and
        # finish sending its body only after the new one is ready.
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=5)
        self.addCleanup(connection.close)
        live = "/workflow/live/"
        connection.putrequest("POST", live + first + "/")
        connection.putheader("Origin", self.server.origin)
        connection.putheader("Content-Length", "7")
        connection.endheaders(b"draft=")
        self.assertFalse(self.request(api + "/stop", {"session": first})[1]["running"])
        second = self.request(api, {})[1]["session"]
        self.assertNotEqual(first, second)
        connection.send(b"1")
        with connection.getresponse() as interrupted:
            self.assertEqual(interrupted.status, 409)
        self.assertEqual(self.request(api + "/stop", {"session": first})[0], 409)
        self.assertEqual(self.request(api)[1]["session"], second)

        def visit(method: str, path: str) -> tuple[int, str | None, bytes]:
            body = b"draft=1" if method == "POST" else None
            connection.request(method, path, body=body, headers={"Origin": self.server.origin})
            with connection.getresponse() as reply:
                return reply.status, reply.getheader("Location"), reply.read()

        self.assertEqual(visit("POST", live + first + "/")[0], 409)
        self.assertEqual(visit("POST", live)[0], 409)
        self.assertEqual(visit("GET", live + first + "/step/0")[0], 409)
        self.assertEqual(received, [])
        prefix = live + second
        self.assertEqual(visit("GET", live + "?open=1&session=" + second)[:2], (303, prefix + "/step/0"))
        self.assertIn(f'action="{prefix}/"'.encode(), visit("GET", prefix + "/step/0")[2])
        self.assertEqual(visit("POST", prefix + "/")[:2], (303, prefix + "/step/1"))
        self.assertEqual(received, ["/?open=1", "/step/0", ("/", b"draft=1")])

    def test_history_gets_cannot_rewind_but_explicit_navigation_still_posts(self) -> None:
        seen = []

        class Panel(BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                seen.append((self.path, self.headers.get("X-Cell-No-Rewind")))
                if self.path == "/step/1" and "X-Cell-No-Rewind" in self.headers:
                    self.send_response(303)
                    self.send_header("Location", "/step/2")
                else:
                    self.send_response(200)
                self.end_headers()

            def do_POST(self) -> None:
                fields = self.rfile.read(int(self.headers["Content-Length"]))
                seen.append((fields, self.headers.get("X-Cell-No-Rewind")))
                self.send_response(200)
                self.end_headers()

            def log_message(self, *args: object) -> None:
                pass

        port = self._panel_fixture(Panel)
        self.server.workflow.upstream = lambda: ("127.0.0.1", port)
        root = self.server.origin + "/workflow/live/"
        with urlopen(root + "step/1", timeout=5) as reply:
            self.assertEqual(reply.url, root + "step/2")
        with urlopen(root + "progress", timeout=5) as reply:
            self.assertEqual(reply.status, 200)
        for fields in (b"__nav=back", b"__nav=forward"):
            request = Request(root, data=fields, headers={"Origin": self.server.origin})
            with urlopen(request, timeout=5) as reply:
                self.assertEqual(reply.status, 200)
        self.assertEqual(
            seen,
            [
                ("/step/1", "1"),
                ("/step/2", "1"),
                ("/progress", None),
                (b"__nav=back", None),
                (b"__nav=forward", None),
            ],
        )

    def test_disease_workflow_is_shown_through_this_server(self) -> None:
        pdf = b"%PDF-1.7\n%\xff\xfe\x00\x80\n%%EOF\n"

        class Panel(BaseHTTPRequestHandler):
            def do_GET(self) -> None:
                path = self.path.split("?", 1)[0]
                if path == "/":
                    self.send_response(303)
                    self.send_header("Location", "/step/0")
                    self.send_header("Content-Length", "0")
                    self.end_headers()
                    return
                if path == "/structure/report/abc":
                    self.send_response(200)
                    self.send_header("Content-Type", "application/pdf")
                    self.send_header("Content-Disposition", 'attachment; filename="example.pdf"')
                    self.send_header("Content-Length", str(len(pdf)))
                    self.end_headers()
                    self.wfile.write(pdf)
                    return
                body = (
                    b'<form method="post" action="/"></form>'
                    b'<a href="/structure/report/abc" download="example.pdf">Download generation report (PDF)</a>'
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
                self.send_header("Location", f"http://127.0.0.1:{self.server.server_address[1]}/step/1")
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
        self.assertIn(b'href="/workflow/live/structure/report/abc" download="example.pdf"', body)
        connection.request("GET", "/workflow/live/structure/report/abc")
        download = connection.getresponse()
        self.assertEqual(download.status, 200)
        self.assertEqual(download.headers.get_content_type(), "application/pdf")
        self.assertEqual(download.headers.get_content_disposition(), "attachment")
        self.assertEqual(download.headers.get_filename(), "example.pdf")
        self.assertEqual(download.getheader("Cache-Control"), "no-store")
        self.assertEqual(download.read(), pdf)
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
