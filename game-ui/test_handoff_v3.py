"""Recipient navigation, integrity metadata, and the actual editable ranges in a handoff."""

from __future__ import annotations

import base64
import csv
import hashlib
import io
import re
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path
from types import SimpleNamespace
from urllib.parse import unquote
from zipfile import ZipFile

from openpyxl import load_workbook
from pypdf import PdfReader

if __package__:
    from . import wet_lab_handoff as handoff
    from .handoff_workbook import build_workbook
    from .test_wet_lab_handoff import archive_run, folders, source_run
else:
    import wet_lab_handoff as handoff
    from handoff_workbook import build_workbook
    from test_wet_lab_handoff import archive_run, folders, source_run


class _Guide(HTMLParser):
    def __init__(self, text: str):
        super().__init__()
        self.tags = []
        self.feed(text)
        self.close()

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        self.tags.append((tag, dict(attrs)))

    def named(self, name: str) -> list[dict]:
        return [attrs for tag, attrs in self.tags if tag == name]


class HandoffV3Test(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()

    def check_inventory(self, archive: ZipFile, text: str, guide: _Guide) -> None:
        paths = set(archive.namelist())
        identifiers = [a["id"] for _, a in guide.tags if "id" in a]
        self.assertEqual(len(identifiers), len(set(identifiers)))
        linked = set()
        for anchor in guide.named("a"):
            href = anchor["href"]
            if href.startswith("#"):
                self.assertIn(href[1:], identifiers)
            else:
                self.assertTrue(href.startswith("./"))
                linked.add(unquote(href[2:]))
        self.assertEqual(linked, paths - {"Start-Here.html"})
        self.assertFalse(any("src" in attrs for _, attrs in guide.tags))
        self.assertEqual(len(guide.named("script")), 1)
        script = text.split("<script>")[1].split("</script>")[0].encode()
        digest = base64.b64encode(hashlib.sha256(script).digest()).decode()
        self.assertIn(f"script-src 'sha256-{digest}'", text)
        self.assertIn("default-src 'none'", text)
        inventory = next(a for a in guide.named("div") if a.get("id") == "inventory")
        manifest = archive.read("artifacts.csv")
        length = int(inventory["data-prefix-size"])
        self.assertEqual(hashlib.sha256(manifest[:length]).hexdigest(), inventory["data-prefix"])
        html = archive.read("Start-Here.html")
        self.assertEqual(
            manifest[length:].decode(),
            f"Start-Here.html,,,recipient_guide,available,,,,,,{hashlib.sha256(html).hexdigest()},{len(html)}\n",
        )
        entries = guide.named("i")
        self.assertCountEqual([a["data-path"] for a in entries], paths - {"Start-Here.html", "artifacts.csv"})
        for entry in entries:
            data = archive.read(entry["data-path"])
            self.assertEqual(int(entry["data-size"]), len(data))
            block = int(inventory["data-block"])
            hashes = [hashlib.sha256(data[n : n + block]).hexdigest() for n in range(0, max(1, len(data)), block)]
            self.assertEqual(hashes, entry["data-hashes"].split())

    def check_tables(self, archive: ZipFile, text: str) -> None:
        # Compare the guide with parsed spreadsheet records, not the physical lines of the CSV.
        rows = {}
        for name in archive.namelist():
            if name.startswith("runs/") or not name.endswith(".csv") or name == "artifacts.csv":
                continue
            for i, row in enumerate(csv.DictReader(io.StringIO(archive.read(name).decode())), 2):
                key = row["candidate_id"] or row["run_id"]
                rows.setdefault((key, name), []).append(i)
        observed = {}
        for part in re.split(r'<(?:details class="record"|section id="run-)', text)[1:]:
            key = part.split("<code>", 1)[1].split("</code>", 1)[0]
            for table in re.findall(r'<details class="tables">(.*?)</details>', part, re.S):
                for path, ranges in re.findall(r'<li><a href="\./([^"]+)">[^<]+</a><code>([^<]+)</code>', table):
                    locations = []
                    for span in ranges.split(", "):
                        endpoints = span.split("-")
                        locations.extend(range(int(endpoints[0]), int(endpoints[-1]) + 1))
                    observed[key, unquote(path)] = locations
        self.assertEqual(observed, rows)

    def test_extracted_guide_matches_scopes_workbook_and_files(self) -> None:
        first = archive_run(self.root, source_run(self.root, "one", legacy=True), "TARGET1")
        archive_run(self.root, source_run(self.root, "two"), "TARGET2")
        archive_run(self.root, source_run(self.root, "three"), "TARGET3")
        (first / "inputs").mkdir(exist_ok=True)
        (first / "inputs" / "unreadable.cif").write_text("invalid")
        review = handoff.review_runs(folders(self.root))
        a, b, excluded = sorted(handoff.preview(review)["candidates"], key=lambda item: item["target"])
        self.assertEqual(a["example_id"], b["example_id"])
        selected = [b["candidate_id"], a["candidate_id"]]
        for lang in ("en", "fr-CA"):
            with self.subTest(language=lang):
                output = self.root / f"{lang}.zip"
                title = "Study <script> & July" if lang == "en" else "/home/fixture-private/log"
                handoff.create_package(
                    review, selected, output, title=title, review_layout=False, benchmarks=False, language=lang
                )
                with ZipFile(output) as archive:
                    text = archive.read("Start-Here.html").decode()
                    guide = _Guide(text)
                    self.assertEqual(guide.named("html")[0]["lang"], lang)
                    self.assertIn("Study &lt;script&gt; &amp; July" if lang == "en" else "Guide de réception", text)
                    self.assertIn("No shortlisted record" if lang == "en" else "Aucun dossier présélectionné", text)
                    self.assertIn("No trace was linked" if lang == "en" else "Aucune trace liée", text)
                    self.assertIn("conditioning_input_unreadable", text)
                    self.assertIn("refold_criterion_unresolved", text)
                    self.assertNotIn("unreadable.cif", text)
                    self.assertNotIn("fixture-private", text)
                    self.assertIn(review.revision, text)
                    self.assertNotIn(excluded["candidate_id"], text)
                    self.assertIn(excluded["run_id"], text)
                    self.check_inventory(archive, text, guide)
                    self.check_tables(archive, text)
                    readme = archive.read("README.md").decode()
                    self.assertIn("Start-Here.html", readme)
                    self.assertIn("Extract the ZIP" if lang == "en" else "Extrayez le ZIP", readme)
                    workbook = load_workbook(io.BytesIO(archive.read("Lab-Submission.xlsx")))
                    start = workbook["Start Here"]
                    self.assertIn("Start-Here.html", start["B2"].value)
                    summary = PdfReader(io.BytesIO(archive.read("Handoff-Summary.pdf")))
                    pdf = "\n".join(page.extract_text() for page in summary.pages)
                    parts = text.split('<details class="record"')[1:]
                    self.assertEqual(len(parts), 2)
                    for n, part in enumerate(parts, 2):
                        key = workbook["Candidates"][f"A{n}"].value
                        self.assertIn(key, selected)
                        self.assertIn(key, part.split("</summary>", 1)[0])
                        self.assertIn(f"<code>H{n}:L{n}</code>", part)
                        self.assertIn(f"Candidates!A{n} / Review!H{n}:L{n}", pdf)
                        link = next(cell.hyperlink for cell in start["A"] if cell.value == key)
                        self.assertEqual(link.location, f"'Candidates'!A{n}")
                        self.assertIsNone(link.target)
                review.unchanged()

    def test_blue_ranges_follow_components_and_exclude_locked_cells(self) -> None:
        rows = [
            {
                "candidate_id": key,
                "example_id": "duplicate",
                "suggested": False,
                "gaps": "",
                "target": "",
                "identity_status": "verified",
                "refold_status": "unresolved",
            }
            for key in ("a", "b")
        ]
        components = [
            {"candidate_id": key, "component_id": str(i), "role": role, "modality": kind}
            for i, (key, role, kind) in enumerate(
                [
                    ("a", "designed", "protein"),
                    ("a", "target", "protein"),
                    ("a", "designed", "ligand"),
                    ("b", "designed", "protein"),
                ]
            )
        ]
        cells = {}
        book = load_workbook(io.BytesIO(build_workbook(rows, components, run_count=1, revision="rev", locations=cells)))
        self.assertEqual(cells["a"]["Constructs"], ["O2:X2", "P3:P3", "R3:X3"])
        self.assertEqual(cells["b"]["Constructs"], ["O4:X4"])
        for sheet in book.worksheets[2:]:
            blue = {c.coordinate for row in sheet for c in row if not c.protection.locked}
            listed = set()
            for key, places in cells.items():
                for address in places[sheet.title]:
                    for row in sheet[address]:
                        self.assertEqual(sheet.cell(row[0].row, 1).value, key)
                        listed.update(c.coordinate for c in row)
            self.assertSetEqual(listed, blue)

    def test_large_streamed_and_generated_files_preserve_both_digest_scales(self) -> None:
        data = b"a" * handoff.BLOCK_SIZE + b"tail"
        source = self.root / "fixture.bin"
        source.write_bytes(data)
        run = SimpleNamespace(id="run", folder=self.root, files=handoff._snapshot(self.root))
        with ZipFile(io.BytesIO(), "w") as archive:
            package = handoff.Package(archive)
            package.copy("stream.bin", source, "run_provenance", run=run)
            package.add("generated.bin", data, "recorded_metrics")
            expected = [hashlib.sha256(part).hexdigest() for part in (data[:-4], b"tail")]
            self.assertEqual(package.blocks, {"stream.bin": expected, "generated.bin": expected})
            for item in package.artifacts:
                self.assertEqual(item["exported_sha256"], hashlib.sha256(data).hexdigest())
            package.add("exact.bin", data[:-4], "run_provenance")
            self.assertNotIn("exact.bin", package.blocks)

    def test_disjoint_csv_ranges_preserve_scope(self) -> None:
        rows = [{"run_id": "r", "candidate_id": key, "notes": "line one\nline two"} for key in ("a", "a", "", "b", "a")]
        with ZipFile(io.BytesIO(), "w") as archive:
            package = handoff.Package(archive)
            package.table("data.csv", rows, (), "recorded_metrics")
            self.assertEqual(package.table_rows[("r", "a")]["data.csv"], ["2-3", "6"])
            self.assertEqual(package.table_rows[("r", "")]["data.csv"], ["4"])
            self.assertEqual(package.table_rows[("r", "b")]["data.csv"], ["5"])


if __name__ == "__main__":
    unittest.main()
