"""PDF adapter checks using only small local metadata fixtures."""

import json
import tempfile
import unittest
from io import BytesIO
from pathlib import Path
from unittest.mock import patch

import report_export
from pypdf import PdfReader


class SavedPDFTest(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.run = self.make_run("FIRST")

    def make_run(self, label: str) -> Path:
        path = self.root / label
        path.mkdir()
        metadata = {"target_id": label, "disease_name": "Saved title"}
        (path / "generation.json").write_text(json.dumps(metadata), encoding="utf-8")
        return path

    def test_uses_original_report_and_preserves_archive(self) -> None:
        second = self.make_run("SECOND")

        def contents() -> dict:
            return {p: p.read_bytes() for p in self.root.rglob("*") if p.is_file()}

        before = contents()
        for review in (True, False):
            with self.subTest(review=review):
                title = "Review & notes" if review else ""
                raw = report_export.render_saved_pdf(
                    [second, self.run], title=title, review_layout=review, benchmarks=review
                )
                reader = PdfReader(BytesIO(raw))
                self.assertEqual(reader.metadata.title, f"{title or 'Saved title'} - Binder generation report")
                text = "\n".join(page.extract_text() for page in reader.pages)
                self.assertIn("SCREENING BY RUN", text)
                self.assertEqual("BENCHMARK COMPARISON" in text, review)
                self.assertLess(text.index("SECOND"), text.index("FIRST"))
                self.assertNotIn(str(self.root), text)
                self.assertEqual(before, contents())

    def test_rejects_empty_duplicate_and_linked_inputs_before_rendering(self) -> None:
        empty = self.root / "empty"
        empty.mkdir()
        linked = self.root / "linked"
        linked.symlink_to(self.run, target_is_directory=True)
        nested = self.make_run("NESTED")
        (nested / "research_traces").symlink_to(empty, target_is_directory=True)
        file_link = self.make_run("LINK")
        (file_link / "screen.json").symlink_to(self.run / "generation.json")
        sibling = self.make_run("SIBLING")
        (self.root / "SIBLING.job.json").write_text("{}", encoding="utf-8")
        reference = self.make_run("REFERENCE")
        (self.root / "outside.cif").touch()
        (reference / "REFERENCE.yaml").write_text("binder:\n  input: ../outside.cif\n", encoding="utf-8")
        with patch.object(report_export, "build_generation_report") as builder:
            invalid = ([], [self.run, self.run], [empty], [linked], [nested], [file_link], [sibling], [reference])
            for selected in invalid:
                with self.subTest(selected=selected), self.assertRaises(ValueError):
                    report_export.render_saved_pdf(selected, title="", review_layout=True, benchmarks=False)
            builder.assert_not_called()
