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

    def test_french_export_localizes_layout_and_saved_notes_only_for_this_report(self) -> None:
        title = "Étude & notes"
        for review in (True, False):
            with self.subTest(review=review):
                raw = report_export.render_saved_pdf(
                    [self.run], title=title, review_layout=review, benchmarks=review, language="fr-CA"
                )
                reader = PdfReader(BytesIO(raw))
                self.assertEqual(reader.root_object["/Lang"], "fr-CA")
                self.assertEqual(reader.metadata.title, f"{title} - Rapport de génération de liants")
                self.assertEqual(reader.metadata.subject, title)
                text = " ".join(" ".join(page.extract_text() for page in reader.pages).split())
                self.assertIn("CRIBLAGE PAR EXÉCUTION", text)
                self.assertIn("Résultats par cible", text)
                self.assertIn("Criblage par échantillon non disponible", text)
                self.assertEqual("COMPARAISON AVEC LES DONNÉES DE RÉFÉRENCE" in text, review)
                self.assertIn("FIRST", text)
                self.assertNotIn("SCREENING BY RUN", text)
                self.assertNotIn("Per-sample screening unavailable", text)

        raw = report_export.render_saved_pdf([self.run], title="", review_layout=True, benchmarks=False)
        reader = PdfReader(BytesIO(raw))
        self.assertNotEqual(reader.root_object.get("/Lang"), "fr-CA")
        self.assertEqual(reader.metadata.title, "Saved title - Binder generation report")
        text = " ".join(page.extract_text() for page in reader.pages)
        self.assertIn("Per-sample screening unavailable", text)
        self.assertNotIn("CRIBLAGE PAR EXÉCUTION", text)

    def test_unsupported_report_language_is_rejected_before_building(self) -> None:
        with patch.object(report_export, "build_generation_report") as builder:
            with self.assertRaisesRegex(ValueError, "Unsupported report language"):
                report_export.render_saved_pdf(
                    [self.run], title="", review_layout=True, benchmarks=False, language="fr-FR"
                )
            builder.assert_not_called()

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
