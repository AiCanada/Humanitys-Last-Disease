"""End-to-end checks for the reviewed shortlist and printable ZIP inventory."""

from __future__ import annotations

import csv
import hashlib
import io
import tempfile
import unittest
from datetime import date
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

from openpyxl import load_workbook
from pypdf import PdfReader

if __package__:
    from . import wet_lab_handoff as handoff
    from .test_wet_lab_handoff import archive_run, folders, source_run
else:
    import wet_lab_handoff as handoff
    from test_wet_lab_handoff import archive_run, folders, source_run


def _rows(archive: ZipFile, name: str) -> list[dict]:
    return list(csv.DictReader(io.StringIO(archive.read(name).decode("utf-8"))))


class HandoffV2Test(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()

    def test_qualification_totals_keep_gaps_and_missing_verdicts_distinct(self) -> None:
        records = [
            {"scientific_qualification_status": "verified_pass", "gaps": "optional_file_missing"},
            {"scientific_qualification_status": "verified_fail", "gaps": "experimental_record_missing"},
            {"scientific_qualification_status": "incomplete", "gaps": ""},
            {"scientific_qualification_status": "unknown", "gaps": ""},
            {"gaps": ""},
        ]
        self.assertEqual(
            handoff.qualification_totals(records),
            "Scientific qualification · Documented passes 1 · Verified failures 1 · Incomplete 3",
        )

    def test_shortlist_and_final_inventory_in_both_languages(self) -> None:
        first = archive_run(self.root, source_run(self.root, "one", legacy=True), "TARGET1")
        second = archive_run(self.root, source_run(self.root, "two"), "TARGET2")
        (first / "inputs").mkdir(exist_ok=True)
        (first / "inputs/unreadable.cif").write_bytes(b"damaged")
        (second / "config.yaml").write_text("broken: [", encoding="utf-8")
        review = handoff.review_runs(folders(self.root))
        preview = handoff.preview(review)
        selected, excluded = sorted(preview["candidates"], key=lambda row: row["target"])
        self.assertEqual(selected["example_id"], excluded["example_id"])
        self.assertEqual(selected["original_run_name"], excluded["original_run_name"])
        self.assertNotEqual(selected["candidate_id"], excluded["candidate_id"])
        self.assertNotIn("inputs/unreadable.cif", selected["available_inputs"])
        run_files = preview["run_files"]
        self.assertIn("conditioning_input", run_files[selected["run_id"]]["available"])
        self.assertIn("conditioning_input_unreadable", run_files[selected["run_id"]]["missing"])
        self.assertIn("provenance_file_unreadable", run_files[excluded["run_id"]]["missing"])
        self.assertIn("candidate_research_trace_missing", selected["missing_files"])
        self.assertNotIn("refold_criterion_unresolved", selected["missing_files"])
        self.assertIn("refold_criterion_unresolved", selected["gaps"])
        self.assertIn("generated_design", selected["available_files"])
        self.assertNotIn("refold_prediction", selected["available_files"])
        for language, title, heading, guide, unresolved in (
            ("en", "Archive <June> & July", "Handoff summary", "File guide", "Unresolved"),
            ("fr-CA", "/home/fixture-private/notes", "Sommaire du transfert", "Guide des fichiers", "Indéterminé"),
        ):
            with self.subTest(language=language):
                path = self.root / f"{language}.zip"
                handoff.create_package(
                    review,
                    [selected["candidate_id"]],
                    path,
                    title=title,
                    review_layout=False,
                    benchmarks=False,
                    language=language,
                )
                with ZipFile(path) as archive:
                    rows = _rows(archive, "artifacts.csv")
                    self.assertEqual(tuple(rows[0]), handoff._ARTIFACT_COLUMNS)
                    available = [row["path"] for row in rows if row["status"] == "available"]
                    self.assertCountEqual([*available, "artifacts.csv"], archive.namelist())
                    for row in rows:
                        if row["status"] == "available":
                            content = archive.read(row["path"])
                            self.assertEqual(hashlib.sha256(content).hexdigest(), row["exported_sha256"])
                            self.assertEqual(len(content), int(row["size"]))
                        else:
                            self.assertFalse(row["path"] or row["exported_sha256"] or row["size"])
                    self.assertIn("Handoff-Summary.pdf", available)
                    self.assertIn(b"Handoff-Summary.pdf", archive.read("README.md"))
                    self.assertIn("Submission-Note.txt", available)
                    self.assertIn(b"Submission-Note.txt", archive.read("README.md"))
                    note = archive.read("Submission-Note.txt").decode()
                    self.assertIn(title if language == "en" else "Étude locale", note)
                    self.assertIn(review.revision, note)
                    selected_label = "Shortlisted records" if language == "en" else "Dossiers présélectionnés"
                    self.assertIn(f"{selected_label} · 1", note)
                    self.assertIn(
                        "Runs in the full report · 2" if language == "en" else "Exécutions du rapport complet · 2", note
                    )
                    self.assertIn(selected["candidate_id"], note)
                    self.assertNotIn(excluded["candidate_id"], note)
                    self.assertIn(excluded["run_id"], note)
                    self.assertIn("conditioning_input_unreadable", note)
                    self.assertIn("provenance_file_unreadable", note)
                    self.assertIn("refold_criterion_unresolved", note)
                    self.assertEqual(note.count("candidate_research_trace_missing"), 1)
                    wording = (
                        "No trace was linked to this record." if language == "en" else "Aucune trace liée à ce dossier."
                    )
                    self.assertIn(wording, note)
                    self.assertNotIn("fixture-private", note)
                    self.assertNotIn("unreadable.cif", note)
                    self.assertIn("Candidates!A2", note)
                    self.assertIn("Review!H2:L2", note)
                    workbook = load_workbook(io.BytesIO(archive.read("Lab-Submission.xlsx")))
                    self.assertIn("Handoff-Summary.pdf", [cell.value for cell in workbook["Start Here"]["B"]])
                    self.assertIn("Submission-Note.txt", [cell.value for cell in workbook["Start Here"]["B"]])
                    self.assertFalse(workbook["Assay Requests"]["C2"].protection.locked)
                    self.assertIsNone(workbook["Assay Requests"]["C2"].value)
                    pdf = PdfReader(io.BytesIO(archive.read("Handoff-Summary.pdf")))
                    pages = [page.extract_text() for page in pdf.pages]
                    text = "\n".join(pages)
                    totals = (
                        "Documented passes 0 · Verified failures 0 · Incomplete 1"
                        if language == "en"
                        else "Réussites documentées 0 · Échecs vérifiés 0 · Incomplets 1"
                    )
                    self.assertIn(totals, " ".join(pages[0].split()))
                    self.assertIn("Records with gaps" if language == "en" else "Dossiers avec lacunes", pages[0])
                    self.assertIn(totals, note)
                    self.assertIn(totals, archive.read("Start-Here.html").decode())
                    self.assertIn(totals, archive.read("README.md").decode())
                    self.assertIn(totals, [cell.value for cell in workbook["Start Here"]["B"]])
                    if language == "fr-CA":
                        self.assertEqual(pdf.root_object["/Lang"], "fr-CA")
                        self.assertIn("Étude locale", pages[0])
                    else:
                        self.assertIn(title, pages[0])
                    self.assertIn(heading, pages[0])
                    self.assertIn(review.revision, pages[0])
                    self.assertIn(date.today().isoformat(), pages[0])
                    self.assertIn("SHA-256", pages[0])
                    self.assertIn(unresolved, text)
                    self.assertIn(selected["candidate_id"], text)
                    self.assertIn(selected["original_run_name"], text)
                    self.assertNotIn(excluded["candidate_id"], text)
                    self.assertNotIn("fixture-private", text)
                    self.assertNotIn("unreadable.cif", text)
                    self.assertIn("conditioning_input_unreadable", text)
                    self.assertIn("provenance_file_unreadable", text)
                    for gap in selected["gaps"]:
                        self.assertIn("".join(gap.split()), "".join(text.split()))
                    inventory = "".join(text.split(guide, 1)[1].split())
                    for name in archive.namelist():
                        self.assertEqual(inventory.count(name), 1, name)
                    self.assertNotIn("conditioning_input_unreadable", inventory)
                    self.assertEqual(
                        [r["candidate_id"] for r in _rows(archive, "candidates.csv")], [selected["candidate_id"]]
                    )
                review.unchanged()

    def test_empty_and_duplicate_selections_and_incorrect_manifest(self) -> None:
        archive_run(self.root, source_run(self.root, "source"), "TARGET")
        review = handoff.review_runs(folders(self.root))
        key = review.runs[0].candidates[0].id
        output = self.root / "handoff.zip"
        for ids in ([], [key, key]):
            with self.assertRaises(handoff.InvalidSelectionError):
                handoff.create_package(
                    review, ids, output, title="", review_layout=False, benchmarks=False, language="en"
                )
            self.assertFalse(output.exists())
        handoff.create_package(review, [key], output, title="", review_layout=False, benchmarks=False, language="en")
        with ZipFile(output) as archive:
            artifacts = _rows(archive, "artifacts.csv")
            for row in artifacts:
                if row["size"]:
                    row["size"] = int(row["size"])
            handoff._validate_zip(output, artifacts)
            summary = next(row for row in artifacts if row["path"] == "Handoff-Summary.pdf")
            for field, value in (("size", summary["size"] + 1), ("exported_sha256", "0" * 64), ("manifest", None)):
                changed = self.root / f"incorrect-{field}.zip"
                altered = [
                    dict(row) if row != summary or field == "manifest" else {**row, field: value} for row in artifacts
                ]
                with ZipFile(changed, "w") as invalid:
                    for name in archive.namelist():
                        data = archive.read(name)
                        if name == "artifacts.csv":
                            data = (
                                data + b" " if field == "manifest" else handoff._csv(altered, handoff._ARTIFACT_COLUMNS)
                            )
                        invalid.writestr(name, data)
                with self.subTest(field=field), self.assertRaises(ValueError):
                    handoff._validate_zip(changed, altered)

    def test_rejects_stale_archive_during_summary_and_paths_that_need_redaction(self) -> None:
        run = archive_run(self.root, source_run(self.root, "live"), "TARGET")
        review = handoff.review_runs(folders(self.root))
        key = review.runs[0].candidates[0].id
        render = handoff.render_summary

        def change_archive(*args, **kwargs) -> bytes:
            result = render(*args, **kwargs)
            (run / "experimental_validation.json").write_text("{}", encoding="utf-8")
            return result

        with (
            patch.object(handoff, "render_summary", side_effect=change_archive),
            self.assertRaises(handoff.ArchiveChangedError),
        ):
            handoff.create_package(
                review, [key], self.root / "stale.zip", title="", review_layout=False, benchmarks=False, language="en"
            )
        with ZipFile(io.BytesIO(), "w") as archive:
            with self.assertRaises(ValueError):
                handoff.Package(archive).add("runs/home/fixture-private/data.txt", b"sample", "run_provenance")
            self.assertFalse(archive.namelist())

    def test_long_selection_and_file_guide_paginate_without_losing_ids(self) -> None:
        records, files = [], []
        run = "b" * 24
        for index in range(165):
            key = f"{run}-{index:020d}"
            records.append(
                {
                    "candidate_id": key,
                    "run_id": run,
                    "original_run_name": "Même nom",
                    "example_id": "Duplicated sample",
                    "target": "Demo",
                    "identity_status": "verified",
                    "screen_status": "unverified",
                    "refold_status": "unresolved",
                    "completeness": "incomplete",
                    "gaps": f"gap_{index:04d}",
                }
            )
            files.append({"path": f"runs/{run}/candidates/{key}/design.cif", "kind": "generated_design"})
        content = handoff.render_summary(
            records,
            files,
            title="",
            studies=["Étude à Québec"],
            revision="a" * 64,
            language="fr-CA",
        )
        pages = [page.extract_text() for page in PdfReader(io.BytesIO(content)).pages]
        self.assertGreater(len(pages), 3)
        self.assertIn("Étude à Québec", pages[0])
        records_text, inventory = "\n".join(pages).split("Guide des fichiers", 1)
        inventory = "".join(inventory.split())
        for row, file in zip(records, files, strict=True):
            self.assertIn(row["candidate_id"], records_text)
            self.assertIn(row["gaps"], records_text)
            self.assertEqual(inventory.count(file["path"]), 1)
