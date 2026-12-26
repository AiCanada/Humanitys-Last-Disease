"""Exercise the read-only report browser using isolated archive fixtures."""

import csv
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from reports import TEXT_LIMIT, list_reports, read_report


class ReportTest(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.run = self.root / "run"
        self.run.mkdir()

    def save(self, name: str, data: dict | bytes) -> Path:
        path = self.run / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data if isinstance(data, bytes) else json.dumps(data).encode())
        return path

    def preview(self, report: dict) -> dict:
        data, mime = read_report(self.run, report["id"])
        self.assertEqual(mime, "text/plain; charset=utf-8")
        return json.loads(data)

    def test_only_saved_sections_appear_and_keep_their_identity(self) -> None:
        record = {
            "states": {"example": "untested"},
            "refold": {"blocker": "example"},
            "method_selection": {"binder_refold_summary": {"count": 0}, "other": "unrelated"},
            "human_protocol": {"label": "saved"},
            "dynamics": {"label": "separate"},
        }
        path = self.save("screen.json", record)
        original = path.read_bytes()
        documents = list_reports(self.run)
        index = {doc["category"]: doc for doc in documents}
        self.assertEqual(set(index), {"screening", "refolding", "human", "dynamics"})
        self.assertEqual(len({doc["id"] for doc in documents}), 4)
        self.assertTrue(all(doc["size"] == len(original) for doc in documents))
        self.assertNotIn(str(self.root), str(documents))
        self.assertEqual(self.preview(index["screening"]), record)
        self.assertEqual(self.preview(index["human"]), record["human_protocol"])
        self.assertEqual(self.preview(index["dynamics"]), record["dynamics"])
        self.assertEqual(
            self.preview(index["refolding"]),
            {"refold": record["refold"], "method_selection": {"binder_refold_summary": {"count": 0}}},
        )
        self.assertEqual(path.read_bytes(), original)
        self.save("screen.json", {"states": {}})
        self.assertEqual([doc["category"] for doc in list_reports(self.run)], ["screening"])
        with self.assertRaises(FileNotFoundError):
            read_report(self.run, index["human"]["id"])

    def test_private_fields_are_not_returned(self) -> None:
        self.save(
            "generation.json",
            {
                "id": "example",
                "details": [{"apiKey": "concealed", "ACCESS_TOKEN": "concealed", "UserName": "concealed"}],
                "path": "/private/concealed",
                "windows": "Q:\\private\\concealed",
                "description": "Authorization: Bearer concealed",
            },
        )
        self.save(
            "inference_metrics/per_example_metrics.csv",
            b"example_id,API_key,source,number\nexample,concealed,/private/concealed,1\n",
        )
        docs = list_reports(self.run)
        self.assertEqual(len(docs), 2)
        for doc in docs:
            text = str(self.preview(doc))
            self.assertNotIn("concealed", text)
            self.assertIn("example", text)

    def test_pdf_download_requires_a_recognized_name_and_complete_pdf(self) -> None:
        pdf = b"%PDF-1.7\n%%EOF\n"
        self.save("private.pdf", pdf)
        self.save("generation-reports/private.pdf", pdf)
        path = self.save("generation-reports/generation-20260514-150902-1234abcd.pdf", pdf)
        (document,) = list_reports(self.run)
        self.assertEqual(document["category"], "pdf")
        self.save("screen.json", {"dynamics": {"label": "unrelated"}})
        with patch("reports._sections", side_effect=AssertionError("Unrelated report read")):
            self.assertEqual(read_report(self.run, document["id"]), (pdf, "application/pdf"))
        path.write_bytes(b"%PDF-1.7\n")
        with self.assertRaises(ValueError):
            read_report(self.run, document["id"])

    def test_table_preview_marks_omitted_rows_and_rejects_misaligned_data(self) -> None:
        table = self.save("evaluation_metrics/per_example_metrics.csv", b"id,number\n" + b"row,2\n" * 51)
        (document,) = list_reports(self.run)
        preview = self.preview(document)
        self.assertEqual(document["category"], "refolding")
        self.assertEqual(preview["columns"], ["id", "number"])
        self.assertEqual(preview["rows"], [["row", "2"]] * 50)
        self.assertTrue(preview["moreRows"])
        table.write_bytes(b"id,number\nrow,2,unknown\n")
        with self.assertRaises(ValueError):
            read_report(self.run, document["id"])

    def test_complete_table_preserves_rows_and_redacts_across_batch_boundaries(self) -> None:
        raw = io.StringIO(newline="")
        writer = csv.writer(raw)
        writer.writerow(["id", "account", "comment", "location", *[f"label{n}" for n in range(53)]])
        for i in range(560):
            writer.writerow([f"00{i}", "private field", 'Été, "quoted"\r\nnext', "/private/place", *(["a"] * 53)])
        path = self.save("inference_metrics/per_example_metrics.csv", raw.getvalue().encode())
        (document,) = list_reports(self.run)
        self.assertTrue(self.preview(document)["moreRows"])
        data, mime = read_report(self.run, document["id"], full_table=True)
        self.assertEqual(mime, "text/plain; charset=utf-8")
        self.assertNotIn(b"private", data)
        rows = list(csv.reader(io.StringIO(data.decode(), newline="")))
        self.assertEqual(len(rows), 561)
        self.assertTrue(all(len(row) == 57 for row in rows))
        self.assertEqual(rows[-1][:4], ["00559", "[redacted]", 'Été, "quoted"\r\nnext', "[path]"])
        with patch("reports.TABLE_LIMIT", 20), self.assertRaises(ValueError):
            read_report(self.run, document["id"], full_table=True)
        path.write_bytes(raw.getvalue().encode() + b"invalid,row\n")
        self.assertTrue(self.preview(document)["moreRows"])
        with self.assertRaises(ValueError):
            read_report(self.run, document["id"], full_table=True)
        path.unlink()
        with self.assertRaises(FileNotFoundError):
            read_report(self.run, document["id"], full_table=True)

    def test_unrecognized_files_links_and_stale_selection(self) -> None:
        outside = self.root / "outside"
        outside.mkdir()
        external = outside / "generation.json"
        external.write_text("{}", encoding="utf-8")
        (outside / "per_example_metrics.csv").write_text("x\n1\n", encoding="utf-8")
        (self.run / "inference_metrics").symlink_to(outside, target_is_directory=True)
        (self.run / "confidence.json").hardlink_to(external)
        self.save("unlisted.json", {})
        path = self.save("generation.json", {"id": "local"})
        (document,) = list_reports(self.run)
        path.unlink()
        path.symlink_to(external)
        self.assertEqual(list_reports(self.run), [])
        link = self.root / "link"
        link.symlink_to(outside, target_is_directory=True)
        self.assertEqual(list_reports(link), [])
        for identifier in (document["id"], "../outside/generation.json", "unlisted.json"):
            with self.assertRaises(FileNotFoundError):
                read_report(self.run, identifier)

    def test_broken_and_oversized_records_are_bounded(self) -> None:
        self.save("human_protocol.json", b"\x00" * (TEXT_LIMIT + 1))
        self.save("screen.json", b"{")
        (doc,) = list_reports(self.run)
        self.assertEqual(doc["category"], "screening")
        with self.assertRaises(ValueError):
            read_report(self.run, doc["id"])
        self.save("screen.json", {"note": "x" * 300})
        with patch("reports.PREVIEW_LIMIT", 32):
            data, _ = read_report(self.run, doc["id"])
            self.assertTrue(data.endswith(b"Preview truncated."))
            self.assertLess(len(data), 64)


if __name__ == "__main__":
    unittest.main()
