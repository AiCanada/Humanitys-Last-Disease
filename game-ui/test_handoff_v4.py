"""Sender instructions and return checks remain separate from recorded results."""

from __future__ import annotations

import hashlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

from openpyxl import load_workbook
from pypdf import PdfReader

from rfproteina.disease.generation_report_locale import report_language

if __package__:
    from . import wet_lab_handoff as handoff
    from .handoff_guide import required_cells
    from .handoff_request import InvalidBriefError, parse_brief, shareable_title
    from .handoff_summary import experimental_label
    from .handoff_workbook import build_workbook
    from .test_handoff_v3 import _Guide
    from .test_wet_lab_handoff import archive_run, folders, source_run
else:
    import wet_lab_handoff as handoff
    from handoff_guide import required_cells
    from handoff_request import InvalidBriefError, parse_brief, shareable_title
    from handoff_summary import experimental_label
    from handoff_workbook import build_workbook
    from test_handoff_v3 import _Guide
    from test_wet_lab_handoff import archive_run, folders, source_run

REQUEST = {
    "mode": "workbook",
    "task": "=Review <script> & notes",
    "return_to": "Review desk",
    "channel": "Team inbox",
    "deadline": "2027-01-15",
    "extras": "Comments memo",
    "fields": ["Review.review_notes", "Review.disposition", "Constructs.production_notes"],
}


class HandoffV4Test(unittest.TestCase):
    def test_sender_instructions_cross_documents_and_no_changes_to_evidence(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        archive_run(root, source_run(root, "one"), "TARGET")
        review = handoff.review_runs(folders(root))
        preview = handoff.preview(review)
        ids = [row["candidate_id"] for row in preview["candidates"]]
        self.assertEqual(preview["response_fields"]["Review"]["Review.review_notes"], "Review notes")
        expected = parse_brief(REQUEST, review.revision, ids)
        evidence = {}
        for mode, lang in [(None, "en"), ("workbook", "en"), ("workbook", "fr-CA"), ("reference", "fr-CA")]:
            with self.subTest(mode=mode, language=lang):
                payload = REQUEST if mode == "workbook" else ({"mode": mode, "task": "Read only"} if mode else None)
                path = root / f"{mode}-{lang}.zip"
                handoff.create_package(
                    review, ids, path, title="Test", review_layout=False, benchmarks=False, language=lang, brief=payload
                )
                with ZipFile(path) as archive:
                    current = {
                        name: hashlib.sha256(archive.read(name)).digest()
                        for name in archive.namelist()
                        if name.startswith(("evidence/", "runs/"))
                        or name in ("candidates.csv", "molecular_components.csv")
                    }
                    if not evidence:
                        evidence = current
                    self.assertEqual(evidence, current)
                    text = archive.read("Start-Here.html").decode()
                    guide = _Guide(text)
                    readme = archive.read("README.md").decode()
                    note = archive.read("Submission-Note.txt").decode()
                    pdf = "\n".join(
                        page.extract_text() for page in PdfReader(io.BytesIO(archive.read("Handoff-Summary.pdf"))).pages
                    )
                    book = load_workbook(io.BytesIO(archive.read("Lab-Submission.xlsx")))
                    intro = [cell.value for cell in book["Start Here"]["B"]]
                    glossary = Path(__file__).with_name("locales") / "handoff.fr-CA.json"
                    terms = json.loads(glossary.read_text(encoding="utf-8"))
                    headings = set(book.sheetnames)
                    directory = text.split('<div id="column-list"', 1)[1].split("</details>", 1)[0]
                    start = book["Start Here"]
                    jumps = {a.value: (a, b) for a, b in start.iter_rows(min_row=2) if a.hyperlink}
                    requested = {"Review!I1", "Review!L1", "Constructs!X1"} if mode == "workbook" else set()
                    self.assertEqual('id="column-required"' in text, bool(requested))
                    self.assertEqual(directory.count('<strong class="required">'), len(requested))
                    self.assertEqual(directory.count("<li>"), sum(sheet.max_column for sheet in book.worksheets[1:]))
                    for sheet in book.worksheets[1:]:
                        for header in sheet[1]:
                            headings.add(header.value)
                            ref = f"{sheet.title}!{header.coordinate}"
                            self.assertEqual(directory.count(f"<code>{ref}</code>"), 1)
                            if lang == "fr-CA":
                                self.assertEqual(header.comment.text, terms[header.value])
                                link, caption = jumps[ref]
                                self.assertIsNone(link.hyperlink.target)
                                self.assertEqual(link.hyperlink.location, f"'{sheet.title}'!{header.coordinate}")
                                self.assertIn(terms[header.value], caption.value)
                                self.assertIn(f"({header.value})", caption.value)
                                self.assertEqual("Champ demandé" in caption.value, ref in requested)
                                self.assertIn(terms[header.value], directory)
                            else:
                                self.assertIsNone(header.comment)
                                self.assertNotIn(ref, jumps)
                    self.assertEqual(headings, terms.keys())
                    self.assertEqual(book["Review"]["L1"].value, "Review notes")
                    if lang == "fr-CA":
                        self.assertIn("Repères en français", [cell.value for cell in book["Start Here"]["A"]])
                        shortcut = jumps["Repères en français"][0]
                        self.assertEqual(shortcut.coordinate, "A3")
                        destination = start[shortcut.hyperlink.location.split("!")[1]]
                        self.assertEqual(destination.value, "Lexique des colonnes")
                        back = start.cell(destination.row, 2)
                        self.assertEqual(back.hyperlink.location, f"'Start Here'!{shortcut.coordinate}")
                        self.assertIn("candidat / mesuré (measured)", note)
                        self.assertIn("Identité · Vérifiée", note)
                        self.assertIn("Identité · Vérifiée", pdf)
                        self.assertIn("Identité</dt><dd>Vérifiée", text)
                        self.assertIn("Dossier de criblage</dt><dd>Vérifié", text)
                        self.assertIn("protéine", note)
                        self.assertIn("deux sur trois Conforme", readme)
                    self.assertEqual(len(guide.named("script")), 1)
                    if mode != "workbook":
                        self.assertNotIn('id="response-file"', text)
                        self.assertNotIn("Review · I2, L2", note)
                        self.assertNotIn("Review desk", text + pdf + readme + note)
                        if mode == "reference":
                            for doc in [text, pdf, readme, note]:
                                self.assertIn("Aucune réponse demandée", doc)
                            self.assertIn("Read only", intro)
                            self.assertIn("Objet · Read only", note)
                        else:
                            self.assertNotIn('id="assignment"', text)
                            self.assertIn("Work and return arrangements are separate", note)
                            self.assertNotIn("Request ID", note)
                        continue
                    self.assertIn('id="response-file"', text)
                    for identifier in ("check-package", "check-identity", "check-fields", "check-extras",
                                       "response-pages", "response-prev", "response-next"):
                        self.assertIn(f'id="{identifier}"', text)
                    self.assertIn("=Review &lt;script&gt; &amp; notes", text)
                    self.assertIn(REQUEST["task"], intro)
                    self.assertIn(REQUEST["task"], note)
                    self.assertIn("Review · Laboratory disposition, Review notes", note)
                    self.assertIn("Review · I2, L2", note)
                    self.assertIn("Constructs · X2", note)
                    self.assertIn(
                        "Required workbook cells · 3" if lang == "en" else "Cellules requises dans le classeur · 3",
                        note,
                    )
                    self.assertTrue(all(cell.data_type != "f" for sheet in book for row in sheet for cell in row))
                    for value in [
                        expected.request_id,
                        REQUEST["channel"],
                        REQUEST["deadline"],
                        REQUEST["extras"],
                        REQUEST["return_to"],
                    ]:
                        for doc in [text, readme, pdf, intro, note]:
                            self.assertIn(value, doc)
                    spec = json.loads(next(a["data-spec"] for a in guide.named("div") if a.get("id") == "response"))
                    self.assertEqual(spec["request"], expected.request_id)
                    self.assertEqual(spec["revision"], review.revision)
                    self.assertEqual(spec["sheets"]["Review"]["ids"], [[ids[0]]])
                    self.assertEqual(
                        spec["sheets"]["Review"]["required"], {"I": "Laboratory disposition", "L": "Review notes"}
                    )
                    if lang == "fr-CA":
                        for doc in [text, note, readme, pdf, " ".join(map(str, intro))]:
                            self.assertIn("Notes de révision", " ".join(doc.split()))
                        self.assertEqual(spec["sheets"]["Review"]["field_labels"]["Review notes"], "Notes de révision")
                    else:
                        self.assertNotIn("field_labels", spec["sheets"]["Review"])
                    self.assertIn("I2, L2", text)
                    self.assertIn("X2", text)
                    self.assertEqual(book["Review"]["L2"].border.bottom.style, "medium")
                    self.assertFalse(book["Review"]["K2"].protection.locked)
                    self.assertTrue(book["Review"]["G2"].protection.locked)
                    self.assertEqual(book["Review"]["A2"].value, ids[0])
                    self.assertIn("Check saved workbook" if lang == "en" else "Vérifier le classeur enregistré", text)
                review.unchanged()

    def test_french_spacing_and_free_text_survive_the_handoff(self) -> None:
        purpose = "Consultez la colonne «\u00a0Review notes\u00a0»."
        brief = parse_brief({"mode": "reference", "task": purpose + "\nMerci."}, "rev", ["a"])
        self.assertEqual(brief.task, purpose + " Merci.")
        with report_language("fr-CA"):
            self.assertEqual(experimental_label("none / not_recorded"), "aucune / non consigné")
            self.assertEqual(experimental_label("run / Home / Review"), "exécution / Home / Review")
        self.assertEqual(experimental_label("run / Home"), "run / Home")

    def test_brief_requires_explicit_return_route_and_fields_and_rejects_private_values(self) -> None:
        for changes in (
            {"mode": "unknown"},
            {"task": "  "},
            {"task": "a" * 401},
            {"return_to": ""},
            {"channel": False},
            {"deadline": "2027-02-29"},
            {"deadline": "20270104"},
            {"extras": "bad\x00value"},
            {"fields": []},
            {"fields": ["Review.review_notes"] * 2},
            {"fields": ["Review.candidate_id"]},
            {"fields": ["arbitrary"]},
            {"fields": "Reviewer"},
            {"extra": "field"},
            {"channel": "/home/fixture-private/inbox"},
            {"mode": "reference"},
        ):
            with self.subTest(keys=tuple(changes)), self.assertRaises(InvalidBriefError):
                parse_brief({**REQUEST, **changes}, "rev", ["a"])

    def test_request_identity_is_stable_across_click_order_but_sensitive_to_scope(self) -> None:
        brief = parse_brief(REQUEST, "rev", ["a", "b"])
        self.assertEqual(
            brief, parse_brief({**REQUEST, "fields": list(reversed(REQUEST["fields"]))}, "rev", ["b", "a"])
        )
        self.assertNotEqual(brief.request_id, parse_brief(REQUEST, "rev", ["b"]).request_id)
        self.assertNotEqual(brief.request_id, parse_brief(REQUEST, "rev2", ["a", "b"]).request_id)
        no_due = parse_brief({**REQUEST, "deadline": ""}, "rev", ["a", "b"])
        self.assertNotEqual(brief.request_id, no_due.request_id)
        self.assertIn(("Due date", "No fixed deadline"), no_due.details())

    def test_private_instructions_are_neither_echoed_nor_copied_into_the_title(self) -> None:
        for private in (
            "file:///private/fixture",
            "file:%2F%2F%2Fprivate%2Ffixture",
            "%252Fhome%252Ffixture%252Finbox",
            "/Users/" + "fixture/inbox",
            r"%USERPROFILE%\fixture",
            r"$env:USERPROFILE\fixture",
            "$HOME/fixture",
            r"D:\private\fixture",
            r"\\server\fixture\inbox",
            "https://desk:" + "fixture@example.invalid/",
            "https://example.invalid/view?access_token=" + "fixture",
            "https://example.invalid/view?ok=yes&X-Amz-Signature=fixture",
            "https://example.invalid/record?X-Amz-Security-Token=fixture",
            "https://example.invalid/desk?secret=fixture",
            "https://example.invalid/view#%74oken=fixture",
            '{"password":' + '"fixture"}',
            "'api_key': " + "'fixture'",
            "Authorization: Token " + "fixture",
            "Authorization : " + "Bearer " + "fixture",
            "X-API-Key:\u00a0" + "fixture",
        ):
            value = "Desk · " + private
            self.assertNotIn("fixture", shareable_title(value))
            for field in ("task", "return_to", "channel", "extras"):
                with self.subTest(field=field, length=len(value)):
                    with self.assertRaises(InvalidBriefError) as caught:
                        parse_brief({**REQUEST, field: value}, "rev", ["a"])
                    self.assertNotIn("fixture", str(caught.exception))

    def test_contact_details_and_public_links_remain_literal(self) -> None:
        for value in (
            "desk@example.invalid",
            "https://example.invalid/Users/desk?record=17&view=summary",
            "https://example.invalid/inbox?subject=Notes%20for%20review",
            "https://example.invalid/view?password_policy=current",
            "Please confirm the authorization process with the desk.",
            "Envoyez le dossier au secrétariat\u00a0: équipe A.",
            "Review 100% of records. No password needed.",
        ):
            self.assertEqual(parse_brief({**REQUEST, "channel": value}, "rev", ["a"]).channel, value)
            self.assertEqual(shareable_title(value), value)

    def test_locked_rows_are_not_requested(self) -> None:
        records = [
            {
                "candidate_id": "a",
                "example_id": "a",
                "suggested": False,
                "gaps": "",
                "target": "",
                "identity_status": "verified",
                "refold_status": "unresolved",
            }
        ]
        components = [
            {"candidate_id": "a", "component_id": str(i), "role": "designed", "modality": kind}
            for i, kind in enumerate(("ligand", "protein"))
        ]
        brief = parse_brief({**REQUEST, "fields": ["Constructs.host"]}, "rev", ["a"])
        spec = {}
        build_workbook(records, components, run_count=1, revision="rev", brief=brief, checks=spec)
        rows = spec["sheets"]["Constructs"]
        self.assertEqual(rows["ids"], [["a", "0"], ["a", "1"]])
        self.assertEqual(rows["except"], {0: ["O"]})
        self.assertEqual(required_cells(spec), {("a", "Constructs"): ["O3"]})
        with self.assertRaises(InvalidBriefError):
            build_workbook(records, components[:1], run_count=1, revision="rev", brief=brief)


if __name__ == "__main__":
    unittest.main()
