"""Check the bundled Québec French catalog without starting a server or opening a workflow."""

from __future__ import annotations

import ast
import json
import re
import unicodedata
import unittest
from html.parser import HTMLParser

if __package__:
    from .serve import LANGUAGE_CATALOGS, UI
else:
    from serve import LANGUAGE_CATALOGS, UI

_FIELD = re.compile(r"\{([0-9]+)\}")
_BAD_ENCODING = re.compile(r"[\ufffd\ufeff\ud800-\udfff]|[\u00c2\u00c3][\u0080-\u00bf]|\u00e2\u20ac")
_VOID = set("area base br col embed hr img input link meta param source track wbr".split())
_IGNORE = {"script", "style", "noscript", "pre", "code", "kbd", "svg", "canvas"}
_DISPLAY = {"title", "aria-label", "aria-description", "aria-valuetext", "placeholder", "alt", "label", "data-title"}


def _normalize(text: str) -> str:
    return " ".join(text.split())


class DisplayPhrases(HTMLParser):
    """Collect captions, including templates. Ignore program values and opted-out subtrees."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.stack: list[tuple[str, bool]] = []
        self.phrases: dict[str, int] = {}
        self.ids: dict[str, list[int]] = {}

    def _add(self, text: str) -> None:
        text = _normalize(text)
        # The language switch leaves standalone icons, numbers and symbols unchanged.
        if re.search("[a-zA-Z]", text):
            self.phrases.setdefault(text, self.getpos()[0])

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        fields = dict(attrs)
        if identifier := fields.get("id"):
            self.ids.setdefault(identifier, []).append(self.getpos()[0])
        excluded = tag in _IGNORE or "contenteditable" in fields or fields.get("translate") == "no"
        if self.stack and self.stack[-1][1]:
            excluded = True
        if tag not in _VOID:
            self.stack.append((tag, excluded))
        if not excluded:
            for name, value in attrs:
                if name in _DISPLAY and value:
                    self._add(value)

    def handle_endtag(self, tag: str) -> None:
        if self.stack and self.stack[-1][0] == tag:
            self.stack.pop()

    def handle_data(self, data: str) -> None:
        if self.stack and not self.stack[-1][1]:
            self._add(data)


class LocaleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.phrases = {}
        cls.duplicates = []
        owners = {}
        for section in LANGUAGE_CATALOGS:
            path = UI / "locales" / f"{section}.fr-CA.json"
            # Keep pairs so duplicate properties in a single JSON object are
            # visible before the server's regular dict construction hides them.
            pairs = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=tuple)
            if not isinstance(pairs, tuple) or not pairs:
                raise AssertionError(f"{path.name} must contain a nonempty object")
            for source, translation in pairs:
                if source in owners:
                    cls.duplicates.append((source, owners[source], section))
                owners[source] = section
                cls.phrases[source] = translation

    def test_catalogs_are_registered_and_do_not_shadow_each_other(self) -> None:
        files = (UI / "locales").glob("*.fr-CA.json")
        self.assertCountEqual([p.name for p in files], [f"{name}.fr-CA.json" for name in LANGUAGE_CATALOGS])
        self.assertFalse(self.duplicates, self.duplicates)
        self.assertEqual(self.phrases["Home"], "Accueil")

    def test_translations_are_plain_utf8_text_with_normalized_lookup_keys(self) -> None:
        for source, translation in self.phrases.items():
            with self.subTest(source=source):
                self.assertIsInstance(translation, str)
                self.assertEqual(source, _normalize(source))
                for phrase in (source, translation):
                    self.assertTrue(phrase.strip())
                    self.assertEqual(phrase.strip(), phrase)
                    self.assertEqual(phrase, unicodedata.normalize("NFC", phrase))
                    self.assertNotRegex(phrase, _BAD_ENCODING)

    def test_screening_cards_include_all_static_labels_and_validation_text(self) -> None:
        # Inspect both versions of each card without probing for software or
        # loading a run. Installation can change the validation wording.
        from rfproteina.disease.screen_selection import METHODS, Choice, catalogue_methods, screen_assays

        for method in METHODS:
            with self.subTest(method=method.key):
                for caption in (method.label, method.workload, method.purpose):
                    self.assertIn(_normalize(caption), self.phrases)
                for installed in (False, True):
                    info = Choice(method, installed, False, False, "").performance
                    for field in ("basis", "interpretation", "significance", "summary"):
                        source = _normalize(info[field])
                        self.assertNotEqual(self.phrases[source], source)
                if method.key in catalogue_methods.BY_KEY:
                    entry = catalogue_methods.BY_KEY[method.key]
                    for caption in (entry.requirement, entry.missing_input):
                        if caption:
                            self.assertIn(_normalize(caption), self.phrases)
        for purpose in screen_assays.PURPOSE.values():
            self.assertIn(_normalize(purpose), self.phrases)

    def test_translated_result_categories_cover_each_screen_once(self) -> None:
        from rfproteina.disease.screen_selection import METHOD_IDS

        source = (UI / "workflow-pages.js").read_text(encoding="utf-8")
        categories = ast.literal_eval(source.split("const screenCategories = ", 1)[1].split(";", 1)[0])
        self.assertCountEqual([key for _, keys in categories for key in keys], METHOD_IDS)
        for title, _ in categories:
            self.assertIn(title, self.phrases)

    def test_screening_evidence_preserves_figures_and_signs(self) -> None:
        def figures(text: str, *, french: bool) -> list[str]:
            # A decimal comma is different from the grouping comma in English.
            # Keep decimal points in software versions and signs on measurements.
            separator = r"[\u00a0\u202f ]" if french else ","
            text = re.sub(rf"(?<=\d){separator}(?=\d{{3}}(?!\d))", "", text)
            if french:
                text = re.sub(r"(?<=\d),(?=\d)", ".", text)
            return re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)*|(?<=[a-zA-Z])\d+", text.replace("\u2212", "-"))

        path = UI / "locales" / "screening-evidence.fr-CA.json"
        for source, translation in json.loads(path.read_text(encoding="utf-8")).items():
            with self.subTest(source=source):
                self.assertCountEqual(figures(source, french=False), figures(translation, french=True))
                percent_count = source.count("%") + len(re.findall(r"(?<=\d) percent\b", source))
                self.assertEqual(percent_count, translation.count("%"))

    def test_fixed_local_service_errors_are_translated(self) -> None:
        # Only literals from the app belong in the catalog. Do not collect
        # exception details, request data or messages returned by providers.
        messages: dict[str, list[str]] = {}
        for name in (
            "serve",
            "workflow",
            "directories",
            "attached",
            "reports",
            "report_export",
            "wet_lab_handoff",
            "handoff_request",
            "handoff_workbook",
        ):
            source = (UI / f"{name}.py").read_text(encoding="utf-8")
            for node in ast.walk(ast.parse(source)):
                if isinstance(node, ast.Raise) and isinstance(node.exc, ast.Call):
                    for value in node.exc.args:
                        if isinstance(value, ast.Constant) and isinstance(value.value, str):
                            messages.setdefault(value.value, []).append(f"{name}.py:{value.lineno}")
                elif isinstance(node, ast.Dict):
                    for key, value in zip(node.keys, node.values, strict=True):
                        if (
                            isinstance(key, ast.Constant)
                            and key.value == "error"
                            and isinstance(value, ast.Constant)
                            and isinstance(value.value, str)
                        ):
                            messages.setdefault(value.value, []).append(f"{name}.py:{value.lineno}")
        self.assertIn("Invalid directory request.", messages)
        missing = messages.keys() - self.phrases.keys()
        self.assertFalse(missing, {text: messages[text] for text in sorted(missing)})

    def test_legacy_launcher_recovery_is_available_in_french(self) -> None:
        message = "Keep this session open. Use the Game UI desktop shortcut to open this tool in the updated version."
        self.assertIn(message, (UI / "game.js").read_text(encoding="utf-8"))
        self.assertIn("Gardez cette session ouverte", self.phrases[message])

    def test_action_names_agree_with_their_accessible_and_counted_labels(self) -> None:
        for caption, detail in (
            ("Remove benchmark", "Remove benchmark {0}"),
            ("Use matches for PDF", "Use matches for PDF · {0}"),
            ("Clear all", "Clear all {0}"),
        ):
            self.assertIn(self.phrases[caption], self.phrases[detail])
        for key, value in self.phrases.items():
            if "Check Use picked atoms" in key:
                self.assertIn(self.phrases["Use picked atoms for this structure"], value)

    def test_interpolation_preserves_fields_and_allows_reordering(self) -> None:
        for source, translation in self.phrases.items():
            with self.subTest(source=source):
                fields = _FIELD.findall(source)
                self.assertCountEqual(fields, _FIELD.findall(translation))
                self.assertCountEqual(fields, map(str, range(len(fields))))
                for phrase in (source, translation):
                    self.assertNotRegex(_FIELD.sub("", phrase), r"[{}]")
                if fields:
                    self.assertRegex(_FIELD.sub("", source), "[a-zA-Z]")
                    self.assertNotRegex(source, r"\}\{")

    def test_display_extraction_preserves_nonlinguistic_controls(self) -> None:
        parser = DisplayPhrases()
        parser.feed(
            '<div translate="no" title="Language"><span>Français</span><input placeholder="Name"></div>'
            '<button title="Find &amp; edit">   Choose\n a file  </button>'
            '<option value="wire-format">42</option><kbd>Enter</kbd><span>↗</span>'
        )
        parser.close()
        self.assertEqual(set(parser.phrases), {"Find & edit", "Choose a file"})

    def test_shell_captions_and_accessible_names_have_translations(self) -> None:
        parser = DisplayPhrases()
        parser.feed((UI / "index.html").read_text(encoding="utf-8"))
        parser.close()
        self.assertFalse(parser.stack)
        duplicates = {name: lines for name, lines in parser.ids.items() if len(lines) > 1}
        self.assertFalse(duplicates, f"Ambiguous control or label ids in index.html: {duplicates}")
        self.assertIn("Home", parser.phrases)
        missing = [f"index.html:{line} {text}" for text, line in parser.phrases.items() if text not in self.phrases]
        self.assertFalse(missing, "\n".join(missing))

    def test_home_directory_categories_and_action_labels_are_covered(self) -> None:
        script = (UI / "game.js").read_text(encoding="utf-8")
        for name in ("shortcuts", "searchTargets"):
            with self.subTest(directory=name):
                match = re.search(rf"const\s+{name}\s*=\s*\[(.*?)\n\s*\];", script, re.DOTALL)
                self.assertIsNotNone(match)
                rows = json.loads("[" + match[1].rstrip().removesuffix(",") + "]")
                self.assertTrue(rows)
                # Only the first two columns are captions. The remaining
                # entries include element IDs, search hints and icon names.
                labels = {term for row in rows for term in row[:2]}
                self.assertFalse(labels - self.phrases.keys(), labels - self.phrases.keys())
