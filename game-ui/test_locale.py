"""Check the bundled Québec French catalog without starting a server or opening a workflow."""

from __future__ import annotations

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
_DISPLAY = {"title", "aria-label", "aria-description", "placeholder", "alt", "label", "data-title"}


def _normalize(text: str) -> str:
    return " ".join(text.split())


class DisplayPhrases(HTMLParser):
    """Collect captions, including templates. Ignore program values and opted-out subtrees."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.stack: list[tuple[str, bool]] = []
        self.phrases: dict[str, int] = {}

    def _add(self, text: str) -> None:
        text = _normalize(text)
        # The language switch leaves standalone icons, numbers and symbols unchanged.
        if re.search("[a-zA-Z]", text):
            self.phrases.setdefault(text, self.getpos()[0])

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        fields = dict(attrs)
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
