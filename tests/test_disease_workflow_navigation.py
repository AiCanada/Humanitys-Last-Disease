"""Navigation contracts for the real workflow templates, using empty forms only."""

from __future__ import annotations

import os
import unittest
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from rfproteina.disease import ui
from rfproteina.disease.generation_report_controls import BENCHMARK_FIELDS, ReportForm


class _Page(HTMLParser):
    """Count markup controls without matching examples inside scripts or spare template rows."""

    def __init__(self, html: str, *, include_templates: bool = False) -> None:
        super().__init__()
        self.tags: list[tuple[str, dict[str, str]]] = []
        self.choices: dict[str, list[str]] = {}
        self._select = ""
        self._skip_templates = not include_templates
        self._depth = 0
        self.feed(html)
        self.close()
        self.ids = {a["id"]: a for _, a in self.tags if "id" in a}
        self.classes = {item for _, a in self.tags for item in a.get("class", "").split()}
        self.controls = [a for tag, a in self.tags if tag in {"button", "input", "select", "textarea"}]
        self.names = Counter(a["name"] for a in self.controls if "name" in a)
        self.submits = [a for a in self.controls if a.get("type") == "submit"]

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag == "template" and self._skip_templates:
            self._depth += 1
        if self._depth:
            return
        attributes = {key: value or "" for key, value in attrs}
        self.tags.append((tag, attributes))
        if tag == "select":
            self._select = attributes.get("name", "")
        elif tag == "option" and self._select:
            self.choices.setdefault(self._select, []).append(attributes.get("value", ""))

    def handle_endtag(self, tag: str) -> None:
        if tag == "template" and self._skip_templates:
            self._depth -= 1
        if tag == "select":
            self._select = ""


class WorkflowNavigationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        index = Path(__file__).resolve().parents[1] / "game-ui" / "index.html"
        cls.game = _Page(index.read_text(encoding="utf-8"), include_templates=True)
        cls.workflow = index.with_name("workflow.js").read_text(encoding="utf-8")
        cls.pages = index.with_name("workflow-pages.js").read_text(encoding="utf-8")

    def setUp(self) -> None:
        self.enterContext(patch.dict(os.environ, {}, clear=True))
        self.enterContext(patch.object(ui, "load_model_choices", return_value={}))
        self.enterContext(patch.object(ui, "list_output_entries", return_value=()))
        directory = self.enterContext(TemporaryDirectory())
        self.report = ReportForm(enabled=True, rows=(("",) * len(BENCHMARK_FIELDS),))
        self.form = ui.OptionForm(out_dir=directory, generation_report=self.report)

    def test_setup_keeps_each_shared_field_and_routes_moved_controls_to_editors(self) -> None:
        old = _Page(ui.render_options(self.form, include_saved_results=False))
        new = _Page(ui.render_options(self.form, embedded=True))
        # Search and provider editors have their own forms outside the iframe.
        outside = {"__action", "machine_search", "generation_archive", "out_file_search", *ui._PROVIDER_FORM_FIELDS}
        self.assertEqual(new.names, Counter({name: n for name, n in old.names.items() if name not in outside}))
        self.assertEqual(
            {a["value"] for a in old.submits if a.get("name") == "__action"},
            {"search", "browse-machine", "search-files", ui.LONGEVITY_SEARCH_ACTION},
        )
        for name in (
            "machine-search-button",
            "machine-browse",
            "search-output",
            "longevity-start",
            "generation-archive",
            "directory-history",
            "key-model",
            "key-value",
        ):
            self.assertIn(name, self.game.ids)
        for field in new.controls:
            if field.get("type") == "hidden" and field["name"] != "report_editor":
                self.assertEqual(self.game.names[field["name"]], 1, field["name"])
        for name in ("where", "local_workers", "remote_workers", "binder_kind"):
            self.assertEqual(old.choices[name], self.game.choices[name], name)
        self.assertNotIn("tab-model", self.game.ids)
        self.assertEqual(self.game.ids["tab-power"]["aria-label"], "Power-Ups / Models")
        self.assertEqual(self.game.ids["tab-power"]["aria-controls"], "power")
        self.assertEqual(self.game.ids["power"]["aria-labelledby"], "tab-power")
        self.assertEqual(self.game.ids["workflow-model"]["data-jump"], "binder-kind")
        self.assertEqual(self.game.ids["workflow-power"]["data-jump"], "provider-title")
        self.assertEqual(self.game.ids["edits-model"]["data-open"], "power")
        self.assertEqual(self.game.ids["target-hotspots"]["form"], "binder-form")
        self.assertEqual(self.game.ids["key-value"]["type"], "password")
        self.assertFalse(any(a.get("type") == "password" for a in new.controls))

    def test_setup_errors_and_retry_have_non_submitting_links_to_their_tabs(self) -> None:
        self.form.longevity_search = True
        message = '<button type="submit" name="unexpected">Retry</button>'
        page = _Page(
            ui.render_options(
                self.form,
                embedded=True,
                notice=message,
                binder_error=message,
                hotspot_error=message,
                report_error=message,
            )
        )
        self.assertNotIn("unexpected", page.names)
        for key in ("binder", "hotspot", "report"):
            alerts = [a for _, a in page.tags if f"data-{key}-error" in a]
            self.assertEqual([a.get("role") for a in alerts], ["alert"])
            self.assertNotIn("hidden", alerts[0])
        for name, tab in (
            ("model", "power"),
            ("edits", "edits"),
            ("power", "power"),
            ("pdf", "pdf"),
            ("directories", "structures"),
            ("longevity", "longevity"),
        ):
            links = [a for a in page.controls if f"data-open-{name}" in a]
            self.assertEqual([a.get("type") for a in links], ["button"], name)
            if name == "longevity":
                # The embedded setup control switches the live session directly.
                self.assertNotIn("workflow-longevity", self.game.ids)
                self.assertIn('shortcut = form?.querySelector("[data-open-longevity]")', self.workflow)
                self.assertIn('shortcut.onclick = () => switchSetup("longevity")', self.workflow)
                self.assertEqual(self.game.ids["longevity-open"]["type"], "button")
            else:
                self.assertEqual(self.game.ids["workflow-" + name]["data-open"], tab)
            self.assertEqual(self.game.ids["tab-" + tab]["aria-controls"], tab)
            self.assertEqual(self.game.ids[tab]["aria-labelledby"], "tab-" + tab)
        retry = next(a for a in page.controls if "data-longevity-retry" in a)
        self.assertEqual(retry["data-longevity-action"], ui.LONGEVITY_SEARCH_ACTION)

    def test_choose_review_and_compare_keep_their_distinct_actions_and_filters(self) -> None:
        transcript = 'Long line </textarea><button name="unexpected">Continue</button>\n' * 200
        for reviewing in (None, set()):
            with self.subTest(reviewing=reviewing is not None):
                old = _Page(ui.render_structures([], reviewing=reviewing, transcript=transcript))
                new = _Page(ui.render_structures([], reviewing=reviewing, transcript=transcript, embedded=True))
                self.assertEqual(new.controls, old.controls)
                self.assertEqual(new.choices, old.choices)
                self.assertNotIn("unexpected", new.names)
                self.assertTrue({"structure-view", "structure-rows", "campaign"} <= new.classes)
                self.assertEqual("llm-ask" in new.classes, reviewing is None)
                actions = {a["value"] for a in new.submits if a.get("name") == "next"}
                self.assertEqual(actions, {"ask", "missing", "rank"} if reviewing is None else set())
        compare = _Page(ui.render_option_comparison({}))
        self.assertTrue({"sort", "rank_model", "experimental", "predicted"} <= compare.names.keys())
        self.assertNotIn("pick", compare.names)
        self.assertEqual(sum(tag == "h2" for tag, _ in compare.tags), 3)
        self.assertIn("all_targets", _Page(ui.render_targets([])).names)

    def test_review_replaces_radio_group_with_one_value_and_the_same_choices(self) -> None:
        old = _Page(ui.render_inference(0, generation_report=self.report))
        new = _Page(ui.render_inference(0, generation_report=self.report, embedded=True))
        radios = [a for a in old.controls if a.get("name") == "generate_with"]
        self.assertEqual([a["value"] for a in radios], self.game.choices["generate_with"])
        selected = [a["value"] for a in radios if "checked" in a]
        posted = [a["value"] for a in new.controls if a.get("name") == "generate_with" and a.get("type") == "hidden"]
        self.assertEqual(posted, selected)
        self.assertEqual(new.names, {**old.names, "generate_with": 1})

    def test_empty_recommendation_sections_stay_reachable_without_enabling_actions(self) -> None:
        panels = (
            ("screening", "data-screening-methods", ui._scientific_screen_panel([], None, [])),
            ("refolding", "data-validation-checks", ui._validation_panel([], None, {}, [], "all", [], None)),
        )
        for tab, marker, html in panels:
            with self.subTest(tab=tab):
                page = _Page(html)
                sections = [a for tag, a in page.tags if tag == "section" and marker in a]
                self.assertEqual(len(sections), 1)
                self.assertNotIn("hidden", sections[0])
                # Both direct shortcuts now address sections of the same live Results host.
                self.assertEqual(self.game.ids["tab-results"]["aria-controls"], "results")
                self.assertEqual(self.game.ids["results"]["aria-labelledby"], "tab-results")
                self.assertIn("workflow-host", self.game.ids["results-workflow"]["class"].split())
                self.assertNotIn("tab-" + tab, self.game.ids)
                title, anchor = {
                    "screening": ("Screening recommendations", "workflow-screening"),
                    "refolding": ("Validation recommendations", "workflow-validation"),
                }[tab]
                self.assertIn(f'["[{marker}]", "{title}", "{anchor}"]', self.pages)
                self.assertIn('["results", "Results · 08", [resultTools, ...recommendations.map', self.pages)
                self.assertIn('destinations.append(button(label, () => navigate(id, anchor), "action"))', self.pages)
                buttons = [a for a in page.controls if "data-validation-select" in a]
                self.assertEqual({a["data-validation-select"] for a in buttons}, {"all", "recommended", "none"})
                self.assertTrue(all(a["type"] == "button" and "disabled" in a for a in buttons))
                self.assertTrue(page.submits)
                for action in page.submits:
                    self.assertEqual("disabled" in action, "data-validation-refresh" not in action)

    def test_results_and_navigation_keep_one_primary_action_last(self) -> None:
        results = ui._page(ui.PANEL_TITLE, ui._results_tools(""), "Close")
        for html in (
            ui.render_options(self.form, embedded=True),
            ui.render_disease_choice([]),
            ui.render_targets([]),
            ui.render_structures([], embedded=True),
            ui.render_option_comparison({}),
            ui.render_inference(0, embedded=True, generation_report=self.report),
            results,
        ):
            page = _Page(ui.with_nav(html, back=True, forward=True))
            forms = [a for tag, a in page.tags if tag == "form"]
            self.assertEqual([a["class"] for a in forms], ["landing"])
            self.assertEqual(forms[0]["method"], "post")
            self.assertEqual(forms[0]["enctype"], "multipart/form-data")
            self.assertEqual(forms[0]["action"], "/")
            self.assertEqual([a for a in page.submits if "name" not in a], [page.submits[-1]])
            nav = [a for a in page.submits if a.get("name") == "__nav"]
            self.assertEqual([a["value"] for a in nav], ["back", "forward", "start", "fresh"])
            self.assertTrue(all("formnovalidate" in a for a in nav))
        tools = _Page(results)
        for value in ("binder", "combined", "human", "dynamics"):
            self.assertIn("results-tab-" + value, tools.ids)
            self.assertIn("results-panel-" + value, tools.classes)
        self.assertNotIn("dynamic-human", self.game.ids)
        self.assertNotIn("results-human", self.game.ids)
        self.assertNotIn("dynamic-playback", self.game.ids)
        self.assertNotIn("dynamic-rbase", self.game.ids)
        for name in (
            "dynamic-title",
            "dynamic-live",
            "frame-play",
            "movie-explorer",
            "movie-start",
            "workflow-recover",
            "workflow-jump",
        ):
            self.assertIn(name, self.game.ids)
        for name in ("movie-files", "movie-add-files", "movie-source-folder"):
            self.assertEqual(self.game.ids[name]["type"], "file")
            self.assertIn("multiple", self.game.ids[name])
        self.assertIn("webkitdirectory", self.game.ids["movie-source-folder"])


if __name__ == "__main__":
    unittest.main()
