"""The game UI can show the disease panel without opening a second window."""

from __future__ import annotations

import os
import re
import unittest
from html import escape, unescape
from http.client import HTTPConnection
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from rfproteina.disease import cli, key_store, ui
from rfproteina.disease.generation_report_controls import ReportForm
from rfproteina.disease.key_store import KeySlot
from rfproteina.disease.longevity import LONGEVITY_SEARCH_ACTION, LONGEVITY_SEARCH_LABEL, LONGEVITY_TARGETS


class PanelEmbedTest(unittest.TestCase):
    def setUp(self) -> None:
        directory = self.enterContext(TemporaryDirectory())
        self.enterContext(patch.dict(os.environ, {"RFD4_KEY_DIR": directory, "RFD4_SSH_DIR": directory}, clear=True))

    def test_only_embedded_progress_marks_the_session_for_cell_discovery(self) -> None:
        standalone = ui.BrowserSession()
        embedded = ui.BrowserSession(embedded=True)
        with patch.object(ui.BrowserSession, "_auto_import"):
            for active in (False, True):
                if active:
                    for session in (standalone, embedded):
                        session.note_progress(1, 2, "Page", "Loading")
                original = standalone.progress()
                self.assertNotIn("embedded", original)
                self.assertEqual(embedded.progress(), {**original, "embedded": True})

    def test_embed_flag_stays_out_of_the_parser_and_skips_a_new_window(self) -> None:
        seen: list[tuple[list[str], object]] = []
        pages: list[str] = []

        def fake_run(argv: list[str], **kwargs: object) -> int:
            panel = kwargs["panel"]
            assert isinstance(panel, ui.OptionPanel)
            seen.append((list(argv), panel._opener))
            pages.append(panel._new_session().page_for_get())
            return 0

        with (
            patch("rfproteina.disease.cli.start_log", return_value=None),
            patch("rfproteina.disease.cli.stop_log"),
            patch("rfproteina.disease.cli._run", side_effect=fake_run),
        ):
            self.assertEqual(cli.main(["--ui", "--panel-embed"]), 0)
            self.assertEqual(cli.main(["--ui"]), 0)

        self.assertEqual(seen[0], (["--ui"], cli._keep_panel_in_place))
        self.assertEqual(seen[1][0], ["--ui"])
        self.assertIsNone(seen[1][1])
        embedded, standalone = pages
        self.assertIn('data-machine-settings="setup"', embedded)
        self.assertNotIn('class="panel-machines"', embedded)
        self.assertIn('class="panel-machines"', standalone)
        self.assertNotIn("data-machine-settings", standalone)
        self.assertIn('data-binder-settings="setup"', embedded)
        self.assertNotIn('class="panel-binder"', embedded)
        self.assertIn('class="panel-binder"', standalone)
        self.assertNotIn("data-binder-settings", standalone)
        self.assertIn('data-open-power>Manage API keys in Power-Ups / Models</button>', embedded)
        self.assertNotIn("data-open-power", standalone)
        self.assertIn('type="password" name="grok_key"', standalone)
        self.assertIn("function placeAdd(rows)", standalone)
        self.assertIn("<section data-structure-directories>", embedded)
        self.assertIn('class="panel-structures"', standalone)
        self.assertIn('name="out_file_search"', standalone)
        self.assertNotIn("data-open-directories", standalone)
        self.assertIn(f'value="{LONGEVITY_SEARCH_ACTION}" formnovalidate>{LONGEVITY_SEARCH_LABEL}</button>', standalone)
        self.assertNotIn("data-open-longevity", standalone)
        self.assertNotIn(LONGEVITY_SEARCH_LABEL, embedded)
        self.assertNotIn('name="__action"', embedded)
        self.assertIn('<div class="row" data-disease-only>', embedded)
        self.assertIn('<p class="hint" data-disease-only>', embedded)
        self.assertIn('<button type="button" class="nav" data-open-longevity', embedded)
        self.assertIn(f'data-longevity-action="{LONGEVITY_SEARCH_ACTION}">Open in Longevity</button>', embedded)
        self.assertNotIn("data-longevity-retry", embedded)
        for page in (standalone, ui.render_inference(1)):
            self.assertNotIn("data-open-pdf", page)
            self.assertIn('type="checkbox" name="generation_pdf"', page)
            self.assertIn(".report-editor .benchmark", page)
            self.assertIn("benchmarkList.appendChild", page)

    def test_model_tab_carries_escaped_setup_fields_without_duplicate_editors(self) -> None:
        form = ui.OptionForm(binder_kind="protein", modified_ckpt='Draft "A" & B', hotspots="Draft <value>")
        page = ui.render_options(form, embedded=True, binder_error='Check <value> & try again')
        section = page.split('<section data-binder-settings="setup">', 1)[1].split("</section>", 1)[0]
        self.assertIn('data-open-model>Edit in Power-Ups / Models</button>', section)
        self.assertIn("data-binder-error>Check &lt;value&gt; &amp; try again", section)
        self.assertNotIn('name="generate_with"', section)
        for name in ("binder_kind", "modified_ckpt", "hotspots"):
            self.assertEqual(page.count(f'name="{name}"'), 1)
            self.assertIn(f'type="hidden" name="{name}" value="{escape(getattr(form, name))}"', section)
        index = Path(__file__).resolve().parents[1] / "game-ui" / "index.html"
        choices = index.read_text(encoding="utf-8").split('<select id="binder-kind"', 1)[1].split("</select>", 1)[0]
        self.assertEqual(tuple(re.findall(r'<option value="([^"]+)"', choices)), ui.BINDER_KINDS)

    def test_manual_edits_owns_one_setup_field_and_its_errors(self) -> None:
        source = (Path(__file__).resolve().parents[1] / "game-ui" / "index.html").read_text(encoding="utf-8")
        self.assertEqual(source.count('id="target-hotspots"'), 1)
        edits = source.split('<section class="panel-content" id="edits"', 1)[1].split('id="edit-highlights"', 1)[0]
        self.assertIn('id="target-hotspots" name="hotspots" form="binder-form"', edits)
        with self.assertRaises(ui._HotspotFieldError):
            ui.form_from_fields({"hotspots": ["invalid <text>"]})
        page = ui.render_options(ui.OptionForm(), embedded=True, hotspot_error='Check <field> & retry')
        self.assertIn("data-open-edits>Hotspots in Manual Edits", page)
        self.assertIn('role="alert" data-hotspot-error>Check &lt;field&gt; &amp; retry', page)
        self.assertNotIn("data-binder-error", page)

    def test_embedded_review_keeps_required_counts_outside_the_manual_edits_panel(self) -> None:
        cards = [ui.Card(str(index), "Example", "X") for index in range(2)]
        page = ui.render_inference(2, embedded=True, hotspot_cards=cards, hotspots='Draft "A" & B')
        main, preview = page.split("<section data-hotspot-preview=", 1)
        self.assertIn('data-manual-entry="Draft &quot;A&quot; &amp; B"', main)
        self.assertIn("data-open-edits>Hotspots in Manual Edits", main)
        self.assertEqual(main.count('data-generation-count inputmode='), 2)
        self.assertEqual(main.count('name="generations_per_structure"'), 1)
        self.assertNotIn('data-generation-count inputmode=', preview)
        self.assertEqual(preview.count('<article class="hotspot-card"'), 2)
        standalone = ui.render_inference(2, hotspot_cards=cards)
        self.assertNotIn("data-open-edits", standalone)
        standalone_preview = standalone.split("<section data-hotspot-preview=", 1)[1]
        self.assertEqual(standalone_preview.count("data-generation-count inputmode="), 2)

    def test_model_tab_review_exposes_only_the_existing_checkpoint_choice(self) -> None:
        for path, available, selected in (("", "false", "original"), ("sample.ckpt", "true", "modified")):
            with self.subTest(available=available):
                page = ui.render_inference(1, modified=path, embedded=True)
                self.assertIn(f'data-binder-settings="review" data-modified-available="{available}"', page)
                self.assertIn('data-open-model>Review in Power-Ups / Models</button>', page)
                self.assertEqual(page.count('name="generate_with"'), 1)
                self.assertIn(f'type="hidden" name="generate_with" value="{selected}"', page)
                for name in ("binder_kind", "modified_ckpt", "hotspots"):
                    self.assertNotIn(f'name="{name}"', page)
                standalone = ui.render_inference(1, modified=path)
                self.assertEqual(standalone.count('type="radio" name="generate_with"'), 2)
                self.assertNotIn("data-open-model", standalone)

    def test_embedded_pdf_fields_round_trip_raw_drafts_without_the_standalone_editor(self) -> None:
        targets = "A | 1 | 2\r\nB | 2 | 8"
        rows = (
            ('A & "B" <test>', "First method", "3", "10", "Source", targets),
            ("Second", "", "bad", "0", "Unfinished", ""),
        )
        self.assertEqual(ReportForm(True, rows).row_dicts()[0], {
            "name": rows[0][0], "method": "First method", "passed": "3", "total": "10",
            "source": "Source", "targets": targets,
        })
        for draft in (ReportForm(True, rows), ReportForm(False, rows), ReportForm(True)):
            for page in (
                ui.render_options(ui.OptionForm(generation_report=draft), embedded=True),
                ui.render_inference(1, generation_report=draft, embedded=True),
            ):
                self.assertEqual(page.count("<section data-report-settings>"), 1)
                self.assertIn('<button type="button" class="nav" data-open-pdf>Edit in PDF</button>', page)
                self.assertIn('<p class="hint" data-report-summary>', page)
                self.assertNotIn("data-report-error", page)
                self.assertNotIn("<test>", page)
                self.assertNotIn("report-editor", page)
                self.assertNotIn("data-add-benchmark", page)
                self.assertNotIn("benchmarkList.appendChild", page)
                block = page.split("<div data-report-fields>", 1)[1].split("</div>", 1)[0]
                fields: dict[str, list[str]] = {}
                for name, value in re.findall(r'<input type="hidden" name="(\w+)" value="([^"]*)">', block):
                    fields.setdefault(name, []).append(unescape(value))
                self.assertEqual(fields["report_editor"], ["yes"])
                self.assertEqual(fields.get("generation_pdf", []), ["yes"] if draft.enabled else [])
                self.assertEqual(block.count("<input "), 1 + draft.enabled + 6 * len(draft.rows))
                self.assertEqual(ReportForm.initial().posted(fields), draft)

    def test_embedded_pdf_validation_keeps_the_draft_and_labels_only_report_errors(self) -> None:
        pages: list[str] = []
        fields = {
            "report_editor": ["yes"], "generation_pdf": ["yes"],
            "benchmark_name": ["Comparison"], "benchmark_method": ["Method"], "benchmark_source": ["Source"],
            "benchmark_passed": ["3"], "benchmark_total": ["10"], "benchmark_targets": ["A | 1 | 2\nB | 2 | 8"],
        }

        def exchange(page: str) -> dict[str, list[str]]:
            pages.append(page)
            if len(pages) in (1, 4):
                return {**fields, "benchmark_passed": ["invalid"], "accept": ["yes"]}
            if len(pages) == 2:
                return {**fields, "binder_kind": ["invalid"]}
            return {**fields, "disease": ["Example"], "accept": ["yes"]}

        panel = ui.OptionPanel(exchange, embedded=True)
        parser = cli.build_parser()
        args = parser.parse_args(panel.collect(["--ui"], parser))
        self.assertTrue(args.generation_pdf)
        panel.generation_report = ReportForm.initial(args.generation_pdf, args.report_benchmarks)
        self.assertTrue(panel.confirm_inference(1)[0])
        self.assertEqual(panel.generation_report, ReportForm.initial().posted(fields))
        self.assertEqual(len(pages), 5)
        for page in (pages[1], pages[4]):
            self.assertIn('role="alert" data-report-error>', page)
            self.assertEqual(page.count("Use whole numbers"), 1)
            self.assertIn('name="benchmark_passed" value="invalid"', page)
            self.assertIn('name="benchmark_targets" value="A | 1 | 2\nB | 2 | 8"', page)
        self.assertIn("Unknown binder kind", pages[2])
        self.assertIn("data-binder-error", pages[2])
        self.assertNotIn("data-report-error", pages[2])

    def test_embedded_longevity_retries_preserve_existing_uploads_and_the_ordinary_continue_button(self) -> None:
        for upload, mode in ((None, "yes"), ("sample.pdb", "with_uploads")):
            form = ui.OptionForm(longevity_search=True, target_structure=upload)
            page = ui.render_options(form, embedded=True)
            self.assertIn(f'data-longevity-action="{LONGEVITY_SEARCH_ACTION}" data-longevity-retry', page)
            self.assertIn(f'type="hidden" name="longevity_search" value="{mode}"', page)
            self.assertNotIn('name="disease" value="" required', page)
            self.assertNotIn('name="__action"', page)
            self.assertTrue(page[page.rindex('<button type="submit"'):].startswith('<button type="submit">Continue'))
            if upload:
                self.assertIn(f'type="hidden" name="target_structure" value="{upload}"', page)

    def test_only_embedded_structure_pages_package_matching_longevity_references_for_the_tab(self) -> None:
        target = LONGEVITY_TARGETS[0]
        matches = {target.accession: target}
        evidence = ui._longevity_studies_html(matches)
        self.assertIn("data-longevity-question", evidence)
        self.assertIn('id="longevity-papers"', evidence)
        pages: list[str] = []
        panel = ui.OptionPanel(lambda page: pages.append(page) or {}, embedded=True)
        panel.choose_structures([], longevity_targets=matches)
        panel.choose_structures([], longevity_targets=matches, reviewing=set())
        for page in pages:
            self.assertEqual(page.count(evidence), 1)
            self.assertIn(f"<template data-longevity-evidence>{evidence}</template>", page)
        self.assertNotIn("data-longevity-evidence", ui.render_structures([], embedded=True))
        standalone = ui.render_structures([], longevity_targets=matches)
        self.assertIn(evidence, standalone)
        self.assertNotIn("data-longevity-evidence", standalone)

    def test_embedded_directory_summary_skips_browsing_and_retains_structure_options(self) -> None:
        output = key_store.key_directory() / "Example & output"
        form = ui.OptionForm(out_dir=str(output), structures_json="records.json", take_all=True, pick="1,3")
        with (
            patch.object(ui, "_screen_readout") as history,
            patch.object(ui, "_output_file_browser") as browser,
            patch.object(ui, "generation_archive_root") as archive,
        ):
            page = ui.render_options(form, embedded=True, out_file_search="example", include_saved_results=True)
            history.assert_not_called()
            browser.assert_not_called()
            archive.assert_not_called()
        self.assertFalse(output.exists())
        self.assertNotIn('<div class="grid">', page)
        self.assertEqual(page.count('<div class="stack">'), 1)
        self.assertNotIn('class="panel-structures"', page)
        self.assertNotIn('name="out_file_search"', page)
        self.assertNotIn('name="generation_archive"', page)
        section = page.split("<section data-structure-directories>", 1)[1].split("</section>", 1)[0]
        self.assertIn('<button type="button" class="nav" data-open-directories>Edit in Structures</button>', section)
        self.assertIn('<p class="hint" data-directory-summary>', section)
        self.assertEqual(section.count("<input "), 2)
        shown = escape(ui.display_directory(str(output)))
        for name in ("out_dir", "download_dir"):
            self.assertIn(f'<input type="hidden" name="{name}" value="{shown}">', section)
            self.assertEqual(page.count(f'name="{name}"'), 1)
        for name, value in (("structures_json", "records.json"), ("take_all", "yes"), ("pick", "1,3")):
            self.assertIn(f'<input type="hidden" name="{name}" value="{value}">', page)

    def test_embedded_directory_edits_survive_a_setup_retry_and_reach_the_parser(self) -> None:
        root = key_store.key_directory()
        output, downloads = root / "my outputs", root / "downloads"
        fields = {
            "out_dir": [ui.display_directory(str(output))],
            "download_dir": [ui.display_directory(str(downloads))],
        }
        pages: list[str] = []

        def exchange(page: str) -> dict[str, list[str]]:
            pages.append(page)
            return fields if len(pages) == 1 else {**fields, "disease": ["Example"]}

        parser = cli.build_parser()
        panel = ui.OptionPanel(exchange, embedded=True)
        args = parser.parse_args(panel.collect(["--ui"], parser))
        self.assertEqual(len(pages), 2)
        for name, values in fields.items():
            self.assertIn(f'<input type="hidden" name="{name}" value="{escape(values[0])}">', pages[1])
        self.assertEqual(Path(args.out_dir).resolve(), output.resolve())
        self.assertEqual(Path(args.download_dir).resolve(), downloads.resolve())
        self.assertFalse(output.exists())
        self.assertFalse(downloads.exists())

    def test_embedded_setup_reads_power_ups_without_posting_or_replaying_credentials(self) -> None:
        first, second = (name for name, _ in ui.model_choices("grok")[:2])
        os.environ["RFD4_GROK_MODEL"] = first
        initial = KeySlot("temporary-original", first)
        added = KeySlot("temporary-addition", second)
        key_store.save_key_slots({"grok": [initial]})

        def exchange(page: str) -> dict[str, list[str]]:
            self.assertNotIn(initial.secret, page)
            self.assertNotIn("panel-api", page)
            self.assertNotIn("function placeAdd(rows)", page)
            self.assertNotIn('type="password"', page)
            for provider, _ in ui.PROVIDER_LABELS:
                for suffix in ("key", "slot", "listed", "model"):
                    self.assertNotIn(f'name="{provider}_{suffix}"', page)
            # Edits made in Power-Ups while the form is open must win over a stale form.
            key_store.save_key_slots({"grok": [initial, added]})
            key_store.save_model_choices({"grok": second})
            return {
                "disease": ["Example"], "grok_key": ["stale-form-value"], "grok_model": [first],
                "grok_slot": ["0"], "grok_listed": ["yes"],
            }

        panel = ui.OptionPanel(exchange, embedded=True)
        with patch.object(ui, "save_key_slots") as write_keys, patch.object(ui, "save_model_choices") as write_models:
            argv = panel.collect(["--ui"], cli.build_parser())
            self.assertEqual(panel.key_slots(), {"grok": (initial, added)})
            self.assertEqual(panel.models()["grok"], second)
            self.assertNotIn(initial.secret, str(argv))
            self.assertNotIn(added.secret, str(argv))
            self.assertEqual(panel._answers, [{"disease": ["Example"]}])
            edited = KeySlot("temporary-edit", second)
            key_store.save_key_slots({"grok": [edited]})
            key_store.save_model_choices({"grok": first})
            panel.rewind(1)
            panel.collect(["--ui"], cli.build_parser())
            self.assertEqual(panel.api_keys(), {"grok": edited.secret})
            self.assertEqual(panel.key_slots(), {"grok": (edited,)})
            self.assertEqual(panel.models()["grok"], first)
            write_keys.assert_not_called()
            write_models.assert_not_called()

    def test_embedded_return_to_start_never_overwrites_settings_and_failed_reload_clears_slots(self) -> None:
        slot = KeySlot("temporary-saved", "")
        key_store.save_key_slots({"grok": [slot]})
        panel = ui.OptionPanel(lambda _: {"__nav": ["start"], "grok_listed": ["yes"]}, embedded=True)
        with self.assertRaises(ui.ReturnToStartError):
            panel.collect(["--ui"], cli.build_parser())
        self.assertEqual(key_store.load_key_slots(), {"grok": (slot,)})
        panel.prepare_saved_start()
        with (
            patch.object(ui, "load_key_slots", side_effect=ValueError("unreadable")),
            self.assertRaises(ui.ReturnToStartError),
        ):
            panel.collect(["--ui"], cli.build_parser())
        self.assertEqual(panel.key_slots(), {})
        self.assertEqual(panel.api_keys(), {})

    def test_embedded_model_selection_refreshes_while_the_page_is_open(self) -> None:
        def exchange(page: str) -> dict[str, list[str]]:
            self.assertIn('name="model" value="grok|', page)
            self.assertNotIn('name="model" value="openai|', page)
            key_store.save_key_slots({"openai": [KeySlot("temporary-new-provider", "")]})
            return {"next": ["ask"], "all_models": ["yes"]}

        panel = ui.OptionPanel(exchange, embedded=True)
        key_store.save_key_slots({"grok": [KeySlot("temporary-old-provider", "")]})
        _, _, _, providers = panel.choose_structures([])
        self.assertEqual(providers, [])
        self.assertEqual(panel.api_keys(), {"openai": "temporary-new-provider"})
        self.assertEqual(panel.key_slots(), key_store.load_key_slots())

    def test_embedded_session_does_not_use_the_system_browser(self) -> None:
        panel = ui.OptionPanel(opener=cli._keep_panel_in_place, embedded=True)
        session = panel._new_session()
        self.assertIs(session._opener, cli._keep_panel_in_place)
        self.assertIsNot(session._opener, ui._open_browser)

    def test_reopened_step_rejects_stale_forms_without_confirming_a_restart(self) -> None:
        session = ui.BrowserSession(cli._keep_panel_in_place, embedded=True)
        self.addCleanup(session.close)
        self.addCleanup(session.mark_sent)
        page = ui._page("Example", "<section></section>", "Continue")
        with patch.object(session._posted, "wait", return_value=True):
            session.exchange(page, step=3)
            first = session.page()
            session.exchange(page, step=3)
            current = session.page()
        session.remember(first)
        self.assertEqual(session.page_for_get(), current)
        pattern = r'name="__workflow_revision" value="([0-9]+)"'
        old, = re.findall(pattern, first)
        new, = re.findall(pattern, current)
        self.assertNotEqual(old, new)
        assert session._server is not None
        connection = HTTPConnection(*session._server.server_address, timeout=3)
        self.addCleanup(connection.close)
        connection.request("POST", "/", f"__workflow_revision={old}&__nav=fresh")
        response = connection.getresponse()
        self.assertEqual(response.status, 409)
        self.assertIn(b"data-workflow-conflict", response.read())
        self.assertFalse(session._posted.is_set())
        with patch.object(session._next_ready, "wait", return_value=True):
            for values in ([], [old], [new, new]):
                with self.assertRaises(ui._StaleConfirmationError):
                    session.submit({"__workflow_revision": values} if values else {})
            with (
                patch.object(session, "_inflight", True),
                patch.object(session._result, "wait", return_value=True),
                self.assertRaises(ui._StaleConfirmationError),
            ):
                session.submit({"__workflow_revision": [new], "__nav": ["fresh"]})
            session.submit({"__workflow_revision": [new], "example": ["draft"]})
        self.assertEqual(session._fields, {"example": ["draft"]})

    def test_standalone_page_keeps_its_original_submission_contract(self) -> None:
        session = ui.BrowserSession(cli._keep_panel_in_place)
        page = ui._page("Example", "", "Continue")
        session._opened = True
        with patch.object(session, "_ensure"), patch.object(session._posted, "wait", return_value=True):
            session.exchange(page)
        self.assertEqual(session.page(), page)
        with patch.object(session._next_ready, "wait", return_value=True):
            session.submit({"example": ["draft"]})
        self.assertEqual(session._fields, {"example": ["draft"]})

    def test_embedded_setup_and_review_only_carry_the_editable_machine_settings(self) -> None:
        pages: list[str] = []

        def exchange(page: str) -> dict[str, list[str]]:
            pages.append(page)
            if len(pages) == 1:
                return {
                    "disease": ["Example"], "where": ["local-and-remote"], "hosts": ["box, box"],
                    "remote_dir": ["my runs"], "local_workers": ["2"],
                    "remote_workers": ["custom"], "remote_workers_custom": ["3"],
                }
            return {"local_workers": ["custom"], "local_workers_custom": ["7"], "remote_workers": ["every"]}

        parser = cli.build_parser()
        panel = ui.OptionPanel(exchange, embedded=True)
        with patch.object(ui, "discover_remote_machines") as discover:
            argv = panel.collect(["--ui", "--hosts", "local,desk", "--remote-dir", 'runs "A"'], parser)
            discover.assert_not_called()
        args = parser.parse_args(argv)
        self.assertEqual((args.hosts, args.remote_dir), ("local,box,box", "my runs"))
        self.assertEqual((args.local_workers, args.remote_workers), (2, 3))
        result = panel.confirm_inference(
            1, hosts=args.hosts, local_workers=args.local_workers, remote_workers=args.remote_workers,
        )
        self.assertEqual(result[3], ui.WorkerChoice(local=7, remote=None))
        setup, review = pages
        for page in pages:
            self.assertNotIn('class="panel-machines"', page)
            self.assertNotIn('name="machine_search"', page)
            self.assertNotIn('value="browse-machine"', page)
            self.assertIn('<button type="button" class="nav">Edit in Machines</button>', page)
            self.assertIn('<p class="hint" data-machine-summary></p>', page)
            for name in ("local_workers", "local_workers_custom", "remote_workers", "remote_workers_custom"):
                self.assertEqual(page.count(f'<input type="hidden" name="{name}"'), 1)
        self.assertIn('<section data-machine-settings="setup">', setup)
        self.assertIn('type="hidden" name="where" value="local-and-remote"', setup)
        self.assertIn('type="hidden" name="hosts" value="desk"', setup)
        self.assertIn('type="hidden" name="remote_dir" value="runs &quot;A&quot;"', setup)
        self.assertIn('<section data-machine-settings="workers">', review)
        self.assertIn("box, box", review)
        self.assertIn("first page are now fixed", review)
        self.assertIn('name="local_workers" value="2"', review)
        self.assertIn('name="remote_workers" value="custom"', review)
        self.assertIn('name="remote_workers_custom" value="3"', review)
        for name in ("where", "hosts", "remote_dir"):
            self.assertNotIn(f'name="{name}"', review)

    def test_typed_worker_repetitions_survive_while_picks_and_local_aliases_are_filtered(self) -> None:
        names = ui.remote_names_from_fields({
            "hosts": ["box, LOCAL, box\nlocalhost, 127.0.0.1, other"],
            "remote_pick": ["box", " added ", "added", "::1", "0.0.0.0"],
        })
        self.assertEqual(names, ["box", "box", "other", "added"])


if __name__ == "__main__":
    unittest.main()
