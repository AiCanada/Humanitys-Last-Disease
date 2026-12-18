# Game UI migration review

## Decision

The standalone desktop UI is deprecated across all standard interactive
launches in this checkout. The Game UI uses the shared form service for
workflow steps, progress, uploads and result links. The CLI attaches the
Game UI to its existing form on loopback, keeping arguments and output in
the original process. The Windows desktop shortcut opens the persistent
Game UI workspace.

## Adversarial checks

| Failure attempted | Handling | Regression coverage |
| --- | --- | --- |
| Change tabs mid-edit, then reopen the chooser through Home | Keep a single live form. Retain the text and checked choices. | `smoke.mjs` |
| Return to a review page with no research controls | Rebuild the section list and tab links from the current page. | `smoke.mjs` |
| Open results, switch views and return to downloads | Move the original document back and keep each view's draft. | `smoke.mjs` |
| Submit an old form after reopening the same step in a second window | Reject missing, duplicate, stale and overlapping embedded revisions. Show a conflict and offer a fresh GET. | `test_disease_panel_embed.py` and `smoke.mjs` |
| Cancel a restart or receive a conflict | Reset the directory, machine, model and report drafts only after a successful return to setup. | `smoke.mjs` |
| Reuse a port during a partial upload, or stop a replacement session from an older window | Bind live routes and close requests to the session and recheck after reading the body. | `test_serve.py` and `test_workflow.py` |
| Request an older step from browser history | Ask the form service for the current page. Keep explicit workflow Back and Forward available. | `test_serve.py` |
| Interrupt a submission on a secondary tab | Return to the workflow with a recovery control. Fetch the current page without replaying the POST. | `smoke.mjs` |
| Disable live frame movement in a detached copy of the controls | Keep the frame in one place and show it only on its owning tab. | `smoke.mjs` |
| Look for an unavailable control or text typed into a field | Search current control labels and captions. Move focus only on explicit selection. | `smoke.mjs` |
| Search multi-tab results, then return to a shorter review | Map sections to their live tabs and discard stale search entries. | `smoke.mjs` |
| Launch with arguments, an existing validation page or a Longevity retry | Connect once to the waiting session and reveal the correct owner. | `test_game_desktop.py` and `smoke.mjs` |
| Close a busy window or close results after a failed command | Keep a busy session available. Preserve the completed exit status. | `test_attached.py` and `test_game_desktop.py` |
| Discover an embedded form through Cell or reuse its port | Exclude incomplete embedded forms from automatic discovery. Preserve explicitly configured and managed endpoints. | `Cell/tests/test_cell.py` |
| Reopen an older server with newer page files | Check the running server protocol and verify ownership before using an alternate port. Recheck activity before shutdown. | `test_serve.py` and `test_lifecycle.py` |
| Omit a setup field, review option or empty recommendation group | Compare rendered forms with the dedicated editors and verify the native action order. | `test_disease_workflow_navigation.py` |

The Chrome checks passed at 1366 × 820 and 390 × 844 with a temporary profile
and simulated responses. Six isolated Windows launch cases and four server
compatibility cases passed. The local Cell relay tests used a stand-in panel
for discovery, proxy requests and the start and stop cycle. The review did not
run live jobs, call providers, contact remote workers or use a Cell device.

## Québec French review

The language review checked actions against their actual effects, including
deselecting filtered runs, removing highlights and editing saved keys.
It also checked negation, singular counts, syntax examples, keyboard labels
and consistency across tabs. The catalogs share a single translation for
each English phrase. Static tests check the Home directory, shell captions,
accessible names, encoding and interpolation fields.

In Chrome the first French request fails deliberately. The retry must keep
the open workflow, draft, attachment and submitted option values intact.
The test also checks a saved message named “Home”, an accent-free search
for “modèle”, the next workflow page, a reload and a return to English.

The follow-up review checked dialog controls, local service errors, file
selection captions and print headings. It corrected a warning that overstated
a detected signal, paired a chart legend with its original data labels, and
aligned visible buttons with their accessible names. Chrome exercises every
catalog entry with sample values, including overlapping count patterns.
It checks language changes inside both dialogs and verifies that report
text that happens to be a control name is left intact.

### Screening and reports

The catalog check reads the static captions of all screening and refolding
tools with both values of the installation flag. It checks the names, workload,
purpose, interpretation, significance, evidence basis and validation summary.
Review covered decimal commas, thousands separators, negation and uncertainty,
including the distinction between a unit printed in a source and one verified
by measurement. In Chrome, the same word “Clear” appears on a button and
as a result. The test checks both meanings, a combined notice with filenames,
the accessible citation label and the unchanged checkbox value.

Synthetic exports exercise both layouts and the saved-run and workflow
language settings. The tests check the document language, section destinations,
saved text, a return to English and an invalid language request. The browser
test also changes language after export and checks that the download still
identifies the language of the PDF. Page images were reviewed for line breaks,
percentage labels and footnotes.

## Compatibility and verification limits

Cell-managed sessions use the phone-compatible form client. Existing
programmatic form clients keep their interface. The deprecated desktop client
is available for recovery through `scripts\Start-Human.ps1 -LegacyUi` and for
installations missing the Game UI files. The shared service remains required.

The local integration test sends an inert form through both real HTTP servers,
follows its redirect, rejects a stale close and cancels the next page without
submitting it. The browser fallback was simulated in Chrome. A physical phone,
an older browser, real provider calls and real jobs were outside this review.
Leave existing busy tabs open until their work finishes.
