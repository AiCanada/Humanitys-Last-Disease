# PROJECT H.U.M.A.N tactical interface

**The standalone desktop UI is deprecated.** The Human shortcut, `human`,
`human --ui`, prefilled interactive launches and direct validation windows
use Game UI in this checkout. Existing shortcuts pointing to
`scripts\Start-Human.ps1` pick up the change on the next launch.

When a command already owns a form, the Game UI connects to it in a dedicated
window. The terminal keeps its original arguments, output and exit status.
Close the workflow to finish that session. A busy command needs to finish its
current action before the form can close. Use `-NoUi` for terminal arguments.
Without arguments, `-NoUi` prints help.

The [Cell relay](../Cell/README.md), callers that supply their own form client
and the explicit `-LegacyUi` recovery switch keep compatibility access. A missing
Game UI installation also falls back to the compatibility form with a warning.

Run the launcher from the repository root in the same Python environment that runs `human`. The configured WSL environment uses this command.

```bash
.venv/bin/python -B game-ui/serve.py
```

Open [Home](http://127.0.0.1:4174/) in your browser. Use `--port` if that port is occupied. Stop the launcher with Ctrl+C.

A separate desktop icon does the same launch. From the repository root:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\Install-GameUIShortcut.ps1
```

**Humanity's Last Disease** reuses a compatible busy server on port 4174. If an older version
is busy there, leave its tab open. The default Windows launcher checks 4175
for a separate compatible window. The existing workflow stays on its original
port. An explicit `-Port` always selects that port. The launcher verifies the
running server and page before opening the browser. It leaves busy instances,
other programs and unrelated checkouts alone. Closing the shortcut window
leaves the server running. `-Remove` deletes the Humanity's Last Disease icon.

## Language / Langue

Choose **English** or **Français** in the top bar. On small screens
and inside the key editor and report preview, use **EN** or **FR**. You can
switch with a form open. Your browser keeps your draft, files and selections
and remembers the language for this local address. You can search for controls,
local files and reports with or without accents.

Dans la barre du haut, choisissez **Français** ou **English**.
Sur un petit écran, dans l’éditeur de clés ou dans l’aperçu d’un rapport,
utilisez **FR** ou **EN**. Vous conservez vos saisies, vos fichiers et vos
sélections. Le navigateur mémorise votre choix pour cette adresse locale.
Vous pouvez chercher une commande, un fichier local ou un rapport avec ou
sans accents.

Screening tools use the same switch. Names, workload labels, availability
notices, evidence summaries and validation captions update without changing
the selected tools. The translations are local to Game UI.

New PDFs use the language selected when you submit the report settings or
export saved runs in tab 09. To read an existing report in the other language,
switch languages and export the saved runs again. The command-line option
`--report-language fr-CA` also selects Québec French for a new PDF.
Existing files, notes, identifiers and citations retain their original text.
Some technical diagnostics, provider replies and browser controls can appear
in their original language.

Le même sélecteur de langue s’applique aux outils de criblage. Les noms,
les indications de charge de calcul, les avis de disponibilité, les résumés
des données probantes et les textes de validation changent de langue sans
modifier votre sélection. Les traductions sont intégrées à l’application.

Le nouveau PDF est rédigé dans la langue choisie au moment de confirmer
les paramètres du rapport ou d’exporter les exécutions enregistrées à
l’onglet 09. Pour obtenir un rapport dans l’autre langue, changez de langue
et exportez de nouveau les exécutions. En ligne de commande, l’option
`--report-language fr-CA` permet aussi de créer un PDF en français québécois.
Les fichiers existants, les notes, les identifiants et les références
conservent leur texte d’origine. Certains diagnostics techniques, les
réponses des fournisseurs et les commandes du navigateur peuvent s’afficher
dans leur langue d’origine.

## Landing page

Home defaults to the dark game theme. The half-circle button beside the session indicator switches to the original application's light colors. The browser remembers this choice locally.

Use **Browse by page** to list the controls for any of the 11 tool pages. **All controls** groups them by page. Type in **Find an option** to narrow the list. Some choices appear only when relevant, such as the frame selector for a file with multiple models.

Choose a tool by name to work directly on Home. Switch tools with the dropdown or return to the list with **← All** or Escape. Choose **↗** to open a dedicated tab. Both views share the same controls, selections, and unsaved form values. The header arrows revisit previous panels, including tools opened inside Home. Returning to a panel does not repeat an export or reopen a file picker.

**Run from any page** stays at the top of every page. **Generations per structure** is the generation page's count: each selected structure is generated that many times. The default is 1. **Generation checkpoint** switches between Original RFD4 and Modified Low Toxic. Modified Low Toxic is available when the launcher was given a checkpoint file with `--modified-ckpt`. Select Proteina, geometry refinement, diversification, sequence redesign, any screens, any refolds, any results-page action, and any validation check, then **Run selected**. Screening can select every installed screen or the recommended ones for the saved run. These controls stay hidden when the server has no run controls.

The four quick actions sit above **Find an option** on Home at all screen sizes. Power-Ups / Models remains available through the tab rail and the Home directory.

- **Open** chooses one or more local structure files.
- **PNG** downloads an image of the current 3D view.
- **Record MP4** starts a clip with the selected motion and duration. The default is a six-second turn.
- **Create PDF** uses the existing report maker with the selected runs and layout. The number shows how many runs are selected. The newest saved run is selected initially.

While an export is running, its shortcut shows progress when pressed. When the file is ready, the shortcut downloads it and returns to its original action. To adjust settings or download the last export again, open **Forward Simulation / iid / MP4** or **Wet Lab Handoff / PDF reports** on Home.

Press `/` to find an option or provider. Use Shift+Enter for the first result on Home or Enter for its tab. With a tab focused, use Up, Down, Home or End. Each tab has a bookmarkable address and works with browser Back and Forward. On phones, use the double chevron to expand or shrink the panel.

### Desktop windows

Use the Workspace tabs on the left to open multiple windows. A yellow mark on the right edge of each tab shows that its window is open. The newest window comes to the front.

- Click a marked tab to close only its window, even if it is behind another one. Click the same tab to reopen it. Click an exposed window title to bring that window forward.
- Choose **−** to minimize the front window or **+** to fill the space beside Workspace. Choose the restore icon to return to the previous size. Escape restores a maximized window, returns from an inline tool, or minimizes all open windows.
- Drag the lower-left corner to change width and height. You can also focus the corner and use the arrow keys. Double-click it or press Enter to reset the size.
- Each tab remembers its window size until you close the window with **×** or reload the page. Scrolling through the tabs leaves the current window in place.

| Tab | Available options |
| --- | --- |
| [Home](http://127.0.0.1:4174/#home) | The same run controls as every other page, plus search, library counts, and the synthetic cage. |
| [Disease](http://127.0.0.1:4174/#disease) | Open the disease workflow for a disease or biological condition, local catalog, PDB or CIF upload or structure-ID CSV. To search saved runs by disease or target, choose **Disease archive** on Home. |
| [Longevity / Anti-aging](http://127.0.0.1:4174/#longevity) | Open Life Extensions/Longevity Search and review matched studies. The reading list appears only on the first page, where you can browse the 100 references and export selected citations. Use the **Structures** tab to preview saved and local files. |
| [Atomic Viewer](http://127.0.0.1:4174/#viewer) | Choose a representation or coordinate model. For annotated structures, show atoms, ribbons or both and switch ribbon colors. Adjust rotation, overlays and framing. |
| [Forward Simulation / iid / MP4](http://127.0.0.1:4174/#dynamics) | Work with the simulation controls, play a saved frame range or a pair of structures, and export one MP4 from many files. |
| [Manual Edits / Hotspots](http://127.0.0.1:4174/#edits) | Manage workflow hotspots or switch to visual highlights for the current viewer. |
| [Structures](http://127.0.0.1:4174/#structures) | Set workflow directories and search output files. Under **View structures**, filter by source, open files or folders, or drop PDB and mmCIF files on the viewer. Use the arrows to step through local files. Clearing the browser list leaves the files on disk. |
| [Generation Results](http://127.0.0.1:4174/#results) | Browse saved reports by type or filename. Print screening and refolding previews together. Find runs by name, disease or target. Filter by binder kind, sort by date, name or disease, and use the filtered list for a PDF. |
| [Wet Lab Handoff / PDF reports](http://127.0.0.1:4174/#pdf) | Set up a generation PDF for Disease or Longevity, download reports from saved runs, and review a shortlist for laboratory delivery as a ZIP with an editable Excel submission. |
| [Power-Ups / Models](http://127.0.0.1:4174/#power) | Edit binder settings, review the generation model, set research defaults, manage encrypted API keys and add custom models. |
| [Machines](http://127.0.0.1:4174/#machines) | Set where the Disease workflow runs, choose worker limits, search known SSH hosts and view local system information. The separate local file explorer lists names, sizes and relative paths for a folder you choose. Close the folder to clear the list. |

The main view starts with the project’s calmodulin example in **Alternate Display**. It uses the original viewer’s 3Dmol library, atomic colors, lighting and ribbon renderer. Archive structures use the program’s display annotations. Files selected in the browser use local 3Dmol parsing and atomic colors. The synthetic cage remains available in Atomic Viewer.

### Current workflow

Start in **Disease · 02** or **Longevity · 03**. Step headings such as **Confirm inference**
appear beside the window title. When choosing structures, open **Structures · 07**
to see the same form and selections. Search for a live step from Home with **Find an option**.
In Structures and Generation Results, use **Jump to section** to navigate long
pages or **Find a control** to search labels on the current workflow page.
Selecting a match moves keyboard focus without changing a choice
or submitting a form. Type a more specific label to narrow a long match list.

| Tab | Live content when available |
| --- | --- |
| Disease · 02 and Longevity · 03 | Setup, choices, options, notices and confirmation |
| Structures · 07 | Choose structures, review the selection, filters, search replies and comparison pages |
| Generation Results · 08 | Result tools, downloads, the results board, screening history and recommendations, and validation recommendations |

In **Generation Results**, use **Jump to section** to go directly to **Screening recommendations**, **Previous screens** or **Validation recommendations** when available.

Progress bars stay just below the window title as you scroll. If Disease and Longevity are both working, each has its own labeled bar.

Both setup forms use the panel scrollbar. The Atomic Viewer pauses automatic rotation while you scroll a workflow or cover the viewer with a maximized window. Rotation resumes when the viewer is visible and scrolling stops, unless you paused it yourself.

The tab links move the same form. They preserve text, file inputs and checked
choices without submitting the page. The Disease or Longevity link returns to
the workflow. Saved files and archived records stay separate. Browsers without
support for moving a live frame keep the form in its starting tab.

Use the Back and Forward controls **inside the workflow** to revisit a step.
The Game UI arrows only change which panel is visible. After an interrupted
submission, **Reload current step** fetches the current page without repeating
the action. Check any unsaved entries on that page. A successful fresh start
resets the setup drafts. A cancelled or rejected restart preserves them.

See the [workflow migration review](WORKFLOW_REVIEW.md) for compatibility
paths, regression coverage and test limitations.

### Structures Directory

Open **Structures** (tab 07) before starting the Disease workflow or while on its first page. The tab keeps your choices as you switch panels. Choose **Disease workflow** to return to the form. Later workflow steps lock the destination paths.

- **Output directory** defaults to the project's `disease_runs` folder. Type a path or select a folder. The app shows complete paths and accepts Windows drive paths when running under WSL.
- **Download directory** follows the output folder until you enter another location. Select **Same as output** to link them again.
- **Generation archive** shows where finished generations are grouped by disease and target. It follows the output folder and reuses an existing `generations` suffix.
- **Search files** matches part of a file or folder name, including nested matches. Clear the search to list the current folder. The list shows up to 40 matches. Choose **..** to move up or a file to select its containing folder.
- Expand **Saved results from previous runs** to read reports for that folder. Browsing does not create directories, move files or start a job. Collapse **Structures Directory** to go straight to the viewer and structure library.

### Forward Simulation / iid / MP4 in tab 05

**H.U.M.A.N / Forward / iid / MP4** combines simulation controls, the camera, forward playback and the MP4 maker in one view. Set **Start frame** and **End frame** using positions in file order, starting at 1. Playback, stepping and frame-based MP4 capture include both endpoints. **All frames** resets the range. You can still inspect any frame with the slider or the Atomic Viewer model list.

For separate files, expand **Open start and end structures**. Choose a single-model PDB or mmCIF for each, then select **View two frames**. The files stay in the browser. The viewer keeps the supplied coordinates and adds no alignment or intermediate poses. Turn off **Repeat playback continuously** to stop at the end.

To start a new video, use **MP4 maker → Choose generation files**. Select one or more single-model `.cif`, `.mmcif` or `.pdb` files up to 12 MiB each. You can mix formats and select more than 1,000 files. Each export creates one `.mp4` file. **MP4 file explorer → Add files** appends files to the current selection. To browse subfolders, use **Choose local folder**, tick the files you want and choose **Add selected files to MP4**. Searching a folder includes its subfolders. Review **MP4 frame order** and remove unwanted files.

Check the frame count, select **Record MP4**, keep the tab visible, then select **Download MP4**. The browser reads one file at a time in numeric filename order (1, 2, 10). Each structure is fitted to the frame with the same camera orientation. Every file contributes one frame at 24 fps. A 50-file clip lasts 2.08 seconds and a 1,000-file clip lasts 41.67 seconds. An unreadable file stops the export.

The current Disease or Longevity simulation controls appear above the camera when available. Use the workflow link to return. Older browsers that cannot move a live frame keep the controls on the original results page. **HUMAN Protocol** remains in **Generation Results**.

The `iid` mode describes independent snapshots, `forward` describes a trajectory and `interp` describes a path between two supplied states. Choosing playback files changes only what the viewer displays.

### Manual Edits / Hotspots in tab 06

Choose **Hotspots** in this tab, or use the shortcut in Power-Ups / Models. During setup the optional manual entry belongs to the shared workflow draft. At final review, the same tab shows the existing review controls when available. Use the workflow link to return to the generation counts and **Continue**. Closing the workflow clears its draft.

**Viewer highlights** keeps its own selection and undo history. These visual annotations have no effect on the workflow. Switching views preserves the live review. In browsers without support for moving a live frame, the review stays on its original page to protect unsaved changes.

### Search by ID in Disease and Longevity

Open either workflow. Choose **Add ID CSV** or type or paste IDs in **Enter structure IDs**. Separate entries with commas or line breaks. You can add typed IDs to a newly selected CSV. The original file stays unchanged.

Use PDB IDs, AlphaFold IDs, RCSB computed model IDs (`AF_` or `MA_`), UniProt accessions or gene symbols. A CSV uses the first column, one ID per row. Use a **Gene ID** header for symbols made up of letters only. For a Disease search using only the IDs, leave the disease and catalog fields blank. Choose **Search structures**, review the matches, then choose **Download Structures** for your selection.

The app requests each selected record from its archive and saves a CIF file. If a record is missing (HTTP 404 or 410), the other downloads continue. The Results board lists the unavailable IDs and how many files were saved. An incomplete selection stops before the next step.

### Life Extensions/Longevity Search

Open **Longevity / Anti-aging** (tab 03) and choose **Open longevity workflow**. Opening the workflow leaves the search idle.

1. Optionally add PDB or CIF files, upload an ID CSV or enter IDs. Review **More workflow settings** and use the **Structures**, **Power-Ups / Models** or **Machines** tabs to change the shared settings.
2. Choose **Search structures**. The search uses the Longevity collection and any files you added. The Disease name and catalog stay out of this submission.
3. Expand the recommendations and matched studies above the results. Change the research question to filter the reviews. A study link opens the relevant paper in the same tab.

Use **Open disease workflow** in tab 02 and **Open longevity workflow** in tab 03 to work in both at once. Switching tabs preserves each open form, including unsent entries and file selections. Shared tools follow the active workflow. Closing one workflow leaves the other open.

During initial setup, **Switch to Disease** moves the current Longevity draft to Disease if that workflow is unused. If Disease is already open, the shortcut returns to its existing form. A Longevity retry stays with its search. Citation selections below the workflow stay independent of search uploads.

### Power-Ups / Models in tab 10

If the launcher cannot load the model list, choose **Retry loading settings** or reopen this tab. Both menus keep your draft if a save returns incomplete settings or different defaults. Check the selections before trying again.

Open **Power-Ups / Models → Binder and model** before starting a workflow, or choose **Edit in Power-Ups / Models** from Disease or Longevity setup. Old [Model bookmarks](http://127.0.0.1:4174/#model) open this section. The tab keeps the binder kind and modified checkpoint with the current draft. Choose **Manual Edits / Hotspots · 06** to set hotspots. Use the workflow link to return and check the summary. Closing the workflow clears the draft.

At final review, choose **Review in Power-Ups / Models**. The setup fields are locked and the workflow shows which checkpoint is available. Each run uses one model. If a modified checkpoint is available, you can choose between it and the original release.

**Save defaults** applies only to the research providers. It leaves the workflow draft unchanged.

Under **Research model defaults**, the OpenAI list includes **Astra 6.3**, **Sol 6.2** and **Astra 6.2**. **Grok 4.8** sends the model ID `grok-4.8` and requires access from the provider. You can also search Home by model name or ID. A running launcher loads new model choices on its next start.

### API keys in Power-Ups / Models

Open **Power-Ups / Models → API keys**. Select **Add API key** on the provider card, choose a model and save. Repeat for another model. Saved keys appear as `*****`. The app stores them encrypted on this computer and leaves them out of the workflow form, command, job file and research report.

Choose **Edit / remove** beside a saved key to change its assignment, replace it or remove it. Leave the password field blank to keep the existing key when changing its model. A matching key takes priority. If none matches, the provider uses an **Any model** key or its first saved key.

The quick defaults and the detailed provider cards share one draft. Use **Save defaults** or **Save model defaults** to apply it. Key assignments are saved separately. Use **Disease workflow** to return to the open form. It reads saved changes when you continue.

### Custom models in Power-Ups / Models

Select **OpenAI** or **Claude** under **Research model defaults** to jump to the provider card. **List account models** requests the full account catalog using your configured key. You can also use **Add custom LLM** to enter an exact model ID for an existing provider. Choose a chat model, then select **Add model**. Set the provider default separately to use it in the AI message composer.

For a local or hosted server, select **Custom API server**. Enter its API base URL (for example, `http://localhost:1234/v1`), model ID, and any key required by that server. The launcher must be able to reach the server from its own environment, including WSL for the Windows launcher. Hosted servers use HTTPS. HTTP is available for localhost and private IP addresses. The server must support OpenAI-compatible chat completions and return a text response.

The launcher stores these connections in a separate encrypted file. A custom server receives only the key assigned to its own entry. Select the server in **AI search** to send a message. In an open Longevity search, tick each custom server individually in **AI search** or **Power-Ups / Models**. Selecting all keyed models leaves custom servers unchecked. To change a server address or its key, remove that entry and add it again.

### Machines for the Disease workflow

Open **Machines** (tab 11) before starting the workflow or while on the first Disease page. The tab keeps your edits as you switch pages. Choose **Disease workflow** to return and select **Continue** to apply the settings.

- **Where generation runs** defaults to **This machine only**. For **Local and remote** or **Remote machines only**, enter comma-separated host names. Repeat a name to assign another worker to that machine. The dropdown adds the local machine when needed. **Remote directory** defaults to `disease_runs` on each remote machine.
- **Search machines** matches part of a name in the launcher's SSH config and `known_hosts`. It does not probe the network. Check a name to add it, or use **Windows File Explorer** to select a computer under Network. You can also type a name that is absent from the list.
- **Worker limits** apply separately to this computer and to all remote machines combined. Both default to all requests at once. Choose **Custom** to enter a positive whole number. After the first page, the destinations are fixed. You can still change the limits from the review page.

### Batch highlights

In **Manual Edits / Hotspots**, choose **Viewer highlights**. Check one or more structure types or open **Choose individual segments**. Each sheet entry represents one strand. With **Select segment** enabled, clicking an atom toggles its segment in the preview. **Whole model** includes atoms without a segment label.

Filter by element, chain, inclusive residue numbers or comma-separated atom names. A blank count keeps every match. A count of 5 takes the first five matches in file order in each selected segment and skips segments with fewer than five. In **Whole model**, the count applies once across the model. Check the matching atom count and the numbers of segments, residues, chains and elements before applying.

Use **Customize by type** to combine different counts and elements in one batch. **Groups** limits the number of matching segments for that type, in order. **Atoms** sets the count per segment. **Auto** inherits the common settings. **All** in the element column includes every element. Entering a setting selects that type if no individual segments of the type are checked. A checked segment shows its matching and total atom counts.

**Preview in 3D** shows the pending selection in blue. The panel counts new and already marked atoms separately. **Add highlights** keeps existing marks and avoids duplicates. **Remove selected** removes just the matches. **Undo** and **Redo** each cover one complete action. **Reset selection** clears the filters and choices without removing highlights. Marks are visual only and clear when changing the structure or frame.

Zoom in until the structure crosses the outer ring of the reticle. Atomic Viewer automatically draws the structure across the page and hides the reticle. Press **Escape** or select **Restore viewer size** to return to the docked view. **Reset view** also restores the starting pose and reticle.

On desktop, you can also select **Expand across page** (diagonal arrows beside **Full screen**) at any zoom level. Move the pointer to a panel to use its controls. **Full screen** remains a separate control. Both enlarged views fit the structure to the window as it rotates.

The local file list lasts until you clear it or reload the page. You can add more files without replacing the list. The interface imposes no file count limit. Browser memory and the per-file size limit still apply.

For a timed video, choose a complete turn or frame playback in **Forward Simulation / iid / MP4**. Frame playback uses a multi-model file or a pair of saved structures. The selected model stays in sync with Atomic Viewer. Choose 1–4 cycles within a clip of 1–30 seconds. **Generation files** sets the duration automatically from the file count. The preview can repeat indefinitely. Keep the tab visible during export. The browser encodes the MP4 locally at 720 × 720 and 24 frames per second. A browser with WebCodecs H.264 encoding support is required. Rendering can take longer than the finished clip.

Manual highlights are temporary. They clear when changing models or frames and leave coordinates and model inputs unchanged. The report browser in **Generation Results** reads saved outputs. **Run from any page** is where a run starts, on every page. **Generation checkpoint** chooses Original RFD4 or, when a checkpoint file was given to the launcher, Modified Low Toxic. Select Proteina, refinement, diversification, sequence redesign, any screens, any refolds, any results action, and any validation check, then **Run selected**. **Generations per structure** is a positive whole number, default 1. Each selected structure is generated that many times. Proteina writes that many designs into `home-proteina` inside the selected saved run. Refinement and sequence redesign start from the one generated structure in that run. Each selected screen, refold, results action, or validation check runs that one method. The status stays on Running until each execution reports back. Saved text previews are limited to 96 KiB and CSV previews to 50 rows. Local text reports of up to 2 MiB can be opened in the browser.

### AI search

Open **AI search** at the bottom of the page, choose a configured provider, and type or paste your prepared message. **Send** shares that message with the chosen provider and shows its reply in the panel. The model shown alongside the provider comes from the defaults in **Power-Ups / Models**. Keys come from **Power-Ups / Models** or the launcher's environment and stay on the server.

Use **Prepared or saved message** to load either LLM search from the choose-structures page. The first finds structures the program search missed. The second is the ranking message already used just before generation: **Research: All found structures by highest value targets for generation**. Replace `[All found structures]` with every structure that page found. Fill in the other bracketed fields before sending. To reuse your own text, choose **Save message**, give it a name, and select it from the dropdown later. Saved messages stay in this browser, with credentials and personal paths removed before saving.

The third prepared message, **Rank all found structures by evidence quality**, reviews the records you paste into the composer. Include the reported method, validation, coverage, and source when available. The review explains each placement and flags records with missing or incomparable evidence.

The message can contain up to 12 KB of UTF-8 text within the request size limit. Closing the panel keeps your draft and last reply in the current tab. Reloading clears both.

During a new request, expand **Previous reply** to read the last successful answer. If the request fails, the editor keeps your text. When another tab changes or deletes the saved message you are editing, the draft stays in the editor. Give it a different name to save a copy, or select the updated message to load that version.

Drag the diagonal arrow at the top of the panel to resize, or focus it and press the arrow keys. The double chevron in the header maximizes or restores the panel. Escape closes it.

### Reading reports

Use **Refresh archive** in Results, Structures or the saved reports section of tab 09. If refreshing fails, the last usable archive and selection remain visible. An invalid list of documents in an individual record has no working links until it reloads successfully.

In **Generation Results** (tab 08), choose a **Saved run** and use **Report type** to select **Screening**, **Refolding or confidence**, **HUMAN Protocol** or another category. Choose **All saved reports** to browse across categories. The Home shortcuts and existing bookmarks ending in `#screening`, `#refolding` and `#human` open the corresponding category.

A PDF downloads directly. Text reports open in the viewer. Use **Open local reports** to read multiple files at once. The arrows and file selector switch between reports in the same list.

The viewer opens JSON with additional notes in text mode so you can read the whole document. Choose **View table** for any embedded table. The text filter accepts Windows, Unix and older Mac line endings. When you create a PDF, the browser checks its type and opening and closing markers before offering the link. These checks catch empty and interrupted responses. They do not validate the document contents.

The viewer shows regular CSV and TSV files as tables with 50 rows per page. The filter searches the entire available table, including rows on other pages. Switch to **View text** to read the original lines. Irregular tables and tables over 1,024 columns open as text. Archived CSV previews contain at most 50 rows. A notice identifies a limited preview when more rows exist on disk.

### Generation PDF for Disease and Longevity

In Disease and Longevity, **Create and export a generation PDF** sits beside **Confirm inference**. You can also change the same setting in **Wet Lab Handoff / PDF reports** (tab 09) and at final review. The report includes saved screening results. The workflow saves the PDF under `generation-reports` in the output directory. The results page and tab 09 both offer a download while the workflow stays open.

Expand **Comparison benchmarks** to edit the default reference or add your own. Each benchmark has a name, method, number of passes, total generated and source. Optional target rows use `label | passes | generated`, one per line. Their counts must match the benchmark totals. **Check benchmarks** validates the draft without creating a report. Remove all benchmarks to include only the current run. **Undo removal** restores the last row you removed.

These comparisons apply to the current workflow report only. They leave screening criteria and saved-run exports unchanged. Closing the workflow clears the draft.

### PDF selection for saved runs

In **Generation Results**, check the screening and refolding files you want to print for the same saved run. You can switch between those report types or select both from **All saved reports**. **Print selected / Save PDF** opens the browser print dialog. The document contains just those redacted previews, with the reader’s 96 KiB text and 50-row CSV limits. Refreshing the archive or changing the saved run clears these checkboxes. Use the **Wet Lab Handoff / PDF reports** tab for the original report builder.

**Use matches for PDF** in Generation Results replaces the PDF selection with all matching saved runs and opens the PDF form for review. It does not create a document automatically.

**Follow the current saved run** starts on. Choosing runs manually turns it off, so changing tabs, browsing a different run or refreshing the archive preserves your selection. Turn it on again to use the current run.

In **Wet Lab Handoff / PDF reports**, **Select matching** and **Deselect matching** apply to the filtered list. Selections outside the filter are counted and retained. **Select all** and **Clear all** apply to the whole archive. Choose **Create PDF report**, then **Download PDF**. The server renders in memory and leaves the run directory unchanged. Check the PDF before sharing, as the original renderer can include sequences and detailed results.

### Wet Lab Handoff

At the top of tab 09, expand **Wet Lab Handoff · Project record** to edit the
project name, date, team leads, campaign goal and declared counts. The total updates as you type.
The IL6R-Binder-v2 draft also includes deliverable descriptions, gene synthesis
and tag specifications, an editable priority-candidate table, expression and purification
notes, biochemical QC and primary screening assay settings. Add or remove priority
candidates as needed. Review the supplied candidate values, control identity and
assay details before ordering or testing. All entries are project-supplied and
require manual verification against structures and saved runs.
**Check folder** works in both the editor and the open review. It compares the
four filenames at the top level of the selected folder and looks for a `.cif`
filename directly inside `structures/`. The browser does not read file contents
or upload them. A check mark confirms the filename only. **Unchecked** means no
folder has been checked in this record. **Not found** means a checked folder
lacked that name. Checking another folder replaces all five results.
Choose **Review record** to see the full project draft, including the priority table and filename checklist.
**Edit record** returns to the same draft. **Print record / Save PDF** prints
the record with space for notes, a reviewer and a date. It includes no attachments.
Reloading resets the draft. The manual record is independent of saved runs and ZIP exports.
Folders with the test marker `BROWSER-TEST-ONLY.txt` show **Browser test only**
in both the review and the printed record.

For an existing workflow, select the saved runs to include and choose
**Acquire from saved runs**. The project record uses the reviewed candidate
selection, or all selectable candidates in those runs if the shortlist is empty.
Each acquisition rereads the saved structures and evidence. It keeps the filters,
page and shortlist when the selected designs, runs and targets still match.
If the software cannot confirm the shortlist, select the candidates again before exporting.
Acquisition
replaces the manual project-specific settings with the available saved data. Fill in
the laboratory-specific ordering and protocol details where needed.
**Acquired package inventory** previews available file categories. Choose
**Create and verify package** to build the ZIP and verify its actual file inventory
and checksums. **Download verified ZIP** appears when the verification receipt
matches the archive revision and shortlist. If the run selection or shortlist
changes, acquire the data again. **Return to manual record** restores the earlier manual draft.

Dans l’onglet 09, ouvrez **Transfert au laboratoire · Fiche de projet**, puis
**Vérifier la fiche**. La fiche comprend l’objectif de la campagne, les livrables
attendus, les spécifications de commande, le tableau modifiable des candidats
prioritaires, les notes d’expression et de purification, le contrôle qualité
biochimique et les paramètres du criblage primaire. Les valeurs sont fournies pour
le projet. Confirmez les séquences, les mesures, l’identité des témoins et les
paramètres d’essai avant de commander ou de réaliser les essais.
**Modifier la fiche** permet de reprendre la saisie.
**Imprimer la fiche ou enregistrer en PDF** conserve les noms saisis et la liste
des fichiers attendus. **Vérifier un dossier** actualise la fiche ouverte.
Une coche confirme seulement le nom du fichier. Aucun fichier n’est joint.

Pour charger un flux de travail existant, sélectionnez les exécutions enregistrées,
puis choisissez **Charger depuis les exécutions enregistrées**. La fiche reprend
les candidats sélectionnés ou, si la présélection est vide, tous les candidats
sélectionnables des exécutions choisies. Chaque chargement relit les structures et
les données enregistrées. Les filtres, la page et la présélection sont conservés
si les conceptions, les exécutions et les cibles correspondent toujours. Si la
présélection ne peut être confirmée, sélectionnez les candidats de nouveau.
**Inventaire du dossier chargé** présente
les catégories de fichiers disponibles. Choisissez ensuite **Créer et vérifier le dossier**
pour vérifier l’inventaire réel du ZIP et les sommes de contrôle, puis
**Télécharger le ZIP vérifié**. Si
la sélection change, chargez les données de nouveau. **Retourner à la fiche manuelle**
rétablit le brouillon manuel précédent.

#### Transfert au laboratoire en français québécois

Dans l’onglet 09, choisissez **FR**, puis **Examiner les candidats à transférer**. Sélectionnez les dossiers et vérifiez le **Sommaire du dossier**. Vous pouvez adapter les **Consignes suggérées** avant de créer le dossier de transfert. Vos propres consignes et les données enregistrées restent dans leur langue d’origine.

Ouvrez **Alertes QC des protéines** dans la liste des candidats ou la présélection pour consulter la méthode de production proposée, la masse, le coefficient d'extinction A280, les ponts disulfure annotés et les alertes par chaîne. Les détails des composants moléculaires distinguent les ponts consignés dans le CIF et le maximum possible selon la séquence. Confirmez la méthode de synthèse, la séquence et les conditions rédox avec le laboratoire avant toute commande.

Si vous demandez le retour du classeur, cherchez le nom d’une feuille ou d’un champ en français ou en anglais. Les accents sont facultatifs. Les noms entre parenthèses correspondent à ceux du classeur. **Champs sélectionnés seulement** affiche vos choix. Réinitialiser les filtres conserve les cases cochées.

Après l’exportation, **Copier le message** copie le texte d’accompagnement. **Télécharger la note complète** fournit aussi la liste des dossiers, les lacunes et les cellules à remplir. Rien n’est envoyé automatiquement.

Pour vérifier les fichiers, extrayez le fichier ZIP et ouvrez `Start-Here.html`. Dans le **Lexique des colonnes**, recherchez un terme ou une adresse comme `Review!L2`. Le lexique indique la cellule de l’en-tête à la ligne 1. Consultez le dossier du candidat pour trouver les cellules à remplir. Dans `Lab-Submission.xlsx`, ouvrez **Start Here** et cliquez sur **Repères en français** en A3. Le lexique bilingue contient des liens vers chaque colonne. Les autres feuilles conservent leurs noms et leurs en-têtes en anglais pour la vérification du classeur.

#### Preparing a handoff

Use the saved-run selector and PDF settings in tab 09. The handoff review includes candidates beyond the viewer's structure index.

1. Choose **Review handoff candidates**. Search by candidate ID, saved run, target or recorded name. Narrow the list by run, selection status, incomplete records or unavailable files. The counts show how many records match across pages and how many selected candidates fall outside the filters.
2. Choose **Select verified passers** to add the verified suggestions to your selection. The protein-complex criterion needs at least two of ESMFold2, Boltz2 MSA and OpenDDE with minimum ipSAE ≥ 0.5, ipTM ≥ 0.5 and target-aligned binder Cα RMSD < 2.2 Å, with verified structure checksums and chain assignments.
3. Check or clear individual candidates. Failed and unresolved candidates with usable molecular identities remain available. Designs whose material cannot be identified or read are blocked. Filters, pages and tab changes keep your selections. **Select verified passers** and **Clear candidate selection** apply across all reviewed runs.
4. Check **Package Summary** for the complete shortlist, available file categories, missing files and evidence gaps. Open **Protein QC flags** in the candidate list or shortlist for each designed chain's proposed route, molecular weight, A280 extinction, recorded disulfide bridges and redox guidance. The component details distinguish verified CIF bridge annotations from the sequence-based maximum. Confirm the construct and production conditions with the laboratory before ordering. Files shared by run cover every selected run, even those without a shortlisted candidate.
5. Set **Recipient instructions**. **Arrange separately** keeps return details outside the ZIP. **For information only** includes a purpose and explicitly requests no reply. **Return a completed workbook** asks for the work, recipient, return channel and destination, optional due date, any extra items and at least one required workbook field. A blank date means no fixed deadline. Search by sheet or field name and use **Selected fields only** to review your choices. Filtering preserves all selections. Each field applies across the shortlist wherever the cell is editable.
6. Review **Suggested instructions**. The local draft considers all shortlisted records, including those outside the current filter. Gaps or unavailable files for these records or their runs prompt a request for questions in **Review notes**. Otherwise it suggests an information-only message. Your choice of response takes precedence. Repeated names prompt a reminder to use the full ID.
7. Choose **Use suggestion** to apply the draft or write your own. Applying a suggestion leaves the return details, deadline and existing field selections in place. **Undo suggestion** restores the previous task and response. The suggested text follows the shortlist and language until you edit the task or change the **Review notes** selection. You supply any contact details and decide what work to request.
8. Choose **Create Wet Lab Handoff package**, then **Download Wet Lab Handoff ZIP**. Review **Submission message** and choose **Copy message** for the short cover text or **Download full note** for the complete `Submission-Note.txt` from this ZIP. Nothing is sent automatically. The PDF download remains a separate action.

Editing the instructions or shortlist clears the previous message and downloads. Drafts stay in this tab while filtering or visiting another tab. Changing the saved runs or refreshing the archive clears the recipient details and requires a new review.

Use only contact information intended for everyone receiving the ZIP. Sender instructions appear in the submission note, offline guide, printable summary, README and **Start Here** worksheet. The exporter rejects recognized credentials and private paths. The request ID ties the instructions to the selected IDs and archive revision. Exports without instructions still use the original request format.

#### Receiving a handoff

`Submission-Note.txt` contains the cover message and a plain-text index. It lists each selected record by its full ID, original run, recorded statuses, workbook references, requested cells, included file categories and known gaps. Shared files appear separately for every selected run. The note is included in the ZIP checksum checks.

Use **Column index** in the extracted guide to find a worksheet, heading or cell address. For example, `Review!L2` finds the header in `Review!L1`. A bare cell address searches all sheets. **Requested fields only** shows the sender’s choices when a workbook is requested. The record itself lists the applicable cells. You can still browse the full index without JavaScript.

1. Extract the whole ZIP into an empty folder and open **`Start-Here.html`** in a browser. The guide, README, workbook introduction and both PDFs use the export language. The guide works offline. `Handoff-Summary.pdf` is the printable shortlist and file inventory. `Full-Run-Generation-Report.pdf` uses the selected layout and benchmarks and covers every selected run, including designs outside the shortlist.
2. Before changing anything, choose the folder containing the guide and `artifacts.csv`. The browser may ask about uploading the folder. The check reads the selected files locally and sends nothing. It names missing and changed files and counts extra files separately. If a check fails, extract the original ZIP again into an empty folder. A match establishes consistency with the export. It cannot authenticate the sender or validate scientific results.
3. Search by full candidate ID, sample, target or saved run. Expand a record to see the files for that ID, known gaps, original workbook cells and CSV row numbers. Row 1 contains the column names. Files and CSV rows shared by the whole run appear separately. A gap already recorded at export does not mean a file was lost during transfer.
4. Read **Recipient instructions** for the work and return arrangements. If none are included, confirm these separately with the sender. For an information-only handoff, no response is expected.
5. For a requested workbook, save a working copy of `Lab-Submission.xlsx` outside the extracted folder. Follow an ID on **Start Here** to its **Candidates** row. After sorting, match the full ID in column A and the component ID in column B of **Constructs**. Blue cells are editable. A green underline marks a requested field. Ask the sender about unknowns.
6. In **Check your response**, choose **Check saved workbook** and select the saved copy. This separate local check matches request, archive and record IDs, original column headings and required cells. Blank entries, formulas and errors in required fields need attention. The report names the affected sheet and cell. Save corrections and repeat. The check cannot assess the meaning of entries or verify attachments.
7. Confirm any extra items, then return the saved copy to the person or team through the channel listed in the guide, by the stated date. Nothing is sent automatically. For questions about gaps or damaged files, the guide prepares text with the relevant IDs or path and revision.

The workbook check requires an unencrypted standard `.xlsx` and a browser with built-in raw DEFLATE support. If it is unavailable or a workbook exceeds the reader's limits, compare the request ID, archive revision, record IDs and required cells manually against the original and the guide. An edited workbook will differ from its original checksum. Keep it outside the folder used for the first check.

Without scripts, expand the records directly. The links, workbook locations and gap descriptions still work. If folder selection is unavailable, use the manual check below.

The ZIP includes `Lab-Submission.xlsx`, candidate and component indexes, method-specific CSV evidence, decoded CIFs, designed-chain FASTA sequences, available molecular chemistry, refolds and recorded provenance. Candidate-specific files follow the shortlist. Run-level evidence and provenance retain their recorded scope. Refolds retain their saved orientation and recorded chain mapping.

For a manual check, compare each extracted file's SHA-256 digest and byte count with `exported_sha256` and `size` for its path in `artifacts.csv`. Rows without paths describe gaps. The exporter checks the manifest separately because it omits its own entry. The guide checks large payloads in 4 MiB blocks and checks the manifest bytes preceding its own row, then compares that row to the extracted guide.

Open the workbook's **Start Here**, **Candidates**, **Constructs**, **Assay Requests**, **Assay Results** and **Review** worksheets. Blue cells are provided for laboratory production, request, measurement and review fields. Existing experimental records include their candidate or run scope. Evidence gaps and missing files are listed in the workbook and CSV indexes. Modified residue chemistry remains in the CIF when a faithful FASTA is unavailable.

New saved archives carry a versioned redaction receipt that relates the verified source and archived checksums for scientific files. Previously missing or mismatched digests remain unverified. Each screening method retains its reported values, thresholds, scale and corpus provenance. A synthesis-review receipt is reported as an available attachment. Export builds and validates the ZIP in temporary storage and leaves the saved run files unchanged.

### Reading a qualification result

**Verified in ZIP** checks that each exported file is present and matches its recorded size and SHA-256. A candidate can have an intact ZIP and a failed scientific check. Nested workflows are matched to their own metrics directories, even when several workflows reuse the same sample names.

**Automated screen review** reads the selected model's saved screens, refold receipts, and matching metric tables. Open **Candidate measurements and sources** or `evidence/candidate_assessments.json` for the run, candidate, model digest, measured values, methods, source files, checksums, and blockers. Generation, evaluation, and screening results stay on their original scales. A descriptive value never casts a vote. A computational verdict can be a pass, a failure, or unresolved. A model with no eligible measurements stays untested. Experimental records and reviewer decisions have separate fields.

For a verified single designed chain, the review also reads saved molecular mass, extinction, absorbance, pI, charge and interface measurements when the sample identifies the producer. These entries carry `input_basis` set to `saved_design`, the chain, the screen section and the field naming the method. They describe the archived model. The separate `molecular_components.csv` columns distinguish the native and proposed tagged forms. A record with a missing method label, a conflicting chain, or a mismatched sample length cannot supply those measurements.

**Check missing target mappings with RCSB PDB** is optional. The API equivalent is `lookup_missing_references: true` on both preview and package requests. The launcher first tries the archived reference. If a single public target entity still has an unmapped intended accession, it sends only the PDB entry and entity number to RCSB. It checks the returned chain IDs, full polymer sequence, and SIFTS alignment locally. The launcher caches successful responses in memory and pins the result to the preview revision. A conflicting assignment, a failed lookup, or missing coordinates leave the original blocker in place. Public target metadata cannot establish experimental activity or a candidate contact.

PDBCheck reports interchain contacts in the saved model. The local steric criterion requires zero steric contacts. Tight contacts require separate review. Polar and carbon counts are descriptive. The bond-angle screen reports two different measurements.

* The wwPDB CCD comparison reports deviations in degrees, without a pass threshold.
* CCTBX geostd 2025.11 supplies individual means and standard deviations for canonical L-protein intracomponent heavy-atom angles. Each table is checked against the pinned release. The [Phenix validation convention](https://phenix-online.org/version_docs/1.21rc1-5114/reference/validation.html) flags deviations with `|Z| > 4`. Exactly four is within the limit. This project's separate acceptance rule requires full coverage and zero outliers. The scope excludes angles between residues. Neither rule predicts biological activity.

The scientific status describes the evidence for the selected record. A verified failure takes precedence over missing evidence. An incomplete record lists the unresolved criteria. A documented pass requires verified molecular and screen identities, an attributed intended-target contact, passing PDBCheck and calibrated geometry, the saved two-of-three refold criterion, and a consistent candidate-specific experimental review. This check establishes agreement of local records. It cannot authenticate the reviewer or independently validate an experiment.

Interface counts use the source structure’s UniProt segments at 4 Å. When a workflow renumbers a whole chain, every residue must match the source polymer, the per-atom source labels must agree, and the occupied positions must match the deposited positions exactly. A gene symbol can identify a target only through an exact primary human gene match and a single UniProt reference on the relevant source entity. The handoff records the source accession and label offset. Contact counts describe proximity only. Zero-occupancy positions contribute no contacts, and angles that require these coordinates remain unmeasured.

#### Reading an existing experimental review

Both files belong at the root of the archived run. Acquire the workflow again after the archive changes.

* `experimental_validation.json` contains an object keyed by the exact example ID shown in the preview. The individual record must have `status` set to `measured`, `controls_status` set to `pass` and a finite numeric `value`.
* `experimental_qualification.json` contains integer `schema_version` 1, `experimental_validation_sha256` for the exact bytes of the measurement file, and a `reviews` object keyed by example ID. The individual review includes a nonempty `review_id`, a numeric `threshold`, an `operator` of `<`, `<=`, `>` or `>=`, and the recorded `decision` of `pass` or `fail`.
* Both individual records must agree on `decoded_design_sha256`, `target`, `entry_id`, `target_chain`, `assay_id`, `protocol_id`, `method`, `endpoint` and `unit`. Use the archived decoded design digest and original target identifiers shown in `candidates.csv`. The review uses the recorded units and criterion without conversion or a default cutoff.

A generic status, run-level measurement, edited workbook, or research trace cannot satisfy this review. A stale checksum, conflicting decision or invalid review remains unresolved. The ZIP includes the matching review fields and both source hashes in `evidence/experimental_records.csv`. The review file itself stays in the archive. Consult `evidence/evidence_status.csv` for individual blockers and `evidence/methods/` for the underlying screen measurements.

### Archive and file limits

Refresh from Disease, Structures or Results reads the archive. **Run selected** writes into the selected run from whichever page is open: Proteina adds `home-proteina`, a results action that produces text adds `home-results`, and each selected screen, refold, or validation check writes that method’s result. The structure index covers up to 160 files in `disease_runs/generations/` plus the project example. The viewer accepts up to 12 MiB per file. Local files must be uncompressed. Results lists runs even when none of their structures are in the index.

The viewer assets are served from the checkout. The settings endpoints are restricted to the loopback origin used by this launcher.

## Checks

Run `node --test game-ui/test_mark_groups.mjs` for the viewer selection tests. Append `--edits` to the browser check below to exercise batch highlights on the default example and verify that switching frames clears them.

Run the server tests from the repository root. They use a temporary key store.

```bash
.venv/bin/python -B -m unittest discover -s game-ui -p 'test_*.py' -v
node --test game-ui/test_handoff_guide.mjs game-ui/test_handoff_suggestions.mjs game-ui/test_mark_groups.mjs
```

With the launcher running, test desktop and phone navigation using Node 22 or later and an existing Chromium browser. The test uses a temporary profile and simulated settings, API keys, AI requests, directory browsing, machine discovery, the Windows picker, the embedded workflow and wet lab handoff requests. Only local GET requests can reach the launcher.

```bash
node game-ui/smoke.mjs "$CHROME_BINARY" 4174
```

### Repeatable browser audit

Use the existing launcher on port 4174. The following command runs workspace, layout, archive performance and movie checks with a fresh temporary profile for each suite. Node controls Chromium through a private pipe. There is no additional HTTP listener or debugging port.

```bash
node game-ui/smoke.mjs "$CHROME_BINARY" 4174 --audit
```

The audit prints a seed. To reproduce an earlier pair of sample groups, append the printed option, for example `--isolated=abb7690e`. For just the workspace checks use `--isolated` by itself. Each group has three sample records and two text previews per record. The test checks the preview bodies and PDF selections even when filenames repeat. It also simulates failed loads, stale replies, simultaneous edits in two windows, damaged local message storage, and interrupted PDF downloads.

The isolated archive does not read project folders. For the folder picker, Chrome selects disposable directories in its test profile. The tests check a selection made before the tool finishes loading, then confirm that the open review and print copy agree for complete, partial and unrelated folders. They also check that clearing the selection removes the previous results.

The tests use the app's example file, static assets, translation catalog and preset list. The model check reads the launcher's list of choices and uses simulated selections. All saves and job requests are intercepted. A passing audit covers browser behavior only. It does not establish that a provider, computation, remote machine or laboratory export works.

Use `--layout` for English and French checks across all 11 windows, including landscape phones. Use `--performance --isolated` for synthetic archives of 100, 1,000 and 5,000 records. Times are in milliseconds and depend on the machine. Performance timings are descriptive, with separate assertions on archive contents, ordering and selection.

Append `--models` to test the running launcher's model choices in Power-Ups / Models and Home search with simulated keys. Append `--movie` to check automatic zoom expansion and restore from Machines, Alternate Display, PNG capture, multi-file navigation, paired files, forward playback ranges and MP4 frame order across cycles. The movie check requires WebGL and H.264 encoding support. The browser test blocks file downloads.

Use `--generations --isolated` for just the MP4 import tests. They use synthetic single points in PDB and CIF files with batch sizes of 1, 2, 50, 1,000 and 1,001. The checks verify one MP4 per export, its sample count, duration and both ends of the browser preview. A separate WebCodecs decoder reads every encoded sample. These checks require H.264 encoding and decoding support.
