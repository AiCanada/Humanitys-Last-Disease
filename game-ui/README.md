# PROJECT H.U.M.A.N tactical interface

Run the launcher from the repository root in the same Python environment that runs `human`. The configured WSL environment uses this command.

```bash
.venv/bin/python -B game-ui/serve.py
```

Open [Home](http://127.0.0.1:4174/) in your browser. Use `--port` if that port is occupied. Stop the launcher with Ctrl+C.

A separate desktop icon does the same launch. From the repository root:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\Install-GameUIShortcut.ps1
```

**Game UI** opens the existing page when this checkout’s server on port 4174 has an active connection or child process. Otherwise it stops idle Game UI servers for this checkout in the selected WSL distribution and starts a fresh one. Busy servers on other ports stay running. The launcher checks the page before opening it and leaves unrelated programs and checkouts alone. Closing the shortcut window leaves the server running. `-Remove` deletes the Game UI icon.

## Landing page

Home defaults to the dark game theme. The half-circle button beside the session indicator switches to the original application's light colors. The browser remembers this choice locally.

Use **Browse by page** to list the controls for any of the 14 tool pages. **All controls** groups them by page. Type in **Find an option** to narrow the list. Some choices appear only when relevant, such as the frame selector for a file with multiple models.

Choose a tool by name to work directly on Home. Switch tools with the dropdown or return to the list with **← All** or Escape. Choose **↗** to open a dedicated tab. Both views share the same controls, selections, and unsaved form values. The header arrows revisit previous panels, including tools opened inside Home. Returning to a panel does not repeat an export or reopen a file picker.

**Run from any page** stays at the top of every page. **Generations per structure** is the generation page's count: each selected structure is generated that many times. The default is 1. **Generation checkpoint** switches between Original RFD4 and Modified Low Toxic. Modified Low Toxic is available when the launcher was given a checkpoint file with `--modified-ckpt`. Select Proteina, geometry refinement, diversification, sequence redesign, any screens, any refolds, any results-page action, and any validation check, then **Run selected**. Screening can select every installed screen or the recommended ones for the saved run. These controls stay hidden when the server has no run controls.

The four quick actions sit above **Find an option** on Home at all screen sizes. Power-Ups remains available through the tab rail and the Home directory.

- **Open** chooses one or more local structure files.
- **PNG** downloads an image of the current 3D view.
- **Record MP4** starts a clip with the selected motion and duration. The default is a six-second turn.
- **Create PDF** uses the existing report maker with the selected runs and layout. The number shows how many runs are selected. The newest saved run is selected initially.

While an export is running, its shortcut shows progress when pressed. When the file is ready, the shortcut downloads it and returns to its original action. To adjust settings or download the last export again, open Dynamic Viewer or PDF Report on Home.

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
| [Disease](http://127.0.0.1:4174/#disease) | Open the disease panel inside this page: disease or biological condition, catalog, longevity search, PDB or CIF upload, structure-ID CSV, pathway search, mechanism of action, and generation. The browser stays on this address. The saved-disease list remains below it. |
| [Structures](http://127.0.0.1:4174/#structures) | Filter by source, open files or folders, or drop PDB and mmCIF files on the viewer. Use the arrows to step through local files. Clearing the browser list leaves the files on disk. |
| [Atomic View](http://127.0.0.1:4174/#viewer) | Choose a representation or coordinate model. For annotated structures, show atoms, ribbons or both and switch ribbon colors. Adjust rotation, overlays and framing. |
| [Dynamic Viewer](http://127.0.0.1:4174/#dynamics) | Set the camera angle, step through models, play once or continuously at 1–60 fps, or export an MP4. |
| [Manual Edits](http://127.0.0.1:4174/#edits) | Click atoms to add or remove visual highlights, change their color, undo or clear them. |
| [Screening](http://127.0.0.1:4174/#screening) | Inspect saved screening records and select previews for printing or saving as a PDF. |
| [Refolding & Confidence](http://127.0.0.1:4174/#refolding) | Open saved refolding records and confidence tables. Include checked previews in the same printout. |
| [HUMAN Protocol](http://127.0.0.1:4174/#human) | Review a saved protocol record or open a local report. |
| [Longevity / Anti-aging](http://127.0.0.1:4174/#longevity) | Search saved and local structures, open PDB or mmCIF files, and tick multiple files for a viewing shortlist. Choose a filename to preview it without changing the current saved run. Collapse **Structures** to browse the 100 references and export selected citations. Structure and citation selections are independent. |
| [Generation Results](http://127.0.0.1:4174/#results) | Browse a run’s saved reports by type or filename. Find runs by name, disease or target. Filter by binder kind, sort by date, name or disease, and use the filtered list for a PDF. |
| [PDF Report](http://127.0.0.1:4174/#pdf) | Filter archived runs, select matches and create a PDF with the original program’s report builder. Choose Review or Classic layout and optionally include the default benchmarks. |
| [Model](http://127.0.0.1:4174/#model) | Inspect the configured checkpoint and save research model defaults. |
| [Power-Ups](http://127.0.0.1:4174/#power) | Add, edit or remove provider keys in the project's encrypted local store. |
| [Machines](http://127.0.0.1:4174/#machines) | View local system information, filter known SSH hosts and explore a local folder you choose. Search filenames in nested folders and tick files to list their relative paths. The explorer uses filenames and sizes only. Close the folder to clear the list. |

The main view starts with the project’s calmodulin example in **Alternate Display**. It uses the original viewer’s 3Dmol library, atomic colors, lighting and ribbon renderer. Archive structures use the program’s display annotations. Files selected in the browser use local 3Dmol parsing and atomic colors. The synthetic cage remains available in Atomic View.

On desktop, select **Expand across page** (diagonal arrows beside **Full screen**) to draw the structure over the entire page while keeping the browser window and Home controls available. Zooming past the center column on Home also expands the viewer. Move the pointer to a panel to use it. Press **Escape** or select **Restore viewer size** to return. **Full screen** remains a separate control. Both enlarged views fit the structure to the window as it rotates.

The local file list lasts until you clear it or reload the page. You can add more files without replacing the list. The interface imposes no file count limit. Browser memory and the per-file size limit still apply.

To make a video, choose a complete turn or frame playback in Dynamic Viewer. Frame playback requires a file containing multiple coordinate models. The selected model stays in sync with Atomic View. Choose 1–4 cycles within a clip of 1–30 seconds. The preview can repeat indefinitely. Keep the tab visible during export. The browser encodes the MP4 locally at 720 × 720 and 24 frames per second. A browser with WebCodecs H.264 encoding support is required. Rendering can take longer than the finished clip.

Manual highlights are temporary. They clear when changing models or frames and leave coordinates and model inputs unchanged. Analysis tabs read saved outputs. **Run from any page** is where a run starts, on every page. **Generation checkpoint** chooses Original RFD4 or, when a checkpoint file was given to the launcher, Modified Low Toxic. Select Proteina, refinement, diversification, sequence redesign, any screens, any refolds, any results action, and any validation check, then **Run selected**. **Generations per structure** is a positive whole number, default 1. Each selected structure is generated that many times. Proteina writes that many designs into `home-proteina` inside the selected saved run. Refinement and sequence redesign start from the one generated structure in that run. Each selected screen, refold, results action, or validation check runs that one method. The status stays on Running until each execution reports back. Saved text previews are limited to 96 KiB and CSV previews to 50 rows. Local text reports of up to 2 MiB can be opened in the browser.

### AI search

Open **AI search** at the bottom of the page, choose a configured provider, and type or paste your prepared message. **Send** shares that message with the chosen provider and shows its reply in the panel. The model shown alongside the provider comes from **Model**. Keys come from **Power-Ups** or the launcher's environment and stay on the server.

Use **Prepared or saved message** to load either LLM search from the choose-structures page. The first finds structures the program search missed. The second is the ranking message already used just before generation: **Research: All found structures by highest value targets for generation**. Replace `[All found structures]` with every structure that page found. Fill in the other bracketed fields before sending. To reuse your own text, choose **Save message**, give it a name, and select it from the dropdown later. Saved messages stay in this browser, with credentials and personal paths removed before saving.

The third prepared message, **Rank all found structures by evidence quality**, reviews the records you paste into the composer. Include the reported method, validation, coverage, and source when available. The review explains each placement and flags records with missing or incomparable evidence.

The message can contain up to 12 KB of UTF-8 text within the request size limit. Closing the panel keeps your draft and last reply in the current tab. Reloading clears both.

Drag the diagonal arrow at the top of the panel to resize, or focus it and press the arrow keys. The double chevron in the header maximizes or restores the panel. Escape closes it.

### Reading reports

In Generation Results, choose **All saved reports** to browse the selected run’s files across categories. A PDF downloads directly. Text reports open in the viewer. You can also open multiple local reports at once. The arrows and file selector switch between reports in the same list.

The viewer shows regular CSV and TSV files as tables with 50 rows per page. The filter searches the entire available table, including rows on other pages. Switch to **View text** to read the original lines. Irregular tables and tables over 1,024 columns open as text. Archived CSV previews contain at most 50 rows. A notice identifies a limited preview when more rows exist on disk.

### PDF selection

For a list of saved previews, check individual files in Screening and Refolding for the same saved run. **Print selected / Save PDF** opens the browser print dialog. The document contains just those redacted previews, with the reader’s 96 KiB text and 50-row CSV limits. Refreshing the archive or changing the saved run clears these checkboxes. Use the separate **PDF Report** tab for the original report builder.

**Use matches for PDF** in Generation Results replaces the PDF selection with all matching saved runs and opens the PDF form for review. It does not create a document automatically.

**Follow the current saved run** starts on. Choosing runs manually turns it off, so changing tabs, browsing a different run or refreshing the archive preserves your selection. Turn it on again to use the current run.

In PDF Report, **Select matching** and **Deselect matching** apply to the filtered list. Selections outside the filter are counted and retained. **Select all** and **Clear all** apply to the whole archive. Choose **Create PDF report**, then **Download PDF**. The server renders in memory and leaves the run directory unchanged. Check the PDF before sharing, as the original renderer can include sequences and detailed results.

### Archive and file limits

Refresh from Disease, Structures or Results reads the archive. **Run selected** writes into the selected run from whichever page is open: Proteina adds `home-proteina`, a results action that produces text adds `home-results`, and each selected screen, refold, or validation check writes that method’s result. The structure index covers up to 160 files in `disease_runs/generations/` plus the project example. The viewer accepts up to 12 MiB per file. Local files must be uncompressed. Results lists runs even when none of their structures are in the index.

The viewer assets are served from the checkout. The settings endpoints are restricted to the loopback origin used by this launcher.

## Checks

Run the server tests from the repository root. They use a temporary key store.

```bash
.venv/bin/python -B -m unittest discover -s game-ui -p 'test_*.py' -v
```

With the launcher running, test desktop and phone navigation using Node 22 or later and an existing Chromium browser. The test uses a temporary profile, stubs AI provider requests, and allows only local GET requests to reach the launcher.

```bash
node game-ui/smoke.mjs "$CHROME_BINARY" 4174
```

Append `--movie` to check Alternate Display, PNG capture, multi-file navigation, frame selection, a three-second MP4 and a one-second clip with two cycles. This extra check requires WebGL and H.264 encoding support. The browser test blocks file downloads.
