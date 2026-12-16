# PROJECT H.U.M.A.N tactical interface

Run the launcher from the repository root in the same Python environment that runs `human`. The configured WSL environment uses this command.

```bash
.venv/bin/python -B game-ui/serve.py
```

Open [Home](http://127.0.0.1:4174/) in your browser. Use `--port` if that port is occupied. Stop the launcher with Ctrl+C.

## Landing page

Home defaults to the dark game theme. The half-circle button beside the session indicator switches to the original application's light colors. The browser remembers this choice locally.

Choose a tool by name to work directly on Home. Switch tools with the dropdown or return to the list with **← All** or Escape. Choose **↗** to open a dedicated tab. Both views share the same controls, selections, and unsaved form values.

The quick actions are in the bottom bar on desktops and above the Home search field on phones.

- **Open** chooses a local structure file.
- **PNG** downloads an image of the current 3D view.
- **Record MP4** starts a clip with the selected motion and duration. The default is a six-second turn.
- **Create PDF** uses the existing report maker with the selected runs and layout. The number shows how many runs are selected. The newest saved run is selected initially.

While an export is running, its shortcut shows progress when pressed. When the file is ready, the shortcut downloads it and returns to its original action. To adjust settings or download the last export again, open Dynamic Viewer or PDF Report on Home.

Press `/` to find an option or provider. Use Shift+Enter for the first result on Home or Enter for its tab. With a tab focused, use Up, Down, Home or End. Escape closes the panel from the main list. Each tab has a bookmarkable address and works with browser Back and Forward. On phones, use the double chevron to expand or shrink the panel.

| Tab | Available options |
| --- | --- |
| [Home](http://127.0.0.1:4174/#home) | Start Proteina, any listed screen, or any listed refold for the saved run selected in Generation Results. Search the workspace, check library counts, or return to the synthetic cage. |
| [Disease](http://127.0.0.1:4174/#disease) | Find a saved disease and select a target to see its structures. |
| [Structures](http://127.0.0.1:4174/#structures) | Search the archive or open a local PDB or mmCIF file or folder. Local files stay in the browser for the current page session. |
| [Atomic View](http://127.0.0.1:4174/#viewer) | Choose a representation, adjust rotation, toggle overlays, reset the view and review keyboard controls. |
| [Dynamic Viewer](http://127.0.0.1:4174/#dynamics) | Rotate the camera, play available coordinate frames or export an MP4. |
| [Manual Edits](http://127.0.0.1:4174/#edits) | Click atoms to add or remove visual highlights, change their color, undo or clear them. |
| [Screening](http://127.0.0.1:4174/#screening) | Inspect the selected run’s saved screening record. |
| [Refolding & Confidence](http://127.0.0.1:4174/#refolding) | Open saved refolding records and confidence tables when present. |
| [HUMAN Protocol](http://127.0.0.1:4174/#human) | Review a saved protocol record or open a local report. |
| [Generation Results](http://127.0.0.1:4174/#results) | Search saved runs by name, disease or target. Filter by binder kind and open the files for a run. |
| [PDF Report](http://127.0.0.1:4174/#pdf) | Create a PDF from selected archived runs with the original program’s report builder and renderer. Choose Review or Classic layout and optionally include its default benchmarks. |
| [Model](http://127.0.0.1:4174/#model) | Inspect the configured checkpoint and save research model defaults. |
| [Power-Ups](http://127.0.0.1:4174/#power) | Add, edit or remove provider keys in the project's encrypted local store. |
| [Machines](http://127.0.0.1:4174/#machines) | View local system information and filter known SSH hosts without connecting. |

The main view starts with the project’s calmodulin example in **Alternate Display**. It uses the original viewer’s 3Dmol library, atomic colors, lighting and ribbon renderer. Archive structures use the program’s display annotations. Files selected in the browser use local 3Dmol parsing and atomic colors. The synthetic cage remains available in Atomic View.

To make a video, choose a complete turn or frame playback in Dynamic Viewer. Frame playback requires a file containing multiple coordinate models. Keep the tab visible during export. The browser encodes the MP4 locally at 720 × 720 and 24 frames per second. A browser with WebCodecs H.264 encoding support is required. Rendering can take longer than the finished clip.

Manual highlights are temporary. They clear when changing models or frames and leave coordinates and model inputs unchanged. Analysis tabs read saved outputs. Home is where a run starts: **Start** beside Proteina generates into `home-proteina` inside the selected saved run, and **Start** beside each screen or refold runs that one method on the same run. The button stays on Starting until the execution reports back. Saved text previews are limited to 96 KiB and CSV previews to 50 rows. Local text reports of up to 2 MiB can be opened in the browser.

Select one or more runs in PDF Report and choose **Create PDF report**, then **Download PDF**. The server renders in memory and leaves the run directory unchanged. Check the PDF before sharing, as the original renderer can include sequences and detailed results.

Refresh from Disease, Structures or Results reads the archive. A Home start writes into the selected run: Proteina adds `home-proteina`, and a screen or refold writes that method’s result. The structure index covers up to 160 files in `disease_runs/generations/` plus the project example. The viewer accepts up to 12 MiB per file. Local files must be uncompressed. Results lists runs even when none of their structures are in the index.

The viewer assets are served from the checkout. The settings endpoints are restricted to the loopback origin used by this launcher.

## Checks

Run the server tests from the repository root. They use a temporary key store.

```bash
.venv/bin/python -B -m unittest discover -s game-ui -p 'test_*.py' -v
```

With the launcher running, test desktop and phone navigation using Node 22 or later and an existing Chromium browser. The test uses a temporary profile and allows only local GET requests.

```bash
node game-ui/smoke.mjs "$CHROME_BINARY" 4174
```

Append `--movie` to check Alternate Display, PNG capture and the duration and dimensions of a three-second MP4 in the browser. This extra check requires WebGL and H.264 encoding support. The browser test blocks file downloads.
