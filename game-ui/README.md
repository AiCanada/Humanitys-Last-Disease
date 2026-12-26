# PROJECT H.U.M.A.N tactical interface

**The standalone desktop UI is deprecated.** The Human shortcut, `human`,
`human --ui`, prefilled interactive launches and direct validation windows
use Game UI in this checkout. Existing shortcuts pointing to
`scripts\Start-Human.ps1` pick up the change on the next launch.

On Windows the shortcut opens a dedicated Chrome or Edge window and requests the high-performance GPU.
The window remembers its own preferences, separate from regular browser tabs. No Windows graphics
settings change. For the usual browser profile and its GPU choice, run
`scripts\Start-GameUI.ps1 -UseDefaultBrowser` or open the local URL directly.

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
.venv/bin/python -B game-ui/serve.py --port 4176
```

Ports 4174 and 4175 are reserved for another program. Do not start, restart, or stop this interface on either port.

Open [Home](http://127.0.0.1:4176/) in your browser. Pass `--port` with another free port when 4176 is occupied. Stop the launcher with Ctrl+C.

A separate desktop icon does the same launch. From the repository root:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\Install-GameUIShortcut.ps1
```

**Humanity's Last Disease** does not bind, restart, or stop ports 4174 or 4175.
Those ports are reserved for another program. The Windows launcher starts on
4176 unless `-Port` names another free port. An explicit `-Port` of 4174 or
4175 is refused. A compatible busy server on the selected port is reused. The
launcher verifies the running server and page before opening the browser. It
leaves busy instances, other programs and unrelated checkouts alone. Closing
the shortcut window leaves the server running. `-Remove` deletes the
Humanity's Last Disease icon.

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
| [Home](http://127.0.0.1:4176/#home) | The same run controls as every other page, plus search, library counts, and the synthetic cage. |
| [Disease](http://127.0.0.1:4176/#disease) | Open the disease workflow for a disease or biological condition, local catalog, PDB or CIF upload or structure-ID CSV. To search saved runs by disease or target, choose **Disease archive** on Home. |
| [Longevity / Anti-aging](http://127.0.0.1:4176/#longevity) | Open Life Extensions/Longevity Search and review matched studies. The reading list appears only on the first page, where you can browse the 100 references and export selected citations. Use the **Structures** tab to preview saved and local files. |
| [Atomic Viewer](http://127.0.0.1:4176/#viewer) | Choose a coordinate model, open **Views** for representations, colors, lighting, camera and PNGs, or use **Edit Structure** to work on a copy in the same scene. |
| [Forward Simulation / iid / MP4](http://127.0.0.1:4176/#dynamics) | Work with the simulation controls, play a saved frame range or a pair of structures, and export one MP4 from many files. |
| [Manual Edits / Hotspots](http://127.0.0.1:4176/#edits) | Edit a working copy, manage workflow hotspots or switch to viewer highlights. Returning to **Edit Structure** resumes a paused edit. |
| [Structures](http://127.0.0.1:4176/#structures) | Set workflow directories and search output files. Under **View structures**, filter by source, open files or folders, or drop PDB and mmCIF files on the viewer. Use the arrows to step through local files. Clearing the browser list leaves the files on disk. |
| [Generation Results](http://127.0.0.1:4176/#results) | Browse saved reports by type or filename. Print screening and refolding previews together. Find runs by name, disease or target. Filter by binder kind, sort by date, name or disease, and use the filtered list for a PDF. |
| [Wet Lab Handoff / PDF reports](http://127.0.0.1:4176/#pdf) | Set up a generation PDF for Disease or Longevity, download reports from saved runs, and review a shortlist for laboratory delivery as a ZIP with an editable Excel submission. |
| [Power-Ups / Models](http://127.0.0.1:4176/#power) | Edit binder settings, review the generation model, set research defaults, manage encrypted API keys and add custom models. |
| [Machines](http://127.0.0.1:4176/#machines) | Set where the Disease workflow runs, choose worker limits, search known SSH hosts and view local system information. The separate local file explorer lists names, sizes and relative paths for a folder you choose. Close the folder to clear the list. |

The main view starts with the project’s calmodulin example in **Default**. It retains the original atomic colors and uses the available display annotations for ribbons. Files opened locally are parsed in the browser. The synthetic cage remains available in Atomic Viewer.

After a run, Results starts with **Ribbons and atoms** and **Structure role**. In the combined preview, gray ribbons and carbon atoms mark the original structure. Dark green marks the binder. Other carbon atoms are orange. The rest of the elements retain their individual colors. Choose **Display** to isolate one layer, or **Color structures by** to see secondary structure. When a ribbon is unavailable the atoms remain visible.

**Edit Structure** carries the role colors into the working view and its image key. A file opened from a run in **Structures** may have only chain IDs. In that case a multichain file starts in **Chain colors (default)** with its actual IDs in the key. This display setting leaves the source file unchanged.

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
The [interface review](PROGRAM_REVIEW.md) covers both workflows, the
structure editor, graphics quality, mobile behavior and remaining gaps.

### Structures Directory

Open **Structures** (tab 07) before starting the Disease workflow or while on its first page. The tab keeps your choices as you switch panels. Choose **Disease workflow** to return to the form. Later workflow steps lock the destination paths.

- **Output directory** defaults to the project's `disease_runs` folder. Type a path or select a folder. The app shows complete paths and accepts Windows drive paths when running under WSL.
- **Download directory** follows the output folder until you enter another location. Select **Same as output** to link them again.
- **Generation archive** shows where finished generations are grouped by disease and target. It follows the output folder and reuses an existing `generations` suffix.
- **Search files** matches part of a file or folder name, including nested matches. Clear the search to list the current folder. The list shows up to 40 matches. Choose **..** to move up or a file to select its containing folder.
- Expand **Saved results from previous runs** to read reports for that folder. Browsing does not create directories, move files or start a job. Collapse **Structures Directory** to go straight to the viewer and structure library.

### Views, lighting and PNGs

Open **Views** in Atomic Viewer or in the editing panel. Changing a view, light or color keeps the current camera and leaves the edit history alone.

| View | What it shows |
| --- | --- |
| Default, Automatic | Default shows the atomic detail and available ribbons. Automatic chooses a cartoon for a large protein or ball and stick for a smaller structure. |
| Ball & stick, Licorice, Space filling, Wireframe | Four levels of atomic detail, from fine bonds to full spheres. |
| Cartoon, Ribbon, Backbone, Ribbon + atoms | Trace the structure or show the trace together with the atomic layer. Views that require a backbone are disabled when it is unavailable. |
| Molecular surface, Transparent surface, Surface mesh, Cutaway | Inspect a solid shell, adjust its opacity, see the triangulation or move the section through the model. The atoms remain visible while a surface builds. |
| Selection focus | Emphasize the selection, its residue and bonded neighbors against a muted structure. Use **Focus** to center the camera. |
| Original vs edited | Compare a working copy with its original. Adjust the original’s opacity, toggle displacement arrows and read the edit counts and largest movement. **Simplify unchanged atoms** reduces visual clutter. **Fit changes** frames the changed sites. **Fit all** includes both visible versions. |

**Color by** offers the original palette, element, chain, secondary structure, residue order, B-factor, occupancy, a single custom color and, during editing, edit status. Residue order runs separately along each chain in file order. B-factor and occupancy use values from the displayed model. Gray marks unavailable values.

For residue order, B-factor and occupancy, choose **Classic**, **Viridis**, **Inferno** or **Grayscale** under **Color scale**. **Reverse colors** flips the mapping in the scene and key together. A constant or missing numeric field has no gradient. **Show color key** puts the legend on the canvas. A compact key keeps the model visible on small screens.

Choose **Scientific**, **Studio**, **Gallery**, **Softbox**, **Bounce**, **Daylight**, **Dramatic** or **Illustration**. In **Lighting & background**, check the active WebGL version, lighting mode and GPU name when the browser provides it. The name stays on the device.

The viewer requests high-performance WebGL 2 first. The browser chooses the adapter. **Advanced lighting** starts automatically on supported hardware. Adjust light direction, key, fill, rim, gloss, exposure, contact shadows, indirect light, ambient occlusion, outline and depth shading. **Surface finish** offers Classic, Satin, Porcelain, Metallic and Unlit. WebGL 1 uses standard 3Dmol materials with depth shading, outlines and background color.

**Softbox** uses a satin finish and projected shadows. Adjust **Cast shadows** for strength and **Shadow softness** for the edge. Opaque objects can cast shadows from outside the camera frame. Shadows appear at rest and in PNG exports. Cutaway, Unlit and movement skip this pass. If the browser cannot create a shadow map, the other lighting controls remain available.

**4× smoothing** combines four slightly offset samples after the camera stops. A new gesture cancels this work. Results previews also support smoothing, including around pinned labels. **Bounce** adds a screen-space approximation of reflected light at rest and in smoothed exports. On a touchscreen, drag across a slider to adjust it or swipe vertically to scroll.

On a transparent surface, **Blend overlapping layers** combines multiple visible layers while keeping solid objects opaque. The weighting approximates the color of overlapping transparent surfaces. If the graphics driver cannot provide the required buffers, the viewer shows the front surface and reports the limitation.

**Camera** offers seven orientations and perspective or orthographic projection. In orthographic mode **Show scale bar** adds a length reference in ångströms that updates with zoom. Perspective has no single length scale across depths.

Tap an arrow under **Camera → Pan** to move the structure across the screen. With the drawing focused, **Shift** plus an arrow key does the same thing. Each step moves the view by one eighth of its shorter side. At high magnification the camera limits the pan to keep part of the structure visible.

Tap **X**, **Y** or **Z** on the orientation guide below the structure to look along that axis. Tap the same letter again for the opposite side. The filled letter shows the current direction, for example **+X** or **−X**. These controls pause rotation and keep the current magnification. During editing, they turn the camera without changing the selection or undo history. The handles attached to the selection still move it.

Use **Store A**, **Store B** or **Store C** to bookmark an angle and its framing. **Recall** restores the camera, zoom and projection with your current colors and style. Recall leaves your selection and edits alone. **Clear** frees a slot. Bookmarks carry from Atomic Viewer into the main editor and survive a pause. They clear when you finish editing, open a different file or reload the page.

**Saved styles** has four slots. Choose **Save style** in an empty slot, then **Apply style** to reuse that appearance. **Previous style** switches back and forth for comparison. **Clear** asks before freeing a slot. The browser keeps the view, color, lighting and display options for this site. Files, images, camera, selection, edits and export settings stay out of the saved style. When persistent storage is blocked, temporary styles last in the current page only.

**PNG export** uses the viewport size or a longest edge of 2,048 or 4,096 pixels. Transparent backgrounds and annotations are independent options. Annotations include the legend, any displayed measurement and the enabled orthographic scale bar. The editing handles stay out of the image.

On supported WebGL 2 devices, **16× smoothing for PNGs** improves fine lines using extra graphics memory during export. If the driver refuses the buffer, the viewer reports the fallback and the sample count used. This setting adds no work during editing.

Surface mesh and Illustration line widths scale with the output size. **Current view** keeps the canvas shape and zoom. Choose **Fit structure**, square, landscape (16∶9), portrait (4∶5) or vertical (9∶16) to frame the whole structure at the current angle without moving the live camera. The optional 300 or 600 ppi setting records the intended print size in the PNG. Changing this setting alone leaves the pixels unchanged.

Choose **Preview PNG** to inspect the image at 100%, drag to pan or check a transparent edge against a different background. **Pin as A** holds a reference image in memory. Close the preview, change the view or working copy, then choose **Match camera** under PNG export to reuse the framing. Open **Preview PNG** again to move the divider between A and B. **Save pair** exports both images side by side at their original pixel sizes. Clear the pin with **Remove pin**. Save important references before switching files or leaving the editor.

**360° export** records a complete turn at 24 frames per second without editing handles or labels. Choose MP4 for a compact clip or **Animated PNG** for lossless frames and optional transparency. Choose **Create preview**, then inspect the result before saving. The camera returns to its starting position after capture or cancellation. Animated PNG has a 128 MiB limit. Use a smaller square size or a shorter duration if a clip exceeds it. MP4 sizes depend on the encoder. **High detail** uses a higher bitrate where available. The phone encoder uses 720 × 720 pixels.

### Edit Structure in Atomic Viewer and Results

Choose a coordinate model, then **Edit Structure** in the viewer or under a disease, complex or binder preview. The desktop pauses rotation, shows a working copy on the main canvas and opens **Manual Edits / Hotspots → Edit Structure**. Results opened outside the desktop has its own editor with the same tools.

Leaving the editing panel pauses editing and keeps the working copy visible. Return to **Edit Structure** to resume with the same selection and undo history. Choose **Finish** to view the saved copy in the main viewer or **Discard** to restore the original. With unsaved changes you can save a copy, keep a local draft when available, discard the changes or cancel and continue editing. The original file and run stay unchanged.

In **History & Save**, use the slider or the step list to choose a point in the edit history. Choose **Go to step** to apply it. Step 0 is the original. Beyond 250 actions, enter the step number directly. You can return to later actions until you make a new edit.

Dragging temporarily reduces display resolution. Switching tabs, losing pointer capture or losing the graphics context cancels an unfinished drag. When the view returns, the editor keeps completed edits, selection and history.

For an optional checkpoint, open **Local recovery** and choose **Enable for this edit**. You can also enable recovery for future edits in this browser. Wait for **Up to date** after a change. **Keep draft** at Finish waits for a confirmed local write. If that fails, the editor stays open. Reopen the same file, model and subset in the same browser profile on the same site and choose **Restore draft**. This restores the selection, undo and redo history, camera and display settings. Restoring claims the draft for that window. A different window with older edits can still save a separate copy. Saving or discarding removes the corresponding recovery draft. Browser storage can be cleared, so keep a separate backup.

**Download draft** in **Local recovery** makes a portable `.human-draft.json` file after the first edit, even with browser recovery off. Keep the original document separately. The unencrypted draft contains changes, history, selection and view settings. On the other computer or browser address, open the same original document, model and subset, then choose **Open draft file**. The editor checks the file before asking to replace an existing working copy. This does not claim a separate browser draft. Draft files are limited to 32 MiB and require localhost or a secure browser connection.

Browser storage belongs to the exact address, including the port. Before changing addresses, save a copy or download a draft from the original session. If an older session lacks the draft controls, save or download the working copy before closing it. Its undo history stays in that browser. Never start the launcher on ports 4174 or 4175 to look for an old draft.

1. Choose **Select by** and click an atom. Use **Shift** to extend a selection or **Multiple atoms** to pick in order. Two, three and four atoms give a distance, bond angle and torsion respectively. **Segment** selects a continuous run of the same secondary structure or an inserted fragment.
2. Drag the XYZ handles, choose **Move** to drag freely or enter coordinates in ångströms and choose **Set position**. With a group selected this moves its center. **Rotate** accepts a named axis or custom direction and an angle in degrees. **Camera** orbits the view. **Focus** frames the selection or placement preview.
3. Use **Add atom** or **Edit atom** for identity and residue changes. Pick two atoms to set a single, double or triple bond or remove the bond. **Delete** also removes the selected atoms’ connections.
4. **Insert Structure** previews an alpha helix, coil, beta strand or sheet. Adjust the size, placement and orientation before inserting. Use a standard residue or enter one-letter codes. A sheet accepts one strand’s sequence or the entire sheet in strand order. To attach a fragment, select the terminal residue first. The editor reports an ambiguous or incomplete attachment site.
5. To resize a fragment during the session, select one of its atoms and choose **Insert Structure → Resize selected structure**. Surviving atoms keep their manually edited bonds. If shrinking the fragment would delete an atom connected to another structure, review the link and remove it first.
6. Each drag, insertion or resize counts as one action. Use **Ctrl+Z** and **Ctrl+Y** for undo and redo. **Esc** cancels a drag or preview. **Reset** can be undone. **Discard** ends the edit history and restores the original.

Geometry warnings are local estimates. They never move atoms automatically. Templates include heavy atoms and their connections. Energy and stereochemical validation are unavailable.

**Download PDB** and **Download mmCIF** work in the browser. PDB has fixed column widths and rounds coordinates to 0.001 Å. Use mmCIF for full coordinate precision, longer identifiers and source mmCIF annotations. Regular downloads include the other models and chains. **Download edited binder only** checks the registered binder chains with the Results service.

The browser can cancel a download after the editor prepares it. Check your downloaded copy before closing. The editor keeps the unsaved warning until the service confirms a save or you discard the changes.

**Save to Structures** asks for a copy name and format. **Save copy** sends the edited document to the connected service. Locally opened files stay in the browser until this step. The service creates a new file under `disease_runs/edited_structures/` and refuses overwrites. Choose **Structures → Show structures from → Edited structures** and search by name. Saved copies have a 12 MiB limit per file and do not count against the generated-run index.

In [standalone Android](../Cell/android/README.md#edited-structures-on-the-phone), the confirmation identifies an on-device copy. The phone library remains available if the archive service is offline. Tap the download arrow next to a saved copy to back it up before clearing the app's storage.

The editor writes standard `CONECT` or `_struct_conn` records. H.U.M.A.N also reads `REMARK 950 HUMAN BOND` in PDB and `_human_bond` in mmCIF. These records preserve model-specific bond orders and explicit removals when a reader would infer a link by proximity. Other viewers may ignore these extensions.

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

### Kinases in Choose structures

Before the first checklist opens, the workflow looks up the original proteins in [AlphaFold Kinome](https://alphafold.ebi.ac.uk/api-docs). It uses exact UniProt accessions and reports rows it cannot resolve. Uploaded filenames and structure titles stay out of this lookup. Newly found kinases do not start another search.

For each high or very high confidence site, the table shows up to three predicted upstream kinases. Each protein retains up to ten distinct kinases, ranked by their best score across sites. Positions use UniProt numbering. A phosphorylation prediction does not establish binding to the displayed structure.

When these limits remove scores, the review compares the retained counts with the valid results before filtering. For example, **Kinases retained 8 of 372** means eight distinct kinases remain from 372 scored for that substrate. **Scores retained 9 of 1116** counts each site and kinase pair once. Zero scores count toward the total. Duplicate records, repeated structures and invalid scores do not inflate it. An incomplete lookup can still show the valid subset.

Select **Kinases (AlphaFold Kinome)** to include up to 20 matching experimental PDB rows per kinase. A successful search with no PDB hits triggers an exact AlphaFold DB model lookup. **Predicted structures** controls whether those models appear. A row shared with **Proteins** keeps its number and is selected once.

The run saves settings, retrieval time, predictions, matched row numbers and lookup problems in `alphafold_kinome.json`. Match the numbers to `returned_structures.json`. The `filtering` section records counts for substrates affected by either limit. The `row_keys` list ties each position to its structure, accession and source. If rows move or change identity, the checklist hides the mismatched evidence table. Appending rows and sorting the display preserve the matches. [AlphaFold Kinome data](https://www.alphafold.ebi.ac.uk/download) are licensed under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

To refresh a saved checklist, run `human --ui --structures-json previous/returned_structures.json --out-dir refreshed` with your own input path and a fresh output folder. Choose **Search structures**. The workflow keeps saved row numbers, appends new discoveries and clears the Kinases label from rows without a current verified match. An empty result keeps every structure.

Each saved row records whether it was an original input in `kinome_input`. This flag takes precedence over the companion file. For older lists, keep the original `alphafold_kinome.json` beside the checklist so the workflow can recognize original proteins that also matched as kinases.

Older searches without row keys rely on the saved row order. The loader ignores evidence that conflicts with a saved row number, structure selector or known protein accession. It also checks the accession in an AlphaFold model ID, including the isoform, even when the row uses an alias. Without matching evidence or an explicit flag, the workflow skips rows already labeled Kinases when refreshing predictions.

During automatic hotspot review, each matching card shows its role in the current Kinome search. A substrate gets separate counts of distinct phosphorylation sites and candidate kinases. A predicted kinase gets its own accession. A protein can have both roles. An incomplete lookup is labeled separately from a search with no qualifying predictions.

The reported sites belong to the substrate. Kinome cannot establish a binding hotspot, so its predictions do not select or rank sites, resolve competing recommendations, or change manual choices. The review reuses the checklist results without sending another query.

### Life Extensions/Longevity Search

Open **Longevity / Anti-aging** (tab 03) and choose **Open longevity workflow**. Opening the workflow leaves the search idle.

1. Optionally add PDB or CIF files, upload an ID CSV or enter IDs. Review **More workflow settings** and use the **Structures**, **Power-Ups / Models** or **Machines** tabs to change the shared settings.
2. Choose **Search structures**. The search uses the Longevity collection and any files you added. The Disease name and catalog stay out of this submission.
3. Expand the recommendations and matched studies above the results. Change the research question to filter the reviews. A study link opens the relevant paper in the same tab.

Use **Open disease workflow** in tab 02 and **Open longevity workflow** in tab 03 to work in both at once. Switching tabs preserves each open form, including unsent entries and file selections. Shared tools follow the active workflow. Closing one workflow leaves the other open.

During initial setup, **Switch to Disease** moves the current Longevity draft to Disease if that workflow is unused. If Disease is already open, the shortcut returns to its existing form. A Longevity retry stays with its search. Citation selections below the workflow stay independent of search uploads.

### Power-Ups / Models in tab 10

If the launcher cannot load the model list, choose **Retry loading settings** or reopen this tab. Both menus keep your draft if a save returns incomplete settings or different defaults. Check the selections before trying again.

Open **Power-Ups / Models → Binder and model** before starting a workflow, or choose **Edit in Power-Ups / Models** from Disease or Longevity setup. Old [Model bookmarks](http://127.0.0.1:4176/#model) open this section. The tab keeps the binder kind and modified checkpoint with the current draft. Choose **Manual Edits / Hotspots · 06** to set hotspots. Use the workflow link to return and check the summary. Closing the workflow clears the draft.

At final review, choose **Review in Power-Ups / Models**. The setup fields are locked and the workflow shows which checkpoint is available. Each run uses one model. If a modified checkpoint is available, you can choose between it and the original release.

**Save defaults** applies only to the research providers. It leaves the workflow draft unchanged.

Both model menus keep your selection while the local service confirms a save. If the local service fails to confirm a save within 15 seconds, the controls unlock and the status reads **Save unconfirmed**. This also applies to key assignments and custom models. The service may already have saved the change. Check the stored choices before trying again. The app clears the password field at submission and never automatically repeats a save.

**Check saved defaults** reads the latest choices without submitting the form. It updates providers you left alone and keeps your pending choices. If another window saved a different default for the same provider, the updated launcher rejects the entire batch. Compare **Saved default** and **Your choice** for each conflict. **Use saved** accepts the other window’s value. **Keep mine** leaves your choice in the draft until you save again. If a model is no longer offered, use the saved value or select another model. Older launchers can still accept ordinary saves, but both windows need an updated launcher for conflict detection.

Under **Research model defaults**, the OpenAI list includes **Astra 6.3**, **Sol 6.2** and **Astra 6.2**. **Grok 4.8** sends the model ID `grok-4.8` and requires access from the provider. You can also search Home by model name or ID. A running launcher loads new model choices on its next start.

### API keys in Power-Ups / Models

Open **Power-Ups / Models → API keys**. Select **Add API key** on the provider card, choose a model and save. Repeat for another model. Saved keys appear as `*****`. The app stores them encrypted on this computer and leaves them out of the workflow form, command, job file and research report.

Choose **Edit / remove** beside a saved key to change its assignment, replace it or remove it. Leave the password field blank to keep the existing key when changing its model. A matching key takes priority. If none matches, the provider uses an **Any model** key or its first saved key.

If an edit has no confirmation, **Check saved keys** reads the saved assignments. Escape cancels a pending check. If the list has changed, the dialog closes so you can review the current rows before editing again. **Refresh key list** retries the read without clearing the model draft or custom connection form. These checks cannot tell you which window changed a key or show its value.

The updated launcher returns a separate confirmation ID for each key edit. A missing or mismatched confirmation keeps the edit unconfirmed. If you reenter the same value, an explicit confirmation from the launcher shows **Key already up to date**.

If the encrypted store is unavailable, the app leaves its contents in place. An unrecognized file version, a missing local encryption key or an interrupted restore can cause this warning. Check that the original settings files are together, then use **Refresh key list**. Opening two windows during first setup creates one shared local encryption key.

The quick defaults and the detailed provider cards share one draft. Use **Save defaults** or **Save model defaults** to apply it. Key assignments are saved separately. Use **Disease workflow** to return to the open form. It reads saved changes when you continue.

### Custom models in Power-Ups / Models

When you add a custom server, the app checks the server address, model ID, display name and whether a key was saved. The updated launcher also identifies each add or remove request. If the reply is incomplete or belongs to another request, use **Check saved defaults** to refresh the list before trying again. Your form entries stay in place except for the password.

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

On desktop, you can also select **Expand across page** (diagonal arrows beside **Full screen**) at any zoom level. Move the pointer to a panel to use its controls. **Full screen** remains a separate control. Both enlarged views initially fit the structure to the window as it rotates.

On **Cell CPU** and **Desktop Mirror**, tap **+** repeatedly or spread two fingers to zoom up to **32×** the fitted scale. At close range the drawing can cover the tabs. The magnification stays beside the pan hint in portrait and landscape. Drag with one finger to turn the camera. Slide two fingers together or use the arrows under **Camera → Pan** to move the view. While editing, first select **Camera**.

Tap **X**, **Y** or **Z** on the compass to look along that axis. Tap the same letter to see the opposite side. The buttons accept taps around each letter and grow in close-up. To reach the tabs again, zoom back out, pin a window or choose **Restore viewer size**. Restoring the size keeps the viewing angle. **Reset view** restores the starting angle too.

The local file list lasts until you clear it or reload the page. You can add more files without replacing the list. The interface imposes no file count limit. Browser memory and the per-file size limit still apply.

For a timed video, choose a complete turn or frame playback in **Forward Simulation / iid / MP4**. Frame playback uses a multi-model file or a pair of saved structures. The selected model stays in sync with Atomic Viewer. Choose 1–4 cycles within a clip of 1–30 seconds. **Generation files** sets the duration automatically from the file count. The preview can repeat indefinitely. Keep the tab visible during export. The browser uses local H.264 encoding at 24 frames per second.

**MP4 frame size** defaults to 720 × 720. The viewer offers 1,080, 1,440 and 2,160 pixels square when the browser and encoder support them. Larger frames use more graphics memory and can take longer than the finished clip. The movie uses the current background. **4× smoothing for MP4** renders four samples for every frame and includes indirect light when selected. A surface finishes drawing before its frame is recorded. Cancelling keeps the last completed video and restores the original camera and frame.

Manual highlights are temporary. They clear when changing models or frames and leave coordinates and model inputs unchanged. The report browser in **Generation Results** reads saved outputs. **Run from any page** is where a run starts, on every page. **Generation checkpoint** chooses Original RFD4 or, when a checkpoint file was given to the launcher, Modified Low Toxic. Select Proteina, refinement, diversification, sequence redesign, any screens, any refolds, any results action, and any validation check, then **Run selected**. **Generations per structure** is a positive whole number, default 1. Each selected structure is generated that many times. Proteina writes that many designs into `home-proteina` inside the selected saved run. Refinement and sequence redesign start from the one generated structure in that run. Each selected screen, refold, results action, or validation check runs that one method. The status stays on Running until each execution reports back.

**Stop waiting** pauses local tracking. Later unsent requests stay unsent. An accepted job can still finish. Use **Check again** to resume status checks or **View other active jobs** to see receipts from other windows. A reload checks accepted jobs without resubmitting them. If the connection was lost before the service supplied a receipt, check your results before retrying.

To stop a specific job, expand **Request details**, choose **Cancel job** and check its row number, name and time. **Keep running** and Escape dismiss the confirmation. If the service does not confirm cancellation, use **Check again**.

The browser lists accepted jobs at the same address, even after a reload. If it can keep status only in this tab or until the page closes, a warning appears. Leave that tab open to keep tracking.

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

A PDF downloads directly. Text reports open in the viewer. Select **Open local reports** or drop CSV, TSV, JSON or TXT files on that control. The arrows and file selector switch between reports. Local reports stay in the browser. Files over 2 MiB require **Open large file locally** and can be up to 64 MiB.

The viewer opens JSON with additional notes in text mode so you can read the whole document. Choose **View table** for any embedded table. The text filter accepts Windows, Unix and older Mac line endings. When you create a PDF, the browser checks its type and opening and closing markers before offering the link. These checks catch empty and interrupted responses. They do not validate the document contents.

CSV and TSV tables show up to 50 rows and 16 columns per page. The filter searches the entire loaded table. Use **Next matching column** to move across wide results. Irregular tables and tables over 1,024 columns open as text.

The first saved preview is limited to 96 KiB or 50 CSV rows. For a longer CSV, choose **Read all redacted rows** to search every available row, including those beyond the preview. The archive rechecks the file and hides private fields before sending the table. This supports indexed CSV sources up to 2 MiB and redacted tables up to 8 MiB. A failed read keeps the preview open. Print previews keep their original limits.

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

For a handoff ZIP, choose the coding DNA host profile: E. coli, yeast or CHO.
Exact recombinant protein components receive a translation-checked DNA FASTA,
a linear insert GenBank record and a cloning-plan JSON. The proposed N-terminal
His6-TEV tag is part of the coding insert. The plan leaves the synthesis vendor,
vector, assembly method and junctions for laboratory review; the ZIP records
neither a placed order nor a cloned plasmid. Peptides, modified chains and
unverified sequences do not receive coding DNA files.
When eligible inserts exist, `Synthesis-Request-Draft.csv` lists one row per
insert with its FASTA path and checksum. Vendor, vector, assembly, flanks,
junctions and order fields are blank for laboratory review. The table is a
request draft, not a placed order or a completed plasmid.
Selecting yeast or CHO changes the codon profile only. The saved-run production
proposal may still specify E. coli pET and His6-TEV, so review the expression
system and tag architecture before using the insert for an order.
Optionally enter up to 12 literal DNA motifs (4–20 A/C/G/T bases each) to
exclude from coding inserts on both strands. This checks the insert sequence;
the lab must still check the chosen vector and assembly junctions.
After choosing candidates, host and motifs, select **Check coding inserts**.
This checks every eligible insert before ZIP creation and shows its proposed
length, GC fraction, DNA checksum and any design warnings. A constraint failure,
construct validation failure or unresolved search limit prevents ZIP creation for that
shortlist until the settings are changed and checked again. A shortlist with no
eligible coding inserts may still be exported after the check. Changing the
shortlist, selected runs, host or motifs invalidates the check. This is a
sequence feasibility check, not vendor acceptance or verification of a plasmid.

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

**Verified in ZIP** means the launcher checked the files and the browser matched the download against its inventory and transfer checksum. A mismatch blocks the download and cover message. With an older launcher or a browser without Web Crypto, a download can still appear without a verification badge. Check the extracted folder before sharing. These checks detect changes in transit. They cannot establish who sent the ZIP.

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
node game-ui/smoke.mjs "$CHROME_BINARY" 4176
```

### Offline handoff checks

Run the recipient workbook tests with Node 22 or later and an installed browser. The test serves a temporary page on loopback and uses in-memory workbooks. It checks wide column addresses, stored and compressed data, duplicate or changed IDs, ambiguous cells, broken file metadata and recovery after an error. It needs no running launcher or saved runs.

```bash
node --test game-ui/test_handoff_guide.mjs game-ui/test_handoff_suggestions.mjs
node game-ui/smoke-handoff.mjs "$CHROME_BINARY"
```

The guide and its checker are embedded at export time. Existing ZIPs keep their original checker. An unsupported workbook needs a manual review.

### Structure editor checks

Run the editor tests from the repository root. They use the configured Python environment and the bundled example.

```bash
node --test game-ui/test_structure_editor.mjs game-ui/test_structure_graphics.mjs game-ui/test_structure_recovery.mjs game-ui/test_structure_export.mjs tests/ui/test_structure_view.mjs
.venv/bin/python -B -m pytest -q game-ui/test_edited_structures.py
.venv/bin/python -B game-ui/smoke-editor.py --port 4194
```

With that temporary library running, run these checks in a second terminal. Each run uses a fresh browser profile. Stop the temporary library with **Ctrl+C** after all checks. The fixture verifies the original input and removes its own test copies.

```bash
node game-ui/smoke-editor.mjs "$CHROME_BINARY" 4194
node game-ui/smoke-editor.mjs "$EDGE_BINARY" 4194
node game-ui/smoke-recovery.mjs "$CHROME_BINARY" 4194
node game-ui/smoke-exports.mjs "$CHROME_BINARY" 4194
node game-ui/smoke-exports.mjs "$EDGE_BINARY" 4194 --touch
node game-ui/smoke-views.mjs "$CHROME_BINARY" 4194
node game-ui/smoke-views.mjs "$EDGE_BINARY" 4194
node game-ui/smoke-previews.mjs "$CHROME_BINARY" 4194
node game-ui/smoke-previews.mjs "$EDGE_BINARY" 4194 --touch
```

The export tests run in the main editor and standalone Results. They check preview pixels, print density, fitted images, comparisons, transparent animation, MP4 when supported and preservation of camera and history. The recovery tests use temporary browser storage across restarts. They cover competing writers, storage errors, a confirmed close and navigation through 255 edits.

The view tests compare WebGL pixels across 16 representations and eight lighting presets. They check frontmost surface and mesh selection in both projections, camera bookmarks, layered transparency, pause and resume, group dragging, recovery after a forced graphics reset, and PNG size and transparency. They request the same high-performance GPU as the Windows shortcut and print the actual renderer. Append `--system-gpu` to compare the regular browser's GPU selection.

Run each of these options separately with `smoke-views.mjs`.

| Option | Checks |
| --- | --- |
| `--styles` | Four saved styles, comparisons, framing, incompatible views, unavailable storage and other tabs. |
| `--materials` | Five finishes in both projections for every view. |
| `--shadows` | Projected shadows, hidden casters, light direction and visible depth against geometric reference shapes. |
| `--motion` | Translation and rotation of 8,192 points, graphics uploads, interruption, undo, redo and camera stability. |
| `--precision` | Pixel comparisons for 4× and 16× smoothing, memory use across repeated redraws, graphics resets and the fallback when half-float buffers are unavailable. |
| `--editor-access --axe=path/to/axe.min.js --readability` | Keyboard access, accessible names and rendered text in English and French. Add `--phone` or `--reflow` for a narrow layout. |

Use `--sampling` for a separate WebGL 2 audit of the exported PNGs. It compares 4× and 16× smoothing against an independent 64-sample reference for each style and projection. Use `--video` in its own session to check all four movie sizes, camera restoration, cancellation and asynchronous surface frames. This test requires both H.264 encoding and decoding at the tested sizes. It inspects every sample of the completed clips.

For a separate fallback check, append `--webgl1` to the view test. This disables WebGL 2 only in the temporary test browser. It checks standard materials, editing and a transparent PNG.

Use `--no-webgl` in a separate run to test a static viewer and unavailable editor. An independent offscreen canvas can still display previews on some systems. The test also exercises a browser with neither rendering path.

The preview checks exercise the three embedded and standalone Results cards, both default layers, role colors in the previews and the editor, highlighting, pin labels, full screen, focus return and recovery after a graphics reset. For the saved report layout start the editor fixture on a separate port with `--gallery`, then pass that port to `smoke-previews.mjs`.

For a visual review, append `--proof=gallery.png` to one view test in a local output directory. Use a fresh filename. The test preserves existing files. It writes the 16-view contact sheet, six lighting examples (`gallery.lighting.png`), 4,096-pixel ribbons, layered transparency, a Viridis key and 16× smoothing examples. The two transparent measurement images are `gallery.annotated.png` and `gallery.ortho.annotated.png`. The orthographic example includes a scale bar.

### Isolated workflow and viewer checks

Run this fixture from the repository root. It supplies inert Disease and Longevity forms, simulated progress, a temporary archive and sample replies. It never contacts a provider or launches a job. Keep it separate from the desktop launcher.

```bash
.venv/bin/python -B game-ui/smoke-workflows.py --port 4195
```

Run the checks one at a time against that fixture in another terminal. They reset the sample forms. Stop the fixture with **Ctrl+C** when finished.

```bash
node game-ui/smoke-workflows.mjs "$CHROME_BINARY" 4195
node game-ui/smoke-workflows.mjs "$EDGE_BINARY" 4195 --touch --classic
node game-ui/smoke-page-view.mjs "$CHROME_BINARY" 4195
node game-ui/smoke-framing.mjs "$EDGE_BINARY" 4195
node game-ui/smoke-keyboard.mjs "$CHROME_BINARY" 4195
```

For the report reader, start the same temporary fixture with `--tables` and run `node game-ui/smoke-reports.mjs "$CHROME_BINARY" 4195 --tables`. The extra fixture uses 560 rows and 57 columns. Add `--max --touch` to cover the local 64 MiB limit and touch controls. Add `--failures` to exercise timeouts and recovery of the filtered preview.

Use `smoke-workflows.mjs` with `--settings` for interrupted and unconfirmed saves. Add `--defaults` for conflicting edits, removed choices and read-only confirmation. Add `--connections` to check the account list, custom models and key editor with simulated replies. No provider account or saved key is needed. The [Mirror check](../Cell/README.md#phone-browser-access) can also exercise two browser profiles with an isolated preferences folder. Run `node game-ui/smoke-sessions.mjs "$CHROME_BINARY" 4195` separately for job status across windows, storage limits and keyboard focus during cancellation. Run one suite at a time per fixture.

For `smoke-workflows.mjs`, use `--phone` for a narrow window, `--reflow` for 320 CSS pixels or `--touch` for touch input. Add `--classic` for the light theme. Use a Firefox executable for the mouse and keyboard cases. To test an existing Playwright WebKit installation, replace the executable argument with `--webkit` or `--webkit=path/to/playwright/index.mjs`. The same browser choices work for the preview checks.

Use `--peers --closing` to run just the two-window and session closure checks. They cover changed fields, unchanged pages and a last update that arrives before the desktop learns the session has closed. Both the visible and background pages should remain readable, with expired actions disabled.

For keyboard navigation through all panels, use `--panels --focus`. Add `--axe=path/to/axe.min.js` to use a local copy of axe-core. Chromium also accepts `--readability` with that option to sample visible text and check button names. Automated checks leave screen reader behavior and manual visual review to a person.

### Repeatable browser audit

Use the existing launcher on port 4176. Ports 4174 and 4175 are reserved for another program. The following command runs workspace, layout, archive performance and movie checks with a fresh temporary profile for each suite. Node controls Chromium through a private pipe. There is no additional HTTP listener or debugging port.

```bash
node game-ui/smoke.mjs "$CHROME_BINARY" 4176 --audit
```

The audit prints a seed. To reproduce an earlier pair of sample groups, append the printed option, for example `--isolated=abb7690e`. For just the workspace checks use `--isolated` by itself. Each group has three sample records and two text previews per record. The test checks the preview bodies and PDF selections even when filenames repeat. It also simulates failed loads, stale replies, simultaneous edits in two windows, damaged local message storage, and interrupted PDF downloads.

The isolated archive does not read project folders. For the folder picker, Chrome selects disposable directories in its test profile. The tests check a selection made before the tool finishes loading, then confirm that the open review and print copy agree for complete, partial and unrelated folders. They also check that clearing the selection removes the previous results.

The tests use the app's example file, static assets, translation catalog and preset list. The model check reads the launcher's list of choices and uses simulated selections. All saves and job requests are intercepted. A passing audit covers browser behavior only. It does not establish that a provider, computation, remote machine or laboratory export works.

Use `--layout` for English and French checks across all 11 windows, including landscape phones. Use `--performance --isolated` for synthetic archives of 100, 1,000 and 5,000 records. Times are in milliseconds and depend on the machine. Performance timings are descriptive, with separate assertions on archive contents, ordering and selection.

Append `--models` to test the running launcher's model choices in Power-Ups / Models and Home search with simulated keys. Append `--movie` to check automatic zoom expansion and restore from Machines, Default, PNG capture, multi-file navigation, paired files, forward playback ranges and MP4 frame order across cycles. The movie check requires WebGL and H.264 encoding support. The browser test blocks file downloads.

Use `--generations --isolated` for just the MP4 import tests. They use synthetic single points in PDB and CIF files with batch sizes of 1, 2, 50, 1,000 and 1,001. The checks verify one MP4 per export, its sample count, duration and both ends of the browser preview. A separate WebCodecs decoder reads every encoded sample. These checks require H.264 encoding and decoding support.
