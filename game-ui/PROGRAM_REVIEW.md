# H.U.M.A.N program assessment and ratings

24 December 2026 UTC · Local desktop and mobile interface · Galaxy Z Fold3 and Fold6

**The interface scores 9.0/10**, up from 8.8. Graphics, export and the editor lead at **9.5/10**. Results now opens with ribbons and atoms together. Gray identifies the original structure and dark green identifies the binder. On a phone, the drawing can fill the space over the tabs at up to **32×**. Tap an axis letter to change direction.

**The biggest gaps are live job status, Android continuity and assistive technology.** The latest camera and color checks ran in browsers. The device observations below cover the earlier signed build. The owner confirmed the Fold3 is working.

**Scientific generation and validation remain unscored.** Simulated jobs establish how the controls respond to particular messages. The green Fold6 indicator established that its local service responded. These checks cannot establish output quality, reproducibility, scientific validity or compute performance.

## Ratings

| Area | Previous | Current | Evidence behind the rating | What limits the score |
| --- | ---: | ---: | --- | --- |
| Viewer and presentation graphics | 9.5 | **9.5** | 16 views, eight lighting presets, five finishes, projected shadows and up to 256 overlapping transparent layers. | The two GPUs share one laptop. Screen-space effects can miss hidden geometry. |
| Image and movie export | 9.5 | **9.5** | Matched comparison images, 4,096-pixel PNGs, a transparent animation and a 2,160-pixel MP4 passed independent file checks. | Encoder support varies. Native Android playback and an independent print review remain unverified. |
| Editor and Results | 9 | **9.5** | Restored a draft, ordered selection, camera and both histories after a restart. Checked navigation through 255 edits in the browser. | Recovery is opt-in. A crash can still lose recent work. User testing across physical fold transitions remains open. |
| Local files and named copies | 9 | **9** | PDB and mmCIF round trips, offline backup, duplicate handling and rollback during competing saves. | PDB rounds coordinates. Other readers may ignore custom bond records. The native file picker remains unverified. |
| Disease and Longevity navigation | 8.5 | **9** | Separate forms, uploads and Results survived two-profile tests, outages and late replies. Keyboard tests covered all 11 panels. | Long sessions with several independent windows have limited coverage. |
| Generation controls and status | 8 | **8** | Simulated starts, refusals and lost replies preserved drafts. A status retry sent no second submission. | Live job completion and provider errors remain unverified. |
| Results, archive and report controls | 9 | **9** | 5,000-record archives, a 64 MiB report, wide tables and searches spanning page boundaries. | The largest cases used synthetic files. Concurrent use with large real archives remains unmeasured. |
| Standalone Fold6 interface | 8.5 | **8.5** | The signed app opened on the cover screen. Browser tests retained edits, zoom and orientation through changes in viewport size. | Physical folding, Android Back, file picking and Downloads still need device checks on this revision. |
| Accessibility and Québec French | 8.5 | **9** | Bilingual keyboard navigation, single-tap alternatives to gestures, rendered text checks and 720 automated scans. | Compact controls can be small. TalkBack and desktop screen readers remain untested. |
| Machines, model settings and paired mode | 8.5 | **9** | Both phones connected to separate Mirror windows. Repeated simulated reconnects preserved drafts and avoided duplicate submissions. | The live connections used separate launches. Remote machines and external providers remain unverified. |

The ten interface areas earned **90 of 100 points**, up from **88**. Each area carries equal weight. Scores are engineering judgments in half-point steps. An 8 reflects a reliable main workflow with meaningful gaps. A 9 adds evidence under failure or load. A 10 would require independent comparisons, broader hardware coverage and user testing. No head-to-head product comparison was performed.

## What was verified on the phones

The last physical checks covered Android 1.3.1 (build 5). The latest source changes have not been installed on either phone.

| Check | Fold6 | Fold3 |
| --- | --- | --- |
| Desktop Mirror | Connected | Connected |
| Standalone interface | Opened on cover display | Opened on cover display |
| Standalone status | **Green** · local service responded | **Working** · confirmed by the owner after the earlier warning |
| Package at the last USB check | Bundled service and model present | Interface package with a separate service |
| Gap from controls to title | 16 physical pixels in both apps | 17 physical pixels in both apps |

At the last USB check, the installed Mirror packages had identical SHA-256 hashes. Both standalone packages reported the same version. The 18 web resources and 18 Android interface class files matched byte for byte. The standalone packages themselves differed. The Fold6 model package was unchanged. The earlier Fold3 warning is resolved by owner report. The phones were left untouched after that confirmation.

The Cell CPU dot stays neutral while awaiting its first response. It turns green when the phone service reports readiness and yellow on a warning or lost service. Desktop Mirror reports its own connection. A working Mirror session can coexist with an unavailable local service.

The signed packages passed layout, standalone and pairing checks in Chrome and Edge. Each layout run covered 616 panel views across 28 sizes and two languages, plus seven keyboard widths. The two headers matched at all seven measured elements across 18 screen sizes and both cover camera cutouts. These browser tests used a simulated Android receiver. A resize cannot establish what happens when Android suspends the app during a physical fold. An earlier fold-to-cover interruption coincided with Android putting the display to sleep. That observation does not explain every reported shutdown.

On the current source, the [touch tests](../Cell/android/check_camera.mjs) sent finger positions to the browser and read the camera matrix. They reached 32× the fitted scale, checked both sides of X, Y and Z and kept the drawing visible through a full turn. They also covered canceled gestures, two-finger panning, arrow taps, fullscreen, moving into the editor and returning to the dock. Cell CPU covered perspective and orthographic projection. Desktop Mirror covered perspective.

A 32× close-up originally stopped panning when the center of a sphere reached the edge of the frame. The camera now accounts for sphere radii and visible sticks. In the orthographic test, a two-finger drag of 50 CSS pixels across and 155 down moved the picture by the requested distance. Reversing the gesture returned the reference point to within one pixel of its starting position. The editor and dock retained the zoom and viewing direction even when the screen shape changed.

Separate desktop header checks covered 29 widths, two languages and two themes in Chrome and Edge. After adjusting line spacing, the project name and title stayed clear of each other in all 232 cases.

## How to interpret the tests

The evidence combines current interface tests with earlier checks of the signed Android packages, file handling and video exports. The ratings describe the local working copy. An interrupted browser run is excluded. Repeated measurements on the same machine show repeatability within this setup.

### Graphics and export

- **Print and comparison.** The [export checks](smoke-exports.mjs) cover the main editor and standalone Results. A separate Pillow decode of a transparent portrait found 3,277 × 4,096 pixels and 600 ppi to the nearest integer. For a matched pair at 300 ppi, both halves of the 3,276 × 2,048 image agreed with the two source PNGs in every color and alpha channel.
- **Full turns.** A transparent 720 × 720 animated PNG contained 96 distinct frames over four seconds. The closest visible pixel stayed at least 53 pixels from the frame edge. FFmpeg independently decoded all 144 distinct frames of a 2,160 × 2,160 MP4 at 24 fps. An intentionally truncated movie was rejected and the previous clip remained available.
- **Compression trade-off.** On one 48-frame 720 × 720 example, High detail reduced the average absolute RGB error near edges from 11.60 to 7.96 on a 0–255 scale, about 31%. The file grew from 1.05 to 2.51 MB. Both clips were decoded with FFmpeg and compared with the same lossless frames. An edge pixel differed from its top or left neighbor in at least one reference channel by more than 24. This result applies to this scene and encoder. A larger sample and independent viewing tests would be needed to judge perceived quality.

- **Camera and touch.** The [framing test](smoke-framing.mjs) checked 116 views and close-ups in each of four browsers. Chrome, Edge and WebKit also covered 14 touch layouts each. After a narrow editor expanded to fullscreen, WebKit had allowed Z to intercept taps at the edge of Y. The viewer now updates the button positions when the layout changes, even with the camera still.
- **Axis accuracy.** After the fix, a separate sweep checked 25 points on each of three buttons in 306 layout states. All 22,950 hit tests reached the intended button. These were browser hit tests. Firefox's driver timed out when asked to resize a native fullscreen window. The completed Firefox checks covered 12 cycles entering and exiting native fullscreen from different window sizes, plus 36 states with the app's own fullscreen fallback.
- **Views and lighting.** Chrome and Edge on Intel UHD and the RTX 4060 Laptop GPU each passed 128 WebGL 2 combinations. Each of the 16 [editor views](smoke-views.mjs) produced eight distinct lighting results. All 16 recovered after forced graphics interruptions in each configuration. The ordinary example enabled 15 views. Editing added **Original vs edited**. A synthetic cage enabled 11 views. WebGL 1 used standard lighting. A static fallback remained available without WebGL.
- **Shadows.** Softbox uses a projected depth map so an object outside the camera frame can still cast a shadow. In both projections together, the [depth test](smoke-shadows.mjs) compared 543,358 sphere pixels and 770,466 stick pixels per browser and GPU against analytic intersections. It found no missing or extra samples. The largest depth error was under 0.1% of a radius. Opaque colors use a fixed 4 × 4 rounding pattern to distribute fractional brightness across nearby pixels. Transparent layers keep their precision through blending.
- **Smoothing and memory.** In the [precision tests](smoke-precision.mjs), all 48 image comparisons matched the CPU average of the same samples channel by channel. After eight cycles through the 16 views, the renderer had released 2,627 of 2,632 geometry buffers and retained five for the active view. The tests also interrupted the graphics context and refused a larger smoothing buffer to exercise recovery.
- **Finishes.** The [material checks](smoke-materials.mjs) ran in Chrome and Edge on both the RTX 4060 Laptop GPU and Intel UHD. Each configuration passed 160 cases covering 16 views, five finishes and two projections. The tests compared pixels while checking for a stationary camera and unchanged edit history. These cases are separate from the lighting sweep.
- **Transparency.** The [layer test](smoke-layers.mjs) drew 2 to 256 overlapping sheets in three orders. The sampled colors stayed identical at full precision. At half precision, channels varied by at most one level on a 0–255 scale. Maximum absolute opacity error stayed below 0.422 levels at full precision and 0.915 at half precision. The test also checked opaque occlusion and 64 tile samples at 2,550 × 2,212.
- **Framing.** Chrome, Edge, Firefox and WebKit each passed 116 checks across both projections, window changes and fullscreen. The tests distinguish an intentional close-up from a whole-object view. Three camera bookmarks retain framing and projection within a session. Chrome, Edge and WebKit also passed 14 touch layouts each.
- **Motion.** The [drag test](smoke-motion.mjs) moved and rotated 8,192 synthetic points. For each 42-step gesture in Chrome on the RTX, the previous rendering path uploaded 53,673,984 bytes in 294 calls. Reusing geometry eliminated those uploads during the gesture. In the recorded before and after runs, the 95th percentile frame interval fell from 95.7 to 20.9 ms for a move and from 104 to 16.8 ms for a rotation. The test also checks cancel, graphics interruption and undo. Timing varies with load. A separate ribbon check reduced mesh draw calls from 436 to 6 with the same 495,584 triangles across passes.
- **Still images.** An independent 8 × 8 grid of offsets served as a reference for decoded 688 × 688 transparent PNGs. For each pixel covered by either image, the test measures the mean absolute difference of the three premultiplied RGB channels on a 0–255 scale. Mean and root mean square error fell in all 128 comparisons of 16× against 4× smoothing. The sample covers 16 views, two projections, two browsers and two adapters. There is still residual error. The reference tests sampling consistency with the same renderer.
- **Export.** At matched display size in the Edge and Intel run, the proportion of dark pixels in a mesh changed from 32.97% in the viewport to 32.23% in the 4,096-pixel export. Illustration cartoon changed from 17.00% to 15.72%. Both samples returned to their initial measurements after capture. This checks line weight across resolutions.
- **Movies.** The [video test](smoke-video.mjs) checked 8,640 decoded frames and their timestamps across 12 half-minute recordings at 24 fps. Four browser and GPU combinations each requested three encoder preferences. A preference cannot identify which hardware actually encoded the clip. Checks also covered pause, tab switching, resume, cancellation and retaining the previous clip after an encoder stall. In an earlier independent check, FFmpeg decoded 144 distinct frames from a six-second 2,160 × 2,160 example.

### PNG sampling by adapter

Each row covers 32 exports per setting. The mean weights covered pixels equally across that row. High-error pixels have an absolute RGB difference above 32 using the sampling method above. Small differences between runs are possible.

| Browser | Adapter | Mean at 4× | Mean at 16× | High-error pixels at 4× | High-error pixels at 16× |
| --- | --- | --- | --- | --- | --- |
| Chrome | RTX 4060 Laptop | 2.2885 | 0.9247 | 11,488 | 1 |
| Edge | RTX 4060 Laptop | 2.2885 | 0.9247 | 11,489 | 1 |
| Chrome | Intel UHD | 2.2889 | 0.9247 | 11,489 | 1 |
| Edge | Intel UHD | 2.2889 | 0.9247 | 11,489 | 1 |

The remaining high-error pixel in each row differed from the reference by about 33 levels. Mean error at 16× fell by about 60% compared with 4×. Sampling more finely cannot fix modeling errors or replace details absent from the scene.

### Editing, storage and reports

- **Draft recovery.** In Chrome and Edge, [recovery tests](smoke-recovery.mjs) reopened a committed draft after a cold restart, preserved ordered selection and history, and prevented a stale tab from replacing or deleting newer work. A simulated storage quota failure left the working copy intact. Recovery is optional and scoped to the browser profile, site and original content.
- **Phone copies.** The [backup checks](../Cell/android/check_backup.mjs) covered fresh offline restore, ten invalid archives, cancellation, duplicates, mixed collections and competing saves. The archive limits are 512 copies and 48 MiB. Local storage can still be reclaimed.
- **Report reader.** [Seven browser and input configurations](smoke-reports.mjs) indexed a 64 MiB file with 1,048,576 lines. Separate cases covered 1,024 columns, a ceiling of 800 displayed cells, malformed JSON, duplicate keys, precise numbers, long lines, late responses and French reflow. These checks cover display and navigation only.
- **Results colors.** The [preview tests](smoke-previews.mjs) cover the current Results page and earlier saved report layouts. In the two-chain example, the viewer drew all 2,133 atoms. All 690 original carbon atoms were gray and all 615 binder carbons were dark green. Both ribbon colors matched. The key follows the displayed roles. A partly visible card finishes smoothing when its neighbor leaves fullscreen. Graphics recovery preserves healthy cards and restores the affected ones. Files carrying only a run ID and chain IDs use distinct chain colors without guessing which chain is the binder. Ordinary local files keep their own palette.
- **Previews.** The latest embedded and standalone preview runs passed 228 image checks across 76 layout cases. Earlier regular and saved report fixtures passed 624 image checks in 208 layout cases across Chromium, Firefox and WebKit, including Chrome and Edge. A rotation sweep reduced cut-off pin labels from 56 of 288 placements to zero. Full screen was exercised with native support, denial and unavailable APIs.

### Workflows, accessibility and reliability

- **Workflow coverage.** The completed [workflow matrix](smoke-workflows.mjs) contained 30 runs on inert forms. Chrome, Edge and WebKit covered both themes on desktop, narrow, 320-pixel and touch layouts. Firefox covered the first three layouts in both themes. The checks included two profiles closing a session in different orders, stale replies, simulated outages and explicit retries.
- **Keyboard and text.** The [panel checks](smoke-panel-access.mjs) covered 660 visits across 11 panels, 25,920 focus stops and 60 close/reopen checks. Across 352 snapshots in Chrome and Edge, [rendered checks](smoke-readable.mjs) sampled 15,169 text fragments and checked 15,300 button names. The workflow suite added 384 snapshots, 14,166 fragments and 15,040 button names. Repeated states contribute to these counts.
- **Accessibility.** The [axe checks](smoke-axe.mjs) recorded 24 scans per workflow run. Across 720 scans, axe reported zero violations and flagged checks such as contrast for manual review. Pixel samples only cover rendered cases. Screen readers and real users could reveal additional problems.
- **Mirror.** Both phones connected to separate desktop windows simultaneously. A separate [loopback test](../Cell/android/check_mirror.mjs) in Chrome and Edge retained focus and inputs through relay loss, recovery and session renewal. After an intermittent failed fetch, the local test server's connection queue was enlarged. Eighteen browser pairing runs across source, Fold6 and Fold3 packages passed. The original cause remains uncertain. The tests observed no repeat submission on a status retry.
- **Editor accessibility.** The [editor audit](smoke-editor-access.mjs) visited 351 keyboard focus stops at each of three widths, including 390 and 320 CSS pixels. It checked both languages, both themes, the PNG inspector, the comparison and the close prompt. No automated violations were reported. Manual review remains necessary for accessible names, graphics and contrast.
- **Regression checks.** The 543 focused checks include 294 Python interface and file-handling tests, 245 JavaScript tests and four Android asset and pairing tests. All passed. Two Java test programs also passed. The [desktop audit](smoke.mjs) passed in Chrome and Edge with isolated samples. Each browser decoded all frames in six exports ranging from one to 1,001 frames. A separate earlier video run failed when an older test server returned a missing report script error. Its rerun passed.

## Reference points

These sources informed the review criteria.

- [Mol* quick styles](https://molstar.org/me-docs/quick-styles/) and [viewport controls](https://molstar.org/me-docs/viewport/) give a reference for outlines, occlusion, lighting and transparency. Multiple transparent layers remain a useful stress case.
- [WebGL 2 shadows](https://webgl2fundamentals.org/webgl/lessons/webgl-shadows.html) explains how a second camera records depth from the light. [NVIDIA’s guide to shadow filtering](https://developer.nvidia.com/gpugems/gpugems/part-ii-lighting-and-shadows/chapter-11-shadow-map-antialiasing) describes averaging several depth comparisons to soften edges.
- [Mol* illumination](https://molstar.org/illumination/) illustrates the limits of screen-space lighting. [Weighted blended transparency](https://jcgt.org/published/0002/02/09/) and [floating-point color buffers](https://developer.mozilla.org/en-US/docs/Web/API/EXT_color_buffer_float) provide context for transparent surfaces and fallback behavior.
- [Viridis and Inferno](https://bids.github.io/colormap/) informed the color scales. [Mol* snapshots](https://molstar.org/me-docs/snapshot/) and [3Dmol camera controls](https://3dmol.csb.pitt.edu/doc/GLViewer.html) informed the camera bookmarks. These bookmarks store the viewpoint and projection only.
- [Mol* image export](https://molstar.org/viewer-docs/Images_Movies/) distinguishes viewport and publication-size output. The nearest equivalent here is a 2,048- or 4,096-pixel longest edge plus a transparent background option.
- [WebCodecs encoder support](https://developer.mozilla.org/en-US/docs/Web/API/VideoEncoder/isConfigSupported_static) guides the video choices. The recording tests decode actual outputs because support for a configuration alone cannot guarantee a complete clip.
- [WebGL resource guidance](https://developer.mozilla.org/en-US/docs/Web/API/WebGL_API/WebGL_best_practices) and [context restoration](https://developer.mozilla.org/en-US/docs/Web/API/HTMLCanvasElement/webglcontextrestored_event) informed render-target reuse and recovery tests. [Chrome's page lifecycle](https://developer.chrome.com/docs/web-platform/page-lifecycle-api) informed suspend and wake tests.
- [W3C guidance on pointer gestures](https://www.w3.org/WAI/WCAG22/Understanding/pointer-gestures.html) informed the Pan arrows and tap controls. Each axis letter has a square touch area around its visible disc. The compact controls start at 24 × 24 CSS pixels, the [minimum target size](https://www.w3.org/WAI/WCAG22/Understanding/target-size-minimum.html). Unpinned close-ups and fullscreen use the [enhanced size](https://www.w3.org/WAI/WCAG22/Understanding/target-size-enhanced.html) of 44 × 44 on the simulated cover screen. They use 36 × 36 when the width is under 360 or the height is under 400. The [layout test](test_structure_graphics.mjs) checked for collisions at 360 rotations in 12 layouts. [Android accessibility guidance](https://developer.android.com/guide/topics/ui/accessibility/views/apps-views) recommends 48 × 48 density-independent pixels. CSS measurements alone cannot establish the physical touch experience.
- [Android screen and window testing](https://developer.android.com/training/testing/different-screens) separates changes to the available space from changes to the activity lifecycle. The browser tests cover the former. Physical continuity on the latest update remains unverified.
- [IndexedDB transaction completion](https://developer.mozilla.org/en-US/docs/Web/API/IDBTransaction/complete_event) is the success signal for a phone save. [Browser storage limits](https://developer.mozilla.org/en-US/docs/Web/API/Storage_API/Storage_quotas_and_eviction_criteria) explain why the library offers a separate backup. [Samsung's foldable guide](https://www.samsung.com/ca/support/mobile-devices/galaxy-foldable-use-when-it-is-opened-or-closed/) describes cover-screen continuation settings.

## Test references

Use the [editor and graphics checks](README.md#structure-editor-checks), [inert workflow checks](README.md#isolated-workflow-and-viewer-checks), [desktop audit](README.md#repeatable-browser-audit) and [Android package checks](../Cell/android/README.md#check-the-installed-interface). The latest desktop audit and Android layout fixture use `17a7936a`. Earlier audit seeds were `abb7690e` and `403eab6c`. Windows browser coverage included Chrome 159, Edge 159, Firefox 162 and Playwright WebKit 27.2. WebKit on Windows does not establish behavior in Safari on iOS.
