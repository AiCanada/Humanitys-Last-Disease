# Binding generation reports

For **Longevity Search** and **disease search**, select **Create and Export PDF report of generation** on the first page or on **Confirm inference**. The last setting before generation takes effect. A completed batch writes one PDF to `generation-reports/` inside the chosen output folder. Use **Download generation report (PDF)** on the results page to save a second copy. The download link expires when the session ends. The original file remains available.

Open **Comparison benchmarks** on either page to edit the name, method, pass count, number generated and source. **Add benchmark** creates another reference. You can remove any reference or remove all of them to omit the comparison page. Changes apply to this batch. Each optional target line uses `label | passes | generated`. The target rows must add up to the reference totals. Clear them to compare overall totals alone.

The default is the local PROJECT H.U.M.A.N V0.8888 panel on page 1 of the [comparison report](../README.pdf), dated 11 December 2026. Its 59 passes out of 350 designs are historical reference data. These figures never replace the results of a new run.

The headline measures confirmed two-of-three passes across all generated files, including unreadable files. The comparison page also shows the same passes across all planned attempts when missing outputs change the denominator and the plan is known. The selection rate uses only designs selected for refolding and includes unresolved outcomes. When every outcome is unresolved, the report marks the rate unavailable. Different targets, selections and methods can produce different rates.

An output outside the plan cannot fill a missing planned entry. When the file counts and missing entries do not reconcile with the plan, the report omits the planned-attempt rate and retains the generated-file counts. The run summary identifies extra outputs.

If the report rejects a saved screen, it also discards any plan found only in that screen. A separately recorded plan still applies. When archive metadata is incomplete, the report fills gaps only if the traces for the current files agree with one another and the archive.

## Reading the report

New exports open with a clickable guide. Select **Benchmarks**, **Structures**, **Hotspots**, **Run summaries** or **Measurements** to go to the corresponding section. The guide includes only the sections present in this report and shows their starting page numbers for print. Page 1 shows how many readable designs have matching screens and summarizes the two-of-three result. A saved screen can exist even when refold results are missing. A missing count stays unknown.

In the default layout, select a small block beside the page number on any page to jump to the start of a section. The first block returns to the overview. The remaining blocks follow the guide from left to right. The green block marks the current section and takes you back to its first page.

Select a target under **Per-target results** to open its run summary. Under **Saved screening results**, a linked target opens that run’s measurements. On an illustrated page, **View run** and **View metrics** link to those tables. In the measurements, select the sample’s **Structure** link to open its illustration. This shortcut requires one matching sample label in that run. A design number or an ambiguous label cannot supply the link.

In the benchmark chart, each bar uses its own target’s pass count and total. The vertical line marks the reference series’ overall rate. The chart uses the same 0-100% scale for custom and default benchmarks.

## Illustrated designs

Each readable protein design with identified chains has a printable page of 3D ribbon views at 288 dpi. **Disease structure** shows the original target when available. A label identifies a target taken from the generated complex instead. **Binder detail** shows the generated binder. **Bound complex** keeps both partners in their saved relative positions and shows the target in lighter shades so the binder stands out. Each view uses the first coordinate model.

The binder appears in dark blue in both **Binder detail** and **Bound complex**. The ribbon shapes follow the program viewer’s secondary structure assignments. On the target and the sequence strip, magenta marks helices (H), lighter blue marks sheet strands (E), gray marks coils (C), and tan marks unassigned regions. Breaks in the coordinates or residue numbering leave gaps in the ribbons.

The residue table shows the saved binder amino acid sequence for each verified binder chain. When the numbered residues cover the full sequence in order, a strip beneath the letters shows the binder’s secondary structure. Long sequences continue onto additional pages. Sample numbers match the screening tables within each run. An unscreened design uses its file-order design number. Missing sequences and unavailable structures are labeled. The PDF contains the sequence text, so check it before sharing.

**Refold confidence** sits beneath the complex. Each predictor has a separate row for its recorded verdict, minimum ipSAE, ipTM and target-aligned binder Cα pose RMSD in ångströms. The report rounds these values to three decimal places for display. It requires the screened sample, file checksum and chain roles to match the illustrated design. Dashes mark missing or unverified results. Exporting a PDF never launches a predictor.

The overview, comparisons, run summaries and detailed measurements all exclude mismatched scores. A sample with insufficient verified votes stays unresolved. For files without a printable view the report still checks the file checksum. If screening failed or was skipped after generation, available illustrations and sequences use design numbers and omit prior screening results.

## Screening with and without hotspots

The comparison lists unconditioned and hotspot-conditioned runs by target, structure entry and chain or entity. Each local rate uses confirmed two-of-three passes divided by generated files. Generation groups require matching records for the saved designs and specification. Missing or contradictory records leave a run unclassified. A missing comparison group is unavailable.

**Historical screening comparison** and **PD-L1 contact on the same target construct** use the same 0-100% scale. For each row, the upper blue bar shows the unconditioned group and the lower green bar shows the hotspot-conditioned group. The exact fractions and percentages appear to the right.

The unchanged default benchmark includes the historical screening and PD-L1 contact tables from page 5 of the [comparison report](../README.pdf). These historical results use the original initial screen. The historical two-of-three benchmark on page 1 has a different definition. Removing the default benchmark omits its historical tables.

## Screening results

**Screening by run** shows a summary for each target. The coverage bar counts readable designs with matching screen records. Stacked bars show the pass, fail and untested counts within each predictor. A screen result can be available even when no refolding was recorded.

**View metrics** jumps to that run’s **Additional screening metrics**. **Back to run** returns to the start of the summary, even if it continues over several pages. Select **Overview** to return to page 1. The chart counts each saved record once, including records that take several rows to print. The chart shows the eight most frequent statuses when there are more than eight. The tables include every record. A sample can have many records, and an untested record count can differ from the number of untested screening axes. The report has no page limit. It repeats table headings and run numbers on continuation pages.

Read each result with its method, recorded units and scope. Sample numbers follow the order in the saved screen for that run. They keep local filenames out of the report. Run-level results, individual sample values, prepared measurements and recorded observations retain their own labels. Skipped and untested screens include the recorded reason when available. A stored observation alone does not imply a pass.

**Separate record** means the report could not verify a sample match. These rows have no structure link. The status chart groups differences in capitalization, spaces and underscores while keeping the individual records in the table. The run name and navigation links appear above the chart even when the first measurement starts on the next page.

For methods with multiple saved verdicts, each named check appears with its own result. The report preserves recorded values, units and thresholds when present. It accepts UTF-8 screen files with or without a byte-order mark.

The report uses the current saved screen for each run. Older aggregate-only screens appear as aggregate results. A failed or skipped re-screen cannot supply a previous verdict. If sample identities or saved digests conflict, the report withholds the affected screen. Export another PDF to preserve a later screening snapshot.

## Terminal use

Add `--generation-pdf` to a generation command to request a report. An unstarted run creates no report. Export an existing run or archive without launching models by providing the directories that contain the saved outputs.

```sh
human generation-report path/to/run --output comparison.pdf
human generation-report path/to/run1 path/to/run2 --title "Comparison across two runs" --output panel.pdf
```

Existing PDFs are preserved. Without `--output`, the program chooses a unique name in the first run's `generation-reports/` folder. It uses the saved study name when all runs agree. Use `--title` to set a title for a mixed collection.

Comparison titles such as `Trial A / Trial B` and `A/B comparison` are supported. Use a publication citation or a web address for a benchmark source. The editor rejects local paths, including paths embedded in notes. Each continuation of a benchmark table identifies its series and overall rate.

The report uses local fonts and standard PDF character collections for multilingual text. Unsupported glyphs, damaged characters and characters above U+FFFF appear as searchable labels such as `[U+1F4C8]`.

The default `--review-layout` includes the clickable guide, study name in page headers and expanded charts. To use the compact format, add `--classic-layout` to `human generation-report`. Both formats include the paired historical charts. In the classic layout, select the target title or sample subtitle on an illustrated page to open its run summary or measurements. Select the report name on a measurements page to return to page 1.

For an existing `--screen` command, add `--generation-pdf` to save one PDF covering the runs in that invocation under the selected screening root. A partial directory scan is labeled in the PDF. The `generation-report` command above reads the last saved results without screening again.

To reuse custom comparisons, save the reference JSON, edit the list and pass the file to either command with `--report-benchmarks`.

```sh
human generation-report --show-default-benchmarks > references.json
human generation-report path/to/run --report-benchmarks references.json --output custom.pdf
```

Use an empty JSON list to omit the comparison. Each object needs a distinct `name`, a `method`, a `source`, integer `passed` and positive integer `total`. An optional `targets` list contains objects with `label`, `passed` and `total`. The report reads saved results. It does not rerun screens or estimate missing values.
