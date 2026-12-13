# Binding generation reports

For **Longevity Search** and **disease search**, select **Create and Export PDF report of generation** on the first page or on **Confirm inference**. The last setting before generation takes effect. A completed batch writes one PDF to `generation-reports/` inside the chosen output folder. Use **Download generation report (PDF)** on the results page to save a second copy. The download link expires when the session ends. The original file remains available.

Open **Comparison benchmarks** on either page to edit the name, method, pass count, number generated and source. **Add benchmark** creates another reference. You can remove any reference or remove all of them to omit the comparison page. Changes apply to this batch. Each optional target line uses `label | passes | generated`. The target rows must add up to the reference totals. Clear them to compare overall totals alone.

The default is the local PROJECT H.U.M.A.N V0.8888 panel on page 1 of the [comparison report](../README.pdf), dated 11 December 2026. Its 59 passes out of 350 designs are historical reference data. These figures never replace the results of a new run.

The headline measures confirmed two-of-three passes across all generated files, including unreadable files. The comparison page also shows the same passes across all planned attempts when missing outputs change the denominator and the plan is known. The selection rate uses only designs selected for refolding and includes unresolved outcomes. When every outcome is unresolved, the report marks the rate unavailable. Different targets, selections and methods can produce different rates.

## Illustrated designs

Each readable protein design with identified chains has a printable page of 3D ribbon views. **Disease structure** shows the original target when available. A label identifies a target taken from the generated complex instead. **Binder detail** shows the generated binder. **Bound complex** keeps both partners in their saved relative positions and shows the target in lighter shades so the binder stands out. Each view uses the first coordinate model.

The binder appears in dark blue in both **Binder detail** and **Bound complex**. The ribbon shapes follow the program viewer’s secondary structure assignments. On the target and the sequence strip, magenta marks helices (H), lighter blue marks sheet strands (E), gray marks coils (C), and tan marks unassigned regions. Breaks in the coordinates or residue numbering leave gaps in the ribbons.

The residue table shows the saved binder amino acid sequence for each verified binder chain. When the numbered residues cover the full sequence in order, a strip beneath the letters shows the binder’s secondary structure. Long sequences continue onto additional pages. Sample numbers match the screening tables within each run. An unscreened design uses its file-order design number. Missing sequences and unavailable structures are labeled. The PDF contains the sequence text, so check it before sharing.

## Screening with and without hotspots

The comparison lists unconditioned and hotspot-conditioned runs by target, structure entry and chain or entity. Each local rate uses confirmed two-of-three passes divided by generated files. Generation groups require matching records for the saved designs and specification. Missing or contradictory records leave a run unclassified. A missing comparison group is unavailable.

The unchanged default benchmark includes the historical screening and PD-L1 contact tables from page 5 of the [comparison report](../README.pdf). These historical results use the original initial screen. The historical two-of-three benchmark on page 1 has a different definition. Removing the default benchmark omits its historical tables.

## Screening results

**Screening by run** lists the target, recorded selection, predictor outcomes and any gaps. **Additional screening metrics** follows it whenever the run has a usable saved screen. The report has no page limit. It repeats table headings and run numbers on continuation pages.

Read each result with its method, recorded units and scope. Sample numbers follow the order in the saved screen for that run. They keep local filenames out of the report. Run-level results, individual sample values, prepared measurements and recorded observations retain their own labels. Skipped and untested screens include the recorded reason when available. A stored observation alone does not imply a pass.

The report uses the current saved screen for each run. Older aggregate-only screens appear as aggregate results. A failed or skipped re-screen cannot supply a previous verdict. If sample identities or saved digests conflict, the report withholds the affected screen. Export another PDF to preserve a later screening snapshot.

## Terminal use

Add `--generation-pdf` to a generation command to request a report. An unstarted run creates no report. Export an existing run or archive without launching models by providing the directories that contain the saved outputs.

```sh
human generation-report path/to/run --output comparison.pdf
human generation-report path/to/run1 path/to/run2 --title "Comparison across two runs" --output panel.pdf
```

Existing PDFs are preserved. Without `--output`, the program chooses a unique name in the first run's `generation-reports/` folder. It uses the saved study name when all runs agree. Use `--title` to set a title for a mixed collection.

For an existing `--screen` command, add `--generation-pdf` to save one PDF covering the runs in that invocation under the selected screening root. A partial directory scan is labeled in the PDF. The `generation-report` command above reads the last saved results without screening again.

To reuse custom comparisons, save the reference JSON, edit the list and pass the file to either command with `--report-benchmarks`.

```sh
human generation-report --show-default-benchmarks > references.json
human generation-report path/to/run --report-benchmarks references.json --output custom.pdf
```

Use an empty JSON list to omit the comparison. Each object needs a distinct `name`, a `method`, a `source`, integer `passed` and positive integer `total`. An optional `targets` list contains objects with `label`, `passed` and `total`. The report reads saved results. It does not rerun screens or estimate missing values.
