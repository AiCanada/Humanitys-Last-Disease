# Screen inputs

The [picker](#choose-scientific-screens-for-a-finished-candidate) lists 79 active screens. New runs exclude [33 retired standalone screens](../../src/rfproteina/disease/screen_retirement.py). Their saved results retain their original measurements and decisions. The historical input examples below describe earlier versions.

The disease panel (`human`) screens a finished design against a set of liability axes and
writes the verdict to `screen.json` beside the designs. Most of those axes read a file
**you** supply, because the measurement needs a tool or a dataset this program will not run
or download for you.

This page is the contract for those files: where each one goes, which columns it needs, and
what each refusal means. Nothing here is optional in the sense of being unimportant — an
axis with no input stays `untested`, and a bar with an untested axis never clears.

**Contents**

- [Where the files go](#where-the-files-go)
- [Preview atom positions on the results page](#preview-atom-positions-on-the-results-page)
- [CellGemma residual gene response](#cellgemma-residual-gene-response)
- [Ten catalogue additions for post-generation screening](#ten-catalogue-additions-for-post-generation-screening)
- [sPyRMSD redocking controls](#spyrmsd-redocking-controls)
- [ESP-Sim prealigned ligand comparison](#esp-sim-prealigned-ligand-comparison)
- [Badapple 2 historical scaffold assay evidence](#badapple-2-historical-scaffold-assay-evidence)
- [SCScore synthetic complexity](#scscore-synthetic-complexity)
- [CYPstrate substrate profiling](#cypstrate-substrate-profiling)
- [EPA httk steady-state exposure screen](#epa-httk-steady-state-exposure-screen)
- [Small-molecule aqueous solubility](#small-molecule-aqueous-solubility)
- [fastsolv organic-solvent solubility](#fastsolv-organic-solvent-solubility)
- [Jazzy hydration and hydrogen-bond descriptors](#jazzy-hydration-and-hydrogen-bond-descriptors)
- [Small-molecule Ames mutagenicity prediction](#small-molecule-ames-mutagenicity-prediction)
- [ToxScan saved toxicity predictions](#toxscan-saved-toxicity-predictions)
- [Local ToxScan study fingerprint model for Ames](#local-toxscan-study-fingerprint-model-for-ames)
- [Human liver microsomal clearance](#human-liver-microsomal-clearance)
- [Small-molecule Caco-2 permeability and efflux](#small-molecule-caco-2-permeability-and-efflux)
- [DELPHI paired-antibody polyreactivity](#delphi-paired-antibody-polyreactivity)
- [MolProbity whole-model geometry](#molprobity-whole-model-geometry)
- [Dimorphite-DL ligand protonation states](#dimorphite-dl-ligand-protonation-states)
- [CREST ligand conformer sampling](#crest-ligand-conformer-sampling)
- [QupKake microscopic pKa](#qupkake-microscopic-pka)
- [SyGMa human metabolite predictions](#sygma-human-metabolite-predictions)
- [How a verdict is reached](#how-a-verdict-is-reached)
- [Class I and class II predictor tables](#class-i-and-class-ii-predictor-tables)
- [ImmuScope study benchmarks](#immuscope-study-benchmarks)
- [Reference tables](#reference-tables)
- [The proteome](#the-proteome)
- [Plasma fold change](#plasma-fold-change)
- [Toxicology panel](#toxicology-panel)
- [Paralog co-evolution](#paralog-co-evolution)
- [Chemical liability](#chemical-liability)
- [Drug-type reports](#drug-type-reports)
- [Solubility and aggregation](#solubility-and-aggregation)
- [Design diversity](#design-diversity)
- [Supplied scores and curated evidence](#supplied-scores-and-curated-evidence)
- [Command-line flags](#command-line-flags)
- [Every blocker, and what to do about it](#every-blocker-and-what-to-do-about-it)

**Archived inputs for retired screens**

- [PRODIGY protein-pair affinity](#prodigy-protein-pair-affinity)
- [OpenAntigens human target evidence](#openantigens-human-target-evidence)
- [P2Rank receptor pockets](#p2rank-receptor-pockets)
- [AutoDock Vina fixed-pose score](#autodock-vina-fixed-pose-score)
- [PK-Sim human organ exposure](#pk-sim-human-organ-exposure)
- [Canagliflozin gut, liver and kidney reference control](#canagliflozin-gut-liver-and-kidney-reference-control)
- [CellProfiler chromogenic tissue and chip imaging](#cellprofiler-chromogenic-tissue-and-chip-imaging)
- [Small-molecule drug-induced liver injury](#small-molecule-drug-induced-liver-injury)
- [Therapeutic peptide red-cell assay evidence](#therapeutic-peptide-red-cell-assay-evidence)
- [PROPKA structure-dependent pKa](#propka-structure-dependent-pka)
- [MetFrag measured spectrum comparison](#metfrag-measured-spectrum-comparison)
- [Therapeutic Nanobody Profiler](#therapeutic-nanobody-profiler)
- [Retired screen IDs](../../src/rfproteina/disease/screen_retirement.py)

```{important}
These axes are **not** [pass criteria](metrics.md#pass-criteria). They have no YAML config,
no `metrics_tags` gate and no `.pass` column, and each is tri-state — `hit`, `clear` or
`untested` with a named blocker — rather than boolean. They borrow the shape of that table
and none of its machinery.
```

## Where the files go

Every file is read from the generation's own output directory: `<out-dir>/<group>_<entry>_<chain>/`
for a live run, or the archived folder under `<out-dir>/generations/<disease>/<target>/`.

A table may be `.tsv` or `.csv`; `.tsv` is tried first. Every file is read as UTF-8 with or
without a byte-order mark — the one Excel's "CSV UTF-8" writes by default — and column names
are matched case-insensitively.

A table may also open with a banner, which is skipped: a leading block of blank lines and
lines beginning `#`, `---`, `//` or `;;`, as a predictor's export often does. An *unmarked*
banner line is not skipped, because it is indistinguishable from a header; the table then
reports `predictor_unreadable`. `axis_evidence.json` is JSON, so it has no banner: the
object must start the file.

| File | Axis it feeds |
|---|---|
| `mhc_i.tsv` | `mhc_i`, and restricts `immunogenicity` |
| `mhc_ii.tsv` | `mhc_ii` and `ada` |
| `mhc_i_reference.tsv` | the bar `mhc_i` is judged against |
| `mhc_ii_reference.tsv` | the bar `mhc_ii` is judged against |
| `immunogenicity.tsv` | overrides the computed immunogenicity score |
| `ada.tsv` | overrides the computed ADA measurement |
| `plasma_fold.tsv` | `plasma_fold` |
| `toxicology.tsv` | the ligand safety panel (`herg`, `nav1_5`, `cyp3a4`, `cyp2d6`, `cyp2c9`, `cyp1a2`, `cyp2c19`, `pgp`, `bcrp`, `bsep`) |
| `ligand_candidates.tsv` or `ligand_smiles.txt` | ADMET-AI aqueous solubility for the nominated small molecules in a ligand run |
| `fastsolv.json` and nominated ligands | optional fastsolv solubility predictions at declared pure organic solvent and temperature conditions |
| `ligand_candidates.tsv` or `ligand_smiles.txt` | optional Jazzy hydration free energy and hydrogen-bond strengths for nominated neutral ligands |
| `dimorphite.json` and either `ligand_candidates.tsv` or `ligand_smiles.txt` | Dimorphite-DL ligand protonation states for a specified pH window |
| `crest.json` and a nominated three-dimensional ligand SDF | optional conformer ensemble for one explicitly prepared molecular state |
| `qupkake.json` and a nominated ligand input | QupKake microscopic pKa for individual proton transfers in a ligand run |
| `sygma.json` and a nominated ligand input | SyGMa ranked human metabolite structures and their predicted formation pathways |
| `metfrag.json`, a product-ion TSV and a nominated ligand input | optional MetFrag comparison of candidate structures with one measured MS/MS spectrum |
| `ligand_candidates.tsv` or `ligand_smiles.txt` | optional ADMET-AI Ames probability for a nominated small-molecule lead |
| `ligand_candidates.tsv` or `ligand_smiles.txt` | optional ADMET-AI human liver microsomal intrinsic clearance prediction for nominated small molecules |
| `ligand_candidates.tsv` or `ligand_smiles.txt` | optional AstraZeneca Caco-2 permeability and efflux model scores for nominated small molecules |
| `delphi_pairs.tsv` | optional DELPHI PSR three-column nominations of paired antibody variable domains |
| generated `*_generated.cif`, `.cif.gz`, or `.cif.zst` | optional local MolProbity backbone, rotamer, and all-atom geometry for a finished protein or peptide model |
| `solubility.tsv` | supplied solubility and aggregation scores, with an optional separate check of RDKit test labels |
| `seq_prediction.txt` | native Protein-Sol report for the matching sample sequences |
| `spyrmsd_controls.json` | symmetry-corrected ligand pose RMSD for nominated redocking controls |
| `espsim.json` and two prealigned ligand SDFs | optional shape and electrostatic comparison of a nominated candidate and reference pose |
| `ligand_candidates.tsv` or `ligand_smiles.txt` | optional Badapple 2 historical assay evidence for nominated ligand scaffolds |
| `scscore_comparison.json` and `ligand_candidates.tsv` | synthetic-complexity tie-break for an explicitly comparable set of small molecules |
| `cypstrate.json` and molecular nominations | human CYP substrate classifications for the isoforms named for each systemic small molecule |
| `httk.json` and `ligand_candidates.tsv` | adult human plasma steady-state estimates at a fixed reference intake for substances covered by EPA httk |
| `httk_review.json`, `httk_results.json` and `ligand_candidates.tsv` | review a saved EPA httk batch and check its human assay inputs |
| `toxscan.json`, `toxscan.csv` and `ligand_candidates.tsv` | one nominated molecule matched to a saved ToxScan result |
| `paralog_coevolution.tsv` | a co-evolution note stored on `paralog` |
| `axis_evidence.json` | any axis, as a curated judgement |

## Ten catalogue additions for post-generation screening

These optional screens appear on the **Post-generation screening** page. The order below
prioritizes errors observed in batches 1–8, then checks that use existing structures or direct measurements,
then analyses that require a specialized experiment. The catalogue row counts the header as row 1.
The ranking reflects usefulness for this project. It has no interpretation as a validation score.

| Priority | Catalogue row | Screen | Question it answers |
| ---: | ---: | --- | --- |
| 1 | 480 | EPA tcplfit2 | Does the measured response rise above assay noise, or did a flat series acquire an apparent potency? [EPA method](https://github.com/USEPA/CompTox-ToxCast-tcplFit2) |
| 2 | 1055 | ChEMBL Structure Pipeline | Does the original drawing have a representation problem that could propagate into every calculation? [Checker](https://github.com/chembl/ChEMBL_Structure_Pipeline) |
| 3 | 1760 | Biogen measured solubility | How much of this exact compound dissolved at pH 6.8 in the published experiment? [Original data](https://github.com/molecularinformatics/Computational-ADME) |
| 4 | 22 | US-align | How closely do two protein chains match, and how much of each chain does the match cover? [Program](https://github.com/pylelab/USalign) |
| 5 | 1551 | msbuddy | Does a measured ion support the proposed elemental formula? Isomers can share that formula. [Native summary](https://msbuddy.readthedocs.io/en/latest/quickstart.html) |
| 6 | 1430 | PKNCA | What peak and exposure through the last measurable sample were recorded for each subject and interval? [Reference](https://humanpred.github.io/pknca/) |
| 7 | 186 | DSSP 4 | Which backbone shapes are present in the supplied coordinates, and how do the assignments vary by chain? [Assignment definitions](https://pdb-redo.eu/dssp/about) |
| 8 | 1674 | copairs | Do measurements of the same treatment from different plates resemble one another? [Project](https://github.com/cytomining/copairs) |
| 9 | 2583 | Thunor Core | How quickly did cell counts change in treated wells compared with controls? [Project](https://github.com/alubbock/thunor) |
| 10 | 1238 | EPA pybmds | At what dose does the fitted curve reach the stated increase in risk, and how wide are its bounds? [EPA guide](https://www.epa.gov/bmds/benchmark-dose-tools-suite) |

Place one JSON manifest in the finished run's directory for each screen you intend to use.
The picker also accepts an existing prepared ligand run with a valid named `ligand_candidates.tsv` nomination.
Each manifest takes one `candidate_id`. Selecting a particular candidate in the picker restricts
the result to that ID. Selecting the whole run uses the one candidate named in that manifest.
Use relative paths to regular files inside the run. Select the screen and run it to see the result.
Each completed result records the manifest and input file hashes. These supplemental results
can be reviewed individually without adding a pass threshold to the disease verdict.

When you run these screens in the browser, the run's `screen_picker_history/` directory stores
the results and their evidence descriptions. Reopen the run and select the same candidate
or whole-run view to read the most recent saved result for each method. Running a different
method or clearing the checkboxes keeps earlier readings available. Expand the technical
details to inspect the original units, values and input hashes.

For example, a ligand run with a named entry in `ligand_candidates.tsv` can supply
`chembl_structure_check.json` alongside the original drawing.

```json
{"candidate_id": "compound_01", "mol_file": "evidence/compound_01.mol"}
```

| Manifest | Required files and settings |
| --- | --- |
| `tcplfit2.json` | `result_file` is a CSV or TSV from `concRespCore`. Preserve `name`, `assay`, `fit_method`, `cutoff`, `n_gt_cutoff`, `hitcall`, `ac50`, `conc`, `resp`, `rmse`, `top_over_cutoff` and `errfun`. Include `hitb` when the source analysis supplies its binary activity call. Without it the call is unknown. The native `conc` and `resp` columns hold pipe-separated observations. Supply the matching `assay_id` and original `concentration_unit`. [EPA worked examples](https://usepa.r-universe.dev/tcplfit2/doc/tcplfit2-vignette.html#consideration-continuous-hitcalls-to-activity-calls) |
| `chembl_structure_check.json` | `mol_file` holds one original MOL block. Its structure and stereochemistry must match the named SMILES in `ligand_candidates.tsv`. The checker reports the original file's issues and highest penalty. |
| `biogen_solubility.json` | `dataset_file` points to the original `ADME_public_set_3521.csv`. Supply `compound_id` from its `Internal ID` column and a named ligand nomination. The reader checks the release hash, chemical form and stereochemistry. A blank entry stays untested and keeps this screen out of automatic selection. |
| `usalign.json` | Supply `structure`, `reference`, `query_chain`, `reference_chain` and `reference_id`. When a generated candidate inventory exists, the query must be a file listed for that candidate. For a standalone structure, the filename identifies the candidate. The report retains both chain-length-normalized scores, both coverage fractions and the distance error for matched residues. |
| `msbuddy.json` | `summary_file` points to the native CLI export `msbuddy_result_summary.tsv`. Supply `msbuddy_version` and a named neutral, single-component ligand. Use the feature's native `identifier` as `candidate_id`. The reader preserves the top five formula ranks when available. The native estimated error applies to the first formula. |
| `pknca.json` | `results` is a CSV export with `Analyte`, `Subject`, `start`, `end`, `PPTESTCD`, `PPORRES` and `PPORRESU`. Supply `analyte`, `pknca_version` and `time_unit`. Match the analyte to the candidate or include its explicit `candidate_id` column. Use study subject codes and one treatment and occasion per subject and interval. Preserve the native `exclude` column. The reader retains `auclast`, `cmax`, `tmax`, `tfirst` and `tlast` with their original units and exclusions. A peak concentration alone is still a measurement. |
| `dssp4.json` | `structure` points to the nominated candidate's coordinates. Both structure tools accept PDB, mmCIF and gzip- or Zstandard-compressed mmCIF. The same generated-file or standalone filename rule used by US-align applies. DSSP reports residue counts by assignment and chain for the model it read. |
| `copairs.json` | `profiles_file` is a CSV or TSV with one row per well, `candidate_id`, `condition_id`, `plate_id`, `well_id` and numeric features. Supply a single `condition_id` and a list of `feature_columns`. Include candidate repeats on distinct plates and observations of other treatments on a different plate from each candidate well. The separate retrieval check needs all candidate wells to have both kinds of comparison. A drawing alone cannot provide these observations. |
| `thunor.json` | `counts_file` is a Vanderbilt HTS CSV or TSV with `upid`, `well`, `cell.line`, `drug1`, `drug1.conc`, `drug1.units`, `time` and `cell.count`. Supply `plate_id`, `cell_line` and a positive `concentration_molar`. The treated `drug1` label must equal the candidate ID and `drug1.units` must be `M`. Select a zero-dose control and supply repeated counts in hours. Use `control_label` when selecting a named vehicle control. |
| `pybmds.json` | `dataset` points to a JSON object with matching `candidate_id`, endpoint `name`, `dose_units`, and parallel arrays `doses`, `ns` and `incidences`. Include a zero-dose control. The reported fit uses a dichotomous logistic model with 10% extra risk and one-sided 95% confidence limits. The separate goodness-of-fit check uses the recorded counts for this endpoint. A structure alone cannot supply those counts. |

The `catalogue-screens` Python extra supplies the Python calculation packages and RDKit.
US-align and DSSP use local `USalign` and `mkdssp` 4.x executables. The tcplfit2 and PKNCA
readers use the original fitted results. The msbuddy reader takes the producer's formula
rankings. The Biogen reader requires a local copy of the source release.

### DSSP 4 file coverage

The file check compares observed amino acid positions in the mmCIF coordinates
with the rows in a completed [DSSP table](https://pdb-redo.eu/dssp/about).
Every observed position must have a row to pass. An omitted position fails
the check. An unassigned row counts as present. Shape counts remain separate.

The program matches chain, author residue number and insertion code. It excludes
positions with no coordinates. Empty tables, inconsistent identifiers, unsupported
mappings and older results containing only totals give no coverage verdict.
For single-chain generated files missing the
[residue index](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/pdbx_poly_seq_scheme.html),
the program can append it to a temporary copy when the atom and polymer records
agree exactly. The original file remains unchanged.

### US-align protein topology comparison

Choose the reference and chains before comparing the files. For this single-chain
protein mode, the [US-align protocol](https://seq2fun.dcmb.med.umich.edu/US-align/US-align_protocols.pdf)
describes the 0.5 similarity threshold in Box 1 and identifies the reference
length as the normalization to use. A reported `reference_tm_score` of 0.5 or
more passes the global topology comparison to that reference. A lower score
fails this comparison. Supplying the same file content and chain twice is
a self-check and leaves the decision undecided.

The query-normalized score, both chain lengths, both coverage fractions and
the distance error describe the same alignment. A short matching region can
cover much more of the query than of the reference. The query score stays
visible even when it falls on the other side of 0.5. The comparison says
nothing about whether the candidate should have resembled the chosen
reference, and it cannot establish biological function.

## Tox21 measured assay interference

This optional ligand screen answers a question about the instrument reading. A compound can
produce fluorescent light itself or change the signal from firefly luciferase, an enzyme
used to generate light in laboratory tests. Either effect can complicate the interpretation
of a separate experiment using the same detection method. Tox21 measured twelve fluorescence
conditions and one firefly luciferase condition. [NIH assay inventory](https://tripod.nih.gov/pubdata/ruili-chapter.pdf)

Install the reference once from the repository root using the environment that runs
the picker. This release requires RDKit 2025.09.6 and network access to NIH PubChem
for the initial download. Subsequent screens read the installed reference offline.

```sh
python scripts/install_tox21_interference.py
```

The installer verifies the source release, builds a new index and activates it after
validation. The index lives at `tox21_interference/index.sqlite3` under `DATA_PATH`
(the checkout's `data` directory by default). Use the same data root for installation
and screening. The installation report gives coverage and the reasons some samples
could not be assigned to an exact chemical form.

Add the ligand to `ligand_candidates.tsv` with a unique `candidate_id` and its full `smiles`.
Open **Post-generation screening**, select that candidate, and run **Tox21 measured assay
interference**. A run with one named ligand resolves automatically. A multi-ligand CLI run
can select the candidate explicitly:

```sh
human --screen finished-run --binder-kind ligand --screen-method tox21_interference --screen-candidate compound_01
```

The lookup runs offline. Expand **Results by assay condition and tested sample** to review
the deposited calls, sample IDs and replicate readings. Fluorescence results distinguish
blue, green and red light in HEK293 or HepG2 cells and in each cell-free medium.
PubChem substance IDs identify separate samples even when those samples share a structure.
Each missing observation is shown for its own sample and condition. The technical record
preserves the reference version that produced the result.

The picker recommends this lookup when the installed reference contains an observation
for the nominated chemical form. For each PubChem assay (AID) and sample (SID), the
program treats **Inactive** as a pass and **Active** as a fail for interference in
that condition. An inconclusive call, a missing reading or unspecified stereochemistry
leaves the decision open. No fitted value replaces the deposited call. Different samples
can disagree, so there is no combined verdict. These are previously measured optical
effects, and they cannot establish whether a candidate is safe.
See the [firefly luciferase deposit](https://pubchem.ncbi.nlm.nih.gov/bioassay/1224835)
and the [Tox21 interference study](https://www.nature.com/articles/s41598-020-60747-3).

For example, in the blue HEK293 cell-free assay, 4-methylumbelliferone was active with
a fitted potency of 10 µM. Curcumin had a fluorescent response and a fitted potency of
14.1254 µM, and the depositor called it inconclusive. The fitted number alone cannot
settle whether an experiment detected interference. [Original assay records](https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/720681/CSV?sid=144203936,144204354)

The verified release `19bcb2cae5c108ec890999df999e136921e5159d32518a8e7c079a01677b5073`
uses RDKit 2025.09.6. Of 135,499 deposited sample–assay observations, 126,918 could be
matched to an exact chemical form. The index covers 8,299 distinct structures and 12,299 of
13,126 sample IDs. It retained 9,816 of 10,486 samples in each fluorescence condition and
9,126 of 9,667 in the luciferase assay. Of the 827 excluded sample IDs, 673 had conflicting
structures, 151 lacked a usable structure in the substance deposit, and 3 lacked one in an
assay record. These are counts of reference coverage. They do not estimate the accuracy of
another assay or the probability that a new compound interferes.

## Preview atom positions on the results page

Under **Structures**, open **Edit atom preview** in the disease, complex or binder
view. Click an atom to pin it. To reach an atom behind another one, focus the
**Atom in view** slider and use the arrow keys. Each step selects one atom in
the current view. The number shows its position in that view's list. Press Home
on the slider to clear the pin.

Change the X, Y or Z position in angstroms and select **Move atom** or press Enter.
**Advanced tools** adds atoms that were not in the structure. **Line from pinned
atom** writes several copies along X, using the pinned atom's chain and residue.
**Add listed atoms** reads one atom per line: element, name, chain, residue,
component, then x, y and z. Added atoms are included in the download and in a
Proteina run started from this preview. **Remove added atoms** clears them.
**Undo** and **Redo** follow the order of moves across atoms in that view.
**Discard edits** clears the preview. **Reset view** resets the camera.

Close the preview to see the original. Reopen it to see your changes. Switching
designs or coordinate models, or reloading the page, clears the edits. Each view
has its own preview. Retrieved overlays stay unchanged.

Select **Download edited structure** to save a separate PDB or mmCIF in the
source format. The download includes all chains in the source file, plus its
bonds, annotations, and other coordinate models. PDB stores edited coordinates
to three decimal places. The export checks each edited atom's original position
against the source row. Geometry remains unchecked. Existing runs and scores
describe the source structure.

In the **Binder** view, **Download edited binder only** saves an mmCIF with the
binder chains from every coordinate model and the edits from that preview. It
keeps atom annotations and recorded connections within those chains. Use
**Download edited structure** in the same pane for the full complex.

**Folding tools** jumps to the binder and combined-structure controls. Those
tabs use a finished Proteina sequence from an edited structure when that run
has written one. Until then they read the saved structures on this page.

In the complex view and the binder view, **After this design** prepares three
Proteina runs from the saved complex, or from the atom preview when it has
edits. **Refine geometry** adds a little noise and denoises the binder
(`partial_t` 0.8 on backbone and sequence). **Diversify variants** adds more
noise to the binder (`partial_t` 0.3) when a design misses a filter. In both
runs the target backbone and sequence stay conditioned. **Redesign sequence and
side chains** is inverse folding: the binder backbone stays fixed and Proteina
resamples that chain's sequence and side chains in one run, with no separate
packing program. The commands are written under `post-design` or
`edited-inverse-fold` next to the structure, and the page starts
`rfd4-generate` in that folder. The reply names the process and the output
folder. It does not include this machine's path. A second click while that
same command is still running returns the running process instead of starting
another one.

In the complex view and the binder view, **Sequence edited structure with Proteina**
writes an inverse-folding input next to the structure, in `edited-inverse-fold`.
The binder chain keeps those coordinates and its sequence is the part Proteina
redesigns. Every other chain stays fixed. That button starts the same
`rfd4-generate` inverse-folding run. After that run has written a
structure, **Read designed sequence** shows the new sequence. **Optional refold
after the sequence** can record an AlphaFold 3 request or a local refold
request. The FASTA for that request is written only once the new sequence
exists, and the refold is not started. [Inverse folding](../how-to/partial-diffusion.md#inverse-folding) ·
[Refolding](../how-to/refolding.md)

## CellGemma residual gene response

This optional screen reports which genes the model expects to respond differently from
their typical response across treatments in one dataset. A plus means above that
expectation and a minus means below it. Earlier genes in each direction have a larger
predicted departure. For each eligible gene, the decoder estimates the change from its
expression in the selected control profile. The units come from adjusting the RNA counts for
the total amount read and applying a log scale. For example, a gene that usually rises
sharply could rise just a little. It could have a minus sign in the list and a positive
numerical change from the control.

In current or saved results, expand **CellGemma residuals by gene** to see up to 64
recorded entries. Ranks start at zero within each direction. **Unavailable** means
the record lacks a usable estimate. A predicted zero appears as **0**.
When a result in the current screening scope matches the displayed source candidate,
**CellGemma result for this candidate** in the structure viewer opens that result.
The table reports expression predictions only. It provides no atomic coordinates
or recommended edits.

CellGemma reads its local snapshot of `google/cellgemma-e4b`. Run the installer once from the repository root.

```sh
python scripts/install_cellgemma.py
```

Use `python scripts/install_cellgemma.py --have` to check the selected snapshot and the
local interpreter. Set `CELLGEMMA_MODEL` to use a complete snapshot already on disk.

The snapshot contains the language-model weights, the tokenizer, every
bundled decoder, `controls_sample.json` and `kg_sentences.json`. The decoders are
`tahoe`, `l1000`, `emeraldbay`, `sciplex`, `hepg2`, `jurkat`, `k562`, `rpe1`, `vcc`,
`norman`, `parse`, `dong` and `tisch`. This revision's sample controls cover `tahoe`
and `k562` only. Select a bundled cell with `cell_index` or supply a custom
control. A manifest cannot contain both `cell_index` and `control_file`.

For the other eleven decoders, omit both `cell_index` and `control_file` to use the
installed reference for the selected dataset. The picker checks that the profile and
its source record are available. When you run the screen, it copies both files from
the `controls/` folder beside the model snapshot (normally `DATA_PATH/cellgemma/controls/`)
into the finished run. If the source record names a SHA-256 for the decoder's mean
response, screening checks it against the local `mean_delta_global.json`.
For SciPlex it writes `"control_file": "sciplex.json"` and
`"control_source_file": "sciplex.source.json"` in the run's `cellgemma.json`.
The source record describes the cell context and any contributions from other studies.
Subsequent runs use these saved copies. A conflicting filename or an invalid reference
leaves the screen **untested** and the existing files intact.

The local reference set has the following origins.

| Decoders | Control profile |
| --- | --- |
| EmeraldBay, SciPlex | Vehicle-treated cells from each original study. |
| L1000 | An A549 vehicle-control well on Broad's Level 3 scale. Broad measured 965 of the decoder's features directly and inferred the other 10,958. |
| VCC, Norman | Non-targeting controls from each original study. |
| HepG2, Jurkat, RPE1 | Gene-matched projections of the bundled K562 profile. |
| Dong, Parse | Gene-matched projections of the bundled Tahoe profile. |
| TISCH | A compatibility profile combining two pretreatment tumor-cell sources and the bundled Tahoe profile. |

Gene coverage establishes that a decoder can read a file. For an assay-specific
comparison, check that the profile also represents the intended sample, technology and
normalization. [CellGemma preprocessing and assay-specific scales](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf#page=31)

Verify all eleven installed profiles and their source records:

```sh
python scripts/build_cellgemma_controls.py --check
```

The builder preserves verified pairs. It can build cross-study reference profiles from
the local tables below and reports which decoders still lack measured features:

```sh
python scripts/build_cellgemma_controls.py
```

The genes are written in the order of that decoder's `mean_delta_global.json`.
Expression is copied from one bundled cell. When that cell measures the same
HGNC gene under an older symbol, that value is copied. A gene the cell still
does not measure is read from the DepMap 24Q4 bulk expected-count table
(`OmicsExpressionGenesExpectedCountProfile.csv`, CC BY 4.0,
[10.25452/figshare.plus.27993248.v1](https://doi.org/10.25452/figshare.plus.27993248.v1)),
scaled to that cell's library-size total, then transformed with log1p.
A gene that table does not quantify is read from GTEx Analysis V8 open-access
gene read counts, scaled the same way. The lung sample
`GTEX-111CU-0326-SM-5GZXO` supplies genes missing from the A549 DepMap row.
The whole-blood sample `GTEX-111YS-0006-SM-5NQBE` supplies genes missing from
the K562 DepMap row. The matching `.source.json` names the bundled cell, every
renamed symbol, every DepMap gene, and every GTEx gene. A gene none of those
sources measures is left unwritten, and no value is filled in. The DepMap rows
used for genes missing from a Tahoe cell are A549 (`ACH-000681`, `PR-Em6pVT`).
The rows used for genes missing from a K562 cell are K562 (`ACH-000551`,
`PR-jYCMWD`). The DepMap rows and the GTEx samples are bulk RNA-seq, not the
decoder's training cells.

To choose your own control, set `control_file` to a run-local JSON file of at most 8 MiB.
An explicit profile takes precedence over the installed reference. The object has `genes` and
`expression`, and nothing else. The arrays are the same length, and each expression
value belongs to the gene at the same index. The gene set must be exactly the keys of
that decoder's `decoders/<dataset>/mean_delta_global.json`. Names are matched after
uppercasing. A profile paired with a source record must also follow the decoder's gene
order. Expression uses the decoder's baseline scale. Count-based references
record their library-size normalization and log1p transform; L1000 retains the
source platform's processed values. The measurement records the SHA-256 of the profile
and, when selected, its source record. A change to either file during screening
invalidates the result.
A supplied profile can combine measurements from different sources. Even when the treatment
and decoder belong to the same assay family, check the cell context, technology and
normalization before interpreting a numerical change. [Google DeepMind decoder guidance](https://huggingface.co/google/cellgemma-e4b#5-choosing-an-expressiondecoder)

### Import a custom AnnData control

The optional `cellgemma-h5ad` extra supplies the HDF5 reader. The importer reads
a trusted local `.h5ad` file and writes a new JSON profile and source record into
an existing run. It leaves the matrix, existing profiles and run manifest untouched.

This example selects rows whose `condition` is `control`. Set
`ASSAY_LIBRARY_TOTAL` to the normalization total used for the intended assay.

```sh
python scripts/build_cellgemma_controls.py from-h5ad controls.h5ad \
  --run-dir runs/example --dataset sciplex --matrix layers/counts \
  --where condition control --gene-column gene_symbol \
  --biotype-column gene_type --target-sum "$ASSAY_LIBRARY_TOTAL"
```

Merge the printed fields into the run's `cellgemma.json` and remove `cell_index`.
Keep the two files together.

```json
{
  "dataset": "sciplex",
  "control_file": "sciplex.custom.json",
  "control_source_file": "sciplex.custom.source.json"
}
```

- Select the raw-count matrix with `X`, `raw.X` or `layers/<name>`. The reader
  accepts dense, CSR and CSC arrays and uses `raw.var` for `raw.X`. Use
  `--all-cells` only when every row belongs to the same control group.
- `--where` matches the stored column type, including categorical and
  [nullable AnnData columns](https://anndata.scverse.org/en/stable/fileformat-prose.html#nullable-integers-booleans-and-strings).
  Text is case-sensitive. For integers, use decimal digits without leading zeros.
  For booleans, use `true` or `false`. Missing labels never match, even when
  their stored placeholder is zero or false. The reader processes observation
  labels and sparse indexes in blocks.
- The importer uppercases the HGNC symbols in the feature index or the specified
  `--gene-column`. For HGNC IDs or versioned Ensembl gene IDs, pass
  `--hgnc hgnc_complete_set.txt` using the [HGNC tab-separated complete set](https://hgnc.genenames.org/download/archive/).
  This table can also supply the coding annotation instead of `--biotype-column`.
  Ambiguous mappings and duplicate coding symbols stop the import.
- The importer sums raw counts across selected cells, filters to protein-coding
  genes, scales by the total across **all** coding genes, applies `log1p` and
  writes the decoder's gene order. It rejects fractional or negative counts
  and empty libraries. Full imports require every panel gene. Measured zeros stay zero. L1000
  needs its own processed scale and uses the JSON route.
- The source record includes file and selection digests, counts, scaling target
  and assay declaration. It omits the input path, cell names and selection value.
  By default a custom import supports signed mentions only. Add `--assay-matched`
  only after verifying the study, cell context and normalization against the decoder.

#### When a gene panel differs

An HGNC release can use different names or coding annotations from an older
decoder panel. Check the selected feature column and the annotation release
first. For a preview with incomplete coverage, add `--measured-only` to the
import command. Use the two filenames it prints, such as `sciplex.measured.json`
and `sciplex.measured.source.json`.

This option ranks only the measured coding genes shared with the decoder.
All measured coding genes still contribute to the library total. The importer
leaves absent genes out of both ranked lists and never fills them with zeros.
The source record gives the measured and full panel sizes. Unknown identifiers
in an HGNC lookup, ambiguous matches and zero overlap still stop the import.
A preview cannot use `--assay-matched` or produce expression estimates.
It retains signed mentions only for the shared genes.

### Prompt and output settings

Place `cellgemma.json` in the finished run. A small-molecule entry uses the candidate's
SMILES from `ligand_candidates.tsv` when that row exists. Duplicate rows for that
candidate or an unreadable table block the screen. The receipt records the table's
SHA-256 when the table is present, and a change during execution invalidates the result.
If a manifest lists several drugs, supply a SMILES for each one. At least one must match
the candidate's nominated structure when its row is present. Concentrations in pM,
nM, uM, µM, μM, mM or M are rendered in uM using decimal arithmetic.

The [pinned template](https://huggingface.co/google/cellgemma-e4b/blob/6212145e0131d3744171739ea5232afc6aaa7c76/README.md)
uses a distinct format for each modality. A knockdown uses the `Gene knockdown`
label and its knowledge-graph description. A cytokine uses its symbol followed by
its description. A bare symbol in the graph is insufficient. Clinical entries use
only the treatment name. Combinations retain their manifest order. Leave out chat
turns, system messages, thinking tokens and extra prompt labels.

Both lists contain up to 1,000 positive entries ranked in the model's single
precision. The second list ranks the control plus the decoder's mean shift,
clipped at zero. The screen adds the fixed preamble, final `Target` cue and
one Gemma turn wrapper.

For a shorter sample, set `"max_tokens": 1024` or `"max_tokens": 2048`.
The field accepts integers from 1 to 8,192 and defaults to 8,192.
`max_new_tokens` is an equivalent spelling. Use only one of the two fields.
Temperature remains 0.7, top-k 64 and top-p 0.95. The budget counts tokens,
so the number of recognized genes and the elapsed time can vary. The panel
shows how many tokens were generated. An end token in the last position
counts as a completed sample.

```json
{
  "candidate_id": "compound_01",
  "dataset": "tahoe",
  "cell_index": 0,
  "perturbations": [
    {"kind": "small_molecule", "drug_name": "Panobinostat", "concentration": "0.5 uM"}
  ]
}
```

A minimal SciPlex manifest uses the installed reference automatically.

```json
{
  "candidate_id": "compound_01",
  "dataset": "sciplex",
  "perturbations": [
    {"kind": "small_molecule", "drug_name": "Panobinostat", "concentration": "0.5 uM"}
  ]
}
```

Each result records one sample. Read the count of distinct genes separately from the count
of signed mentions. A gene can appear twice, even once in each direction. The list retains
both mentions. For new results, the screen reports **untested** when it recognizes no gene.
It reports **partial** if the output was cut short, its end could not be verified, the
decoder belongs to a different type of experiment, or the source record marks the control
as unmatched. For those partial results, the screen keeps the recognized mentions and
withholds numerical expression estimates. For example, the Norman training study increased
gene expression. A knockdown requests a reduction, so a Norman knockdown result can report
only the sampled gene list. [Norman study design](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344)

Repeated symbols also make a result partial. When the list is otherwise complete and
the decoder matches, the screen can still report numbers for genes named exactly once.
Older receipts can contain numbers for a control marked unmatched or a Norman knockdown.
The summary explains the mismatch and omits those numbers. Earlier saved runs recorded a
token count without recording how the sample ended. When you reopen one, the summary
shows its signed counts and marks completion as unknown.
The original values remain available in its technical record.

### Full expression profiles

For complete, compatible samples with unique signed mentions, **Download expression
profile (CSV)** in the local screening panel provides one row per gene on the control
panel. The JSON receipt stores `expression_profile` with parallel `genes`,
`predicted_expression` and `predicted_lfc` arrays. The zero-based `decoded_indices`
locate mentioned genes in that panel, in generation order.

The CSV column `residual_source` distinguishes `decoder` values from
`mean_baseline` values. Unmentioned genes retain the mean prediction, so their
change from the control can be nonzero. The change is predicted expression minus
control on the dataset's own scale. A residual sign can differ from this change.

The signed preview in the browser and MCP shows up to 64 mentions. Open
**Explore expression profile** in the browser to search the full panel by
part of a gene symbol. Use **Source** to separate decoded and baseline rows.
**Vs. control** filters by change from the control. The bars use one scale
across all pages and filters. **Sort by** can order genes by expression,
absolute change or signed change.

The table shows 25 rows at a time. **Save matches (CSV)** includes every
matching row in the selected order and preserves the stored numeric precision.
**Download expression profile (CSV)** always saves the full panel in its
original order. Search and filtering run locally in the browser.

The panel checks the saved profile's digest, dimensions, scope and signed
rows before enabling either export. New receipts also bind the profile to
its recorded inputs and sampling settings. A warning appears if the run's
current inputs differ or cannot be checked. A verified historical profile
remains available in that case. Partial samples, inconsistent profiles and
older receipts without full vectors have no profile download.

On held-out treatments, the correlation between predicted and measured changes was 0.56
on Tahoe and 0.28 on SciPlex. The average response across treatments scored 0.26 and 0.10
on those same tests. These figures describe how closely the overall pattern followed the
measurements. An individual prediction needs confirmation in a comparable lab assay.
CellGemma is a research tool with no validated role in patient care. [Google DeepMind model card](https://huggingface.co/google/cellgemma-e4b#benchmark-results)

New results record the exact decoder mean file's SHA-256. The `revision` field is the
common commit identified by the local Hugging Face download records for the selected
model files. It is null when those records are missing, inconsistent or stale.
`expected_revision` identifies the release the installer requests. The saved settings
also record the sampling temperature, token limit, `top_k` and `top_p`. The weights occupy
about 15.5 GB in bfloat16. On a smaller GPU the runner can keep part of the model in system memory.

## Small-molecule aqueous solubility

For a finished ligand run, place one SMILES in `ligand_smiles.txt` and run
`human --screen RUN --binder-kind ligand`. A fixed conditioning ligand receives one
prediction across all generated pockets. To nominate several compounds, supply a
UTF-8 `ligand_candidates.tsv` with this exact tab-separated header and a unique ID
per nomination. When both files exist, this screen reads the TSV. The single-ligand
file accepts an optional title after the SMILES. The TSV requires a plain SMILES
in each structure cell. Candidate IDs describe the supplied list independently of
the pocket files.

```tsv
candidate_id	smiles
aspirin	CC(=O)Oc1ccccc1C(=O)O
caffeine	Cn1c(=O)c2c(ncn2C)n(C)c1=O
```

For a standalone check with the installed `ligand-safety` extra, run
`python scripts/screen_extras.py admet-solubility 'CC(=O)Oc1ccccc1C(=O)O'`.
The CPU worker loads the bundled ADMET-AI v2 ensemble locally. It checks the
endpoint definition and the five regression checkpoint hashes against the installed
distribution. Each result names the method, endpoint and unit.

`screen.json.ligand_solubility` reports the native `Solubility_AqSolDB` prediction
as `predicted_log_s`, the base-10 logarithm of aqueous molar solubility. For example,
−2 on this scale means 0.01 mol/L. The model takes the molecular graph as its input.
The AqSolDB measurements come from nine sources with differing experimental conditions.
Solubility at a specified pH or temperature, the behavior of a formulation and
prospective prediction error require separate evidence. This measurement has no
pass threshold. [AqSolDB dataset](https://doi.org/10.7910/DVN/OVHAW8) ·
[ADMET-AI endpoint definitions](https://github.com/swansonk14/admet_ai/blob/main/admet_ai/resources/data/admet.csv)

The [archived teaching comparison](#admet-ai-archived-comparisons) reports
whether the prediction is above or below −4 log₁₀(mol/L). The reference line
has no effect on the screening verdict.

`inputs` maps every nomination to its compound ID or a blocker. Equivalent isomeric
SMILES share a result, including equivalent atom orderings and atom-map annotations.
Stereochemistry, isotopes, charge and salt fragments are retained. The local
`structures` map identifies the graph behind each compound ID. The ID contains the
SHA-256 of its canonical isomeric SMILES and is stable across input orderings made
with the same canonicalizer. The service exposes
the IDs, predictions and coverage. Invalid molecules, repeated candidate IDs and
unavailable predictions remain visible. `partial` means some nominations or compounds
lack results. The standalone command exits with status 2 for partial or untested output.

## fastsolv organic-solvent solubility

Use fastsolv to choose which pure organic solvent and temperature conditions
to test for the saturation solubility of a neutral small-molecule solid. Use
conditions relevant to the planned experiment and verify the solubility in
that solvent and solid form. Aqueous samples, pH effects, solvent mixtures,
and formulated products require measurements under their own conditions.
[fastsolv study](https://doi.org/10.1038/s41467-025-62717-7)

In a finished ligand run, nominate structures in `ligand_candidates.tsv` with
`candidate_id` and `smiles` columns, or put one SMILES in `ligand_smiles.txt`.
A screen accepts up to 16 selected solutes. Use a single connected, neutral
molecule containing carbon and 4–50 heavy atoms. Supported elements are H, C,
N, O, F, P, S, Cl, Br and I. Isotopes and radicals are outside the input scope.

Place `fastsolv.json` in the same directory. Specify 1–8 distinct solvent and
temperature pairs using `temperature_k` from 295 to 323 K inclusive. The
permitted solvent IDs are `acetone`, `acetonitrile`, `dimethyl_sulfoxide`,
`dimethylformamide`, `ethanol`, `ethyl_acetate`, `isopropanol`, `methanol`,
`tetrahydrofuran`, and `toluene`. This range is the workflow's input limit.

```json
{"version": 1, "conditions": [{"solvent": "ethanol", "temperature_k": 312}]}
```

Use the project's Linux CPU Python environment with Torch 2.6 or newer and
the `fastsolv` extra for descriptors. The four verified checkpoints total
about 0.90 GB. Add `--checkpoints DIRECTORY` to use local copies. Predictions
run offline with the installed checkpoints.
[Official fastsolv checkpoints](https://doi.org/10.5281/zenodo.13943074)

```sh
uv pip install ".[fastsolv]"
python scripts/install_fastsolv.py
human --screen finished-run --binder-kind ligand --screen-method fastsolv
python scripts/screen_extras.py fastsolv finished-run
```

For one candidate, add `--candidate ID` to the standalone command and use an
exact ID from `ligand_candidates.tsv`. The panel saves results in `screen.json`
under `method_selection.prepared_measurements.fastsolv`. Each predicted
candidate and condition has `log_s` and `ensemble_sd`, both in `log10(mol/L)`.
These report the four-member mean and population standard deviation.
The candidate view keeps each solvent and temperature separate and retains
the unrounded readings. All fastsolv outcomes remain undecided. Neither the
predicted value nor the spread has a pass threshold. An unsupported input
or missing prediction cannot establish solubility.

In the published solute-held-out tests, the authors evaluated FASTPROP before
forming the four-member ensemble. Its RMSE was 0.83 log units on SolProp and
0.95 on Leeds. Respectively, 78.1% and 73.8% of predictions were within a
factor of ten of the measurement. The spread between the four members has no
calibrated interval coverage. Measure saturation solubility in the intended
solid form when choosing between solvents with similar estimates.
[Benchmark and model methods](https://doi.org/10.1038/s41467-025-62717-7)

The published training used organic-solvent observations from BigSolDB after
excluding water. Its source records express solubility as a mole fraction,
which the authors converted to molar solubility before training. The aqueous
ADMET-AI model uses AqSolDB and addresses aqueous solubility.
[BigSolDB training source](https://doi.org/10.5281/zenodo.6984601) ·
[fastsolv training preparation](https://github.com/JacksonBurns/fastsolv/blob/main/paper/data/krasnov.py)

## Jazzy hydration and hydrogen-bond descriptors

Use Jazzy to compare how related neutral ligands interact with water and to
interpret changes in hydrogen-bond donor and acceptor strength. The hydration
free energy describes transfer of the nominated molecular state from gas to
water. Saturation solubility also depends on the solid form and experimental
conditions. Measurements at a chosen pH and temperature are needed for
decisions specific to those conditions.
[Jazzy study](https://doi.org/10.1038/s41598-023-30089-x)

In a finished ligand run, put candidates in `ligand_candidates.tsv` with
`candidate_id` and `smiles` columns, or put one SMILES in `ligand_smiles.txt`.
Up to 32 selected candidates can be screened. Use one connected molecule
containing carbon, with 2–40 heavy atoms and with all atomic formal charges
zero. Supported elements are H, C, N, O, F, P, S, Cl, Br and I. Specify stable
stereochemistry in the nominated microstate. Salts, isotopes and radicals
are outside the supported input scope.

Install Jazzy 0.1.4 from the active Linux x86-64 project environment. The
installer builds an isolated Python 3.12 CPU environment with RDKit 2024.3.1
and Kallisto 1.0.10. The screen generates a single 3D conformer using ETDG
with seed 11 and at most 64 embedding attempts, then requires MMFF94 minimization to
converge within 200 iterations.
[Jazzy release](https://pypi.org/project/jazzy/0.1.4/)

```sh
python scripts/install_jazzy.py
human --screen finished-run --binder-kind ligand --screen-method jazzy
python scripts/screen_extras.py jazzy finished-run
```

Add `--candidate ID` to the standalone command for one exact ID from
`ligand_candidates.tsv`. The panel saves the result in `screen.json` under
`method_selection.prepared_measurements.jazzy`.

The total hydration free energy and its apolar, polar and interaction terms
use kJ/mol. Molecular strengths for C–H donors, X–H donors with X other than
carbon, and acceptors are dimensionless sums. The model was fitted to Gerber's experimental
hydration data. Its external test on 3,313 Guthrie compounds reported 9.19
kJ/mol RMSE and 5.89 kJ/mol MAE, with larger errors for some flexible,
internally hydrogen-bonded or aggregation-prone compounds. Use the results
as descriptors when reviewing comparable molecules.
[Jazzy benchmark](https://doi.org/10.1038/s41598-023-30089-x) ·
[Jazzy descriptor definitions](https://jazzy.readthedocs.io/en/latest/cookbook.html)

The separate `jazzy_availability` check asks whether the program returned all
seven descriptors for this nomination. All seven valid values pass, including
zeros. A candidate-specific `jazzy_geometry_unavailable` response fails this
check. The hydration calculation remains untested in that case. The sign and
magnitude of the energy never determine this verdict.

The main application and the isolated worker each validate the molecular form
with their own RDKit version. If the worker rejects the form before embedding,
it reports `jazzy_worker_unsupported_candidate` and keeps the submitted graph
digest. Both kinds of unsupported input stay undecided, as do calculation
errors. A service error or batch with no usable results cannot establish a
candidate failure by itself. Coverage is the fraction of submitted candidates
with complete returns, including undecided submissions in the denominator.
The run verdict is unchanged. Older records may group worker input rejections
with geometry problems. Rerun the screen to distinguish those cases.

## ToxScan saved toxicity predictions

Use `toxscan` to review a previously exported author-platform result while
choosing a confirmatory assay for a small molecule. Place the candidate's
identifier and SMILES in `ligand_candidates.tsv` and keep the original CSV
download for import. The local reader uses RDKit to match the
molecule, including its specified stereochemistry. It runs on CPU.
[Authors' export platform](https://funmg.dp.tech/Toxscan)

In the finished-run picker, select a named ligand and choose **Prepare a
ToxScan website request**. Copy the displayed structure if you want to submit
it to the authors' service. After downloading their result, choose the CSV
and press **Verify and import prediction**. Submitting on the website is the
step that sends the molecule to the service. The picker verifies the saved
bytes and the requested molecular graph locally.

The equivalent local commands are

```bash
python scripts/screen_extras.py toxscan-request RUN_DIRECTORY --candidate ligand_1
python scripts/screen_extras.py toxscan-import RUN_DIRECTORY downloaded.csv --candidate ligand_1 --expected-structure-sha256 REQUEST_STRUCTURE_DIGEST
```

Use the `structure_sha256` printed by the first command. The importer writes
the original CSV and a version 2 `toxscan.json` binding the identifier, graph
and export digests. Repeating the import verifies existing matching files.
A different saved result requires its own run directory. Attribution to the
author platform depends on where the operator obtained the export.

The reader also accepts existing version 1 manifests in this form.

```json
{
  "version": 1,
  "candidate_id": "ligand_1",
  "source": "https://funmg.dp.tech/Toxscan",
  "export_sha256": "<64 lowercase hexadecimal characters>"
}
```

Select **ToxScan saved toxicity predictions** or run
`python scripts/screen_extras.py toxscan RUN_DIRECTORY`. The reader preserves
the authors' individual yes/no calls, the domain assessment and the reported
similarity. Blank endpoint cells stay unreported. The picker recommends a
matched, in-domain result with a reported classification. A result with
unknown or outside-domain status remains available for manual review. The
study's similarity measure is the mean Tanimoto similarity to the ten closest
training structures. The study used similarity strictly above 0.679 for its
in-domain group. Where the displayed score and explicit flag disagree under
that rule, the picker keeps the original values and leaves selection to the
reviewer. The export does not identify its serving checkpoint.
Every complete picker or MCP result includes `candidate_id_sha256`, the SHA-256
digest of the UTF-8 nomination identifier, and `structure_sha256`, the digest of
the canonical molecular graph representation. When the privacy filter withholds
the identifier, the board shows a prefix of the nomination digest so the
operator can still identify the result.

New receipts record identity check version 2, which rejects stereochemistry
the parser cannot preserve and bonds that do not specify a unique molecular
graph. The reader can display a version 1 receipt from an earlier run.
Re-import the original export to verify that match under the current checks.

The reader keeps the five numeric outputs on their source display scale.
The web exporter labels all five with the same unit, including the
bioconcentration factor. Their physical units and transformations need
independent verification before quantitative use.

Each reported classification includes its assay, study AUROC, fraction
correct and standard deviations over ten random-seed runs in
`classification_validation`. Blank calls have no entry. AUROC measures how
often a positive ranks above a negative. Accuracy also depends on how many
test compounds fall into each class. For Ames, the reported AUROC was 0.879
and accuracy was 0.876. An Ames flag can prioritize a bacterial
reverse-mutation assay. For the 10 micromolar hERG IC50 cutoff, AUROC was
0.671 and accuracy 0.655. Use a direct channel assay when that decision
matters. The four cardiac columns use different cutoffs on the same compound
set. Their agreement does not count as independent replication.
The five CYP columns describe inhibition of the named human enzymes. Follow
up a flagged isoform with an inhibition assay. The twelve Tox21 columns
describe activity in individual pathway assays.
[hERG data](https://doi.org/10.1039/C5TX00294J), [CYP data](https://pubmed.ncbi.nlm.nih.gov/31644282/)
and [Tox21 assays](https://tripod.nih.gov/tox21/challenge/about.jsp).
The public release supplies code and data partitions. The inference script
requires ten separately trained checkpoints. This integration reads saved
predictions locally. [Supplementary Tables S1 and S2](https://doi.org/10.1021/acs.est.5c04614.s001)
and [authors' inference script](https://github.com/FanmengWang/ToxScan/blob/5eecd78a645366fbd2564ccb1c16032abf05a581/inference.sh).

## Local ToxScan study fingerprint model for Ames

Select **ToxScan study fingerprint model for Ames** to compute a fresh CPU
prediction for a named small molecule in `ligand_candidates.tsv`. The
installed method ID is `toxscan_fingerprint_ames`. Select one candidate when
the table contains multiple ligands. A table with one ligand also supports
whole-run screening. A matching author-platform Ames call makes this local
fit optional because they share study labels. A fingerprint already seen in
training remains available for manual review as a control.

```bash
python scripts/screen_extras.py toxscan-ames RUN_DIRECTORY --candidate ligand_1
```

This locally trained single-endpoint model uses ToxScan's molecular
fingerprint projection and an Ames classification head. It uses 1,024-bit
radius-two Morgan fingerprints with explicit hydrogens. The fingerprint
omits stereochemistry, so distinct stereoisomers can receive the same score.
The full author model also uses a 3D transformer and multitask supervision.
[Authors' architecture](https://github.com/FanmengWang/ToxScan/blob/5eecd78a645366fbd2564ccb1c16032abf05a581/ToxScan/models/ToxScan.py)

Each prediction records the model and archive digests, the nominated graph
and candidate digests, the sigmoid score, and a YES/NO call at 0.5. The
score is uncalibrated. The report identifies prior exposure to the same graph
or training fingerprint. Use the result to prioritize a bacterial
reverse-mutation assay. The picker displays the installed fit's held-out
AUROC, fraction correct and class counts. The results board gives the number
of positives and negatives recovered at 0.5. This lets a reviewer compare
performance with calling every molecule positive on this positive-heavy test set.

The reference CPU fit used 6,245 training and 694 validation structures.
On 731 held-out structures it achieved AUROC 0.806 and accuracy 85.1%.
At 0.5 it detected 587 of 614 positives and correctly called 35 of 117
negatives. An always-positive call would achieve 84.0% accuracy on this
split. Many experimental negatives therefore receive positive flags at this
threshold. Among the 664 test structures with fingerprints absent from
training, AUROC was 0.796. The picker reads the metrics for the installed
weights when displaying a result.

As a separate control, the CLI and screening picker both scored canagliflozin
0.313 (predicted Ames-negative). Its graph was absent from the retained
partitions and its fingerprint was absent from training. The FDA label
reports a negative Ames assay both with and without metabolic activation.
It also records a positive mouse lymphoma assay with metabolic activation,
illustrating why the Ames call applies specifically to the bacterial assay.
[Control structure](https://www.guidetopharmacology.org/GRAC/LigandDisplayForward?ligandId=4582&tab=structure)
and [Invokana prescribing information, section 13.1](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/204042s041s042lbl.pdf).

For a fresh installation, use the project's optional `toxscan` extra and
download the public `dataset.tar.gz` linked from the authors' repository.
Run the following in the configured environment. Extraction stages one
2.52 GB database at a time alongside the 659 MB compressed archive. The
installer fits on CPU and stores the weights and evaluation receipt together
under the active Python environment's `share/toxscan_fingerprint_ames`.
[Study release and data download](https://github.com/FanmengWang/ToxScan/tree/5eecd78a645366fbd2564ccb1c16032abf05a581)

```bash
python scripts/extract_toxscan_ames.py --archive dataset.tar.gz --output ames-labels
python scripts/train_toxscan_ames.py ames-labels
```

The extractor verifies the archive hash, reads each endpoint's label mask and
writes the three official Ames splits. The trainer authenticates the tables,
excludes conflicting and cross-partition graph identities, and selects the
epoch using validation AUROC. It evaluates the selected weights on retained
test structures. This is an internal holdout from the published corpus.
Each installation reports results for the weights it actually loads.

## Small-molecule Ames mutagenicity prediction

Use the optional Ames screen to prioritize bacterial reverse-mutation testing for
a nominated small-molecule lead. It can help select compounds for an experimental
panel. It does not represent a measured Ames result, establish a mutation rate, or
rule out genotoxicity at a low score. Skip it for biologics and for unsupported
forms such as mixtures, disconnected salts, or molecules with unresolved atoms
or radicals. The screen neither removes fragments nor changes protonation or
stereochemistry for a nomination. [OECD Test Guideline 471](https://doi.org/10.1787/9789264071247-en)

In a finished ligand run, supply `ligand_candidates.tsv` with the exact
`candidate_id<TAB>smiles` header or one molecule in `ligand_smiles.txt` for the
whole run. The TSV takes precedence, including when invalid. Use a regular
UTF-8 file no larger than 1 MiB and no more than 256 candidate rows. Use unique,
non-secret candidate identifiers of up to 128 characters, starting with an
ASCII letter or digit and containing only letters, digits, periods, underscores,
and hyphens. Keep structures in the SMILES field, not in the identifier. A
run-level molecule cannot stand in for a specifically selected candidate.
Each SMILES is limited to 4,096 characters and each parsed graph to 256 atoms.

```bash
human --screen finished-run --binder-kind ligand --screen-method ligand_ames
```

The browser's screening picker and MCP `plan_screening` can recommend it for
eligible ligand inputs when the required local assets verify. Use
`run_selected_screens` with `methods: ["ligand_ames"]` for a supplemental result
without changing the stored verdict. A normal run without a screen selection does
not start this prediction automatically.

The isolated CPU worker reuses the installed ADMET-AI v2 classification ensemble
from the `ligand-safety` extra. It verifies the endpoint and all five checkpoint
hashes against the installed distribution before loading and does not download
weights, reference data, or a new runtime. The worker uses no GPU VRAM. Apply the
project's resource checks for the less-than-25 GB disk and at-most-96 GB VRAM
limits to the environment and scratch space you run it in.
[ADMET-AI v2.0.1 endpoint definitions](https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv)

`screen.json.ligand_ames` reports `predicted_ames_probability` on a 0–1 scale,
with the method `admet_ai_ames_v2`, endpoint `AMES`, release identity and training
corpus declaration. Equivalent canonical isomeric graphs share one prediction.
`inputs` maps nominations to hashed compound IDs or named blockers, and
`compounds` gives the score or blocker for each ID. No raw graphs are stored in
this report or returned in its MCP view. `partial` means a nomination or compound
could not be scored. `untested` means no attributable prediction was produced.
The [v2 predictor](https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/admet_model.py)
averages the model scores. Its [author leaves the choice of threshold to the application](https://github.com/swansonk14/admet_ai/issues/29#issuecomment-4472961273).
The picker shows each attributable probability and keeps the check undecided, even
at 0.5. A missing or invalid compound result is reported separately. Neither
AmesFormer-Pro nor ToxScan supplies the cutoff for this model. The existing
verdict stays unchanged.

### ADMET-AI archived comparisons

The [published tutorial](https://link.springer.com/article/10.1186/s13321-026-01289-0)
uses green for an Ames probability below 0.5 and red at or above 0.5. Its
solubility plot uses a separate reference at −4 log₁₀(mol/L). The two
comparisons below use the nominated chemical form in each archived generation.
Both official screens leave the verdict undecided.

| Generation | Ames probability | Tutorial color | Predicted log₁₀(mol/L) | Relative to −4 |
| --- | ---: | --- | ---: | --- |
| G002 | 0.297346 | Green | −0.417382 | Above |
| G001 | 0.576309 | Red | −7.272260 | Below |

The examples are rounded for display. Compare the original numbers before
rounding. Match each input to its compound ID within that method's receipt.
A different screen's verdict on the same file does not apply here.

## Human liver microsomal clearance

Use this optional screen to prioritize human liver microsomal stability assays
for nominated small-molecule leads, or to compare leads on the same predicted
intrinsic clearance scale. Higher predicted values mean faster intrinsic
clearance in that assay. The regression uses the human AstraZeneca microsomal
endpoint `Clearance_Microsome_AZ` and reports its native linear value in
`uL/min/mg` of microsomal protein. It does not convert the value to a log scale
or use the separate hepatocyte endpoint. Do not use it for biologics, to
identify metabolites, or to infer whole-body clearance, dose, or half-life.
Measured microsomal results take precedence over predictions.
[ADMET-AI v2.0.1 endpoint definitions](https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv)
· [AstraZeneca dataset](https://tdcommons.ai/single_pred_tasks/adme/#clearance-astrazeneca)

Nominate molecules in `ligand_candidates.tsv` with the exact
`candidate_id<TAB>smiles` header, or nominate one molecule for the whole run in
`ligand_smiles.txt`. A present TSV always wins, even when invalid. Supply a
regular UTF-8 file no larger than 1 MiB with at most 256 nominations. Use unique
non-secret IDs of up to 128 characters, starting with an ASCII letter or digit
and otherwise containing only letters, digits, periods, underscores, or hyphens.
Each SMILES is limited to 4,096 characters and each parsed graph to 256 atoms.
Use connected, closed-shell organic graphs. No mixture, disconnected salt,
unresolved atom, or radical is accepted. The nominated charge and stereochemistry
are retained. A run-level molecule cannot stand in for a selected candidate.

```bash
human --screen finished-run --binder-kind ligand --screen-method ligand_microsomal_clearance
```

The browser screening picker and MCP `plan_screening` list the method and check
its assets and input prerequisites. Confirm charged nominations and select large
batches explicitly. MCP `run_selected_screens` accepts
`methods: ["ligand_microsomal_clearance"]`. Ordinary runs without a screen
selection do not start it automatically.

The isolated CPU worker reuses the five installed ADMET-AI v2 regression model
files from the `ligand-safety` extra. It verifies endpoint metadata and the
installed distribution's hashes, and does not download model or reference data.
Apply the project's less-than-25 GB disk and at-most-96 GB VRAM resource checks
to the installed environment and scratch space. This screen uses no GPU VRAM.

`screen.json.ligand_microsomal_clearance` records the method
`admet_ai_microsomal_clearance_v2`, endpoint, unit, provider and corpus
provenance, candidate coverage and `predicted_clint_ul_min_mg` for each unique
compound. Equivalent canonical isomeric graphs share one prediction and an
opaque compound ID. Raw graphs are not copied into this report or its MCP view.
Zero remains a real numeric prediction. A negative, nonfinite or unattributed
value does not become a measurement. `partial` means some nominations or
compounds lack predictions. `untested` means none can be reported. No threshold
or change to the existing verdict is applied. In a partial batch, each
candidate's explanation follows its compound ID. A zero prediction keeps its
value and unit. A missing, duplicate or invalid result shows that the candidate
has no attributable prediction. Both cases remain undecided.

The archived clearance check illustrates the difference between a partial
batch and an untested request. The batch had six valid readings and four
invalid results. Three separate requests returned no attributable prediction.
None of these seven missing values counts as a zero or a failed structure.

## Small-molecule Caco-2 permeability and efflux

Select **AstraZeneca Caco-2 permeability and efflux** for a small-molecule
candidate when planning an experimental Caco-2 study, particularly when
intestinal permeability or efflux matters to the intended route. With a declared
oral route, the picker recommends this screen for a small eligible batch.
An unknown route or explicitly local exposure leaves the choice manual. Do not use this screen for proteins, other
biologics, or leads for which these assays are not relevant.

Nominate molecules in `ligand_candidates.tsv` with the exact
`candidate_id<TAB>smiles` header, or one run-level ligand in
`ligand_smiles.txt`. A present TSV always takes precedence. A run-level
ligand cannot stand in for an individual candidate. Use the same nominations
as for [human liver microsomal clearance](#human-liver-microsomal-clearance):
unique IDs, a regular UTF-8 input no larger than 1 MiB, at most 256
nominations, at most 4,096 characters per SMILES, and at most 256 atoms
per graph. Use connected, closed-shell organic molecules. The nominated
charge and stereochemistry are retained. Mixtures and disconnected salts
are not accepted.

```bash
human --screen finished-run --binder-kind ligand --screen-method ligand_caco2
```

MCP `plan_screening` checks the same prerequisites, and
`run_selected_screens` accepts `methods: ["ligand_caco2"]`. The isolated
worker uses the installed `ligand-safety` environment on CPU, with no GPU
VRAM or downloads during screening. An administrator can place the
`az_gnn_mtl_v1.pt` file from the [AstraZeneca v1 release](https://zenodo.org/records/16948542)
at `DATA_PATH/caco2/az_gnn_mtl_v1.pt` or set `RFD4_CACO2_CHECKPOINT` to its
path. The expected size is 1,283,341 bytes. The pinned SHA-256 is
`c979bd0dab17a324e2c0c52c3da0bbe25d93415b7c6b49d62f0e01f6f2a487de`.

`screen.json.ligand_caco2` records `az_gnn_mtl_caco2_v1`, the provider and
corpus provenance, and the per-compound `efflux_ratio` (`Caco2ER`) and
`apparent_permeability` (`Caco2Papp`) heads. The
[model paper](https://doi.org/10.1021/acsomega.5c04861) describes
log-transformed assay labels. The release does not establish a physical-unit
conversion for the checkpoint's outputs, so the record reports signed
`model_score` values only, with scale `native_model_score`. Zero is a valid
score. The heads are two outputs of the same model, not independent opinions.
Do not combine them, compare them to a laboratory threshold, or use them to
assign a transporter, estimate human oral bioavailability, or replace an assay.
The MDCK outputs from the same checkpoint are not reported here.

Equivalent canonical isomeric graphs share one prediction and an opaque
compound ID. The report and MCP view do not include raw graphs.
`unique_predicted` counts distinct compounds with at least one attributable
finite score and `unique_complete` counts those with both. A missing or
unusable head is `untested` with a blocker. A report with scores but incomplete
coverage is `partial`. No threshold or change to the existing verdict applies.
Candidate readings keep each score at its recorded precision and remain
undecided. If only one score is available, its value stays visible and the
other reading gives the blocker. An untested compound contributes no score.
Saved readings must match the original nominations, checkpoint identity
and both sets of results.

## Small-molecule drug-induced liver injury

The standalone DILI screen is retired.
The original receipt for `PMF_01_04450` recorded 0.32858192920684814.
That example passed the prediction availability check only. All 992
recommended cases returned scores. The other 35 drawings were excluded
before prediction. No archived case qualifies as a failure. The other
ADMET-AI screens remain separate.

<details>
<summary>Archived inputs and report fields</summary>

The former ADMET-AI screen reported a model score for nominated small
molecules. Its scope excluded biologics, dose, route, metabolites, individual
susceptibility, BSEP inhibition and clearance. A low score, an unsupported
compound and an untested compound provide no assurance of safety.

The verified [ADMET-AI v2 classifier](https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv)
exposes the human `DILI` head. It scores the positive class of the
[binary TDC DILI task](https://tdcommons.ai/single_pred_tasks/tox/#dili-drug-induced-liver-injury),
which documents 475 drugs. It is not a calibrated clinical probability or an
injury severity scale. The separate
[FDA DILIrank 2.0](https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-rank-dilirank-20-dataset)
reference reports label-based categories. The screen never queried this
reference or established that it was independent of the training corpus.

The screen shared the nomination format used by
[human liver microsomal clearance](#human-liver-microsomal-clearance).
`ligand_candidates.tsv` took precedence over `ligand_smiles.txt`, even when
the TSV was unreadable. A named selection required the TSV. The picker and
MCP recommended eligible small batches with declared systemic exposure.
A bare molecular nomination required manual selection.

The optional worker used the five-model ADMET-AI v2 classification ensemble
from the `ligand-safety` extra. It checked the endpoint and installed wheel
hashes and ran offline on CPU. The manifest check established installation
consistency only. It could not authenticate the publisher.

`screen.json.ligand_dili` records `admet_ai_dili_v2`, `DILI`, provider and
training-corpus provenance, and per-compound `predicted_dili_probability` from
0 to 1. Equivalent canonical isomeric graphs shared a prediction and an opaque
compound ID. The report and its MCP view omitted raw graphs. Incomplete reports
were `partial` when some scores existed and `untested` when none existed.
There was no acceptance cutoff for the score or change to the run verdict.

The separate `dili_prediction` check recorded whether ADMET-AI supplied a prediction.
An attributable score from the verified model passed at any value from 0 to 1,
including both endpoints. Only an explicit model abstention could fail. ADMET-AI
2.0.1 returned no explicit abstentions for accepted drawings. Missing rows, invalid
scores, unsupported inputs and worker errors cannot establish one. Those cases
remain undecided or untested. This check measures prediction availability and
cannot distinguish safer compounds. Reports retain the score beside each
candidate and count repeated nominations separately from distinct compounds.

</details>

## DELPHI paired-antibody polyreactivity

Use **DELPHI antibody polyreactivity (PSR)** to prioritize experimental PSR
measurements for conventional antibodies with a confirmed VH/VL pair. As a
secondary use, compare related paired leads on the same PSR model scale, or
review it beside a separate CHO-lysate polyreactivity result. Keep the two
readouts separate. The PSR training sequences are private, so overlap with
the GDPa1 corpus behind CrossAbSense cannot be verified. Do not use DELPHI for
VHHs, unpaired or swapped chains, or to infer target specificity, serum
behavior, clinical safety, or monomer purity. Measured evidence for the
assay has priority. SEC is a separate readout and is not run by this screen.

In a finished protein run, put the intended **complete variable domains only**
in a UTF-8 `delphi_pairs.tsv` with the exact tab-separated header
`candidate_id<TAB>vh<TAB>vl`. Use the run's example ID for each nomination.
A nomination is the user's statement of pairing, not a pair inferred from the
structure or row order. Nominate the original VH and VL together, without Fc,
constant domains, linkers, tags, gaps, or ambiguous amino acids. The file is
limited to 64 rows and 1 MiB. Each domain fits a nontruncating 135-residue
window. Local ANARCII numbering must recover a complete heavy domain and
kappa or lambda light domain, and the HCDR3 at IMGT 105–117 including
insertions must fit 1–25 residues. The leading framework Cys is not part of
this input. A Cys at the first CDR3 position is declined rather than passing
it through the upstream pipeline's ambiguous leading-Cys shortcut.

```bash
human --screen finished-run --binder-kind protein --screen-method delphi_psr
```

The browser and MCP `plan_screening` check for the pinned local model and a
nomination in scope. `run_selected_screens` accepts `methods: ["delphi_psr"]`.
The picker can preselect an eligible single nomination. Review larger or
incomplete inputs before selecting them. Legacy screening without an explicit
selection does not start this tool.

Install only `FINAL_psr_filter_onehot_transformer_onehot_ipi_psr_trainset.pt`
from the [IPI DELPHI v4 release](https://zenodo.org/records/21823887), not the
full archive. It is 7,204,447 bytes with SHA-256
`5bcd6accfd832c88f582b8206a27b5930f3cbf3a442eba0c59695ebb6f6d8b81`.
Run `python scripts/install_delphi_psr.py path/to/the_downloaded_checkpoint.pt`
from the installed project environment. The default destination is
`DATA_PATH/delphi/FINAL_psr_filter_onehot_transformer_onehot_ipi_psr_trainset.pt`.
An administrator may also set `RFD4_DELPHI_PSR_CHECKPOINT` to a local copy of
the same checkpoint. The worker rechecks the digest and loads weights only
on CPU. It does not download models or use a protein language model.

`screen.json.delphi_psr` reports per-pair `predicted_psr_pass_probability`,
the model's 0–1 score for its PSR pass class. Higher means lower predicted
polyreactivity for the IPI PSR label. The report carries the method, release,
coverage, corpus provenance and the digest of the nomination file without
outputting protein sequences.

The project’s `psr_filter` flag passes an unrounded score **at or above 0.85**
and fails a lower score. This project rule applies only to DELPHI PSR.
The [v4 checkpoint](https://zenodo.org/records/21823887)
has an empty threshold field. The authors’ [loader](https://github.com/proteininnovation/delphi/blob/c3d20122c86ad4c3f8142a4ae571bcf5b9912ded/models/transformer_onehot.py#L1765-L1774)
therefore uses 0.5 and their [prediction code](https://github.com/proteininnovation/delphi/blob/c3d20122c86ad4c3f8142a4ae571bcf5b9912ded/delphi.py#L1395-L1412)
includes equality. The [registry value of 0.4812](https://github.com/proteininnovation/delphi/blob/c3d20122c86ad4c3f8142a4ae571bcf5b9912ded/config/model_registry.yaml#L209-L223)
and the authors’ default of 0.5 are reference values only.

Missing scores and invalid evidence stay undecided. A blocked pair keeps its
reason. The flag describes a model prediction only. It supplies no experimental
measurement, has no established calibration outside that assay population
and leaves the overall run verdict unchanged.

## Therapeutic peptide red-cell assay evidence

The standalone reader is retired.
Saved measurements retain their provenance. Of 220 archived picker checks, six lacked supplied evidence
and 214 had an inapplicable input type. No check produced a candidate verdict.
The three values in the [earlier review](../../reports/screening-signals-batches-01-08.md)
were software fixtures and cannot supply real pass or fail examples.

<details>
<summary>Archived inputs and report fields</summary>

The red-cell reader kept the formulation, species and assay conditions with
each supplied measurement. It separated human and animal observations.
Results depend on the formulation, species and test conditions. An in-vitro
measurement cannot establish clinical safety. See the
[experimental comparison of hemolysis assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC9917735/).

The former reader expected a regular UTF-8 `peptide_rbc_evidence.tsv` file
in the finished run with this tab-separated header.

```text
candidate_id	observation_id	formulation_id	source_id	species	matrix	context_id	concentration	concentration_unit	exposure_minutes	hemolysis_percent	controls_qc
```

- `candidate_id` is the exact example ID of an unambiguous finished candidate,
  not the opaque MCP selection key. `observation_id` must be unique within that
  candidate. The two together identify a row. Replicate observations require
  separate IDs and are not averaged.
- `formulation_id`, `source_id`, and `context_id` refer to the exact tested
  formulation or lot, originating report and documented assay context.
  These opaque identifiers allowed up to 96 characters, starting with an
  ASCII letter or digit, with letters, digits, periods, underscores or hyphens
  thereafter. They excluded patient or donor identifiers, sequences and file
  paths. Candidate matching alone could not authenticate a report or verify
  chemical identity.
- `species` is one of `human`, `mouse`, `rat`, `rabbit`, `dog`, `pig`, `sheep`,
  `cow`, or `cynomolgus`. `matrix` is `washed_rbc` or `whole_blood`.
- `concentration` and `exposure_minutes` are the positive, finite values stated
  by the source, with the latter expressed in minutes. The allowed concentration
  units were `uM`, `ug/mL` and `mg/mL`. The reader kept units and contexts separate.
- `hemolysis_percent` is a finite, exact reported percentage on the 0–100
  scale, without a `%` symbol. Numeric values must round-trip without a change
  to their stated value. A reported zero stays zero. An inequality,
  censored result, concentration-at-effect endpoint, or ambiguous range is not
  treated as an exact percentage. Keep it in the source report for manual review.
- `controls_qc` is `accepted` only when the originating assay documents
  acceptable positive and negative controls. `failed`, `not_reported`, or a
  blank value keeps the observation untested. There is no built-in assay QC
  rule or safety cutoff.

The file limit was 256 rows and 256 KiB, including for a single candidate.
The browser and MCP could recommend a complete set of qualified human
observations. Animal or mixed records required manual selection.

`screen.json.peptide_rbc_evidence` keeps each observation and its provenance
separate. `reported` means the supplied rows met the input contract, not that
the candidate passed an assay. `partial` means only some submitted rows are
reportable. `untested` retains a named blocker and does not imply zero
hemolysis. The digest identifies the exact bytes read. The reader recorded
supplied measurements only. It made no predictions, set no cutoff and
left the run verdict unchanged.

</details>

## MolProbity whole-model geometry

Use **MolProbity geometry** to check the coordinates of a protein or peptide
finalist before spending effort on experimental validation. It can also
compare geometry across alternative models of the same construct, provided
you compare the same readout and inspect its denominator. Do not use a model
with good local geometry as evidence of binding, correct folding, or safety.
The screen evaluates the **whole submitted model**, including any target
chains. Its numbers are not attributed to the designed chain alone.

This screen runs CCTBX Ramalyze and Rotalyze on the original coordinates.
They report favored, allowed, and outlier counts on their own eligible
denominators. Short, discontinuous, or incomplete models may have fewer
eligible torsions, and their counts are not interchangeable. The independent
clashscore counts Probe2 serious clashes per 1,000 evaluated atoms. Reduce2
rebuilds hydrogens in temporary scratch with side-chain flips disabled. It does
not modify the source file or replace the native distance-only clash screen.
The picker reports the four CCTBX 2025.11 summary goals separately. For
[Ramalyze](https://github.com/cctbx/cctbx_project/blob/v2025.11/mmtbx/validation/ramalyze.py#L433-L469),
more than 98% of evaluated backbone sites must be favored and fewer than
0.2% may be outliers. For [Rotalyze](https://github.com/cctbx/cctbx_project/blob/v2025.11/mmtbx/validation/rotalyze.py#L276-L288),
more than 98% of evaluated side chains must be favored and fewer than 0.3%
may be outliers. Equality misses each goal. Each decision uses the original
counts and its own denominator. An unavailable measurement stays undecided.
The [MolProbity Next summary](https://molprobity.lbl.gov/help/) grades
clashscore by percentile. This provider reports a raw rate, so the program
does not assign it a percentile or verdict. There is no combined MolProbity
decision or change to the main screen.
[MolProbity reference distributions](https://pmc.ncbi.nlm.nih.gov/articles/PMC5734394/)
· [CCTBX v2025.11 native validators](https://github.com/cctbx/cctbx_project/tree/v2025.11/mmtbx/validation)

Choose the existing finished candidate model. The screen reads the canonical
generated mmCIF file, including gzip or Zstandard variants, without
reconverting it to PDB first. It accepts single coordinate models containing
the standard amino acids and optional waters. It does not remove ligands or
other unsupported residue types to produce a deceptively clean score. The
clash component also needs complete, occupied heavy atoms and identifiers
compatible with the pinned contact implementation. Backbone-only structures
may still have useful backbone torsions, but they cannot report all-atom
clashscore. An empty denominator is `untested`, never zero outliers.
If CCTBX rejects a B-factor that cannot fit its internal format, the screen
reports `molprobity_b_factor_format`. Some older files contain `nan` in
`_atom_site.B_iso_or_equiv`. The checker leaves these files unchanged and
does not count a parser failure as a missed geometry goal.

Each model is limited to 8 MiB encoded, 16 MiB expanded, 16,000 input atoms,
and a 1,000 Å extent along any axis. A run-wide selection may include up to
eight models. For larger runs, choose a single finalist in the browser or
through the candidate-scoped MCP tool. The picker recommends one eligible
finished model when the pinned runtime is installed, and leaves multi-model
selections manual. MCP `run_selected_screens` accepts
`methods: ["molprobity_geometry"]`. The optional `screen.json.molprobity_geometry`
record keeps metric-specific blockers and a SHA-256 digest of the exact expanded
coordinates measured. A `partial` result means at least one metric or model
could not be reported.

```bash
human --screen finished-run --binder-kind protein --screen-method molprobity_geometry
```

Install `cctbx-base==2025.11` with `numpy==1.26.4` in a separate CPU Python
3.12 environment. The default discovery location is
`DATA_PATH/molprobity/venv/bin/python` on Linux or WSL. A trusted administrator
can set `RFD4_MOLPROBITY_PYTHON` to another compatible interpreter. Keep the
main RFD4 environment unchanged. Use the pinned
[CCTBX chemistry archive](https://github.com/cctbx/cctbx_project/releases/tag/v2025.11)
and install only its protein validation references with the project's normal
Python environment:

```bash
python scripts/install_molprobity_data.py chem_data-2025.11-pyhe0d8492_0.conda \
  --python "$DATA_PATH/molprobity/venv/bin/python"
```

The installer verifies the publisher's SHA-256, leaves any existing chemistry
library intact, and builds the reference caches offline. With only the CCTBX
wheel installed, unavailable components remain `untested`; the wheel alone
does not contain the full chemistry references. Screening is entirely local
and makes no web submission.

## Dimorphite-DL ligand protonation states

Use Dimorphite-DL to prepare plausible protonation states for a small molecule
when the pH window for an assay or docking protocol is known. For a secondary
comparison, run the same ligand in separate run folders with the pH window
chosen for each condition. The method applies empirical substructure rules.
Use QupKake for microscopic pKa estimates and dedicated workflows for tautomer
search and docking. Measuring populations or validating a candidate requires
separate evidence.
[Method](https://doi.org/10.1186/s13321-019-0336-9) ·
[Dimorphite-DL 2.1.0](https://pypi.org/project/dimorphite-dl/2.1.0/)

In a finished ligand run, supply `dimorphite.json` with all three fields. The
example window of pH 6.8–7.4 suits a near-neutral protocol when it matches the
planned conditions.

```json
{"version": 1, "ph_min": 6.8, "ph_max": 7.4}
```

Choose finite values with `0 ≤ ph_min ≤ ph_max ≤ 14`. Equal limits request a
single pH. The screen has no default window and uses the release's precision
factor of 1.0. Name candidates in `ligand_candidates.tsv` with the header
`candidate_id<TAB>smiles`, or supply one SMILES in `ligand_smiles.txt`. The table
takes precedence. Supply single-component, closed-shell organic molecules as
plain SMILES up to 512 characters and 80 heavy atoms. Include the intended formal
charge and known stereochemistry. Supported elements are H, B, C, N, O, F, Si,
P, S, Cl, Br and I. Isotopically labeled molecules, radicals and mixtures leave
the candidate `untested`. Select up to 32 entries per run. A molecule with more
than 32 possible states under the rules stays `untested` with
`variant_budget_exceeded`.

Install the optional `dimorphite` extra in the project environment and select
the method for the finished run.

```bash
uv pip install ".[dimorphite]"
human --screen finished-run --binder-kind ligand --screen-method dimorphite_dl
```

To run the stand-alone wrapper, use
`python scripts/screen_extras.py dimorphite finished-run`. Add `--candidate ID`
to evaluate one named entry from the TSV. The wrapper prints JSON and exits
with code 2 for `partial` or `untested` results. The finished-run screen saves
results in `screen.json` under `method_selection.prepared_measurements.dimorphite_dl`.
Each candidate's state set contains canonical SMILES and total formal charge.
The record includes the verified release's SMARTS-table checksum. MCP output
marks structure fields withheld when the existing sequence redaction applies.
The returned structures preserve connectivity and defined stereochemistry while
allowing protonation and charge to vary. A molecule with no recognized ionizable
sites is `untested` with `no_recognized_sites`. The candidate table shows the
reported state count, an explicit absence of recognized sites, or the reason
the calculation could not be verified. This also applies when every candidate
is `untested`. An unchanged structure alone cannot distinguish a validated
neutral state from an input echoed after a search found no sites. The program
uses the worker's site counts to distinguish these outcomes. State counts and
formal charges have no acceptance threshold.

The separate `dimorphite_state_availability` check passes when at least one
validated state is returned, including a state with formal charge zero. It
fails only on an explicit candidate-level `no_recognized_sites` response.
Unsupported inputs, variant limits, validation errors and worker failures stay
undecided. An empty batch alone cannot establish a failure. The rate counts
validated returns among individually attributed results, including undecided
cases in the denominator. This check leaves the native status unchanged and
does not assess molecular quality or estimate which state predominates.

## CREST ligand conformer sampling

Use CREST to prepare several low-energy geometries of one ligand state for
geometry review or downstream calculations. Choose the protonation, tautomer
and stereochemical state before running this screen. It uses the reduced
`--quick` iMTD-GC search at the gas-phase GFN2-xTB level on the CPU.
[CREST sampling study](https://doi.org/10.1039/C9CP06869D) ·
[CREST 3.0 methods](https://doi.org/10.1063/5.0197592)

Place `crest.json` and the prepared SDF in the finished ligand run directory.
Use a local ASCII filename and give all three manifest fields.

```json
{"version": 1, "candidate_id": "lead_A", "structure": "lead_A.sdf"}
```

The SDF must contain one 3D record with the exact candidate ID as its title.
Use one neutral, closed-shell organic molecule with explicit hydrogens and
fully specified stable stereochemistry. The screen retains the input atom
order and checks the chemical identity against a matching `ligand_candidates.tsv`
row when one is available. The SDF limit is 256 KiB, with 4–32 heavy atoms and at most 96 total
atoms. Supported elements are H, C, N, O, F, P, S, Cl, Br and I. Salts, mixtures,
isotopes and unresolved stereochemistry are outside this workflow's scope.

Install the pinned CREST 3.0.2 release from the active Linux x86-64 project
environment. Add `--archive PATH` to use a local copy of the official archive.
Each search uses two CPU threads and has a 240-second time limit.

```sh
uv pip install ".[crest]"
python scripts/install_crest.py
human --screen finished-run --binder-kind ligand --screen-method crest
python scripts/screen_extras.py crest finished-run --candidate lead_A
```

The standalone command also accepts the run directory alone. The panel saves
the local coordinate ensemble in `screen.json` under
`method_selection.prepared_measurements.crest`. It reports native total
electronic energy in Hartree and relative energy in kcal/mol from the lowest
validated conformer in that run. The output contains up to 32 validated
conformers and flags truncation. Compare the reported energies only within
that ensemble. Solution populations, the bound pose and experimental potency
require their own evidence.

CREST counts and energies are measurements only. The candidate result stays
undecided for both complete and partial runs. It shows the retained, rejected
and omitted counts, the lowest total energy and the relative energy span of
the retained entries. Repeated entries can appear, so the count alone cannot
establish how many distinct geometries the search found. Public results keep
the energy table and omit atom coordinates. An untested run has no candidate
reading.

[CREST 3.0.2 release](https://github.com/crest-lab/crest/releases/tag/v3.0.2) ·
[CREST ensemble format](https://crest-lab.github.io/crest-docs/page/documentation/coords.html)

## PROPKA structure-dependent pKa

The standalone PROPKA screen is retired.
Existing reports keep their measurements and original
statuses. A partial report gives no pass or fail verdict on the structure.

<details>
<summary>Archived inputs and report fields</summary>

The PROPKA 3.5.1 reader recorded structure-dependent estimates for ionizable
groups. Each protein or complex had its own report. A comparison of bound
and unbound structures required matching groups by identity.
[PROPKA protein method](https://doi.org/10.1021/ct100578z) ·
[PROPKA ligand and coupling method](https://doi.org/10.1021/ct200133y)

The run directory contained a prepared PDB and a `propka.json` manifest
with two required fields.

```json
{"version": 1, "structure": "candidate.pdb"}
```

The optional `assay_ph` field recorded a finite pH from 0 to 14. A named
selection required an exact `candidate_id` in the manifest.
The reader expected one PDB model without alternate locations or insertion
codes, at least 10 distinct amino-acid residues, at most 40,000 atoms and at
most 8 MiB. It required distinct chain IDs, explicit PDB `TER` records
between protein chains and heavy-atom occupancy above zero and at most one.
Missing terminal atoms made a report partial. The reader used the supplied
coordinates unchanged and required a protein environment.

The panel stored results in `screen.json` under
`method_selection.prepared_measurements.propka`.
Each group retains its structural identity. The folded pKa estimate and the
native reference model pKa are distinct values. Review any incomplete-input or
coupling flags alongside the estimate. A disulfide group is reported as unscored.
Reported ligand groups describe the nominated complex. A free-ligand pKa or
an assay decision requires evidence for that experiment.
[PROPKA 3.5.1 release](https://pypi.org/project/propka/3.5.1/)

</details>

### Reading a partial PROPKA result

The report keeps two separate pieces of evidence. `incomplete_input` records a
warning or a missing terminal atom. An unscored group can also make the report
partial when that flag is false. Check both the flag and the group rows.

The program automatically selected the unchanged public PDB files
[1UBQ](https://www.rcsb.org/structure/1UBQ) and
[1CRN](https://www.rcsb.org/structure/1CRN) in separate folders. Neither input
triggered a warning. For 1UBQ, all 26 listed groups had numeric estimates. For
1CRN, 8 of 14 did. The six unscored positions matched the endpoints of all three
disulfide bonds in the file. The [release code](https://github.com/jensengroup/propka/blob/v3.5.1/propka/group.py#L500-L505)
uses `99.99` as a placeholder for these positions. The reader leaves both pKa
fields empty. The counts describe coverage of the listed groups only.

## QupKake microscopic pKa

Place `qupkake.json` containing `{}` beside the finished ligand run, then run
`human --screen RUN --binder-kind ligand`. Supply `ligand_candidates.tsv` with
the header `candidate_id<TAB>smiles`, or one structure in `ligand_smiles.txt`.
The candidate table takes precedence when both exist. To use an SDF, set
`{"input":"sdf"}` and supply `ligand_candidates.sdf`. The record title identifies
each candidate. An untitled record receives an ID from its file ordinal.
One distinct molecular graph is scored once across all pocket designs.

The default profiles the supplied protonation state and tautomer. Setting
`"tautomerize": true` asks the upstream workflow to enumerate tautomers and rank
them with GFN2-xTB in implicit water when several exist. Both input formats
regenerate coordinates with the recorded RDKit seed. The output names the input
and selected states, including when the tautomer search changes the structure.
Submit a single connected, closed-shell species with explicit charge and the
intended stereochemistry. Submit each desired salt component or protomer separately.

Each value in `screen.json.qupkake` describes one aqueous microscopic pKa,
on the dimensionless acid-dissociation scale. A `basic` nomination adds a proton
to the selected state. An `acidic` nomination removes one. Each site identifies
the protonated and deprotonated structures, the actual atom that gains or loses
hydrogen and the atoms nominated by the site model. Atom maps start at one.
For an individual nomination, `source_atom_indices_by_map[map - 1]` gives the
zero-based atom ordinal in its original SMILES or SDF, including any preceding
explicit hydrogens. The local record contains the atom-mapped structures. The MCP
views return their identifiers, site values and coverage.

A compound with two successful site-head evaluations and zero nominations is
recorded as `no_sites`. An unscored nomination carries a blocker. Site coverage
can be incomplete even for a compound with several predictions. A `complete`
batch means that every input and every model nomination was processed. The screen
supplies no macroscopic pKa, pH-dependent species fractions or pass threshold.
The authors used ChEMBL structures, CREST assignments and predicted pKa labels
for pretraining, followed by experimental pKa fine-tuning. Their pretraining
assigned each most acidic or most basic estimate to the lowest-energy conjugate.
Additional transitions in polyprotic compounds have weaker support. Aliphatic
carbon acids were absent from training. Screening accepts the represented
elements H, C, N, O, S, P, F, Cl, Br and I. SAMPL6 was one of the authors'
published benchmarks. [Method and training](https://doi.org/10.1021/acs.jctc.4c00328) ·
[Release data](https://github.com/Shualdon/QupKake/tree/f7a294e91929e4e4f0a7100ad5cf5a64a34a7d4f/data)

The separate `qupkake_prediction_availability` check passes a drawing with at
least one validated microscopic pKa, including zero. A partial result can pass
and retains its incomplete coverage and blockers. Only an explicit `no_sites`
result fails. Errors, including failure to prepare a 3D conformer, stay
undecided. A batch can be `complete` even when a drawing fails this check.
The verdict describes whether QupKake returned a value. It says nothing about
prediction accuracy or whether a pKa is desirable. Saved verdicts require the
original local structure and site records for verification.

### Local CPU runtime

The reviewed backend uses the released Linux x86-64 xTB 6.4.1 executable and a
separate Python 3.10 environment. On Linux or WSL, the following commands prepare
a new installation with `uv` and Git. Run them once from the project root.

```bash
qupkake_root="$HOME/.local/share/rfproteina/qupkake-f7a294e-cpu"
mkdir -p "$qupkake_root"
git clone https://github.com/Shualdon/QupKake.git "$qupkake_root/source"
git -C "$qupkake_root/source" checkout --detach f7a294e91929e4e4f0a7100ad5cf5a64a34a7d4f
uv venv --python 3.10 "$qupkake_root/env"
qpython="$qupkake_root/env/bin/python"
UV_CACHE_DIR="$qupkake_root/cache" uv pip install --python "$qpython" \
  'torch @ https://download.pytorch.org/whl/cpu/torch-2.1.2%2Bcpu-cp310-cp310-linux_x86_64.whl' \
  torch-geometric==2.4.0 pytorch-lightning==2.1.0 torchmetrics==1.2.1 rdkit==2022.9.5 \
  numpy==1.26.4 pandas==2.1.4 scipy==1.11.4 scikit-learn==1.3.2 'setuptools<81'
qpackages=$("$qpython" -c 'import sysconfig; print(sysconfig.get_path("purelib"))')
printf '%s\n' "$qupkake_root/source" > "$qpackages/qupkake-release.pth"
chmod u+x "$qupkake_root/source/qupkake/xtb-641/bin/xtb"
.venv/bin/python scripts/screen_extras.py qupkake 'c1ccncc1'
```

Set `QUPKAKE_PYTHON` to the worker interpreter for a custom installation.
The worker verifies the scientific modules, the three checkpoints, the xTB binary
and its GFN2 parameter file before scoring. Each distinct compound gets its own
scratch directory, a single CPU thread and a ten-minute timeout. The standalone
CLI also accepts `--sdf FILE` and `--tautomerize`. It exits with code 2 for a
partial or untested batch and retains per-input results in its JSON output.

## SyGMa human metabolite predictions

SyGMa proposes structures to check in a human metabolite-identification experiment.
Install the project’s `sygma` extra to obtain RDKit with InChI support. From the
project environment, install the release rule tables and try one parent compound.

```bash
python scripts/install_sygma.py
python scripts/screen_extras.py sygma 'CC(=O)Nc1ccc(O)cc1'
```

The installer checks the SHA-256 of the official SyGMa 1.1.0 source archive.
For an offline installation use `--from-archive SyGMa-1.1.0.tar.gz`.
Set `SYGMA_RULE_ARCHIVE` to select a custom archive location. Each worker verifies
the two rule tables before use. Inference runs on CPU. The release contains 148
phase I and 27 phase II transformations. Ridder and Wagener used human metabolism
records in the MDL Metabolite Database to assign empirical rule scores.
Training membership for an individual compound is
unknown. [Method](https://pubmed.ncbi.nlm.nih.gov/18311745/) · [Release](https://pypi.org/project/SyGMa/1.1.0/)

For a finished ligand run, create `sygma.json` containing `{}` beside the
generated structures and run `human --screen RUN --binder-kind ligand`. Provide
`ligand_candidates.tsv` with columns `candidate_id` and `smiles`, or one
structure in `ligand_smiles.txt`. The table takes precedence. To nominate
`ligand_candidates.sdf`, set `"input": "sdf"` in the manifest. The standalone
command accepts the same file through `--sdf FILE`. Each nomination retains its
ID or SDF title. An untitled SDF record receives a file ordinal. Aliases of one
isomeric structure share one calculation across all pockets. Submit individual
connected, closed-shell organic molecules in their intended protonation and
stereochemical states. A disconnected salt receives a named blocker.

The default runs one phase I cycle followed by one phase II cycle. Set
`phase1_cycles` and `phase2_cycles` to nonnegative integers totalling one to
four. For example, `{"phase1_cycles":0,"phase2_cycles":1}` requests direct
phase II products. The corresponding CLI options are `--phase1-cycles` and
`--phase2-cycles`. For each product the screen reports the permitted pathway
with the largest product of empirical rule scores. Ranking starts at one for
each parent. Equal scores share a rank. Intermediates can skip a phase or cycle.
Each reported structure retains more than 15% of the input’s heavy atoms,
traced across transformations. The unchanged parent is excluded from the count.

Read `screen.json.sygma.parents[].products` for the rank, score, rule-by-rule
pathway, standard InChIKey, formula, exact mass in Da for the represented charge,
and number of unspecified stereoelements. Look up each `product_id` in the
local `structures` dictionary for isomeric SMILES. The local MCP service returns
the ranked identifiers and pathways and keeps the SMILES dictionary on disk.
SyGMa can propose a glucuronide while leaving the sugar stereochemistry
unspecified. Check the full stereochemical structure as well as connectivity
when comparing with an authentic standard. Scores alone establish neither
metabolite abundance nor toxicity.

A completed parent with no eligible product reports `no_products`. Missing or
damaged rules, unsupported inputs, and exceeded computation limits report a
named blocker. Limits include 256 parent heavy atoms, 120 seconds per parent,
2,048 distinct combinations of a structure and its surviving parent atoms, 1,024 matches per rule application
and 25,000 cumulative reaction matches per parent. Incomplete parents receive
no ranking. Failed nominations remain in the reported input count.

The separate `sygma_prediction_availability` check passes when SyGMa returns
at least one ranked product for the nominated parent. Only the explicit
`no_products` result fails. Both outcomes count as completed searches.
Input errors, worker failures and computational limits stay undecided.
The verdict depends on the declared phase counts and the retained-atom
filter. It does not assess metabolite abundance, safety or prediction
accuracy. The program verifies the local structure dictionary before
displaying decisions. The public view omits that dictionary, so use the
original local record to verify a decision again.

## MetFrag measured spectrum comparison

**Archived reference.** MetFrag is retired from new screens. This section describes legacy inputs and saved results only.

The retired MetFrag screen compared nominated compounds with one measured
tandem mass spectrum. Its input represented one positive-mode precursor with
the `[M+H]+` adduct. Confirming identity requires evidence from an authentic
standard under comparable experimental conditions.
[MetFrag method](https://doi.org/10.1186/s13321-016-0115-9) ·
[Identification confidence](https://doi.org/10.1021/es5002105)

The archived `metfrag.json` manifest had seven fields. The TSV filename
referred to a file in the same run directory.

```json
{
  "version": 1,
  "peaks": "product_ions.tsv",
  "adduct": "[M+H]+",
  "precursor_mz": 195.08879,
  "precursor_ppm": 10,
  "fragment_ppm": 10,
  "fragment_da": 0.001
}
```

The instrument's monoisotopic precursor m/z ranged from 20 to 1,500. The
precursor window was 0.5–50 ppm around the measured ion m/z. The reader
compared candidate masses after converting them to `[M+H]+`. Product-ion
matching added the 0–0.05 Da and 0–100 ppm tolerances. At least one product
tolerance had to be positive.
[MetFrag CLI parameters](https://ipb-halle.github.io/MetFrag/projects/metfragcl/)

The TSV header was `mz` and `intensity`, separated by a tab. The file limit
was 64 KiB with 3–500 distinct centroid product ions, each with m/z at least
1 and below the measured precursor and finite positive intensity up to 10¹⁵.
These three rows illustrate the format with a measured caffeine spectrum.
[MassBank caffeine record MSBNK-mFam-MC23_000485](https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-mFam-MC23_000485&raw=)

```tsv
mz	intensity
83.0601	226
108.0511	342
138.0649	776
```

The former reader took up to 32 named entries from the `candidate_id` and
`smiles` columns of `ligand_candidates.tsv`, or a single entry from
`ligand_smiles.txt`. A single-candidate selection required a unique exact ID.
Eligible records represented neutral, connected organic molecules with 4–40
heavy atoms and elements H, C, N, O, F, P, S, Cl, Br and I. The reader excluded
isotopes, radicals and atom-mapped entries.

The archived check used Java 21 in an isolated network namespace and the
[MetFrag 2.6.11 release](https://github.com/ipb-halle/MetFragRelaunched/releases/tag/v2.6.11).
The panel saved results under
`method_selection.prepared_measurements.metfrag` in `screen.json`. Read the
raw `FragmenterScore` with the explained and used peak counts. Compare scores
for candidates tested against the same spectrum with the same settings.
The program processed each distinct eligible structure once. Multiple IDs
could share a canonical isomeric SMILES and each ID retained its own result.
The program evaluated stereoisomers and distinct tautomeric graphs separately. The
`comparison` field counts tested nominations, distinct tested structures and
distinct structures sharing the highest positive raw score. If every tested
structure explains zero peaks, the count of top-scoring structures is zero.
The board derives these counts from the candidate rows when opening older results.
A candidate outside the precursor mass window is
`untested`. When no product ion matches a candidate, the result records
`no_matches`.

## OpenAntigens human target evidence

The standalone lookup is retired.
The [archived lookup](../../reports/screening-signals-batches-01-08.md)
reproduced five source flags. A deliberately invalid value was rejected in a
separate software test. Neither result gives a verdict for a structure.

The archived picker recorded 197 individual checks and 23 whole-run checks.
Among the whole runs, seven lacked a nomination, ten had an unresolved
nomination and six had an inapplicable input type. The provider was installed.
None of the 220 checks led to a recommendation or a candidate verdict.

<details>
<summary>Archived inputs and report fields</summary>

The OpenAntigens lookup recorded the human target's secreted, GPI-anchored,
single-pass or multipass classification. It also recorded whether the release
included AlphaFold, PDB, InterPro, family or assembly context. A PDB flag
indicates a deposited structure. An unset flag indicates a gap
in that source's coverage for this snapshot. The result describes the run
target. Binding, expression and cross-reactivity require evidence for the
individual candidate and assay.
[OpenAntigens methods](https://openantigens.org/methods.html)

The lookup ran offline against the compact human index and accession
mapping from the 2026-11-01 snapshot.
The OpenAntigens paper describes the earlier 2026-07-23 release.
[November release metadata](https://openantigens.org/portal_metadata.json) ·
[OpenAntigens paper](https://doi.org/10.1093/nar/gkag1051) ·
[Data terms](https://openantigens.org/terms.html)

The lookup read the exact canonical UniProt accession from the generation
or job record. In a standalone directory or a run missing this information,
`openantigens.json` supplied it instead. A nomination had to agree with
any recorded target.

```json
{"version": 1, "target_accession": "P00533"}
```

The panel saved the lookup in `screen.json` under
`method_selection.prepared_measurements.openantigens`.

</details>

## P2Rank receptor pockets

The standalone P2Rank screen is retired.
All ligands in an archived run share the same receptor map.
Neither a candidate selection nor an ID added to a saved report gives that
ligand a verdict. The archived reference comparisons stay unscored.

<details>
<summary>Archived inputs and report fields</summary>

P2Rank ranked pockets on one receptor for the whole run. The centers and
residue identifiers referred to that receptor's coordinate frame. These
records establish neither ligand ranking nor binding.
[P2Rank method](https://doi.org/10.1186/s13321-018-0285-8)

The run contained a receptor PDB, CIF or mmCIF file and a three-field
`p2rank.json` manifest.

```json
{"version": 1, "receptor": "receptor.pdb", "structure_source": "xray"}
```

The reader expected one model with at least 20 amino-acid residues, at most
40,000 atoms and identifiable chains and residues. The file limit was 8 MiB.
The source declaration had to match any recorded method metadata. The `xray`
profile required a positive B-factor on at least one amino-acid heavy atom.
The `alphafold`, `predicted`, `cryoem` and `nmr` sources used the `alphafold`
profile, which omitted B-factors.

The former screen used Java 17–24 and Gemmi. Its limits were one CPU thread,
a 2 GiB Java heap and two minutes. The installer verified the archive checksum
and recorded installed file hashes.
[P2Rank 2.5.1 release](https://github.com/rdk/p2rank/releases/tag/2.5.1)

The panel stored results in `screen.json` under
`method_selection.prepared_measurements.p2rank`. Each pocket has a native score,
a probability specific to the selected model, a center in Ångströms in the
receptor frame, and residue IDs from the supplied structure. An accepted
header-only report records `complete` with an empty pocket list.

</details>

## AutoDock Vina fixed-pose score

The standalone `vina_pose` screen is retired.

<details>
<summary>Archived inputs and report fields</summary>

The archived `vina_poses.json` beside `inference_samples/` recorded each
design's sample ID, the mmCIF `label_asym_id` for each partner, the ligand
component ID and manifest-relative paths to the PDBQT files. A single author
chain can contain both a protein and several ligand copies. The label IDs identify which
copy supplied the coordinates. This example selects the mouse Abl kinase domain labelled
A and the imatinib copy labelled G in the deposited structure. [PDB 1IEP](https://www.rcsb.org/structure/1IEP)

```json
{
  "samples": {
    "binder_0": {
      "receptor": "prepared/receptor.pdbqt",
      "ligand": "prepared/ligand.pdbqt",
      "receptor_chains": ["A"],
      "ligand_chain": "G",
      "ligand_component": "STI",
      "center": [15.190, 53.903, 16.917],
      "size": [20, 20, 20]
    }
  }
}
```

The archive used the AutoDock Vina 1.2.7 CPU executable. The receptor
comprised the selected standard protein chains. The ligand was one noncovalent
organic component. The reader expected a single model with unambiguous
conformers, a rigid receptor and one unwrapped PDBQT pose in the same
coordinate frame as the finished complex. Protonation, charges, donor and
acceptor types and the torsion tree came from that preparation. The receptor
excluded water, cofactors and other chains. A declared covalent or metal link
to the ligand blocked scoring.

Every observed heavy atom must match exactly once by element and position to within
0.000501 Å per Cartesian axis, the rounding allowance for PDBQT. Receptor residue and
atom names must also agree. The report identifies whether an embedded component atom
list, a molecular formula, or only the observed coordinates supported the ligand inventory.
Where the CIF supplies bond data, it also reports the number of aromatic/aliphatic carbon
types and heavy-atom torsion bonds checked against the component.

The `center` and `size` arrays used Å in x, y, z order. The supplied box had
to contain the ligand heavy atoms. The original Vina function scored fixed
poses with one CPU thread, seed 1 and 0.375 Å grid spacing. The adapter
limited each PDBQT file to 32 MiB, grid allocations to four million points
and execution to 120 seconds per pose. It recorded the score in kcal/mol,
the preparation and executable hashes and the version.
The original function was fitted on PDBbind affinities. Interpreting its score as a
measured affinity or applying a selection cutoff requires separate assay calibration.
[Vina method](https://doi.org/10.1002/jcc.21334) · [Upstream fixed-pose example](https://autodock-vina.readthedocs.io/en/latest/docking_python.html) · [Executable release](https://github.com/ccsb-scripps/AutoDock-Vina/releases/tag/v1.2.7)

`screen.json` stores per-design results under `vina_pose.samples`. Each discovered
structure counts once, including unreadable files and designs missing settings.
`unmatched_manifest_ids` lists manifest entries with no corresponding structure.
Rows with a blocker carry `status: untested`. These descriptive scores have no
pass/fail threshold and do not enter the screening verdict.

</details>

### Vina archived reference

The picker recommended the public 1IEP reference
individually and in its single-entry folder. The archived run selected
Vina explicitly after that recommendation. The saved score was −12.513 kcal/mol.
The [original review](../post-generation-method-review.md) also recorded
an artificial control. That altered copy cannot supply a second real example.
In the four-entry test, one entry reproduced the reference score and three
stayed untested. Neither the control nor the untested entries count as failures.

## CellProfiler chromogenic tissue and chip imaging

The standalone `cellprofiler` screen is retired.

<details>
<summary>Archived inputs and report fields</summary>

The CellProfiler 4.2.8 reader measured DAB intensity in hematoxylin-counterstained
brightfield images from human frozen tissue or chips. A reviewer outlined the
anatomical region in each field. The reader separated the two stains with
the built-in presets and measured the DAB channel inside each mask. These
regional means could preserve signals obscured in whole-slide averages.
The source images, tissue identity, reagent assignments and
control performance still need review by the study pathologist.
[UnmixColors](https://cellprofiler-manual.s3.amazonaws.com/CPmanual/UnmixColors.html)
and [MeasureImageIntensity](https://cellprofiler-manual.s3.amazonaws.com/CPmanual/MeasureImageIntensity.html).

The archived CPU-only CellProfiler container had digest
`sha256:fec440caa2b44edf80f9bd440a3d8c6b214d72437332ad2586a32d79e2eae2a4`. It required
no model weights and occupied 3.27 GB unpacked. In one batch of four
2,048 × 2,048-pixel fields the worker reached 702 MB peak resident memory.
The container limit was 3 GiB.

This `cellprofiler.json` example compares renal cortex on candidate and
isotype-control sections from the same coded specimen. The manifest linked
the candidate ID, reagent lots, staining batches and acquisition identifiers
to the images. The specimen key and acquisition log stayed in the lab.

```json
{
  "stains": "hematoxylin_dab",
  "fields": {
    "cortex_test": {
      "role": "candidate", "candidate_id": "antibody_A", "reagent_id": "test_lot_17",
      "material": "human_frozen_tissue", "specimen_id": "specimen_01",
      "tissue": "Kidney", "region": "Cortex", "assay_batch": "batch_01",
      "acquisition_id": "scan_profile_01",
      "image": "fields/test.png", "mask": "fields/test_cortex.png"
    },
    "cortex_isotype": {
      "role": "isotype_control", "reagent_id": "isotype_lot_03",
      "material": "human_frozen_tissue", "specimen_id": "specimen_01",
      "tissue": "Kidney", "region": "Cortex", "assay_batch": "batch_01",
      "acquisition_id": "scan_profile_01",
      "image": "fields/isotype.tif", "mask": "fields/isotype_cortex.png"
    }
  },
  "comparisons": [
    {"comparison_id": "kidney_cortex_01", "candidate_id": "antibody_A",
     "test": "cortex_test", "negative": "cortex_isotype"}
  ]
}
```

Each comparison required an independently acquired `isotype_control`
or `no_primary_control`. The test and negative fields had to match on
material, specimen, tissue, region, staining batch and acquisition settings.
An optional `"positive": "field_id"` referred to a field with
`"role": "positive_control"`. It could come from another specimen or an
`assay_control` such as a cell pellet. Its staining batch and acquisition
settings had to match those of the test field. The report records whether a
positive control was measured. A reviewer assessed its staining.

Each field had a lossless 8-bit RGB image in PNG or classic TIFF format and a
separate, nonempty binary mask on its own pixel grid. Masks used 1-bit pixels
or 8-bit grayscale values of 0/1 or 0/255. Files used top-left orientation and
run-relative paths. Region sizes could differ between sections. Each specimen
had a separate field and each region had its own mean and median.

The limits were 20 MiB per file and 4,194,304 pixels per field. The manifest
allowed up to 1,024 fields and 512 comparisons. A request allowed up to 4 GiB
of encoded image and mask data and 1,073,741,824 image pixels. A field used in
several comparisons counted once.

The picker and MCP used the same reader. Archived results appear in
`screen.json → method_selection → prepared_measurements → cellprofiler → comparisons`.
The field ID, image hash and mask hash identify the measured region.
The signed `test_minus_negative_mean_dab` is the difference between two regional
means on CellProfiler's normalized intensity scale. The report retained negative
differences and kept donors and anatomical regions separate. A field could
appear in several comparisons under its ID. The reader checked for conflicting
uses of identical pixels across eligible fields even when returning measurements
for only one candidate.

The `human_chip` label identified similarly stained chip images. A reagent-control contrast
measures staining background. Establishing a treatment effect requires biological
comparators. These image measurements alone cannot establish antibody specificity,
tissue injury, or absence of cross-reactivity in an unexamined tissue.

</details>

### CellProfiler archived evidence

The former picker checked the nominated comparisons, field metadata and local files.
With the reader installed, it recommended a selection when every comparison was ready.
A partially prepared selection stayed manual. With no ready comparison it reported
the blocker. The reader decoded the images and checked for conflicting uses of identical pixels.

The two saved software tests used the same synthetic images and a placeholder
structure. Both runs were selected explicitly. A separate check measured the whole
[public image](https://scikit-image.org/docs/stable/api/skimage.data.html#skimage.data.immunohistochemistry)
and its central region. Those regions share one image and have no matched negative
field. Neither check supplies a pass or fail example for a generated structure.

## Canagliflozin gut, liver and kidney reference control

The standalone control is retired.
Both archived reports retain their selection records. The 12 summary values and time profiles
matched with and without the ten drawings. The picker excluded the folder
without a nomination and all 20 individual checks of the same ten drawings.
These reports have no individual pass or fail result.

<details>
<summary>Archived inputs and report fields</summary>

This control used the published human pharmacokinetic model for canagliflozin.
The Mamidi 2014 reference scenario specified a single oral dose of 188 mg,
a body weight of 75 kg and fasting glucose of 5 mM. Gut, liver and kidney
readouts were predictions. The clinical study provided measured systemic
exposure and excretion. Comparisons depended on matching analyte, compartment,
elapsed time and units. Tissue injury requires separate evidence.
[Published model and experiment definitions](https://github.com/matthiaskoenig/canagliflozin-model/tree/0.8.0)

The picker recommended the installed control for runs with a valid
`canagliflozin_pbpk.json` nomination. The results were specific to
canagliflozin and applied to the run as a whole.

```json
{"version": 1, "scenario": "oral_reference"}
```

The isolated CPU solver simulated 170 hours. The report gives parent
concentrations in gut lumen, liver tissue, kidney plasma
and venous plasma at 0, 1, 2, 4, 8, 12 and 24 hours, in micromoles per liter.
It also gives first-day exposure summaries, 48-hour urinary metabolite amounts
and 168-hour recovery values.

For a seven-day mass-balance comparison, the six-participant clinical study
recovered a mean of 32.5% of the administered radiolabel in urine and 60.4%
in feces. The reported comparison used the corresponding 168-hour modeled
amounts as a fraction of the administered molar dose. Modeled totals cover
the drug-related species represented in the SBML.
The report's `recovery_168h` field gives these percentages for urine and feces,
the study mean for each route and the signed difference in percentage points
(simulation minus study mean). Reading an older saved result computes the
comparison from its original micromole amounts.
[Clinical study, Table 15](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2013/204042Orig1s000ClinPharmR.pdf)

The model authors used data from 22 clinical studies for calibration and
evaluation. They reported overprediction of the change in parent exposure
under hepatic impairment, for which one study was available. The archived
absorption, metabolism and excretion comparison used the fixed healthy reference.
[Model evaluation](https://www.preprints.org/manuscript/202601.2095)

In a local CPU run, model release 0.8.0 predicted 30.37% urinary and 57.58%
fecal recovery at 168 hours. The clinical means above exceed those predictions
by 2.13 and 2.82 percentage points. These are checks against a study used in
model development. The model and isolated Linux solver occupied 223 MB of disk
(rounded up), and the reference solver used about 95 MiB peak RAM.

</details>

## PK-Sim human organ exposure

The standalone `pksim` screen is retired.

<details>
<summary>Archived inputs and report fields</summary>

The former PK-Sim 12.3.173 screen ran on CPU. One nomination identified one
individual human PBPK simulation and one dosed compound. The output could
include a separately modelled, undosed analyte from that scenario. Comparisons
depended on matching the compound, compartment, regimen and time window.
Concentration alone cannot establish organ injury.
[PK-Sim simulations](https://docs.open-systems-pharmacology.org/working-with-pk-sim/pk-sim-documentation/pk-sim-simulations)

The pinned portable Windows release measured 109 MB compressed and 237 MB
extracted. WSL used Windows executable interop and a Windows-accessible cache.
The cimetidine control below used CPU only. Recording four concentration curves
for that scenario gave an observed peak solver working set of 541 MB on Windows. Memory
use depends on the model and the number of requested outputs.
A local registration bound the exact project snapshot bytes, compound name and
full standard InChIKey. PK-Sim compound names are modeler-defined. The screen
derived a separate candidate InChIKey from the submitted SMILES.

This `pksim.json` example identified the original OSP cimetidine project and
its individual IV simulation. The registered digest had to match the manifest
digest. Re-exporting a project can change its digest.
[Exact reference snapshot](https://github.com/Open-Systems-Pharmacology/Cimetidine-Model/blob/ee1d8f6e933298a79f8a0dd7be47fffa6e02cd7c/Cimetidine-Model.json)

```json
{
  "samples": {
    "cimetidine_control": {
      "model_sha256": "314c835349119455bc5c60c16febbf301b55de97eb0f3e4279313949b4b6f8aa",
      "simulation": "iv 100 mg (5 min), Grahnen 1979, n=3",
      "compound": "Cimetidine",
      "outputs": ["Organism|PeripheralVenousBlood|Cimetidine|Plasma (Peripheral Venous Blood)"]
    }
  }
}
```

The corresponding `ligand_candidates.tsv` entry used the same candidate ID.
[Cimetidine identity](https://pubchem.ncbi.nlm.nih.gov/compound/2756)

```tsv
candidate_id	smiles
cimetidine_control	CC1=C(N=CN1)CSCCNC(=NC)NC#N
```

Runs with only `ligand_smiles.txt` could use the ID `run_ligand` for a
run-level request. The `outputs` field listed the concentration observers
from the registered project.

The picker and MCP used the same method. The finished-run report stores each
case in `screen.json → method_selection → prepared_measurements → pksim → samples`.
Each curve retains its native concentration and time units, exact output path,
time points, and simulated values. `grid_cmax` is the highest sampled
concentration and `grid_tmax` is the first sampled time attaining it.
`auc_trapezoidal` integrates between `auc_start` and `auc_end` on the native
grid. Blood, whole tissue, interstitial fluid and lumen are distinct quantities.
The native export and project each have a SHA-256 digest. The reader recorded
unusable scenarios individually. The report gives no safety verdict.

The reader allowed up to eight candidate scenarios, eight concentration paths
per scenario and 8,192 concentration values per scenario. It excluded population
simulations, scenario-local building-block overrides, coadministration, amounts,
fractions and excretion rates. The timeout was 180 seconds per model execution.
[PK-Sim release](https://github.com/Open-Systems-Pharmacology/PK-Sim/releases/tag/v12.3.173)

</details>

### PK-Sim archived control

The picker recommended the same cimetidine scenario
for the candidate and its folder. Each run reproduced all 241 recorded time
points in each of four profiles. Both registered models refer to the same
compound. The two runs verify reproducibility and give no structure verdict.
The separate EPA httk screen keeps its own input checks.

## EPA httk steady-state exposure screen

Choose **EPA httk steady-state exposure** for batch prioritization of small
molecules that already have usable human hepatocyte clearance and plasma
protein binding measurements in the package. It shows how modeled plasma
concentrations vary across an adult population under the same reference
scenario. As a secondary use, compare the estimate with more detailed PK
work for the *same substance* and a compatible exposure scenario. Do not
pool these values with concentration–time curves, clearance, bioactivity, or
hazard scores. [EPA httk overview](https://www.epa.gov/comptox-tools/high-throughput-toxicokinetics-httk-r-package)

Supply up to 32 named small molecules per batch. In this example,
`ligand_candidates.tsv` contains two tab-separated columns.

```tsv
candidate_id	smiles
caffeine	Cn1c(=O)c2c(ncn2C)n(C)c1=O
acetaminophen	CC(=O)Nc1ccc(O)cc1
```

Save the matching nominations in `httk.json`.

```json
{
  "scenario": "human_oral_unit_intake",
  "candidates": {
    "caffeine": {"cas": "58-08-2", "dtxsid": "DTXSID0020232"},
    "acetaminophen": {"cas": "103-90-2", "dtxsid": "DTXSID2020006"}
  }
}
```

RDKit derives the full standard InChIKey from each submitted structure. Its
CAS number, EPA substance ID and InChIKey must match one record in the pinned
DSSTox release. EPA httk must independently resolve both identifiers to one
curated row. A mismatch, ambiguous association, or missing reference leaves
the candidate untested. The compact index covers 14,980 CAS/DTXSID pairs
with an unambiguous standard InChIKey in the intersection of the two releases.
Further assay and model requirements determine which of these can be simulated.
[EPA DSSTox release](https://doi.org/10.23645/epacomptox.5588566.v8).

The fixed model is EPA httk 2.7.4 `calc_mc_css` with `3compartmentss`, a
standardized oral intake of **1 mg/kg/day**, and the `mg/L` total-plasma
readout. It uses 1,000 seeded direct HTTK-Pop resamples of human adults ages
18–79, holding the in-vitro measurements fixed. The 5th percentile, median,
and 95th percentile summarize simulated variation across adults under this
reference intake. The model retains EPA's oral-absorption and other physiological
assumptions. Each reported member also records the unadjusted assay central values
for human intrinsic clearance (µL/min per million hepatocytes) and plasma fraction
unbound (unitless), with the package's source reference for each measurement.
[EPA httk model documentation](https://cran.r-project.org/web/packages/httk/refman/httk.html#calc_mc_css)

Skip the screen for novel structures without a matching reference,
non-oral scenarios, or candidates for which the reference input is missing,
unusable, or outside the model's applicability checks. It does not substitute
ADMET-AI microsomal clearance in `uL/min/mg` for hepatocyte clearance or
construct binding data from a predicted score. It adds no cutoff and does not
change the screening verdict.

Install the pinned EPA R package and its dependencies into a trusted R library.
The CRAN 2.7.4 source archive is 4,160,963 bytes with SHA-256
`e186171a90d97fe456e7836ec3096719feb49354afd71860df2d2a5c8c4c51b2`.
[CRAN httk](https://cran.r-project.org/web/packages/httk/index.html).

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_version("httk", version = "2.7.4", repos = "https://cloud.r-project.org", upgrade = "never")
```

Configure
`RFD4_HTTK_RSCRIPT` with that runtime's `Rscript` executable, use
`DATA_PATH/httk/bin/Rscript` on Linux, or place the trusted `Rscript` on `PATH`.
Install the project extra and build the local identity index once. The setup
command streams the 290 MB EPA ZIP archive, verifies its SHA-256, and installs a
792,035-byte index under `DATA_PATH/.cache/httk/2.7.4` (the default is the checkout's
`data` directory). For an existing downloaded archive use
`--from-file DSSTox_CCD_dump_12092025_CSVs.zip`. Screening runs offline on CPU.
The tested R 4.5.3 environment occupied 1.55 GB. A batch of 32 distinct medicines
finished in 21.45 seconds with a sampled peak of 543 MB resident memory across
Python and R. It returned 26 estimates and recorded six candidates with unusable
human assay inputs. The package uses no GPU or model weights.

```bash
uv pip install ".[httk]"
python scripts/install_httk_identity.py
python scripts/install_httk_quality.py
python scripts/screen_extras.py httk finished-run --candidate caffeine
human --screen finished-run --binder-kind ligand --screen-method epa_httk
```

The browser and MCP offer the screen for explicit selection. MCP `run_selected_screens` accepts
`methods: ["epa_httk"]`. In a CLI screening record the results are stored under
`method_selection.prepared_measurements.epa_httk` with per-candidate coverage
and no raw structures.

### Review a saved EPA httk batch

Fresh population simulations require explicit selection. For a local review,
use a separate folder with three files.

* Copy the original `httk.json` to `httk_review.json` without changing its bytes.
* Save the full run-level v2 result as `httk_results.json`. Use the standalone
  result or the `method_selection.prepared_measurements.epa_httk` object from
  the original screening record.
* Keep the corresponding `ligand_candidates.tsv` with exactly the same named
  compounds. Keep `httk.json` out of the review folder.

The picker recommends the saved review when the provider is installed and
the entire batch matches. It checks the manifest digest, model metadata,
candidate identities against DSSTox, source labels, counts and ordered
percentiles before displaying a single candidate. If there are generated
structures, a folder review also needs their IDs to match the batch.
A partial result may contain explicit `httk_human_inputs_unavailable`
records alongside complete results. The original simulation status for
these records stays `untested`. The program preserves the reason and leaves
the percentiles absent. Malformed reports, mixed input modes, ambiguous
identities and worker errors cannot trigger an automatic review. A saved
review never starts a population simulation.

### EPA httk input quality

For the separate `httk_input_quality` check, run
`python scripts/install_httk_quality.py` after installing the identity index.
It reads the local httk 2.7.4 assay table, retains 997 unambiguous reference
rows with recognized sources and verifies the SHA-256 of the export. The
program checks the index again when reading a decision.

* **Pass** requires a matching reported measurement, a plasma fraction
  unbound of at least 0.0001 and a clearance p-value of at most 0.05 when
  supplied. A four-part clearance distribution carries its own p-value in
  the fourth field. For a single estimate the worker uses the separate
  p-value if available and permits its absence.
* **Fail** requires a verified violation of either limit and an explicit
  `httk_human_inputs_unavailable` result. The simulation stays `untested`.
* **Undecided** applies when evidence is missing, invalid or inconsistent,
  including a missing or changed index. A worker error alone cannot cause a
  failure.

The decision describes the two inputs only. It makes no judgment about
the predicted concentration or the safety of the compound.

## CYPstrate substrate profiling

Use this screen when metabolism by a particular human CYP is relevant to a systemic
small molecule. Declare the exposure and name each candidate's isoforms in
`cypstrate.json`. Candidate IDs refer to the `candidate_id` and `smiles` columns in
`ligand_candidates.tsv`. A run with only `ligand_smiles.txt` can use the single
manifest ID `run_ligand` for a run-level request.

```json
{
  "systemic": true,
  "prediction_mode": "best_performance",
  "candidates": {
    "binder_0": ["CYP1A2", "CYP3A4"],
    "binder_1": ["CYP2D6"]
  }
}
```

Supported isoforms are CYP1A2, CYP2A6, CYP2B6, CYP2C8, CYP2C9, CYP2C19,
CYP2D6, CYP2E1 and CYP3A4. The default `best_performance` mode uses the authors'
hard-voting classifiers. Each requested pair can receive a substrate classification,
a non-substrate classification or an abstention. Select `full_coverage` explicitly
to use the single classifier for each isoform. Both modes share the development
corpus of 1,831 compounds curated from Hunt and Tian. [CYPstrate study](https://doi.org/10.3390/molecules26154678)

Install the released Linux/AMD64 image once on the local Docker engine. The
project's CYPstrate extra supplies RDKit for reading nominations. The image
contains the authors' Python, preprocessing code and fitted models in about
425 MB of compressed layers. Inference runs on CPU with networking disabled.

```bash
uv pip install ".[cypstrate]"
docker pull --platform linux/amd64 ghcr.io/molinfo-vienna/cypstrate@sha256:587227598961627192f5c007757df46369d2a2960e004b726a95eb1bf3774d5b
python scripts/screen_extras.py cypstrate finished-run
human --screen finished-run --binder-kind ligand --screen-method cypstrate
```

The picker and MCP accept `cypstrate`. The standalone command also accepts
`--candidate binder_0` to return that candidate's nominated isoforms. Finished-run results appear under
`screen.json → method_selection → prepared_measurements → cypstrate`.
Each row retains its method, isoform and model status. `nearest_training_maccs_tanimoto`
is molecular similarity to the nearest training example for that isoform. The
submitted and standardized molecular forms have separate identity digests because
the upstream preprocessing can change salts, tautomers and stereochemistry.
The screen accepts up to 256 nominated candidates, a 64 KiB manifest, a 1 MiB
molecular table and 256 atoms per submitted form.

The **prediction coverage** check applies separately to each candidate and
isoform. Both `substrate` and `non_substrate` pass. An explicit `abstained`
result with `cypstrate_no_consensus` in `best_performance` mode fails. Missing,
invalid or untested results cannot establish a failure. The selected mode
stays fixed. Coverage divides classified results by all requested pairs,
including abstentions and untested pairs in the denominator.

CYPstrate provides no per-compound confidence percentage. MACCS Tanimoto
similarity describes the nearest training example. The [published benchmark,
Table 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8347321/) reports
performance on a separate test set for each hard-voting classifier.

Substrate status identifies a metabolism hypothesis for assay planning. The CYP
inhibition panel reports its own observations. Clearance rates and clinical
interaction risk require separate evidence. [Authors' model and output definitions](https://github.com/molinfo-vienna/cypstrate/tree/c153960de7fba9b9b07047b7f20e55277a88fb41)

## Badapple 2 historical scaffold assay evidence

Use Badapple 2 when deciding which assay-interference controls or orthogonal
assays to include for a cyclic small-molecule lead. For a secondary review,
compare the scaffold records for a short analogue series using the same snapshot.
The local HierS workflow looks up each scaffold in the publisher's historical
PubChem assay summary. The dump snapshot is `2025-08-08`. The publisher lists
`2024-11-26` as the data cutoff. Treat each pScore as scaffold-level historical
evidence. Establish candidate activity, selectivity and safety with the relevant
experiments. [Badapple 2 study](https://doi.org/10.1021/acs.jcim.5c02297) ·
[Publisher data description](https://chiltepin.health.unm.edu/badapple2/about.html)

Supply `ligand_candidates.tsv` with the header `candidate_id<TAB>smiles`, or
one plain SMILES in `ligand_smiles.txt`. The table takes precedence. Each screen
accepts up to 32 selected entries. Use a single-component cyclic organic
molecule with up to 80 heavy atoms and a SMILES up to 512 characters. The
worker caps enumeration at five ring systems and 128 scaffold keys per molecule.

### Local CPU setup

In the project environment, install the pinned data with the PostgreSQL client
tool `pg_restore` available on `PATH`. The installer verifies the publisher's
slim archive, streams its scaffold table into SQLite, and records the snapshot
and file digest. This uses the client to read the dump offline. Candidate
screening reads the local SQLite database and uses the isolated HierS worker.
Run these commands once from the project root to set up the worker on Linux or WSL.

```bash
badapple_worker="$(python -c 'import sys; from pathlib import Path; print(Path(sys.prefix) / "share" / "badapple2" / "chem-env")')"
uv venv --python 3.12 "$badapple_worker"
uv pip install --python "$badapple_worker/bin/python" rdkit==2024.3.3 scaffoldgraph==1.1.1 numpy==1.26.4
python scripts/install_badapple2.py
```

Use `--dump FILE` for a local copy of the slim archive and `--pg-restore PATH`
for a PostgreSQL client outside `PATH`. The installed snapshot lives at
`share/badapple2/2025-08-08/scaffolds.sqlite` under the Python environment.
[Publisher archive instructions](https://github.com/unmtransinfo/Badapple2#easy-setup)

```bash
human --screen finished-run --binder-kind ligand --screen-method badapple2
python scripts/screen_extras.py badapple2 finished-run --candidate lead_A
```

The stand-alone `--candidate` option selects a named TSV entry. The finished-run
screen saves evidence in `screen.json` under
`method_selection.prepared_measurements.badapple2`. Read each pScore alongside
the scaffold's active and tested assays, compounds, substances and samples.
`in_drug` records whether the scaffold appears in the publisher's drug set.
A numeric zero is a reported score. A matched scaffold with a null pScore is
`unscored`. Missing matches are `not_in_corpus` and multiple matches are
`ambiguous`. When no scaffold has a reported score, the candidate remains
`untested`.

Each reported scaffold also carries a `pscore_band` from the
[publisher's interpretation table](https://chiltepin.health.unm.edu/badapple2/about.html).
Scores below 100 are low, scores from 100 to below 300 are moderate and
scores of 300 or more are high. These bands indicate no, weak or strong
historical evidence of promiscuity for that scaffold. Read the original score,
assay counts and `in_drug` flag together. The publisher treats a high score
with `in_drug=true` as conflicting evidence. Different scaffolds in one molecule
can have different bands. The publisher supplies no whole-molecule acceptance rule.

The program separately checks **pScore availability** for each named drawing.
One uniquely attributed numeric score passes, even when it is zero or other
scaffolds have no score. A completed lookup with at least one scaffold and
no attributable score fails. The results distinguish an absent scaffold, a
match with a null score and an ambiguous match. A drawing without generated
scaffolds, an input problem or a provider error cannot establish a failure.
The underlying assay evidence can still be `untested` when the availability
check fails. Neither decision assesses the molecule's safety.

New program receipts include `lookup_sha256` to bind the input scope, candidate
identities, scaffold keys, scores and counts. Older descriptive receipts and
standalone lookups without this digest retain their original interpretation.

## SCScore synthetic complexity

Use SCScore before chemistry review when other lead-selection criteria leave two or
more small molecules otherwise comparable. Declare that set in `scscore_comparison.json`.
The names refer to the `candidate_id` and `smiles` columns in the run's
`ligand_candidates.tsv`.

```json
{"candidates": ["binder_0", "binder_1"]}
```

If a verified route and procurement costs settle this comparison, record the decision
and its two source identifiers in the same manifest.

```json
{
  "candidates": ["binder_0", "binder_1"],
  "decision_evidence": {
    "verified_route_ref": "ELN-418",
    "procurement_costs_ref": "QUOTES-27",
    "resolves_comparison": true
  }
}
```

The reviewer attests that those records resolve the named comparison. The screen
then records a skip even when the checkpoint is absent. An individual reference,
or two references with the decision still open, leaves the comparison eligible.
A claim of resolution missing either source returns a blocker.

```bash
uv pip install ".[scscore]"
python scripts/install_scscore.py
human --screen finished-run --binder-kind ligand --screen-method scscore
```

The installer verifies the authors' 6,178,760-byte compressed JSON checkpoint for
the 1024-bit Boolean model. An offline install accepts `--from-file FILE`. Screening
uses local RDKit chiral Morgan fingerprints and NumPy on CPU. The model learned
relative complexity from about 12 million Reaxys reactions. Its dimensionless
scores range from 1 to 5. Higher values indicate greater predicted synthetic
complexity. Establishing route feasibility requires chemistry review. The RDKit
synthetic-accessibility score has its own method and scale.
[Authors' implementation and training description](https://github.com/connorcoley/scscore/tree/37090a6aa8220408f572de20224c33c221312d16)

Results appear under `screen.json → method_selection → prepared_measurements → scscore`.
Each scored member has its candidate ID, molecular identity digest and unrounded
score. A complete comparison receives ranks from lowest complexity upward, with
equal scores sharing a rank. A partial comparison reports the individual results
and blockers. A candidate-scoped request measures only that member and omits its
rank. The same inputs work outside a generated run with
`python scripts/screen_extras.py scscore DIRECTORY`.

The score and rank are measurements only. Rank 1 is the lowest predicted
complexity within that declared group. A tied score shares its rank, and the
next distinct score receives the next integer. Individual results stay
undecided regardless of rank. The program checks the original members, scores
and ranks together when reopening a saved comparison. It never assigns a
group rank to an individual run.

The comparison accepts up to 256 named nominations from a table of at most 1 MiB,
with one connected organic molecule per nomination. Supply the intended chemical
form. Duplicate IDs, salts and mixtures require an unambiguous nomination.
Equivalent SMILES identify one compound for inference. A comparison needs at least
two distinct supported molecules.

## sPyRMSD redocking controls

Use this screen to measure how closely a redocked ligand recovers its experimentally
observed binding pose. Place `spyrmsd_controls.json` and the two ligand files in the
finished run directory. Each entry names the generated candidate and its redocked pose.
Omit candidates without a matched experimental reference.

```json
{
  "samples": {
    "binder_0": {
      "pose": "binder_0_redocked.sdf",
      "reference": "crystal_ligand.sdf",
      "experimental_reference_id": "crystal23:model1:A:LIG:401",
      "pose_frame": "crystal23.model1.prep1",
      "reference_frame": "crystal23.model1.prep1"
    }
  }
}
```

Supply two distinct, single-record 3D SDF or MOL files with bond information and
coordinates in ångströms. Identify the experimental structure, model, chain and
ligand instance in `experimental_reference_id`. Copy each frame ID from the
corresponding coordinate preparation. These IDs start with a letter or digit and
accept letters, digits, periods, underscores, colons, plus signs and hyphens, up
to 128 characters. If the receptors started in different frames,
apply the receptor alignment to the ligand coordinates before export. The screen
checks equality of the declared IDs. Ligand coordinates alone cannot verify that
alignment or establish the origin of the reference.

A control requires the same connected chemical form, including bond orders,
formal charges, isotopes and stereochemistry. The score is the smallest heavy-atom
RMSD over element- and heavy-isotope-labelled graph mappings. Both poses retain their
supplied coordinates throughout, so displacement within the pocket contributes to the
result. [sPyRMSD](https://doi.org/10.1186/s13321-020-00455-2) computes a distance without a fitted model.
For generated redocking controls, the program applies the [published pose recovery comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC12570141/)
to the unrounded distance. At most 2 Å passes this check. Larger distances fail.
The original distance remains visible. A standalone control, an unverified reference,
or identical file content cannot establish a candidate result. PoseBusters supplies
separate physical plausibility checks. Pose recovery cannot establish binding strength.

Install the project's `spyrmsd` extra and select the screen on a finished ligand run.

```bash
uv pip install ".[spyrmsd]"
human --screen finished-run --binder-kind ligand --screen-method spyrmsd
```

For a standalone redocking experiment, use the same manifest and ligand files in a
control directory. The sample names then identify the controls in that experiment.

```bash
python scripts/screen_pose_safety.py spyrmsd controls --sample binder_0
```

The standalone command prints JSON. The finished-run screen saves the result under
`screen.json → method_selection → prepared_measurements → spyrmsd`.
Each measured sample records `rmsd_angstrom`, the experimental reference and frame IDs,
the heavy-atom count and both input hashes. The candidate picker and MCP tool
`run_selected_screens` also accept `spyrmsd`. A missing match or incompatible frame
supplies a skip reason. In a mixed run, failed nominations retain their blockers and
count toward `attempted`. The interactive limits are 128 nominated controls, a 64 KiB
manifest, 1 MiB per ligand file, 256 heavy atoms and 4,096 atom mappings per control.
A control exceeding the mapping limit returns `untested`. [sPyRMSD release](https://pypi.org/project/spyrmsd/0.9.0/#files)

## ESP-Sim prealigned ligand comparison

Use ESP-Sim to compare a candidate pose with a relevant reference pose
already placed in the same coordinate frame. The supplied coordinates define
the comparison. The scores can guide inspection of shape and electrostatic
differences. Binding and potency require target-specific experimental evidence.
[ESP-Sim study](https://doi.org/10.1021/acs.jcim.1c01535)

Place `espsim.json` and two separate SDF files in the finished ligand run
directory. Use distinct local SDF filenames and distinct candidate and
reference IDs. Give all six manifest fields.

```json
{
  "version": 1,
  "candidate_id": "lead_A",
  "reference_id": "reference_A",
  "candidate_structure": "lead_A.sdf",
  "reference_structure": "reference_A.sdf",
  "prealigned": true
}
```

Each SDF must contain one valid 3D record with explicit hydrogens and a title
that exactly matches its manifest ID. Use connected, uncharged organic
molecules containing carbon, with 3–48 heavy atoms and at most 128 atoms per
record. Supported elements are H, C, N, O, F, P, S, Cl, Br and I. Isotopes
and radicals are outside the supported input scope. Express both poses in
ångströms in one common frame. The combined span must be at most 48 Å along
each coordinate axis. If `ligand_candidates.tsv` includes the nominated
candidate ID, its molecular graph must agree with the candidate SDF.

Install the verified ESP-Sim 0.0.1 scoring source in the active project
environment. The comparison uses RDKit and NumPy on the CPU. Add
`--archive ARCHIVE` to use a local copy of the official source archive.
[ESP-Sim 0.0.1 release](https://pypi.org/project/espsim/0.0.1/)

```sh
python scripts/install_espsim.py
human --screen finished-run --binder-kind ligand --screen-method espsim
python scripts/screen_extras.py espsim finished-run
```

Add `--candidate ID` to the standalone command to select the exact candidate
named in the manifest. The panel saves results in `screen.json` under
`method_selection.prepared_measurements.espsim`.

The heavy-atom RDKit shape Tanimoto score is dimensionless and ranges from
0 to 1. The electrostatic Carbo score comes from the analytic Gaussian
overlap of the two potentials using Gasteiger charges computed in 12 iterations.
Its raw dimensionless range is −1 to 1. A negative Carbo value denotes
opposing potentials in the supplied frame. Read the two scores independently.
An available shape score can accompany an unscored electrostatic result with
its blocker recorded.
[ESP-Sim scoring implementation](https://github.com/hesther/espsim) ·
[RDKit shape documentation](https://www.rdkit.org/docs/source/rdkit.Chem.rdShapeHelpers.html)

The locally approved `electrostatic_agreement` check uses the sign of the
raw Carbo score in the supplied coordinate frame. A positive score passes
and a negative score fails. Zero and missing electrostatic scores stay
undecided. A valid shape Tanimoto value remains visible even when the
charge calculation fails. Shape has no pass threshold and never changes the
electrostatic verdict. The check only describes agreement for these two
poses. It gives no confidence estimate or evidence of binding strength.
Each result identifies the reference and a short digest of the ordered
pair. The saved report retains both full file hashes.

## PRODIGY protein-pair affinity

The standalone `prodigy_affinity` screen is retired.

<details>
<summary>Archived inputs and report fields</summary>

The archived `prodigy_partners.json` manifest identified the two protein
partners in each sample. A partner could include several chains. The scorer
excluded all other chains from its contact and surface calculations.

```json
{"binder_chains":["H","L"],"target_chains":["A"],"chain_namespace":"author","temperature_c":25}
```

The default namespace used author chain identifiers. A `chain_namespace`
of `label` indicated mmCIF label identifiers. A one-based `model_index`
identified the selected model in a multi-model file and `altloc` specified
a conformer where needed. The reader accepted PDB and mmCIF inputs, including
gzip and Zstandard files.

`screen.json` records each estimate under `prodigy_affinity.samples`, with its method, partner
groups, structure digest, software versions, model ordinal and residue counts. The model estimates
binding free energy in kcal/mol. It derives a dissociation constant in mol/L at the specified
temperature. This empirical result has no pass threshold. The report counts every attempted
design and names the blocker for each untested one.
The MCP `read_verdict` representation used a list of samples with an `example_id`
on each row and separate chain names and residue counts.

</details>

### PRODIGY archived reference

The picker recommended 1TIM on its own and in its
single-entry folder. The archived score came from an explicit selection.
The [earlier review](../post-generation-method-review.md) used the same
file and returned the same estimate. The deliberately separated control
and the unreadable file both stayed untested. The
[14-case benchmark](../../reports/screening-signals-batches-01-08.md)
records eight predictions and six untested inputs. The deposited files for
the same 14 identifiers gave seven predictions. One lacked a selected chain.
Neither table establishes automatic selection or a candidate pass threshold.

### PRODIGY input checks

The calculation uses standard protein heavy atoms. It excludes waters and nonpolymer components
and preserves insertion-coded residues and multi-character chain IDs through a temporary internal
renumbering. A missing heavy atom, a zero-occupancy atom, an unsupported polymer residue or a
pair without contacts yields an untested result. The source structure is read-only.
For Zstandard inputs the reader verifies every frame, including the final one. An interrupted
file yields an untested sample even when the first frame contains readable coordinates.
Generated coordinates may omit crystallographic B factors, which the predictor never reads.
The residue check covers the atoms of residues present in the coordinate file. An unresolved
segment can still affect the estimate. On the deposited durvalumab fragment (5XJ4) the model
returned 142.8 nM at 25 °C. The authors measured 0.667 nM by surface plasmon resonance.
[Durvalumab structure and assay](https://pmc.ncbi.nlm.nih.gov/articles/PMC5777972/)
[PRODIGY method](https://doi.org/10.7554/eLife.07454) · [Upstream software](https://github.com/haddocking/prodigy)

## Therapeutic Nanobody Profiler

**Archived reference.** Therapeutic Nanobody Profiler is retired from new screens. This section describes legacy inputs and saved results only.

The former profiler used an explicitly nominated VHH domain. The archived
`tnp_domains.json` manifest beside `inference_samples/` recorded the mmCIF
label chain and a digest of the independently declared full domain sequence.
The digest covered uppercase one-letter ASCII residues without spaces, FASTA
header or trailing newline. IMGT heavy-chain numbering alone cannot establish
VHH identity. The placeholder below represents the 64 hexadecimal digits
of the sequence SHA-256.

```json
{
  "samples": {
    "binder_0": {
      "domain_type": "VHH",
      "label_asym_id": "H",
      "sequence_sha256": "<SHA-256 of the intended full VHH sequence>"
    }
  }
}
```

The former entry points accepted gzip and Zstandard files. The adapter checked
polymer declarations, observed residue identities and domain coverage. It
allowed partial coordinates where the full polymer sequence was independently
declared and verified. Fusions, partial numbering and ambiguous polymer ordinals
received a named blocker. The reports record the full chain length and the
number of residues with at least one finite atom coordinate triple. Atoms
with zero occupancy did not contribute to the observed count.

The archived Linux CPU environment used Python 3.12, TNP 0.1.0, ImmuneBuilder
1.2 and DSSP 4.6.1. The worker checked the published checksums of the four
released models, the IMGT numbering and native DSSP annotation.
[TNP release](https://github.com/oxpig/TNP/releases/tag/v0.1.0) · [NanoBodyBuilder2 checkpoints](https://zenodo.org/records/7258553)

The `tnp_profile` block in `screen.json` reports total CDR length, CDR3 length, CDR3
compactness, and three CDR-vicinity surface patch scores for hydrophobicity, positive
charge and negative charge. The inputs to the structural calculations are TNP's own
NanoBodyBuilder2 coordinates. The native CLI exposed no seed. Fresh CPU
models of the same reference domain gave different patch scores, so the stored
model SHA-256 matters for comparisons. Each measurement carries its native
flag. Missing compactness with a native grey flag yielded a partial profile
with five other readings. The former command returned exit code 0 for a full
profile and 2 for a partial or untested sample.
The finished-run report retains every attempted sample and the IDs of manifest entries
that had no matching design. These descriptors have no vote in the screening verdict.

The flag ranges were calibrated on 36 clinical-stage VHHs. Those 36 also contributed to
the 108-domain experimental panel. One of the 72 proprietary candidates failed to
express. The assays used Fc fusions. On the
archived caplacizumab VHH1 structure, TNP 0.1.0 reproduced both published loop lengths.
The published positive-charge score was 0.5694 (amber under the released thresholds).
Recalculation on the archived coordinates gave 0.0000 (green). Keep the native release,
model hash and reference table with any interpretation of the flags.
[TNP study](https://doi.org/10.1038/s42003-026-09594-y) · [Authors' reference data](https://github.com/oxpig/TNP/tree/ea619d119b9e9da00b0d40961769d7166ce7677f/paper/paper_data)

## How a verdict is reached

A design is screened against a **bar** — a named set of axes that must *all* be clear. For a
protein binder that is `immunogenicity`, `proteome_offtarget`, `mhc_i`, `mhc_ii`, `ada` and
`paralog`. For a ligand binder the default bar is coverage: `herg`, `pgp`, and `bcrp`.
One axis reading `hit` makes the call `axis_hit` regardless of the bar; every axis
clear makes it `screened_clear`; anything else stays `untested`.

New screens record `screen_version: 20`. The optional `method_selection` block records the
preset, selected methods, attempted methods, reasons for skips and method-specific results.
Version 11 added optional SyGMa metabolite predictions.
Version 10 added QupKake microscopic pKa.
Version 9 added compound-level aqueous solubility.
Version 8 added the optional TNP domain profile.
Version 7 added the optional Vina fixed-pose score. Version 6 added the per-design PRODIGY affinity report.
Version 5 distinguishes incomplete refold results,
unapplied interface reference thresholds and assay-specific ligand readings. Version 4
added the interface and ligand report blocks. Version 3 added `refold` and its criterion bounds.
Version 2 is
the shape that can account for its own verdict: it adds `cuts`, `bar_axes`, `metrics_file`,
`metrics_blocker`, `chain_blocker`, `inputs`, `code`, `replaced` and `nucleic_liability` at
the top level, and within the record a sample carries `row_blocker` and a named
`interface_blocker` and `sequence_blocker`, an axis carries `curated` when a curated state
decided it, and a table-backed axis carries `covered_examples`. A screen written at 1 has
none of these and nothing in it says which of the two it is, which is the whole reason the
number exists.

Raising it is not optional bookkeeping, and it is not left to memory: `screen.py` declares
`SCREEN_REQUIRED_KEYS` and `SCREEN_OPTIONAL_KEYS`, and
`tests/test_disease_screen_shape.py` pins both sets as literals beside the version number.
Adding a key fails that test, and the fix puts `SCREEN_VERSION` in front of whoever is
editing it. Required keys are present in every screen whatever the kind; optional keys are
absent rather than null, so a reader can tell "this run has no ligand panel" from "this run
has an empty one".

Every screen also records `cuts`, every
number the verdict was taken against: `gravy_max`,
`clash_distance_angstrom`, the four MHC rank and IC50 cuts, `ada_median_rank_max`,
`ligand_panel_nm_max`, and the three `--plasma-*-max` values, which are `null`
when you named none. A verdict is only reproducible against the cuts that
produced it — edit one of those constants later and every stored screen silently
changes meaning. The recorded values are the constants themselves, not copies, so
what is written cannot drift from what was applied.

`metrics_file` records the selected table relative to the run. The reader tries
the generation primary, its standalone re-evaluation, then the offline evaluator's
primary. Pending generation jobs also block the offline fallback.

`metrics_blocker` distinguishes a missing table (`metrics_not_configured`) and
an empty one (`metrics_not_reported`) from a read error (`metrics_unreadable`).
The reader checks the 16 MiB limit, repeated columns used by the screen or trace,
CSV quoting and row widths. The corresponding blockers are `metrics_too_large`,
`metrics_columns_repeated`, `metrics_row_too_long` and `metrics_row_too_short`.
A refused table leaves its flags absent.

`metrics_publication_pending` identifies an unfinished publication.
`metrics_aggregation_required` identifies job files whose inclusion is unverified.
`metrics_provenance_mismatch` identifies a primary table whose digest differs from
the recorded one. `metrics_provenance_unreadable` identifies a receipt or source
that could not be verified. [Recovery and export behavior](../how-to/advanced/offline-metrics.md#retrying-and-exporting-reports)

The screen matches structures by their recorded path, relocated run-relative path,
offline evaluator ID or historical bare name. `metrics_row_absent` means no row
matched a discovered design. `metrics_row_ambiguous` identifies conflicting rows
for one design. `metrics_row_shared` means the same evidence matches multiple
files. Their per-design traces withhold the disputed values.

Run coverage counts each discovered design once, includes unmeasured designs and
retains table-only observations. Identical rows for one structure count once.
A known failure remains visible. A whole-run pass requires complete applicable
coverage. Offline tables can also name standalone inputs outside the generated-CIF
layout. When the screen reads only their stored measurements, its structure blocks
report `evaluation_structure_table_only`.

`chain_blocker` is `chain_disagreement` when the table names more than one
`chain_of_interest`. A design's own row still wins; the fallback across the
table stands in only while the table is of one mind, so a design whose own row
is silent is left unmeasured rather than measured against a neighbour's chain,
and its `sequence_blocker` and `interface_blocker` say `chain_disagreement`.
`designed_chain` returns nothing for such a run, so nothing re-folding a design
is handed a contested chain either.

`bar_axes` is the list of axes that bar required, read from `BARS` at the moment of the
verdict. The bar's *name* was stored from the beginning and that is not enough: add an axis
to `BARS["protein"]["sequence"]` and every stored `screened_clear` silently starts claiming
more than it was ever checked for, while removing one makes it claim less. This is the same
hazard `cuts` exists for, and the same answer — the list written is the list applied. A
panel target's bar is `none` and a binder of kind `other` has no bars, so both record
`absent`.

The bar can be chosen. `BARS` declares thirteen named strategies and `judge_combination`
has always taken one, but nothing passed it, so nine of the thirteen could not be selected
at all. `--bar NAME` on `--screen` picks one, and `screen_generation(bar=...)` is the same
choice in code:

| Kind | Default | Also available |
|---|---|---|
| protein | `sequence` | `plasma`, `all` |
| peptide | `sequence` | `plasma`, `all` |
| ligand | `coverage` | `strict`, `plasma`, `all` |
| nucleic | `oligo` | `all` |

A bar that kind does not have is refused by name, with the ones that exist listed, and it
is refused *before* anything is measured — a misspelling should not cost a proteome scan
first. Bars are not ordered from weak to strong: `plasma` is three axes and says nothing
about immunogenicity. That is exactly why `bar_axes` is recorded beside the name.

`inputs` lists every file supplied beside the run — each predictor table, the toxicology
panel, the co-evolution notes, the solubility scores, `axis_evidence.json` — with its size
and a short digest, whether or not an axis read it. A table that was present and refused is
as much a part of the record as one that decided an axis. Two inputs already carried a
digest, the proteome and the off-target reference, and the reason given there holds for all
of them: a swapped or rebuilt table is otherwise invisible between two runs. Only the run
folder's own files; the designs and the metrics table are named elsewhere in the record. A
file past 256 MiB is recorded by name and size with `digest: "file_too_large"`.

A supplied file that is a symlink is listed like any other, with its digest, and carries
`"link": true`. It was skipped, while every reader here follows a link, so a linked table or
a linked `axis_evidence.json` decided the verdict and the record denied it existed — and the
next `replaced` then said the verdict had moved with nothing on disk moving. The link's
target is not written down: it is a path outside the run, and the digest already says
whether the bytes moved.

`replaced` now also carries `changed_inputs` when a re-screen reaches a different verdict
*and* the supplied files differ, naming each file as `added`, `removed` or `edited`. The
replacement record said only that the verdict had changed. Which input moved is the part a
reader can act on: a verdict that moved because a predictor table was swapped is a
different event from one that moved with nothing on disk touched.

A run folder holding more than 64 files is past what one run supplies, and the list is then
withheld whole — `inputs` is `[{"file": "inputs_truncated", "files": N}]` — rather than cut
at the limit. A truncated list reads as a complete one, so every file past the cut would
look absent and the next re-screen would report them all as removed, a change that never
happened. `changed_inputs` says nothing at all when either screen withheld its list, because
the only alternative to saying nothing there is saying everything moved.

`code` is the commit this checkout sat on, read out of `.git` without running git so a
screen starts no subprocess. A verdict is reproducible against four things — its inputs,
the `cuts` it was taken against, the `bar_axes` it had to clear, and the code that applied
them — and the fourth was the one the screen did not keep. The gap is plainest in the line
above: a re-screen that changes the verdict while naming no changed input is pointing at
the code, and until now the record could not say which code it was pointing at. `tree_state`
is always `not_checked` and says so, because telling a clean tree from a dirty one means
asking git, and a commit recorded as though it described the working tree would be worse
than one that admits it is only the base that tree sat on. A checkout with no `.git` — an
installed copy, a container image — records `not_recorded` rather than inventing a commit.
It is the same helper the research traces use, shared rather than written twice: two copies
are how the two records come to disagree about one checkout.

`replaced` appears when a re-screen reaches a different verdict from the one it
overwrote, and carries that verdict's `call` and a digest of it. `--screen`
rewrites `screen.json` outright, so a table dropped in afterwards could turn an
`axis_hit` into a `screened_clear` with nothing on disk remembering the hit. It
is written only when the verdict actually changed, which is also what keeps
screening the same run twice byte-identical.

`job_mismatch` names what the job file recorded when it disagrees with the kind or
the target this screen was run against — the two then describe different runs. The
caller's values stay authoritative, because they are what the measurement used, so
the record only says what the file said. It is now on the printed line as `Job file
disagrees: ...` and on the closing page, because a verdict about a run the job file
calls something else is not a bare verdict.

A run with no design to measure says so as well: `sequence_blocker` and
`interface_blocker` are `designs_absent` when the run wrote none. The printed
line says `No design measured: <reason>.`

`*_generated.cif`, `*_generated.cif.gz`, `*_generated.cif.gzip` and
`*_generated.cif.zst` are all read,
so a run written with `compress_outputs=true` is screened like any other. Where
both spellings of one design sit side by side — what a decompress-in-place
leaves behind — the plain file is the one measured, and the design is counted
once. `.cif.gz` goes through the standard library. `.cif.zst` needs
`zstandard`, which arrives with the model stack rather than with this package;
where it is absent, such a design is reported as `designs_compressed` instead of
being counted and measuring nothing. A binary `*_generated.bcif` is always
`designs_compressed`: it is a different format rather than a compressed one, and
this screen parses CIF text.

Everything downstream of the screen reads them the same way: the follow-up plan
writes an inverse-folding spec from a compressed design and points the command
at the compressed file, which the model reads, and the structure viewer
decompresses before serving the CIF to the browser. A condition spec's own
`input` may be compressed too — `inputs=…/monomer-short.cif.zst` is the
documented form — and the target's accession is resolved from it either way.

The designed sequence is read from `_entity_poly` in **both** spellings mmCIF
allows. A category with several rows is a `loop_`; the same category with one row
is written as plain `_name.item value` lines, and the model's own writer emits
both — so a structure with exactly one polymer entity (a monomer, an
inverse-folding output, an enzyme design, a motif scaffold, a small-molecule
binder) carries no `entity_poly` loop at all. Reading loops alone found no
sequence in any of them and reported `sequence_absent` for a sequence the file
was holding, which left every sequence-liability axis untested rather than
measured. A multi-line value in a semicolon-delimited block is one sequence, not
one per line. Where a file somehow carries both spellings, the loop is the one
read.

The target's accession is read from a condition spec's deposit the same way, and
from the same two spellings. It joins `_struct_ref` to the fixed chain through
`_struct_asym` (the label chain), `_struct_ref_seq` (the author strand) and
`_entity_poly`, and a deposit with a single UniProt reference writes all four
flat. Reading loops alone found no accession in such a file, so the fixed chains
then "disagreed" and the target resolved to `target_accession_ambiguous` — for a
deposit naming its protein in plain sight. Reading both spellings does not make
the reader decide more than it did: a deposit whose fixed chains genuinely name
different proteins is still refused, which is the common case for an antibody or
receptor complex and is why that blocker is still the usual answer there.

A design whose numbers are missing says which miss it was rather than leaving
the same silence for every cause. `sequence_blocker` is one of `chain_not_named`,
`structure_unreadable`, `structure_unparsed`, `sequence_absent`, `metrics_failed`,
`not_a_polypeptide`, `designs_absent` or `designs_compressed`. `not_a_polypeptide` is a
nucleic or small-molecule design. GRAVY is not computed for it and `sequence_pass` reads
`absent`. For new protein and peptide records, `sequence_pass_basis: gravy_only` identifies the
GRAVY-only check. The inclusive 0.1 cutoff is a program convention. Older records may include
an instability result and its separate published below-40 cutoff under `instability_max`.
`structure_unparsed` is a loop whose values
do not fill its rows — most often a trailing comment or an unclosed quote on a data
line — which is a file to fix and not a chain that held no sequence.
`interface_blocker` is one of `chain_not_named`, `structure_unreadable`,
`coordinates_absent` (a sequence-only file, which is the ordinary result of an
inverse-folding run), `coordinates_unusable`, `binder_chain_absent` or
`interface_failed`. Both sit on the design's own sample and on the top-level
block beside the nulls they explain, and the closed page prints each one with
what to do about it.

One axis cannot clear from a measurement at all, and two more clear only against a cut you
name:

- **`paralog`** reports `hit` when another human reviewed protein shares the target's
  UniRef50 cluster — positive evidence of a family. The absence of one is **not** evidence
  of absence: a UniRef50 cluster is built around a representative and does not gather a
  protein's near-identical relatives, so KRAS and EGFR both come back singletons while
  having exactly the families a binder would cross-react with. Measured against the live
  services, that understates it — KRAS reports `paralogs=[]` while Compara puts HRAS at
  85.6% identity to it and NRAS at 84.1%.

  So a singleton is handed to **Ensembl Compara**, asked over REST for that one gene
  rather than downloaded as 11.23 GB, which answers with per-pair identity. The closest
  paralog's identity becomes the measurement, judged against `--paralog-identity-max`.
  **The lookup happens only once that cut is named**, and until then the axis answers
  exactly as it did before, having touched no network: without a cut it cannot judge, and
  two requests per target that buy an unjudgeable answer are the difference between a
  screen and a rate limit on a real campaign. No published cross-reactivity identity
  threshold exists, so none is assumed. A UniRef50 hit keeps
  precedence and nothing here can downgrade it; if Compara cannot answer, the old
  singleton blocker is kept and the trouble recorded beside it as `compara_blocker`.

  A [Compara symbol lookup](https://rest.ensembl.org/documentation/info/homology_symbol)
  can return multiple genes in different orders. In that case the program checks the
  exact human symbol with [Ensembl’s gene lookup](https://rest.ensembl.org/documentation/info/symbol_lookup).
  It requires a single matching stable ID and checks the source ID of every comparison
  in that gene's record. If it cannot verify the match, the lookup remains untested
  with `compara_gene_ambiguous`. A single returned gene needs no extra request.

  The separate `ensembl_paralog` review reads saved percentages. For the archived
  1AO6 and 1N8Z references it checks `ensembl_references.json`, both structure files,
  the source records in `evidence/` and `screening_observations.json`. It reports
  the highest identity and how many comparisons contributed. These measurements
  have no pass or fail rule. A percentage supplied alone cannot verify a gene mapping.
  The calculation describes the full gene products in the database, even when a
  deposited chain contains only part of the protein.

  Two things it deliberately does not do. It does not judge on a **count**: Compara holds
  every paralog in its gene trees at any identity — 53 for ERBB2, median identity 17.4% —
  so a count against a cut would call ERBB2 a liability on the strength of fifty proteins
  that share no surface with it. And it reads identity in **both directions**: Compara's
  `perc_id` is identity over the length of its own sequence, so ERBB2 and EGFR are 50.7%
  identical over EGFR and 48.9% over ERBB2. Reading only one direction made the verdict
  depend on which protein the run named, and against the live service it suppressed EGFR's
  hit outright — 48.9% directional became 51.9% once the pair was read whole.

  A protein or peptide screen also reads `paralog_coevolution.tsv` from the output
  directory and stores that note on this record. It does not change the state.
- **`plasma_abundance`** and **`plasma_hub`** measure real numbers, but no published
  threshold turns either into a liability. They report and stay `untested` until
  `--plasma-abundance-max` or `--plasma-hub-max` names a cut, after which they `hit` or
  `clear` against it like any other axis.

Chemical liability is a report on the designed chain of a protein or peptide binder.
It sits beside sequence developability. It is not an axis. A motif leaves the call
as the named bar decided it. Ligand and nucleic screens leave the scan unread.

The same screen writes `modality_screen` for the binder kind. A protein or peptide
report lists furin cleavage motifs, Asp-Pro bonds, N-terminal glutamine,
nonstandard letters, the longest hydrophobic and same-residue runs, the
Ikai aliphatic index, the Shannon entropy of the residue composition, the
average molecular weight, the Pace 1995 extinction at 280 nm, the N-end rule
half-life, the residue and atomic composition, and Kyte-Doolittle spans. A nucleic
report lists GC fraction, CpG count, and the longest G run. A ligand report lists
a formula weight when the CIF names one non-polymer component. A missing weight
is calculated from the chemical formula when every element is known, and left
out when that formula does not parse. None of these is an axis,
and none of them changes the call.

## Class I and class II predictor tables

Produce these by running a standalone predictor **on this machine** — NetMHCpan /
NetMHCIIpan from DTU, or the IEDB standalone tools — over the designed chain. Nothing in this
program contacts a prediction service, and no designed sequence leaves the machine.

```{warning}
This cannot be enforced. If you paste output from a web server, your design sequence has
left the machine and the code has no way to tell.
```

| Column | Accepted names | Needed for |
|---|---|---|
| allele | `allele`, `mhc`, `hla` | `ada`; allele comparison on the reference |
| peptide | `peptide`, `sequence` | everything except the legacy rank-only shape |
| rank | `consensus_percentile_rank`, `consensus_percentile`, `percentile_rank`, `%rank`, `rank_el`, `el_rank`, `%rank_el`, `rank_ba`, `ba_rank`, `rank` | a binding call |
| affinity | `ic50_nm`, `ic50`, `affinity_nm`, `ba_affinity`, `aff_nm` | a binding call, on its own or alongside a rank — either number at or under its cutoff makes the row binding |
| unit | `unit`, `units`, `uom`, `standard_unit`, `standard_units` | reading `ic50` or `ba_affinity`, which name no unit of their own |
| method | `method`, `predictor` | `ada`, which needs the consensus scale |
| position | `start`, `begin`, `first`, `pos` / `end`, `stop`, `last` | a reference table's protein length |

Allele spelling is normalised, so `HLA-DRB1*03:01`, `DRB1_0301` and `drb1*03:01` are one
allele.

A row counts as binding at **percentile rank ≤ 1** or **IC50 ≤ 500 nM** for class I, and
**rank ≤ 10** or **IC50 ≤ 1000 nM** for class II.

The affinity cutoffs are **nanomolar**, and a micromolar figure is never rescaled onto them.
`ic50_nm`, `affinity_nm` and `aff_nm` state the unit in their own name and need no unit cell.
`ic50` and `ba_affinity` name only the analyte, so they are read only where the row's unit
cell says nM (`nm`, `nanomolar`, `nmol/L`), and are otherwise refused with `ic50_not_nm` —
read as nanomolar, a 2 µM non-binder under a bare `ic50` header was published as a `hit` at
2.0, and the same cell in a reference table counts as a 2 nM binder and inflates the bar. A
unit cell naming some other unit overrides even a column name that says nM, because the two
then contradict each other. A column left unread is named in `not_nm_columns` on the axis,
and it refuses a `clear` without touching a `hit`: a binder measured on the numbers that
could be read is not deleted by a sibling column nobody can read.

```{note}
A percentile rank written as a **fraction of one** rather than as a percentage cannot be
told from a very small percentage — `0.005` means 0.5 % in one export and is read as
0.005 % here — and nothing published distinguishes the two, so no floor is invented and no
cell is rescaled. A rank above 1 cannot be a fraction, so a table whose every rank is at or
below 1 is the ambiguous case. On a reference table that is recorded as
`reference_rank_scale_ambiguous` beside the verdict, because the percentage reading calls
more rows binding and so sets a higher bar, and a bar that is too high clears designs. On a
design table the same reading calls more rows binding and so errs toward a `hit`, which this
screen reports rather than refuses. It is a limit of every rank column read here, the `ada`
panel's included.
```

Scan the **whole chain**: every window, not a filtered or truncated export. Finding binders
is positive evidence whatever else was skipped, so a density above zero is taken as it
stands. But "no binding peptide anywhere", and a cleared `immunogenicity`, are claims about
every window, and a file that did not look at every window does not support them — a scan
covering 40 of a chain's 84 windows reported zero binding peptides per 100 windows as a
measurement and cleared, with the binders sitting at windows 61 to 64, outside the file.
Those two cases are refused with `scan_incomplete`.

Coverage is counted against the chain's **distinct** windows, so a low-complexity design is
not penalised for repeating one, and it must hold at **every** peptide width the table
scores. One width is not evidence for another: a file of 85 8-mers plus 4 9-mers covers its
8-mers completely, covers 4 of the chain's 84 9-mers, and must not buy a measured zero with
the cheap half. Widths outside 8–11 and 13–25 are ignored, since no binding cutoff is defined
for them — IEDB calibrates class I at 8–11 and class II at 13–25, so **12** falls between the
two. A table holding nothing but widths like that supports no binding call at all, and the
density axis refuses it with `width_without_cutoff` rather than as an incomplete scan.

A cell reading `-`, `n/a` or `n.d.` says the predictor declined to score that window. Such a
window is not a non-binder and does not count as scanned; `unscored_peptides` on the axis
records how many there were. A cell that is neither a number nor one of those spellings is
refused with `cell_unparsed`, because silently skipping it always loses a binder and never
invents one.

Whenever a reference table is present, the design and the reference must agree about the
questions they asked: the same alleles, the same peptide widths, and the same tool. A design
scored on one allele against a reference scored on seven is a count over one set compared
with a count over seven, and the same is true of peptide width — the density counts binders
of every width and divides by one length, so four widths against one inflates the bar about
fourfold. See `reference_allele_unknown`, `reference_allele_mismatch` and
`reference_width_mismatch`.

Tool identity is the one of the four taken on trust, because neither documented predictor
writes a `method` column by default. One table declaring a method while the other does not is
refused (`reference_method_unknown`) — that asymmetry is what hid a real mismatch. Neither
declaring is measured, with `reference_method_undeclared` recorded on the axis, so the verdict
says tool identity was assumed rather than checked.

### ada: class II allele breadth

`ada` applies the scheme of Paul et al., *J Immunol Methods* 422:28-34 (2015), blind-validated
on fifteen antigens. A peptide that binds across the DR panel is the accepted computational
anti-drug-antibody signal, because a promiscuous binder finds a restricting allele in most
people.

The panel is the method, not a setting — the three DRB1 alleles at ≥ 12 % population
frequency plus four DRB3/4/5, with DP deliberately excluded:

```
DRB1*03:01  DRB1*07:01  DRB1*15:01
DRB3*01:01  DRB3*02:02  DRB4*01:01  DRB5*01:01
```

The table must cover **all seven** for at least one peptide, and must declare a consensus
method, because the ≤ 20 threshold belongs to the IEDB consensus rank scale. A NetMHCIIpan
eluted-ligand rank is calibrated differently — its published bands are 1 % strong and 5 %
weak — so reading a median of 20 as permissive there would invert the verdict.

A peptide whose **median rank across the seven is ≤ 20** is promiscuous, and makes the axis
a `hit`. Every peptide above it clears.

```{important}
This axis reads the **rank** column only — the threshold is a percentile, so an affinity
cannot stand in for it. A class II table carrying affinities and no ranks reports
`rank_absent`, even with all seven alleles covered.
```

### immunogenicity is restricted by the class I table

The Calis et al. 2013 class I 9-mer score was fit on predicted MHC ligands, not on every
window of a protein. Scanning a whole chain asks the model a question it was not fitted to
answer: a real binder had 359 windows above zero and could never clear.

So when `mhc_i.tsv` names peptides, only the 9-mers it calls presented are scored. One above
zero is a `hit`; none above zero is a `clear`. Without such a table the whole-chain maximum
is still reported, as information, and the axis records `presentation: not_configured`.

The paper masks the **anchor positions**, and it makes them per HLA molecule: the excluded
set is "P1, P2 and P9 for most HLA molecules, but e.g. P2, P5 and P9 for HLA-B\*0801". Its
published position importances cover the default masking only — P1, P2 and P9 read
"NA (anchor)" there — so no weight exists for scoring P1 under any other mask, and none is
invented here. The default mask is what is applied, and the record says so: `calis_mask`
lists the masked positions, `calis_mask_allele_specific` is `false`, and
`restricting_alleles` names what presented the ligands. A ligand restricted by HLA-B\*08:01,
the one exception the paper names, cannot `clear` this axis — the blocker is
`calis_mask_unpublished_for_allele` — while a positive ligand is still a `hit`, because a
positive score found under the default mask is still positive evidence.

### Which designs a supplied table covers

A run holds many designs and a supplied predictor table is one scan. `mhc_i`, `mhc_ii`,
`ada` and a restricted `immunogenicity` all check that the table belongs to this run by
finding the design its peptides are windows of — the *best-matching* design, which is the
right test for a table inherited from an earlier design in the same folder. The verdict
was then recorded for the whole run, with nothing saying whose chain it had been taken
from, so a run of eight designs could read `mhc_ii: clear` on a scan of one and seven
designs no predictor had ever seen were covered by that word.

Those axes now record `covered_examples`, the designs the table is a scan of by the same
share that decides provenance, and `uncovered_examples` when any design is not among them.
The closed page prints the uncovered designs under the axis. A table that was refused
outright records no coverage, because there is no claim to scope.

**This records the scope of the claim; it does not narrow the claim.** The state is still
the one the table gave, for the whole run. Whether an `mhc_ii` clear taken from one design
should clear a run containing designs that were never scored is a decision about what the
verdict means, and it belongs to whoever runs the screen: tightening it would make the
protein `sequence` bar unreachable for any multi-design run, which is the normal shape of
a run here. The evidence is on the record so that call can be made deliberately — and
`axis_evidence.json` with a stated `reason` is how to make it.

## Where the tables come from

Each table is a file you supply. `rfproteina.disease.tables` is the registry of
where to get them, and `scripts/fetch_screening_tables.py` downloads them:

```bash
python scripts/fetch_screening_tables.py --list        # every source, query and refusal
python scripts/fetch_screening_tables.py               # fetch the human tables
python scripts/fetch_screening_tables.py --have        # which downloads are on disk
python scripts/fetch_screening_tables.py --stage disease_runs/my_run --disease "Breast cancer"
python scripts/fetch_screening_tables.py --coverage disease_runs/my_run
```

**A download is not a screen table.** Three directories are in play and they
are not interchangeable: downloads keep the names their servers give them, a
run reads tables out of its own output directory under the stems above, and
`--stage` is the step between. `--have` reports the first, `--coverage` the
second.

| Source | On disk as | Reaches the screen as | Licence |
|---|---|---|---|
| Human Protein Atlas disease blood | `blood_pea_disease_de.tsv` | `plasma_fold.tsv`, by conversion | Current HPA copyrightable database content is CC BY 4.0. Third-party terms may apply. |
| UniProt human reference proteome | `UP000005640_9606.fasta.gz` | `--proteome`, and the gene→accession map `--stage` needs | CC BY 4.0 |
| IEDB MHC ligand assays | `mhc_ligand_full.tsv` | **nothing** | CC BY 4.0 |
| IEDB T cell assays | `tcell_full_v3.tsv` | **nothing** | CC BY 4.0 |
| IDC anti-drug antibody incidence | `aggregated_ada_values.csv` | **nothing** | CC BY 4.0 |

Cite the Human Protein Atlas and the release-specific URL for the table you used.
The download points to the current release. For a cached file, retain the terms of its
original release. For example, HPA v22 specified CC BY-SA 3.0.
[Current HPA terms](https://www.proteinatlas.org/about/licence) · [HPA v22 terms](https://v22.proteinatlas.org/about/licence)

### Why three of them reach nothing

`mhc_i`, `mhc_ii`, `immunogenicity` and `ada` read a scan **of this design's
own chain** — `_table_belongs` requires the table's peptides to be windows of
the design it is matched to. The IEDB exports are censuses of measured epitopes
across every organism IEDB holds, and the IDC export is clinical anti-drug
antibody rates for drugs that exist. They answer different questions, and no
rename or allele split converts one into the other; a predictor run over the
designed sequence does, and none is wired up here.

Nor do their columns match. Both IEDB exports use a two-row header of
group-and-subname pairs — `Epitope`/`Name` for the peptide, a name under `MHC
Restriction` for the allele, `Assay`/`Quantitative measurement` for the number
— and of the 112 and 161 columns, none is `peptide`, `allele` or
`consensus_percentile_rank`. (An earlier version of this page said the exports
"drop in without conversion". They do not, and the stems are not destinations.)

Renaming one to its stem is worse than leaving it where it is:

| Renamed to | What happens |
|---|---|
| `ada.csv` | None of its 57 columns is a score the reader takes, so the axis reports `score_absent` — **and a supplied table takes precedence, so the DR-breadth measurement `mhc_ii.tsv` would have produced is displaced and never run.** An axis that could have been a hit reads untested. |
| `immunogenicity.tsv` | Same shape: `predictor_unreadable`, displacing the Calis computation `mhc_i` drives. |
| `mhc_i.tsv` | `predictor_unreadable`, and at 10.26 GB this reader — unlike the fold reader beside it — bounds no file size and catches no `MemoryError` before reading the whole file into memory. |

`--list` prints each of these as a `HAZARD` line beside the source.

### Staging a run

`--stage` converts what can be converted and names everything that cannot:

```bash
python scripts/fetch_screening_tables.py --stage disease_runs/my_run \
    --disease "Breast cancer" --gene ERBB2 --gene TP53 --release v26.0
```

`--disease` is required and not defaulted: a fold table holds one disease
because the axis asks how far the target moves *in that disease*, so a guess
answers a question the run did not ask. `--gene` narrows it; without narrowing
the whole-proteome conversion exceeds the reader's 1 MB file bound and is
written but refused.

`--gene` takes a gene symbol or a UniProt accession in any mixture, because the
accession is what a caller downstream of generation actually holds.

HPA reports several rows per gene per disease — one per assay binder — and the
conversion keeps all of them rather than collapsing them. The reader then
judges the **largest sourced magnitude** among a target's rows, which is the
conservative reading: it cannot suppress a hit that one binder saw and another
missed. The per-gene row cap still applies, so a pathological number of rows
for one protein is reported rather than silently truncated.

If a narrowed conversion comes back empty, the blocker says which filter
emptied it — `disease_not_in_table` names the diseases the file does hold,
`targets_not_in_table` names genes the disease does report. These were one
blocker until it was found reporting `disease_not_in_table` for a disease that
was present, because the gene filter was the one that matched nothing.

Staging also writes an `accession` column beside `gene`, read from the UniProt
proteome FASTA. This matters more than it sounds: HPA keys its rows by gene
symbol, the screen resolves a target to a UniProt accession whenever a
condition spec names one, and `_names_target` compares the two literally — by
design, so no row belonging to another protein is ever read. Without the
mapping, a run asking for `P04626` gets `fold_target_not_in_table` for a
protein that is in the table as `ERBB2`. `--stage` reports that as a shortfall
and does not call the run equipped.

### Staging as part of a generation run

`--stage-tables` on the generation command does the same thing per run
directory, just before that run is screened, narrowed to that run's own
resolved target and the disease being worked on:

```bash
python -m rfproteina.disease.cli --disease "Breast cancer" --stage-tables --plasma-fold-max 2.0
```

It is opt-in: a run that did not ask for it gets no files written into its
output directory. It never fails a run either — a missing download, a disease
HPA does not report, or an absent proteome each print what happened and the
screen proceeds, because every one of those is a thinner screen rather than a
broken one. `--plasma-fold-max` still has to be set for the axis to reach a
verdict; without a threshold a staged table measures the fold and reports
`threshold_not_set`.

The same flag also points `proteome_offtarget` at the downloaded human
reference proteome, unless `--proteome` names one — an explicit `--proteome`
always wins. The FASTA is read where it lies rather than copied into the run,
so it is reported separately from the staged tables. Which FASTA a clear was
measured against is part of the measurement and the axis records only its
blocker, so the substitution is printed.

Two things had to be fixed for that axis to work from a download at all, and
both were silent:

* UniProt ships the proteome gzipped and the registry fetches
  `UP000005640_9606.fasta.gz` unchanged, but the reader called `read_text` on
  it — so the one shape this program downloads was the one shape it could not
  open, and the axis reported `proteome_unreadable`. It now reads `.gz` and
  plain alike, decided on the extension, and the guards that matter are
  unchanged: a gzipped coding FASTA is still caught as `proteome_not_protein`,
  and a proteome under a million distinct 9-mers is still `proteome_too_small`.
  Both of those would otherwise read as a clear against nothing.
* Nothing told the screen where the download was, so the axis reported
  `proteome_not_configured` on a machine holding the file.

**Only human subsets are fetched, and there is a 10 GB limit per download.**
Every one of these sits beside a whole-database file under a similar name:
UniProt's all-species archive is 355 GB, STRING's all-organisms links 134 GB,
the HLA Ligand Atlas raw spectra deposit 1.39 TB, and Ensembl's all-species
homologies 11.23 GB — which its own FTP listing rounds to "10G", so it reads as
though it fits. Those are refused by name, each pointing at the smaller file or
the live query that answers the same question.

These axes are **not** tables and are asked online on every run, whatever is on
disk. This is why the 134 GB and 355 GB files are never needed: the screen asks
about one target at a time.

| Axis | Endpoint | Narrowed to |
|---|---|---|
| `paralog` | `rest.uniprot.org` UniRef50 + UniProtKB | one accession, then `organism_id:9606`, `reviewed:true` |
| `paralog` (singleton + `--paralog-identity-max`) | `rest.ensembl.org/homology/symbol` Compara | one gene symbol, `type=paralogues`, `target_taxon=9606` |
| `plasma_abundance` | `proteinatlas.org/api/search_download.php` | one accession, concentration columns |
| `plasma_hub` | `string-db.org/api/json/interaction_partners` | one identifier, `species=9606`, confidence floor |

`--coverage` reports what a run has on disk and what it will still ask for. A
run with every table present is **not** offline: those three lookups remain, and
the report says so rather than letting a network error be the first news of it.

## ImmuScope study benchmarks

Run `python scripts/screen_extras.py immuscope-study` to read the published
benchmarks for all three ImmuScope models. The same JSON record is available
under `reference_studies.immuscope` in the MCP `declare_corpora` response.
Both entry points work offline and take no study inputs.

| Model | Evidence in the study | Reported performance |
|---|---|---|
| ImmuScope-EL | Eluted MHC-II ligands and decoys, evaluated across alleles | Precision–recall AUC 0.856, positive predictive value 0.796 |
| ImmuScope-CD4 | Identification of known CD4 epitopes within their source proteins for a specified MHC-II allele | Mean per-triplet ROC AUC 0.825 |
| ImmuScope-IM | Peptide-level immunogenicity on 17,897 held-out records, including sampled negatives | ROC AUC 0.909 (95% CI 0.901–0.918) |

Each value describes performance on its own study cohort. Measuring a
therapeutic's clinical anti-drug antibody incidence requires patient data.
The Figure 2 source workbook reproduces the EL metrics from 58 allele rows
and the CD4 mean from 842 triplets. Its caption gives 824 for the paired
statistical comparison. The Figure 5 workbook omits the pooled IM ROC panel.
Integrating the curve in the published figure gives 0.90936. The confidence
interval comes from the authors.
[Shen et al., Figures 2 and 5 and Methods](https://doi.org/10.1038/s42256-025-01073-z)

A local CPU test ran the released ten-checkpoint ensemble for each endpoint on
one fixed reference, native human insulin B9–23 (UniProt P01308) presented by
HLA-DQ8. The raw ensemble scores were 0.21929 for EL, 0.27916 for CD4, and
0.95919 for IM. Each model has its own scale. Human islet-derived CD4 T-cell
receptors from two donors with type 1 diabetes responded to this peptide in
a published experiment. The exact peptide–HLA pair occurs in three rows of
the released CD4 evaluation set and one row of the IM training set. The
high IM score is therefore an in-sample result. This control verifies model
execution on a known epitope. [Human assay, Figure 4](https://doi.org/10.2337/db16-1025)

## Reference tables

`mhc_i` and `mhc_ii` cannot clear against an absolute cutoff: those cutoffs were calibrated
to pick candidate epitopes out of a peptide library, and across every window of a protein
they are met by serum albumin, by IgG and by ubiquitin. A rule saying "clear = no binding
window anywhere" would be a claim no human protein satisfies.

Instead the design's **binding peptides per 100 windows** is compared with the same count
over proteins people tolerate at high systemic exposure. Score these once per campaign, with
the same tool, version and alleles as the design:

| Protein | Accession |
|---|---|
| Human serum albumin | `P02768` |
| IgG1 constant region | `P01857` |
| Ubiquitin | `P0CG47` |

A reference table adds a `protein` column (`protein`, `accession`, `entry`, `id`) and the
protein's **length**, either as a `length` / `protein_length` column or implicitly from a
complete scan — one that starts at the protein's first residues, so the furthest peptide end
is the length.

```{important}
A binders-only export is the common trap. Filtered to its binders, an albumin scan ends at
the last binder rather than residue 609, and the density computed from it measured **6.25**
where the complete scan of the same protein measured **0.49**. An inflated bar always errs
toward clearing the design, so a scan that cannot be shown to be complete is refused with
`reference_length_unknown`.
```

A length that *was* read and is shorter than every peptide width the reference was scored at
is a different fault with a different remedy: the protein holds no window of that width, so
it has no density, and it is refused with `reference_too_short_for_width`, which names the
proteins and their stated lengths. Where only some candidates drop that way, the ones that
did are listed in `reference_proteins_too_short` beside the bar the others set.

The design clears when its density is at or below the highest reference density.

Only the three proteins above may set the bar. A label has to *be* one of them, after an
isoform (`-1`) or version (`.2`) suffix is dropped — `P02768`, `P02768-1`,
`sp|P02768|ALBU_HUMAN`, `sp|P02768.2| ALBU_HUMAN (Homo sapiens)` and the bare entry name
`ALBU_HUMAN` all name albumin, while `P02768-FRAGMENT-1-76` and
`sp|Q9Y6K9|TNF_HUMAN,P02768` name something else and are refused with
`reference_not_tolerated_protein`. Rows are then merged by accession, so one protein under
two spellings is one bar candidate rather than two — written as two, a 76-residue "fragment"
at 96.05 per 100 windows sat beside the honest albumin row at 0.4967 and the higher one won. A
row for any other protein is dropped rather than counted, so a stray entry cannot lift the
bar. Rows are also checked against the length
they claim: a protein of length *L* holds *L − w + 1* windows of width *w*, and a peptide
starting at *s* ends at *s + w − 1*. An export that pooled several proteins under one
accession breaks both and is refused with `reference_rows_exceed_protein` — such a table
divided three molecules' binders by one molecule's residues and raised the measured bar
3.46×, which turned a hit into a clear.

## The proteome

`proteome_offtarget` counts exact distinct 9-mer matches between the designed chain and a
protein FASTA. Point it at one with `--proteome`, or set `HUMAN_PROTEOME`:

```bash
curl -o UP000005640_9606.fasta \
  'https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP000005640&format=fasta'
```

Any 9-mer shared with the proteome is a `hit`. This is exact identity only — a 9-mer
differing by one residue is a real cross-reactivity risk and reads as clear here.

It must be a whole protein proteome. A `clear` here means "no shared 9-mer in this file",
so every 9-mer the file does not hold is an off-target the axis cannot see. The human
reference carries about 10.8 million distinct 9-mers; a file an order of magnitude below
that is refused with `proteome_too_small`, and a coding FASTA with `proteome_not_protein`.
Both are easy to reach by accident — a UniProtKB download with the **Sequence** column
unticked parses as one record of about a hundred 9-mers, and `cds.all.fa` sits beside
`pep.all.fa`. The axis records `proteome_kmers` so a clear always says what it was
measured against.

## Plasma fold change

`plasma_fold` is how far the target's circulating level moves between disease and health. A
target whose level swings with the disease moves the antigen sink with it, so the dose that
works in one patient does not in another.

No public per-target API reports this, so it comes from a table you supply:

```
fold	source
3.4	Sun 2023 UKB-PPP
```

A linear fold column is `fold` or `fold_change`. `log2_fold_change` is converted with
`2 ** abs(value)` before that comparison; the stored measurement stays the number in the cell.
A provenance column is one of `source`, `study`, `reference`, `doi`. **Both are required** — a
fold change without a provenance is a rumour. The verdict uses magnitude, so a target that falls
in disease counts the same as one that rises, against `--plasma-fold-max`.

A ratio is symmetric about 1, not 0: in a `fold` or `fold_change` column a fivefold fall is
written `0.2` and a fivefold rise `5`, and both are measured as five. In a `log2_fold_change`
column the symmetric point is 0, and `-2.32` and `2.32` are both about fivefold. Where a table
holds several rows, the row judged is the one with the largest magnitude on that scale, so a
downward row is not passed over for a smaller upward one. The stored measurement is always the
number in the cell. `fold_column` identifies its input scale. `linear_fold_magnitude` records
the magnitude used for comparison when it can be represented as a finite number.

### Human Protein Atlas comparison groups

The standalone Human Protein Atlas plasma abundance screen (`hpa`) is retired.
The separate `plasma_fold` screen
and the `plasma_abundance` target lookup retain their existing settings.

The [Human Protein Atlas blood table](https://www.proteinatlas.org/humanproteome/blood/data)
contains several control groups for a disease. For a comparison with healthy controls,
pass `control="Healthy"` to `plasma_fold_from_hpa`. It selects that group before
comparing magnitudes and includes the group in the source text. A missing group
or ambiguous control column blocks that conversion. Omitting `control` retains the
existing behavior of considering all groups for the disease.

The saved `plasma_fold_hpa.json` benchmark links two public structures to the
acute myeloid leukemia comparison against healthy controls. Keep the converted
`plasma_fold.tsv`, `screening_observations.json` and both reference files with it.
The review checks the files and the chain accessions before reporting the
[published differential abundance flag](https://www.proteinatlas.org/humanproteome/blood/disease%2Batlas/method/detail).
It requires both an absolute log2 fold change above 0.5 and an adjusted p-value below
0.05. A value exactly at either boundary leaves the flag off. Both flagged and
unflagged measurements remain undecided. This comparison describes the study groups.
The separate run limit still comes from `--plasma-fold-max`.

## Toxicology panel

A ligand binder (`ligand`, `small_molecule`, or `non_polymer`) reads `toxicology.tsv`, or
`toxicology.csv` when no `.tsv` is present. Protein, peptide, and nucleic screens leave that
file unread, so a panel column there does not enter their evidence.

The cells are concentrations in nM. A reading at or below 10_000 nM (10 µM) is a hit on that
axis. A higher reading is clear. The cut is the panel rule already used by the combination
judge. An axis with no cell stays untested, and the coverage bar stays untested until `herg`,
`pgp`, and `bcrp` are all clear. A hit on any panel axis, including `nav1_5`, `bsep`, or a CYP
outside that bar, makes the call `axis_hit`.

Long form names the axis and the concentration:

```
axis	nm
herg	50
pgp	20000
bcrp	20000
```

`axis`, `protein`, and `panel` are the axis column. `nm`, `ic50_nm`, `value_nm`, `reading_nm`,
`concentration_nm`, and `aff_nm` are the concentration. Wide form uses one column per axis id,
optionally with an `_nm` suffix. A column whose own name says nM (`herg_nm`, `herg (nM)`,
`herg_ic50_nm`) needs no unit cell; a column named only for the panel protein (`herg`,
`bcrp`, `nav1.5`) is read only when a unit cell reads nM, and is refused with
`reading_not_nm` otherwise, because a micromolar export under that header was judged a
thousandfold too strictly. The axis ids are `herg`,
`nav1_5`, `cyp3a4`, `cyp2d6`, `cyp2c9`, `cyp1a2`, `cyp2c19`, `pgp`, `bcrp`, and `bsep`.
`Nav1.5` matches `nav1_5`, and `P-gp` matches `pgp`. Where a row carries more than one axis
column, every one is read, so a table naming the gene in `protein` and the panel id in `panel`
resolves on the `panel` cell. Within one method, source, endpoint and assay, the reader
uses the most potent determinate reading and records `n_readings`. Across groups it
retains each opinion and any disagreement. Exact-ligand exports carry the InChIKey. A
compound mismatch or unverified identity in an automatically written Octant table leaves
the panel untested. A blank cell, `n.a.`, `true`, or `false` is no reading.
`0` is a reading, and at or below 10_000 nM it is a hit. A banner of blank lines and lines
beginning `#`, `---`, `//`, or `;;` is skipped, and the file is UTF-8 with or without a
byte-order mark.

A `unit`, `units`, `uom`, `standard_unit`, or `standard_units` cell that names anything other
than nM (`nm`, `nanomolar`, `nmol/L`) leaves that axis untested. The number is not converted
from µM or from a percent. A blank unit cell leaves a column whose own name says nM as
nM; a column named only for the panel protein is refused with `reading_not_nm`.

Each axis is judged against its own cut, recorded on the axis as `threshold` with
`threshold_source` naming where that cut came from. Every axis currently carries 10_000 nM
and the source `program_convention_10uM`: 10 µM is this program's convention across the
panel and is not a published bar for any one of these ten proteins.

### Bounded readings

An assay writes `>10000` for a compound that showed no activity and `<100` for one that
saturated, either in the cell itself or in a `relation` / `standard_relation` column beside the
number. A bound is read, and it decides the axis when every value it admits falls on one side
of the cut:

| Cell | Verdict |
|---|---|
| `>10000`, `>=10001`, `>30000` | clear — above the cut whatever the figure is |
| `<100`, `<=10000` | hit — at or below the cut whatever the figure is |
| `>=10000` | `reading_not_decisive` — 10000 itself is a hit, above it is a clear |
| `>5000`, `<50000` | `reading_not_decisive` — the interval straddles the cut |

`measurement` stays the number the table wrote and `qualifier` records the bound, so a tab
never shows a figure the file does not contain. A cell's own bound wins over a relation column.
A relation this does not understand, such as `~`, makes a **bare** number not a reading — but it
does not delete a bound the cell carries. That distinction was once missing, and the asymmetry it
produced was the giveaway: `<100` beside a flatly contradicting `>` was a hit at 100 nM, while
`<100` beside a `~`, which claims nothing at all, was deleted outright. It cost readings in both
directions — a bound a hundredfold inside the cut lost its hit, and one well clear of it lost its
clear.

A negative cell, a non-finite cell, or a cell that is neither a number nor blank leaves that
axis untested. A comma decimal such as `10,5` is `cell_unparsed`, and `unparsed_columns`
names the column. **An axis that already measured a hit keeps it**, even when another cell for
that axis could not be read: a reading the table made is not deleted by one beside it, because
that deletion turns a panel hit into a `screened_clear` headline.

The file is refused in full, as `toxicology_unreadable`, when a column this reader uses is
repeated, when the header holds none of the columns it reads at all, when a row carries more
fields than the header has columns, or when a concentration sits on a row that names no protein.
The last two move one protein's number onto another protein's name. A row that names a protein
outside the panel is dropped rather than refused, and a repeated notes column is ignored.
`axis_evidence.json` wins over the table on that axis and keeps the table's own state as
`measured_state`.

This screen does not launch a predictor and does not contact a service. A clear coverage bar
is the supplied table against the 10_000 nM cut.

## Paralog co-evolution

A protein or peptide screen reads `paralog_coevolution.tsv`, or `paralog_coevolution.csv`
when no `.tsv` is present. The note is stored on the `paralog` record. It does not change
the paralog state, which stays whatever UniRef50 membership or the Compara identity
measured. A curated clear in `axis_evidence.json` is still needed where Compara cannot
answer, or where no `--paralog-identity-max` was named.

The columns are `same_shape` (`yes` or `no`), `co_evolution` (`high` or `low`;
`co-evolution` and `coevolution` are the same column), and `toxicity`
(`toxic` or `non-toxic`; `other_species_toxicity` is the same column).
`species`, `organism`, `taxon`, and `other_species` name the organism and are
optional. A blank cell, `n.a.`, or `inconclusive` is no reading. `true` and
`false` name the shape. A trailing period and a non-breaking space are ignored.
A number in the co-evolution column stays unclassified: it is not turned into
high or low. Two alias columns that name different classes leave the note unset,
and `unparsed_columns` names them. Two different organism names on one row are
omitted. A pasted sequence in an organism cell is omitted.

For a shared shape, the note identifies the supplied co-evolution level and the
reported outcome in the other species. The human outcome is recorded as
`human_toxicity_state: untested`. The historical `coevolution_signal` values
identify these four combinations for readers of earlier records.

Several agreeing rows store `coevolution_rows` and the species names. Rows that name
different notes stay untested with `coevolution_disagreement`, which records both notes
and no row count: those rows agreed on nothing. A row with no same shape leaves the note
unset.

The file is refused in full, as `coevolution_unreadable`, when a column this reader uses
is repeated, when the header holds none of the columns it reads at all, when a row
carries more fields than the header has columns, or when a quote is left open. The last
two are the ones that change an answer rather than withhold it: a surplus field reads
every later cell under its neighbour's column name, which moved a row stating high and
toxic onto `low` and flipped the note to the opposite one of the four; and an open quote
swallows the rows beneath it, so a table whose second row disagreed came back as a single
confident note. A repeated notes column is not a surplus field, and a trailing empty cell
is not one either.

More than 256 data rows is `coevolution_truncated`. A file over 1 MiB is
`coevolution_too_large`. Either bound withholds the whole table, so an earlier row cannot
stand in for a later one. A one-word organism label spelled only from the residue alphabet
is dropped as a pasted sequence when it runs to twelve characters or carries a capital
after its first letter; `salamander`, `killifish` and `Canis familiaris` are kept. This
note is the supplied table read with those four rules.

## Chemical liability

A protein or peptide screen reads the designed chain from the generated CIF already
in the run. The record is `chemical_liability`, next to `sequence_developability`.
The sequence is not stored, and neither is a file path. Ligand and nucleic screens
omit the key. `axis_evidence.json` does not gain a chemical axis.

The motifs are Asn-Gly and Asn-Ser (deamidation), Asp-Gly (isomerization), and the
N-glycosylation sequon Asn-X-Ser/Thr where X is not Pro. Methionine and tryptophan
are counted. Each site stores its residue number, counted from 1 on that chain, and
the motif name (`NG`, `NS`, `DG`, `NXS`, or `NXT`).

When `_struct_conn` names a disulfide, a cysteine with a disulfide partner is not
free and a cysteine with no partner is counted. A disulfide is `conn_type_id`
`disulf`, or a `covale` link between two cysteine SG atoms. A loop row and a
single non-loop `_struct_conn` category both count. A loop whose values do not
fill a row does not.

A bond of any other kind is not an answer. A file whose only bonds are metal
coordination leaves free cysteine untested, not counted: the parse preset this
program uses keeps `covale` and `metalc` and drops `disulf`, so a design against
a metalloprotein carries coordination rows and no disulfide rows, and a count
taken from it would be a hard number from a file that recorded nothing about
disulfides. A CIF with no disulfide row leaves free cysteine untested and still
reports the sequence motifs. An untested free-cysteine read stores the state
and no count. A number the screen did not store is left off the closed page,
and a gauge is drawn only for a stored number.

The isoelectric point and the net charge at pH 7.4 use the Bjellqvist 1994 pKa set
(Electrophoresis 15:529-539), including the residue-specific terminal values used by
ExPASy Compute pI/Mw. The stored name is `bjellqvist_1994`. No pass band applies to
the counts or to either charge number. The measured line names a hotspot only when
its count is above zero, and it names only the motif names `NG`, `NS`, `DG`, `NXS`,
and `NXT`. The closed page uses those same names. A count stays when the name is
omitted. The closed page draws the report, including the zeros, on the
sequence-developability area. A chemical read that cannot be completed omits this
record and leaves the sequence metrics in place.

## Drug-type reports

`modality_screen` sits beside `chemical_liability`. The binder kind chooses the
checks. The sequence is not stored, and neither is a file path. `axis_evidence.json`
does not gain an axis for this report.

A protein or peptide chain is read from the generated CIF. Whitespace in the
chain is ignored. Furin sites are Arg-X-Lys/Arg-Arg, stored as `RXKR` or `RXRR`.
Overlapping windows are counted separately. Asp-Pro bonds are stored as `DP`.
N-terminal glutamine is true when the chain starts with Gln. A letter outside
the twenty standard amino acids is counted by its 1-based position and is not
stored as a letter. The rest of that chain is still scanned. The longest run of
one residue is stored as a length, a single residue letter, and a start number.
The longest hydrophobic run uses the Kyte-Doolittle residues with positive
hydropathy, the same scale as GRAVY: Ala, Cys, Phe, Ile, Leu, Met, and Val.
The aliphatic index is the Ikai 1980 mole-percent formula for Ala, Val, Ile,
and Leu. For a partly identified sequence, the reported lower bound uses the
identified residues and the full chain length. A wholly unidentified sequence
has no reported index. `sequence_entropy_bits` is the Shannon entropy of the residue
composition in bits, so the scale is fixed: a chain drawing evenly on all
twenty residues approaches 4.3219 and one residue alone is 0.
`most_common_residue` and `most_common_fraction` name the residue that takes
the largest share, with the earlier letter chosen when two tie, and
`distinct_residues` counts how many letters appear. These four catch the
low-complexity a run length cannot: `AVAVAVAVAV` has a longest run of one and
an entropy of 1 bit. No cut applies to any of them, and they stay off the
measured line. The closed page draws the entropy, the commonest residue, and
the distinct-residue count. The molecular weight is the sum of the free amino-acid masses from
the IUPAC atomic weights below, minus one water for each peptide bond. A letter
outside the twenty standard amino acids leaves that mass out. The measured
line names a furin site, an Asp-Pro bond, N-terminal glutamine, or
a nonstandard letter only when that count is above zero. The index, the mass,
and the reports below stay off that line. A residue number below
1 stays off the line and off the closed page. The count stays. Run lengths stay
on the closed page.

The molar extinction at 280 nm follows Pace et al., Protein Sci. 1995, 4:2411:
tyrosine 1490, tryptophan 5500, and cystine 125. `extinction_280_cystine` counts
every pair of cysteine as one cystine, and `extinction_280_reduced` leaves that
term at zero. An odd cysteine is not a cystine. The absorbance of a 1 g/L
solution is that extinction divided by the stored molecular weight, rounded to
four decimal places, and it is stored only when the extinction is above zero.
A letter outside the twenty leaves both numbers out. The source is `pace_1995`.

The N-end rule half-life is the ExPASy ProtParam table (Bachmair, Finley and
Varshavsky, Science 1986, 234:179; Gonda et al., J. Biol. Chem. 1989, 264:16700;
Tobias et al., Science 1991, 254:1374). The words are stored for mammalian
reticulocytes, yeast, and E. coli. Proline has no E. coli estimate, so that
field is omitted. A nonstandard N-terminus omits the estimate. The source is
`n_end_rule`. The closed page prints a phrase only when it is one of those
published words.

`residue_composition` counts the twenty standard letters that occur, and leaves
the key out when none do. A nonstandard letter stays in `nonstandard_count` and
is not stored as a letter. `atom_counts` sums the same residue formulas as the
molecular weight, in the order C, H, N, O, S, then removes H2 O once for each
peptide bond. A zero count is omitted. A letter outside the twenty, or a count
that would go negative, leaves the atoms out.

A Kyte and Doolittle 1982 span is a run of 19-residue windows whose mean
hydropathy is greater than 1.6. Overlapping windows merge into one span, which
stores the 1-based ends and the highest window mean in that span, rounded to
four decimal places. A chain shorter than 19 residues, or one with no window
above 1.6, stores a count of zero and an empty span list. A letter with no
hydropathy value leaves the report out. The method is `kyte_doolittle_1982`.
A mean equal to 1.6 is not a span. This count is separate from the longest
positive hydrophobic run, and it does not set the membrane axis.

Historical AGGRESCAN records follow Conchillo-Solé et al., BMC Bioinformatics 2007, 8:65. The
residue scale is Sánchez de Groot et al., BMC Struct. Biol. 2005, 5:18, Table 1.
The window is 5 residues at a length of 75 or below, 7 at 175 or below, 9 at
300 or below, and 11 above that. One virtual residue is added at each end: the
N-terminal value is the mean of Lys and Arg, and the C-terminal value is the
mean of Asp and Glu. Residues that sit outside a centered window copy the first
or last window center. `na4vss` is the sum of the window averages divided by
the length and multiplied by 100. A hot spot is five or more consecutive
residues whose window average is strictly greater than -0.02 and that contain
no proline. A chain shorter than its window, or a chain with a letter outside
the twenty, leaves `aggrescan` out. The method is `aggrescan_2007`. This number
does not change the call, and it is not a row of `solubility.tsv`.

No pass band applies to any of these numbers. They stay off the measured line.
The closed page draws them, including a zero extinction and a zero span count.

A nucleic chain uses A, C, G, T, and U. GC fraction is the share of G and C.
CpG positions are 1-based starts of the dinucleotide CG. A letter outside that
alphabet leaves the oligonucleotide report out. The measured line names CpG only
when the count is above zero. A position below 1 stays off the line.

A ligand report reads `_chem_comp` rows whose type is `non-polymer`, from a loop
or from a single non-loop category. A value may sit on the tag line or on the
next non-blank line. A quoted token is read without the quotes, and a quote
that contains spaces stays one cell, so a component name or formula does not
move the formula weight. The name and the formula are not stored. Water
component ids are left out. One remaining component stores its formula weight
when that cell is a positive finite number. When the cell is missing, zero, or
not finite, the weight is the sum of the IUPAC conventional atomic weights for
the chemical formula — C, H, N, O, P, S and most of the table are the 2005
values (Wieser, Pure Appl. Chem. 2006, 78, 2051), and about twenty heavier
elements carry a later revision, among them Pt 195.084 and Au 196.966569 —
rounded to
three decimal places, and the source is stored as `iupac_conventional`. A
trailing charge token is not part of the mass. The formula string is not stored.
A formula with an unknown element, a zero count, parentheses, or a dot hydrate
is left out, and no partial sum is stored. Two or more components store
`composition: ambiguous` and the count, and no weight. A loop whose values do
not fill a row adds no component. An unclosed quote is not a cell. The measured
line does not name the weight.
A component id of nine or more standard amino acids is omitted. No pass band
applies to any of these numbers. The closed page draws the report on the
sequence-developability area, under a heading that names the binder kind.

## Membrane, and the two oligo axes

Three axes sat in `AXES_BY_KIND` and in `BARS` from the day the classes were defined
and were measured by nothing. A peptide's `sequence` bar requires `membrane`; a nucleic
binder's `oligo` bar is `off_target_hybridization` and `innate_immune` and nothing else.
Until these were implemented neither bar could be reached by measurement at all: a
peptide could not clear its own bar however hydrophilic it was, and a nucleic design came
back `untested` with no blocker and no file anyone could supply to change it.

**`membrane`** is measured for a peptide only, from the Kyte-Doolittle 1982 scan that was
already being computed for the drug-type report and then thrown away. A span is a
19-residue window whose mean hydropathy is strictly above 1.6, merged with its
overlapping neighbours; one span is a `hit` and the spans are stored with their peak
hydropathy. No span, over a chain long enough to hold a window, is a `clear`. A chain
shorter than 19 residues is `chain_shorter_than_window` and stays undecided — the
criterion says nothing about an 8-mer, which is not the same as clearing it — and a chain
carrying a letter with no hydropathy value is `hydropathy_unknown`. The judge refuses the
axis for any other kind, so a protein binder's record does not carry it.

**`off_target_hybridization`** mirrors `proteome_offtarget`. Supply a nucleotide FASTA as
`transcriptome.fa` (or `.fasta`, `.fna`, `.txt`, and each of those `.gz`) beside the run, or name one in
`HUMAN_TRANSCRIPTOME`. Every exact 15-base seed of the design **and of its reverse
complement** is counted against it: an antisense oligo hybridizes where a transcript
carries its reverse complement, and a sense or passenger strand hybridizes as itself, so
both orientations are searched. U is read as T throughout, so an RNA design and a DNA
reference compare. One seed occurring in the file is a `hit`; none is a `clear`, and
because that clear is a statement about one file the file's base count, digest and name
are stored beside it. A reference under 1,000,000 bases is `transcriptome_too_small` —
the same guard the proteome reader applies, because a clear against a two-record FASTA
would read like a clear against a reference. A file whose letters do not read as bases is
`transcriptome_not_nucleic`, the mirror of `proteome_not_protein`: a protein FASTA is a
quarter ACGTN letters and holds only 423 windows of fifteen consecutive ACGT letters (in
105 low-complexity tracts of UP000005640_9606), so searching one would clear every
design but a poly-A, poly-G or poly-T one, against a file
that cannot hold a transcript.

The seed is 15 bases rather than 7, but 15 does not make a perfect match rare. 4^15 is
1.07e9 against the roughly 3e8 bases of a human transcriptome, so any one 15-mer occurs
0.28 times in it by chance, while 4^7 is 16384 and every 7-mer occurs thousands of times
over. This is the same arithmetic behind the >= 15-nt perfect-complementarity rule used
for antisense off-target triage, and it is why a seed-region match alone is not screened
here. A design shorter than one seed is `chain_shorter_than_seed`.

Measured against a 3e8-base reference, fifteen random designs of 18 to 80 nt and the
published ODN 2006 each matched at least one seed by chance -- 0.18 to 0.42 of their own
seeds -- and only a poly-A design cleared. So a hit is a pointer into the reference for
someone to read rather than a count of off-targets, and only a clear is a statement
about the whole file. The 1,000,000-base floor is the proteome reader's, and a clear
against a file that size is a clear against 0.3% of a transcriptome, which is why the
record stores that file's base count and digest.

A gzipped reference is read directly, which matters because that is the only form
Ensembl and GENCODE distribute cDNA in — without it the file this seed width is argued
for was never found beside a run, and the axis stayed untested on a machine that had it.
The byte bound is argued in uncompressed FASTA bytes, so a compressed reference is held
to a quarter of it rather than admitting four times the content the limit was chosen for.
A byte-order mark is tolerated, as it is in every other reader here.

**`innate_immune`** reads two published TLR9 CpG motifs: the murine consensus
5'-purine-purine-CG-pyrimidine-pyrimidine-3', whose optimal hexamer is GACGTT (Krieg et
al., *Nature* 1995, 374:546), and the optimal **human** hexamer 5'-GTCGTT-3' (Hartmann et
al., *J Immunol* 2000, 164:1617). GTCGTT is **not** an instance of the murine consensus —
its second base is a pyrimidine — and Hartmann reports that ODN built on the murine
formula show no or only weak activity in human cells, so both rules are read separately
and neither stands for the other. A design carrying a hexamer either rule reads is a
`hit`, with the count, the one-based positions and the motif that fired at each position
stored. CpG present but in neither motif keeps its count and stays `cpg_not_consensus`.

A design with no CpG dinucleotide at all is **not** a clear. It is
`cpg_free_not_evidence`, and that is deliberate: it cannot present the CpG motif, but
TLR9 is not the only innate sensor an oligo meets — RIG-I, TLR3, TLR7 and TLR8 and the
backbone chemistry are all outside what a sequence consensus can answer. A clear here is
curated into `axis_evidence.json` by someone who can speak for the rest. This was once the
same refusal `paralog` made for a singleton cluster; `paralog` now has a measured route
through Compara identity, and this axis has no equivalent.

All three roll up across a run by the rule the proteome axis has always used, now written
once in `rollup_axis`: one design hitting makes the axis a `hit` and is named in `failed`,
every design clear makes it `clear`, and anything else stays `untested` carrying the first
undecided design's own blocker. A hit's measurement is the worst of the hits, so a rollup
cannot read milder than the designs it summarizes.

## The declared pass criteria

`configs/metrics/pass_criteria/all_pass_criteria.yaml` declares eleven named criteria —
`unconditional`, `ppi`, `antibody`, `dna`, `motif_scaffold`, `internal_coords`,
`sm_binder`, `ame`, `ame_no_ligand`, `disco` and `developability` — each a set of metric
columns with a bound on every one. `rfd4-evaluate` evaluates them and writes a
`<name>.pass` column for each into `per_example_metrics.csv`.

The screen reads each criterion and its companion `<name>.all_metrics_present` column.
The separate `pre_oracle_pass` flag records the earlier filtering step.

`refold` now carries every declared criterion:

```json
"refold": {
  "criteria": [
    {"name": "ppi", "state": "fail",
     "thresholds": [
       {"metric": "oracle_ppi.ptm_coi", "bound": "min", "cut": 80.0, "measured": 86.2, "met": true},
       {"metric": "oracle_ppi.min_ipae_coi", "bound": "max", "cut": 1.5, "measured": 2.9, "met": false}
     ],
     "failed_thresholds": ["oracle_ppi.min_ipae_coi"]}
  ],
  "declared": 11, "evaluated": 1,
  "criteria_file": "configs/metrics/pass_criteria/all_pass_criteria.yaml"
}
```

The stored pass flag belongs to the evaluated run. The diagnostic bounds come from the
checkout at screen time, identified by `threshold_source: repository_defaults`. A run
with overrides can legitimately disagree with those comparisons. The reader resolves
the same-file threshold reference used by `internal_coords`. It supports inclusive and
exclusive ranges and per-design `min_of`, `max_of` and `mean_of` reductions. Each operand
must be finite. The reported measurement is the least favorable value among applicable
designs for each bound.

`rows_measured` counts determinate pass flags and `rows_expected` counts applicable
rows. A measured failure sets the criterion to `fail`. A whole-run `pass` requires
a measured pass on every applicable design. A partial evaluation reports
`incomplete`, including a stored zero with `all_metrics_present=0`. Legacy tables
without a presence column can still supply a binary flag. Missing rows cannot
establish that a bound held. A run without flags reports `not_evaluated`, and an
unreadable criteria file reports `criteria_not_found`. These entries are evidence
alongside the separately chosen screening bar.

## Folding a design somewhere else

Every criterion above needs a refold, and the oracle that produces one may not be
runnable on the machine that did the designing. AF3's weights are licence-gated, a
container runtime may be missing, and the AlphaFold Server has no API at all: it wants a
sign-in and hands a download to a browser. In all three the fold is obtainable — it just
does not arrive through a subprocess.

So the route is files in both directions. `src/rfproteina/disease/refold_export.py` writes
the request; `src/rfproteina/metrics/oracles/imported_refolds.py` files the answer at the
paths every oracle already looks in. Nothing in between is automated, and nothing is
uploaded: a request sits on disk until someone sends it.

```bash
# write the requests, and say what is outstanding
human --refold disease_runs/generations/<disease>/<target>/<run>

# file what came back, and say what is still missing
human --refold <run> --refold-import ~/Downloads/folds
```

### What the export writes

Two files per run. One `<design>.fasta` each, which is what any folder driven by sequence
takes — including a service whose submission is a person pasting text. And one
`refold_requests.json` recording what was asked for, so the manual return leg has
something to be checked against.

Each request carries every polymer chain, not just the binder, with the designed one
marked `|design` and the rest `|context`. Refolding a binder alone answers whether the
binder folds; it cannot answer whether the **complex** forms, which is what `ptm_coi`,
`min_ipae_coi` and the aligned binder RMSD are about. A request that omitted the target
would have changed the question without saying so.

The chain marked `|design` comes from the metrics table, which records it as a chain
*instance* id — `A_1` for the first instance of chain `A` — while `entity_poly` names the
strand `A`. The screen never had to reconcile those because it matches against a parsed
structure's `chain_iid`, where `A_1` is right. The export reads `entity_poly`, so it drops
one trailing instance number when the raw value matches no strand. A value matching
neither spelling leaves the chain unmarked rather than guessed: a request marking the
wrong chain as the design is worse than one marking none, because the mark is what a
reader trusts.

`--refold-dir` moves where the requests live; it defaults to `refold_requests` inside the
run.

**The hosted AlphaFold Server is not this route.** Its JSON dialect, allowlists, token
budget and daily quota belong to `rfd4-af3server` — see
[the AlphaFold Server guide](../how-to/af3-server.md). Use `rfd4-af3server prepare` and
`rfd4-af3server retrieve` for that service; this mode is for folders that take a
sequence.

### What the import accepts

A file is matched to a design when its stem holds that design's id at a token boundary —
containment, not a prefix, because tools put their own word first. The AlphaFold Server
returns `fold_binder_0_model_0.cif`, which no prefix rule matches. The boundary is what
keeps that from going too far: `binder_1` does occur inside `binder_10`, and what follows
it there is a digit, so one design can never claim another's fold.

Subdirectories are searched, so an unpacked download can be handed over as it is. Where a
tool returns several models for one design, the lowest rank in the filename is kept —
rank 0 is the best-scoring model in both AF3's and the server's numbering — and the rest
are reported as `superseded_files`. Importing all five in turn would have left whichever
sorted last in place, which for a ranked set is the worst of them. A file matching no
design is reported in `unmatched_files` rather than skipped, because an import that
silently did nothing is the likeliest failure here.

A confidence JSON beside the structure is used for that design, under any of four
spellings: `<stem>_confidences.json`, `<stem>.json`, or the summary file AF3 and the
server write (`<job>_summary_confidences.json`, numbered per model). Missing it is not a
loud failure — the fold imports with its confidence recorded absent, and the criteria that
needed those numbers then report bounds they could not check rather than bounds that
failed. Every imported record carries `imported_refold: true`, which a supplied file
cannot clear, so a reader can tell these numbers did not come from the oracle named on
the file.

A refusal writes nothing at all. The confidence JSON is what marks a design refolded, so
one written beside a structure that cannot be read would make the design look done and
measure nothing.

### Knowing what is left

Both directions end by reporting the round trip, because the leg between them is manual
and the server caps jobs per day: a batch comes back over several sittings.

```json
"status": {"requested": 22, "refolded": 15, "outstanding": ["binder_16", "binder_17"]}
```

`unrequested` appears when a design is refolded but absent from the manifest — a design
generated after the export was written, or folded by a local oracle. Not an error, and not
counted against the batch, but said, so a count here cannot quietly disagree with the
directory.

A design's refold is filed under its own base directory, which is the parent of its own
folder rather than the run root: a run nests designs below `inference_samples/`, and
`design_output_dir` requires a design folder to be a direct child of the base it is given.
Taking the ids by listing the run's directories instead produced `inference_samples` as a
design name and reported every real design as never having come back.

`--refold-oracle` sets the name the refolds are filed under. It appears in every filename,
so it has to match the oracle the metrics are configured with; it defaults to `af3`.

### What this does not do

It does not sign in, submit, or download. It also does not decide whether you are
permitted to use a particular fold: a service's terms are between you and that service,
and the AlphaFold Server's output terms in particular restrict what its predictions may be
used for. This reads and writes files you already have.

## Solubility and aggregation

A run folder accepts supplied scores from CamSol, Aggrescan3D, Protein-Sol
and AGGRESCAN in `solubility.tsv`, with `solubility.csv` as a fallback.
New drug-type reports do not calculate a sequence AGGRESCAN score. The
supplied-solubility reader still accepts existing measurements, including
Aggrescan3D results, after retirement of the [standalone review](#aggrescan3d-archived-example).

For native Protein-Sol output, put the authors' `seq_prediction.txt` in the
run folder. For an ordinary FASTA header, also supply the predictor input as
`protein_sol.fasta`. The full header must match the sample ID and its sequence
must match the resolved chain. A report with the FASTA header
`>sha256:<lowercase SHA-256 of the uppercase sequence>` can establish that
identity directly. Both inputs are limited to 1 MiB each.

The `protein_sol.samples` records preserve the native `scaled-sol` score,
the population reference, predicted percent solubility and predicted pI in
separate fields. A missing or ambiguous match carries a blocker for the
sample. The population value describes the authors' reference dataset.
[University of Manchester software and paper](https://protein-sol.manchester.ac.uk/software)

The separate `protein_sol_population` comparison passes when the scaled
score is above the population value in that same native row and fails
when it is below. A tie or incomplete or invalid evidence leaves the
comparison undecided. The program uses the precision in the report.
For example, a native 0.446 reference is displayed as 0.45 in the
[authors' example](https://www.protein-sol.manchester.ac.uk/examples/solubility/2trx/results).
This is a relative model comparison only. Neither predicted percent
solubility nor predicted pI affects its direction. It does not score
other methods in the supplied solubility table.

Each row needs three things: a score (`score`, `solubility`, `solubility_score`,
`aggregation`, `aggregation_score` or `value`), the method that produced it
(`method`, `tool` or `predictor`), and a provenance (`source`, `study`,
`reference`, `doi` or `version`). A row missing any of them is not stored, and
`incomplete_rows` counts those. A `unit` and a `note` are kept when present.

```
score	method	source
0.72	CamSol intrinsic	Sormanni 2015
-1.8	Aggrescan3D a3d	Kuriata 2019
```

Several rows are kept in file order, so one design can carry a score from each
tool it was run through.

The table preserves each method's scale. There is no common score cutoff.
The optional RDKit class check below leaves the overall run verdict and
all other solubility methods unchanged.

**RDKit Huuskonen test labels** are available for exact matches to the
[257-record test file distributed by RDKit](https://www.rdkit.org/docs/data/README.html).
With RDKit installed, place the unmodified `solubility.test.sdf` in
`DATA_PATH/rdkit/` (default `data/rdkit/`). The verified file has SHA-256
`71fbac86a75146b2f7a142f8939c159435d20813fbc0022f9fce0510f0e7ee02`.
The installed file is checked again for saved decisions. If a copy is
present in the run folder, it must also match.

Use the same candidate ID in `ligand_candidates.tsv` and the supplied
table. For example, the row below records the native fields for caffeine.

```tsv
candidate_id	score	method	source	unit	note
med_03	-0.97	RDKit Huuskonen	Huuskonen 2000, doi:10.1021/ci9901338	RDKit SOL	solubility.test.sdf ID 712 (C) high
```

The program verifies the named molecular graph against both representations
in one unique reference record. It checks the original score, class and
record ID. The separate `rdkit_solubility_class` check passes **(C) high**,
fails **(A) low** and leaves **(B) medium** undecided. Missing, ambiguous
or inconsistent evidence cannot yield a pass or failure. A numeric score
alone never determines the class. This comparison applies only to the
RDKit test file. Other methods can report the same candidate independently.
Repeated note headers or conflicting class notes or citations leave the
affected RDKit comparison undecided while preserving the supplied readings.

The file is refused in full, as `solubility_unreadable`, when a column this
reader uses is repeated, when the header holds none of them, when a row carries
more fields than the header has columns, or when a quote is left open. More than
32 rows is `solubility_truncated` and a file over 1 MiB is `solubility_too_large`;
either withholds the whole table.

## Design diversity

`design_diversity` is the one record about the set rather than about a design.
Every other screen reads one chain, so a batch whose replicates came back as the
same molecule passes each of them once per copy and reads as that many separate
shots.

It is written whenever two or more designed chains could be read, for any binder
kind, and is left out otherwise: one design has nothing to differ from, and a
record saying so would read as a measurement. When any chains could not be
read, `unreadable_designs` counts them separately. The total attempted is
`designs` plus `unreadable_designs`.

`designs` and `distinct` are how many chains were read and how many of them are
different strings. Identity is counted position by position between two chains of
the same length only. A pair of different lengths is not aligned: an alignment
would have to choose a gap penalty, and the number it produced would be that
choice as much as the designs, so the pair is counted under `uncompared_pairs`
instead.

When no two readable designs share a length, `pairwise: not_compared` applies
only to positional identity. The report omits `groups`, `largest_group`,
`max_identity` and `mean_identity`. The board shows any available window
similarity separately, including zero. When some lengths match, it shows how
many of the possible pairs contributed to positional identity.

`max_similarity` and `mean_similarity` answer that run anyway. They are the share
of `kmer_width`-residue windows two designs have in common, as a Jaccard index
over every pair whatever their lengths: 1 when the two draw on exactly the same
set of windows, 0 when they share none. It needs no alignment and no common
length, so it is the number to read when `pairwise` is `not_compared`. A chain
shorter than one window is left out of it rather than scored 0.

It is reported and never grouped on. The cut that would turn a similarity into
"the same design" is not one this program gets to choose, so the grouping below
stays on positional identity, where the threshold has a plain meaning.

When at least one pair could be compared, `max_identity` and `mean_identity` are
over those pairs, and `groups` is how many designs the run really produced, under
single linkage at `threshold` (0.9): a chain of near-identical designs is one
design however it is reached, and a design with no comparable partner is its own
group. `largest_group` is the biggest of them. The threshold is a reading aid for
that count, not a pass band — no call turns on any of these numbers.

Past 200 designs the counts are still reported, because they cost one pass, and
the pairwise block is left out with `pairwise: not_performed` and the bound under
`limit`, because that work grows with the square of the batch.

### Sequence diversity archived batches

The standalone `sequence_diversity` screen is retired.
The shared diversity report and saved
measurements stay available. No individual structure receives a verdict.

All seven recommended batches contained ten distinct sequences each. Of the
315 pairs within batches, five had matching lengths and contributed to positional
identity. Three batches had no such pair. All seven reported window similarity,
including one with a recorded mean and maximum of zero. The 0.9 threshold
groups designs by positional identity only.

## Supplied scores and curated evidence

### A curated call records what it rests on

Some axes have no measured clear at all. `innate_immune` refuses one for a CpG-free oligo.
`paralog` used to be in this list and no longer is: with `--paralog-identity-max` set and
Compara reachable it has a measured clear, and a curated one is needed only where Compara
cannot answer. For those, a curated clear is the only way the axis ever clears — and a `screened_clear` resting on one that recorded
no reason cannot be checked by anyone who was not in the room.

An entry in `axis_evidence.json` may still be the bare state it has always been:

```json
{"paralog": "clear"}
```

or it may carry the basis with it:

```json
{
  "paralog": {
    "state": "clear",
    "reason": "No reviewed human paralog shares the binding face.",
    "source": "UniProt 2026_03 review, ticket RFD-412"
  }
}
```

`reason` and `source` are both optional text, each at most 300 characters — a sentence and
a citation, not a document. The axis record then carries them under `curated`, and the
closed page prints them under the curated-call line. An entry with no basis records
`curated: "basis_not_stated"`, and the page says so: a curated call with nothing behind it
is a fact about the record, not an absence to pass over.

A field that is not `state`, `reason` or `source` is refused by name rather than ignored,
because a misspelled `reason` that is silently dropped leaves exactly the record the field
was added to prevent. So is a state that is not `hit` or `clear`, an entry with no state, a
blank reason and one past the bound.

An axis named twice in one file is refused the same way — `axis_evidence.json names paralog
twice. Each name is given once.` JSON keeps the last value for a repeated key and says
nothing, so appending a clear after a curated hit dropped the hit, with the file's own bytes
digested in `inputs` as though they said one thing. This is the refusal the metrics reader
already makes for a repeated column, and this is the one file that can set a state outright.

A file that cannot be read at all — a folder of that name, a dangling link, a permission
error — refuses that one directory with `axis_evidence.json could not be read.` It used to
raise out of the sweep, which abandoned every other run in the tree, and a dangling link was
read as though no evidence had been supplied.


`immunogenicity.tsv` and `ada.tsv` take a single `score` column and override the computed
measurement. A supplied score is reported but never becomes `hit` or `clear`, and it is
tagged `supplied_table` rather than named after a formula this program implements.

`axis_evidence.json` supplies a curated judgement for any axis **of this run's binder kind**:

```json
{"paralog": "clear"}
```

For a protein binder those are `immunogenicity`, `proteome_offtarget`, `mhc_i`, `mhc_ii`,
`ada`, `paralog`, `plasma_abundance`, `plasma_hub` and `plasma_fold`. Only `hit` and `clear`
are accepted as values.

An axis belonging to another kind, or a misspelled name, **refuses the screen for that
directory** rather than being ignored — a typo that silently did nothing would leave you
waiting for a verdict that was never going to change.

A supplied state overrides a measurement, and the record keeps what the measurement said
under `measured_state` and `measured_blocker`, with `source: axis_evidence` — so a curated
call is never mistaken for a measured one.

Every axis block prints that: the printed line names the axis, `source axis_evidence`, and
`measured <state>` when a measurement was overridden, whether the axis is a sequence axis, a
target axis, a plasma axis, a nucleic axis or the panel. Only the sequence axes were
rendered, so a curated clear over a measured `innate_immune` or `paralog` hit printed
nothing at all and the line read as a plain `screened_clear` — the axes that can only ever
clear by hand were the ones the sentence left out.

## Command-line flags

Use **Validate output files** in the finished-run browser to review files for experimental
handoff. The panel starts with recommendations for the first finished run. Choosing a different
run or **All finished runs** refreshes the recommended selection. Use **Refresh recommendations**
to pick up files added to the same run. The panel preselects installed checks that match the
available files and shows their on-disk sizes where available. **Select all installed** also
selects optional checks such as SHA-256 checksums. **Run selected checks** starts the checks
after you review or adjust the selection. The Zstandard check requires the local decoder.

For a single run, use **Candidate** to scope the structure checks and recommendations to one
sample. A bench-evidence check is recommended when an entry matches that sample or the record has a
run-level status. Shared metrics-table checks and synthesis-receipt checks are optional in this view.

**Therapeutic experimental evidence** checks the format of an attached
`experimental_validation.json` and reports how many entries have a recorded status.
**DNA-synthesis review receipt** checks for a separate `synthesis_review.json` supplied by the
reviewer. The panel reports the receipt's presence and leaves the review decision with the reviewer.

Open the same panel with `--validate-output` and repeat the flag to add another run.

```bash
human --validate-output disease_runs/gene_1ABC_1
human --validate-output disease_runs/gene_1ABC_1 --validate-output disease_runs/gene_2ABC_1
```

### Choose scientific screens for a finished candidate

Open **Post-generation screening** on the results page. The picker lists 79 active
screens. For multiple runs, choose a run first. Choose a candidate and refresh to
see its own recommendations. The initial checks use the run's binder kind, the
candidate's nominated inputs, and the local installation.
Model-backed methods check their required software and assets. Each method shows its
workload and explains which inputs it needs. A prepared QupKake or SyGMa
manifest requests that method when the inputs match.

Uniquely named rows in `ligand_candidates.tsv` can be selected before coordinates
exist. **Select recommended screens** uses the chosen candidate's inputs, stated
experimental objective and workload. **Select all installed screens** also checks
installed methods that need more inputs. The execution report explains each skip.
Saved, attributable observations remain readable if the original producer was removed.

For small molecules, optionally place `screening_context.json` in the run directory.
Use the same candidate IDs as the molecular nominations.

```json
{
  "candidates": {
    "oral-lead": {"route": "oral", "systemic": true},
    "topical-lead": {"route": "topical", "systemic": false}
  }
}
```

Each entry accepts a route, a boolean declaration of systemic exposure, or both.
Supported routes are `oral`, `intravenous`, `subcutaneous`, `intramuscular`,
`inhaled`, `topical` and `other`. A route alone makes no claim about systemic
exposure. A valid `cypstrate.json` can also supply the systemic declaration for
its named candidates. Partial or conflicting evidence leaves the affected
recommendation manual. At run scope, the chosen batch must meet the method's
criteria. Selecting one candidate evaluates just that nomination.

Each card opens with **What this means**, which explains how to read the result, and
**Why this matters**, which connects it to a practical decision. **Evidence basis** names
the comparison behind the screen. **Validation performance** gives its results or identifies
what still needs checking. For example, the archived PRODIGY result cites a
development-set error. The sPyRMSD study compared two RMSD implementations.
Agreement between programs verifies the calculation. Predicting recovery of an experimental
pose requires a matched redocking control. [PRODIGY method](https://wenmr.science.uu.nl/prodigy/method) ·
[sPyRMSD study](https://doi.org/10.1186/s13321-020-00455-2)

A published estimate identifies the endpoint, metric and evaluation population with its source. Sensitivity
and specificity describe two different outcomes at a given cutoff, and RMSE
measures error in the endpoint's units. For a measurement, the row names the
controls or reference needed to assess error. A model without a verified
estimate for the configured release says so. QupKake's published
RMSE of 0.5 to 0.8 pKa units matters most when the expected pKa is near the assay
pH. The Caco-2 study's external macrocycle Spearman correlations of 0.40 for permeability
and 0.19 for efflux support experimental follow-up, particularly for efflux.
The picker identifies that study's model and the subsequent retraining of the
released weights. [QupKake study](https://doi.org/10.1021/acs.jctc.4c00328) ·
[Caco-2 supplement, Figure S4](https://doi.org/10.1021/acsomega.5c04861.s001)

These annotations are available offline, are returned by MCP `plan_screening`
in each method's `performance` object, and accompany selected methods in
`screen.json` under `method_selection.choices`. A locally trained BindingDB
regressor can report held-out errors by target from its configured model manifest.
Each target's error describes that fit. Source links let a reviewer check
published endpoint-specific values, including those distributed with
the retrained release of ADMET-AI. [ADMET-AI v2.0.1 endpoint table](https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv)

The browser captures each selected method's evidence before it runs. Open the
result to see what was available at execution time, even after local model
files change. A result saved without a snapshot keeps its original measurement.
MCP callers can request the same per-result evidence with `include_performance: true`
on `run_selected_screens`. Omitting that flag returns the usual compact results.

**Badapple 2 historical scaffold assay evidence** can be recommended when the
local snapshot and chemistry worker are available and every selected nomination
is a supported cyclic small molecule. Mixed batches remain selectable. Review
the experimental coverage beside each reported scaffold score when choosing counterscreens.

**RDKit assay-interference alerts and descriptors** are checked by default for a ligand
whose nomination identifies one complete, connected molecular graph. The picker verifies
the descriptor software and the PAINS A/B/C, BRENK and NIH catalogues before recommending
the screen. A salt or mixture can be screened manually as supplied. A run containing both
usable and unresolved nominations also requires manual selection. Choosing an individual
candidate checks only its own nomination. Duplicate IDs, wildcard atoms and malformed SMILES
cannot identify a testable molecule. A single titled record in `ligand_smiles.txt` belongs
to the run. A result for an individual candidate requires a row in `ligand_candidates.tsv`.
Catalogue hits can inform the choice of experimental assay controls.
[RDKit filter catalogue documentation](https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures)

**ADMET-AI aqueous solubility** is checked for an explicitly nominated, connected,
carbon-containing molecule with zero net charge. The default covers one CPU batch
of up to 64 distinct molecular inputs. Equivalent SMILES and atom-map labels share
one input. Larger batches, salts, mixtures, net-charged forms and carbon-free
structures remain available for manual selection. For a salt or ion, confirm the
chemical form and planned assay conditions before interpreting the estimate.
The picker verifies the published endpoint definition and all five local regression
checkpoint hashes. Selection reads the molecular graph without running inference.
The result estimates aqueous logS across the conditions represented in the training
data. A pH-specific solubility claim needs a measurement at that pH.
[AqSolDB study](https://www.nature.com/articles/s41597-019-0151-1)

**fastsolv organic-solvent solubility** can be recommended when the local
model is installed, `fastsolv.json` specifies supported conditions, and the
selected solutes all meet the chemistry requirements. The picker shows how many
solutes qualify and the total predictions across the requested conditions.
Select a partially eligible batch manually or select one eligible solute.

**Jazzy hydration and hydrogen-bond descriptors** can be recommended when
the isolated runtime is installed and all selected molecular forms meet the
neutrality and stereochemistry requirements. A mixed batch remains available
for manual screening of its eligible members.

Badapple 2, MetFrag, fastsolv and Jazzy preserve the source of a saved
measurement. A single `ligand_smiles.txt` supplies one result row labelled
`run_ligand`. A named candidate requires a nomination in `ligand_candidates.tsv`.

**Supplied solubility and aggregation measurements** are checked when every row in
scope has a finite score, a method, a source, and an explicit unit or scale. Use
`unit` or `units` for a physical unit or a named predictor scale. A readable score
with an unspecified scale, or a table with some incomplete rows, can be reviewed
manually. An optional `candidate_id` column matches rows to the exact example ID.
A named observation whose ID is absent from the run requires manual review.
A table without that column can be selected for the whole run. Each observation
keeps its candidate, method, source and original value. The reader accepts at most
32 rows and 1 MiB per file.

**Protein-Sol result reader** is checked when the selected protein's resolved
designed chain matches one native prediction, using its exact sequence hash or
the original matching FASTA entry. The prediction can inform a cell-free expression
experiment. A partial run, a peptide selection, or a scope with more than 16 MiB of
structure files requires manual selection. The reader verifies sequence identity
before returning any score. An invalid report, missing match, ambiguous match, or
unresolved chain leaves the affected candidate unchecked. [Protein-Sol study](https://doi.org/10.1093/bioinformatics/btx345)

**Dimorphite-DL ligand protonation states** can be recommended for a finished
ligand run with a valid `dimorphite.json` and eligible molecular input. Set the
pH window from the assay or docking conditions before selecting the screen.

**CREST ligand conformer sampling** can be recommended after the picker verifies
the local runtime and the prepared SDF explicitly nominated in `crest.json`.
For a named candidate, the manifest and SDF title must identify that candidate.

**QupKake microscopic pKa** is checked for an expressly configured ligand run
with one supported, identifiable molecular state. Each distinct state starts its own
xTB calculation. Separate candidate IDs describing the same graph share that calculation.
Multiple distinct states, partially usable nominations, unnamed SDF records and
hydrocarbons stay available for manual selection. The latter require an explicit
site-specific assay question. The picker uses the provider's own graph and atom-map
checks and verifies the released code, checkpoints, xTB executable and parameters.
It can make this decision before enumerating protonation sites or running xTB.
[QupKake method](https://doi.org/10.1021/acs.jctc.4c00328)

**SyGMa human metabolite prediction** is checked when a ligand run requests
metabolite ranking for one identifiable organic parent with resolved stereochemistry.
The default budget permits one iteration of each requested phase. Multiple parents,
repeated reaction phases, or unspecified parent stereochemistry warrant a manual
choice. Equivalent nominations share one ranking. An invalid graph, a disconnected
salt, or an ambiguous ID cannot identify a parent. The picker verifies both release
rule tables and leaves reaction enumeration to the selected run. The ranking
proposes structures for analytical confirmation. [SyGMa release](https://pypi.org/project/SyGMa/1.1.0/)

**MetFrag measured spectrum comparison** can be recommended when the local
runtime is available, `metfrag.json` names an eligible measured product-ion
list, and at least one nominated ligand matches the measured precursor window.
The picker shows how many nominations matched and how many peaks were supplied.
It checks how many distinct eligible molecular structures those nominations represent.
A lone compatible structure can explain fragments, but distinguishing alternative
identities requires additional candidates or a reference standard.

**ESP-Sim prealigned ligand comparison** can be recommended when the local
runtime is installed and `espsim.json` identifies an eligible candidate and
reference pair in the same frame.

**PoseBusters** is checked for one uniquely named ligand with a concrete molecular
graph and a finite 3D conformation in the nominated SDF. The picker keeps a
distorted pose eligible so the run can report failing geometry. Separate poses
require separate energy checks and a manual choice. A 2D drawing or ambiguous
pose ID cannot supply coordinates for a candidate. When reviewing stored results,
named boolean checks and complete published pass rates can be preselected.
Coverage counts alone and partial published runs remain available for review.
The native SDF option uses the ligand-only checklist. [PoseBusters documentation](https://posebusters.readthedocs.io/en/latest/)

**Ligand component composition** is checked when each selected structure names
one non-water ligand component with a positive formula weight or a complete
interpretable formula. The result identifies the component and the source of its
mass in daltons. The program rounds the exact sum once at the precision of the
listed value, up to three decimal places. At an exact midpoint, either adjacent
value passes. For example, 157.21350 Da agrees with both 157.213 and 157.214 Da.
A sum of 157.21351 Da agrees only with 157.214 Da at that precision.
If the file lists more than three decimal places, the program also rounds the
listed value to three places, rounding an exact half up. For example, a listed
157.21250 Da becomes 157.213 Da for comparison. The original figures stay visible.

Before recommending review of a disagreement or midpoint, the picker checks the
same CIF block for a complete [component atom list](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/chem_comp_atom.html).
Each atom must have a distinct name and belong to the named component. Element
counts must match the formula, including hydrogen. An incomplete, ambiguous or
conflicting list keeps the review manual. A confirmed disagreement retains the
`formula_weights_disagree` warning and fails the file check. Differences in the
atomic weights used by the source can also explain a disagreement.
A partly readable run stays manual. The 16 MiB interactive budget counts decompressed structure
text. [wwPDB formula-weight definition](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_chem_comp.formula_weight.html)

**Protein composition and mass** is checked for an attributable designed protein
or peptide chain whose standard amino-acid sequence is fully resolved. A nucleotide
chain or conflicting assignments for the same strand cannot provide this endpoint.
The reported average mass is for the unmodified linear chain. Modifications and
annotated disulfides prompt manual review before comparing it with an intact-mass
measurement. A partially resolved cohort can be inspected per candidate.

**Protein charge and isoelectric point** is checked for a fully identified standard
polypeptide when the Bjellqvist model brackets a zero crossing between pH 0 and 14.
The result reports the modeled charge at pH 7.4 and the pKa set used. When the
curve has no crossing in range, the charge can still be selected manually and the
pI carries its own blocker. Annotated modifications and disulfides also prompt
manual review of this unmodified-chain estimate. [ExPASy pI documentation](https://web.expasy.org/compute_pi/pi_tool-doc.html)

Both readings are measurements only. The sign of the estimated charge carries
no pass or fail decision. Check the saved `charge_basis` before interpreting a
result. When a file labeled cyclic reports `unmodified_linear_chain`, the estimate
describes the linear chain and does not account for cyclization.

**GRAVY mean hydropathy** is checked when every residue in each assigned protein
or peptide chain has a value on the Kyte–Doolittle scale. The score is a residue
average. Both high and low values are reportable. Partial cohorts and chains
with annotated modifications can be selected manually. [Kyte and Doolittle](https://pubmed.ncbi.nlm.nih.gov/7108955/)

**Instability index** is retired and remains visible only in historical records.

The shared [design diversity report](#design-diversity) still gives batch measurements.
The [standalone sequence diversity screen](#sequence-diversity-archived-batches),
P-SEA, AGGRESCAN sequence score
and [Aggrescan3D review](#aggrescan3d-archived-example) are retired.
The structure viewer still uses P-SEA for secondary structure estimates.

| Screen | When the picker recommends it |
| --- | --- |
| Stereochemistry | Each selected candidate has a recognized reference-comparison endpoint on its declared scale. The producer's `percent_correct` columns contain fractions from 0 to 1. An attached percentage needs an explicit percentage unit. |
| Steric clashes | The parsed structure has finite atom coordinates and at least one nonbonded pair eligible for the native check. |
| Bond lengths | The parsed structure contains bonds with finite coordinates at both ends. |
| Octant and BindingDB exact lookups | The nominated molecular form has a determinate measurement in the local reference. Multiple distinct compounds or a reference above the interactive byte budget prompt manual selection. |
| BindingDB Chemprop | An installed, compatible model and a valid molecular nomination make model inference available for manual selection. |
| OpenFE | The proposed edge and both simulation phases agree across completed files. A single repeat in either phase leaves the uncertainty unresolved and the reader manual. |
| BayeshERG | A nominated connected molecule and the verified local model make an optional cardiac ion-channel screen available. Each distinct molecule requires 30 stochastic draws. |
| Supplied toxicology | At least one supplied assay has a readable concentration, a named source and endpoint, and an identity matching the nominated compound. The table is reviewed at run scope. Distinct assays retain separate readings. |
| sPyRMSD redocking pose recovery | Each nominated control in scope has a matched experimental ligand, two readable 3D poses and matching receptor-frame IDs. |
| SCScore synthetic complexity | An explicitly nominated comparison contains distinct eligible small molecules and remains open for chemistry review. |
| CYPstrate substrate profiling | Systemic exposure and at least one supported human CYP isoform are declared for the selected small molecule. |
| ToxScan saved toxicity predictions | The local reader matches the nominated molecule to its export, the source identifies it as in-domain, and at least one toxicity classification is reported. |
| ToxScan study fingerprint model for Ames | A verified CPU fit is installed, the selected ligand has a supported molecular graph with a fingerprint absent from training, and its saved author export has no Ames call. |

**CATH S95 requested topology** reads the archived 24-generation comparison
from `cath_s95_references.json`. The program rechecks the T column from
[`score_cath_axis.py`](../../scripts/score_cath_axis.py). An exact match with
the requested topology passes. A different measured topology fails.
A record without a CATH hit remains undecided and counts toward the number
requested. A deeper superfamily annotation adds no extra condition.
The measurement comes from the archived best hit by E-value against
CATH S95 v4.4.0. The recorded label and the requested label must belong
to the same generation.

Keep the request and result records, `screening_observations.json` and the
24 original structures together. The picker recommends reviewing the saved
observations with the CATH provider configured. Every file must match the
archived checksums. Unrelated attachments receive no topology verdict.

**GearNet class and architecture agreement** compares the two verified
classification levels with their reference labels on the 13 public controls.
Both must match to pass. A disagreement on either level fails. Missing or
internally inconsistent labels leave the comparison undecided. For example,
class 3 is consistent with architecture 3.40, but the pair fails against
the reference labels 3 and 3.30. The released topology map has 1,472
labels for 1,336 outputs, so topology stays untested.

Keep `gearnet_references.json`, `screening_observations.json` and the 13
input files together. With the checkpoint and mapping installed, the
picker recommends review of these saved results. The program verifies
the file identities, label records and mapping before reporting the comparison.
Other observations remain descriptive. A model label mismatch describes
the classifier's agreement on this panel only.

**Foldseek TM-score topology check** applies only to the fixed 13-entry
public reference panel. The panel uses freshly computed Foldseek TM-scores.
Each entry has 12 other entries to compare against. For each comparison the
program takes the greater of the query-normalized and target-normalized
TM-scores. The highest-ranked other entry must have the same topology to
pass. A different topology fails. A tie for first, no available same-topology
peer, or incomplete evidence leaves the result undecided.

Keep `foldseek_tm_panel.json`, `screening_observations.json` and all 13
reference files together. The reader verifies the panel, scores and file
hashes even for an individual review. The picker offers the saved review
when the Foldseek provider is installed. This check is independent of the
novelty search cutoff, archived bit scores and clustering results.

**Archived Chemprop BSEP similarity** applies only to two saved reference
drawings. The `chemprop_bsep_similarity` check passes at a nearest-training
count Tanimoto similarity of 0.4 or higher and fails below 0.4. The held-out
drawing at row 45291 scored 0.8113207547169812 and aspirin scored 0.3492.
Only aspirin had an explicit model applicability flag. This separate numerical
comparison says nothing about prediction accuracy or safety.

For this review, keep `chemprop_bsep_reference.json`, `screening_observations.json`
and the supplied candidate files together and unchanged. The reader checks
their SHA-256 hashes. Missing, modified or ambiguous evidence cannot produce a
verdict. Automatic selection also requires a recognized Chemprop installation.
The comparison does not apply to fresh predictions, other saved observations
or archived ExtraTrees results.

**Bond lengths** reports the full fraction of listed bonds over the applicable
element-specific limit. The separate `overlong_bonds` file check passes at exactly
zero and fails for any positive fraction. The program uses the unrounded overall
`bond_length.frac_unreasonable` value. Missing, invalid or category-only readings
cannot decide the file. The picker requires at least one listed bond and finite
coordinates at both ends of every listed bond.

This approved check follows the strict behaviour of [AtomWorks 3.0.4](https://github.com/RosettaCommons/atomworks/blob/v3.0.4/src/atomworks/io/utils/bonds.py).
The [release constants](https://github.com/RosettaCommons/atomworks/blob/v3.0.4/src/atomworks/constants.py)
set the upper limits. Equality is allowed. The screen measures a copy and leaves
the original file and run verdict unchanged. A pass cannot establish that all
required bonds exist or that none are too short.

**Steric clashes** is a measurement only. Both zero and positive values stay
undecided. The [native metric](https://rfd4-proteina.org/latest/reference/api/metrics.html#rfproteina.metrics.design_metrics.compute_clash_stats)
counts each atom involved in at least one eligible contact closer than 1.5 Å
once and divides by the total number of atoms. Bonded pairs and pairs with
both atoms held fixed are excluded. The exact overall field is
`frac_atoms_clashing_1p5A`. The five categories can overlap. The program
never substitutes a category or the rounded interface summary for this
measurement. Missing and invalid readings remain unavailable. The separate
[polymer–ligand filter](../../configs/metrics/pre_oracle_filters/all_pre_oracle_filters.yaml)
uses only the inter-residue polymer–ligand fraction. It applies to runs tagged
`ligand_clash_filter` that do not carry `no_ligand`. A count from another
category or an overall run verdict cannot establish this filter's result.

For BayeshERG, place the released source and checkpoint under `DATA_PATH/bayesherg`
and the compatible Linux interpreter at `DATA_PATH/bayesherg-runtime/bin/python`.
`BAYESHERG_ROOT` and `BAYESHERG_PYTHON` can select an explicitly configured
installation. The authors specify noncommercial terms for the weights and prediction
results. [BayeshERG release terms](https://github.com/GIST-CSBL/BayeshERG)

For a saved BayeshERG reference prediction, check that the reference compound
and the generated file represent the same molecule before attaching results.
Save the original CPU `bayesherg-live` report as `bayesherg.json`. Its reference
and observation keys must match the candidate ID. Under `bayesherg` in
`screening_observations.json`, supply one row for each of the three readings.
Use `probability` for `herg_prob` and `probability_squared` for both
`aleatoric` and `epistemic`. Include `candidate_id`, `endpoint`, `unit`, numeric
`value`, `source_sha256` (the original report) and `structure_sha256` (the
single matching uncompressed `_generated.cif` file) on every row.
The reader checks file hashes, release and checkpoint identifiers, the
30-sample method, the original readings and the variance sum. These checks
detect changed inputs. They cannot establish chemical identity on their own.

The approved `herg_model_flag` passes below 0.5 and fails above 0.5.
Exactly 0.5, invalid readings and unverified attachments remain undecided.
The model flag describes the stored blocker probability only. It provides
no clinical safety verdict. The two variances remain separate. Fresh model
runs still require explicit selection.

During interactive generation, the browser offers these choices when the run files
are ready, before the optional screens start. An explicit CLI selection applies directly.

**Select all installed screens** includes optional methods and readers. Each selected
method returns a separate result. A method whose inputs belong to another candidate or
are missing returns its reason and skips the calculation. **Select recommended screens**
restores the defaults for the current scope. **Clear screen selection** allows an empty
selection. **Run selected screens** processes the selected methods serially.

Calculations produce a fresh measurement. Local result readers inspect the named analytical
files. The previously recorded observations section displays attributable values from the
saved screen, published metrics or a supplied observation file. A database client in this
section reads attached observations locally. The picker makes no remote database request.
When generated files are present, only observations naming a candidate in the run are
returned. Mixed or unverifiable candidate attribution leaves the stored review manual.
The main screen keeps its required verdict criteria.

### Archived ExtraTrees BSEP similarities

The standalone BindingDB ExtraTrees regressor is retired.
The saved comparisons were recommended individually and together. They recorded
count Tanimoto similarities of 0.60 for `med_14` and 0.36 for aspirin
(`med_02`) against 440 stored fingerprints. The 0.4 boundary describes
applicability only. Both candidate verdicts stay undecided. Chemprop retains
its own comparison.

### Archived GtoPdb identifier counts

The standalone GtoPdb screen is retired.
Both saved drawings were recommended individually and together. Of the
9,365 reference rows, three matched the exact identifier for aspirin
(`med_02`) and none matched `med_05`. Keep both counts undecided. A zero
count means the table had no exact match. It says nothing about approval
or activity. Preserve the earlier aspirin similarity as a separate result.

### DeepSP and DeepViscosity archived examples

The standalone DeepSP (`deepsp`) and DeepViscosity (`deepviscosity`) readers are
retired.
The [DeepSP table](https://github.com/Lailabcode/DeepSP/blob/86cd81dc22f003ff6dc0b0739f9a8c1a9727c953/DeepSP_descriptors_anarci2.csv)
contains 30 descriptors per input. The [DeepViscosity notebook](https://github.com/Lailabcode/DeepViscosity/blob/bf7a500da445b93c7f2546a3fa62062ac10e4fc0/DeepViscosity_Predictor.ipynb)
uses those descriptors to report a probability and a low or high model flag.
The two reviews share input data. Keep their results separate and leave both
archived examples undecided.

### Aggrescan3D archived example

The standalone `aggrescan3d` review is
retired.
The [supplied-solubility reader](#solubility-and-aggregation) stays available.

The external Aggrescan3D 1.0.2 static report for
[1UBQ](https://www.rcsb.org/structure/1UBQ) supplied 76 residue scores.
Their mean was −1.46904 A3D score units. The [authors describe the mean](https://pmc.ncbi.nlm.nih.gov/articles/PMC4489226/)
as a comparative measure. The program assigns no pass or fail to it.
The translated control repeated the same values and counts as the same example.

The service could read the saved mean. It could not find the executable,
so the picker left this review manual for both the folder and the file.
The archive records both explicit reviews. A residue profile cannot replace
a labelled whole-structure mean. The retired AGGRESCAN sequence score uses
a different scale.

### Antibody chemistry archived example

The standalone review (`antibody_chemistry`) is
retired.
The shared numbering tools and archived observations
stay available.

The archived [1N8Z](https://www.rcsb.org/structure/1N8Z) report counted
17 flags across two variable domains. Six of those flags fell within
the loops. Keep the subset separate and count the file once. The input
checksum identifies a FASTA file. Its chains B and A match the corresponding
declared polymers in the archived structure. Chain C was outside this review.

The second software check reproduced both counts. Its success describes
agreement between runs. The report sets no acceptance threshold, and
the structure remains undecided. The [1UBQ](https://www.rcsb.org/structure/1UBQ)
control could not be numbered. It contributes no measurement or verdict.

### STRING archived examples

The standalone STRING review (`string_network`) is
retired.
The picker recommended both saved observations together
and separately. The counts belong to the named accessions. They do not
describe contacts in the structure files.

| Structure and chain | STRING mapping | Distinct physical partners returned |
| --- | --- | ---: |
| [1AO6](https://www.rcsb.org/structure/1AO6) A | [P02768](https://string-db.org/network/9606.ENSP00000295897) | 11 |
| [4MQJ](https://www.rcsb.org/structure/4MQJ) B | [P69892](https://string-db.org/network/9606.ENSP00000338082) | 12 |

Both ten-row previews were incomplete. The archived [partner lookups](https://string-db.org/help/api/)
used a 2,000-row limit and the physical network. The separate version lookup
reported 12.5. The [confidence filter](https://string-db.org/help/scores/)
of 700 out of 1,000 applies to individual links. Both structure verdicts
remain undecided.

The separate target check `plasma_hub` still accepts `--plasma-hub-max`.
With no maximum supplied, both target records show `untested` and
`threshold_not_set`.

### ProLIF archived examples

The standalone ProLIF review (`prolif`) is
retired.
The [ProLIF 2.1.0 examples](https://prolif.readthedocs.io/en/v2.1.0/notebooks/docking.html)
include two poses of the same molecule. The stored PDB pose gave 12 interaction
flags and the first record in the SDF gave 8. Each result uses the same receptor.
The original SDF checksum covers nine poses. Keep the record number and the
checksum of the specific record with the whole-file checksum.

The picker recommended review of the two saved results individually and
together. Each pose retains its own ID, five counts and original source.
Both stay undecided. The deliberately separated control is excluded. ProLIF
counts [interaction flags for residue pairs](https://prolif.readthedocs.io/en/v2.1.0/source/modules/interaction-fingerprint.html).
The separate geometric fingerprint screen counts nearby atoms or groups.
Keep the methods and units separate.

### Geometric fingerprint archived examples

The geometric fingerprint review (`geometric_fingerprint`) uses the two public
files described [above](#prolif-archived-examples). The picker recommended
the saved measurements separately and together. The native reader obtained
different chemical drawings when reading the PDB and SDF files directly.
Keep the reader, original file checksum and record number with each result.
The difference in counts cannot be attributed to the pose alone.

The PDB record gave 65 hydrophobic atom pairs and no nearby ring centres.
The SDF record gave 71 hydrophobic atom pairs and one pair of nearby ring
centres. All five counts per file remain measurements. A zero is a recorded
result. The 52 hydrophobic pairs reported in the earlier software check
came from a synthetic test fixture. That fixture and the displaced controls
are excluded from these public examples.

### DockQ archived examples

A DockQ score alone stays manual. The picker can recommend the verified
[DockQ regression examples](https://github.com/wallnerlab/DockQ/blob/master/run_test.sh)
individually or together when the producer is installed. Keep both model files,
the `references` and `reports` folders, `dockq_references.json` and
`screening_observations.json` together. The review checks each file's identity,
the model-to-reference chain mapping and the reported global score.

Only these two archived examples use the high-band check. A GlobalDockQ of
0.80 or more passes. A lower score fails. An incomplete record stays undecided.
The [published bands](https://github.com/wallnerlab/DockQ#quick-start) apply to the
global score on a 0–1 scale. The interface sum can exceed one. The original
[1A2K entry](https://www.rcsb.org/structure/removed/1A2K) has been superseded
by 5BXQ. Its archived result applies only to the files supplied with the test.
Other comparisons continue to use the caller's `dockq_min` when supplied.

### Contact molecular surface on two archived chain pairs

The two public models use the A/B comparison already recorded in the interface
geometry examples. The saved contact surface is the distance-weighted area
on B facing A. The archive verifies both input files, the partner labels,
the raw area and its four-decimal display value. The PDB and mmCIF readings
agree. A measured zero stays visible. Missing evidence remains undecided.

This review leaves both areas unscored. It covers only the named chains.
The buried area reported by Biotite and the program's usual measurement
against all other chains are separate quantities.

### MMseqs2 archived examples

The picker recommends a review of saved observations. Selecting this review
does not start MMseqs2. For the two archived controls, the program verifies
`mmseqs_references.json` against the original structures, the observations and
each file in `evidence/`. These files preserve the full result tables and
completion records from individual and joint searches of the same reference.

The check follows the program's original match flag. A completed `clear`
passes and a qualifying `hit` fails. The saved generation returned no rows.
The public 1UBQ control returned a qualifying match. A standalone zero, a
missing table or a changed receipt cannot establish a pass. Ordinary saved
fractions remain unscored. The verdict describes only the recorded search.
It gives no evidence of physical interaction or safety.

### Fnat archived examples

The program's standalone Fnat check reports the fraction of reference contacts
recovered on one interface. For the two archived examples only, the first
interface in each [published report](https://github.com/wallnerlab/DockQ/tree/master/testdata)
passes if every reference contact is present. Decisions use counts before
rounding. The first 1EXB interface recovered 68 of 68 contacts, and the first
1A2K interface recovered 117 of 119. Extra contacts and the other 17 interfaces
remain separate measurements. The result applies only to the named interface.

Keep `fnat_references.json`, `screening_observations.json` and the
`inference_samples`, `reports`, `references` and `mapped` folders together.
The mapped copies use the authors' [chain correspondence](https://github.com/wallnerlab/DockQ#modelnative-chain-mapping)
to match the original model labels. The review checks the original files, the
mapped copies, the order in each report and all 19 sets of counts. Incomplete or
inconsistent evidence stays undecided. Other Fnat readings have no default
cutoff. A caller can still specify `fnat_min` for a separate comparison.

### Automatic selection and candidate decisions

The picker can recommend 20 additional saved-result reviews when the producer
is present, every selected candidate has an attributable reading, the source
is consistent and the readings fit within the review limit. Duplicate endpoints
and inconsistent units require manual review. These entries read the existing
measurements locally. New BayeshERG and BindingDB Chemprop predictions
require explicit selection. EPA httk simulations, CellGemma and scalar DockQ
review stay manual.
The [saved EPA httk reader](#review-a-saved-epa-httk-batch) uses a separate
manifest and can be recommended without launching a simulation.

Prepared inputs can also enable automatic selection for Biogen solubility, ChEMBL
structure checks, copairs, DSSP, MSBuddy, PKNCA, pybmds, tcplfit2, Thunor, Tox21
interference and US-align. The installed method must accept the inputs and the
nomination must match the current candidate. For a one-candidate manifest in a
larger run, select that candidate before reviewing the recommendations. Planning
does not launch a fit or model. The lists are maintained in
[`screen_criteria.py`](../../src/rfproteina/disease/screen_criteria.py).

**Execution status** tells you whether a provider reported data. **Candidate
verdicts** describe individual checks on those data. For example, a successfully
reported PoseBusters calculation can fail the geometry check. A pass applies
only to the named check. It cannot establish safety, activity or suitability
for use. The main screening call and the campaign's refolding rules stay unchanged.

| Screen | Basis of each candidate decision |
| --- | --- |
| [CYPstrate](#cypstrate-substrate-profiling) | Both native classes pass the prediction coverage check. An explicit model abstention fails. The underlying prediction and nearest-example similarity remain visible for each isoform. |
| [BBBScope](https://github.com/yboulaamane/BBBScope) | A returned BBB+ or BBB− prediction passes the program's availability check in every scope band. An explicit no-prediction response fails. A parsed drawing marked `unsupported_ligand` in a batch with other predictions also fails this check. The program preserves the original reason and whether inference ran. |
| [Badapple 2](#badapple-2-historical-scaffold-assay-evidence) | At least one reported pScore passes the availability check. A completed lookup over one or more scaffolds with no usable score fails. The evidence bands remain separate for every scaffold. |
| GRAVY | The program's unrounded GRAVY value must be at most 0.1. The same bound appears in [the developability criteria](../../configs/metrics/pass_criteria/all_pass_criteria.yaml). This check alone does not decide the other developability metrics. |
| [Lilly Medchem Rules](https://github.com/IanAWatson/Lilly-Medchem-Rules) | Use the native output group. `okmedchem` passes and `bad0` through `bad3` fail. A demerit score alone cannot replace that group. |
| [PoseBusters](https://doi.org/10.1039/D3SC04185A) | Require loaded inputs and all Boolean checks for the selected mode. A failed check fails the pose. A missing check or unreadable input leaves the decision unresolved. |
| [sPyRMSD redocking controls](#spyrmsd-redocking-controls) | Compare the symmetry-corrected heavy-atom distance to the matched experimental pose in the original receptor frame. The [published comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC12570141/) passes at or below 2 Å. The reader requires sPyRMSD 0.9.0, preserved coordinates and separate pose and reference files. |
| [MolProbity geometry](#molprobity-whole-model-geometry) | Check favored and outlier percentages separately for backbone and rotamers using the pinned CCTBX goals. The measurements cover the whole submitted model. |
| [US-align](#us-align-protein-topology-comparison) | Compare the protein TM-score normalized by the nominated reference chain length with 0.5. Report the query score separately. |
| [C-alpha RMSD to input](metrics.md) | Keep the saved distance in Å at full numeric precision. A zero and a small positive value are distinct measurements. Both remain undecided. A blank supplies no measurement. The cutoffs for redocking and refolding do not apply. |
| [Tox21 measured assay interference](#tox21-measured-assay-interference) | Report each deposited sample and assay separately. Inactive passes the interference check and active fails it. Missing or inconclusive results and unspecified stereochemistry remain undecided. |
| Ligand component composition | Compare the [listed mass in daltons](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_chem_comp.formula_weight.html) with the mass calculated from the same component's formula. The [comparison](../../src/rfproteina/disease/modality.py) uses the less precise of the stated precision and three decimal places. Agreement passes, including either nearest value at an exact rounding midpoint. Other differences fail the file check. A lone value leaves the comparison undecided. |
| Stereochemistry | Report agreement with the nominated reference separately for tetrahedral centres, other centres and double bonds. In the [native comparison](../../src/rfproteina/metrics/chiral_metric.py), 1 means all assessed features in that category matched and 0 means none matched. These pass and fail the reference comparison respectively. An attached percentage uses 100 and 0. Partial agreement remains undecided. An absent category supplies no decision. |
| [LiabilityPredictor](https://doi.org/10.1021/acs.jmedchem.3c00482) | Show the six native calls separately. Each interference or putative aggregation flag fails that particular check. The confidence percentage never substitutes for the call. |
| [CarcPNU](https://github.com/gityuling/CarcPNU/tree/5d20553772b56b368dc133b7ecd5f19e86405daf) | Use the [matched experiment's comparison](https://github.com/gityuling/CarcPNU/blob/5d20553772b56b368dc133b7ecd5f19e86405daf/scripts/build_figures.py#L60-L66) separately for each organ and graph seed from 42 through 46. A fusion score below 0.45 passes that benchmark check. A score of 0.45 or higher flags a positive prediction and fails that check. The 20 checks may disagree. They provide no overall vote or estimate of individual cancer risk. |
| [AmesFormer-Pro](https://github.com/luke-a-thompson/AmesFormer/blob/db0916b5dfb85dc3ea6aaa12b6aa5f40c45003e8/reports/retraining-results.md) | Use the corrected Pro evaluation threshold only for that release. Probabilities below 0.5 pass the predicted Ames check. [Values at or above 0.5](https://github.com/luke-a-thompson/AmesFormer/blob/db0916b5dfb85dc3ea6aaa12b6aa5f40c45003e8/scripts/train_reconstructed.py#L29-L33) flag a predicted positive and fail the check. These are predictions. |
| [ChEMBL structure checker](https://doi.org/10.1021/acs.jmedchem.5c00920) | Apply the published V2000 filing rule to the original matched drawing checked with version 1.2.4. The highest penalty must be at most 5. [Warnings at 2 or 5 may still warrant review](https://doi.org/10.1186/s13321-020-00456-1). The [checker](https://github.com/chembl/ChEMBL_Structure_Pipeline/blob/master/chembl_structure_pipeline/checker.py) assigns 6 for 3D coordinates alone. This decision concerns file curation and cannot distinguish good 3D poses from bad ones. |
| RDKit alerts | Report the structure alert, molecular weight, donor count and acceptor count individually from [the program's property checks](../../src/rfproteina/disease/ligand_alerts.py). Scores awaiting calibration and the different logP estimator remain descriptive. |
| ToxScan | For a validated in-domain author export, show the native YES or NO call for each reported flag. A positive flag fails that endpoint check. Preserve missing and numeric-only fields as measurements without an inferred class. |
| Supplied toxicology table | Review the whole run with one verified compound. Each attributed measurement retains its method, source, endpoint and assay. A clear reading passes its own check and a hit fails it under the [program convention](../../src/rfproteina/disease/combinations.py). Bounds must settle which side of the threshold contains the reading. There is no combined candidate decision or inference of safety. |
| [ChEMBL measured safety panel](#saved-chembl-activities) | Compare the median of exact nM readings from the same compound, publication, assay, target and endpoint with the [program threshold](../../src/rfproteina/disease/combinations.py). Values above the threshold pass that check. Values at or below it fail. |
| BindingDB exact lookup | Compare each study group's median for one [measurement type](https://www.bindingdb.org/bind/chemsearch/marvin/BindingDB-TSV-Format.pdf#page=2) with the [program cut for that axis](../../src/rfproteina/disease/combinations.py). Values above it pass and values at or below it fail that check. Only exact nM values count. The full compound key, target accession, curation and source must agree. A supplied table containing the same experiments repeats that evidence. |
| Octant exact lookup | Compare the median CYP3A4 IC50 in nM with the [program cut](../../src/rfproteina/disease/combinations.py). Values above it pass and values at or below it fail this check. Every matching row must agree with the full compound key, accession and [source pIC50 conversion](https://huggingface.co/datasets/openadmet/Octant_CYP_inhibition_reactivity_blog_release). If an older table's rounding changes the outcome, the result stays undecided. The program decision is separate from source quality flags. The same rows in a supplied table repeat the evidence. |
| Local ToxScan fingerprint Ames model | Use only its validated YES or NO call at the [local model's documented cutoff](../../src/rfproteina/disease/toxscan_ames.py). Keep the candidate ID hashed. Training controls receive no pass or fail. |
| [PKNCA 0.12.1 peak sampling](https://cran.r-project.org/web/packages/PKNCA/refman/PKNCA.html) | The approved timing check passes when `tfirst < tmax < tlast` for every subject and interval. A peak at either measurable boundary fails. Times are relative to the interval start and must use the declared time unit. Missing, excluded or inconsistent results take precedence and leave the check undecided. The check describes where the reported peak falls among measurable samples. It makes no judgment about exposure or treatment. |
| [Thunor fitted growth rates](https://core.thunor.net/en/stable/tutorial.html) | The approved slower-growth check compares the unrounded median fitted rate of the treated wells with the median of the matched zero-dose controls, in doublings per hour. A lower treated median passes and a higher one fails. Equal medians and partial fits remain undecided. A pass can occur while both groups are growing. The comparison applies to this plate, cell line and concentration. It gives no statistical significance or clinical verdict. |
| [copairs cross-plate retrieval](https://pypi.org/project/copairs/0.6.0/) | The project checks for perfect retrieval. For every candidate well, the other plates' repeats must all rank ahead of every other treatment by cosine similarity. This gives mean average precision (mAP) of exactly 1 before display rounding. A complete ranking with a misplaced repeat fails. A tie between a repeat and another treatment or incomplete coverage leaves the result undecided, even if the displayed score is 1. Repeated well positions and other layout effects can influence retrieval. This check gives no statistical significance or biological activity verdict. |
| [EPA pybmds logistic goodness of fit](https://www.epa.gov/system/files/documents/2024-12/benchmark-dose-software-user-guide-2024.pdf#page=55) | EPA flags a goodness-of-fit p-value below 0.10 as questionable for this logistic model. The project scores this diagnostic alone. An unrounded p-value of at least 0.10 passes and a smaller one fails. The fit must have usable degrees of freedom, positive ordered benchmark limits and matching input records. Missing or invalid fits receive no verdict. Different endpoints can give opposite results for one compound. Neither outcome establishes chemical safety or selects an overall model. |
| [EPA tcplfit2 source activity](https://mirrors.ibiblio.org/CRAN/web/packages/tcplfit2/vignettes/tcplfit2-vignette.html#consideration-continuous-hitcalls-to-activity-calls) | Only the exact assay `TOX21_ERa_BLA_Agonist_ratio` has a project-approved rule. A reported fit with a supplied inactive call (`hitb=0`) passes and an active call (`hitb=1`) fails. Other assays and missing calls stay undecided. Failed fits remain untested. The reader never infers a call from `hitcall` or AC50. This is a check on one assay, without a general safety conclusion. |
| [Biogen measured solubility](https://github.com/molecularinformatics/Computational-ADME) | Measurement only at pH 6.8. Keep the source value in log10(µg/mL) and preserve any bound. Zero means 1 µg/mL. A negative number means less than 1 µg/mL. Neither implies a failure. No passing concentration is defined. |
| [msbuddy first-formula confidence](https://msbuddy.readthedocs.io/en/latest/updates.html#version-1-4-0-16-november-2026) | For a native summary declared as 1.4.0 or 1.4.1, the authors' individual 5% check passes if the first formula's `estimated_fdr` is at most 0.05 and fails above it. Other versions and missing estimates stay undecided. The check uses the unrounded individual estimate. Report the nominated formula's rank separately. Even a confident first choice can disagree with the nomination, and several structures can share a formula. |
| ESMFold2, Boltz-2 with MSA and OpenDDE | Reuse the existing campaign vote per predictor. A conflict in design or chain identity keeps the votes unresolved. |

BBBScope reports the probability of the positive class, nearest training
similarity, nearest label and scope separately. An availability pass does
not indicate that either class is desirable. A multi-fragment drawing can
be skipped in a recommended batch and unavailable when selected alone.
Testing the same drawing in the authors' app separately cannot supply the
program's missing prediction. Malformed nominations, missing installations,
incomplete receipts and execution errors cannot establish a failure.

**Undecided** means the measurement or rule could not support a decision.
The reason identifies a missing criterion when applicable.
[metapredict's threshold mode](https://metapredict.readthedocs.io/en/latest/usage/using-in-python.html)
counts V3 residue scores at or above 0.5. The program retains the complete
profile and shows the count and percentage for each unmodified chain.
The separately approved `metapredict_disorder_flag` passes only when no
residues reach the threshold. One or more flagged residues fail this check.
An incomplete or unverified profile stays undecided. This flag describes
the model output only and makes no claim about the folded structure.
Older CarcPNU records contain only the [released predictor's](https://github.com/gityuling/CarcPNU/blob/5d20553772b56b368dc133b7ecd5f19e86405daf/scripts/predict.py)
five-seed averages and branch scores. Those averages stay undecided. A fresh run
retains the individual graph scores, the shared fingerprint score and the fusion
score for each seed. [Aiki-Sol](https://github.com/aikium-public/aiki-sol/tree/d8fcbf86d2d1cffdbcfa45c4966626af42193f78)
reports five protocol-specific probabilities and a separate marginal probability
for an unspecified protocol. For the verified v2 model, the approved
`aiki_sol_marginal` flag passes above 0.5 and fails below 0.5. A tie or
invalid reading remains undecided. The five protocol scores are displayed
separately and do not contribute to the flag. This comparison concerns a
model output only. [pICalculax](https://github.com/EBjerrum/pICalculax)
reports the predicted isoelectric point (pI) of the unmodified sequence.
The pI stays measurement-only. A run label describing a modified or cyclic
structure does not validate the prediction for that chemical form. The shared
design diversity report covers the batch. Missing inputs and
unverified releases retain the provider's blocker.

### Saved ChEMBL activities

For a ligand run, save one complete [ChEMBL activity response](https://www.ebi.ac.uk/chembl/api/data/activity.json?document_chembl_id=CHEMBL4028801&target_chembl_id=CHEMBL6020&limit=1000)
as `chembl_activities.json` beside `ligand_candidates.tsv`. Keep the original
JSON including `page_meta`. The reader accepts up to 1,000 activities and
8 MiB. It reads local files and sends no candidate data to ChEMBL.

The picker recommends this review when every selected nomination has a
matching full InChIKey and isomeric drawing, and at least one exact nM
reading on the human panel. The reader keeps Ki, Kd and IC50 separate.
Bounds provide no exact value. Records with [duplicate or validity flags](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions)
require manual review and leave that group undecided. The receipt keeps
activity IDs, original values, the assay and publication IDs, and the file
digest. A generic observation in `screening_observations.json` remains
descriptive. Review it separately from the original export. The same
published measurements in BindingDB or a supplied table repeat the evidence.

### CCD internal bond geometry decisions

For **CCD internal bond geometry**, the picker recommends review of native
`internal_residue_bond` measurements when every candidate has measured bonds
and every populated bond class has complete counts and a finite, nonnegative
mean relative error. Classes with zero total bonds contribute no measurement.
The reader keeps the mean and measured/total count separate for each bond
class. The [BioIR regression limit](../../tests/e2e/test_bioir_equivalence.py)
checks that software experiment. The [wwPDB ligand validation report](https://files.wwpdb.org/validation/view/1cbs_validation.pdf#page=8)
uses bond-length Z scores. Neither supplies a candidate cutoff for this mean,
so the decision stays **undecided**. The project treats the means as measurements
only, even for zero error or full bond coverage. A mean of 0.02 represents a
2% average absolute difference relative to the reference lengths. It gives no
upper bound of 2% on an individual bond. For a fixed ligand in a generated
structure, the measurement describes only that ligand's recorded geometry.

Live picker and MCP results carry `candidate_decisions` alongside `measurement`.
The CLI writes `method_selection.candidate_decisions` in `screen.json`, keyed by
method. Each entry contains `candidate_id`, `decision`, `basis`, `reason` and,
where needed, `endpoint`. The terminal reports counts by method and endpoint.
When reading saved decisions, the program checks them against the same receipt
and scope. Legacy measurements stay readable without acquiring new verdicts.

```bash
human --screen finished-run --screen-selection recommended
human --screen finished-run --screen-method ligand_solubility --screen-method sygma
human --screen finished-run --screen-selection all_installed
```

An optional `screening_observations.json` maps a method ID to rows containing
`candidate_id`, `endpoint`, `unit` and a finite numeric `value`. Use the exact example ID
from the run. The panel returns up to 512 values for each method and reports how many additional
observations it found. It preserves each method's scale and the attachment's attribution.

For `foldseek_clustering`, report group size as a measurement only. A saved
`Foldseek cluster size` counts all structures in that group, including the
selected structure. Keep the original batch and settings with the evidence.
Selecting a single file for review leaves its original group size unchanged.
A numeric cluster identifier is a label and cannot supply a group size.

PoseBusters accepts named 3D records in `ligand_candidates.sdf` for molecule-mode checks.
RDKit alerts, Octant and BindingDB accept the same SMILES nominations as ADMET-AI.
BindingDB exact measurements and model predictions have separate options.
The standalone fingerprint lookup
is retired. For measured data, record the release and the curator of each reading.

Archived GtoPdb results record flags for the named reference compound. A false value for
`approved` or `withdrawn` can reflect a blank field in the source. Leave
missing evidence undecided. Keep exact matches separate from similar compounds.

- The OpenADMET Octant release lists CC BY 4.0 in the dataset metadata and Apache 2.0
  in the card text. Its data licence remains unresolved. The authors ask users to cite
  the accompanying blog and link the dataset. [Dataset card](https://huggingface.co/datasets/openadmet/Octant_CYP_inhibition_reactivity_blog_release) · [Building the OpenADMET Data Engine](https://openadmet.org/Octant_CYP_blog_post/)
- BindingDB staff-curated records in the November 2026 release are CC BY 4.0. ChEMBL
  imports carry CC BY-SA 3.0. Preserve the original terms for other sources or older
  releases. Cite BindingDB and the original reference attached to
  the measurement. [BindingDB terms](https://bindingdb.org/rwd/bind/info.jsp) · [Database paper](https://doi.org/10.1093/nar/gkae1075)
- The IUPHAR/BPS Guide to PHARMACOLOGY uses ODbL 1.0 for the database and CC BY-SA 4.0
  for its contents. Cite the Guide and the underlying references for the records used.
  [GtoPdb terms](https://www.guidetopharmacology.org/webServices.jsp) · [Database paper](https://doi.org/10.1093/nar/gkaf1067)

The toxicology reader accepts a run-level `toxicology.tsv` or `toxicology.csv`.

### Completed free-energy comparisons

For OpenFE, supply the manifest below with its source files directly in the
run directory. The named candidate identifies the comparison being reviewed.

| Manifest | Required fields |
| --- | --- |
| `openfe_inputs.json` | `candidate_id`, `ligand_a`, `ligand_b`, and `results` containing the complex and solvent result filenames |

#### pmx archived reports

Archived `pmx_inputs.json` manifests recorded `candidate_id`, `report`, `forward`
and `reverse` to identify the pmx BAR report and integrated-work files.
The standalone `pmx` screen is
retired.
With the archived PyMBAR 4.0.3 reader available, the
program recommended all three saved reports at both candidate and folder
level. Without PyMBAR, all six selections were manual. The
[archived water reports](https://github.com/deGrootLab/pmx/tree/60e98f7072bd59ba5cff817d26bde118a82aa724/tutorials/workpath_precalculated/edge_18625-1_18626-1/water)
are repeats of one comparison. Each reported estimate and analytical standard
error matched the independent calculation at the printed precision. Those
checks establish file agreement only. Neither structure receives a verdict.

#### OpenFE and AlchemTest comparisons

For the OpenFE repeat-direction check, use the exact name of the candidate
ligand from the recorded comparison as `candidate_id`. The reader validates
both simulation phases and reports the energy difference (B minus A) and
its uncertainty in kcal/mol. It compares every complex repeat with every
solvent repeat using the original values. Three repeats in each phase yield
nine differences. The approved `openfe_repeat_direction` check passes if all
differences have the same nonzero sign and fails if both signs occur.
Any exact tie takes precedence and leaves the check undecided. Each phase
needs at least two repeats. Incomplete, invalid or unattributed records
cannot produce a pass or fail.

The check describes the consistency of the recorded comparison. Either
direction can pass. The differences reuse observations and do not count as
independent simulations. The [OpenFE gather documentation](https://docs.openfree.energy/en/latest/reference/cli/gather.html)
describes the energy and uncertainty reported by OpenFE.

The **AlchemTest hydration comparison** checks two saved alchemlyb benchmarks.
The reference ranges come from the archived GROMACS descriptions for
[ethanol](https://github.com/alchemistry/alchemtest/blob/47d29ce55590453d750735ad1f75e34a7a588ed9/alchemtest/gmx/ethanol/descr.rst)
and [benzene](https://github.com/alchemistry/alchemtest/blob/47d29ce55590453d750735ad1f75e34a7a588ed9/alchemtest/gmx/benzene/descr.rst).
The program applies the separately approved `alchemtest_hydration_overlap`
rule only to those two archived comparisons. A generated conformer identifies
each compound. The energies come from the archived water simulations.

Keep the run's `alchemtest.json`, `screening_observations.json` and original
`inference_samples/<name>_generated.cif` together. The first file records
the dataset revision and a `benchmarks` object keyed by candidate ID. Each
entry carries the InChIKey, CIF SHA-256 and both complete alchemlyb 2.5.0
stage reports under `stages` (`Coulomb` and `VDW`). Each stage contributes
`delta_g_final_minus_initial` and `standard_error` in kcal/mol. The reader
checks all four observations against the pinned reports and validates the
structure before recommending the comparison. An ordinary attachment
without this evidence remains a measurement. Inconsistent benchmark files
need manual review.

To convert water-to-vacuum results to hydration, negate the sum of the two
stage changes. Allow each stage to vary by one reported standard error, so
the half-width is the sum of the two standard errors. Compare the unrounded
range with the reference. Positive overlap passes, a gap fails, and exact
contact or incomplete evidence stays undecided. This comparison provides
neither a statistical confidence interval nor a verdict on molecule quality.

### Reviewing finished runs

```bash
# screen a finished run again, after dropping tables in
human --screen disease_runs/gene_1ABC_1

# every finished run beneath a directory
human --screen disease_runs/generations
```

One invocation screens at most 200 runs, found no more than four directory levels below
`DIR`, and searches at most 400 directories. It says so when it stops at either limit and
exits non-zero, so a larger archive is screened a subtree at a time rather than silently in
part.

The search does not follow a directory symlink and does not read a folder whose name begins
with `.`, and it now says so too: when such a pruned subtree holds a finished run, the sweep
reports itself partial instead of answering "No finished generation was found" and exiting
0. An archive kept on another volume and linked in, or filed under `.archive`, is screened
by naming that path directly.

That check is a bounded look, not a second search. A link to a folder the sweep reads anyway,
such as `current` pointing at a run beside it, is not a gap and is not reported as one. A
pruned folder is read for at most 60 folders, and at most 40 pruned folders are looked into
per sweep. A run buried deeper than that is not reported, so name such an archive directly
rather than relying on the warning.

| Flag | Effect |
|---|---|
| `--screen DIR` | Re-screen a finished directory, or every run beneath it. Generates and downloads nothing. Rewrites `screen.json` and refreshes the screening block of every research trace beside it. |
| `--proteome PATH` | The FASTA for `proteome_offtarget`. Defaults to `$HUMAN_PROTEOME`. |
| `--bar NAME` | Which named set of axes must all be clear. Defaults to the kind's own bar. A bar that kind does not have is refused by name, before anything is measured. |
| `--lookup-targets` | Look the target up in UniProt, the Human Protein Atlas and STRING. Without it the three target axes report `network_not_permitted`. |
| `--plasma-abundance-max` | Blood concentration in pg/L at or above which the target is an antigen sink. |
| `--plasma-hub-max` | High-confidence interaction partners above which the target is a hub. |
| `--plasma-fold-max` | Fold change, by magnitude, at or above which the target is a liability. |
| `--follow-up` | Write and print the generation commands the screen selects for a next round. Starts nothing. |
| `--binder-kind` | Which bar applies. A screen-only run reads it from the run's own files unless you type it. |

## Every blocker, and what to do about it

| Blocker | What it means | What to do |
|---|---|---|
| `unsupported_caco2_structure` | the submitted graph is outside the local Caco-2 screen's structure scope | nominate the intended connected, closed-shell organic molecule |
| `caco2_input_limit_exceeded` | the Caco-2 input exceeds the file or nomination limit | use a nomination file within the 1 MiB and 256-row limits |
| `caco2_checkpoint_missing` | the pinned AstraZeneca Caco-2 checkpoint was not found | ask the administrator to install the published v1 checkpoint |
| `caco2_checkpoint_invalid` | the local checkpoint could not be read or does not match the pinned release | check file access and verify the documented SHA-256 |
| `caco2_runtime_unavailable` | the local Caco-2 prediction runtime could not be loaded | check the installed `ligand-safety` environment and checkpoint-read support |
| `caco2_output_contract_mismatch` | the model output does not match the pinned Caco-2 head contract | check the checkpoint and runtime versions before retrying |
| `dili_structure_unsupported` | the graph is outside this DILI screen's supported structure scope | [archived DILI screen](#small-molecule-drug-induced-liver-injury) |
| `dili_inputs_over_limit` | the DILI nomination source exceeds 1 MiB or 256 rows | [archived DILI screen](#small-molecule-drug-induced-liver-injury) |
| `dili_resources_unavailable` | the local DILI ensemble exceeds the verified artifact limit | [archived DILI screen](#small-molecule-drug-induced-liver-injury) |
| `predictor_not_configured` | no table for this axis | add `mhc_i.tsv` / `mhc_ii.tsv` |
| `predictor_unreadable` | the file is not parseable as a table | check the encoding and delimiter |
| `peptide_column_absent` | ranks with no peptide named | add a `peptide` column |
| `allele_column_absent` | no allele column in the class II table | add an `allele` column |
| `allele_panel_incomplete` | the DR panel is not fully covered | score the alleles named in `missing_alleles` |
| `rank_absent` | the panel is covered but no row carries a rank | the median is a percentile; add a rank column |
| `rank_scale_unknown` | the table does not declare a consensus method | re-run with the IEDB consensus method, or add a `method` column |
| `score_absent` | a table with no usable number | check the rank or affinity column |
| `table_not_from_this_design` | the peptides are not windows of this design | the table is another run's scan; re-score this chain |
| `reference_not_configured` | no reference table | score the three reference proteins |
| `reference_unreadable` | the reference file is not parseable | as above |
| `reference_length_unknown` | the reference scan was filtered, or states a peptide length | re-export the complete scan, or add a real `length` |
| `reference_too_short_for_width` | the reference length was read, and is shorter than every width the table scored | score the reference over a width the protein holds; `reference_proteins`, `stated_length` and `reference_widths` are on the record |
| `ic50_not_nm` | an affinity column states no unit, or states one that is not nM | the cutoffs are nanomolar and nothing is rescaled: rename the column `ic50_nm`, or add a `unit` cell reading `nM`. `not_nm_columns` names the column |
| `reference_ic50_not_nm` | the same, in the reference table | as above. The bar is what a `clear` is taken against, so an affinity of unknown unit cannot set one |
| `width_without_cutoff` | every peptide in the table is of a width no binding cutoff is defined for | score 8–11-mers for class I or 13–25-mers for class II; 12 falls between the two published ranges |
| `calis_mask_unpublished_for_allele` | a presented ligand is restricted by HLA-B\*08:01, whose anchors the paper puts at P2/P5/P9 | no position weight is published for that mask, so the score cannot be computed for it and no anchor set is invented. `mask_unpublished_alleles` names the allele |
| `reference_method_mismatch` | design and reference came from different tools | score both with the same tool |
| `reference_allele_mismatch` | design and reference used different alleles | score both over the same allele set |
| `cell_unparsed` | a rank, affinity or score cell is neither a number nor blank | most often a comma decimal from a German or French Excel export; re-save with a dot. `unparsed_columns` names the column |
| `reference_cell_unparsed` | the same, in the reference table | as above |
| `scan_incomplete` | the scan covers too little of the chain for a density of zero, or for a clear | export the complete scan — every window, at every width scored — not a truncated or filtered one |
| `unscored_windows` | a density of zero, but some window of the chain was never scored | the rank cells reading `-` or `n.d.` are windows the predictor declined; score them, or accept that absence cannot be claimed. `unscored_peptides` counts them |
| `reference_density_implausible` | a reference protein has more than a quarter of its windows binding | the table contradicts its own cutoff — rank ≤ 1 is the top 1% of peptides, and albumin measures 0.49 per 100 residues. Re-export the scan |
| `reference_method_unknown` | exactly one of the two tables declares a `method` | add a `method` column to both, or to neither. Neither tool writes one by default, so a verdict with neither is measured and records `reference_method_undeclared` — one side declaring and the other not is the case that hid a real mismatch |
| `reference_width_mismatch` | design and reference scored different peptide lengths | score both over the same widths; the density counts binders of every width and divides by one length, so four widths against one inflates the bar about fourfold |
| `reference_length_inconsistent` | one contiguous scan whose stated `length` is wrong | correct the length; `stated_length` and `observed_extent` are on the record |
| `reference_allele_unknown` | one of the two tables declares no `allele` | add an `allele` column to both, over the same alleles |
| `reference_not_tolerated_protein` | the reference names no protein from the table above | score albumin, IgG1 or ubiquitin; `reference_proteins` names what was found instead |
| `reference_rows_exceed_protein` | more rows than one protein of that length can hold, or a row ending past it | the export pooled several proteins under one accession; keep each protein's own accession and length |
| `no_presented_ligand` | the class I table presented nothing | expected for a design with no predicted ligand |
| `no_nine_mer_ligand` | it presented ligands, but none of length 9 | include 9-mers in the scan |
| `presented_not_in_design` | the presented peptides are not in this chain | re-score this chain |
| `proteome_not_configured` | no FASTA | pass `--proteome` or set `HUMAN_PROTEOME` |
| `proteome_unreadable` / `proteome_empty` / `proteome_too_large` | the FASTA could not be used | check the file is a protein FASTA of reasonable size |
| `proteome_not_protein` | the records read as DNA or RNA | `cds.all.fa` where `pep.all.fa` was meant |
| `proteome_too_small` | far fewer distinct 9-mers than a proteome holds | a UniProtKB export with the **Sequence** column unticked, or a single protein. Every 9-mer the file lacks is an off-target the axis cannot see, so a clear against it is not a clear |
| `sequence_absent` | no designed sequence to measure | check the run produced designs |
| `structure_unparsed` | a loop in the generated file does not divide into rows | check the data lines for a trailing comment or an unclosed quote |
| `not_a_polypeptide` | the designed chain is not a protein or peptide, so GRAVY does not apply | expected for a nucleic or small-molecule design, which has its own triage report |
| `designs_absent` | the run holds no generated design | check the run produced designs |
| `evaluation_structure_table_only` | The evaluator recorded inputs and the screen read their table. | Read the per-design measurements in the evaluator CSV. |
| `designs_compressed` | every design in the run is one this screen cannot read: a binary `.bcif`, a `.cif.zst` on a machine without `zstandard`, or an archive that does not decompress — most often a plain CIF renamed rather than compressed | `.cif` and `.cif.gz` are always read and `.cif.zst` is read where `zstandard` is installed; otherwise decompress the designs beside the run and screen it again. An archive whose header is good and whose tail is truncated is a per-design `structure_unreadable` instead, because that one really is a damaged compressed design |
| `no_pass_cut` | a number with no threshold that applies to it | informational |
| `cpg_not_consensus` | the design holds CpG and none of it is one of the two consensus hexamers | a cut does apply on this axis — one hexamer is a hit — so this is not `no_pass_cut`. Zero hexamers is not an absence of innate-immune signal, because the other sensors are not scored here. Curate the call if you want a state |
| `cluster_singleton_not_evidence` | the target is alone in its UniRef50 cluster | curate the call into `axis_evidence.json` |
| `cluster_not_found` / `members_not_listed` / `members_truncated` | the paralog lookup could not answer | retry, or curate |
| `target_not_accession` | the target is a gene symbol and no condition spec resolved it | `paralog` and `plasma_abundance` need an accession |
| `target_accession_ambiguous` | the fixed chains of one deposit name different proteins, or two condition specs in the campaign name different accessions | name the target explicitly |
| `target_not_named` | the run names no target at all | supply `generation.json` or a job file that does |
| `target_not_reported` / `concentration_not_reported` | the atlas holds no blood concentration | nothing to do |
| `partners_not_listed` / `degree_censored` | the partner lookup could not answer | retry |
| `threshold_not_set` | a measurement with no cut named | pass the matching `--plasma-*-max` |
| `fold_not_configured` / `fold_not_reported` | no fold table, or none with a usable number | add `plasma_fold.tsv` |
| `fold_unreadable` | the fold table is present but not parseable | check the encoding and the delimiter |
| `fold_too_large` | the fold table is past 1 MiB or holds more than 256 data rows | a fold table is a few rows per target; a file this size is a different file. Same bounds the co-evolution and solubility readers keep |
| `fold_target_not_in_table` | the fold table labels its rows with an accession or a gene and holds none for this target | add a row for this target, or remove the label column so the file is read as this run's own. An unlabelled table is still read as this run's |
| `source_not_named` | the fold table names no study, or its largest swing is on a row that names none | add a `source` column. A sourced row clearing the cut does not answer for a louder unsourced row beside it, so the verdict is withheld and the unsourced number reported |
| `toxicology_not_configured` | No toxicology table was found in the output folder. | Add toxicology.tsv to the output folder. |
| `toxicology_unreadable` | The toxicology table could not be read. | Check the encoding and the delimiter. |
| `toxicology_not_reported` | The toxicology table has no usable nM reading for this check. | Add an nM column for this panel protein. |
| `solubility_not_configured` | No solubility table was found in the output folder. | Add solubility.tsv to the output folder. |
| `solubility_unreadable` | The solubility table could not be read. | Check the encoding and the delimiter. |
| `solubility_not_reported` | The solubility table has no row naming a score, a method and a study. | Give each row a score, the method that produced it, and a study. |
| `solubility_truncated` | The solubility table has more rows than this screen will read. | Keep one row per method. The limit is 32 rows. |
| `solubility_too_large` | The solubility file is larger than this screen will read. | Keep the file within 1 MiB. |
| `reading_not_decisive` | The cell bounds the reading without placing it on one side of the cut. | Record the measured concentration, or a bound that falls clear of the cut. |
| `reading_not_nm` | The cell is not a non-negative nM reading. | Write the reading in nM. |
| `coevolution_not_configured` | No co-evolution table was found in the output folder. | Add paralog_coevolution.tsv to the output folder. |
| `coevolution_unreadable` | The co-evolution table could not be read. | Check the encoding and the delimiter. |
| `coevolution_not_reported` | The co-evolution table has no usable row for this check. | Name same shape, co-evolution, and other-species toxicity. |
| `coevolution_unparsed` | A co-evolution cell could not be read as yes or no, high or low, or toxic or non-toxic. | Use yes or no, high or low, and toxic or non-toxic. |
| `coevolution_not_classified` | Co-evolution is not named high or low. | Write high or low in the co-evolution column. |
| `toxicity_not_classified` | Other-species toxicity is not named toxic or non-toxic. | Write toxic or non-toxic. |
| `same_shape_absent` | No row names the same shape in another species. | The four transfer notes apply when the same shape is present. |
| `coevolution_disagreement` | Rows with the same shape name different notes. | Keep one class in the table. |
| `coevolution_truncated` | The co-evolution table has more data rows than this screen will judge. | Keep one row per species. The limit is 256 data rows. |
| `coevolution_too_large` | The co-evolution file is larger than this screen will read. | Keep the file within 1 MiB. |
| `metrics_not_configured` | No per-design metrics table was found in the output folder. | Evaluate the run to write `inference_metrics/per_example_metrics.csv`. |
| `metrics_not_reported` | The metrics table holds no rows. | Check the run wrote a row per design. |
| `metrics_publication_pending` | A publication is unfinished. | Let the writer finish or rerun the in-place writer to recover it. |
| `metrics_aggregation_required` | Inclusion of the current job files is unverified. | Aggregate the source directory. |
| `metrics_provenance_mismatch` | The primary table differs from its recorded digest. | Restore the verified table and receipt or rebuild from the original jobs in a fresh directory. |
| `metrics_provenance_unreadable` | The receipt or a source file could not be verified. | Check both and recover from verified copies. |
| `metrics_unreadable` | The metrics table could not be read. | Check the encoding and the delimiter. |
| `metrics_too_large` | The metrics file is larger than this screen will read. | Keep the file within 16 MiB. |
| `metrics_columns_repeated` | The metrics table names a column this screen reads more than once. | Keep one copy of each column and screen again. |
| `metrics_row_too_long` | A metrics row carries more fields than its own header. | Export the table again without the stray separator. |
| `metrics_row_too_short` | A metrics row stops short of its own header. | Export the table again with every row the width of its header. |
| `metrics_row_absent` | No row of the metrics table names this design. | Check the table names this design in `example_id`. |
| `metrics_row_ambiguous` | Two metrics rows name this design and disagree about it. | Screen one job's table at a time, or drop the row that is out of date. |
| `metrics_row_shared` | The same evidence matches multiple structure files. | Export a separate row with its structure path for each design. |
| `chain_disagreement` | The metrics table names more than one chain of interest. | Screen one target at a time, or name the chain in every row. |
| `chain_shorter_than_window` | the chain is shorter than the 19-residue window | a span cannot be claimed or ruled out below 19 residues |
| `hydropathy_unknown` | the chain carries a letter with no hydropathy value | check the designed chain is a standard protein sequence |
| `transcriptome_not_configured` | no reference for the off-target seed count | add `transcriptome.fa` or `transcriptome.fa.gz` to the output folder, or set `HUMAN_TRANSCRIPTOME` |
| `transcriptome_unreadable` | the reference is not parseable | check the file is a nucleotide FASTA of reasonable size |
| `transcriptome_empty` | the reference holds no sequence | as above |
| `transcriptome_too_large` | the reference is larger than this screen will read | keep the file within 512 MiB, or 128 MiB compressed |
| `transcriptome_too_small` | the reference is too small to support a clear | use a reference of at least 1,000,000 bases |
| `transcriptome_not_nucleic` | the reference does not read as DNA or RNA | this is a protein FASTA; supply the transcript sequences |
| `sequence_not_nucleic` | the designed chain is not a DNA or RNA sequence | check the run wrote a nucleic chain for this design |
| `chain_shorter_than_seed` | the design is shorter than one 15-base seed | a seed match cannot be claimed below 15 bases |
| `design_windows_unscannable` | every seed window of the design spans an ambiguity code, so nothing was searched | resolve the degenerate positions, or accept that this design cannot be searched |
| `cpg_free_not_evidence` | no CpG at all, which is not a clear for the other innate sensors | curate the call into `axis_evidence.json` |
| `not_evaluated` | no declared pass criterion was evaluated for this run | run the refolding oracle to evaluate them |
| `criteria_not_found` | the declared pass criteria could not be read | expected at `configs/metrics/pass_criteria/all_pass_criteria.yaml` |
| `criteria_not_declared` | the pass criteria file declares none | check the file is the one this repository ships |
| `thresholds_not_resolved` | a criterion borrows its bounds in a form this reader does not resolve | its own `<name>.pass` column still stands |
| `network_not_permitted` | no lookup was asked for | pass `--lookup-targets` |
| `lookup_unavailable` | a service did not answer | retry |
| `empty_command` | a screening tool was asked to run with no command | no input causes this; report it as a defect in the screen |
| `interface_quality_failed` | the interface quality measurement did not complete for this design | check the design and the target are both in the generated file |
| `module_unavailable` | the module this check runs could not be imported | reinstall this project's environment; the module ships in-tree, so what is missing is a dependency of it |
| `synthesis_failed` | the construct synthesis screen returned no reading for this sequence | check the designed chain is a plain DNA or RNA sequence |
| `no_commec_verdict` | the biosecurity screen ran and its flag table names no recommendation for this design | re-run the screen so every record gets a row, or screen this design on its own |
| `no_numbered_chains` | no chain was IMGT-numbered, so there are no antibody regions to scan | give `--heavy`, `--light`, or both, and check ANARCII accepted them |
| `oracle_unreadable` | the developability oracle's table could not be read | check the encoding and delimiter |
| `oracle_too_large` | the oracle's table is larger than this screen will read | keep the file within 1 MiB |
| `oracle_columns_absent` | the table defines none of the columns this oracle reports, so it is not that oracle's output | supply the oracle's own CSV, with its property columns named in the header |
| `oracle_truncated` | the oracle's table holds more rows than this screen will judge | keep one row per design; the limit is 64 rows |
| `oracle_not_reported` | the oracle's table holds no row carrying a usable score | check the property columns carry numbers |
| `no_scorable_peptides` | the domain yields no 9-mer of standard residues, so no human peptide was looked up | supply a variable domain of at least nine standard residues |
| `no_paired_chains_supplied` | antibody-likeness is scored over a heavy and light pair, and none was supplied | pass `--likeness` with both `--heavy` and `--light` |
