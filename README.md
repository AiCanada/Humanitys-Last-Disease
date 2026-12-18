![PROJECT H.U.M.A.N   V0.8888. High Utility Molecular Affinity Nexus. Humanity's Last Disease.](docs/_static/program-name.png)

![Game UI with Workspace tabs and a rotating structure in the molecular viewer](assets/readme/game-ui.webp)

The [Game UI](game-ui/README.md) is the default desktop interface. The standalone
desktop client is deprecated. See the [workflow review](game-ui/WORKFLOW_REVIEW.md)
for compatibility and testing details.

**Windows full install** — Extract the complete project and double-click
[Install of Humanity's Last Disease.cmd](Install%20of%20Humanity%27s%20Last%20Disease.cmd)
in the top-level folder. Keep the launcher with the project. If Windows asks
for a restart, finish Ubuntu setup and run the file again. Open **Human** on
the desktop or Start menu to launch the Game UI.

**Linux full install** — From the top-level project folder, run
`bash "Install of Humanity's Last Disease.sh"` in a terminal. Add
`--dry-run` to preview the setup. The [Linux launcher](Install%20of%20Humanity%27s%20Last%20Disease.sh)
uses the same setup script that Windows calls under WSL.

**Existing Windows and Linux installations** — Use the same installer to check
or update the Python packages. Close the Game UI before switching environments.

| Action | Windows (`.cmd` or PowerShell) | Linux (`.sh`) |
| --- | --- | --- |
| Check the installation offline | `-Check` | `--check` |
| Preview an upgrade | `-Upgrade -WhatIf` | `--upgrade --dry-run` |
| Update packages in a separate copy | `-Upgrade` | `--upgrade` |
| Restore the previous environment | `-Rollback` | `--rollback` |

Allow space for an additional copy of your Python environment. See the
[maintenance guide](docs/installation.rst#updating-windows-and-linux-installations)
for storage and recovery details.

**macOS Game UI install** — On Apple silicon or Intel, extract the full project
and run `bash "Install of Humanity's Last Disease.command"` in Terminal from the
top-level folder. The [Mac installer](Install%20of%20Humanity%27s%20Last%20Disease.command)
adds **Human.command** to your desktop. Double-click it to open the Game UI.
For an existing install, add `--upgrade` to prepare and verify updated packages
before switching. Use `--check` for an offline check or `--rollback` to return
to the previous package environment. The Mac install includes the file viewer
and PDF tools. Intel Macs skip the optional RDKit package. Local CUDA
generation requires the Windows or Linux setup.

See [installation options and prerequisites](docs/installation.rst).

DRAFT - Experimental

Generative protein design with rich conditioning.

Goal: e/acc Simplified... Computation to Wet Lab. Help Guide Norms.

- Looking for Ideas or Feedback.
- Generation only takes 5-10 Min on laptop 4060. depending on residue size.

Prepping program for entry into Drug Discovery and Development Benchmark
https://dddbench.insilico.com/?tab=core

https://huggingface.co/datasets/AICanada/humanitys_last_disease/tree/main (datasets, weights)

https://github.com/AiCanada/Humanitys-Last-Disease (Code)

Not Medically Verified. No warranties, No liability, Use at own Risk

For aging research, click **Life Extensions/Longevity Search** on the first page. It finds experimental structures for six human proteins and opens the usual structure picker. [Longevity search guide](docs/disease-longevity-search.md)
OR
INPUT=Disease

Then Confirm selection of Disease, and select pathway to investigate.
- Disease.
- Relevant biological pathway.
- Potential therapeutic mechanism.
- Optional target protein or gene.
The system searches for relevant biological targets and presents them in a ranked selection interface. on the choose structure page

This is important because a disease can involve multiple pathways, proteins, and mechanisms.
For example, targeting a protein involved in disease progression is not necessarily equivalent to targeting a protein responsible for initiating the disease.

Total of (selected) diseased structures provided by program searching 8 databases is displayed with rankings of instances found:
UniProt,
NCBI Gene,
STRING,
IntAct,
Human Protein Atlas,
PRIDE,
PeptideAtlas,
Therapeutic Target Database,

Any Additional diseased structures found via LLM search added to list

Each structure is then ranked by LLM/Bot for Binding

**Choosing screens for a finished candidate.** The picker recommends installed methods using the candidate’s inputs, the available model assets and the expected workload. Choose individual methods or select all installed screens. The results give a reason for each skipped method. MCP clients can inspect recommendations and catalogue citations with `plan_screening`, then use `run_selected_screens` with `save_history` to keep a receipt. `read_screening_history` reopens the latest saved result for each catalogue method, including CellGemma’s control and checkpoint provenance. [Screen selection guide](docs/reference/screen-inputs.md#choose-scientific-screens-for-a-finished-candidate) · [MCP tools](reports/01-mcp-integration-layer.md#mcp-tools)

The picker lists **79 active screens**. Of the [33 retired standalone screens](src/rfproteina/disease/screen_retirement.py), 24 were retired in the latest review.

**Viewing structures.** Results open in **Ribbons** mode. Magenta ribbons show helices, blue arrows show sheet strands and thin gray tubes show coils. Use **Ribbons and atoms** or **Atoms** for a closer look. Choose **Structure role** to distinguish partners, or use **Full screen** to enlarge one view. The preview also has a **Show protein ribbons** checkbox.

**Comparing downloads.** Choose **Show all structures** to see every download together. Up to six views stay interactive. Select **Activate 3D view** on a snapshot to restore its camera and picks. **Single structure** keeps the last active view open.

**Confirming inference.** Each structure card has a **Generations per structure** field under its structure ID and chain. The fields share one count across the run. Editing any field updates all of them. Enter **0** and choose **Continue** to keep all downloads without starting inference. With a positive count, **Continue** starts the run.

Each card explains the current recommendation or why the batch skips that structure. **Generate without hotspots** stays above the viewer, beside **Show protein ribbons** when ribbons are available.

**Editing recommendations.** Click **Select recommended hotspots** to select ready sites across cards. **Clear recommended hotspots** reverses that batch and preserves manual choices. Late recommendations wait for another click. Each card also has its own site toggle when a recommendation is available. **Edit recommended locations in 3D** moves a fully matched site into that card’s draft. Click individual atoms to add or remove them, or use **Clear picked atoms** and **Undo**. Check **Use picked atoms for this structure** to apply your draft.

**Manual hotspot drafts.** Use **Add/set hotspot** to add the inspected atom or region to your draft. The browser saves manual picks locally and restores them for review when you reopen the same structure on the same site. A restored draft opens with **Use picked atoms for this structure** unchecked.

Inspect a residue to see whether its assignment came from the file or a P-SEA estimate. Missing coordinates break the ribbon. Regions without a usable assignment remain visible as atoms.

OUTPUT=Target Binder, identifying promising candidates for experimental validation and potentially therapeutic development.

An MCP server (Model Context Protocol server) is a lightweight program that acts as a universal bridge, allowing AI assistants and agents (like Claude, Cursor, or custom LLMs) to securely connect to external tools, data sources, and workflows.

For better results across all frontier models mount Via Terminal: XAI, Claude, or OpenAI to download directory running program for additional support or guidance.

Mirror/Control Access to Program from android or I Phone phone

Program Architecture:
- A. AI Interface
- OpenAI
- Claude
- xAI
- Other compatible models
- B. MCP Integration Layer
- Database retrieval.
- Protein structure retrieval.
- Sequence processing.
- Program option and structure-selection discovery.
- Generative design execution.
- Screening pipeline execution.
- Results retrieval.
- Bounded output-artifact listing and reading.
- C. Computational Backend
- Modified RFD4.
- GPU processing.
- Structural prediction.
- Docking.
- Binding assessment.
- Candidate ranking.

- RFD4 as base details below: (modified version out by year end)


## System requirements

- Linux x86_64, Python 3.12, and an NVIDIA 4060 GPU with a CUDA 13-compatible driver (CUDA 12 and CPU-only containers are also available).
- Tested GPUs: see the [supported hardware table](https://rfd4-proteina.org/latest/installation.html#supported-hardware). Check yours with `nvidia-smi`.



## Key Fetures
- **Many design tasks from one model:** monomers, protein and DNA binders, antibodies and nanobodies, enzymes and motif scaffolding, small-molecule pockets.
- **Rich conditioning:** annotated CIF inputs or text-based YAML specifications (the quickest way to start) for fixed motifs, hotspots, burial, hydrogen bonds, and more.
- **Binders and motif scaffolding:** condition on an annotated CIF or a YAML design spec; see [Running the model](https://rfd4-proteina.org/latest/how-to/run-the-model.html).
- **Reward-guided search:** select a search `inference_experiment` config to branch and prune candidates against an oracle; see [Reward-guided search](https://rfd4-proteina.org/latest/how-to/search.html).
- **Partial diffusion:** re-noise and refine an existing design; see [Partial diffusion](https://rfd4-proteina.org/latest/how-to/partial-diffusion.html).
- **Scoring and refolding:** run `rfd4-evaluate` on generated structures; see [Scoring and refolding](https://rfd4-proteina.org/latest/how-to/evaluate-with-metrics.html).
- **Inference backends:** `native` (default, compiled or eager) or `bioir` via `inference_backend=`; see [Inference backends](https://rfd4-proteina.org/latest/how-to/advanced/backends.html).

## Tutorials

- [Python API tutorial](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/docs/examples/python_api_tutorial.ipynb): build and validate conditioned structure inputs.
- [Enzyme design tutorial](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/docs/examples/enzyme_design_tutorial.ipynb): motif scaffolding and catalytic-site metrics, end to end.
- [PPI specificity tutorial](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/docs/examples/ppi_specificity_tutorial.ipynb): protein-binder design and specificity checks.
- [Antibody campaign examples](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/examples/antibody_design/README.md): cropped PMVK/MZB1 VHH inputs, hotspot sampling, high-early recycling, and partial refinement.
- [Agent skills](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/skills/README.md): task-specific guides for setup, generation, search, and evaluation.

## Screening tools: licences and citations

Post-generation screens run third-party software, read externally produced results, or look up
measurements in reference datasets. When reporting a screen, credit the method that produced
the result and identify the release of any model or data used. The citations include
retired screens so earlier reports can still be attributed to the correct method.

Find a method under [catalogue screens](#catalogue-screening-methods),
[protein structures and antibodies](#protein-structures-and-antibody-screens),
[refolding](#refolding-and-conformational-dynamics), [small molecules and assays](#small-molecule-and-assay-screens),
or [reference data](#reference-data). Each entry identifies the asset its terms cover.
The [screening guide](docs/screening-implementation-handoff.md) records methods and thresholds,
the [installation guide](docs/installation.rst) lists setup routes, and
[`configs/metrics/`](configs/metrics/) contains machine-readable records for individual screens.

### Tools installed and exercised

| Tool | Version | Licence | Role in the screens |
| --- | --- | --- | --- |
| [ANARCII](https://github.com/oxpig/ANARCII) | 2.0.8 | BSD-3-Clause | Shared IMGT numbering for antibody tools. The standalone screen is retired. |
| [DeepSP](https://github.com/Lailabcode/DeepSP) | published weights | MIT | Retired standalone screen with 30 sequence-derived spatial aggregation and charge descriptors |
| [DeepViscosity](https://github.com/Lailabcode/DeepViscosity) | 102-model ensemble | MIT | Retired standalone screen for viscosity class at 150 mg/mL (≤ 20 cP or > 20 cP) |
| [CrossAbSense](https://huggingface.co/SimonCrouzet/CrossAbSense) | v0.9 | Apache-2.0 for CrossAbSense code and heads | HIC, polyreactivity, AC-SINS, Tm2 and titer oracles. The external encoders and GDPa1 training data have separate terms below. |
| [CellGemma E4B (Google DeepMind)](https://huggingface.co/google/cellgemma-e4b) | checkpoint `6212145` | [Apache-2.0](https://gemma.ai/resources/apache-2/) (model weights) | Predicts which genes respond more or less than the selected dataset's average response to a perturbation |
| [promb](https://github.com/MSDLLCPapers/promb) | 1.0.2 | MIT | the OASis 9-mer peptide set behind the humanness score |
| [AbLang-2](https://github.com/oxpig/AbLang2) | 0.2.1 | BSD-3-Clause | Retired antibody pseudo-log-likelihood screen. |
| [MHCflurry](https://github.com/openvax/mhcflurry) | 2.3.30 | Apache-2.0 | MHC class I presentation; own venv at `DATA_PATH/mhcflurry` |
| [DockQ](https://github.com/bjornwallner/DockQ) | 2.1.3 | MIT | interface quality against a reference; own venv at `DATA_PATH/dockq` |
| [ProLIF](https://github.com/chemosim-lab/ProLIF) | 2.1.0 | Apache-2.0 | Typed protein–ligand interaction fingerprints. The standalone review is retired. |
| [RDKit](https://pypi.org/project/rdkit/) | 2025.9.6 | BSD-3-Clause | cheminformatics throughout the ligand screens |
| [PoseBusters](https://github.com/maabuu/posebusters) | 0.6.5 | MIT | pose validity checks |
| [ADMET-AI](https://github.com/swansonk14/admet_ai) | 2.0.1 | MIT | seven of the ten ligand-safety panel axes |
| [Chemprop](https://pypi.org/project/chemprop/) | 2.3.1 | MIT | the D-MPNN inside ADMET-AI, and the scaffold-balanced splitter |
| [ThermoMPNN](https://github.com/Kuhlman-Lab/ThermoMPNN) | commit `370f76e` | MIT | ΔΔG for point mutations |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) | commit `6b89b5c` | MIT | alignment-based proteome off-target search |
| [Commec](https://github.com/ibbis-bio/common-mechanism) | 2.1.0 | MIT | biosecurity screening; own venv at `DATA_PATH/commec` |
| [biotite](https://pypi.org/project/biotite/) | 1.6.0 | BSD-3-Clause | structure parsing in the interface and pose screens |

The `deepsp`, `deepviscosity` and `ligand-regressor` extras add `h5py` 3.16.0, `joblib`
1.6.0 and `scikit-learn` 1.9.1, all BSD-3-Clause.

**PoseBusters is a worked example of why the repository file governs.** Its PyPI classifier
is `License :: OSI Approved :: BSD License`, but the `LICENSE` shipped inside the installed
0.6.5 wheel is the MIT licence, "Copyright (c) 2025 Martin Buttenschoen". MIT is recorded
above because that is the file that travels with the code.

**One copyleft dependency arrives indirectly.** ProLIF is Apache-2.0, but it requires
MDAnalysis, which is **LGPL-3.0-or-later** (`MDAnalysis` 2.11.0, from its own classifier),
so installing the `prolif` extra puts an LGPL library in the environment. The separate
geometric fingerprint screen works without ProLIF.

MMseqs2 changed its core software licence from GPL-3.0 to MIT on 10 November 2024.
The revision used here carries MIT. For earlier runs, check the licence at the revision
that produced the results. [Pinned licence](https://github.com/soedinglab/MMseqs2/blob/6b89b5ca0e0135b6a41fce80add4d17c3f586fb7/LICENSE.md) · [Relicensing commit](https://github.com/soedinglab/MMseqs2/commit/fc28a05e528ec5f745296dbc1ffb28d51784c3fa)

### Catalogue screening methods

CellGemma's checkpoint is listed above. For a screen that reads an external result, use the
software version recorded by the person who produced the file.

| Method | What the screen uses | Licence or data terms | Citation |
| --- | --- | --- | --- |
| ChEMBL Structure Pipeline | Structure checker | [MIT for the software](https://github.com/chembl/ChEMBL_Structure_Pipeline) | [Bento et al., 2020](https://doi.org/10.1186/s13321-020-00456-1) |
| copairs | Replicate-profile retrieval | [BSD-3-Clause](https://github.com/cytomining/copairs) | [Kalinin et al., 2025](https://doi.org/10.1038/s41467-025-60306-2) |
| Thunor Core | Cell proliferation analysis | [GPL-3.0](https://github.com/alubbock/thunor) | [Lubbock et al., 2021](https://doi.org/10.1093/nar/gkab424) |
| EPA pybmds | Benchmark-dose fit | [MIT](https://github.com/USEPA/BMDS) | Report the pybmds and bmdscore versions and the execution date. [EPA citation instructions](https://www.epa.gov/bmds/citing-bmds-results) |
| DSSP 4 | Secondary structure assignment by `mkdssp` | [BSD-2-Clause](https://github.com/PDB-REDO/dssp) | [Kabsch & Sander, 1983](https://doi.org/10.1002/bip.360221211) and [Hekkelman et al., 2025](https://doi.org/10.1002/pro.70208) |
| US-align | Structural alignment against a reference | [Upstream permission and notice terms](https://github.com/pylelab/USalign/blob/master/LICENSE) | [Zhang et al., 2022](https://doi.org/10.1038/s41592-022-01585-1). Upstream lists additional references for other modes. |
| tcplfit2 | Supplied concentration-response fit | [MIT with the package's LICENSE file](https://cran.r-project.org/web/packages/tcplfit2/index.html) | [tcplfit2 software release](https://doi.org/10.32614/CRAN.package.tcplfit2) |
| PKNCA | Supplied pharmacokinetic analysis | [AGPL-3 for the R package](https://cran.r-project.org/web/packages/PKNCA/index.html) | [Denney, Duvvuri & Buckeridge, 2015](https://cran.r-project.org/web/packages/PKNCA/citation.html) |
| msbuddy | Supplied molecular-formula rankings | [Apache-2.0 for the software](https://github.com/Philipbear/msbuddy). Identify any separately supplied spectral references. | [Xing et al., 2023](https://doi.org/10.1038/s41592-023-01850-x) |
| Biogen ADME solubility | Supplied `ADME_public_set_3521.csv` study measurements | The [original distribution](https://github.com/molecularinformatics/Computational-ADME) carries an MIT repository licence. Identify the data release used. | [Fang et al., 2023](https://doi.org/10.1021/acs.jcim.3c00160) |
| Tox21 measured assay interference | Deposited counterscreen results | Attribute Tox21/NCATS and each PubChem BioAssay ID used. [PubChem depositor terms](https://pubchem.ncbi.nlm.nih.gov/docs/downloads) | [Borrel et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32132587/) |

### Protein structures and antibody screens

| Tool or input | Licence and scope | Cite when reporting results |
| --- | --- | --- |
| Biotite, P-SEA and lDDT | Biotite's BSD-3-Clause code supplies the P-SEA secondary-structure assignment and all-atom lDDT implementations used here. [Biotite licence](https://github.com/biotite-dev/biotite/blob/main/LICENSE.rst) | Biotite requests both [Kunzmann and Hamacher (2018)](https://doi.org/10.1186/s12859-018-2367-z) and [Kunzmann et al. (2023)](https://doi.org/10.1186/s12859-023-05345-6). For a reported score, also cite its method, [P-SEA, Labesse et al. (1997)](https://doi.org/10.1093/bioinformatics/13.3.291) or [lDDT, Mariani et al. (2013)](https://doi.org/10.1093/bioinformatics/btt473). |
| GearNet CATH classifier | This adapter implements the architecture used by NVIDIA Proteina and loads its Cα-only classifier checkpoint. NVIDIA's Proteina release covers its code, weights and auxiliary files under a noncommercial research/evaluation licence with redistribution conditions. [Proteina release](https://github.com/NVIDIA-BioNeMo/proteina#license) · [NVIDIA licence](https://github.com/NVIDIA-BioNeMo/proteina/blob/main/LICENSE) | [Zhang et al., *Protein Representation Learning by Geometric Structure Pretraining*, ICLR 2023](https://arxiv.org/abs/2203.06125). Identify the [Proteina checkpoint source](https://github.com/NVIDIA-BioNeMo/proteina) and [CATH release](https://doi.org/10.1093/nar/gkae1087). |
| Aggrescan3D standalone (retired) | The authors release the standalone A3D package under MIT. This entry covers the static, structure-based score. [Authors' software and licence statement](https://doi.org/10.1093/bioinformatics/btz143) | [Kuriata et al., *Aggrescan3D standalone package for structure-based prediction of protein aggregation properties* (2019)](https://doi.org/10.1093/bioinformatics/btz143). |
| MolProbity with CCTBX 2025.11 | CCTBX's licence permits redistribution subject to its conditions and contains a separate paragraph for contributed enhancements. Richardson Lab's Top8000 reference distributions carry CC BY 4.0. The installed chemistry archive also includes component and monomer dictionaries with their own notices. [Versioned CCTBX licence](https://github.com/cctbx/cctbx_project/blob/v2025.11/LICENSE.txt) · [Reference data and attribution](https://github.com/rlabduke/reference_data) | [Williams et al. (2018)](https://doi.org/10.1002/pro.3330) for the validation and Ramachandran reference, [Hintze et al. (2016)](https://doi.org/10.1002/prot.25039) for the rotamer reference. For all-atom contact and hydrogen-placement results, cite the [Probe](https://doi.org/10.1006/jmbi.1998.2400) and [Reduce](https://doi.org/10.1006/jmbi.1998.2401) methods identified by the data authors. |
| P2Rank 2.5.1 (retired standalone screen) | P2Rank software is MIT. [Versioned licence](https://github.com/rdk/p2rank/blob/2.5.1/LICENSE.txt) | [Krivák and Hoksza, P2Rank (2018)](https://doi.org/10.1186/s13321-018-0285-8). |
| PROPKA 3.5.1 (retired standalone screen) | The pinned PROPKA Python package declares LGPL v2.1. [Package metadata](https://pypi.org/project/propka/3.5.1/) | [Olsson et al., protein pKa method (2011)](https://doi.org/10.1021/ct100578z) and [Søndergaard et al., ligands and coupling (2011)](https://doi.org/10.1021/ct200133y). |
| PRODIGY protein–protein affinity (retired) | Apache-2.0 applies to the PRODIGY software. [Upstream licence and citation guidance](https://github.com/haddocking/prodigy) | [Vangone and Bonvin, contact-based predictor (2015)](https://doi.org/10.7554/eLife.07454), [Xue et al., PRODIGY software (2016)](https://doi.org/10.1093/bioinformatics/btw514) and [Kastritis et al., non-interacting surface properties (2014)](https://doi.org/10.1016/j.jmb.2014.04.017). |
| DELPHI paired-antibody screen | MIT applies to the IPI software and the v4 release containing the PSR checkpoint used here. The release describes the IPI PSR training data as proprietary. [Software](https://github.com/proteininnovation/delphi) · [v4 checkpoint terms](https://zenodo.org/records/21823887) | [DELPHI platform preprint (2026)](https://doi.org/10.64898/2026.09.16.750421) and [IPI DELPHI v4 model release](https://doi.org/10.5281/zenodo.21823887). |
| CrossAbSense v0.9 and its encoders | CrossAbSense's own heads and code are Apache-2.0. Biohub releases the ESM-C 300M and 6B encoder weights under MIT. For the ProtT5 XL UniRef50 encoder used by the AC-SINS and Tm2 heads, the ProtTrans authors assign AFL-3.0 to the pretrained models and MIT to the software. [CrossAbSense model card](https://huggingface.co/SimonCrouzet/CrossAbSense) · [Biohub ESM-C terms](https://biohub.ai/esm/protein/get-started) · [ProtTrans model and code terms](https://github.com/agemagician/ProtTrans#-license) | [Crouzet, CrossAbSense (2026)](https://openreview.net/forum?id=UPUoa6mcdZ) and the encoders used for the reported output. Cite [EvolutionaryScale Team, ESM software (2024)](https://doi.org/10.5281/zenodo.14219303) and, where used, [Elnaggar et al., ProtTrans](https://doi.org/10.1109/TPAMI.2021.3095381). |
| ImmuneBuilder ABodyBuilder2 and ANARCI | The original ABodyBuilder2 weights are published under CC BY 4.0. The ImmuneBuilder software and the older Oxford ANARCI numbering package used by this oracle each have a BSD-3-Clause licence. [Weights](https://zenodo.org/records/7258553) · [ImmuneBuilder licence](https://github.com/oxpig/ImmuneBuilder/blob/main/LICENSE) · [ANARCI repository](https://github.com/oxpig/ANARCI) | [Abanades et al., ImmuneBuilder (2023)](https://doi.org/10.1038/s42003-023-04927-7) and [Dunbar and Deane, ANARCI (2016)](https://doi.org/10.1093/bioinformatics/btv552). |
| ImmuScope study reference | This screen reports published cohort-level benchmark figures. The article is CC BY 4.0, subject to any exceptions in individual credit lines. [Article and reuse terms](https://doi.org/10.1038/s42256-025-01073-z) | [Shen et al., ImmuScope (2025)](https://doi.org/10.1038/s42256-025-01073-z). Identify the figure and benchmark cohort for the reported value. |

### Refolding and conformational dynamics

H.U.M.A.N selects ESMFold2, Boltz-2 with MSA and OpenDDE by default for compatible finished protein
and peptide binder complexes. The picker checks the local runtime and alignment inputs for each screen.
[Post-generation binder screens](docs/how-to/refolding.md#human-post-generation-binder-screens)

| Model | Licence and scope | Cite when reporting results |
| --- | --- | --- |
| AlphaFold 2 | Apache-2.0 for the code and CC BY 4.0 for the model parameters. [DeepMind release and attribution](https://github.com/google-deepmind/alphafold#licence-and-disclaimer) | [Jumper et al., AlphaFold (2021)](https://doi.org/10.1038/s41586-021-03819-2). Include [Evans et al., AlphaFold-Multimer](https://doi.org/10.1101/2021.10.04.463034) for multimer predictions. |
| AlphaFold 3 | DeepMind changed the source licence to Apache-2.0 in v3.0.3. Its separate model-parameter terms limit use of the Google parameters and resulting outputs to specified noncommercial uses. The hosted AlphaFold Server has its own terms. [Source release v3.0.3](https://github.com/google-deepmind/alphafold3/releases/tag/v3.0.3) · [Parameter terms](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md) · [Output terms](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md) · [Server terms](https://www.gstatic.com/alphafoldserver/app/app/routes/terms_text/AlphaFold-Server-Additional-Terms-of-Service.pdf) | [Abramson et al., AlphaFold 3 (2024)](https://doi.org/10.1038/s41586-024-07487-w). Identify the local parameter release or the server that supplied the prediction. |
| OpenFold3 | The ported OpenFold3 parameters distributed for this project's oracle are Apache-2.0. The accompanying container has separately licensed components. Record the checkpoint and conversion provenance for the run. [Distributor's model card](https://huggingface.co/nvidia/RFD4-Proteina) · [OpenFold3 upstream](https://github.com/aqlaboratory/openfold-3) | For OpenFold3-preview, the authors request [The OpenFold3 Team, OpenFold3-preview](https://doi.org/10.5281/zenodo.19001000) and the [AlphaFold 3 paper](https://doi.org/10.1038/s41586-024-07487-w). |
| Boltz-2 | The authors release the code and weights under MIT. [Boltz upstream](https://github.com/jwohlwend/boltz) | [Passaro et al., Boltz-2 (2025)](https://doi.org/10.1101/2025.06.14.659707). |
| Chai-1 | The authors release the code and weights under Apache-2.0. [Chai-1 terms and citation](https://github.com/chaidiscovery/chai-lab) | [Chai Discovery, Chai-1 (2024)](https://doi.org/10.1101/2024.10.10.615955). |
| ConfRover / RBase | The vendored RBase manifest lists Apache-2.0 for project code and weights and identifies each checkpoint's source. ByteDance's ConfRover release also assigns Apache-2.0 to its code and weights. The RBase NOTICE identifies the included third-party code and modifications. Separately supplied folding parameters retain their own terms. [RBase manifest](screening%20subpackage/confrover/manifest.toml) · [RBase notices](screening%20subpackage/confrover/NOTICE) · [ConfRover upstream](https://github.com/ByteDance-Seed/ConfRover) | [Shen et al., *Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression*, NeurIPS 2025](https://proceedings.neurips.cc/paper_files/paper/2025/hash/9e1b570c9f8df9ea884b3307e86a7810-Abstract-Conference.html), with the RBase and checkpoint versions used. |

### Small-molecule and assay screens

| Tool or model | Asset and licence | Citation to use when reporting the screen |
| --- | --- | --- |
| AutoDock Vina | The retired fixed-pose screen used Vina 1.2.7. [Apache-2.0](https://github.com/forlilab/AutoDock-Vina/blob/develop/LICENSE). | Vina requests both the original method, [Trott and Olson (2010)](https://doi.org/10.1002/jcc.21334), and the 1.2 release paper, [Eberhardt et al. (2021)](https://doi.org/10.1021/acs.jcim.1c00203). |
| sPyRMSD | Symmetry-corrected pose comparison. [MIT](https://github.com/RMeli/spyrmsd). | [Meli and Biggin (2020)](https://doi.org/10.1186/s13321-020-00455-2). |
| ESP-Sim | Shape and electrostatic similarity from the ESP-Sim scorer. [MIT](https://github.com/hesther/espsim). | [Bolcato, Heid and Boström (2022)](https://doi.org/10.1021/acs.jcim.1c01535). |
| Dimorphite-DL | Ligand ionization-state enumeration. [Apache-2.0](https://github.com/durrantlab/dimorphite_dl#license). | [Ropp et al. (2019)](https://doi.org/10.1186/s13321-019-0336-9). |
| CREST and GFN2-xTB | CREST 3.0.2 conformer sampling uses the GFN2-xTB energy model. [CREST](https://github.com/crest-lab/crest#license) and [xTB](https://github.com/grimme-lab/xtb#license) declare LGPL-3.0-or-later. | [Pracht et al. (2024), CREST](https://doi.org/10.1063/5.0197592), and [Bannwarth, Ehlert and Grimme (2019), GFN2-xTB](https://doi.org/10.1021/acs.jctc.8b01176). |
| QupKake | The screen uses three released checkpoints and xTB 6.4.1. The [QupKake repository](https://github.com/Shualdon/QupKake) declares BSD-3-Clause for its software. The [xTB program](https://github.com/grimme-lab/xtb#license) has its own LGPL terms. A separate checkpoint-specific licence was not identified. | [Abarbanel and Hutchison (2024)](https://doi.org/10.1021/acs.jctc.4c00328). |
| Jazzy | Molecular hydration and hydrogen-bond descriptors. [Apache-2.0](https://github.com/AstraZeneca/jazzy). | [Ghiandoni and Caldeweyher (2023)](https://doi.org/10.1038/s41598-023-30089-x). |
| fastsolv | The [software](https://github.com/JacksonBurns/fastsolv) and the [four published solubility checkpoints](https://zenodo.org/records/13943074) each declare MIT. | [Attia et al. (2025)](https://doi.org/10.1038/s41467-025-62717-7) and the [checkpoint release](https://doi.org/10.5281/zenodo.13943074). |
| SCScore | The synthetic-complexity screen reads the released Boolean-fingerprint model from the [MIT repository](https://github.com/connorcoley/scscore). The training reactions came from Reaxys. | [Coley et al. (2018)](https://doi.org/10.1021/acs.jcim.7b00622). |
| SyGMa | The installer obtains two metabolite rule tables from the [GPL-3.0 SyGMa distribution](https://github.com/3D-e-Chem/sygma). | [Ridder and Wagener (2008)](https://doi.org/10.1002/cmdc.200700312). |
| CYPstrate | The CYP substrate screen uses the authors' version 0.0.25 container. The [source repository](https://github.com/molinfo-vienna/cypstrate) declares BSD-3-Clause. Dependencies in the image retain their own terms. | [Holmer et al. (2021)](https://doi.org/10.3390/molecules26154678). |
| ToxScan | One screen reads an export from the authors' platform. Another uses a locally fitted Ames model trained on study partitions. The [upstream software](https://github.com/FanmengWang/ToxScan) declares GPL-3.0. A separate redistribution grant for the hosted prediction exports was not identified. | [Wu et al. (2025)](https://doi.org/10.1021/acs.est.5c04614). Identify which of the two methods produced the result. |
| Badapple 2.0 | The screen reads scaffold statistics from the authors' downloadable database. The [Badapple2 repository](https://github.com/unmtransinfo/Badapple2) declares BSD-3-Clause for code. A separate licence for redistribution of the database dump was not identified. | [Ringer et al. (2025)](https://doi.org/10.1021/acs.jcim.5c02297). |
| EPA httk | The high-throughput toxicokinetics R package declares [MIT](https://cran.r-project.org/web/packages/httk/index.html). Its reference data identify their own sources. | [Pearce et al. (2017)](https://doi.org/10.18637/jss.v079.i04). |
| PK-Sim | The retired organ-exposure screen used the Open Systems Pharmacology executable. [GPL v2](https://github.com/Open-Systems-Pharmacology/PK-Sim#license). | [PK-Sim 12.3.173](https://github.com/Open-Systems-Pharmacology/PK-Sim/releases/tag/v12.3.173) and [Lippert et al. (2019), Open Systems Pharmacology](https://doi.org/10.1002/psp4.12473). |
| Canagliflozin reference model and libRoadRunner | Upstream assigns [CC BY-SA 4.0 to the SBML models and documentation and MIT to source code](https://github.com/matthiaskoenig/canagliflozin-model#license). The retired control used model 0.8.0 with the [Apache-2.0 libRoadRunner solver](https://github.com/sys-bio/roadrunner). | [Tereshchuk, Elias and König (2026), model preprint](https://doi.org/10.20944/preprints202601.2095.v1), [model archive](https://doi.org/10.5281/zenodo.13759839) and [Somogyi et al. (2015), libRoadRunner](https://doi.org/10.1093/bioinformatics/btv363). |
| CellProfiler | The retired image-measurement screen used CellProfiler 4.2.8. [BSD-3-Clause](https://github.com/CellProfiler/CellProfiler/blob/v4.2.8/LICENSE). | [Stirling et al. (2021), CellProfiler 4](https://doi.org/10.1186/s12859-021-04344-9). |
| OpenFE | The reader consumes saved relative binding free-energy results from the [MIT-licensed OpenFE software](https://github.com/OpenFreeEnergy/openfe#license). | Cite the OpenFE release that produced the result, for example [Alibay et al. (2026), OpenFE 1.12.0](https://doi.org/10.5281/zenodo.21047548). |
| alchemlyb | The thermodynamic-integration screen runs [alchemlyb, BSD-3-Clause](https://github.com/alchemistry/alchemlyb). | [Wu et al. (2024)](https://doi.org/10.21105/joss.06934). |
| pmx and PyMBAR | The retired reader verified saved pmx work using PyMBAR. Upstream [pmx](https://github.com/deGrootLab/pmx) declares LGPL-3.0 and [PyMBAR](https://github.com/choderalab/pymbar) declares MIT. | [Gapsys et al. (2015), pmx](https://doi.org/10.1002/jcc.23804), and [Shirts and Chodera (2008), PyMBAR](https://doi.org/10.1063/1.2978177). |

### Reference data

These entries cover measurements used in screening and database lookups used during target
research. In a report, cite the sources that supplied evidence for that run.

| Dataset | Licence | Used for |
| --- | --- | --- |
| [IEDB](https://www.iedb.org/) class II DR panel export | CC BY 4.0 | training the class II binding predictor fitted in this repository |
| [TEPITOPE matrices](https://github.com/BenPorebski/tepitope) | The Unlicense | class II DR pocket-profile scoring |
| [OpenADMET / Octant CYP release](https://huggingface.co/datasets/openadmet/Octant_CYP_inhibition_reactivity_blog_release) | The [dataset card](https://huggingface.co/datasets/openadmet/Octant_CYP_inhibition_reactivity_blog_release/raw/main/README.md) declares CC BY 4.0 in its metadata and Apache 2.0 in its footer. The applicable data licence is unresolved. | Measured CYP readings. The authors request a link to the dataset and citation of [Building the OpenADMET Data Engine](https://openadmet.org/Octant_CYP_blog_post/). |
| OASis v1 ([Zenodo 5164685](https://doi.org/10.5281/zenodo.5164685)) | CC BY 4.0 | the human 9-mer peptide set, reached through `promb`'s packaged subset |
| UniProt human proteome `UP000005640_9606` | CC BY 4.0 | Off-target search reference. Cite the release and the [UniProt resource paper](https://doi.org/10.1093/nar/gkae1010). |
| UniProt sequences `P02768`, `P01857`, `P0CG47` | CC BY 4.0 | serum albumin, the IgG1 constant region and ubiquitin-B: the tolerated-protein baseline the MHC class I and class II axes measure a design's peptide density against |
| Commec biorisk and benign databases | MIT | biosecurity screening |
| [BindingDB](https://bindingdb.org/rwd/bind/info.jsp) | CC BY 4.0 for BindingDB staff curation and CC BY-SA 3.0 for ChEMBL imports | Retain each measurement's source and cite [Liu et al.](https://doi.org/10.1093/nar/gkae1075) for the database. |
| ChEMBL-derived panel readings | CC BY-SA 3.0 | measured ligand-panel activities |
| Human Protein Atlas | [Current HPA terms](https://www.proteinatlas.org/about/licence) specify CC BY 4.0 for copyrightable database content, with third-party exceptions. [Release 22](https://v22.proteinatlas.org/about/licence) used CC BY-SA 3.0. | For the disease blood differential-expression table, cite [Álvez et al., 2025](https://doi.org/10.1126/science.adx2678). Record the release, table URL and access date to identify the applicable terms. |
| IUPHAR/BPS Guide to Pharmacology | [ODbL 1.0 for the database and CC BY-SA 4.0 for its contents](https://www.guidetopharmacology.org/webServices.jsp) | Pharmacology lookups. Cite [the database paper](https://doi.org/10.1093/nar/gkaf1067) and retain the source record. |
| DepMap 24Q4 and GTEx v8 | [DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1) is CC BY 4.0. GTEx public expression data carry [GTEx acknowledgement and access-date instructions](https://gtexportal.org/home/license). | For CellGemma runs using these reference controls, credit the actual source. Cite the DepMap release or [GTEx v8 study](https://doi.org/10.1126/science.aaz1776), as applicable. |
| Ginkgo GDPa1 | Ginkgo identifies CC BY 4.0 and specifies a condition on commercial sale, transfer or licensing of the dataset or its contents. [Publisher's wording](https://huggingface.co/datasets/ginkgo-datapoints/GDPa1/blob/main/LICENSE.md) | CrossAbSense training data. Cite the [GDPa1 release](https://huggingface.co/datasets/ginkgo-datapoints/GDPa1). |
| OpenAntigens (retired standalone lookup) | Apache-2.0 for software, CC BY 4.0 for generated annotations, original terms for imported fields. [OpenAntigens terms](https://openantigens.org/terms.html) | Cite the release queried and [Teixeira et al.](https://doi.org/10.1093/nar/gkag1051). |
| CATH S95 v4.4 | [CC BY 4.0](https://www.cathdb.info/support/faq) | Record the release for each domain assignment and cite the [CATH v4.4 paper](https://doi.org/10.1093/nar/gkae1087). For a Foldseek assignment, also cite the [Foldseek method](https://doi.org/10.1038/s41587-023-01773-0). |
| Open Targets Platform | [CC0 for platform data](https://platform-docs.opentargets.org/licence) | Target–disease associations. Cite the release queried and the [platform paper](https://doi.org/10.1093/nar/gkag1232). |
| AqSolDB and BigSolDB | [AqSolDB release](https://doi.org/10.7910/DVN/OVHAW8), CC0. [BigSolDB release](https://zenodo.org/records/6984601), CC BY 4.0. | Credit the collection used for solubility measurements or model training. AqSolDB requests both its dataset citation and the [study](https://doi.org/10.1038/s41597-019-0151-1). |
| STRING physical network (retired standalone lookup) | [CC BY 4.0 for STRING data](https://en.string-db.org/cgi/access?footer_active_subpage=licensing) | Record the network type and release for a reported interaction. Cite [Szklarczyk et al., 2025](https://academic.oup.com/nar/article/53/D1/D730/7903368). |
| UniRef50 | [CC BY 4.0 for UniProt data](https://www.uniprot.org/help/license) | For cluster membership, record the release and cluster identifier. Cite [Suzek et al., 2015](https://doi.org/10.1093/bioinformatics/btu739). |
| Ensembl Compara | Ensembl permits unrestricted use of data it generates. Imported records may carry additional conditions. [Ensembl terms](https://www.ensembl.org/info/about/legal/disclaimer.html) | Cite the Ensembl release and [Herrero et al., 2016](https://doi.org/10.1093/database/bav096) for a reported paralogue. |
| wwPDB Chemical Component Dictionary | [CC0 1.0 for PDB archive data](https://www.wwpdb.org/about/usage-policies) | Bond-geometry reference. Record the component ID and dictionary release and cite [Westbrook et al., 2015](https://doi.org/10.1093/bioinformatics/btu789). |
| PeptideAtlas | [CC BY-NC 4.0 for PeptideAtlas data products](https://peptideatlas.org/funding.php) | The lookup reads a protein-level source annotation through the EBI Proteins API. When using an Atlas build directly, cite the build and the publication PeptideAtlas identifies for it. [PeptideAtlas](https://peptideatlas.org/) |
| NCBI Gene | U.S. government-produced material is public domain in the United States. Contributed material may carry separate rights. [NCBI policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) | The lookup reads the Gene ID and summary. Cite the gene record and [Brown et al., 2015](https://doi.org/10.1093/nar/gku1055). |
| IntAct | [CC BY 4.0 for IMEx interaction data](https://www.imexconsortium.org/about/) | The lookup reports an interaction count. Identify the query and access date and cite [del Toro et al., 2022](https://doi.org/10.1093/nar/gkab1006). |
| PRIDE | Terms depend on the deposit. PRIDE identifies CC0 for newer submissions and EMBL-EBI terms for older ones. [PRIDE licensing guidance](https://github.com/orgs/PRIDE-Archive/discussions/16) | The lookup returns project titles. For a study you use, credit its accession and publication alongside [Perez-Riverol et al., 2025](https://doi.org/10.1093/nar/gkae1011). |
| Therapeutic Target Database (TTD) | The authors provide public access. The [download page](https://ttd.idrblab.cn/full-data-download) gives no general licence for redistributing database files. | The lookup reports a matching target name and gene symbol. Cite the release and [Zhang et al., TTD 2026](https://doi.org/10.1093/nar/gkaf1154). |

IEDB declares CC BY 4.0 as `dcterms:license` in the JSON-LD metadata of its export page
rather than in prose. That is the source relied on, read 2026-11-17, and the quote is kept
on disk beside the downloaded table. BindingDB and ChEMBL rows carry their licence with
them, so a record built from either names its per-row reference rather than leaning on
this note.

### Optional providers

| Tool | Licence | Use in the project |
| --- | --- | --- |
| [Foldseek](https://github.com/steineggerlab/foldseek) | GPL-3.0 | the structural novelty screen is written against it, but the binary and its databases (1.5 GB for Swiss-Prot up to 114 GB for AlphaFold/UniProt50) are operator-fetched |
| [BioPhi](https://github.com/Merck/BioPhi) | MIT | conda-only and a 21.5 GB database; the OASis score is reached through `promb` instead |
| [BayeshERG](https://github.com/GIST-CSBL/BayeshERG#license) | MIT for code. For weights and certain results the authors name CC BY-NC 4.0 and link to a [CC BY-NC-SA 4.0 file](https://github.com/GIST-CSBL/BayeshERG/blob/main/CC-BY-NC-SA-4.0). Both restrict commercial use. Whether ShareAlike also applies is unresolved. | Optional hERG blocker prediction. Cite [Kim et al., 2022](https://doi.org/10.1093/bib/bbac211). |


### Cite these when a screen is reported

Cite the tools whose screens you report. For reference lookups and externally fitted results,
include the dataset release or producing software version alongside the method citation.

- **DeepSP** — Kalejaye LA, Wu I-E, Terry T, Lai P-K. *DeepSP: Deep learning-based spatial properties to predict monoclonal antibody stability.* Comput Struct Biotechnol J 23:2220–2229 (2024). [10.1016/j.csbj.2024.05.029](https://doi.org/10.1016/j.csbj.2024.05.029)
- **DeepViscosity** — Kalejaye LA, Chu J-M, Wu I-E, et al., Lai P-K. *Accelerating high-concentration monoclonal antibody development with large-scale viscosity data and ensemble deep learning.* mAbs 17(1):2483944 (2025). [10.1080/19420862.2025.2483944](https://doi.org/10.1080/19420862.2025.2483944)
- **ANARCII** — Greenshields-Watson A, Agarwal P, Robinson SA, et al. *ANARCII enables alignment-free antigen receptor numbering using a generalised language model.* Communications Biology 9, 1085 (2026). [Paper](https://doi.org/10.1038/s42003-026-10186-z)
- **RDKit** — *RDKit: Open-source cheminformatics*, release 2025.09.6. [Versioned software citation](https://doi.org/10.5281/zenodo.18797641)
- **CellGemma E4B** — Wang E, Mahmoudieh P, Zhou W, et al. *Predicting Transcriptional Responses to Diverse Perturbations with CellGemma.* Technical report, 1 December 2026. [Report](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf)
- **AbLang-2** — Olsen TH, Moal IH, Deane CM. *Addressing the antibody germline bias and its effect on language models for improved antibody design.* Bioinformatics 40(11) (2024). [10.1093/bioinformatics/btae618](https://doi.org/10.1093/bioinformatics/btae618)
- **BioPhi and OASis** — Prihoda D, Maamary J, Waight A, et al., Bitton DA. *BioPhi: A platform for antibody design, humanization, and humanness evaluation based on natural antibody repertoires and deep learning.* mAbs 14(1):2020203 (2022). [10.1080/19420862.2021.2020203](https://doi.org/10.1080/19420862.2021.2020203)
- **MHCflurry 2.0** — O'Donnell TJ, Rubinsteyn A, Laserson U. *MHCflurry 2.0: Improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing.* Cell Syst 11(1):42–48.e7 (2020). [10.1016/j.cels.2020.06.010](https://doi.org/10.1016/j.cels.2020.06.010)
- **IEDB** — Vita R, Blazeska N, Marrama D, et al. *The Immune Epitope Database (IEDB): 2024 update.* Nucleic Acids Research 53, D436–D443 (2025). [Paper](https://doi.org/10.1093/nar/gkae1092) · [IEDB citation guidance](https://discuss.iedb.org/t/citing-the-iedb/63)
- **TEPITOPE** — Sturniolo T, Bono E, Ding J, et al., Hammer J. *Generation of tissue-specific and promiscuous HLA ligand databases using DNA microarrays and virtual HLA class II matrices.* Nat Biotechnol 17(6):555–561 (1999). [10.1038/9858](https://doi.org/10.1038/9858)
- **DockQ v2** — Mirabello C, Wallner B. *DockQ v2: improved automatic quality measure for protein multimers, nucleic acids, and small molecules.* Bioinformatics 40(10) (2024). [10.1093/bioinformatics/btae586](https://doi.org/10.1093/bioinformatics/btae586)
- **ProLIF** — Bouysset C, Fiorucci S. *ProLIF: a library to encode molecular interactions as fingerprints.* J Cheminform 13(1):72 (2021). [10.1186/s13321-021-00548-6](https://doi.org/10.1186/s13321-021-00548-6)
- **PoseBusters** — Buttenschoen M, Morris GM, Deane CM. *PoseBusters: AI-based docking methods fail to generate physically valid poses or generalise to novel sequences.* Chem Sci 15(9):3130–3139 (2024). [10.1039/d3sc04185a](https://doi.org/10.1039/d3sc04185a)
- **ADMET-AI** — Swanson K, Walther P, Leitz J, et al., Zou J. *ADMET-AI: a machine learning ADMET platform for evaluation of large-scale chemical libraries.* Bioinformatics 40(7) (2024). [10.1093/bioinformatics/btae416](https://doi.org/10.1093/bioinformatics/btae416)
- **Chemprop** — Heid E, Greenman KP, Chung Y, et al., McGill CJ. *Chemprop: A machine learning package for chemical property prediction.* J Chem Inf Model 64(1):9–17 (2024). [10.1021/acs.jcim.3c01250](https://doi.org/10.1021/acs.jcim.3c01250)
- **ThermoMPNN** — Dieckhaus H, Brocidiacono M, Randolph NZ, Kuhlman B. *Transfer learning to leverage larger datasets for improved prediction of protein stability changes.* Proc Natl Acad Sci USA 121(6):e2314853121 (2024). [10.1073/pnas.2314853121](https://doi.org/10.1073/pnas.2314853121)
- **MMseqs2** — Steinegger M, Söding J. *MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets.* Nat Biotechnol 35(11):1026–1028 (2017). [10.1038/nbt.3988](https://doi.org/10.1038/nbt.3988)
- **Foldseek** — van Kempen M, Kim SS, Tumescheit C, et al., Steinegger M. *Fast and accurate protein structure search with Foldseek.* Nat Biotechnol 42(2):243–246 (2024). [10.1038/s41587-023-01773-0](https://doi.org/10.1038/s41587-023-01773-0)
- **BayeshERG** — Kim H, Park M, Lee I, Nam H. *BayeshERG: a robust, reliable and interpretable deep learning model for predicting hERG channel blockers.* Brief Bioinform 23(4) (2022). [10.1093/bib/bbac211](https://doi.org/10.1093/bib/bbac211)

- **ConfRover / RBase** — Shen Y, Wang L, Yuan H, Wang Y, Yang B, Gu Q. *Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression.* NeurIPS 2025. [Conference paper](https://doi.org/10.52202/085713-3666)

```bibtex
@inproceedings{confrover2025,
  title={Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression},
  author={Shen, Yuning and Wang, Lihao and Yuan, Huizhuo and Wang, Yan and Yang, Bangji and Gu, Quanquan},
  booktitle={Advances in Neural Information Processing Systems},
  doi={10.52202/085713-3666},
  year={2025}
}
```

Published thresholds carry their own citations, and are reported as their authors defined
them: the same-fold TM-score cut of 0.5 (Xu & Zhang, Bioinformatics 26(7):889–895, 2010),
the DR-panel ADA breadth rule (Paul et al., J Immunol Methods 422:28–34, 2015,
[10.1016/j.jim.2015.03.022](https://doi.org/10.1016/j.jim.2015.03.022)), the class I 9-mer
immunogenicity score (Calis et al., PLoS Comput Biol 2013,
[10.1371/journal.pcbi.1003266](https://doi.org/10.1371/journal.pcbi.1003266)), shape
complementarity (Lawrence & Colman 1993), the instability index (Guruprasad et al. 1990),
and Lipinski's rule of five (1997). Thresholds this program chose for itself are labelled
`suggested` in both the code and the configs, and are never presented as published values.

## Citation

The RFD4-Proteina code and its native model weights use BSD-3-Clause. The training data
and optional refolding components have separate terms. When reporting results, identify
the code and checkpoint revisions alongside the paper. [Repository licence](LICENSE) · [Model release and software citation](https://huggingface.co/nvidia/RFD4-Proteina#license)

If you use RFD4-Proteina in your research, please cite
[*Biomolecular design through latent reasoning with RFD4-Proteina*](https://www.biorxiv.org/content/10.64898/2026.11.12.766037v1):

```bibtex
@article{corley2026rfd4proteina,
  title        = {Biomolecular design through latent reasoning with {RFD4-Proteina}},
  author       = {Corley, Nathaniel and Didi, Kieran and Kazman, Maxwell W. and Brent, Rafael I. and others},
  year         = {2026},
  journal      = {bioRxiv},
  doi          = {10.64898/2026.11.12.766037},
  url          = {https://www.biorxiv.org/content/10.64898/2026.11.12.766037v1}
}
```
See the [project page](https://rfd4-proteina.org/#citations) for citation updates.

[Documentation](https://rfd4-proteina.org/latest/) · [Contributing](https://rfd4-proteina.org/latest/contributing/index.html) · [BSD 3-Clause license](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/LICENSE)

<p align="center">
  <img src="assets/readme/dna-binder-generation.webp" width="360" alt="Protein-binder generation conditioned on a DNA duplex.">
</p>

# Contributor Covenant 3.0 Code of Conduct

## Our Pledge

We pledge to make our community welcoming, safe, and equitable for all.

We are committed to fostering an environment that respects and promotes the dignity, rights, and contributions of all individuals, regardless of characteristics including race, ethnicity, caste, color, age, physical characteristics, neurodiversity, disability, sex or gender, gender identity or expression, sexual orientation, language, philosophy or religion, national or social origin, socio-economic position, level of education, or other status. The same privileges of participation are extended to everyone who participates in good faith and in accordance with this Covenant.


## Encouraged Behaviors

While acknowledging differences in social norms, we all strive to meet our community's expectations for positive behavior. We also understand that our words and actions may be interpreted differently than we intend based on culture, background, or native language.

With these considerations in mind, we agree to behave mindfully toward each other and act in ways that center our shared values, including:

1. Respecting the **purpose of our community**, our activities, and our ways of gathering.
2. Engaging **kindly and honestly** with others.
3. Respecting **different viewpoints** and experiences.
4. **Taking responsibility** for our actions and contributions.
5. Gracefully giving and accepting **constructive feedback**.
6. Committing to **repairing harm** when it occurs.
7. Behaving in other ways that promote and sustain the **well-being of our community**.


## Restricted Behaviors

We agree to restrict the following behaviors in our community. Instances, threats, and promotion of these behaviors are violations of this Code of Conduct.

1. **Harassment.** Violating explicitly expressed boundaries or engaging in unnecessary personal attention after any clear request to stop.
2. **Character attacks.** Making insulting, demeaning, or pejorative comments directed at a community member or group of people.
3. **Stereotyping or discrimination.** Characterizing anyone’s personality or behavior on the basis of immutable identities or traits.
4. **Sexualization.** Behaving in a way that would generally be considered inappropriately intimate in the context or purpose of the community.
5. **Violating confidentiality**. Sharing or acting on someone's personal or private information without their permission.
6. **Endangerment.** Causing, encouraging, or threatening violence or other harm toward any person or group.
7. Behaving in other ways that **threaten the well-being** of our community.

### Other Restrictions

1. **Misleading identity.** Impersonating someone else for any reason, or pretending to be someone else to evade enforcement actions.
2. **Failing to credit sources.** Not properly crediting the sources of content you contribute.
3. **Promotional materials**. Sharing marketing or other commercial content in a way that is outside the norms of the community.
4. **Irresponsible communication.** Failing to responsibly present content which includes, links or describes any other restricted behaviors.


## Reporting an Issue

Tensions can occur between community members even when they are trying their best to collaborate. Not every conflict represents a code of conduct violation, and this Code of Conduct reinforces encouraged behaviors and norms that can help avoid conflicts and minimize harm.

When an incident does occur, it is important to report it promptly. To report a possible violation, email the Community Moderators at [Artificial.intelligence.canada@gmail.com](mailto:Artificial.intelligence.canada@gmail.com).

Community Moderators take reports of violations seriously and will make every effort to respond in a timely manner. They will investigate all reports of code of conduct violations, reviewing messages, logs, and recordings, or interviewing witnesses and other participants. Community Moderators will keep investigation and enforcement actions as transparent as possible while prioritizing safety and confidentiality. In order to honor these values, enforcement actions are carried out in private with the involved parties, but communicating to the whole community may be part of a mutually agreed upon resolution.


## Addressing and Repairing Harm

If an investigation by the Community Moderators finds that this Code of Conduct has been violated, the following enforcement ladder may be used to determine how best to repair harm, based on the incident's impact on the individuals involved and the community as a whole. Depending on the severity of a violation, lower rungs on the ladder may be skipped.

1) Warning
   1) Event: A violation involving a single incident or series of incidents.
   2) Consequence: A private, written warning from the Community Moderators.
   3) Repair: Examples of repair include a private written apology, acknowledgement of responsibility, and seeking clarification on expectations.
2) Temporarily Limited Activities
   1) Event: A repeated incidence of a violation that previously resulted in a warning, or the first incidence of a more serious violation.
   2) Consequence: A private, written warning with a time-limited cooldown period designed to underscore the seriousness of the situation and give the community members involved time to process the incident. The cooldown period may be limited to particular communication channels or interactions with particular community members.
   3) Repair: Examples of repair may include making an apology, using the cooldown period to reflect on actions and impact, and being thoughtful about re-entering community spaces after the period is over.
3) Temporary Suspension
   1) Event: A pattern of repeated violation which the Community Moderators have tried to address with warnings, or a single serious violation.
   2) Consequence: A private written warning with conditions for return from suspension. In general, temporary suspensions give the person being suspended time to reflect upon their behavior and possible corrective actions.
   3) Repair: Examples of repair include respecting the spirit of the suspension, meeting the specified conditions for return, and being thoughtful about how to reintegrate with the community when the suspension is lifted.
4) Permanent Ban
   1) Event: A pattern of repeated code of conduct violations that other steps on the ladder have failed to resolve, or a violation so serious that the Community Moderators determine there is no way to keep the community safe with this person as a member.
   2) Consequence: Access to all community spaces, tools, and communication channels is removed. In general, permanent bans should be rarely used, should have strong reasoning behind them, and should only be resorted to if working through other remedies has failed to change the behavior.
   3) Repair: There is no possible repair in cases of this severity.

This enforcement ladder is intended as a guideline. It does not limit the ability of Community Managers to use their discretion and judgment, in keeping with the best interests of our community.


## Scope

This Code of Conduct applies within all community spaces, and also applies when an individual is officially representing the community in public or other spaces. Examples of representing our community include using an official email address, posting via an official social media account, or acting as an appointed representative at an online or offline event.


## Attribution

This Code of Conduct is adapted from the Contributor Covenant, version 3.0, permanently available at [https://www.contributor-covenant.org/version/3/0/](https://www.contributor-covenant.org/version/3/0/).

Contributor Covenant is stewarded by the Organization for Ethical Source and licensed under CC BY-SA 4.0. To view a copy of this license, visit [https://creativecommons.org/licenses/by-sa/4.0/](https://creativecommons.org/licenses/by-sa/4.0/)

For answers to common questions about Contributor Covenant, see the FAQ at [https://www.contributor-covenant.org/faq](https://www.contributor-covenant.org/faq). Translations are provided at [https://www.contributor-covenant.org/translations](https://www.contributor-covenant.org/translations). Additional enforcement and community guideline resources can be found at [https://www.contributor-covenant.org/resources](https://www.contributor-covenant.org/resources). The enforcement ladder was inspired by the work of [Mozilla’s code of conduct team](https://github.com/mozilla/inclusion).
