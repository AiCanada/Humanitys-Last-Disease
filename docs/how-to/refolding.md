# Refolding

Refolding re-predicts a design with an independent structure prediction model and checks whether it
agrees with what RFD4-Proteina built. It backs self-consistency RMSD, confidence metrics like pLDDT
and pAE, several pass criteria, and the reward used by [reward guided search](../concepts/search.md). This page
is the practical guide to turning it on, what it costs, and how it is wired together. For why
refolding is its own metric family and how a design can carry more than one refold, see the
[refolding concept guide](../concepts/refolding.md). For the full metric and tag listing, see the
[metrics reference](../reference/metrics.md); for how individual refolds get named, see the
[output format reference](../reference/output-format.md).

Google distributes the AlphaFold 3 parameters directly under its model-parameter terms.
Predictions made with those parameters carry separate output terms. [Google's release](https://github.com/google-deepmind/alphafold3#obtaining-model-parameters) · [Parameter terms](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md) · [Output terms](https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md)

For occasional refolds when a local runtime is unavailable, the hosted AlphaFold Server
has its own terms and usage limits. Its results can be filed at the same paths as local
predictions. [Hosted server guide](af3-server.md)

## H.U.M.A.N post-generation binder screens

For finished protein and peptide binders, the H.U.M.A.N browser, CLI and MCP screening
picker recommend ESMFold2 (`esmfold2`), Boltz-2 with MSA (`boltz2_msa`) and OpenDDE
v2 (`opendde`) when each has its required inputs. The generated complex must have
a recorded chain of interest and at least one protein target chain. The picker can
screen a single candidate or a whole run. Each predictor can be deselected.

| Screen | Runtime and alignment inputs |
| --- | --- |
| ESMFold2 | Local ESMFold2 environment and model under `DATA_PATH/esmfold2`, configurable with `ESMFOLD2_PYTHON` and `ESMFOLD2_MODEL_DIR`. Runs on CPU in float32 with a single sequence per chain. |
| Boltz-2 with MSA | Local Boltz-2 executable and weights, configurable with `HLD_BOLTZ_EXECUTABLE` and `BOLTZ_CACHE`. Requires an alignment with a homolog for each target chain. |
| OpenDDE v2 | Local OpenDDE executable, v2 checkpoint and CUDA, configurable with `OPENDDE_BIN` and `OPENDDE_CHECKPOINT`. Uses local target alignments and can use a query-only alignment for the designed binder. |

Place local target A3Ms in the finished run at `msa/<design stem>/<chain>.a3m` or
`msa/<SHA-256 of the chain sequence>.a3m`. Repeated targets can also use sequence-keyed
alignments in `HLD_REFOLD_MSA_DIR` or the checkout's local `disease_runs/msa_cache/`.
Each alignment's query must match the generated target sequence.

By default, a missing local target alignment leaves the Boltz-2 result untested.
With `HLD_BOLTZ_MSA_SERVER=1`, a missing target alignment switches the whole complex
to server mode. Boltz-2 requests remote alignments for the binder and all targets,
including chains with local alignments. If every target has a local alignment, the
screen uses local inputs even with this setting enabled.

Each predictor writes its own receipt and prediction artifacts under the run's
`binder_refolds/` directory. A scored design records ipSAE in both directions,
global ipTM and target-aligned binder Cα RMSD in ångströms. The campaign criterion
requires minimum directional ipSAE ≥ 0.50, global ipTM ≥ 0.50 and pose RMSD < 2.2 Å
on that predictor. Incomplete predictions report a blocker.

The terminal, browser and MCP show the two-of-three result for each design, alongside
the vote from each predictor. Two passing predictors establish a pass. Two failing
predictors establish a fail. A split decision with the third predictor untested stays
unresolved. The pass rate uses every design in the displayed selection, including
unresolved designs.

The summary uses one screening snapshot and matches the input structure hash, binder
chain and target chains across scored receipts. Saved `screen.json` files with those
receipts can show the same summary when reopened, without running the predictors again.

Read a finished run from the terminal with `human refold-summary RUN_DIRECTORY`.

## Set up the oracle

Refolding needs a structure prediction **oracle**, which runs in a separate runtime from
the model environment. AF3 and OpenFold3 use the AF3 Apptainer runtime; AF2 also supports
Docker and Pyxis through `AF2_RUNTIME_BACKEND`.

- **AF3** is the default. Set `AF3_IMAGE`, `AF3_MODEL_DIR`, and `AF3_JAX_CACHE_DIR` in your
  environment file, following the paths the download script prints. See
  [installation](../installation.rst).
- **OpenFold3** runs the same oracles on Apache licensed parameters, with no separate runtime beyond
  AF3's own apptainer. Converted OF3 weights are an ordinary AF3 model directory, so the worker just
  reads the provenance file the converter leaves beside them and enables the OF3 architecture
  branches itself. Two ways to get the weights:
  - **Easiest:** rerun `./scripts/download_assets.sh <DATA_PATH>` without `--skip-of3` on a
    host with Apptainer. It fetches the prebuilt OF3 image and weights and prints the `AF3_IMAGE`,
    `AF3_MODEL_DIR`, and `AF3_JAX_CACHE_DIR` values to export.
  - **Manual:** point `AF3_MODEL_DIR` at a directory of converted OpenFold3 weights. The model repository on
    Hugging Face (`nvidia/RFD4-Proteina`) ships them with their provenance file under `openfold3/weights/`.

  The `metrics/refolding_oracles=of3` preset requires OpenFold3 weights in its three
  named output namespaces. Both host and worker check the checkpoint against its
  SHA-256 provenance record. Fresh confidence files record the worker's weight
  family and checkpoint digest. Reading an OpenFold3 cache requires those fields,
  a confidence score and the accompanying refolded structure. Legacy caches
  without model identity give an explicit provenance error.

- **AlphaFold 2** supports protein refolding through `metrics/refolding_oracles=af2`.
  Set `AF2_IMAGE`, `AF2_MODEL_DIR` and `AF2_JAX_CACHE_DIR` for its separate runtime;
  `bash setup.sh --native` offers AF2 setup. The AF2 group provides untemplated and protein-binder
  oracles; it does not replace the AF3/OF3 DNA or small-molecule oracles.

Plain generation with no refolding tags and structure-only search need none of this.

## Turn it on

Refolding is driven by the same `metrics_tags` mechanism as every other metric. Pass a task specific
tag and the matching oracle, refolding metrics, and pass criteria all turn on together.

```bash
# Unconditional generation: AF3 refolding plus pLDDT and scRMSD
rfd4-generate \
    inputs=design.json num_replicates=50 metrics_tags='[unconditional_refolding]'

# Protein binder design: templated refolding and interface metrics
rfd4-generate \
    inputs=design.json num_replicates=50 metrics_tags='[ppi_refolding,hotspot_conditioning]'
```

| Tag | Activates |
| --- | --- |
| `unconditional_refolding` | AF3 refolding plus pLDDT and scRMSD for unconditional generation |
| `ppi_refolding` | AF3 refolding, target templating and interface metrics for protein binder design |
| `antibody` | Antibody contacts, templated refolding and antibody pass criteria; CDR torsions require the opt-in config described in [Running metrics inline](evaluate-with-metrics.md) |
| `dna_refolding` | AF3 refolding, DNA templating and interface metrics for DNA binder design |
| `motif_scaffold_refolding` | AF3 refolding plus motif RMSD for motif scaffolding and enzyme design |
| `internal_coordinate_motif_scaffold_refolding` | Same as above, for internal coordinate conditioned motifs |
| `sm_binder_refolding` | AF3 refolding plus binding metrics for small molecule binder design |
| `ame_refolding` / `ame_no_ligand_refolding` | AF3 refolding for enzyme (MCSA) active site benchmarks |
| `disco_refolding` | AF3 refolding plus ligand centroid displacement, for the DISCO benchmark |
| `apo_refolding` | Folds the designed chain alone; pair it with another refolding tag to also get the holo (whole complex) refold |

A metric or oracle that needs a tag you did not pass is skipped silently, with no error. The same
applies offline, through `rfd4-evaluate inputs=<dir> metrics_tags='[...]' out_dir=<dir>`. See [Running
metrics offline](advanced/offline-metrics.md).

## What runs underneath a refolding tag

See [What runs underneath a refolding tag](../concepts/refolding.md#what-runs-underneath-a-refolding-tag)
for how the oracle, refolding metrics, and pass criteria fit together, and the
[metrics reference](../reference/metrics.md) for every oracle, metric, and pass criterion by name.

In practice, leave pre-oracle filters on — they are your biggest lever on refolding cost — and
disable them only when benchmarking per example, with `~metrics/pre_oracle_filters`.

## Compare saved OpenDDE and Boltz-2 refolds

The comparison scripts score predictions that already exist on disk. They do not run OpenDDE
inference or register it as a pipeline oracle. Run them from the repository root in the project
environment. Give each OpenDDE job the name `GENE__RUN__DESIGN`, where `RUN` is the
campaign run (`protein_<ENTRY>_<TARGET_CHAIN>`) and `DESIGN` is the exact CIF stem in that
run's `inference_samples/`. Keep the prediction CIF and its matching summary confidence JSON
in the [OpenDDE v2 output layout](https://github.com/aurekaresearch/OpenDDE/blob/v2.0.0/docs/infer_json_format.md#output-layout).

```bash
python scripts/opendde_rmsd.py runs/opendde/predictions runs/campaign runs/opendde_scores.json \
    --jobs runs/opendde/input.json --samples-per-seed 1
python scripts/refold_rmsd.py runs/campaign --output runs/boltz_scores.json
python scripts/two_oracle_table.py --opendde runs/opendde_scores.json --boltz runs/boltz_scores.json \
    --output runs/two_oracle_comparison.md
```

Write the Markdown comparison to a path separate from both input score files.

Point `--jobs` at the submitted OpenDDE job list or a directory containing the submitted JSON
inputs. Include the number of samples requested per seed. When inference used a seed override,
pass the same seeds by repeating `--seed`. Otherwise the scorer reads each job's `modelSeeds`.
The scorer writes a row for every expected job, seed, and sample, including missing or duplicate
predictions. The comparison keeps these rows in its planned denominator. Use its `--seed` or
`--sample` selector to compare one result per design when the run contains several. Selection
checks the full inventory before filtering. Planned scores and comparisons write diagnostics
and exit nonzero when coverage is incomplete.

For an archive without the submitted inputs, use `--observed-only` instead of `--jobs`.
That report cannot establish campaign coverage and does not report campaign pass rates.
If the OpenDDE run recorded its identity, pass `--run-metadata path.json` with `model`,
`release`, and `checkpoint_sha256` from that run. Without those records, the report calls the
model and checkpoint provenance unverified. A prediction filename is not evidence of a version.

Both scorers use the same Kabsch geometry for two-chain protein designs. Each metric requires
all of its design atoms to pair with finite coordinates in the prediction. Partially paired
metrics are untested and the score JSON carries the paired and expected counts. The comparison
checks the full design path, the SHA-256 of the decompressed CIF that each scorer used, and the
target and binder chain IDs. Rescore older reports without these fields. RMSD thresholds use the
unrounded numbers. A comparison with no jointly measured geometry exits nonzero.

OpenDDE's summary reports pTM and ipTM on a 0–1 scale and overall pLDDT on a 0–100 scale.
Missing confidence is reported separately from missing geometry. OpenDDE confidence does not
inherit Boltz-2's thresholds or substitute for the pipeline's `ppi` metrics.
The local Boltz-2 PPI approximation is untested unless its confidence record identifies the
same binder chain as the geometry.

To summarize saved Boltz-2 score files, supply each input explicitly. Use
`python scripts/per_target_rates.py runs/boltz_scores.json` for target-level rates or
`python scripts/pool_ppi.py runs/first_scores.json runs/second_scores.json` for comparable
groups. The denominators count observed score records. The per-target report lists exclusions
for chain disagreements. The pooled report requires boolean results for each reported criterion.

## A design can have more than one refold

See [A design can have more than one refold](../concepts/refolding.md#a-design-can-have-more-than-one-refold)
for why a design can carry several refolds and how they get addressed.

In practice: pair `apo_refolding` with another refolding tag (`ppi_refolding`,
`unconditional_refolding`, ...) to supply that second refold for a comparison like
`refolded_apo_holo_rmsd`, or the comparison silently drops. See the
[output format reference](../reference/output-format.md) for the full addressing scheme, and
[Comparing two refolds](advanced/custom-metrics.md#comparing-two-refolds) for writing a custom metric that
reads more than one refold.

## Pre-oracle transforms

See [Pre-oracle transforms](advanced/pre-oracle-transforms.md) for substituting off-targets with
`OffTargetSubstitutionTransform` and writing your own transform.

## Refolding in reward guided search

[Reward guided search](../concepts/search.md) can use an oracle's or refolding metric's output as a reward that
prunes candidates mid-trajectory, instead of only scoring finished designs. List both the oracle and
the comparison metric explicitly in `metrics: [...]` — search does not infer the dependency between
them — and the same `oracle:`/`is_refold:`/`exists_refold:` routing constraints from above still
apply, so a reward compares the structures you intend. See [Metric
selection](search.md#metric-selection) for the full configuration.

## Troubleshooting

| Issue | Solution |
| --- | --- |
| AF3 or refolding errors | Check the selected oracle runtime, weights and environment settings in [Set up the oracle](#set-up-the-oracle); structure-only search needs no oracle |
| A refolding metric or pass criterion is silently missing from the CSV | Check the tag that gates it was actually passed in `metrics_tags`; a missing tag skips the metric with no error |
| A refold comparison metric (like `refolded_apo_holo_rmsd`) is missing | You likely need a second refolding tag to supply the other refold it compares against — see [A design can have more than one refold](#a-design-can-have-more-than-one-refold) |
| Running two untransformed oracles together drops `refold.untransformed` | That by-kind address is only unambiguous with one untransformed oracle; address the refold by oracle name instead, per the [output format reference](../reference/output-format.md#refold-addresses) |
| Every design is dropped before the oracle, with no error | A [pre-oracle filter](../reference/metrics.md#pre-oracle-filters) is reading a metric key that never got computed, because the filter's tag gate is looser than the metric's. A filter reading an absent key counts it as a failure, not a skip |

```{toctree}
:hidden:
:maxdepth: 1

advanced/pre-oracle-transforms
```
