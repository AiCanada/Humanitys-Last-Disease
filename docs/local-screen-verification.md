# Local screening verification

This record covers the optional post-generation methods on Linux under WSL. The project base
commit was `a9b2bf12e75539dc77420ae30b44ac87295ace24`. Runtime files live outside Git under
`$HUMAN_SCREENING_ROOT` or the user's XDG data directory in `human-screening/<method>/`.
Each installed method has a separate Python environment, a package lock and the original release.
The latest attempt is recorded in `verified.json` with a verified or failed status. The
`verification/` directory preserves earlier attempts. Each record includes the UTC time, upstream
commit, asset digest, worker and interpreter fingerprint, elapsed seconds, accumulated child CPU
seconds and peak child memory in KiB. The memory figure is the largest child high-water mark.
These runs use CPU inference with fixed released models. No candidate generation or training ran.

## Running a local check

Use the existing project environment on Linux or WSL from the checkout root. Installation needs
Git, uv and network access. Lilly also needs Make and a C++ compiler. The releases include
executable software and serialized models, so keep the installation directory private and
separate from candidate directories. Installation and verification are explicit steps.

```sh
.venv/bin/python scripts/install_local_screen.py bbbscope
.venv/bin/python scripts/verify_local_screen.py bbbscope
.venv/bin/human --screen RUN_DIRECTORY --screen-method bbbscope --screen-candidate CANDIDATE_ID
```

Omit `--screen-candidate` to screen a batch. Supply named SMILES in `ligand_candidates.tsv`
or one run-level ligand in `ligand_smiles.txt`. Chain screens use the generated CIF and its
chain of interest in `inference_metrics`. Ambiguous assignments and unsupported modifications
remain untested. Individual selections always use the original candidate identifier.
Each batch accepts up to 256 candidates. Aiki-Sol declines chains over 1,020 residues to
prevent truncation. Results retain native units and separate model outputs.

The eight verified method IDs are `bbbscope`, `liability_predictor`, `metapredict`,
`amesformer`, `aiki_sol`, `carcpnu`, `lilly_medchem_rules` and `picalculax`.
Two other standalone screens are [retired](../Screening%20No%20Signal/README.md#standalone-screens-retired-after-the-example-review).
Earlier `flps` checks compared the program with release files. The
`ocular_toxicity_qsar` audit used the public reference files and workbook
reader. It wrote `reference-audit.json` and ended with an unverified status,
without an installation receipt. Both verification gaps remain open.

For active methods, changing the worker, adapter, interpreter, package
versions or recorded model assets requires a fresh comparison. The catalogue can still
display saved measurements after an installation is removed.

## Verification log

- [BBBScope](https://github.com/yboulaamane/BBBScope/tree/6a2a9d126516a5e6f658b7167d725182595aca19)
  matched the native Streamlit app on all 17 built-in examples and 9 CSV examples. The MACCS
  random forest, its column selector and the two B3DB applicability files were used. All 26
  classes, probabilities, scope bands, similarities and nearest labels matched at display
  precision. History replay passed. Python 3.11.15, scikit-learn 1.8.0, RDKit 2025.9.5,
  Streamlit 1.68.0 and PyArrow 19.0.1. Wall time 3.862 s, child CPU 2.452 s,
  peak 332000 KiB. No outstanding blocker for the default descriptor.

  A December 14 follow-up found two probabilities whose final displayed digit
  depended on parallel tree summation order. The worker now limits joblib to one
  CPU for the forest and reference app. All 26 examples passed again in 5.942 s
  with 2.403 s child CPU and 332160 KiB peak child memory. The installation
  fingerprint was `f08ff88b76e360e55ea3a0fd4a1b3dc0b84938268a043705bc7dc08556f8c697`.
  Two native tests on 1,027 public drawings agreed on every field. All 1,018
  program predictions matched those native results. The program excluded nine
  disconnected drawings before inference. The separate native tests classified
  all nine. The [availability check](reference/screen-inputs.md#automatic-selection-and-candidate-decisions)
  counts those nine as program failures. No independent accuracy test was performed.
- [fLPS 2.0](https://github.com/pmharrison/flps2/tree/158f85624ffd3df856f5b953c9bc860bbc52b9a6)
  remains unavailable. The distributed Linux binary ran all five commands from
  `README.about.examples` with their original file-output options. Only the single-line
  yeast output (9406) matched. The long yeast output (9130) differed at line 14 with
  64,112 lines against 64,157 expected. The thorough output (9298) differed at line 401
  with 309,040 lines against 308,993 expected. A separate GCC 13 build returned the same
  count for this preset. The masked output (9490) differed at line 2,792 despite identical
  counts of 56,649. DNA (9455) differed at line 499 with 126,198 lines against 126,201.
  The [author's McGill archive](https://biology.mcgill.ca/faculty/harrison/flps.html)
  provides the complete DNA output. The input and command files are identical, and all
  60,000 lines from the GitHub ZIP match the beginning of that output byte for byte.
  The verifier pins the complete archive and checks this relationship before comparing
  the native output. Tests on smaller inputs with GCC 13, Clang 18 and the
  [BSD sorting routine](https://github.com/apple-oss-distributions/Libc/blob/768d166d42689471e1e8fd1ddde5eee25db02381/stdlib/FreeBSD/qsort.c)
  changed the first discrepancy but did not resolve all differences.
  The program matched the native Linux binary on four protein and four DNA examples,
  including their candidate IDs and saved measurements. That comparison checks the
  adapter only. The verifier requires all five distributed files to match as well.
  Python 3.12.10, wall 324.812 s, child CPU 322.539 s, peak 161212 KiB.

  A December 14 follow-up reproduced the same discrepancies. The verifier now records
  both SHA-256 digests, the first differing line and counts of missing and extra lines
  after ignoring order. Repeated lines retain their multiplicity. Ignoring order did
  not resolve any of the four differences. The long output had 1,379 missing and 1,334
  extra lines, the thorough output 3,899 and 3,946, and the complete DNA comparison
  513 and 510. In the masked file six headers differed. All 5,879 masked records
  retained the same identifiers and content. The ordered check still includes headers.
  Two earlier Linux executables produced the same long output byte for byte. The
  [2.1 archive](https://github.com/pmharrison/flps2/releases/tag/fLPS2.1) supplies none
  of these reference files and was excluded from the 2.0 comparison.

  When reopening a verification record, the program now checks for all five ordered
  comparisons, exactly eight native comparisons and successful history replay. A
  failed verification leaves candidate outcomes untested. After the shared reader
  changed, the eight other installed methods repeated their local comparisons and
  passed all 46 examples. The final fLPS run used 326.647 s wall time, 324.538 s
  child CPU and 200176 KiB peak child memory. The five output digests were unchanged.

  On December 15 the installed Linux executable matched the copy in the
  [journal supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC8557692.1/peerj-09-12363-s002.gz)
  byte for byte. The entire program archive also matched the pinned GitHub release.
  The verifier now checks the executable, archives and five reference digests.
  An output digest may differ only when the worker confirms equal lines in their
  original order with a line-ending difference. Contradictory diagnostics or
  unknown control IDs block verification. The eight native controls cover four
  protein and four DNA inputs. All eight matched on the repeat run, and history
  replay passed. All five output digests were unchanged, leaving four mismatches
  with the reference files. The run used 319.755 s wall time, 317.180 s child CPU
  and 199932 KiB peak child memory. Of 142 archived files checked under their
  recorded input types, 102 had applicable inputs. The picker recommended fLPS
  for none of them. All 142 remained untested by fLPS.
  The standalone screen is [retired](../Screening%20No%20Signal/README.md#standalone-screens-retired-after-the-example-review).
  The archived verification block and published comparisons remain intact.
  A discrepancy between reference files and program output gives no structure verdict.
- [LiabilityPredictor](https://github.com/jimmyjbling/LiabilityPredictor/tree/79e666028b11fad7f50898aabd278d6e33d49f7c)
  matched all six XGBoost 1.6.2 classifiers on three valid inputs and rejected invalid SMILES.
  Both the call and its confidence were compared for each endpoint. The published models lack
  applicability distances. Python 3.9.25, RDKit 2024.9.6, wall 2.408 s, child CPU 1.187 s,
  peak 195100 KiB. Saved results matched.
- [metapredict](https://github.com/idptools/metapredict/tree/686f2ecdc7d59a6d783056de358d4e449fae1836)
  3.1.1 passed the upstream CPU regression module for versions 1, 2 and 3. Version 3
  (`epoch099_val_loss1107.08.ckpt`) reproduced all residue scores for five chains through
  the integrated reader and storage. Python 3.12.10, Torch 2.8.0 CPU, wall 8.072 s,
  child CPU 5.737 s, peak 971324 KiB.
- [AmesFormer](https://github.com/luke-a-thompson/AmesFormer/tree/db0916b5dfb85dc3ea6aaa12b6aa5f40c45003e8)
  0.1.0 reproduced both native CLI examples with the corrected `AmesFormer-Pro.pt` and
  reopened the saved probabilities. Python 3.12.10, Torch 2.3.1 CPU, PyG 2.5.3, RDKit
  2023.9.6. Wall 4.921 s, child CPU 3.666 s, peak 449328 KiB.
- [OcularToxicityQSAR](https://github.com/NIEHS/OcularToxicityQSAR/tree/4e047e02320e01849932fe8cbbbc230d1e3c8d53)
  remains **Untested — published reproduction incomplete**. The required pH descriptor from
  [ADMET Predictor 9.5](https://www.simulations-plus.com/wp-content/uploads/AP95-Standalone_Installation-Instructions.pdf)
  requires licensed access. No predictor installation was found. The reference audit
  used Python 3.12.10 and openpyxl 3.1.5, wall 3.572 s, child CPU 3.459 s, peak 62824 KiB.
  No prediction runtime or inference memory figure is available. See the findings below.
- [Aiki-Sol v2](https://github.com/aikium-public/aiki-sol/tree/d8fcbf86d2d1cffdbcfa45c4966626af42193f78)
  0.2.0 uses the [canonical deployment checkpoint](https://zenodo.org/records/20151817).
  Python 3.12.10, Torch 2.8.0 CPU, Transformers 4.55.4. The official collection points to
  file record 20171586. The checkpoint checksum matched the published MD5
  `92ab0cc77dfaa78a66094dbf9493b38d`. All five protocol outputs and the marginal
  prediction matched native inference on the example chain and survived history replay.
  Wall 20.256 s, child CPU 16.473 s, peak 5428764 KiB.
- [CarcPNU](https://github.com/gityuling/CarcPNU/tree/5d20553772b56b368dc133b7ecd5f19e86405daf)
  v1.0.0 passed the [archive](https://zenodo.org/records/24273180) checksums and the
  release tolerances on all 454 test records. The check regenerated all five graph outputs
  and checked the PNU fingerprint output in the published fusion against the archived scores.
  The updated worker also checked all 9,080 exported seed and organ scores against
  the archived fusion tensor using the release graph inputs. Each run keeps the
  [published benchmark comparison](https://github.com/gityuling/CarcPNU/blob/5d20553772b56b368dc133b7ecd5f19e86405daf/scripts/build_figures.py#L60-L66)
  separate from the continuous five-seed average. Two additional inputs passed
  integration and history replay. Python 3.12.10,
  Torch 2.8.0 CPU, PyG 2.3.1. Wall 5.120 s, child CPU 4.290 s, peak 432776 KiB.
- [Lilly Medchem Rules](https://github.com/IanAWatson/Lilly-Medchem-Rules/tree/00b459791c79b28a9114039aeebb8d86334b0e74)
  built with GCC 13. The native Python 3.12.10 driver reproduced all five files from
  35,862 compounds with the upstream whitespace convention. One compound per output
  passed through the program and history. Wall 2.936 s, child CPU 3.864 s, peak 75320 KiB.
- [pICalculax](https://github.com/EBjerrum/pICalculax/tree/1a6d11f9f26f5d766bce2a7b149b67f4b126ba5f)
  reproduced the two published FASTA examples at 4.14 and 5.02 and reopened both
  results. Python 3.11.15 converts only Python 2 print syntax in memory. The upstream
  rules run with RDKit 2024.9.6. Wall 2.331 s, child CPU 0.248 s, peak 87880 KiB.
  Modified and condensed forms remain unavailable because Proteax Desktop and the
  required RDKit changes have not been verified.

## Ocular reference audit

The standalone OcularToxicityQSAR screen is [retired](../Screening%20No%20Signal/README.md#standalone-screens-retired-after-the-example-review).
The archived picker recommended none of the 15 individual drawings or the two
folders. All 15 drawings remain untested. The original comparison records
retain their verification blocker.

The [NIEHS R scripts](https://github.com/NIEHS/OcularToxicityQSAR/blob/4e047e02320e01849932fe8cbbbc230d1e3c8d53/r-scripts_etc.zip)
and [96 fitted models](https://github.com/NIEHS/OcularToxicityQSAR/tree/4e047e02320e01849932fe8cbbbc230d1e3c8d53/models-rds)
are available locally. The study used separate software to calculate the required pH
descriptor. A search of the vendor's site, GitHub, Hugging Face, Zenodo and Figshare
found no public release of the ADMET Predictor 9.5 code, weights or installer.
The [earlier NIEHS archive](https://github.com/NIEHS/OcularToxicityQSAR/blob/e7f022f45ac8a2646fbd6989efec5e486180618c/paper.zip)
contained three figures, a document and a workbook.
The [installation guide](https://www.simulations-plus.com/wp-content/uploads/AP95-Standalone_Installation-Instructions.pdf)
requires a machine-specific licence. The [evaluation form](https://www.simulations-plus.com/software-evaluation-request-form/)
does not confirm availability of version 9.5. No request was submitted.

The [NIEHS files](https://github.com/NIEHS/OcularToxicityQSAR/tree/4e047e02320e01849932fe8cbbbc230d1e3c8d53)
and [published results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12973229/) support the following checks.

- All 96 fitted R files contain the identical ordered vector of 813 descriptor names.
  The 24 training datasets and four weighted input tables have the same columns. The
  external feature matrix has 814 descriptors. Its additional column is molecular
  weight (`MW`). The audit reads the serialized label vectors without executing the models.
- The supplement names `svmRadialWeights` for 24 models. The filenames, serialized method
  identifiers and cross-validation files name `svmRadial`. The individual external prediction
  archive also lacks the 24 `extraTrees` files and contains 24 additional `DV1` or `DV2`
  files. The audit reports these differences and does not substitute any of these models.
- The detailed workbook has 922 rows. The 249 excluded rows all have a dash in the updated
  classification field. Matching by external record identity preserves 673 records with
  670 distinct representative molecular strings. All 8,076 high-dose consensus fields and all
  673 applicability labels and Z-scores agree across the workbooks. Of these records, 661
  are in domain, 12 are outside and 148 share components with the modeling data.
- Recalculating Table 6 from the reference rows matches 71 of 72 published values at display
  precision. For `EPA_IRR_HI_MIX`, the balanced accuracy from counts is 0.672456, which
  rounds to 0.67. Averaging the displayed sensitivity and specificity gives 0.675, which rounds
  to the published 0.68. The latter convention matches all 12 balanced accuracies. The audit
  retains the original discrepancy. Borderline scores remain in the coverage denominator.

These comparisons check the reference material. Verification still requires generating
descriptors and predictions from ordinary program inputs, resolving the model identities
and checking every result, exclusion and aggregate independently. The reference files
cannot unlock the screen or supply values for a candidate.

## Verified installations

The December 13, 2026 checks used these installation fingerprints. Each digest combines the
files named by the adapter, the worker, interpreter and environment. Rebuilding the environment
can change a digest. The case count covers examples that passed through the application and
were read back from history. The larger upstream regression sets are described above.

| Method | Cases | Installation SHA-256 |
| --- | ---: | --- |
| `bbbscope` | 26 | `10de5f82ee43b4d9572ac00fb49c6a64889a320fdf9e2fb7359023da201b18d4` |
| `liability_predictor` | 3 | `88ae8ca2569e25c90162003f082e179a2a3a9a25ffe4f19fc372939e52f4a7ac` |
| `metapredict` | 5 | `267d32f4768744c5f1833172de6d636c744e9397ac3080adfce8dd2052a58475` |
| `amesformer` | 2 | `3b06c869ba2978df7e0b9ecdb10c55c343aef2682d02382860e96d1f970e4c96` |
| `aiki_sol` | 1 | `f67fde5a676ee845cb74dd77de3bad8791906bf113e9c9766ca56d6124cef428` |
| `carcpnu` | 2 | `46adbec8bdc2431ecdd98872ac590b5b0305b67b368623eb5fea537ff4726154` |
| `lilly_medchem_rules` | 5 | `792b884c05390878b71cab0cf6bc20dba3ca9cd771436a7f4c985a5fbf3d4a29` |
| `picalculax` | 2 | `8f7e2680949e033083eefee82b2522e81de402fdaec42a365f52fb10e0fa85c4` |

The December 14 and 15 updates to the shared adapter changed all eight fingerprints.
After each update all eight installations passed the reference and history checks
again, covering 46 application examples. The table above records the December 13
installations. Each new verification record stores the current fingerprint in
`identity.assets_sha256` along with the revision and the verification time.
Run verification again after any local adapter or worker change.

Every verified method also passed the named-candidate CLI and MCP checks in
[`test_disease_local_screens.py`](../tests/test_disease_local_screens.py). The checks compare
candidate attribution, saved readings, input and installation digests, and the browser and
printable views. On hosts without the verified assets, pytest skips the live checks and
reports which method is unavailable. A skip does not confer verification.

## Regression results

The December 13 checks finished with 806 passes, one skip and no failures.

| Check | Passed | Skipped |
| --- | ---: | ---: |
| Existing screening, catalogue, refolding, report and configuration checks | 763 | 0 |
| [Local integrations and interfaces](../tests/test_disease_local_screens.py) | 38 | 1 |
| [Release integrity and reference checks](../tests/test_disease_local_release_checks.py) | 5 | 0 |

The live fLPS interface test skipped because the release comparison failed. The ocular
tests checked the reference files and confirmed the screen remains unavailable.
Neither method counts toward the eight verified installations.
