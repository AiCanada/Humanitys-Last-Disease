# Screening No Signal

The [post-generation picker](../docs/reference/screen-inputs.md#choose-scientific-screens-for-a-finished-candidate) lists **79 active screens**. The 33 retired standalone screens below are excluded from new runs. Their historical measurements, decisions and blockers keep their original meanings.

## Earlier retirements

The first seven follow the [eight-batch screening report](../reports/screening-signals-batches-01-08.md). The subsequent review retired ANARCII numbering and the BindingDB fingerprint lookup. The report's original finding for the fingerprint comparison remains inconclusive.

| Retired screen | Use reviewed |
| --- | --- |
| [AbLang2](ablang2/) | Antibody likelihood as a proxy for measured hydrophobicity or polyspecificity |
| [Therapeutic Nanobody Profiler](tnp_profile/) | Hydrophobicity flags for distinguishing poor-retention samples |
| [AGGRESCAN](aggrescan/) | Whole-chain score as a low-solubility screen |
| [Instability index](instability/) | Dipeptide score as a protein-lifetime screen |
| [MetFrag](metfrag/) | Fragment and candidate-exclusive peak scores as isomer identity evidence |
| [Boltz-2 affinity reader](boltz_affinity/) | Close affinity ranking from the supplied scores |
| [OpenMM potential difference](openmm/) | Single-structure complex-minus-partners energies as an affinity ranking |
| [ANARCII numbering](anarcii/) | Availability of a numbering assignment as a standalone quality check |
| [BindingDB fingerprint lookup](bindingdb_fingerprint/) | Transfer of measurements from a similar compound across the archived test cases |

The source and test snapshots for these nine screens sit outside the active Python package and test collection. New GRAVY sequence checks report their GRAVY-only basis and do not apply the historical instability cutoff. Shared ANARCII numbering, OASis, Boltz-2 structural refolding and other OpenMM applications remain separate.

## Standalone screens retired after the example review

The 24 screens below are absent from recommendations, manual choices and standalone screening commands. [Earlier integration tests](standalone/tests/) document the former behavior. Saved results remain available for review. The retirement leaves shared providers, reference files, installed software and existing runs in place.

| Retired screen | Archived evidence and retained tools |
| --- | --- |
| ADMET-AI drug-induced liver injury prediction (`ligand_dili`) | [Availability rule, passing example and receipt](../docs/reference/screen-inputs.md#small-molecule-drug-induced-liver-injury) · Other ADMET-AI methods remain separate. |
| Aggrescan3D static structure score (`aggrescan3d`) | [Archived mean](../docs/reference/screen-inputs.md#aggrescan3d-archived-example) · The supplied-solubility reader remains available. |
| Antibody chemical liability motifs (`antibody_chemistry`) | [Archived counts](../docs/reference/screen-inputs.md#antibody-chemistry-archived-example) · Shared numbering and reporting tools remain in place. |
| AutoDock Vina supplied-pose score (`vina_pose`) | [Original reference score and software controls](../docs/reference/screen-inputs.md#vina-archived-reference) |
| BindingDB ExtraTrees regressor (`bindingdb_forest`) | [Two archived comparisons and earlier measurements](../docs/reference/screen-inputs.md#archived-extratrees-bsep-similarities) · Chemprop remains separate. |
| Canagliflozin reference control (`canagliflozin_pbpk`) | [Both reference reports, selection records and model information](../docs/reference/screen-inputs.md#canagliflozin-gut-liver-and-kidney-reference-control) |
| CellProfiler regional DAB staining (`cellprofiler`) | [Archived controls and original measurements](../docs/reference/screen-inputs.md#cellprofiler-archived-evidence) |
| DeepSP formulation descriptors (`deepsp`) | [Shared descriptor data and existing records](../docs/reference/screen-inputs.md#deepsp-and-deepviscosity-archived-examples) |
| DeepViscosity (`deepviscosity`) | [Unscored probabilities and model flags](../docs/reference/screen-inputs.md#deepsp-and-deepviscosity-archived-examples) |
| fLPS 2.0 (`flps`) | [Verification log, release discrepancies and archived selection records](../docs/local-screen-verification.md#verification-log) · Verification remains unresolved. |
| GtoPdb secondary pharmacology (`gtopdb`) | [Original identifier counts and separate similarity result](../docs/reference/screen-inputs.md#archived-gtopdb-identifier-counts) · Shared reference data remain intact. |
| Human Protein Atlas plasma abundance (`hpa`) | [Comparison groups](../docs/reference/screen-inputs.md#human-protein-atlas-comparison-groups) · `plasma_fold` and the `plasma_abundance` target lookup retain their settings. |
| OcularToxicityQSAR (`ocular_toxicity_qsar`) | [Reference audit](../docs/local-screen-verification.md#ocular-reference-audit) · All original comparisons and untested records retain their status. |
| OpenAntigens human target evidence (`openantigens`) | [Reference records and saved selection results](../docs/reference/screen-inputs.md#openantigens-human-target-evidence) |
| P2Rank receptor binding pockets (`p2rank`) | [Archived results and shared receptor maps](../docs/reference/screen-inputs.md#p2rank-receptor-pockets) · A map gives no verdict on an individual ligand. |
| Peptide red-cell assay reader (`peptide_rbc_evidence`) | [Supplied evidence and provenance](../docs/reference/screen-inputs.md#therapeutic-peptide-red-cell-assay-evidence) |
| PK-Sim whole-body exposure (`pksim`) | [Archived profiles](../docs/reference/screen-inputs.md#pk-sim-archived-control) · Model registrations and other exposure screens remain in place. |
| pmx completed work and BAR result reader (`pmx`) | [Three saved water reports and file checks](../docs/reference/screen-inputs.md#pmx-archived-reports) · OpenFE and AlchemTest remain separate. |
| PRODIGY supplied protein-pair estimate (`prodigy_affinity`) | [Archived result and input controls](../docs/reference/screen-inputs.md#prodigy-archived-reference) · The separate benchmark records remain intact. |
| ProLIF typed interactions (`prolif`) | [Two public pose records](../docs/reference/screen-inputs.md#prolif-archived-examples) · Shared ProLIF code and the geometric fingerprint screen remain available. |
| PROPKA structure-conditioned pKa (`propka`) | [Public controls and original complete or partial statuses](../docs/reference/screen-inputs.md#reading-a-partial-propka-result) · Other pKa methods remain unchanged. |
| P-SEA secondary structure (`psea`) | [Unscored helix, sheet and loop fractions](../reports/screening-signals-batches-01-08.md) · The structure viewer still uses P-SEA. |
| Sequence diversity (`sequence_diversity`) | [Archived batch measurements](../docs/reference/screen-inputs.md#sequence-diversity-archived-batches) · The shared design diversity report remains available. |
| STRING physical network lookup (`string_network`) | [Two archived counts](../docs/reference/screen-inputs.md#string-archived-examples) · The `plasma_hub` target check keeps its caller-supplied limit. |
