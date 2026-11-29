"""Offline evidence for interpreting the endpoint reported by a screening method."""

from __future__ import annotations

import sys
from dataclasses import dataclass, field, replace


@dataclass(frozen=True)
class Evidence:
    status: str
    summary: str
    interpretation: str
    source: str = ""
    basis: str = field(kw_only=True, default="Unspecified evidence basis")

    def as_record(self) -> dict[str, str]:
        record = {
            "status": self.status,
            "basis": self.basis,
            "summary": self.summary,
            "interpretation": self.interpretation,
        }
        if self.source:
            record["source"] = self.source
        return record


def _bindingdb_benchmark(backend: str) -> Evidence | None:
    """Use the evaluation saved alongside the installed estimator without loading it."""
    try:
        from rfproteina.disease import ligand_regressor
    except (ImportError, OSError):
        return None
    try:
        _, manifest, actual = ligand_regressor.regressor_manifest(ligand_regressor.default_model_dir(backend))
    except (OSError, ValueError, RuntimeError, ligand_regressor.RegressorUnavailableError):
        return None
    if actual != backend:
        return None
    estimates = []
    missing = []
    for axis, label in (("nav1_5", "NaV1.5"), ("bcrp", "BCRP"), ("bsep", "BSEP")):
        score = manifest["axes"].get(axis, {}).get("score")
        if isinstance(score, dict) and score.get("axis") == axis and score.get("backend") == backend:
            error = score.get("rmse_log10")
            rows = score.get("test_rows")
            splits = score.get("replicates")
            if (
                type(error) in (float, int) and 0 <= error <= sys.float_info.max
                and type(rows) is int and type(splits) is int and 1 <= splits <= rows <= sys.maxsize
            ):
                split_label = "scaffold split" if splits == 1 else "scaffold splits"
                estimates.append(f"{label} {error:.3g} ({rows:,} test rows, {splits} {split_label})")
                continue
        missing.append(label)
    if not estimates:
        return None
    summary = "The local model manifest reports held-out RMSE in log10(nM). " + ", ".join(estimates) + "."
    if missing:
        summary += " No verified estimate for " + ", ".join(missing) + "."
    return Evidence(
        "local_benchmark", summary,
        "Test rows are pooled across splits and may include the same compound more than once. "
        "A difference of one log10 unit is tenfold in concentration. Confirm close predictions with a matched "
        "assay on that target before choosing a lead.",
        basis="Held-out scaffolds from local model evaluation",
    )


def for_method(key: str, operation: str, *, installed: bool = True) -> dict[str, str]:
    """Historical measurements can come from a different release than today's local producer."""
    evidence = _METHODS.get(key)
    if key == "toxscan_fingerprint_ames" and installed and operation == "compute":
        from rfproteina.disease import toxscan_ames_model

        metrics = toxscan_ames_model.benchmark()
        if metrics is not None:
            evidence = Evidence(
                "local_benchmark",
                f"The installed fingerprint model scored AUROC {metrics['roc_auc']:.3f} and "
                f"{metrics['accuracy']:.1%} accuracy at 0.5 on {metrics['n_test']:,} held-out Ames structures "
                f"({metrics['test_positives']:,} positive and {metrics['test_negatives']:,} negative). "
                f"{metrics['test_fingerprint_seen_in_train']:,} test structures shared a training fingerprint.",
                f"At 0.5 the model identified {metrics['tp'] / metrics['test_positives']:.1%} of positives and "
                f"{metrics['tn'] / metrics['test_negatives']:.1%} of negatives. Calling every compound positive "
                f"would score {metrics['test_positives'] / metrics['n_test']:.1%} accuracy. Use this score to "
                "prioritize confirmatory Ames testing.",
                basis="Held-out Ames structures from the released ToxScan test partition",
            )
    if operation == "compute" and installed and key in {"bindingdb_forest", "bindingdb_chemprop"}:
        evidence = _bindingdb_benchmark("forest" if key == "bindingdb_forest" else "chemprop") or evidence
    if evidence is None:
        evidence = Evidence(
            "not_verified", "A validation estimate for this method and endpoint has not been verified.",
            "Check this method against reference samples with known results before relying on it to select candidates.",
            basis="Validation estimate unavailable",
        )
    if operation == "recorded_evidence" and evidence.status == "published_benchmark":
        evidence = replace(evidence, summary=evidence.summary + " Check the producer version on the saved observation.")
    return evidence.as_record()


_METHODS = {
    "toxscan_fingerprint_ames": Evidence(
        "not_verified", "Install a verified local fit to display its held-out Ames accuracy and AUROC.",
        "This single-endpoint adaptation uses the study's fingerprint branch. The full model's published "
        "accuracy applies to a different predictor.", basis="Local fit required",
    ),
    "badapple2": Evidence(
        "source_evidence",
        "Badapple 2 drew on 906 NIH screening assays. Its scaffold pScores use compounds tested in at least "
        "50 assays. These counts describe coverage. A candidate-specific accuracy estimate is unavailable.",
        "A high pScore can justify an orthogonal counterscreen for a cyclic lead. Read the active and tested "
        "counts for its scaffold. Zero is a reported low score. An absent or unscored scaffold leaves the "
        "question unresolved.",
        "https://chiltepin.health.unm.edu/badapple2/about.html",
        basis="Historical PubChem assay coverage by scaffold",
    ),
    "metfrag": Evidence(
        "published_benchmark",
        "Using fragmentation alone against PubChem, MetFrag 2.2 ranked the correct structure first for 30 of "
        "473 merged spectra. The local 2.6.11 screen compares a user-supplied shortlist of protonated candidates.",
        "Use the explained peaks to choose reference standards for follow-up. Multiple labels for the same "
        "molecule represent one possible assignment. Different isomers can share the top score. Confirm identity "
        "against a standard under matched analytical conditions.",
        "https://doi.org/10.1186/s13321-016-0115-9",
        basis="Earlier release tested on reference spectra against PubChem",
    ),
    "fastsolv": Evidence(
        "published_benchmark",
        "For held-out solutes, the FASTPROP model underlying fastsolv had RMSE of 0.83 on SolProp and 0.95 on "
        "Leeds in log10(mol/L). Respectively, 78.1% and 73.8% were within tenfold of measured solubility. "
        "The authors reported those figures for the model before forming the four-model ensemble used here.",
        "Use large predicted differences to prioritize pure organic solvent and temperature conditions. Measure "
        "saturation solubility for close choices using the intended solid form. The four-model spread has no "
        "calibrated prediction-interval coverage.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC12365040/",
        basis="Experimental solubility benchmarks with held-out solutes",
    ),
    "jazzy": Evidence(
        "published_benchmark",
        "On 3,313 compounds in the external Guthrie set, the authors reported mean absolute error of 5.89 kJ/mol "
        "and RMSE of 9.19 kJ/mol for total hydration free energy. These errors apply only to hydration energy.",
        "Use the estimates to compare gas-to-water transfer for related neutral molecular forms. Close "
        "predictions warrant a measured hydration reference. The donor and acceptor descriptors have their "
        "own scales, and solid solubility requires a separate measurement.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10011384/",
        basis="External experimental hydration free energies",
    ),
    "crest": Evidence(
        "reference_dependent",
        "The CREST 3.0.2 quick search samples gas-phase conformers with GFN2-xTB. A recovery rate against "
        "measured solution or bound conformations has not been established for this reduced search.",
        "Use distinct geometries as starting structures. Relative energies in kcal/mol compare conformers of "
        "the same molecular form in this run. Solution populations and the bound pose require separate evidence.",
        "https://crest-lab.github.io/crest-docs/page/documentation/keywords.html",
        basis="Reduced conformer search with no verified experimental recovery rate",
    ),
    "espsim": Evidence(
        "published_benchmark",
        "Across about 3,000 neutral molecules, the mean Carbó similarity was 0.78 when the authors compared "
        "each molecule's own Gasteiger and quantum-derived RESP electrostatic potentials.",
        "Use the two scores to inspect where prealigned ligands differ in shape or electrostatics. The study "
        "compared charge models on identical molecules. It supplies neither a ligand-pair cutoff nor an "
        "estimate of binding probability.",
        "https://doi.org/10.1021/acs.jcim.1c01535",
        basis="Agreement between charge models on the same molecule",
    ),
    "propka": Evidence(
        "published_benchmark",
        "The original PROPKA3 study reported RMS deviations from measured pKa of 0.79 units for Asp and Glu, "
        "0.75 for Tyr, 0.65 for Lys and 1.00 for His. These protein residue results do not validate bound-ligand "
        "groups or independently benchmark the local 3.5.1 release.",
        "When a group pKa is close to the assay pH, an error of this size can change which protonation state "
        "predominates. Use the structure to choose sites and pH values for titration, and review incomplete "
        "or coupled groups before interpreting a shift.",
        "https://pubmed.ncbi.nlm.nih.gov/26596171/",
        basis="Published comparison with measured protein residue pKa",
    ),
    "p2rank": Evidence(
        "published_benchmark",
        "On COACH420 and HOLO4K ligand-bound experimental structures, top-n pocket recovery was 71.6% and "
        "72.7% with the default model, and 71.2% and 72.1% without B-factors. The study used the number of "
        "ligands for n and counted a center within 4 Å of a ligand atom as a hit.",
        "Use the centers and residue IDs to choose receptor sites to examine. This benchmark measures site "
        "localization on experimental structures. It gives no candidate binding probability or accuracy "
        "estimate for a predicted receptor.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10353840/",
        basis="Pocket localization on two experimental structure sets",
    ),
    "openantigens": Evidence(
        "source_evidence",
        "The November 1, 2026 human index covers 5,328 cell-surface and secreted targets. This is coverage of "
        "topology and structural annotations. Candidate binding and tissue staining were not scored.",
        "Use the target accession and topology to choose how to present the target in a binding assay. To "
        "assess tissue cross-reactivity, compare candidate and control staining on a human tissue panel.",
        "https://openantigens.org/portal_metadata.json",
        basis="Release-specific human target index coverage",
    ),
    "dimorphite_dl": Evidence(
        "published_benchmark",
        "At pH 6.4 to 8.4 and precision factor 1.0, Dimorphite-DL v1.0 returned exactly the expected "
        "states for 58.8% of its reference compounds, excess states for 40.2% and incorrect states for 0.9%. "
        "This study did not test the configured v2.1.0 release.",
        "Use the returned states as alternatives for the assay pH. Their presence in the list gives no "
        "population fractions. If the dominant state matters to the decision, check experimental ionization data.",
        "https://doi.org/10.1186/s13321-019-0336-9",
        basis="Rule evaluation on the original development data",
    ),
    "qupkake": Evidence(
        "published_benchmark",
        "On five external experimental sets, the authors reported microscopic pKa RMSE of 0.5 to 0.8 pKa units. "
        "Error depends on the ionization site and chemical series.",
        "Near the planned assay pH, an error of this size can change which protonation state appears more abundant. "
        "Use the estimate to choose pH values to test. Measure pKa when that choice changes the experiment.",
        "https://doi.org/10.1021/acs.jctc.4c00328",
        basis="External experimental test sets",
    ),
    "sygma": Evidence(
        "published_benchmark",
        "The published rules recovered 68% of observed metabolites on an independent test set, with 30% of observed "
        "metabolites among the top three predictions. Recovery depends on the enumeration settings.",
        "Use the list to nominate compounds to look for by mass spectrometry. The study missed observed products, "
        "so keep the analytical search open to unexpected metabolites.",
        "https://doi.org/10.1002/cmdc.200700312",
        basis="Independent test of metabolite recovery",
    ),
    "prodigy_affinity": Evidence(
        "published_benchmark",
        "On the full 81-complex development set, Pearson r was 0.73 and binding free-energy RMSE "
        "was 1.89 kcal/mol against experiment.",
        "Small predicted affinity differences are difficult to resolve at this error scale. Prioritize a direct "
        "binding measurement when choosing between closely scored protein pairs.",
        "https://wenmr.science.uu.nl/prodigy/method",
        basis="Development-set fit",
    ),
    "toxscan": Evidence(
        "published_benchmark",
        "The authors reported an AUROC of 0.879 for Ames mutagenicity, 0.775 for carcinogenicity and 0.671 for "
        "the hERG IC50 cutoff of 10 micromolar (Supplementary Table S1).",
        "The study model separated positives from negatives better for Ames than for that hERG cutoff. "
        "Each reported classification includes its own test-set accuracy and AUROC. Use the applicable assay "
        "to confirm a call. The export omits checkpoint identity.",
        "https://doi.org/10.1021/acs.est.5c04614.s001",
        basis="Endpoint-specific performance on the authors' test data",
    ),
    "cypstrate": Evidence(
        "published_benchmark",
        "Matthews correlation across nine CYP isoforms ranged from 0.37 to 0.81 in best-performance mode "
        "with abstentions and from 0.32 to 0.70 in full-coverage mode on a stratified 20% holdout.",
        "Matthews correlation summarizes agreement across both classes. Reliability varied by enzyme. Use a call "
        "to nominate an isoform for a metabolism assay and keep abstentions unresolved.",
        "https://doi.org/10.3390/molecules26154678",
        basis="Internal holdout by compound",
    ),
    "bayesherg": Evidence(
        "published_benchmark",
        "On external set 1 (44 compounds, hERG IC50 cutoff 10 µM), the model identified 25 of 30 blockers "
        "(83.3% sensitivity) and 12 of 14 nonblockers (85.7% specificity).",
        "Five known blockers were missed in this small panel. A flag can prioritize patch-clamp testing, "
        "and a low score leaves residual uncertainty about channel blockade.",
        "https://doi.org/10.1093/bib/bbac211",
        basis="External hERG blocker classification test",
    ),
    "delphi_psr": Evidence(
        "published_benchmark",
        "The provider reports mean ROC AUC 0.8821 (SD 0.0312) in internal 10-fold validation of the one-hot PSR "
        "model on IPI paired antibodies. This measures discrimination on the polyreactivity assay.",
        "Higher scores favor passing the provider's PSR filter (lower polyreactivity). A low score can "
        "prioritize an antibody for a confirmatory polyreactivity assay. Calibration on new antibodies is unverified.",
        "https://github.com/proteininnovation/delphi/blob/f3ce7ff9f87c673dd7ad4677d142edf9166d5e81/"
        "config/model_registry.yaml#L209-L223",
        basis="Internal cross-validation",
    ),
    "ligand_caco2": Evidence(
        "published_benchmark",
        "On external NMMPDB macrocycles, the published baseline GNN-MTL had Spearman correlation 0.40 for permeability "
        "and 0.19 for efflux ratio. The released Chemprop 2.1 weights were retrained. Their exact performance "
        "on this set is unverified.",
        "On this external set, permeability rankings tracked measurements modestly and efflux rankings weakly. "
        "Use the results to nominate compounds for a bidirectional Caco-2 assay. Small score differences are "
        "a poor basis for dropping a lead.",
        "https://doi.org/10.1021/acsomega.5c04861.s001",
        basis="External test of an earlier model",
    ),
    "spyrmsd": Evidence(
        "published_benchmark",
        "On 40,439 redocked poses, fixed-frame symmetry-corrected RMSD differed from Open Babel by at most "
        "0.00005 Å. This measures agreement between calculations. Pose recovery still depends on the reference.",
        "For a redocking control, a large displacement is unlikely to arise from rounding in the RMSD code. "
        "Check the receptor alignment and experimental pose before interpreting a docking failure.",
        "https://doi.org/10.1186/s13321-020-00455-2",
        basis="Agreement between implementations",
    ),
    "protein_sol": Evidence(
        "published_benchmark",
        "The authors reported correlation 0.621 with measured E. coli cell-free expression solubility on the "
        "data used to fit the model. Error for a new therapeutic protein or formulation is unverified.",
        "Use the score to plan a soluble-expression check. For a new host, buffer or formulation, compare with "
        "measured soluble yield under those conditions.",
        "https://doi.org/10.1093/bioinformatics/btx345",
        basis="Development-set fit",
    ),
    "cellprofiler": Evidence(
        "reference_dependent",
        "The screen subtracts mean DAB intensity in a masked negative-control field from the candidate field. "
        "Use repeat fields and matched staining controls to estimate variability. Diagnostic accuracy is unverified.",
        "Use the signed difference to choose regions for pathologist review. Inspect the masks and control slides "
        "for that specimen. For chip images, assessing a treatment effect also requires a biological comparator.",
        "https://cellprofiler-manual.s3.amazonaws.com/CPmanual/UnmixColors.html",
        basis="Paired tissue or chip fields with matched staining controls",
    ),
    "epa_httk": Evidence(
        "published_benchmark",
        "An earlier HTTK study of 74 drugs and 11 environmental chemicals reported R² about 0.34 against human "
        "steady-state concentrations inferred at 1 mg/kg/day. The current simulation's population percentiles "
        "describe variability across adults. Their coverage of observed concentrations is unverified.",
        "The historical agreement was limited. Use modeled exposure to prioritize PK follow-up. If a safety "
        "margin depends on the concentration, obtain compound-specific exposure measurements.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC4560038/",
        basis="Human exposure comparison for an earlier model",
    ),
    "canagliflozin_pbpk": Evidence(
        "reference_dependent",
        "The authors used 22 clinical studies for calibration and evaluation. For the 188 mg reference, local "
        "release 0.8.0 predicted 30.4% urinary and 57.6% fecal recovery at seven days. The study means were "
        "32.5% and 60.4% in six participants.",
        "This comparison checks a study used in model development. Compare chip concentrations at matching time "
        "points and measure tissue injury separately. The authors also reported overprediction of the effect of "
        "hepatic impairment on parent exposure in the one available study with plasma profiles.",
        "https://doi.org/10.20944/preprints202601.2095.v1",
        basis="Clinical pharmacokinetic calibration and evaluation for one reference drug",
    ),
    "pksim": Evidence(
        "reference_dependent",
        "Peak concentration is the highest value on the exported time grid. AUC integrates the sampled interval. "
        "Exposure error requires observed concentrations for the same analyte, dosing regimen and compartment.",
        "Match sampling times and units when comparing a simulated profile with plasma, tissue or chip data. "
        "A coarse time grid can miss a peak. Assess organ injury with a separate injury measurement.",
        "https://docs.open-systems-pharmacology.org/working-with-pk-sim/pk-sim-documentation/pk-sim-simulations",
        basis="Concentration-time profile from one configured human PBPK simulation",
    ),
    "scscore": Evidence(
        "published_benchmark",
        "The 1024-bit Boolean model scored the product above its reactant on 90.8% of held-out reaction pairs "
        "(Table S4). This tests relative complexity. Route feasibility requires separate evidence.",
        "Use relative complexity to break ties between otherwise comparable molecules before chemistry review. "
        "Check the actual route, starting materials and procurement costs before committing to synthesis.",
        "https://doi.org/10.1021/acs.jcim.7b00622.s001",
        basis="Held-out reaction ordering",
    ),
    "molprobity_geometry": Evidence(
        "reference_dependent",
        "Clash counts and torsion outlier rates describe these coordinates against reference geometry. Their "
        "percentiles depend on the reference set and do not estimate the probability of a correct structure.",
        "Inspect flagged residues against the coordinates and available density before using an apparent "
        "contact to interpret binding.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5734394/",
        basis="Experimental reference geometry",
    ),
    "tnp_profile": Evidence(
        "reference_dependent",
        "The published flag ranges were calibrated on 36 clinical-stage VHHs. Patch scores depend on the "
        "modeled structure. Accuracy for predicting a particular developability assay is unverified.",
        "Use an unusual patch score to choose a formulation or developability assay. Recheck the modeled "
        "surface before treating a borderline flag as reproducible.",
        "https://doi.org/10.1038/s42003-026-09594-y",
        basis="Calibration on a clinical-stage reference panel",
    ),
    "vina_pose": Evidence(
        "reference_dependent",
        "This operation scores one supplied pose. Assess affinity error with matched experimental binding data "
        "and the same receptor preparation. Redocking success rates measure a different task.",
        "Use the score to investigate a prepared binding pose. Check apparent affinity differences with a "
        "binding assay using the nominated target.",
        "https://doi.org/10.1002/jcc.21334",
        basis="Fixed-pose scoring function",
    ),
    "ligand_alerts": Evidence(
        "reference_dependent",
        "A hit identifies a catalogue motif in the supplied molecular graph. Assay-specific positive controls "
        "and counter-screens are needed to estimate how often a flagged compound interferes.",
        "A motif suggests which control to include, such as an orthogonal readout. Retain the compound for "
        "review until the assay establishes whether interference occurred.",
        "https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures",
        basis="Substructure rule match",
    ),
    "peptide_rbc_evidence": Evidence(
        "source_evidence",
        "The reader reports each measured hemolysis percentage at its recorded concentration and exposure time "
        "when the source accepted the assay controls. Replicate observations remain separate.",
        "Compare a formulation with observations from the same species and matrix, such as human washed red cells. "
        "Check replicate spread and test the intended formulation before drawing a blood-compatibility conclusion.",
        basis="Formulation-specific red-cell assay observations",
    ),
    "solubility": Evidence(
        "source_evidence",
        "Each row carries the producer's solubility or aggregation score, method and source. Scores from "
        "different methods can use different scales.",
        "Check how the original method defines its score. Measure solubility in the intended formulation "
        "before using it to choose a dosing concentration.",
        basis="Supplied solubility or aggregation study",
    ),
    "toxicology_table": Evidence(
        "source_evidence",
        "Review each assay's concentration in nM and its qualifier. An inequality can resolve a panel cutoff "
        "only when every concentration allowed by the bound falls on the same side.",
        "Preserve each assay's endpoint and cutoff when planning a repeat. If the bound spans the cutoff, "
        "obtain a measurement that resolves it. Check the original assay report for exposure time and precision.",
        basis="Reported assay concentrations and bounds",
    ),
}

_ADMET_RELEASE = "https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv"
for _key, (_summary, _interpretation) in {
    "ligand_solubility": (
        "On the upstream AqSolDB task, ADMET-AI v2.0.1 reports R² 0.817 and mean absolute error "
        "0.692 log10(mol/L).",
        "A difference of 0.692 log units is about fivefold in concentration. Use the estimate to set a dilution "
        "range, then measure solubility in the intended buffer and molecular form.",
    ),
    "ligand_ames": (
        "On the upstream Ames mutagenicity task, ADMET-AI v2.0.1 reports ROC AUC 0.882 and average precision 0.896.",
        "The model ranked assay-positive compounds above negatives fairly often in this dataset. A higher score "
        "can prioritize bacterial reverse-mutation testing. Individual risk needs assay evidence.",
    ),
    "ligand_microsomal_clearance": (
        "On the upstream AstraZeneca human microsomal clearance task, ADMET-AI v2.0.1 reports R² 0.277 and "
        "mean absolute error 26.74 µL/min/mg.",
        "The model explains a limited share of the variation. If predicted differences between compounds are "
        "near that error scale, measure microsomal stability before choosing a lead.",
    ),
    "ligand_dili": (
        "On the upstream DILI classification task, ADMET-AI v2.0.1 reports ROC AUC 0.881 and average precision 0.878.",
        "Use the relative score to prioritize liver-safety follow-up for systemically exposed leads. The "
        "benchmark gives no individual patient's probability of liver injury.",
    ),
}.items():
    _METHODS[_key] = Evidence(
        "published_benchmark", _summary, _interpretation, _ADMET_RELEASE,
        basis="Upstream holdout tests, averaged across model replicates",
    )

# These are computations with an observable reference, or readings from the original
# assay. Their error is defined by that reference, measurement or experimental setting.
def _group(keys: str, status: str, basis: str, summary: str, interpretation: str) -> None:
    evidence = Evidence(status, summary, interpretation, basis=basis)
    for key in keys.split():
        _METHODS[key] = evidence


_group(
    "octant", "source_evidence", "Measured CYP3A4 inhibition for an exact compound match",
    "Octant matches the full InChIKey and summarizes CYP3A4 inhibition as the median IC50 in nM "
    "after converting the source pIC50 readings. The number of readings gives no estimate of their spread.",
    "Use a matching IC50 to choose concentrations for a CYP3A4 inhibition assay. Whether the enzyme metabolizes "
    "the compound and how rapidly the compound clears require separate measurements.",
)
_group(
    "chembl_panel", "source_evidence", "ChEMBL measurements grouped by assay and endpoint",
    "Medians summarize determinate nM values within the same ChEMBL assay and endpoint. "
    "Bounded readings are counted separately. Precision depends on the original assay.",
    "Check the activity records and repeat the relevant assay when testing a liability. A missing determinate "
    "value leaves that target's activity unresolved.",
)
_group(
    "bindingdb_exact", "source_evidence", "BindingDB measurements for the full InChIKey",
    "Determinate nM values from matching records are summarized by endpoint, curation and available study source. "
    "Bounded readings are excluded from each median.",
    "Check the target preparation and endpoint before choosing a follow-up concentration. Keep IC50 and binding "
    "affinity readings separate when comparing observations across studies.",
)
_group(
    "hpa", "source_evidence", "Reference plasma abundance",
    "The recorded concentration describes the target protein in plasma. Variation across donors or assays "
    "must be checked in the original source.",
    "Use the concentration to plan a soluble-target assay in plasma. Tissue binding needs separate evidence.",
)
_group(
    "plasma_fold", "source_evidence", "Disease versus control comparison",
    "This summarizes the magnitude of a target's plasma abundance difference. An increase and a decrease "
    "can have the same fold-change magnitude.",
    "Inspect the original direction, comparator and concentration before choosing an experimental exposure.",
)
_group(
    "string_network", "source_evidence",
    "Count of distinct STRING physical-network partners at a combined-score floor of 700",
    "The degree counts distinct partner proteins STRING returns for one human identifier on its physical network, "
    "requested at a combined-score floor of 700, STRING's published high-confidence band. Duplicate rows and self "
    "links do not raise it. No held-out error against measured interactions is established, and no absolute "
    "degree makes a protein a hub: the distributional definition, the top quantile of a whole network's own "
    "degrees after Han et al., Nature 430:88-93 (2004), needs the whole network.",
    "The degree counts recorded partners for an accession or a bare gene symbol, not what inhibiting the target "
    "would move. Zero partners and an identifier STRING could not map return the same empty list, so a zero never "
    "clears, and a response at the 2000-row cap is a censored floor. Read the recorded network, score floor and "
    "any release, then confirm a suspected hub with a direct interaction measurement.",
)
_group(
    "uniref", "source_evidence",
    "Count of other reviewed human proteins in the target's UniRef50 cluster",
    "UniProt is asked for the cluster holding the input accession at identity 0.5, UniProt's own 50 per cent "
    "clustering after Suzek et al., Bioinformatics 31:926-932 (2015), then for that cluster's reviewed human "
    "members, listed up to 25. The measurement is the count of members other than the target, stamped units "
    "human_cluster_members, not a percent. An accession is required. No cross-reactivity rate is established for "
    "membership, and zero others is recorded as not evidence rather than a clear.",
    "One or more other members is positive evidence of a family a binder could cross-react with; an empty list is "
    "not evidence of absence, since clusters form around a representative: KRAS and EGFR return as singletons. A "
    "listing that reaches 25 reports its size as truncated; one missing the target is incomplete. Neither is a "
    "small family. Read the cluster id and member names, then test binding against those relatives.",
)
_group(
    "ensembl_paralog", "source_evidence",
    "Highest directional percent identity of the closest Ensembl Compara human paralog",
    "Ensembl Compara's REST homology endpoint is asked for one gene symbol, resolved from the accession at "
    "UniProtKB, with type paralogues and target_taxon 9606. The recorded measurement is the percent identity of "
    "the single closest human paralog, 0 to 100, taken as the larger of the pair's two directional values: ERBB2 "
    "and EGFR are 50.7 per cent over EGFR and 48.9 over ERBB2. It is whole-alignment identity, and no cross- "
    "reactivity cut is published for it.",
    "The lookup runs only for a UniRef50 singleton, and only once a caller names an identity cut. The count of "
    "paralogs is never judged: ERBB2 has 53 at a median 17.4 per cent. A record with fewer scored identities than "
    "homologies examined is withheld as incomplete, not cleared. Inspect the closest paralog's residues at the "
    "intended epitope, then counter-screen binding against that protein before trusting a clear.",
)
_group(
    "cath_s95", "source_evidence",
    "Foldseek match against the CATH S95 v4.4.0 domain list and the authors' S95 index",
    "Foldseek searches the chain of interest against the CATH S95 v4.4.0 index of 73,535 declared domains and "
    "reads the best-graded hit's four-level code from CathDomainList.S95.v4.4.0; a matched target absent from "
    "that list raises rather than being guessed. Domain-annotation-pipeline cuts on E-value, the shorter-to- "
    "longer length ratio and the larger chain-normalised TM-score set the depth: H transfers the superfamily, T "
    "only the topology, N no code. A control reproduced the authors' reader on 1UBQ; no held-out accuracy for a "
    "designed chain exists.",
    "The code is a label transferred from one matched domain, not a measurement of this chain, and the grade "
    "bounds how much of it was earned: reading an N or T row as a superfamily asserts a depth the search never "
    "supported. Inspect the named target domain with its E-value and query and target coverage, then confirm the "
    "fold by structure determination or a function assay for that superfamily.",
)
_group(
    "foldseek_search", "source_evidence",
    "Best Foldseek TM-score against an operator-fetched PDB or AlphaFold database",
    "Foldseek easy-search runs the design structures against an operator-fetched PDB or AlphaFold database in its "
    "TM-score alignment mode, and the axis keeps the best match's TM-score, the larger of its two chain "
    "normalisations, on a 0-to-1 scale. At or above 0.5 the design reads as a known fold, below it as novel; the "
    "0.5 is cited from Xu and Zhang 2010, applied inclusively where the paper is strict. The 1e6 E-value ceiling "
    "is uncalibrated and no held-out error is established.",
    "Which chain answered decides the meaning: in a binder-target file the target matches its own deposited "
    "entry, so a complex read 0.969 as a known fold while saying nothing about the binder. An empty result is "
    "recorded untested rather than novel, because a query Foldseek cannot parse is dropped silently. Check which "
    "entry answered and both normalisations, then search the chain of interest alone.",
)
_group(
    "mmseqs", "source_evidence",
    "Best MMseqs2 local alignment against the UniProt human reference proteome",
    "MMseqs2 easy-search aligns each design sequence against the UniProt human reference proteome FASTA at the "
    "most sensitive preset, and the axis records the strongest off-target hit by bit score: its sequence identity "
    "as a fraction from 0 to 1, coverage taken as the smaller of the query and target fractions, E-value and bit "
    "score. The 0.5 identity, 0.5 coverage and 1e-3 E-value gates are this program's uncalibrated defaults; no "
    "published cross-reactivity identity cut stands behind them.",
    "This sees graded similarity the exact nine-mer proteome axis cannot, though a long partial match must still "
    "clear the coverage gate to be reported, and a design with no qualifying hit records 0.0 rather than a "
    "measured identity. A design whose intended target is human tops the list itself, so check whether a top hit "
    "was excluded. Confirm a qualifying off-target by a binding assay against that protein.",
)
_group(
    "posebusters", "reference_dependent",
    "Named pass or fail results from the installed PoseBusters molecule-mode checklist",
    "Twelve named boolean checks run per ligand in molecule mode, among them sanitization, radicals, bond lengths "
    "and angles, internal steric clash, ring flatness, double-bond flatness and internal energy. The nominated- "
    "SDF path records the whole boolean table for one nominated ligand; the metrics path publishes per-check pass "
    "rates and ligand counts, and its per-ligand verdict excludes all_atoms_connected and inchi_convertible by "
    "default. Each rule is a definition, with no held-out error.",
    "A failure names one broken rule and not an inactive molecule, and a pass says nothing about placement: "
    "molecule mode runs no protein distance or volume-overlap test, so a clean ligand can still overlap the "
    "protein. An unreadable pose or a five-second metrics timeout is a named blocker, never a pass. Read the "
    "failing check names, then add the receptor and run the dock-mode checks.",
)
_group(
    "stereochemistry", "reference_dependent",
    "Fraction of a matched reference's stereogenic centers and double bonds reproduced",
    "Three means on [0, 1], despite the percent in their names: the fractions of tetrahedral centers, non- "
    "tetrahedral centers and stereogenic double bonds whose geometry matches a reference of identical atom "
    "identity and order, masked to ligand atoms. A center is correct when its best-fitting labeling of the ideal "
    "polyhedron is among those within 0.05 unit-vector rmsd of the reference's own best fit. This is a "
    "definition, with no held-out error.",
    "A value below one means some centers took a configuration the reference did not, and nothing more: it "
    "compares template labelings against the supplied reference, never assigns R or S, and scores only centers "
    "the annotation tagged as stereogenic. Unsupported geometries and near-orthogonal double bonds are dropped, "
    "not failed. Read the per-category fractions, then confirm the intended isomer with a chiral separation "
    "against a measured standard.",
)
_group(
    "ccd_geometry", "reference_dependent",
    "Relative deviation of intra-residue bonds from a Chemical Component Dictionary template",
    "For every bond inside one residue, the absolute difference from that component's CCD ideal length divided by "
    "the ideal: a dimensionless ratio, not Angstroms, reported as a mean with measured and total bond counts for "
    "organic-organic, metal-organic and metal-metal bonds. The reference is the idealized pdbx geometry of the "
    "component, with model and RDKit-ideal coordinates as fallbacks. The code sets no pass band and no held-out "
    "error.",
    "A raised mean says bonds inside a residue disagree with its component template, and a mismatched template "
    "reads the same way. Bonds absent from the CCD entry are skipped, so measured below total is coverage and not "
    "cleanliness, and nothing between residues is read, leaving peptide bonds and disulfides invisible. Compare "
    "each type's measured and total counts, then re-measure the residue's bonds against a solved structure of "
    "that component.",
)
_group(
    "clashes", "reference_dependent",
    "Non-bonded atom pairs within 1.5 angstrom over the whole supplied complex",
    "The fraction of all atoms in the parsed structure with a non-bonded partner closer than 1.5 angstrom, "
    "reported overall and in five categories split by same or different residue and by polymer or ligand atoms. "
    "Bonded pairs and pairs of two fixed-input atoms are excluded; the denominator is every atom, target "
    "included. Generation configs cut the polymer-ligand category at zero on ligand-bearing runs. This screen "
    "sets no cut and has no held-out error against an experimental structure.",
    "A fraction is not a probability that the model is wrong. One misplaced side chain raises it and a large "
    "target dilutes it, so the same value means different things at different sizes. The category split separates "
    "same-residue from different-residue contacts and polymer from ligand atoms, not chain from chain. Read it, "
    "then confirm the flagged atoms with the independent MolProbity clashscore, counted per 1,000 evaluated "
    "atoms.",
)
_group(
    "bond_length", "reference_dependent",
    "Bonds exceeding the atomworks element-dependent maximum distances",
    "The fraction of bonds in the file's bond list longer than the atomworks element-dependent maximum: 1.7 "
    "angstrom when both atoms are C, H, N or O, 2.4 angstrom when both are within C, H, N, O, P and S, and 3.6 "
    "angstrom otherwise. Only over-long bonds count; a short bond and a wrong bond order pass. The screen needs "
    "finite coordinates at both ends, sets no pass band, and has no held-out error against an experimental "
    "structure.",
    "The fraction measures agreement between the coordinates and the bond list the file carries, so a mis- "
    "assigned bond flags correct geometry and a missing bond hides a stretched one. This screen asks for the "
    "overall fraction only, with no per-category split, so remeasure the flagged endpoint distances in the "
    "coordinates and check that residue's expected connectivity against its CCD definition.",
)
_group(
    "interface_geometry", "reference_dependent",
    "Numeric interface values supplied in the run's observation attachment",
    "The screen computes nothing. It reads rows attached to the run under this method ID in "
    "screening_observations.json, each carrying a candidate ID, an endpoint name, a unit and one finite numeric "
    "value, and preserves that attachment's scale and attribution. Only rows naming a candidate in the run count, "
    "and mixed or unverifiable attribution leaves the review manual. No cut is applied and a supplied value has "
    "no accuracy estimate.",
    "Nothing here fixes what an attached endpoint means, so a buried area, a contact count and a complementarity "
    "score arrive on whatever scale their producer used. The rows carry no chain names, and this repository's own "
    "Biotite interface terms sit in a separate interface_quality block, not here. Identify both partners in the "
    "producer's record, then confirm binding with a measured affinity.",
)
_group(
    "prolif", "reference_dependent",
    "ProLIF residue-pair interaction flags for one supplied pose",
    "ProLIF types one ligand pose against one protein, and this screen sums its true flags into five counts: "
    "hydrophobic, hydrogen bond, pi stacking, salt bridge and halogen. A unit is one flagged residue-pair column, "
    "with the donor and acceptor, cationic and anionic, and the two halogen roles folded together. The geometric "
    "criteria are ProLIF's own defaults, read from the pose and protonation state as supplied. No pass mark and "
    "no held-out error against a measured interaction exist here.",
    "A count says how many residue pairs the pose makes in a given way, not how strongly, and the saved record "
    "keeps the five totals rather than the pairs themselves. Changing the pose or its hydrogens can change the "
    "typing of the same ligand. Review the counts with the pose, partner and frame they came from, then test a "
    "contact you rely on by mutating that residue and measuring binding.",
)
_group(
    "geometric_fingerprint", "reference_dependent",
    "Heavy-atom proximity counts at the project's fixed distance cutoffs",
    "With ProLIF absent, or the native engine named, it counts heavy-atom pairs within fixed cutoffs in angstrom: "
    "4.5 apolar ligand carbon to any protein carbon, 3.5 N/O/F to N/O/F, 5.5 aromatic ring centroids, 4.5 "
    "charged-group pairs, 3.5 ligand Cl, Br or I to N/O/F. The protein side is amino-acid heavy atoms of model 1; "
    "salt bridges use ligand formal charges and residue identity, not a titration. Every count is a labelled "
    "geometric proxy with no pass mark or measured error.",
    "These are pair counts, not contacts: one close residue can contribute many pairs, so the totals scale with "
    "atom count and are not comparable with the residue-level ProLIF counts. Hydrogen bonds are donor-acceptor "
    "distance alone, with no angle and no hydrogen, so a count includes pairs that cannot bond. Inspect the close "
    "atom pairs in the pose, then measure binding for a mutant of the residue you credit.",
)
_group(
    "contact_surface", "reference_dependent",
    "Connolly surface dots buried against the partner chains, distance weighted",
    "Contact molecular surface after Lawrence and Colman 1993, in square angstroms: a Connolly dot surface at "
    "probe radius 1.7 angstrom, where each buried target dot's area is weighted by exp(-0.5 d squared) in the "
    "distance to the nearest buried dot of the designed chain, and summed. The screen records the target side for "
    "the named chain of interest, over heavy atoms whose radius is in the table. It has no pass band and no "
    "calibration against measured affinity.",
    "The number is an area, so it grows with interface size and says nothing about affinity or specificity; zero "
    "means no measured contact. It belongs to the chain it was taken for, since asking for the partner returns "
    "the other side's figure, and it reads every heavy atom, so a different side-chain placement changes it. "
    "Inspect the packing at the interface, then confirm with a binding titration on that pair.",
)
_group(
    "dockq", "reference_dependent",
    "DockQ v2 executable run as a subprocess against a reference complex",
    "The DockQ v2 executable scores a model complex against a reference, and this code keeps global_dockq, the "
    "0-to-1 figure the CLI prints as Total DockQ, with the authors' own bands at 0.80 high, 0.49 medium and 0.23 "
    "acceptable. Those bands are the published classification cited here to Mirabello and Wallner 2024, not an "
    "affinity estimate and not a cut set here; dockq_min has no default. dockq_sum adds the per-interface scores "
    "and can exceed 1 on a multimer.",
    "Read the band only against this reference and this chain mapping, which the tool chooses automatically "
    "unless the caller names one and records as the best mapping; a design with no native complex has no DockQ. "
    "One 0-to-1 figure spans every scored interface, so a weak one can hide inside a passing multimer. Open the "
    "per-interface fields and the recorded mapping, then confirm the pairing with a measured binding experiment.",
)
_group(
    "lddt", "reference_dependent",
    "Biotite all-atom lDDT against a ground truth structure, 15 A inclusion radius",
    "AllAtomLDDT calls Biotite's lddt over every atom of the generated structure against a supplied ground truth "
    "and reports all_atom_lddt as a fraction on 0 to 1: the share of reference interatomic distances inside a 15 "
    "Angstrom inclusion radius that the model preserves within the library's default tolerances. Subunit and atom "
    "symmetry are resolved first, up to 720 subunit assignments, and the metric runs only under the "
    "structure_prediction tag. It carries no pass band and no held-out error here.",
    "Nothing is superimposed, so the score reads local neighbourhoods rather than global placement: two correctly "
    "folded domains hinged apart keep most of their local distances. Mismatched atom counts or an empty input "
    "return not-a-number rather than a low score, and zero-occupancy reference atoms are left out. Check atom "
    "correspondence and reference coverage, then take a superimposed measure such as CA RMSD, or an experimental "
    "structure, to settle global placement.",
)
_group(
    "fnat", "reference_dependent",
    "Reference interface residue contacts recovered at the 5.0 A CAPRI cutoff",
    "A contact here is a residue pair with heavy atoms within 5.0 Angstroms, the CAPRI convention, and fnat is "
    "the fraction of the reference interface's contacts the model reproduces, on 0 to 1. Both files are read for "
    "the same two named chains, residues corresponding by chain, residue number and insertion code; fnonnat is "
    "the fraction of model contacts absent from the reference. iRMSD and LRMSD are not computed, so this is no "
    "DockQ score; fnat_min has no default.",
    "The fraction counts contacts kept, not distances, so it says nothing about how far the recovered pairs moved "
    "and nothing about chains outside the two named. A reference with no interface contacts is refused, and "
    "differing residue labels split one physical contact into an unrecovered reference contact and a non-native "
    "model one. Inspect the recovered and non-native counts, then confirm the pairing with DockQ or a measured "
    "binding experiment.",
)
_group(
    "ca_rmsd", "reference_dependent",
    "Protein CA RMSD in Angstroms to the partial-diffusion input after rigid superposition",
    "StructureComparisonMetric superimposes the generated structure onto the input over protein CA atoms and "
    "reports rmsd in Angstroms over that same selection, an unbounded distance with no pass band and no held-out "
    "error here. The reference is the partial-diffusion seed being re-noised, not an experimental native, and the "
    "metric runs only under the partial_diffusion tag. match_selected_positions requires complete, unique and "
    "finite CA positions keyed by chain, residue number and insertion code, and withholds the score otherwise.",
    "The superposition removes global motion, so this is shape change and not displacement; one root-mean-square "
    "over every matched CA position hides where the change sits and ignores sidechains, sequence and every atom "
    "off the CA trace. Inspect the aligned pair residue by residue, then choose a superposition-free score such "
    "as lDDT, or an experimental structure, to settle whether the fold itself moved.",
)
_group(
    "openfe", "reference_dependent",
    "Completed OpenFE complex and solvent legs for one directed ligand edge",
    "This reads the complex and solvent legs of one directed edge from completed OpenFE relative hybrid topology "
    "JSONs, reporting the difference of their mean repeat estimates in kcal/mol once both legs match one ligand "
    "mapping, thermodynamic setting and small-molecule force field. The edge uncertainty is the quadrature of "
    "each leg's sample standard deviation across repeats, which the docstring attributes to OpenFE 1.12 and "
    "later; one repeat leaves none. Each repeat keeps its MBAR error. No measured affinity enters this reader.",
    "The number ranks two ligands under one simulation force field and sampling protocol, so it carries that "
    "model's bias rather than an experimental difference. Repeat spread measures reproducibility of the protocol, "
    "not its accuracy, and two unlike leg pairs can cancel to the same difference. Read the per-leg repeat "
    "estimates and failed-attempt counts, then confirm the edge by measuring both ligands in one matched binding "
    "assay.",
)
_group(
    "alchemlyb", "reference_dependent",
    "alchemlyb TI fit to archived dH/dlambda samples for one alchemical stage",
    "The alchemlyb TI estimator is fitted to one stage of a completed study: a one-coordinate Parquet table of "
    "reduced dH/dlambda samples in kT with its recorded temperature, over a declared increasing lambda schedule. "
    "Each window is subsampled for autocorrelation after an optional time cut and must retain two decorrelated "
    "samples. The first-to-last free energy and its standard error are reported in kcal/mol from propagated "
    "window means, which cover this stage alone. No error against a measured transformation is established.",
    "A stage value covers only the declared lambda range, not a binding difference, and the reader never combines "
    "stages. The window table records how many samples survived decorrelation, so a thin window or a different "
    "time cut changes which samples reach the fit. Inspect those counts and extend sampling in the thinnest "
    "windows, then confirm an unexpected value against a measured free energy for the same transformation.",
)
_group(
    "pmx", "reference_dependent",
    "PyMBAR refit of one completed pmx nonequilibrium work report",
    "This refits BAR with PyMBAR from the forward and reverse integrated-work files behind one pmx nonequilibrium "
    "leg, using pmx's gas constant and the temperature printed in the report, with at least two work values per "
    "direction. The run is accepted only where the refit reproduces the printed dG and analytical error, "
    "recomputed by pmx's own work-overlap formula rather than a repeat spread. Values are kJ/mol, any reported "
    "bootstrap error is copied through unverified, and agreement is arithmetic, not experimental.",
    "The kJ/mol here is not the kcal/mol of the other two free-energy records, so a cut set on one scale cannot "
    "be read against this number. A verified value says the work files and the report agree, not that the "
    "transformation converged. Check the forward and reverse trajectory counts and the overlap of the two work "
    "distributions, then add trajectories or seek a measured value for this transformation.",
)
_group(
    "openmm", "reference_dependent", "Single-structure implicit-solvent potential energies",
    "The reported difference subtracts receptor and ligand potential energies from the complex energy in kcal/mol. "
    "In local repeat runs, independent preparation of the same coordinates changed the sign.",
    "Check how atoms and hydrogens were prepared and compare the component energies to diagnose a discrepancy. "
    "Determining binding affinity requires an independent measurement.",
)
_group(
    "dynamics", "reference_dependent", "Coordinate variation across supplied ensemble frames",
    "The recorded fluctuations, structural spread or radius of gyration depend on the supplied frames and "
    "atom selection. A trajectory statistic alone gives no estimate of experimental error.",
    "Inspect which regions contribute to an apparent change and whether it persists across independent samples "
    "before choosing an experimental readout of flexibility.",
)
_group(
    "ligand_composition", "reference_dependent",
    "Formula weight of the one non-water non-polymer component the file names",
    "A formula weight in daltons for the single non-water component typed non-polymer, read from the file's "
    "_chem_comp.formula_weight at four decimals or, when that item is absent or unusable, summed to three "
    "decimals from the stated formula on IUPAC conventional atomic weights at the vintage the Chemical Component "
    "Dictionary used. Anything but exactly one eligible component returns nothing. Where both numbers exist and "
    "disagree at the coarser precision, both are reported. No error against a measured mass exists.",
    "The weight identifies which component the file declares; it says nothing about purity, salt form, "
    "protonation or what is in the vial. A disagreement between the stated and summed weights points at the "
    "formula or the stated value, not at the sample. Read the reported component id, then confirm identity by "
    "mass spectrometry on the material you intend to assay.",
)
_group(
    "protein_composition", "reference_dependent",
    "Residue counts and an unmodified linear-chain mass from the identified sequence",
    "Per designed chain: counts of each standard residue that occurs, and the average mass in daltons of the "
    "unmodified linear chain, the free amino-acid formulas summed on IUPAC conventional atomic weights less one "
    "water per peptide bond, to four decimals. A nonstandard or unresolved letter leaves that chain unmeasured "
    "rather than returning a partial sum. An annotated modification or disulfide is not in the mass; the row "
    "carries a confirmation warning. No held-out error exists.",
    "The counts and the mass fix the sequence the run wrote down; neither reads the fold, and two chains of the "
    "same composition in a different order score alike. Under a modification or disulfide warning the number "
    "describes a molecule you do not have. Compare it with an intact-mass measurement on the expressed material "
    "before trusting an identity match.",
)
_group(
    "sequence_diversity", "reference_dependent",
    "Counts and pairwise comparison across one run's designed chains",
    "A run-level count over at least two readable designed chains: how many were read, how many are distinct "
    "strings, how many were unreadable. Positional identity, matching positions over length, runs only on equal- "
    "length pairs, single-linkage grouped at 0.9 identity as a reading aid for the group count and not a pass "
    "band; unequal pairs are counted uncompared rather than aligned. Shared five-residue windows are reported as "
    "a Jaccard index and never grouped on. Above 200 designs only the counts stand.",
    "Read the design and distinct counts first: they catch a batch that came back as one molecule under eight "
    "names, which every per-design screen would pass eight times. Where no two chains share a length, the record "
    "says pairwise not_compared and reports no group count at all. Use a large group or a high shared-window "
    "score to pick panel representatives, then sequence the constructs.",
)
# Each physicochemical descriptor keeps its own record. They run on one scale apiece, and a
# threshold calibrated for one of them says nothing about the others.
_group(
    "gravy", "reference_dependent", "Kyte-Doolittle hydropathy averaged over the unmodified chain",
    "The mean 1982 Kyte-Doolittle hydropathy of the identified standard residues, on a scale from -4.5 for "
    "arginine to +4.5 for isoleucine. It is a definition, not a prediction: no held-out error against measured "
    "hydrophobicity, chromatographic retention or solubility is established for a designed chain, and the scale "
    "has no pass band. A modified chain is averaged over its unmodified residues.",
    "The mean ranks chains of like length and composition and does not estimate buffer behaviour. A buried core "
    "and an exposed stretch can average alike, so it hides the surface patch handling problems follow. Use an "
    "unusual value to choose reverse-phase retention or a measured solubility under the intended conditions, "
    "and a patch-level screen to locate the risk.",
)
_group(
    "instability", "reference_dependent", "Guruprasad dipeptide weights with a published in-vivo stability cut",
    "The Guruprasad DIWV weight of each adjacent residue pair, summed and scaled by 10 over the chain length, "
    "as ExPASy ProtParam does. The published rule that a value below 40 predicts a stable protein was "
    "calibrated on in-vivo half-lives of natural proteins, not on thermal unfolding, shelf life or a "
    "formulation endpoint, and no held-out error for a designed sequence is verified. It needs two adjacent "
    "identified standard residues and scores a modified chain unmodified.",
    "Keep 40 with the half-life comparison it came from: neither side of it passes or fails a stability "
    "measurement you plan to run. The index reads residue order, not structure, so a disulfide, a bound ion "
    "and the fold are invisible to it. Use an unusual value to choose a thermal unfolding, accelerated storage "
    "or protease-sensitivity measurement, and compare only sequences of like length.",
)
_group(
    "protein_charge", "reference_dependent", "Bjellqvist 1994 pKa set applied to the unmodified linear chain",
    "Net charge at pH 7.4 and the theoretical isoelectric point, from the Bjellqvist side-chain and terminal "
    "pKa values that ExPASy Compute pI/Mw uses, over the identified standard residues. They are model values "
    "for a linear chain: structural pKa shifts, bound ions, buffer composition, glycans and other "
    "modifications are absent, and an annotated modification or disulfide moves both. A pI appears only where "
    "the charge curve crosses zero between pH 0 and 14.",
    "The theoretical pI names a buffer pH to avoid more reliably than it predicts observed migration, which "
    "for a folded or modified protein commonly differs. Use the charge at pH 7.4 to choose ion-exchange "
    "conditions and a working buffer pH, then confirm by isoelectric focusing or titration when that choice "
    "decides the experiment. Under an annotation, both numbers describe the unmodified chain, not the molecule "
    "in hand.",
)
_group(
    "aggrescan", "reference_dependent", "AGGRESCAN 2007 window profile on the Sanchez de Groot aggregation scale",
    "The AGGRESCAN 2007 profile: Sanchez de Groot 2005 per-residue values averaged in a length-dependent "
    "window, summed, then normalized by chain length. A hot spot is five or more consecutive residues whose "
    "window average exceeds -0.02, with proline breaking the run. That cut belongs to the window profile; the "
    "normalized sum has no pass band and no verified error against a measured aggregation endpoint.",
    "Read the hot-spot spans before the total: the spans name where on the sequence to look, while the total "
    "compares only chains of like length and composition. The scale is sequence-level, with no account of the "
    "fold, concentration, buffer or temperature that govern a real measurement. Use a hot spot to choose a "
    "light-scattering, size-exclusion or turbidity measurement in the intended formulation.",
)
_group(
    "aggrescan3d", "reference_dependent", "Structure-dependent score from the external Aggrescan3D program",
    "The Aggrescan3D executable produces this score in static mode from the supplied coordinates; nothing here "
    "recomputes it. It follows the modelled surface, so a predicted structure, an unresolved loop or an "
    "alternative side-chain placement changes it, and no error against a measured aggregation endpoint is "
    "verified for this configuration.",
    "A flagged patch marks coordinates to inspect, not a measured aggregation rate, so check the model quality "
    "there before reading the number. Compare scores only between structures prepared alike, and never against "
    "a sequence-scale aggregation score. Use an unusual patch to choose a formulation or aggregation "
    "measurement under the intended conditions.",
)
_group(
    "bindingdb_chemprop", "not_verified",
    "A D-MPNN fitted in this repository, with no saved axis score to read",
    "A D-MPNN fitted here on the BindingDB panel subset targets log10(nM) for NaV1.5, BCRP and BSEP, stored as "
    "predicted_log10_nanomolar and its exponential predicted_nanomolar, never under an *_nm key. This text stands "
    "when no manifest in the configured chemprop directory validates as a chemprop fit carrying a per-axis score, "
    "or when a stored prediction is reviewed, so no held-out RMSE is shown with it. The checkpoint is chosen by "
    "validation loss, which picks a model rather than measuring its error.",
    "Read the nearest training similarity before the digits: below Tanimoto 0.4 on Morgan radius-2 counts the "
    "compound sits outside the fitted chemistry. Under a version 1 chemprop manifest that reach figure is "
    "withheld entirely, because that checkpoint indexed held-out compounds as references. Confirm any ranking "
    "with a measured affinity assay on the named accession, run beside positive and negative controls.",
)
_group(
    "bindingdb_forest", "not_verified",
    "Morgan count fingerprints and ExtraTrees fitted here, with no saved axis score",
    "A 1,000-tree ExtraTrees over Morgan radius-2 count fingerprints of 2,048 bits, fitted here on determinate "
    "BindingDB nanomolar readings for NaV1.5, BCRP and BSEP, with censored bounds dropped. The target is "
    "log10(nM), stored as predicted_log10_nanomolar and its exponential predicted_nanomolar. This fallback covers "
    "an absent, unreadable or chemprop-backed manifest in the configured forest directory, so no held-out score "
    "is shown; the module's historical table came from three scaffold splits of an earlier corpus that pooled "
    "assay types and target preparations.",
    "A log10 target means the digits mislead: one unit is tenfold in concentration, and the fold error appears "
    "only when a manifest carries an axis score. Without one, nothing states how far this fit sat from held-out "
    "measurements, so the nearest-neighbour Tanimoto against its training fingerprints is the only reach check on "
    "the row. Measure the channel or transporter assay for the named accession before dropping a lead.",
)
_group(
    "anarcii", "reference_dependent",
    "Per-residue IMGT positions from the installed ANARCII 2.0.8 model",
    "ANARCII 2.0.8, a BSD-3-Clause torch model loaded lazily because it takes about 28 s to start on CPU, labels "
    "each residue of a supplied variable-domain sequence with an integer IMGT position and insertion code, "
    "written H111A, and passes through the chain type it returns with ANARCII's own per-chain score and no band. "
    "Any scheme but IMGT is refused. For the 16 antibodies DeepSP ships, ANARCII reproduced ANARCI's 272-column "
    "alignment position for position; no other agreement rate is established.",
    "Once a chain is numbered its CDR and framework spans are a lookup on the Lefranc 2003 IMGT delimitations, so "
    "the regions add no information beyond the assignment. An assignment says where a residue sits, never that "
    "the domain folds or binds, and Kabat and Chothia loops are different spans not derived here. Confirm the "
    "chain type and the CDR3 boundary against a curated reference numbering before trusting any span.",
)
_group(
    "antibody_chemistry", "reference_dependent",
    "Lu 2019 and Xu 2019 motif lists scanned over the IMGT-numbered domain",
    "Five motif classes are counted over the standard residues of a numbered domain, the whole domain by default: "
    "deamidation NG, NS, NN, NT, NH and isomerisation DG, DS, DD, DT, DH from Lu 2019, every Met and Trp, "
    "cysteines outside the conserved IMGT 23/104 pair, and N-X-S or N-X-T sequons with X not proline from Xu "
    "2019. Counts carry IMGT labels and no pass cut, because the cited work reports modification frequencies, not "
    "a failing count.",
    "No solvent accessibility is computed, so the oxidation class flags every Met and Trp whether buried or "
    "exposed; Lu et al. found only 47% of CDRH2 NG and 19% of CDRH2 DG instances modified under the matching "
    "stress. An even count of non-canonical cysteines is reported as a possible extra disulfide, not a free "
    "thiol. Locate the flagged residues for analytical review and confirm any liability experimentally under "
    "matched stress.",
)
_group(
    "bindingdb_fingerprint", "reference_dependent", "Activity measured on a structural analogue",
    "The similarity score describes the molecular fingerprints. Activity in a matched analogue requires "
    "its own measurement to quantify transfer error.",
    "A similar structure can suggest a comparator. Measure activity for the nominated compound on the same target.",
)
_group(
    "gtopdb", "source_evidence", "Reference ligand pharmacology",
    "The lookup can return exact and structurally similar ligands. Check which molecule was assayed. "
    "A neighbour's measured activity does not quantify the candidate's potency.",
    "Use an analogue's measured off-target activity to nominate a counter-assay for the candidate.",
)
_group(
    "foldseek_clustering", "reference_dependent", "Clustering within the input set",
    "Cluster membership depends on the input structures, similarity threshold and coverage settings.",
    "Use cluster representatives to diversify an experimental panel and inspect borderline assignments.",
)
_group(
    "psea", "reference_dependent", "C-alpha trace assignment",
    "This assigns secondary structure to a C-alpha trace. Coordinate resolution and missing residues affect "
    "agreement with an experimental structure assignment.",
    "Inspect short or poorly resolved segments before interpreting a difference in helix or sheet content.",
)
_group(
    "deepsp", "local_benchmark",
    "DeepSP's thirty descriptor columns, read from a CSV or run here as a torch port",
    "Three families over ten regions: SAP_pos, SCM_neg and SCM_pos for CDRH1 through Fv, thirty columns, read "
    "from a CSV under method deepsp or produced here by the torch port deepsp_conv1d_torch_v1. The reader runs "
    "and rescales nothing, keeps only the columns DeepSP defines, and refuses a file defining none. Its targets "
    "were molecular-dynamics values, so no measured aggregation endpoint underwrites a column; what is verified "
    "locally is the port reproducing DeepSP's 480 published values to 2.1e-05 worst relative error.",
    "The record carries a null pass cut, reason oracle_scales_are_assay_units_with_no_published_pass_mark, so the "
    "values only rank paired variants against each other and none is an aggregation rate. Both chains are "
    "required: DeepSP's light half is 127 of its 272 input columns. Check which columns the row carried, then "
    "choose a direct aggregation measurement in the intended formulation to settle an unusual patch.",
)
_METHODS["deepviscosity"] = Evidence(
    "published_benchmark",
    "An ensemble of 102 feed-forward networks reads DeepSP's thirty descriptors and returns the mean probability "
    "that viscosity exceeds 20 cP at 150 mg/mL in 20 mM histidine/histidine-HCl, pH 6.0; at or above 0.5 is the "
    "high class, and the output is never a centipoise value. The authors report 87.5 per cent accuracy on a "
    "16-antibody independent test set, against training and leave-one-group-out accuracies of 80.7 and 88.2 per "
    "cent, on 229 training antibodies, 162 low and 67 high.",
    "A class carried to another concentration or buffer is an extrapolation: the authors' own 38-antibody set, "
    "measured in histidine/sucrose at pH 5.8, was called high throughout. The model sees Fv sequence only, so "
    "isotype and subclass are invisible to it, and closely related variants of one lineage are its weakest case. "
    "Measure viscosity at the intended concentration and buffer before a formulation decision.",
    "https://doi.org/10.1080/19420862.2025.2483944",
    basis="DeepViscosity's ensemble class and probability at one published concentration",
)
_group(
    "boltz_affinity", "not_verified",
    "Boltz-2's own affinity JSON, checked for form and read unchanged",
    "parse_affinity reads the optional affinity_<stem>.json beside a Boltz-2 prediction and returns two fields on "
    "two scales: affinity_log10_ic50_um, the model's predicted log10 of IC50 in micromolar, and "
    "affinity_binder_probability, between 0 and 1. It checks only that the value is finite and the probability "
    "present and within bounds; nothing is folded into the refold confidences, rescaled, or converted to "
    "nanomolar, and no agreement with measured IC50 is verified here.",
    "Keep the two numbers apart: a log10 micromolar value of y is pIC50 6 minus y, while the probability only "
    "says whether the model calls the pair a binder, and neither is a nanomolar measurement. The reader returns "
    "those two values alone, with no release, ligand or target identity attached, so establish which Boltz-2 run "
    "produced them, then measure IC50 in a matched assay.",
)
_group(
    "gearnet", "not_verified",
    "GearNet CA-only checkpoint argmax under the released CATH label maps",
    "The Proteina GearNet classifier, ported to PyTorch, builds a 10 Angstrom radius graph over the chain's "
    "resolved alpha carbons and reports the argmax of three heads as cumulative CATH codes, with no score and "
    "never an H level. The released 1.0 topology map holds 1,472 entries against the checkpoint's 1,336 outputs, "
    "so that level is dropped with a label-count blocker. No held-out accuracy is verified; a local control "
    "matched class and architecture to S95 for two deposited proteins.",
    "Read the annotator key before the code: this classifier and the Foldseek S95 screen both answer in CATH "
    "labels, so agreement between them is corroboration of labelling, not an independent method, and whether a "
    "chain sat in the classifier's fitting split is unverified. Check the resolved alpha-carbon count and the "
    "reported_levels_consistent flag, then confirm the fold by structural alignment to a deposited domain.",
)
