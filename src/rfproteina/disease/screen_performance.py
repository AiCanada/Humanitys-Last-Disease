"""Offline evidence for interpreting the endpoint reported by a screening method."""

from __future__ import annotations

import sys
from dataclasses import dataclass, field, replace

# Keep references to project checks tied to the report that documents the figures below.
_PROJECT_CHECKS = (
    "https://github.com/AiCanada/Humanitys-Last-Disease/blob/"
    "2979c49ab84ae230b6b956d629d1afa13ce51b44"
)
_METHOD_REVIEW = f"{_PROJECT_CHECKS}/docs/post-generation-method-review.md"


@dataclass(frozen=True)
class Evidence:
    status: str
    summary: str
    interpretation: str
    source: str = ""
    basis: str = field(kw_only=True, default="Unspecified evidence basis")
    significance: str = field(kw_only=True, default="")
    """Why the endpoint is worth reading at all, for a reader who does not know the method."""

    def as_record(self) -> dict[str, str]:
        record = {
            "status": self.status,
            "basis": self.basis,
            "summary": self.summary,
            "interpretation": self.interpretation,
        }
        if self.significance:
            record["significance"] = self.significance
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
    model = "ExtraTrees" if backend == "forest" else "Chemprop"
    summary = (
        f"The {model} local model manifest lists the size of prediction errors for chemical families left out "
        "of training. Smaller errors mean closer agreement. The measure gives extra weight to large misses "
        "(RMSE in log10(nM)). " + ", ".join(estimates) + "."
    )
    if missing:
        summary += " No verified estimate for " + ", ".join(missing) + "."
    return Evidence(
        "local_benchmark", summary,
        f"Read each protein separately. For {model}, one unit of error means a tenfold difference, "
        "such as predicting 10 nanomolar when the measured concentration was 100. Any one prediction can "
        "miss by more. The same compound can count in more than one round of testing.",
        basis=f"The test compared {model} predictions with measurements for compounds set aside by chemical "
        "family. The figures come from the evaluation saved with the installed model.",
        significance=(
            f"Two similar {model} predictions can end up in the opposite order when measured. "
            "The error for that protein shows how much weight to give a small difference."
        ),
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
                f"At a cutoff of 0.5 the installed model called {metrics['accuracy']:.1%} of "
                f"{metrics['n_test']:,} test compounds correctly "
                f"({metrics['test_positives']:,} positive and {metrics['test_negatives']:,} negative). "
                f"Its ability to rank positives above negatives scored {metrics['roc_auc']:.3f} "
                "(AUROC, where 0.5 is chance and 1 is perfect). "
                f"For {metrics['test_fingerprint_seen_in_train']:,} test compounds, the model had "
                "seen the same pattern of chemical features during training.",
                "A positive call means the model expects the compound to cause mutations in the bacterial test. "
                f"It caught {metrics['tp']:,} of {metrics['test_positives']:,} known positives and "
                f"recognized {metrics['tn']:,} of {metrics['test_negatives']:,} known negatives. Calling every "
                f"sample positive would get {metrics['test_positives'] / metrics['n_test']:.1%} right on this set.",
                basis="ToxScan set aside compounds with known results from the Ames bacterial mutation test. "
                "This check compares those results with predictions from the installed model.",
                significance=(
                    "A missed positive could hide a reason for concern. A false alarm could set aside a useful "
                    "compound. An Ames test on the compound can check the prediction."
                ),
            )
    if operation == "compute" and installed and key in {"bindingdb_forest", "bindingdb_chemprop"}:
        evidence = _bindingdb_benchmark("forest" if key == "bindingdb_forest" else "chemprop") or evidence
    if evidence is None:
        evidence = Evidence(
            "not_verified", "There is no verified figure here for how often this method is right or how large "
            "its errors are for this particular question.",
            "We do not know how closely this screen agrees with known results for the same question. "
            "Read its answer as a possibility to check.",
            basis="The catalogue has no verified comparison with reference samples or measurements for this use.",
            significance=(
                "The reliability of either a surprising or a reassuring result is unknown. A separate "
                "measurement would give you a firmer basis for a decision."
            ),
        )
    if operation == "recorded_evidence" and evidence.status == "published_benchmark":
        evidence = replace(
            evidence, summary=evidence.summary + " Check the producer version saved with your result "
            "to see whether the same version was tested.",
        )
    return evidence.as_record()


_METHODS = {
    "esmfold2": Evidence(
        "not_verified",
        "The project has no experimental success rate for binders selected by this ESMFold2 screen.",
        "Check whether ESMFold2 puts the binder in the same position when the target structures are aligned.",
        basis="ESMFold2 compares a newly predicted complex with the generated design.",
        significance="A similar pose gives a reason to test the proposed binding site in the lab.",
    ),
    "boltz2_msa": Evidence(
        "not_verified",
        "The fraction of Boltz-2 predictions with alignments that bind in an experiment is unverified here.",
        "Read the Boltz-2 pose alongside the alignment used to predict this complex.",
        basis="This Boltz-2 prediction uses a multiple sequence alignment and the generated pose as the comparison.",
        significance="If the predicted position shifts, the proposed contact site needs experimental confirmation.",
    ),
    "opendde": Evidence(
        "not_verified",
        "The project has no experimental calibration for OpenDDE pose agreement in these designs.",
        "Inspect where OpenDDE places the binder on the target and how far that is from the design.",
        basis="This comparison uses the complex predicted by OpenDDE for the proposed binding partners.",
        significance="A different predicted position leaves the intended binding site uncertain.",
    ),
    "flps": Evidence(
        "source_evidence",
        "The output lists residue intervals and the binomial probability for each bias.",
        "Start and end positions count from the first residue. Overlapping intervals can describe distinct biases.",
        "https://github.com/pmharrison/flps2",
        basis="fLPS compares local residue counts with a background composition using its default windows.",
        significance="A biased region may complicate comparison with other sequences.",
    ),
    "liability_predictor": Evidence(
        "source_evidence",
        "Each of six models reports its own call and class confidence.",
        "A high confidence in a negative call means the model expects little interference in that specific assay.",
        "https://github.com/jimmyjbling/LiabilityPredictor",
        basis="The release includes two luciferase counterscreens, redox and thiol tests, and two aggregation models.",
        significance="An apparent signal may come from the measurement process. Each assay needs its own control.",
    ),
    "metapredict": Evidence(
        "source_evidence",
        "The model returns a value between zero and one for every residue.",
        "Larger scores indicate a greater tendency to lack a fixed structure.",
        "https://github.com/idptools/metapredict",
        basis="The V3 network learned from smoothed residue scores that incorporate predicted structure confidence.",
        significance="A flexible segment may behave differently in isolation and when bound.",
    ),
    "amesformer": Evidence(
        "source_evidence",
        "The corrected graph model returns a positive-class probability for each structure.",
        "The corrected Pro evaluation uses 0.5 for classification. A positive prediction flags the "
        "structure for review. The model does not establish human risk.",
        "https://github.com/luke-a-thompson/AmesFormer",
        basis="AmesFormer-Pro uses a retrained graph transformer with corrected graph and attention handling.",
        significance="A positive prediction can flag a need for confirmatory mutagenicity testing.",
    ),
    "ocular_toxicity_qsar": Evidence(
        "not_verified",
        "Untested — published reproduction incomplete",
        "The fitted models use 813 descriptors. Agreement between reference files cannot verify new predictions.",
        "https://github.com/NIEHS/OcularToxicityQSAR",
        basis="The workflow requires ADMET Predictor 9.5 for pH. The extra ECHA column is molecular weight.",
        significance="No ocular assessment is available for selecting a candidate.",
    ),
    "aiki_sol": Evidence(
        "source_evidence",
        "Five probabilities describe specific centrifugation conditions. A sixth is trained for unknown conditions.",
        "Read the probability for your protocol. The marginal output describes an unspecified protocol.",
        "https://github.com/aikium-public/aiki-sol",
        basis="The canonical Aiki-Sol checkpoint uses expression data grouped by centrifugation conditions.",
        significance="The same protein may remain in solution under one protocol and precipitate under another.",
    ),
    "carcpnu": Evidence(
        "source_evidence",
        "The method reports both model components and the released score for each of four organs.",
        "Examine each organ separately. A higher score indicates stronger model evidence for that label. "
        "The published per-seed threshold does not apply to the five-seed average.",
        "https://github.com/gityuling/CarcPNU",
        basis="The release uses five graph checkpoints and a fingerprint model fitted to partially labeled data.",
        significance="Differences across organs can guide which evidence requires toxicology review.",
    ),
    "lilly_medchem_rules": Evidence(
        "source_evidence",
        "The native rules assign a rejection stage or a pass and may identify specific structural alerts.",
        "Demerits are penalties assigned by this rule set. They do not measure activity.",
        "https://github.com/IanAWatson/Lilly-Medchem-Rules",
        basis="The authors use medicinal chemistry rules covering molecular features, reactivity and interference.",
        significance="Knowing which rule triggered an alert helps a chemist review the specific feature.",
    ),
    "picalculax": Evidence(
        "source_evidence",
        "The rules calculate the pH at which the model gives the smallest absolute net charge.",
        "The reported value is an estimate for the submitted form with its ionizable groups.",
        "https://github.com/EBjerrum/pICalculax",
        basis="pICalculax matches ionizable fragments and evaluates charge on a pH grid.",
        significance="A measured isoelectric point can help confirm which chemical form was tested.",
    ),
    "bbbscope": Evidence(
        "source_evidence", "BBBScope reports the predicted class and the closest training example's similarity.",
        "Either prediction passes the availability check. Unsupported drawings in a completed batch fail it. "
        "The probability refers to the positive class. Check the scope band separately.",
        "https://github.com/yboulaamane/BBBScope",
        basis="The released forest uses structural features from the training partition of B3DB.",
        significance="A structure unlike the training set leaves more uncertainty about exposure in the brain.",
    ),
    "cellgemma": Evidence(
        "published_benchmark",
        "For treatments left out of the study's training examples, the pattern-match score was 0.56 on Tahoe and 0.28 "
        "on SciPlex. Always predicting the dataset's average response scored 0.26 and 0.10. This score (Pearson "
        "delta) compares changes across genes. It can reach 1 even if every predicted change is twice "
        "as large as the measured change.",
        "A plus or minus compares each gene with its usual response across treatments. Suppose its activity "
        "usually rises by 4 units but is predicted to rise by only 1. It could appear on the minus list "
        "even though its activity rose in the prediction. The separate change value uses the control "
        "expression profile as its starting point. The log-normalized scale for single-cell data compresses "
        "large differences. L1000 measures cells together and reports changes on its own scale.",
        "https://huggingface.co/google/cellgemma-e4b",
        basis=(
            "CellGemma's developers compared predicted changes in gene activity with changes measured in cells. "
            "They kept examples out of training for 32 tests across 10 public datasets."
        ),
        significance=(
            "The change value predicts a rise or fall from the control level. A known mismatch leaves only "
            "the ranked list. A change can appear even when the record does not say whether the control "
            "matches. A measurement in real cells can check the prediction. The model has no validated use "
            "for diagnosis or treatment decisions."
        ),
    ),
    "tox21_interference": Evidence(
        "source_evidence",
        "In the cell-free blue-light test, Tox21 called 4-methylumbelliferone active. Its fitted curve gave "
        "a concentration of 10 micromoles per litre. Curcumin's curve gave 14.1254 micromoles per litre, "
        "yet its result was inconclusive. The lookup kept each number paired with the study's verdict.",
        "An inactive result passes the interference check for that sample and test. An active result "
        "fails it because the sample affected the light signal. Missing or inconclusive results and "
        "unspecified stereochemistry stay undecided, even if the study lists a concentration.",
        "https://pubchem.ncbi.nlm.nih.gov/bioassay/720681",
        basis=(
            "Tox21 measured whether specific chemical forms affected the light used to read laboratory tests. "
            "The lookup covers 13 conditions. A missing result means the data contain no reading for that "
            "sample and condition. Two samples of the same compound can have different results."
        ),
        significance=(
            "If a blue-light test lights up, the compound itself might be glowing. A second test that reads "
            "the same effect without using blue light can help tell what caused the first signal."
        ),
    ),
    "tcplfit2": Evidence(
        "source_evidence",
        "In EPA example TP0001366A04, none of 24 readings crossed the activity cutoff. The study called "
        "the sample inactive. The fitted curve still gave a halfway concentration (AC50) of 16.65 "
        "micromoles per litre, inside the tested range. The screen reproduced both entries.",
        "The 0-to-1 score shows how strongly the readings support a response. The study can also label the "
        "sample active or inactive. A blank label means unknown. AC50 is where the fitted curve reaches "
        "half its own maximum change from the starting level. Even a very small change can have a halfway point.",
        "https://usepa.r-universe.dev/tcplfit2/doc/tcplfit2-vignette.html#consideration-continuous-hitcalls-to-activity-calls",
        basis=(
            "This screen reads an existing EPA tcplfit2 report. The report contains the measured responses at "
            "different concentrations and the curve drawn through them."
        ),
        significance=(
            "A low AC50 can look convincing even when the readings barely moved. The study's verdict and "
            "the number of readings that crossed its cutoff help explain whether it saw a clear response."
        ),
    ),
    "chembl_structure_check": Evidence(
        "reference_dependent",
        "Version 1.2.4 gave a clean drawing no warnings and flagged a comparison drawing with overlapping "
        "positions. Those checks show that the rules detected this particular error. The penalty number "
        "describes the drawing problem's severity.",
        "The issue count tells you how many problems the checker found. The highest penalty tells you "
        "how serious its biggest warning was. Zero issues means the drawing passed the checks that ran. "
        "The V2000 filing limit is 5. A 3D pose alone incurs 6, so this check cannot rank 3D poses.",
        "https://github.com/chembl/ChEMBL_Structure_Pipeline",
        basis=(
            "ChEMBL checks the submitted chemical drawing for known file problems, including overlapping atom "
            "positions and questionable bonds."
        ),
        significance=(
            "If a bond is drawn incorrectly, several programs can agree because they all read the same "
            "drawing. Even a drawing that passes every check needs separate evidence linking it to the "
            "substance in the sample."
        ),
    ),
    "biogen_solubility": Evidence(
        "source_evidence",
        "To four decimal places, the screen recovered 0.0899 for Mol1 and 0.5502 for Mol2, in log10 micrograms "
        "per millilitre. It returned no value for Mol3, whose entry was blank. These checks test the lookup. The "
        "values come from the original experiment.",
        "The two example readings mean about 1.23 and 3.55 micrograms dissolved in each millilitre. On "
        "the study's scale, one point higher means ten times as much dissolved. A less-than sign gives "
        "an upper limit and a greater-than sign gives a lower limit. A blank means the study supplied no reading.",
        "https://github.com/molecularinformatics/Computational-ADME",
        basis=(
            "Biogen measured how much of each compound dissolved at pH 6.8, a specified level of acidity. The "
            "screen looks up the entry for the exact chemical structure."
        ),
        significance=(
            "The amount added to a test and the amount that dissolves can differ. If little dissolved, "
            "that could explain a weak response. The published amount was measured at pH 6.8 and may "
            "change in a more acidic or less acidic liquid."
        ),
    ),
    "msbuddy": Evidence(
        "source_evidence",
        "In a local check, msbuddy 1.4.1 ranked the known formula for bisphenol S first among five. "
        "In the authors' tests of version 1.4.0 with fragment spectra alone, the first formula was right "
        "for 1,241 of 1,696 cases (73%) in one set and 900 of 1,507 (60%) in another.",
        "A formula counts the atoms of each element. Rank 1 means the proposed counts were the program's "
        "first choice. Rank 2 means it preferred another formula. The estimated error belongs to the "
        "first choice. At 0.05, the model expects about five mistakes per 100 first choices with that score.",
        "https://msbuddy.readthedocs.io/en/latest/updates.html#version-1-4-0-16-november-2026",
        basis=(
            "A mass spectrometer measures signals from charged molecules and their fragments. The screen reads "
            "msbuddy's ranked list of chemical formulas for the selected signal."
        ),
        significance=(
            "The list can miss the right formula because it shows at most five. Even a correct formula "
            "leaves room for several compounds. They can contain the same atoms joined in different ways."
        ),
    ),
    "copairs": Evidence(
        "reference_dependent",
        "In a check with four profiles, repeats from different plates ranked first and scored 1.0 for "
        "average precision. Swapping the comparison profiles put unrelated samples first and lowered the "
        "score to 0.5. The number and mix of comparisons affect the score.",
        "The program sorts samples from other plates by how alike their cells look. A score of 1 means "
        "the repeats came ahead of every other treatment in every list it could score. Lower scores mean "
        "other treatments sometimes looked just as similar or more similar.",
        "https://github.com/cytomining/copairs",
        basis=(
            "copairs compares measurements of cell appearance from different laboratory plates. It checks "
            "whether samples given the same treatment resemble each other more than samples given other "
            "treatments."
        ),
        significance=(
            "A high score helps you tell whether the same pattern shows up on different plates. Check how "
            "many samples contributed. If only a few could be scored, the result tells you about those "
            "samples. The cause of the pattern is still open."
        ),
    ),
    "thunor": Evidence(
        "reference_dependent",
        "A check used five made-up counts per well with known growth rates. Thunor recovered one doubling "
        "every 48 hours in the treated well and every 24 hours in the untreated well. That verifies the "
        "calculation on steady growth. Real cells can change pace between counts.",
        "Each group rate is the middle of the rates estimated for its wells. In one well, 0.02 doublings "
        "per hour means the count would double in about 50 hours if that pace held. Zero means the fitted "
        "trend was flat. A negative rate means counts tended to fall during the time used for the fit.",
        "https://github.com/alubbock/thunor",
        basis=(
            "Thunor uses cell counts taken at several times to estimate how quickly cell numbers rose or fell. "
            "It compares treated wells with untreated wells on the same plate."
        ),
        significance=(
            "Cells can still grow under treatment, just more slowly than the untreated cells. Thunor can "
            "leave out early treated readings. A well can finish with more cells than it started with "
            "even when the later trend points down."
        ),
    ),
    "dssp4": Evidence(
        "reference_dependent",
        "Version 4.2.2 made assignments for all 46 amino acids in the published crambin structure (1CRN). "
        "This checks that the program read the example. Missing atom positions or a different model can "
        "change the assignments.",
        "Each count is a number of amino acids. If 12 are labelled 'alpha helix', those 12 lie in spirals. "
        "They could belong to one spiral or several. 'Unassigned' means DSSP read that "
        "amino acid and put it in the loop or other shape category. Missing amino acids do not enter the counts.",
        "https://pdb-redo.eu/dssp/about",
        basis=(
            "DSSP reads the positions of atoms in a protein structure file. It uses backbone shape and hydrogen "
            "bonds to assign a shape to each readable amino acid."
        ),
        significance=(
            "The totals combine all chains in the first model. The separate file check requires a DSSP row "
            "for each observed amino acid position. Unassigned rows count as present. Empty tables and "
            "ambiguous numbering give no verdict. The check sets no target for any shape."
        ),
    ),
    "usalign": Evidence(
        "reference_dependent",
        "When the same crambin chain (1CRN chain A) was supplied twice, all 46 positions lined up. Both "
        "length-adjusted scores were 1.0 and the distance error was zero. This checks a perfect match. A "
        "comparison between different proteins may cover much less.",
        "Both TM-scores describe the same fit. A score of 0.5 or higher using the reference chain's length "
        "meets the published criterion for similar overall protein shape. The other score uses your chain's "
        "length. RMSD measures the distance between positions that lined up, in angstroms. Smaller means closer.",
        "https://seq2fun.dcmb.med.umich.edu/US-align/US-align_protocols.pdf",
        basis=(
            "US-align places the two selected protein chains over each other and measures how much of their "
            "three-dimensional shape matches."
        ),
        significance=(
            "If all 40 positions of a short chain line up with 40 of 100 in the reference, coverage is 100% "
            "for the short chain and 40% for the reference. Even a close fit leaves the other 60 positions "
            "outside the comparison."
        ),
    ),
    "pknca": Evidence(
        "source_evidence",
        "A check of the reader recovered the reported values and units and kept an excluded measurement "
        "marked as excluded. The highest observed concentration depends on when samples were taken. The area "
        "under the curve also depends on the time interval and the calculation used.",
        "Cmax is the highest concentration found in a sample. Tmax tells you when it was observed. "
        "AUClast sums up exposure through the last measurable sample in that interval. Its units combine "
        "concentration and time because both the level and how long it lasted count. An excluded row "
        "gives no usable value.",
        "https://humanpred.github.io/pknca/",
        basis=(
            "PKNCA summarizes concentrations measured at several times for an individual person or animal. The "
            "screen reads those results with the substance name, time interval and units."
        ),
        significance=(
            "A short, high peak and a lower level lasting hours can give the same total exposure. Looking "
            "at the peak and its timing alongside the total helps you spot the difference. A peak between "
            "sample times can still be missed."
        ),
    ),
    "pybmds": Evidence(
        "reference_dependent",
        "In the five-dose reference example, the model placed the dose for 10% extra risk at 44.88 parts per "
        "million. Its one-sided 95% lower confidence bound was 32.59 parts per million. This checks the "
        "calculation on one example with a particular outcome and model.",
        "Suppose 20 of 100 would have the outcome with no exposure. A 10% extra risk means eight additional "
        "cases among the remaining 80, for 28 of 100 in total. BMD is the estimated dose for that increase. "
        "BMDL and BMDU give separate lower and upper limits on that dose.",
        "https://www.epa.gov/bmds/benchmark-dose-tools-suite",
        basis=(
            "The EPA's model uses the number with and without an outcome in each dose group to estimate how risk "
            "changes with dose."
        ),
        significance=(
            "Two studies can give the same estimated dose but very different limits. Wider limits show "
            "that the study leaves more uncertainty about the dose. Setting a safe exposure level for "
            "people requires evidence beyond this estimate."
        ),
    ),
    "toxscan_fingerprint_ames": Evidence(
        "not_verified",
        "The model called 85.1% correctly. Calling everything positive would have scored 84.0%. At a cutoff "
        "of 0.5, it found 587 of 614 positives and correctly called 35 of 117 negatives. Its ranking score "
        "(AUROC) was 0.806 overall and 0.796 for the 664 test compounds whose feature patterns were absent "
        "from training. These figures belong to the reference fit, trained on 6,245 structures.",
        "A higher score suggests the compound would test positive for causing mutations in bacteria. On this "
        "test set the model missed 27 positives and gave 82 false alarms. Most samples were positive, which "
        "made the overall share of correct calls look high.",
        source=f"{_PROJECT_CHECKS}/docs/reference/screen-inputs.md#local-toxscan-study-fingerprint-model-for-ames",
        basis=(
            "This project tested a reference model on 731 compounds whose bacterial mutation test results were "
            "set aside during training. The model represents each compound as a pattern of chemical features."
        ),
        significance=(
            "A false alarm can set aside a useful compound. A missed positive can leave a potential concern "
            "unnoticed. An actual bacterial mutation test gives direct evidence for the compound in question."
        ),
    ),
    "badapple2": Evidence(
        "source_evidence",
        "The August 2025 release covers 906 tests. Its scores use compounds tested in at least 50 assays. "
        "Counts of substances, tests and samples show how much evidence contributed. This screen verifies "
        "positive tested counts and a score within 0 to 100,000. The lookup has no measured success rate for "
        "a new compound.",
        "A high score means compounds sharing this ring pattern often gave a signal in earlier tests. "
        "They may have several effects or disturb the test itself. Any reported score, including zero, "
        "passes the availability check. A completed lookup with no score fails it. "
        "An unscored pattern was in the database but had no score. An absent pattern had no matching entry.",
        "https://chiltepin.health.unm.edu/badapple2/about.html",
        basis=(
            "Badapple2 looks up earlier NIH laboratory results for compounds that share an exact ring structure "
            "with the candidate. The score summarizes how often those compounds appeared active across different "
            "tests."
        ),
        significance=(
            "The score describes the history of a shared piece of a molecule. It gives a reason to question "
            "what caused a particular signal. A test that measures the same effect a different way can help "
            "tell whether the first result depended on how it was measured."
        ),
    ),
    "metfrag": Evidence(
        "published_benchmark",
        "MetFrag 2.2 ranked the correct structure first for 30 of 473 merged reference spectra when it used "
        "fragmentation alone to search PubChem. The local 2.6.11 screen ranks a supplied shortlist of up to "
        "32 structures, so that study cannot give its success rate. It reports a fragment score and the "
        "number of matching peaks for one protonated molecule, using 3 to 500 measured peaks. A candidate "
        "outside the declared precursor-mass tolerance of 0.5 to 50 ppm receives no score.",
        "Each peak represents a fragment detected in the sample. MetFrag ranks the proposed structures "
        "by how well their fragments explain those peaks. Two structures with the same atoms arranged "
        "differently can explain similar patterns. A reference sample measured under comparable "
        "conditions can help distinguish them.",
        "https://doi.org/10.1186/s13321-016-0115-9",
        basis=(
            "Reference spectra searched against PubChem with MetFrag 2.2, an earlier release"
        ),
        significance=(
            "The shortlist helps a laboratory decide which reference samples to compare before assigning "
            "a chemical identity to a peak."
        ),
    ),
    "fastsolv": Evidence(
        "published_benchmark",
        "Predictions from one model were within a factor of ten of the measured concentration for 78.1% of "
        "SolProp results and 73.8% of Leeds results. Errors that give larger misses more weight (RMSE) were "
        "0.83 and 0.95 on the log10 mol/L scale. For a measured value of 1, any prediction from 0.1 to 10 "
        "counted as within a factor of ten. The local 1.0.1 screen averages four models for a neutral, "
        "single-component solid in one of ten pure solvents at 295 to 323 K (about 22 to 50 degrees Celsius).",
        "A value of -2 predicts ten times as much dissolved material per litre as -3. The spread shows how "
        "far apart the four predictions are. Even four close predictions can miss a measurement of the same "
        "solid form in that liquid at that temperature.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC12365040/",
        basis=(
            "The authors tested how much of a solid would dissolve in an organic liquid. They compared "
            "predictions with measurements for substances kept out of training before forming the four-model "
            "ensemble."
        ),
        significance=(
            "If a powder leaves crystals at the bottom, some of what was added is still solid. The same "
            "powder can dissolve in different amounts in two liquids or at two temperatures."
        ),
    ),
    "jazzy": Evidence(
        "published_benchmark",
        "On the independent Guthrie dataset, predictions missed the measured energy by 5.89 kJ/mol on "
        "average. An error measure that gives larger misses more weight was 9.19 kJ/mol. Those numbers cover "
        "total hydration energy. Version 0.1.4 also gives separate energy contributions and hydrogen-bond "
        "scores whose accuracy this test did not measure.",
        "The total gas-to-water energy describes one molecule moving from a gas into water. A more negative "
        "number means water is a more favorable place for it. The other energy values show the contributions "
        "the model used to arrive at that total.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10011384/",
        basis=(
            "The developers fitted Jazzy to 292 measured values, then tested it on an independent set of 3,313 "
            "neutral compounds. The measurement describes the energy change when a molecule moves from gas into "
            "water."
        ),
        significance=(
            "For a crystal to dissolve, its molecules first have to come apart. If they hold together tightly, "
            "little may dissolve even when the gas-to-water result looks favorable."
        ),
    ),
    "crest": Evidence(
        "reference_dependent",
        "The screen keeps up to 32 shapes for one neutral molecule with paired electrons. It reports each "
        "energy gap, in kcal/mol, from the lowest-energy shape it found. The search has a four-minute limit "
        "and excludes changes of chemical identity. There is no measured rate here for how often it finds a "
        "shape seen in an experiment.",
        "The rows describe shapes of this one molecule and can repeat. Counts and energies are measurements only. "
        "A gap of zero marks the lowest calculated "
        "energy the search found. Two gaps close to zero mean the calculation puts those shapes close "
        "together in energy, even if their drawings look different.",
        "https://crest-lab.github.io/crest-docs/page/documentation/keywords.html",
        basis=(
            "CREST 3.0.2 performs a quick conformer search. It puts the same molecule in different shapes and "
            "calculates their energies in the gas phase."
        ),
        significance=(
            "One drawing can hide other shapes the same molecule might take. The list gives no percentages "
            "for how often each shape occurs, and putting the molecule in a liquid can change their order."
        ),
    ),
    "espsim": Evidence(
        "published_benchmark",
        "Across about 3,000 neutral molecules, the two charge calculations (Gasteiger and RESP) had a mean "
        "electrical similarity of 0.78 on the Carbó scale. The study compared calculations with each other. "
        "It did not measure binding or establish the accuracy of a score for two different compounds.",
        "The two 3D models must already be lined up (prealigned). A shape score near 1 means their outlines "
        "overlap closely. An electrical score near +1 means positive regions line up with positive and "
        "negative with negative. Near -1, the signs generally line up the other way around.",
        "https://doi.org/10.1021/acs.jcim.1c01535",
        basis=(
            "ESP-Sim compares the space two aligned molecules occupy and the electrical pattern around them. Its "
            "published check compared two ways of calculating charges for the same molecule."
        ),
        significance=(
            "Two molecules can have much the same outline and a very different electrical pattern. A result "
            "with only a shape score leaves the electrical comparison open. Shifting one model can change "
            "both scores, so the comparison applies to the positions supplied."
        ),
    ),
    "propka": Evidence(
        "published_benchmark",
        "In the study, errors that give larger misses more weight were 0.79 pKa units for Asp and Glu, 0.75 "
        "for Tyr, 0.65 for Lys and 1.00 for His. Those are different protein building blocks. The figures "
        "apply to the published model. This record has no separate test of version 3.5.1 or of groups on a "
        "bound small molecule.",
        "The estimate gives the pH where a particular group tends to switch between holding and releasing a "
        "proton, a positively charged particle. Around that pH, a small change in acidity may change the "
        "balance. Titrating that group means measuring its response as acidity changes.",
        "https://pubmed.ncbi.nlm.nih.gov/26596171/",
        basis=(
            "PROPKA's authors compared predicted and measured pKa for several protein residue types. A residue "
            "is one building block in the protein. Its pKa describes how acidity affects its charge."
        ),
        significance=(
            "Measurements on the same protein can differ when the liquids have different acidity. A group whose "
            "charge changes between those conditions offers a possible explanation worth checking."
        ),
    ),
    "p2rank": Evidence(
        "published_benchmark",
        "The default model found 71.6% of known sites on COACH420 and 72.7% on HOLO4K. A match required a "
        "center within 4 A of a ligand atom (0.4 nanometres). For two known ligands, for example, only the "
        "top two guesses counted. Omitting the X-ray motion information (B-factors) gave 71.2% and 72.1%. "
        "These tests do not give a success rate on predicted structures.",
        "P2Rank ranks dents on a protein surface where a small molecule might fit. Rank 1 is its first "
        "choice. A pocket probability of 0.7 means about seven in ten pockets with similar scores were "
        "known binding sites in the model's reference data. It leaves open which molecule might bind there.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10353840/",
        basis=(
            "The authors asked whether P2Rank could find sites where a small molecule was already known to bind, "
            "using experimentally determined protein structures."
        ),
        significance=(
            "The map gives a location to compare with other structural evidence. Showing that a compound "
            "actually occupies that location requires a measurement on that compound and protein."
        ),
    ),
    "openantigens": Evidence(
        "source_evidence",
        "The November 1, 2026 release lists 5,328 proteins. The screen checks that the files match the "
        "publisher's release and retrieves the recorded class and available information about structures, "
        "domains, families and assemblies. These checks establish which records exist. They give no success "
        "rate for predicting binding or tissue staining.",
        "The entry says whether the database lists the protein as crossing the cell membrane, attached "
        "to its outer surface by an anchor, or released from the cell. The flags "
        "show which kinds of information the database lists. An empty flag means the information was missing "
        "here. Does this establish binding? Only a binding experiment does.",
        "https://openantigens.org/portal_metadata.json",
        basis=(
            "OpenAntigens lists human proteins found at the cell surface or released from cells. The screen "
            "looks up one protein by its exact UniProt identifier in a dated copy of the database."
        ),
        significance=(
            "A protein attached to a cell and an isolated piece of that protein can expose different surfaces. "
            "The location in the database can help explain why tests using these two preparations differ."
        ),
    ),
    "dimorphite_dl": Evidence(
        "published_benchmark",
        "At pH 6.4 to 8.4, v1.0 listed exactly the expected forms for 58.8% of the compounds, extra forms "
        "for 40.2%, and an incorrect or incomplete set for 0.9%. The study used a precision factor of 1.0. "
        "The screen uses v2.1.0 and accepts a wider pH range. If it exceeds its limit of 32 possible forms, "
        "it withholds the list.",
        "Each row shows a form the same molecule might take somewhere in the stated pH range. The charge "
        "is the total for that form. The list gives no population fractions. If two forms appear, their "
        "relative amounts are unknown, and either could be the more common one at a particular pH.",
        "https://doi.org/10.1186/s13321-019-0336-9",
        basis=(
            "The authors compared the charge forms listed by Dimorphite-DL with forms expected from measured "
            "acidity. They used the same collection of compounds that helped establish the rules."
        ),
        significance=(
            "A drawing usually shows one charge form. The list helps explain how two reports can draw the "
            "same compound differently, especially if the liquids in the two studies had different acidity."
        ),
    ),
    "qupkake": Evidence(
        "published_benchmark",
        "Across the five test sets the error was 0.5 to 0.8 pKa units, using a measure that gives larger "
        "misses more weight (RMSE). The study trained first on calculated values, then on experimental "
        "records. Errors differed by chemical family and by site. The reported range summarizes datasets and "
        "gives no error limit for an individual prediction.",
        "Each number belongs to one spot on the molecule. It estimates the pH where two forms are roughly "
        "in balance. One form holds an extra proton, a positively charged particle. If the number is near "
        "the assay pH (the acidity of the test liquid), even a small error can change which form you expect "
        "to be more common.",
        "https://doi.org/10.1021/acs.jctc.4c00328",
        basis=(
            "QupKake estimates the acidity of one site in a molecule. The authors compared predictions with "
            "experimental results from five datasets kept outside training."
        ),
        significance=(
            "A molecule can have several places where its charge changes. A number for one spot leaves the "
            "others open. The published tests give stronger support for the main change than for additional "
            "changes on the same molecule."
        ),
    ),
    "sygma": Evidence(
        "published_benchmark",
        "The lists included 68% of the products seen in that study. Only 30% of the observed products "
        "appeared in the first three suggestions for their starting molecule. These percentages count known "
        "products recovered. They do not tell us how many suggestions were correct.",
        "Each entry is a molecule the body might form from the starting compound. The first suggestions "
        "score highest. Their rank gives no estimate of how much of a product is present. An entry can be "
        "present on the list and absent from the sample, or the other way around.",
        "https://doi.org/10.1002/cmdc.200700312",
        basis=(
            "SyGMa's authors checked their lists against measured products that had been set aside "
            "when they developed the rules."
        ),
        significance=(
            "An unexplained signal in a sample can have several possible identities. The list offers names "
            "to investigate and leaves room for a product the model missed."
        ),
    ),
    "prodigy_affinity": Evidence(
        "published_benchmark",
        "On the 81 pairs, calculated and measured binding energies tended to move together (Pearson "
        "correlation 0.73). The error measure, which gives large misses more weight, was 1.89 kcal/mol "
        "(RMSE). The local calculation matched the published -13.069 kcal/mol for 1TIM. For antibody "
        "fragment 5XJ4, it predicted 142.8 nM at 25 °C against a measured 0.667 nM, about 214 times weaker. "
        "In a project comparison, only eight of 14 antibody complexes could be scored. The model put 15 of "
        "the 28 possible pairs of those eight in the measured order.",
        "The two numbers express one prediction about how tightly the proteins hold together. At the "
        "same temperature, a more negative binding energy means tighter predicted binding. The program "
        "converts that energy into a dissociation constant, where a smaller number means tighter binding.",
        "https://wenmr.science.uu.nl/prodigy/method",
        basis=(
            "PRODIGY was fitted to measurements of how tightly 81 pairs of proteins bound. The project also "
            "compared one antibody fragment with a separate measurement."
        ),
        significance=(
            "A model can put two proteins in a plausible arrangement and still miss their binding strength "
            "by a large amount. A measurement of the pair can resolve that uncertainty."
        ),
    ),
    "toxscan": Evidence(
        "published_benchmark",
        "The authors trained the model ten times and evaluated it on the study's test sets. The first measure "
        "(AUROC) rates how well positives rank above negatives. The second counts correct labels. For the "
        "bacterial mutation test the figures were 0.879 and 87.6%, with standard deviations of 0.016 and "
        "1.2 percentage points. For rat cancer "
        "labels they were 0.775 and 72.0%. For hERG heart-channel block they were 0.671 and 65.5% at 10 "
        "micromolar, and 0.670 and 78.3% at 30 micromolar.",
        "Up to 26 fields give a yes-or-no prediction for the named test. A blank means the file gives no "
        "answer. The file also shows up to five numbers and labels them all mg/kg, even when they refer "
        "to different kinds of tests. This screen displays those numbers as supplied.",
        "https://doi.org/10.1021/acs.est.5c04614.s001",
        basis=(
            "The ToxScan authors compared their predictions with known test results. This screen reads the "
            "answers saved by ToxScan. A saved file may omit which version produced them."
        ),
        significance=(
            "A prediction about bacteria and one about a heart channel answer different questions. The "
            "five numerical results also need their own units and scale. Until those are verified for "
            "the particular test, the number cannot tell you a dose or a concentration."
        ),
    ),
    "cypstrate": Evidence(
        "published_benchmark",
        "Agreement varied by enzyme. On a scale where 1 means perfect agreement and 0 means no correlation "
        "(Matthews correlation), scores ranged from 0.37 to 0.81 when the model could leave a case "
        "unanswered. When it had to answer every case, the range was 0.32 to 0.70. The first range leaves "
        "some difficult cases out of the count.",
        "A substrate prediction means the model expects the enzyme to change the compound. An abstention "
        "leaves this question open. MACCS similarity measures resemblance to the nearest training example "
        "from zero to one. The model reports no individual confidence percentage.",
        "https://doi.org/10.3390/molecules26154678",
        basis=(
            "CYPstrate's study started with 1,831 compounds. For each liver enzyme, researchers set aside "
            "one fifth of the compounds with a known test result for that enzyme."
        ),
        significance=(
            "A substrate or non-substrate prediction passes the coverage check. An explicit abstention "
            "fails it. Missing results remain untested. Neither class establishes a clearance rate, "
            "enzyme inhibition or safety."
        ),
    ),
    "bayesherg": Evidence(
        "published_benchmark",
        "The study counted a compound as a blocker if 10 micromolar or less was enough to halve channel "
        "activity. The model found 25 of 30 blockers (83.3%) and correctly "
        "identified 12 of 14 nonblockers (85.7%). It missed five blockers and flagged two nonblockers. Two "
        "checks of this installation gave 0.9593 for dofetilide and 0.000003 for ethanol. These two examples "
        "check that the model runs as expected.",
        "A score near one means the model expects a channel-blocking result in the lab test. It averages "
        "30 predictions. The two uncertainty numbers describe how much those predictions disagree and "
        "how uncertain each one is about the yes-or-no answer, on average. Both use squared units and "
        "cannot be added to or subtracted from the score as an error range.",
        "https://doi.org/10.1093/bib/bbac211",
        basis=(
            "Researchers compared BayeshERG with direct measurements of a heart-cell channel on a separate "
            "panel of 44 compounds."
        ),
        significance=(
            "This channel helps the heart reset between beats. A score of 0.9 would still leave a person's "
            "risk unknown. What happens in a person also depends on how much of the compound reaches the "
            "heart and what effect it has there."
        ),
    ),
    "delphi_psr": Evidence(
        "published_benchmark",
        "The provider tested DELPHI v4 on ten portions of its own data in turn. Its mean ranking score (ROC "
        "AUC) was 0.8821, with a standard deviation of 0.0312. A score of 1 would put every passing antibody "
        "above every failing one. Performance on an independent set of measured antibodies remains unknown "
        "here.",
        "Read the number from zero to one. Higher means cleaner in the provider's test for sticking to "
        "unrelated proteins. Lower scores suggest stickier antibodies. This scale describes sticking, "
        "not the viscosity model's 0 to 1 range for predicting thickness. There is no established chance "
        "of passing for an individual antibody.",
        "https://github.com/proteininnovation/delphi/blob/f3ce7ff9f87c673dd7ad4677d142edf9166d5e81/"
        "config/model_registry.yaml#L209-L223",
        basis=(
            "The provider's cross-validated test used antibodies with known results from a laboratory test "
            "for unwanted sticking. The data are private."
        ),
        significance=(
            "If an antibody sticks to several proteins, a positive signal can be hard to attribute to the "
            "intended one. A separate test for unwanted sticking can help explain the signal."
        ),
    ),
    "ligand_caco2": Evidence(
        "published_benchmark",
        "For large ring-shaped molecules (macrocycles) in NMMPDB, Figure S4 reports how well the GNN-MTL "
        "model put results in measured order. Rank correlations were 0.40 for passive passage across a cell "
        "layer and 0.19 for the ratio of reverse to forward passage. A value of 1 means perfect ordering. "
        "The released model was "
        "retrained on private data. Those study figures describe the earlier model.",
        "A bidirectional cell assay measures movement both ways. The screen gives two model scores, one "
        "for passage across the cell layer and one for the ratio between directions. Both use the model's "
        "own scale. An efflux score of 2 does not mean twice as much crossed in reverse. "
        "The study tracked permeability rankings modestly and efflux rankings weakly.",
        "https://doi.org/10.1021/acsomega.5c04861.s001",
        basis=(
            "The authors compared predicted and measured movement across cells in an external macrocycle "
            "test of an earlier model."
        ),
        significance=(
            "A large ratio in a lab test could mean more compound moved in reverse, or very little moved "
            "forward. The two model scores leave that question open. The measured rates in each direction "
            "can show which explanation fits."
        ),
    ),
    "spyrmsd": Evidence(
        "published_benchmark",
        "The programs agreed to within 0.00005 angstrom on 40,439 comparisons of predicted placements. An "
        "angstrom is one ten-billionth of a metre. This tests whether the programs calculate the same "
        "distance. It gives no success rate for predicting where a molecule sits.",
        "A smaller number means the atoms other than hydrogen sit closer to their reference positions. "
        "The two files must use the same coordinate system. The screen leaves the molecule in place. It "
        "can match equivalent atoms by their chemical connections even when the files number them differently. "
        "The TEMPL pose assessment uses 2 angstroms or less as a pose recovery benchmark.",
        "https://doi.org/10.1186/s13321-020-00455-2",
        basis=(
            "The authors compared two programs that measure how far apart matching atoms are. Open Babel "
            "provided the independent RMSD implementation."
        ),
        significance=(
            "Slide an exact copy of a molecule sideways and its shape stays the same, but this distance "
            "increases. That makes the number useful for checking where the molecule sits. Its binding "
            "strength is a separate question."
        ),
    ),
    "protein_sol": Evidence(
        "published_benchmark",
        "Across 2,395 proteins used to build Protein-Sol, the correlation was 0.621. Higher predictions "
        "generally went with higher measured "
        "solubility. The same measurements helped fit the model, so the figure does not establish its error "
        "for a new protein. This screen displays the earlier Protein-Sol report that matches the sequence.",
        "A score toward one means the sequence resembles proteins that stayed dissolved in the study "
        "mixture. A score of 0.8 is a point on that scale. It does not tell you that 80 percent of the "
        "protein in your sample will stay dissolved.",
        "https://doi.org/10.1093/bioinformatics/btx345",
        basis=(
            "Protein-Sol predictions were compared with measurements of how much protein stayed dissolved in "
            "the bacterial cell-free system used to develop the model."
        ),
        significance=(
            "If a protein settles out, little may be available to give a signal in a test. Measuring the "
            "dissolved amount can explain why a test looked weak even when plenty of protein was added."
        ),
    ),
    "cellprofiler": Evidence(
        "reference_dependent",
        "The screen compares mean DAB staining, the average strength of the brown stain inside each marked "
        "tissue region. It requires an isotype or no-primary control, a comparison image made with a control "
        "antibody or without the primary antibody. Specimen, tissue, region, batch, material and imaging "
        "conditions must match. An independent calculation reproduced two reference images' measurements to "
        "within 0.000000046 on the 0-to-1 scale. No diagnostic cutoff or error rate has been established.",
        "The difference runs from -1 to +1 on an arbitrary brightness scale. If the test region averages "
        "0.6 and its control averages 0.4, the result is +0.2. A negative result means the control had "
        "more brown stain on average. Zero means equal averages. The colour alone cannot tell you what "
        "the stain attached to. That binding specificity needs separate evidence.",
        "https://cellprofiler-manual.s3.amazonaws.com/CPmanual/UnmixColors.html",
        basis=(
            "CellProfiler measures brown stain in a tissue image and in a matched reagent control field "
            "taken under the same conditions."
        ),
        significance=(
            "A dark image alone can be misleading. If the control is just as dark, the brown colour "
            "could be background. And because the number averages a whole region, a small dark patch "
            "can give the same average as a faint stain spread throughout."
        ),
    ),
    "epa_httk": Evidence(
        "published_benchmark",
        "In the earlier comparison, the predictions accounted for about one third of the variation in "
        "inferred steady blood-plasma levels (R-squared about 0.34). The current screen simulates 1,000 "
        "adults aged 18 to 79 at a fixed daily intake of 1 mg per kilogram of body weight. It uses lab "
        "measurements of how quickly human liver cells cleared the chemical and how much remained unbound "
        "in plasma. No comparison here shows how often real blood levels fall "
        "within this version's predicted range.",
        "Each value is a predicted amount per litre of plasma (the liquid part of blood), in milligrams, "
        "once regular intake has brought levels to a steady state. Half the simulated adults fall at or "
        "below the middle value. About 90 in 100 fall between the low and high values under the same "
        "daily intake per kilogram of body weight.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC4560038/",
        basis=(
            "EPA researchers compared exposure predictions from an earlier model with blood levels estimated "
            "from human studies of 74 drugs and 11 environmental chemicals."
        ),
        significance=(
            "The range shows how much blood levels can differ among the adults in the simulation. It leaves "
            "out uncertainty in the lab measurements used by the model. How often real people's blood "
            "levels fall inside that range is unknown."
        ),
    ),
    "canagliflozin_pbpk": Evidence(
        "reference_dependent",
        "The model predicted 30.37% of the dose in urine and 57.58% in stool. The study averages were 32.5% "
        "and 60.4%. The differences were 2.13 and 2.82 percentage points. This was one of 22 studies used to "
        "develop or evaluate the model. Version 0.8.0 uses a fixed 188 mg oral dose and runs for 170 hours.",
        "The first-day concentrations predict how much of the named substance is present per litre in each "
        "body location. The seven-day percentages predict how much of the labelled dose appears in urine "
        "or stool, including breakdown products. This reference run always uses canagliflozin, whichever "
        "candidate is open.",
        "https://doi.org/10.20944/preprints202601.2095.v1",
        basis=(
            "Researchers measured how much of a labelled canagliflozin dose appeared in urine and stool over "
            "seven days in six participants. This screen repeats the published drug model."
        ),
        significance=(
            "A model could recover the right total after a week even if it missed the highest blood level "
            "on day one. The comparison with the six participants checks the totals for this drug. It gives "
            "no estimate of the likely error for another compound."
        ),
    ),
    "pksim": Evidence(
        "reference_dependent",
        "The screen reads the highest value and its time directly from the export. It estimates total "
        "exposure by joining adjacent points with straight lines and adding the area below them over the "
        "sampled interval. A project check used 25 plasma measurements from three people in the study used "
        "to fit the model. The average size of a miss was 0.145 mg/L. Accuracy for this individual "
        "remains unknown.",
        "The peak is the highest concentration the simulation saved, and its time is the first time it "
        "saved that value. A coarse grid can step straight over the true peak between saved times. The "
        "area under the curve adds up concentration over time, from the first saved point to the last.",
        "https://docs.open-systems-pharmacology.org/working-with-pk-sim/pk-sim-documentation/pk-sim-simulations",
        basis=(
            "PK-Sim calculates concentrations at set times for one simulated individual. The curve comes "
            "from the chosen model, dose and body location."
        ),
        significance=(
            "A short spike and a lower level lasting hours can give the same total exposure. Looking at "
            "the peak as well as the total can reveal a difference. Both values here describe a simulated "
            "individual and the body location named in the result."
        ),
    ),
    "scscore": Evidence(
        "published_benchmark",
        "In 90.8% of the held-out pairs, the model gave the product a higher complexity score than its "
        "starting material. The model learned from about 12 million Reaxys reactions. That test measured how "
        "often the ordering agreed with the rule used to train it. It did not measure the time, cost or "
        "yield of making the compounds.",
        "Each molecule gets a complexity score from one to five. Higher means it resembles the more "
        "complex products in the model's examples. If ranks are shown, rank 1 is the lowest score in "
        "this group. Tied scores share a rank.",
        "https://doi.org/10.1021/acs.jcim.7b00622.s001",
        basis=(
            "The SCScore authors checked the model on pairs of starting materials and products from "
            "published reactions that they had set aside during training."
        ),
        significance=(
            "A score of four can take fewer steps to make than a score of two if different starting "
            "materials are available. The score alone cannot tell you the number of steps, the time "
            "needed or the cost."
        ),
    ),
    "bond_angle": Evidence(
        "reference_dependent",
        "CCD ideal-coordinate deviations are reported in degrees. CCTBX geostd angle restraints supply separate "
        "reference means and standard deviations for supported canonical protein components. The restraint "
        "assessment reports Z scores, outlier counts and reference coverage.",
        "Phenix identifies restraint deviations greater than 4 standard deviations as outliers. The local "
        "geometry criterion requires zero such outliers with complete supported reference coverage. "
        "CCD degree deviations remain descriptive.",
        "https://phenix-online.org/version_docs/1.21rc1-5114/reference/validation.html",
        basis=(
            "Two separately attributed calculations compare bonded intracomponent atom triplets with CCD ideal "
            "coordinates and CCTBX geostd angle restraints."
        ),
        significance=(
            "Local bond angles affect molecular geometry. The calibrated result needs complete coverage of "
            "supported canonical protein triplets. Binding activity requires separately measured evidence."
        ),
    ),
    "pdbcheck": Evidence(
        "source_evidence",
        "The provider flags steric and tight contacts below 2.2 angstroms. The polar count covers 2.2 to "
        "under 2.6 angstroms, and the carbon count covers carbon-involving pairs from 2.6 to under 3.0 "
        "angstroms. Its documentation supplies no calibrated error rate for design triage.",
        "Zero steric and tight contacts clears the local inter-chain contact criterion. A steric contact "
        "fails it, and a tight contact requires review because it can arise at an extreme salt bridge or "
        "metal site. Polar and carbon counts are descriptive.",
        "https://pypi.org/project/pdbcheck/0.1.0/",
        basis=(
            "PDBCheck 0.1.0 inspects heavy-atom pairs from different chains using distances and element "
            "rules, with exclusions for modeled bonds and other ineligible atoms."
        ),
        significance=(
            "A single-chain model has no eligible inter-chain pairs. Intrachain geometry requires a separate "
            "measurement, and this distance heuristic overlaps with other clash screens."
        ),
    ),
    "molprobity_geometry": Evidence(
        "reference_dependent",
        "The reference collection, Top8000, defines common and rare angles. Each percentage uses only the "
        "sites that could be checked. On the reference structure crambin, the screen and its underlying "
        "program agreed on 0 outliers among 44 backbone sites and 0 among 37 side chains. The clash count is "
        "reported per 1,000 eligible atoms and was checked against the same software. These checks give no "
        "overall accuracy rate.",
        "A Ramachandran outlier is an unusual bend in the protein's main chain. A rotamer outlier is an "
        "unusual arrangement of a side branch. The percentage for each counts how many checked sites were "
        "unusual. CCTBX aims for more than 98% favored in each group, fewer than 0.2% backbone outliers "
        "and fewer than 0.3% rotamer outliers. The clashscore counts serious overlaps per 1,000 eligible atoms.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5734394/",
        basis=(
            "MolProbity compares atom positions with patterns in high-quality protein structures. A separate "
            "calculation checks how often atoms come unusually close."
        ),
        significance=(
            "One unusual side chain out of 20 checked gives 5%. One out of 100 gives 1%. Read the count "
            "alongside the percentage when comparing models. That percentage alone cannot tell whether "
            "the unusual shape is real or comes from an error in the model."
        ),
    ),
    "tnp_profile": Evidence(
        "reference_dependent",
        "On the archived caplacizumab VHH1 model, TNP 0.1.0 reproduced both reported loop lengths. The "
        "positive-charge score changed from the published 0.5694 (amber) to 0.0000 (green) on recalculation. The "
        "release's flags were calibrated on 36 clinical-stage VHHs included in its 108-domain Fc-fusion panel. "
        "The six descriptors cover total CDR and CDR3 lengths in residues, CDR3 compactness in residues per "
        "angstrom, and the PSH, PPC and PNC patch scores on TNP's own scale. These use the NanoBodyBuilder2 "
        "model, Kyte-Doolittle hydrophobicity and pH 7.4. Accuracy against a developability assay remains "
        "unverified.",
        "This single-domain antibody profile compares loop lengths, packing and surface patches with a "
        "set of antibodies that reached clinical studies. A flag means a feature is unusual for that "
        "group. The sequence fixes the loop lengths, while the estimated patches can change when a "
        "different structure is used.",
        "https://doi.org/10.1038/s42003-026-09594-y",
        basis="TNP descriptor ranges derived from 36 clinical-stage VHH antibody domains",
        significance=(
            "A comparison with familiar antibodies can highlight an unusual feature worth examining. An "
            "independent measurement can show whether that feature actually affects the behavior of the "
            "sample."
        ),
    ),
    "vina_pose": Evidence(
        "reference_dependent",
        "For imatinib in reference structure 1IEP, Vina 1.2.7 gave -12.513 kcal/mol. Shifting the molecule "
        "by 3 angstroms gave +72.033 kcal/mol. Both values are for the same compound. This check shows how "
        "sensitive the score is to a change in position. It gives no estimate of error against measured "
        "binding for a new compound.",
        "The program scores the position you supplied. A more negative score means that position fits the "
        "program's rules better. Atoms placed too close together can give a large positive score. Similar "
        "scores alone give little reason to expect one compound to bind more tightly.",
        "https://doi.org/10.1002/jcc.21334",
        basis=(
            "AutoDock Vina scored the same molecule in its known position and again after it was shifted. "
            "The original scoring rules were fitted to measured binding data."
        ),
        significance=(
            "A placement error can change the score even when the molecule itself stays the same. A large "
            "score difference can therefore point to a problem with the modelled position."
        ),
    ),
    "ligand_alerts": Evidence(
        "reference_dependent",
        "Any matching alert counts. The program also checks mass up to 500 daltons, an oil-to-water "
        "preference estimate up to 5, up to 5 hydrogens attached to nitrogen or oxygen, and up to 10 "
        "nitrogen or oxygen atoms. The drug-likeness score (QED) uses 0.5 as its lower limit. The estimated "
        "difficulty of making the molecule uses 6 on a 1-to-10 scale as its upper limit. These are screening "
        "rules. Their accuracy for detecting interference in a particular test is unknown.",
        "An alert means part of the molecule matches a pattern on the named list. PAINS flags patterns "
        "that may distort a test reading. BRENK and NIH include other concerns, such as groups that react "
        "readily. A separate property warning tells you which numerical limit the compound crossed.",
        "https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures",
        basis=(
            "RDKit looks for chemical patterns from the PAINS, BRENK and NIH lists. It also calculates size "
            "and other properties from the molecule's structure."
        ),
        significance=(
            "A compound can match a warning pattern and still produce a genuine effect. The list name "
            "tells you what concern was raised. The match alone cannot tell you what happened in your test."
        ),
    ),
    "peptide_rbc_evidence": Evidence(
        "source_evidence",
        "Each hemolysis percentage must lie between 0 and 100. The screen displays the result only when the "
        "source accepts its controls and identifies the concentration, exposure time, species and type of "
        "sample. Washed red cells and whole blood are distinct. Each repeat retains its own units. Checking "
        "the records supplies no independent error estimate or safety cutoff.",
        "The percentage tells you how much red blood cell breakage the source reported under those "
        "conditions. Read it beside the time and concentration. Even a low percentage leaves open how much "
        "breakage would occur in another buffer or another species.",
        basis=(
            "The source supplied red-cell hemolysis readings from a test of the peptide and recorded that "
            "the test's controls worked."
        ),
        significance=(
            "Damage to red blood cells matters when a substance comes into contact with blood. The sample "
            "details show how closely the reported test matches the situation you want to understand."
        ),
    ),
    "solubility": Evidence(
        "source_evidence",
        "The check makes sure that the number, units and named method agree within each record. An "
        "inconsistent row is withheld. Different sources may have measured different properties or used "
        "different scoring scales. The reader provides no shared pass mark or independent estimate of how "
        "closely the scores match a measurement.",
        "Read the method beside each number. One source may measure how much protein stayed dissolved. "
        "Another may score how readily it forms clumps. For a score with no units, check the source's "
        "scale before reading a value such as 0.8 as 80 percent.",
        basis=(
            "The screen reads a saved result for dissolving or clumping and shows which method and source "
            "produced it."
        ),
        significance=(
            "A high value can mean more protein stayed dissolved on one scale and more clumping on another. "
            "To tell whether two samples behaved differently, compare results from the same method under "
            "similar conditions."
        ),
    ),
    "toxicology_table": Evidence(
        "source_evidence",
        "The program flags readings at or below 10,000 nanomolar. This is a project review line shared "
        "across all ten proteins. Its ability to identify harm has not been established. A bound decides "
        "only when every value it allows lies on the same side. For each protein, the screen keeps the "
        "lowest usable reading and a count, separately for each method, source, type of effect and assay.",
        "A smaller number means the source reports an effect at less compound. Check whether the source "
        "measured it in a lab or predicted it. A bound "
        "that straddles the line decides nothing. For example, a value reported only as greater than 5,000 "
        "could fall on either side of the 10,000 review line.",
        basis=(
            "The supplied table gives concentrations or upper and lower limits for effects on ten "
            "proteins, including heart channels, liver enzymes and transport proteins."
        ),
        significance=(
            "A flag identifies a reported effect to check against the exposure of interest. Which test "
            "produced the number, its units and any greater-than or less-than sign all affect its meaning."
        ),
    ),
}

_ADMET_RELEASE = "https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv"
# Each ADMET-AI head names the task it was scored on, because one release's holdout number
# belongs to that task alone and says nothing about the other heads in the same package.
for _key, (_basis, _summary, _interpretation, _significance) in {
    "ligand_solubility": (
        "The ADMET-AI authors compared predicted water solubility with AqSolDB, a collection of published "
        "measurements for many different compounds.",
        "ADMET-AI 2.0.1 lists 9,980 compounds across the full task. The original database lists 9,982 "
        "from nine sources. Across test runs, predictions accounted for about 82% of the variation on "
        "average (R-squared 0.817). The average size of a miss was 0.692 on the base-ten logarithm of "
        "molar solubility, "
        "equivalent to roughly a factor of five on the concentration scale. An individual miss can be "
        "larger.",
        "A negative score can still mean some compound dissolves. For example, -3 predicts one millimole "
        "per litre of water. At -2 the prediction is ten millimoles per litre. The actual amount can vary "
        "with the solid form and the acidity of the water.",
        "Adding the same amount of two powders to water can leave very different amounts dissolved. "
        "A small effect in a lab test is easier to interpret if you know how much of the compound was "
        "actually in solution.",
    ),
    "ligand_ames": (
        "The ADMET-AI authors compared the model with known bacterial mutation-test results on compounds set "
        "aside for a holdout test.",
        "ADMET-AI 2.0.1 lists 7,255 compounds for the full task. Across test runs, the ranking score "
        "averaged 0.882 (ROC AUC), where 1 would put every positive above every negative. The average "
        "precision was 0.896. It summarizes how "
        "well positive tests stay near the top as more results are included. The release table gives neither "
        "the test count nor an error range for a single prediction.",
        "A higher score means the model expects a positive Ames test. A positive result means more bacteria "
        "showed a particular DNA change after exposure to the chemical than in the comparison group. "
        "For example, the model ranks a compound scored 0.8 above one scored 0.3. "
        "The study did not establish how often compounds scoring 0.8 would actually test positive.",
        "A high score raises a question that the bacterial test can answer. A low score can miss a "
        "compound that causes mutations. Estimating cancer risk in people takes other kinds of evidence.",
    ),
    "ligand_microsomal_clearance": (
        "The ADMET-AI authors compared predictions with AstraZeneca measurements from a lab preparation "
        "containing enzymes from human liver cells, called microsomes.",
        "ADMET-AI 2.0.1 lists 1,102 compounds for the full task from assay CHEMBL3301370. Across test "
        "runs, predictions accounted for about a quarter of the variation on average (R-squared 0.277). "
        "The average size of a miss was 26.74 "
        "microlitres per minute per milligram of microsomal protein. That unit expresses the volume cleared "
        "per minute for a given amount of the lab preparation.",
        "Higher values predict faster breakdown by liver enzymes. Imagine two results of 40 and 45 "
        "microlitres cleared per minute for each milligram of protein in the lab sample. The gap is 5. "
        "The model's average miss was about 27 in those units, so that gap gives little reason to say "
        "which compound breaks down faster.",
        "This result can help explain why the original compound disappeared from a liver-enzyme sample. "
        "To find out how long it stays in a person, you also need to know where it goes and how it "
        "leaves the body.",
    ),
    "ligand_dili": (
        "The ADMET-AI authors used a holdout test of predictions against historical labels for drugs "
        "associated with liver injury.",
        "ADMET-AI 2.0.1 lists 475 drugs in the full historical collection. Across test runs, the ranking "
        "score averaged 0.881 (ROC AUC). The average precision was 0.878, describing how well the drugs "
        "labelled for injury stayed near the top of the ranked list. The release table does not identify "
        "which drugs were in the test. "
        "The study labels differ from those in FDA DILIrank 2.0.",
        "A higher score means the model more strongly expects the drug to carry a liver-injury label. "
        "The study counted drugs. It did not count how many people taking each drug developed "
        "liver injury. A score of 0.8 therefore tells you little about an individual person's risk.",
        "Two drugs can receive similar scores even if liver problems are much rarer with one of them. "
        "To judge how often or how severely people were affected, you need the clinical evidence for "
        "that particular drug.",
    ),
}.items():
    _METHODS[_key] = Evidence(
        "published_benchmark", _summary, _interpretation, _ADMET_RELEASE,
        basis=_basis, significance=_significance,
    )

# These are computations with an observable reference, or readings from the original
# assay. Their error is defined by that reference, measurement or experimental setting.
def _group(
    keys: str, status: str, basis: str, summary: str, interpretation: str, significance: str = "",
    *, source: str = "",
) -> None:
    evidence = Evidence(status, summary, interpretation, source=source, basis=basis, significance=significance)
    for key in keys.split():
        _METHODS[key] = evidence


_group(
    "octant", "source_evidence",
    "Octant's CYP3A4 measurements come from a lab test of how much the exact compound slowed this "
    "drug-processing enzyme.",
    "The lookup reports the median of that compound's nanomolar IC50 readings, the middle concentration "
    "needed to halve enzyme activity. The converted table retained 1,084 study rows. An exact match "
    "returned 34.0843 nanomolar in a project check. A study value of 6 on the original pIC50 scale becomes "
    "1,000 nanomolar. The panel gives the number of readings but no range. Its 10,000 nanomolar flag is a "
    "project choice.",
    "A smaller number means less of this compound was needed to slow the enzyme by half in Octant's test. A "
    "blank means the lookup found no usable reading. The other nine safety proteins need their own "
    "evidence.",
    "If two medicines use the same enzyme, slowing it can change how much of one remains in the body. "
    "Whether the lab result matters depends partly on how much of the compound actually reaches that "
    "enzyme.",
    source="https://huggingface.co/datasets/openadmet/Octant_CYP_inhibition_reactivity_blog_release",
)
_group(
    "chembl_panel", "source_evidence",
    "ChEMBL collects published lab measurements for the exact compound. The original lookup groups them "
    "by assay and endpoint, the test used and the property it measured. This card reads a saved value.",
    "In a project check, terfenadine returned 41 qualifying observations across four of ten proteins. Two "
    "other compounds had none. The lookup takes a middle value only for exact readings where the unit is nanomolar. "
    "A result such as 'above 100' is left out because its exact value is unknown. "
    "Binding strength (Kd), inhibition strength (Ki), and "
    "the concentration that cuts activity in half (IC50) can give different answers. The project uses a "
    "10,000 nanomolar flag. Database updates can change which studies are available.",
    "Read the label and unit on the saved value. Binding to a protein and reducing its activity are "
    "different questions, so each assay keeps its own number. A complete ChEMBL activity export with "
    "matching chemical forms supports a decision for each assay group. Possible duplicates and validity "
    "flags require review. Generic observations remain descriptive.",
    "Separate results let you see whether a concern appeared in several tests. A disagreement can come from "
    "the test conditions, even when both groups measured the same compound.",
    source="https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions",
)
_group(
    "bindingdb_exact", "source_evidence",
    "The screen finds earlier BindingDB experiments on the same chemical structure using its full InChIKey, "
    "a code calculated from that structure.",
    "In a check of 4,000 database rows, the stored code agreed with one calculated from the structure in "
    "64.60% of rows. The lookup therefore calculates the code on both sides. Caffeine had entries for two "
    "panel proteins in a local check. It reports the middle of exact readings in nanomolar for each type of "
    "measurement, curation label and study source. Some studies measured several protein chains together. "
    "The panel's 10,000 nanomolar flag is a project rule.",
    "In the exact lookup, a protein can have a blank main value and still have lab results. Look under "
    "'opinions' for readings kept apart by test type or study. If neither place has a value, the lookup "
    "found no qualifying reading for that protein. Repeating the assay on your own material "
    "checks whether the original result holds under your conditions.",
    "A study of several proteins together can record an effect without isolating which one caused it. "
    "Knowing what the researchers actually tested makes the concentration easier to interpret.",
    source="https://bindingdb.org/rwd/bind/chemsearch/marvin/BindingDB-TSV-Format.pdf",
)
_group(
    "hpa", "source_evidence",
    "The Human Protein Atlas collects measurements of proteins in blood plasma. This card displays the "
    "saved number with the label and unit supplied for it.",
    "In a check of the Atlas lookup, albumin measured 42,500,000,000,000 picograms per litre, or 42.5 "
    "grams per litre. This verified the lookup and unit conversion for one protein. That lookup used an "
    "antibody-based measurement when available and a mass-spectrometry estimate otherwise. It gives "
    "no estimate of how much the amount varies between people.",
    "If the row says plasma concentration, the number gives the amount in a volume of plasma, the "
    "liquid part of blood. For example, pg/L means picograms per litre. If no row was saved, the "
    "amount is unknown.",
    "The unit matters. The same amount can look like a huge number in picograms or a much smaller one in "
    "grams. The original Atlas entry describes how it was measured. A person's blood level may differ "
    "from that reference.",
    source="https://www.proteinatlas.org/humanproteome/blood/blood%2Bproteome/method",
)
_group(
    "plasma_fold", "source_evidence",
    "Studies can compare how much protein two groups have in their plasma. This card displays a value "
    "saved from a comparison. The original study identifies the groups and how the value was calculated.",
    "In an albumin check, the same published group averages gave a 1.4483-fold difference whether entered "
    "as a ratio or on a logarithmic scale. This checks the arithmetic. The original comparison tool "
    "needed a named study and a chosen limit to give a verdict. Measurement accuracy depends on the study.",
    "If a study divides the amount in group A by the amount in group B, a ratio of 5 means A had five "
    "times as much. A ratio of 0.2 means A had one fifth as much. Both can be reported as a fivefold "
    "difference. To tell which group had more, look for the original ratio or signed change and the "
    "order of the groups.",
    "A fivefold difference between two group averages can still leave individual results that overlap. "
    "A single saved value cannot tell you how much variation there was within either group.",
    source="https://doi.org/10.1093/ndt/gfh354",
)
_group(
    "string_network", "source_evidence",
    "STRING collects evidence that proteins occur together in a physical complex. This card reads a "
    "saved observation from a network lookup.",
    "The reference lookup used a STRING confidence score of at least 700 out of 1,000. It found one partner for human "
    "lactase in a local check. For IL5 it found four physical partners, while the broader network listed 80 "
    "associations. At the 2,000-row limit the list may be incomplete. There is no validated partner count "
    "here for calling a protein a hub.",
    "If the row is labelled partner count, it gives the number of other proteins listed. In the original "
    "lookup, zero could mean no partner met the search rules or STRING could not match the protein's "
    "name. If there is no saved row, the count is unknown.",
    "Two proteins can belong to the same group without touching each other. Even a long partner list "
    "leaves open which proteins were together in the sample you are studying and how strongly they interact.",
    source="https://string-db.org/help/scores/",
)
_group(
    "uniref", "source_evidence",
    "UniRef50 groups similar protein sequences around a reference sequence. The original lookup counted "
    "human proteins with expert-reviewed records in one group. This card displays the saved observation.",
    "The search found no other reviewed human member for lactase in a control lookup. UniRef50 uses a "
    "minimum of 50% sequence identity when forming groups. The original lookup flagged any other listed "
    "member and marked a list reaching 25 members as incomplete.",
    "If a complete count says three other members, it means three reviewed human proteins besides the "
    "one looked up. At the original lookup's limit of 25, the count includes the protein itself and "
    "the list may continue. The original report says whether it reached that limit.",
    "A complete count of zero means no other reviewed human protein was found in that group. A related "
    "protein can still appear in a different group. The count alone tells you little about whether "
    "two proteins behave alike.",
    source="https://pmc.ncbi.nlm.nih.gov/articles/PMC4375400/",
)
_group(
    "ensembl_paralog", "source_evidence",
    "Ensembl compares the proteins made by related human genes. These genes, called paralogues, arose when "
    "an ancestral gene was copied. This card displays a saved comparison value.",
    "Ensembl returned scores for four lactase relatives. Deliberately invalidating one left three usable "
    "scores. The original lookup checked both directions for each pair and kept the higher percentage. "
    "It ran when the UniRef50 group held only the target and a comparison limit was set. Missing scores "
    "could leave the outcome unresolved even when every available score was low.",
    "If the row says percent identity, the number is the share of amino acids that matched. The same "
    "40 matches cover 80% of a protein that is 50 amino acids long and only 40% of one that is 100 "
    "amino acids long. The original lookup used the larger percentage to find the closest relative "
    "it could score.",
    "A high percentage can come from a short relative matching just part of a longer protein. The "
    "saved percentage alone cannot tell you which relative it came from or how many other relatives "
    "had usable comparisons. Those details are in the original lookup report.",
    source="https://grch37.ensembl.org/Help/View?id=136",
)
_group(
    "cath_s95", "source_evidence",
    "The CATH search compares a protein chain with known protein parts, called domains. This card reads "
    "a number saved from the comparison. The reference check used CATH S95 version 4.4.0.",
    "The index contained 73,535 labelled domains. For ubiquitin (1UBQ), the search chose 3rulA00 from 417 "
    "matches and returned 3.10.20.90, the same CATH code as the reference reader. That checks one example. "
    "That search used the match score, relative lengths and chance-match statistics to decide how many "
    "levels to report. The cutoffs have no recorded independent validation here.",
    "The label tells you what the saved number measures. A match score alone cannot identify a family. "
    "If the original report assigned a CATH code, read it from left to right. The first parts describe "
    "the shape and how it fits together. The fourth part identifies a family with shared ancestry.",
    "The code helps you find structures for comparison. Even proteins in the same family can do different "
    "jobs, so a shared code alone cannot explain what this protein does.",
    source="https://www.cathdb.info/wiki/doku?id=about%3Aintro",
)
_group(
    "foldseek_search", "source_evidence",
    "Foldseek compares the shape of the submitted structure with structures in a collection. This card "
    "reads a saved result from that search.",
    "In a ubiquitin check the search returned 1,000 matches. The best match scored 0.8711 using the "
    "submitted chain's length and 0.9864 using the database chain's length. The project search kept the larger "
    "TM-score and labelled 0.5 or higher a known fold. That is a search rule. Its accuracy at discovering "
    "genuinely new shapes has not been measured here.",
    "A higher TM-score means the two shapes line up more closely. In Foldseek's TM-align mode, even "
    "the column called 'E-value' reports a shape score. You cannot read it as the chance of a match. "
    "A score for one pair describes only that comparison. Check how much of each chain lined up.",
    "In a model with two partners, the familiar partner can account for the best match. Its score can say "
    "very little about the other chain. A missing database match also leaves open whether that shape exists "
    "elsewhere.",
    source="https://www.nature.com/articles/s41587-023-01773-0",
)
_group(
    "mmseqs", "source_evidence",
    "MMseqs2 searches the installed collection of human protein sequences for stretches that match the "
    "submitted sequence. It can exclude the named intended target.",
    "A control using human lysozyme recovered its reference entry P61626 with every position matching "
    "across the full sequence. By default a result must match at least half the aligned letters, cover at "
    "least half of each sequence, and meet a chance-match cutoff of 0.001. Among qualifying results the "
    "screen reports the one with the highest alignment score. These project rules have no measured accuracy "
    "for predicting cross-reactions.",
    "If the saved row reports sequence identity, 0.7 as a fraction and 70 as a percentage both mean "
    "seven out of ten aligned positions matched. In the project's own report, a zero with no matching "
    "protein named means the search found none under its rules. A missing row leaves the outcome unknown.",
    "Sharing sequence can help explain why two proteins look related in an analysis. A physical interaction "
    "or an effect on a different protein requires its own evidence.",
    source="https://github.com/soedinglab/MMseqs2/wiki#how-does-mmseqs2-compute-the-sequence-identity",
)
_group(
    "posebusters", "reference_dependent",
    "PoseBusters checks whether a molecule's proposed three-dimensional shape obeys basic chemical and "
    "physical rules. With a protein present it also checks the space between the partners.",
    "Version 0.6.5 requires 12 checks for a molecule alone and 22 when a protein is included. The checks "
    "cover such features as bond lengths, flat rings and crowding. A missing check leaves the result "
    "incomplete. The project accepts a saved batch rate only when every molecule was assessed. A rate "
    "calculated only from readable molecules answers a different question.",
    "A failed rule tells you what looked unusual in the drawing. A pass means all required checks in that "
    "mode passed. It still leaves open whether the molecule actually takes that shape when it binds.",
    "An apparent contact can come from atoms occupying the same space in a model. The named failure gives a "
    "reader a reason to question the picture before attributing a biological effect to it.",
    source="https://pubs.rsc.org/en/content/articlehtml/2024/sc/d3sc04185a",
)
_group(
    "stereochemistry", "reference_dependent",
    "The screen checks whether atoms around a centre or double bond are arranged the same way as in the "
    "supplied reference molecule.",
    "A biotin model scored 1.0 against itself and 0.0 against its mirror image. A control with mismatched "
    "atom order was rejected. The calculation reports separate results for four-sided centres, other "
    "centres and double bonds. In its own output 1 means all assessed features matched. An imported result "
    "may instead use a percentage. These examples give no overall error rate.",
    "Two drawings can connect the same atoms in different three-dimensional arrangements, like left and "
    "right hands. When the program includes 'percent_correct' in a field name, 1 means every feature "
    "it checked in that group matched. In a separately supplied result labelled as a percentage, the "
    "same agreement is 100%. A category passes if all assessed features match the reference and fails "
    "if none match. Partial agreement stays undecided. Each comparison depends on the chosen reference.",
    "A mirror-image form can behave differently in a lab test. This comparison tells you whether the "
    "two drawings agree at the places checked. Identifying which form was in the sample takes a "
    "measurement on the sample itself.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
_group(
    "ccd_geometry", "reference_dependent",
    "The screen reads saved comparisons of bond lengths inside each chemical building block with ideal "
    "lengths from the Chemical Component Dictionary.",
    "All 33 bonds in a biotin reference matched their ideal lengths. With one atom unreadable, only 30 of "
    "33 bonds contributed. With all coordinates missing, the reader withheld the average. For bonds between "
    "organic atoms, one software test uses 0.04 as a ceiling for the mean relative difference. That ceiling "
    "checks the software and has no validated general pass rate.",
    "A mean relative error of 0.02 means the checked bond lengths differed from their reference lengths "
    "by 2% on average. Both shorter and longer bonds add to the error. If the measured bond count is "
    "zero for a group, there was nothing to average for that group.",
    "If the screen measured 30 of 33 bonds, the average describes those 30. The other three could account "
    "for a problem in the drawing even when the reported average looks small.",
    source="https://www.wwpdb.org/data/ccd",
)
_group(
    "clashes", "reference_dependent",
    "The screen reads the positions of atoms in the submitted structure and counts atoms that share too "
    "little space with an unbonded neighbour.",
    "Ubiquitin had no flagged overlaps. An intentionally introduced overlap was detected across two "
    "residues distinguished by an extra letter in their labels. The rule uses a separation under 1.5 "
    "angstroms. It excludes bonded pairs and pairs in which both atoms were held fixed. Missing coordinates "
    "withheld the result. These checks test overlap detection. They give no accuracy estimate for "
    "predicting binding or folding.",
    "A value of 0.01 means one in every hundred atoms has a neighbour too close under this rule. An atom "
    "counts only once in the overall figure, even if it touches several neighbours. The total includes "
    "every atom in the file.",
    "A small fraction can hide local crowding. One atom can appear in several categories, so adding "
    "them can count it twice. The program sets no pass/fail limit for the overall fraction. A separate "
    "filter checks polymer-ligand overlaps only in runs tagged for that filter.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
_group(
    "bond_length", "reference_dependent",
    "AtomWorks checks whether the two ends of each listed bond in the model sit too far apart for the "
    "elements involved.",
    "Ubiquitin had zero flagged bonds. Stretching one bond raised the flagged fraction to 0.00329. Omitting "
    "a coordinate withheld the result. AtomWorks 3.0.4 uses limits of 1.7, 2.4 or 3.6 angstroms, depending "
    "on the elements. These examples show that the check responds to a known change. They provide no "
    "general error rate. The approved file check passes only when the flagged fraction is exactly zero.",
    "A value of 0.01 means one in every hundred listed bonds stretches too far for the two elements it "
    "joins. Zero means every checked bond stayed within its upper limit. A bond can be unusually short "
    "and still pass this check.",
    "A very long bond in a drawing can come from an atom in the wrong place or a line joining the wrong "
    "pair. A misplaced atom distorts the shape. A wrong connection changes which atoms the file says are "
    "joined.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
_group(
    "interface_geometry", "reference_dependent",
    "The screen uses the selected chain and its partners in the model to measure surface hidden where they "
    "meet, nearby atom pairs and how closely their shapes fit.",
    "For the known two-chain structure 1TIM, 3,239.869 square angstroms of surface became hidden across "
    "both sides. Separating the partners gave zero buried area. Other readings count close atom pairs and "
    "estimate polar contacts from atom positions. Each has its own scale. No comparison here establishes a "
    "binding-strength cutoff from any of these numbers.",
    "The area adds up the surface on both partners that becomes hidden when they touch. A broad contact "
    "gives a larger area. Some counts suggest where atoms could form hydrogen bonds. Without hydrogen "
    "positions they remain estimates.",
    "Two drawings of the same pair can bury the same amount of surface while placing different atoms "
    "together. Reading the area alongside the contact counts makes that difference visible.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
_group(
    "prolif", "reference_dependent",
    "ProLIF looks at one three-dimensional arrangement and identifies pairs of chemical building blocks "
    "that meet its rules for particular types of contact.",
    "In a local check, one supplied docking example gave eight contact flags. Moving the partners apart "
    "gave zero. The screen groups eight ProLIF rule names into five types, including hydrogen bonds and "
    "contacts between charged groups. Each original rule flags a pair only once. This confirms the response "
    "to separation. No pass count or measured binding error has been established.",
    "A number counts contact flags of that type between pieces of the two molecules. Several atom pairs can "
    "satisfy one rule for the same pieces and still count once. A pair can also satisfy more than one rule. "
    "Where the model puts the hydrogens can change the counts.",
    "The pattern can reveal why two proposed arrangements look different even when their totals agree. A "
    "counted contact is a feature of that drawing. An experiment would be needed to confirm it in a sample.",
    source="https://prolif.readthedocs.io/en/v2.1.0/source/modules/interaction-fingerprint.html",
)
_group(
    "geometric_fingerprint", "reference_dependent",
    "Native heavy-atom proximity counts use distances in the supplied drawing to find nearby atoms and ring "
    "centres on different molecules. Heavy atoms are atoms other than hydrogen.",
    "One test structure gave 65 close pairs in the water-avoiding category and zero in every category after "
    "the partners were separated. An example rule is hbond 3.5 on N/O/F pairs, meaning nitrogen, oxygen or "
    "fluorine atoms within 3.5 angstroms count as possible hydrogen partners. The distance check cannot "
    "confirm a bond or assign a validated pass mark.",
    "Each tally counts neighbours close enough for one of this screen's rules. Two atoms may qualify by "
    "distance even if their orientations rule out the suggested contact. The counts are not on the "
    "per-residue scale of the typed ProLIF method, which groups atoms by their chemical building blocks.",
    "One close pair and several close pairs can all belong to the same part of a molecule. Keeping track of "
    "what was counted prevents a crowded drawing from looking like stronger experimental evidence.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
_group(
    "contact_surface", "reference_dependent",
    "Distance-weighted contact surface measures the area on the facing partners that lies close to the "
    "selected chain. Nearby points contribute more to the total.",
    "The known two-chain structure 1TIM gave 995.78 square angstroms on the side facing the selected chain. "
    "Pulling the partners apart gave zero. A missing chain or unusable coordinates gave no reading. This "
    "checks which side and distances are measured. No laboratory binding measurement has established a pass "
    "mark.",
    "The value describes close contact on one side. Switching the selected chain changes the side being "
    "measured. This is not the buried-area number, which includes both sides and uses a different rule. "
    "Zero means no contact was found. A blank means the area could not be measured.",
    "A difference between two values can come from measuring opposite sides of the same pair. Knowing the "
    "side and the area definition lets you compare like with like.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
_group(
    "dockq", "reference_dependent",
    "The DockQ v2 reference-complex score compares how partners meet in a model with how they meet in a "
    "known structure. It considers both contacts and positions.",
    "The 1TIM structure scored 1.0000 against itself and 0.0111 after one partner was moved away. Published "
    "bands start at 0.23 acceptable, 0.49 medium and 0.80 high. Values below 0.23 fall in the incorrect "
    "band. The overall score ranges from 0 to 1. A separate sum across interfaces can exceed 1 and reached "
    "3.0 for three matching interfaces. The controls give no general error rate for this project.",
    "An overall DockQ score near one means the partners fit together much as they do in the reference. "
    "A sum adds the scores for all the places where partners meet and can exceed one. DockQ is not the "
    "same scale as the Fnat fraction, which tells you how many reference contacts reappeared.",
    "Two proteins can each have a plausible shape yet be placed on the wrong sides of one another. DockQ "
    "tests their placement when a reference is available. It leaves their binding strength an open "
    "question.",
    source="https://doi.org/10.1093/bioinformatics/btae586",
)
_group(
    "lddt", "reference_dependent",
    "All-atom lDDT from Biotite compares the spacing of nearby atoms in the model with their spacing around "
    "the same atoms in a reference.",
    "An identical structure and a copy shifted as a whole both scored 1.0. Moving atoms locally lowered the "
    "score to 0.8738. Averaging two predictions gave 0.9369. The setting called inclusion_radius 15.0 "
    "selects neighbours within 15 angstroms in the reference. Missing or mismatched atom sets can leave the "
    "result unmeasured. No universal pass threshold has been established here.",
    "A score near 1 means pairs of atoms that are neighbours in the reference kept similar distances in "
    "the model. Turning the whole model leaves that score unchanged. It is not a distance in A like the "
    "C-alpha screen reports. Here A stands for angstrom, a unit of length.",
    "The score averages many comparisons. If most nearby atoms keep their spacing, the score can be "
    "high even when one small region looks quite different. The overall number cannot show where that happened.",
    source="https://www.biotite-python.org/latest/apidoc/biotite.structure.lddt.html",
)
_group(
    "fnat", "reference_dependent",
    "This compares which building blocks touch across two chains in the model and a reference. The CAPRI "
    "5.0 A heavy-atom cut counts a pair when atoms other than hydrogen lie within five angstroms.",
    "The reference matched all 124 of its own contacts. With the partners separated the model recovered "
    "zero. The main fraction counts recovered contacts out of all reference contacts. The second fraction, "
    "fnonnat, counts extra contacts out of all model contacts. Both depend on matching the chain labels and "
    "residue numbers. These checks give no binding-strength or accuracy threshold.",
    "A Fnat of 0.5 means half the reference contacts reappeared. The second fraction, fnonnat, tells you "
    "what share of the model's contacts were extra. If the model has no contacts and the reference does, "
    "Fnat is zero and fnonnat has no value. Fnat uses a different scale from the banded DockQ score.",
    "A model can recover every known contact and still add several that the reference lacks. Reading both "
    "fractions helps you see that difference. Inconsistent chain labels can also make contacts appear "
    "missing.",
    source="https://pmc.ncbi.nlm.nih.gov/articles/PMC11458157/",
)
_group(
    "ca_rmsd", "reference_dependent",
    "The screen lines up one backbone atom from each matching protein position in the partial-diffusion "
    "output and its starting structure. It measures how far those points differ.",
    "In a ubiquitin check, pairing atoms by file order gave a misleading distance of 12.637 angstroms. "
    "Pairing all 76 positions by identity brought the distance within 0.000003 A (angstroms) of zero. "
    "Moving eight atoms gave 1.628457 angstroms, matching an independent calculation. The panel has no pass "
    "cutoff.",
    "After the two structures are lined up, a number near zero means the matching backbone points nearly "
    "coincide. A few large shifts can raise the number even when most points barely move. This is a "
    "distance in angstroms, not on the 0-to-1 scale of the local distance agreement score.",
    "This comparison tells you how closely the model kept its starting shape. A small distance is possible "
    "even when both files contain the same mistake. It also leaves open how far other atoms moved around "
    "the backbone.",
    source="https://www.biotite-python.org/latest/apidoc/biotite.structure.superimpose.html",
)
_group(
    "openfe", "reference_dependent",
    "OpenFE simulates each pair of compounds both with the protein and in liquid alone. In the saved "
    "hybrid-topology repeats, both legs are needed to estimate the difference in binding.",
    "On nine published TYK2 comparisons, this reader matched OpenFE 1.13.0 at the displayed precision, "
    "including all 54 repeat estimates and their sampling errors. The difference is reported in kcal/mol, a "
    "unit of energy per amount of material. The spread across repeats is kept separate from the uncertainty "
    "within each run. With only one repeat, the spread is unknown. That agreement checks how the files were "
    "read. The error against laboratory measurements remains unknown.",
    "For the two compounds in the stated order, a negative difference predicts tighter binding for the "
    "second. Swapping their order reverses the meaning. If the difference is small compared with the "
    "uncertainty, the ordering is hard to distinguish. Measured binding for both molecules can check that "
    "prediction.",
    "Two compounds can trade places in the predicted order from one repeat to another. The uncertainty "
    "helps you see when a small apparent advantage could come from variation between runs.",
    source="https://docs.openfe.org/en/stable/reference/cli/gather.html",
)
_group(
    "alchemlyb", "reference_dependent",
    "Alchemlyb calculates the energy change for one stage of a simulation, using samples from points "
    "between its start and end. This card reads a saved value.",
    "For benzene in water, separate stages gave +1.8461 with a standard error of 0.0175 and -1.8262 with a "
    "standard error of 0.0382 kcal/mol for electric and van der Waals interactions, respectively. The check "
    "covered 84,021 samples at 21 points, with the first 4 nanoseconds at each point excluded. The errors "
    "estimate how uncertain each stage's energy change is because the simulation used a limited sample. "
    "There was no comparison with measured binding.",
    "Check the label. An energy change tells you how much one stage added or subtracted in the stated "
    "direction. A standard error tells you how uncertain that estimate is because the simulation used a "
    "limited sample. A saved row can report either number on its own.",
    "A precise result for one piece can leave the overall result uncertain. Looking at all required pieces "
    "and their directions helps you see which question the calculation can actually answer.",
    source="https://alchemlyb.readthedocs.io/en/stable/estimators/alchemlyb.estimators.TI.html",
)
_group(
    "pmx", "reference_dependent",
    "With the original simulation records, PyMBAR repeats the energy calculation in a saved pmx report.",
    "In three examples in water, the energy changes were -8.85, -8.86 and -9.15 kJ/mol. Their estimated sampling "
    "errors were 0.33, 0.32 and 0.34 kJ/mol. This check uses the recorded temperature and work in both directions. "
    "Both the energy and its calculated error must agree to the precision printed in the report. A second error "
    "based on random resampling is recorded if available. It is outside this check.",
    "With the original work files, the screen checks whether it can reproduce the reported energy change. "
    "A separately attached value is shown as supplied. A sampling error describes uncertainty from the "
    "limited sample. A single step in kilojoules does not compare with the kilocalorie figures for a "
    "whole binding calculation.",
    "Reversing the direction of a change can reverse its sign. Checking the original records can catch that mix-up "
    "before someone gives the number the opposite meaning.",
    source="https://pymbar.readthedocs.io/en/master/other_estimators.html",
)
_group(
    "openmm", "reference_dependent",
    "OpenMM single-structure implicit-solvent energies for the complex and its independently prepared partners",
    "Six preparations of the same 1TIM input gave differences from -79.28 to +26.21 kcal/mol. That is a sign "
    "change with preparation alone. rescore_complex cuts the input into complex, receptor and ligand subsets via "
    "biotite, prepares each alone through PDBFixer when present, hydrogens at pH 7.0, minimised by default, then "
    "returns three OpenMM energies in kcal/mol under GBn2 and amber14-all.xml; dg_bind is E(complex) - "
    "E(receptor) - E(ligand). The -5.0 kcal/mol bar is labelled a suggested default for an external energy "
    "function; the built-in path returns untested behind independently_prepared_subsystems.",
    "The screen evaluates energies for the complex and its two partners after preparing each separately. "
    "Repeating the preparation of one reference structure even changed the sign of the difference. The three "
    "component energies can help inspect the setup, but the difference supplies no reliable ranking of binders "
    "here.",
    "A change in preparation can look like a change in binding energy. Keeping those effects apart prevents an "
    "unstable calculation from deciding which design appears stronger.",
)
_group(
    "dynamics", "reference_dependent",
    "Per-residue fluctuation measures how far each part of a protein wanders from its average position in the "
    "supplied snapshots. The original calculation lined them up so that turning the whole chain did not "
    "count as motion. This card reads a saved value.",
    "In one check, ten snapshots of a 212-part chain gave an average displacement of 0.995 angstroms (0.99487 "
    "before rounding). That calculation also reported how far the average shape lay from the first one "
    "and the radius of gyration, a measure of how spread out the chain is. This example checks the arithmetic. "
    "Agreement with movement measured in a real sample is unknown. The default settings give no pass or fail.",
    "The example gives distances in angstroms. Read the label and unit on your result. A larger fluctuation "
    "means that part of the chain moved farther from its average position. A larger radius of gyration "
    "means the chain was more spread out. That radius alone cannot tell you how much one part moved.",
    "A single picture can make every part look equally well defined. Seeing that a loop occupied several positions "
    "changes how literally you can read its position in that picture.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
_group(
    "ligand_composition", "reference_dependent",
    "The screen reads the mass listed for one small molecule in the structure file. When the file also gives a "
    "usable chemical formula, it checks the mass by adding up the atoms.",
    "The calculation uses the atomic weights behind the Chemical Component Dictionary. Seven differ from the 2024 "
    "reference values. Zinc, for example, was listed as 65.409 in the older table and 65.38 in the newer one. The "
    "screen compares the two masses at their shared precision and flags disagreements. It leaves the identity "
    "unresolved if more than one component could be the molecule.",
    "The main number is the mass in daltons listed in the file, if that value is usable. If only the "
    "formula is usable, the screen adds up the average atomic weights. When both are usable, the "
    "calculated mass appears separately. Agreement passes the file consistency check. At an exact rounding "
    "midpoint either adjacent value passes. Other differences fail. A single weight leaves the comparison undecided.",
    "A mismatch can be the first sign that the file names a different compound from the one being studied. It can "
    "also come from rounding or the atomic weights used. The formula helps tell those cases apart.",
    source="https://www.wwpdb.org/data/ccd",
)
_group(
    "protein_composition", "reference_dependent",
    "The screen counts each kind of amino acid in the sequence and uses those counts to calculate the mass of a "
    "plain, unmodified protein chain.",
    "For the reference protein ubiquitin, the calculated mass was 8,564.7366 daltons, within 0.001 dalton "
    "of Biopython's calculation. In a separate check, the counting routine could still count 75 known "
    "amino acids after one was marked unknown. The picker requires a complete sequence for a fresh result.",
    "For a new calculation, one unknown amino acid leaves both the counts and the mass blank for that chain. "
    "The mass in daltons describes a chain before changes such as attached sugars. Two chains can have "
    "the same counts and mass even if their amino acids are in a different order.",
    "If the measured protein molecules are heavier than expected, an attached group is one possible explanation. "
    "A mass match supports an identity check, but it cannot uniquely identify the protein.",
    source="https://web.expasy.org/protparam/protparam-doc.html",
)
_group(
    "sequence_diversity", "reference_dependent",
    "The screen compares the amino-acid sequences it can read from one batch. It counts exact copies and, for "
    "smaller batches, checks how closely pairs resemble each other.",
    "In a check with four entries, three could be read and two were distinct. That means one readable entry was a "
    "repeat and one entry was unreadable. For up to 200 readable chains, the screen also groups equal-length "
    "chains connected by matches at 90% or more of their positions. Larger batches have counts only. The 90% rule "
    "defines a group for this report.",
    "Eight readable files with one distinct sequence contain eight exact copies. Chains of equal length "
    "can be compared letter by letter. A second score compares five-letter stretches, even across "
    "different lengths. For one pair, 0.5 means half the distinct stretches found in either chain appear "
    "in both. Chains shorter than five letters drop out of that comparison.",
    "Two different sequences can still belong to the same group. For example, the first and third "
    "sequences can each resemble the second closely enough to join its group, even if they differ more "
    "from each other. A group count alone can hide those differences.",
    source=f"{_METHOD_REVIEW}#results-by-method",
)
# Each physicochemical descriptor keeps its own record. They run on one scale apiece, and a
# threshold calibrated for one of them says nothing about the others.
_group(
    "gravy", "reference_dependent",
    "The calculation uses the Kyte-Doolittle scale. It gives each amino acid a value for how strongly it tends to "
    "avoid water, then takes the average for the protein.",
    "For ubiquitin, this screen and Biopython both gave -0.48947, using the same published values from Arg -4.5 to "
    "Ile 4.5. Repeating the calculation checks the arithmetic. A separate sequence check uses 0.1 as an upper "
    "limit. Its accuracy for predicting how much protein will actually dissolve has not been measured here.",
    "An amino acid with a higher score more strongly prefers oil to water. A higher average says there are more "
    "water-avoiding contributions across the chain. Folding can hide those parts inside the protein, so two "
    "proteins with the same average can behave differently in water.",
    "If some protein settles out of a liquid, a test can contain less dissolved protein than expected. Measuring "
    "the amount that stays dissolved can help explain a weak test result.",
    source="https://web.expasy.org/protparam/protparam-doc.html",
)
_group(
    "instability", "reference_dependent",
    "Guruprasad\u2019s dipeptide instability index, developed by comparing amino-acid pairs in proteins "
    "with different lifetimes in cells",
    "The original study compared sequences of proteins with known lifetimes in cells. The separate sequence "
    "verdict uses the published threshold strictly below 40. This screen and Biopython both gave 36.05526 "
    "for ubiquitin. That agreement checks the calculation. Predicting melting temperature or storage "
    "lifetime would require comparison with those measurements.",
    "The index weights pairs of neighbouring amino acids. A value below 40 falls on the side associated "
    "with longer-lived proteins in the original study. The cutoff cannot be read against the hydropathy "
    "number. A melting experiment answers a separate question about how a protein responds to heat.",
    "A protein can break down in cells yet keep its shape during storage, or behave the other way around. "
    "Identify which kind of stability matters before using this flag to choose a follow-up measurement.",
    source="https://pubmed.ncbi.nlm.nih.gov/2075190/",
)
_group(
    "protein_charge", "reference_dependent",
    "The calculation uses the Bjellqvist rules to estimate electric charge from the sequence of an unmodified "
    "protein. It also looks for the acidity at which positive and negative charges balance.",
    "For ubiquitin, the calculated charge at pH 7.4 was -0.6897 and the balance point was pH 6.5616. Biopython "
    "gave the same values to four decimal places using the same rules. The search covers pH 0 to 14 and reports "
    "when it cannot find a balance point. How closely these estimates match a particular lab sample remains "
    "unknown.",
    "Net charge and the isoelectric point use different scales. A negative net charge means negative "
    "charges outweigh positive ones at the stated acidity. The isoelectric point is the pH where they "
    "should balance. If that point is missing, the net charge still applies to the pH shown.",
    "Electric charge affects how a protein moves in a test that separates molecules. The predicted balance point "
    "gives a reference for understanding why a band might appear in an unexpected place.",
    source="https://web.expasy.org/compute_pi/pi_tool-doc.html",
)
_group(
    "aggrescan", "reference_dependent",
    "AGGRESCAN sequence window profile using the Sánchez de Groot amino-acid scale for clumping tendency",
    "AGGRESCAN averages scores over stretches of 5, 7, 9 or 11 amino acids according to chain length. Its "
    "published -0.02 cutoff applies to stretches within the profile. The picker reports a length-adjusted "
    "total for the whole chain and the window length. Ubiquitin scored -13.1916 on that whole-chain scale. "
    "This reference calculation supplies no whole-chain cutoff or error against measured clumping.",
    "The screen scores short, overlapping stretches and combines them into one number for the chain. A "
    "higher total suggests a greater tendency to clump on this sequence scale. The -0.02 threshold belongs "
    "to the window-average scale. The picker reports the total and window length, so a result here does not "
    "locate a patch.",
    "Clumps can change how much protein is available in an assay. A short stretch might be tucked inside "
    "the folded protein, so measuring clumping in the intended liquid helps determine whether the sequence "
    "signal matters.",
    source="https://pubmed.ncbi.nlm.nih.gov/17324296/",
)
_group(
    "aggrescan3d", "reference_dependent",
    "Aggrescan3D estimates where a folded protein might clump. This catalogue lists the authors' program as an "
    "external executable only and can display a result supplied separately.",
    "In an external check, ubiquitin had an average score of -1.46904. Shifting the whole structure the same "
    "distance in one direction left all 76 amino acid scores unchanged. No code here runs it or reads its "
    "original output format. Those "
    "checks give no conversion from the score to the amount of clumping in a sample.",
    "The score describes the surface shown in one folded structure. The external program is never run and never "
    "read directly by this picker. A result can appear if someone supplied the observation and its units. An "
    "untested entry means there is no usable reading.",
    "Folding can bring distant parts of a chain together on its surface. That helps explain why a surface score "
    "and an average over the sequence can give different impressions of the same protein.",
    source="https://pubmed.ncbi.nlm.nih.gov/25883144/",
)
_group(
    "bindingdb_chemprop", "not_verified",
    "An earlier BindingDB message-passing network learned from atoms and bonds. Each target was tested on a "
    "chemical family split kept out of training.",
    "The study used 3,087 compound-target pairs. For Nav1.5, BCRP and BSEP, it tested 157, 107 and 43 compounds. "
    "Its errors on a logarithmic concentration scale (RMSE) were 0.626, 0.736 and 0.619. Its scores against using "
    "the test average (R-squared) were 0.439, 0.314 and -0.020. The negative value means the average did better "
    "for BSEP. These are results for the earlier model.",
    "A lower predicted concentration suggests a stronger interaction with that protein in the kind of test the "
    "model learned from. For the bile-salt pump, a guess based on the test average did better. The forest model "
    "used different test compounds, so this is not a head-to-head score.",
    "Two models can agree because they learned from related measurements. If a decision depends on a small "
    "predicted difference, a direct comparison of the compounds would give stronger evidence.",
    source=f"{_METHOD_REVIEW}#chemprop-validation",
)
_group(
    "bindingdb_forest", "not_verified",
    "Researchers checked an earlier ExtraTrees fit in this repository against BindingDB measurements for chemical "
    "families left out of training.",
    "The study used three scaffold-balanced 80/10/10 splits, grouping compounds by chemical family. Errors for "
    "Nav1.5, BCRP and BSEP were 0.592, 0.631 and 0.535 on a logarithmic concentration scale (RMSE), equivalent to "
    "factors of 3.9, 4.3 and 3.4. Agreement on ordering was 0.777, 0.715 and 0.587 across 639, 321 and 132 test "
    "rows. These results combine several types of lab test and describe the earlier model.",
    "The model estimates how much compound was associated with an effect in the underlying test. Historical misses "
    "were on a scale of about three to four times the concentration. That describes the error across many "
    "examples. An individual prediction can be farther off.",
    "The proteins listed here play different roles in the heart, in moving substances out of cells and in moving "
    "bile salts. An uncertain prediction for one of them tells you little about the others.",
    source=f"{_PROJECT_CHECKS}/src/rfproteina/disease/ligand_regressor.py#L30-L44",
)
_group(
    "anarcii", "reference_dependent",
    "ANARCII assigns standard position numbers to antibody chains. A local check used an antibody fragment with "
    "known heavy and light chains, plus a protein that is not an antibody.",
    "Version 2.0.8 numbered 120 positions on the heavy chain and 107 on the light chain of antibody 1N8Z. Swapping "
    "the order of the chains gave the same assignments. The program declined to number ubiquitin, the comparison "
    "protein. These checks cover those examples. They give no general accuracy rate or reliable cutoff for its "
    "confidence score.",
    "The numbers act like addresses. They let two people point to corresponding parts of different antibodies even "
    "when one chain has extra amino acids. This screen uses the IMGT numbering system and proposes a chain type.",
    "An ordinary count from the start of a chain can put the same number in two different loops. Standard "
    "numbering makes it easier to tell whether two reports actually describe the same place.",
    source="https://github.com/oxpig/ANARCII",
)
_group(
    "antibody_chemistry", "reference_dependent",
    "This screen counts amino-acid patterns linked to chemical changes during storage or handling. One source "
    "study examined 131 clinical-stage antibodies under stress.",
    "In one particular loop, Lu and colleagues detected a change at 8 of 17 NG sites (47%) under one stress "
    "condition and at 4 of 21 DG sites (19%) under another. The two-letter codes name pairs of amino acids. In a "
    "local check the screen found 17 pattern matches across a pair of antibody chains, six in loops. That checks "
    "counting. It gives no chance of damage for a particular site.",
    "Each flag means the sequence contains a pattern seen at some sites that changed in published studies. Many "
    "sites with the same pattern remained unchanged. Zero flags means none of the patterns on this list appeared.",
    "Two batches can start with the same sequence and change differently during storage. These flags give context "
    "for a measured difference between batches. Counting flags alone cannot establish that either batch was "
    "damaged.",
    source="https://pmc.ncbi.nlm.nih.gov/articles/PMC6343770/",
)
_group(
    "bindingdb_fingerprint", "reference_dependent",
    "BindingDB supplies lab measurements for named compounds. This screen compares patterns of atoms to find "
    "measured compounds that resemble the one in the file.",
    "In a check, a reference compound matched itself and helium had no exact match. The search returns up to five "
    "matches per protein with similarity of at least 0.35 on a scale from 0 to 1. Each row gives that database "
    "compound's lowest qualifying concentration in nanomolar. These tests check whose measurement is shown. They "
    "do not establish its accuracy for a different compound.",
    "Read the compound name beside the concentration. That is what the lab tested. A higher similarity score means "
    "the two structures share more features. Even a score of 1 on this scale needs the separate chemical identity "
    "check before you call it the same compound.",
    "Two molecules can share many features yet behave differently. A related molecule's measurement makes a useful "
    "comparison, but treating it as your own result can attach a real number to the wrong sample.",
    source="https://www.bindingdb.org/rwd/bind/info.jsp",
)
_group(
    "gtopdb", "source_evidence",
    "Experts curate published measurements for named compounds in the Guide to Pharmacology. The screen looks for "
    "the same compound or a chemical relative and reports which one it found.",
    "A local check found two relatives across two target families and distinguished exact matches from similar "
    "compounds. The lookup flags a withdrawal when at least one source row reports it. The local "
    "2026.3.1 collection covers 9,365 interactions, 1,477 targets and 4,891 compounds. The search shows up to five "
    "relatives at similarity 0.4 or higher and up to six hits per family class. Those limits describe coverage.",
    "The concentration belongs to the compound and protein named in that study. A withdrawal flag of "
    "true means a source reported that the drug was withdrawn. The flag gives no reason. For both approval "
    "and withdrawal, false can mean the source said no or left the entry blank. A blank supplies no verdict.",
    "A study on a related drug can suggest a possible explanation for an unexpected result. How much weight it "
    "deserves depends on which drug the researchers actually tested and what they measured.",
    source="https://www.guidetopharmacology.org/about.jsp",
)
_group(
    "foldseek_clustering", "reference_dependent",
    "Foldseek compares three-dimensional shapes and assigns similar structures in the same batch to a group. A "
    "check used two copies of one protein and a different protein.",
    "Two copies of ubiquitin (1UBQ) grouped together, while chain A of 1TIM formed a separate group. This shows "
    "that the screen handled a known repeat and a different shape. It uses a shape-similarity cutoff (TM-score "
    "0.5). Which structures group together also depends on how much of their shapes lines up and which other "
    "structures are present.",
    "A group label means the program linked these chains by shape. Two members can both resemble a representative "
    "without closely resembling each other. The label says nothing about how well either protein works.",
    "Different names can describe almost the same shape. Counting groups alongside the number of models helps you "
    "see whether a batch really contains a variety of shapes.",
    source="https://github.com/steineggerlab/foldseek",
)
_group(
    "psea", "reference_dependent",
    "P-SEA estimates which parts of a protein form spirals, sheets or loops by tracing one backbone atom per amino "
    "acid. The local check tested what happens when those atoms are missing.",
    "Biotite 1.6.0 scored 75 amino acids in a reference structure after one backbone point was removed. Removing "
    "all those points left nothing to score. The fractions use only the parts it can score. The screen flags a "
    "longest continuous stretch of five amino acids or fewer. These checks show how gaps are handled. They give no "
    "accuracy rate against experimentally assigned shapes.",
    "A helix fraction of 0.6 means six in ten of the amino acids scored look like part of a spiral. The "
    "longest stretch tells you how many backbone points the file shows in a row without a gap. Very short "
    "stretches give the program little shape to recognize.",
    "Missing pieces can make the readable parts look mostly like loops. The loop fraction describes the "
    "shape the program saw in this file. It cannot tell how freely the protein moves in a real sample.",
    source="https://www.biotite-python.org/latest/apidoc/biotite.structure.annotate_sse.html",
)
_group(
    "deepsp", "local_benchmark",
    "DeepSP predicts features of an antibody surface from its sequence. Its training examples came from computer "
    "simulations. The local check compared our calculations with the authors' published numbers.",
    "For 16 antibodies, this implementation reproduced all 480 published values within the check's tolerance "
    "(0.01% relative difference). The largest difference was 0.0021%. A missing light chain gave no result in a "
    "local check. Agreement with the authors' numbers checks the software. It gives no measured rate of clumping "
    "in a sample.",
    "Each of the 30 values describes one of three properties in one of ten regions. They estimate water-avoiding "
    "patches or the pattern of positive and negative charge. The score for a patch gives no count of actual "
    "clumps.",
    "Two antibodies with the same overall charge can carry it in different places. The regional readings help "
    "explain what differs between their predicted surfaces before comparing how their solutions behave.",
    source="https://pubmed.ncbi.nlm.nih.gov/38827232/",
)
_METHODS["deepviscosity"] = Evidence(
    "published_benchmark",
    "In the first test, 14 of 16 calls were correct (87.5%). In a different liquid (histidine and sucrose at "
    "pH 5.8), the model called all 38 samples thick. It was right for 34 (89.5%) and missed all four thinner "
    "samples. The 102 models used 229 training antibodies. A score of 0.5 or more predicts thickness above "
    "20 centipoise at 150 mg/mL in histidine buffer at pH 6.0. The local software reproduced the original "
    "scores within 0.00000046.",
    "A high call means the model expects a concentrated antibody solution to be thick under the study conditions. "
    "The score gives a category. It does not tell you the actual thickness, and a change of liquid can change the "
    "result.",
    "https://doi.org/10.1080/19420862.2025.2483944",
    basis=(
        "Researchers tested DeepViscosity against measured thickness in two sets of concentrated antibody "
        "solutions. A separate local check compared this implementation with the original model's scores."
    ),
    significance=(
        "Thickness affects the force needed to push a solution through a needle. The second test shows why even a "
        "high overall accuracy can be unhelpful when the question is whether this particular solution will flow "
        "easily."
    ),
)
_group(
    "boltz_affinity", "not_verified",
    "Saved Boltz-2 predictions compared with the producing program\u2019s output file",
    "For the first human tankyrase-2 compound in the control, the reader recovered both values written by "
    "Boltz 2.2.1: 1.06079 for predicted log10(IC50 in micromolar) and 0.26298 for the binder score. A missing "
    "result file yields no reading. A missing binder probability or a value outside 0 to 1 is rejected. "
    "Reproducing the file checks the reader. Agreement with measured potency or binding has not been "
    "established here.",
    "The first value predicts the concentration associated with half inhibition. One step down on its "
    "logarithmic scale means a tenfold lower concentration. The other value rates how likely the model "
    "considers the pair to bind. Read the two values separately and check a concentration estimate against "
    "a matched assay.",
    "A compound can look like a plausible binder while its predicted strength remains uncertain. Keeping "
    "those questions separate helps decide whether the next measurement should establish binding or "
    "quantify the concentration response.",
)
_group(
    "gearnet", "not_verified",
    "This GearNet alpha-carbon checkpoint reads the protein's backbone shape. The local test compared its labels "
    "with the CATH catalogue for two known structures.",
    "GearNet put both 1UBQ and 1TIM in class 3. It identified different arrangements within that class (3.10 and "
    "3.20), as CATH did, even after the structures were turned or moved. The more detailed lookup has 1,472 labels "
    "for 1,336 outputs, so the tested version withheld that label. The reported training collection contained 214,564 "
    "structures before splitting. Two examples give no general accuracy rate.",
    "The first label describes the broad shape. The next describes how parts of the backbone are arranged. "
    "In the reference check, the model's label list explained the missing detail. If a label is missing "
    "from a saved result, the blank alone cannot tell you why. Agreement with a CATH lookup "
    "carries limited extra weight because both rest on the same labelling scheme.",
    "Two proteins can have the same broad shape and do different jobs. A shared label gives you a reason to "
    "compare their structures, but it gives little evidence that they act alike.",
    source="https://github.com/NVIDIA-BioNeMo/proteina",
)
