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
    summary = f"The {model} local model manifest reports held-out RMSE in log10(nM). " + ", ".join(estimates) + "."
    if missing:
        summary += " No verified estimate for " + ", ".join(missing) + "."
    return Evidence(
        "local_benchmark", summary,
        f"Read the {model} error for each protein separately. One unit on this scale is a tenfold difference in concentration. "
        "For example, a prediction of 10 and a measurement of 100 are one unit apart. The reported error "
        "summarizes the test set. It gives no individual compound a guaranteed error range, and the same compound "
        "can appear in more than one test split.",
        basis=f"{model} predictions compared with held-out measurements grouped by chemical scaffold",
        significance=(
            f"If two compounds are close compared with the {model} error for a protein, their predicted order "
            "is a weak reason to prefer one. Measuring both under the same conditions can settle that choice."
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
                f"The installed fingerprint model scored AUROC {metrics['roc_auc']:.3f} and "
                f"{metrics['accuracy']:.1%} accuracy at 0.5 on {metrics['n_test']:,} held-out Ames structures "
                f"({metrics['test_positives']:,} positive and {metrics['test_negatives']:,} negative). "
                f"{metrics['test_fingerprint_seen_in_train']:,} test structures shared a training fingerprint.",
                f"At a score of 0.5 or higher the model predicts a positive bacterial mutation test. At that "
                f"cutoff it flagged {metrics['tp']:,} of {metrics['test_positives']:,} known positives and "
                f"identified {metrics['tn']:,} of {metrics['test_negatives']:,} known negatives as negative. "
                f"Calling every sample positive would have been right {metrics['test_positives'] / metrics['n_test']:.1%} "
                "of the time on this same set.",
                basis="Held-out Ames structures from the released ToxScan test partition",
                significance=(
                    "A missed positive could leave a potential mutation risk unexplored. A false alarm could set "
                    "aside a useful compound. A laboratory Ames test can check the prediction before that decision."
                ),
            )
    if operation == "compute" and installed and key in {"bindingdb_forest", "bindingdb_chemprop"}:
        evidence = _bindingdb_benchmark("forest" if key == "bindingdb_forest" else "chemprop") or evidence
    if evidence is None:
        evidence = Evidence(
            "not_verified", "A validation estimate for this method and endpoint has not been verified.",
            "The catalogue has no verified comparison between this output and known results for the same question. "
            "The result may be worth investigating, but its reliability for a new sample is unknown.",
            basis="Validation estimate unavailable",
            significance=(
                "If this result would change which candidate you keep, check it against a reference sample "
                "or an independent measurement first."
            ),
        )
    if operation == "recorded_evidence" and evidence.status == "published_benchmark":
        evidence = replace(evidence, summary=evidence.summary + " Check the producer version on the saved observation.")
    return evidence.as_record()


_METHODS = {
    "cellgemma": Evidence(
        "published_benchmark",
        "For treatments held out of training, the correlation between predicted and measured changes "
        "was 0.56 on Tahoe and 0.28 on SciPlex. Using each dataset's average response alone gave "
        "0.26 and 0.10, respectively. A value closer to 1 means the changes across genes followed "
        "the measured pattern more closely. It gives no probability for an individual gene.",
        "A plus or minus marks a gene predicted to respond above or below its usual response across "
        "treatments in this dataset. Earlier genes in each direction have larger predicted departures "
        "from that pattern. The numerical change compares the prediction with the control expression profile "
        "on the assay's log-normalized scale. A gene can rise less than usual and still rise above the control.",
        "https://huggingface.co/google/cellgemma-e4b",
        basis="Published comparisons of predicted and measured gene-expression changes using Pearson delta "
        "across 32 held-out splits from 10 public benchmarks",
        significance=(
            "The list describes one possible response. Another sample can name different genes. "
            "If the control is marked as unmatched, the screen reports only the ranked gene list. "
            "A lab measurement in the same type of cell can check whether a predicted change occurred. "
            "The screen has no validated use for diagnosis or treatment decisions."
        ),
    ),
    "tox21_interference": Evidence(
        "source_evidence",
        "In the blue, cell-free HEK293 assay, Tox21 called 4-methylumbelliferone active at 10 µM. "
        "Curcumin had a fitted concentration of 14.1254 µM and an inconclusive call. "
        "These examples check whether the reader preserves the original results.",
        "Some tests read light as a sign that a treatment had an effect. These experiments checked whether "
        "the compound itself fluoresced or changed the signal from firefly luciferase, the enzyme that produces "
        "light in many laboratory tests. Each result belongs to the named sample and test conditions.",
        "https://pubchem.ncbi.nlm.nih.gov/bioassay/720681",
        basis="Recorded Tox21 activity calls for exact chemical forms in thirteen light-based assay conditions",
        significance="If a compound lights up in the same color used by another test, some of that test's signal "
        "could come from the compound. A result from a different color, medium or detection method can help "
        "determine whether the original finding holds.",
    ),
    "tcplfit2": Evidence(
        "source_evidence",
        "In the EPA example TP0001366A04, the source classified the series as inactive even though the fitted "
        "AC50 of 16.65 fell within the tested range. The reader preserves both fields when supplied.",
        "Read the study's activity call first. A curve can have a calculated halfway concentration even when "
        "none of the measured responses crosses the study's cutoff. Some exports omit the activity call.",
        "https://usepa.r-universe.dev/tcplfit2/doc/tcplfit2-vignette.html#consideration-continuous-hitcalls-to-activity-calls",
        basis="EPA tcplfit2 fit to a supplied concentration series",
        significance="An inactive sample can look potent when a number is copied without its activity call. Keeping "
        "the curve and assay together lets you spot that mistake before comparing two compounds.",
    ),
    "chembl_structure_check": Evidence(
        "reference_dependent",
        "ChEMBL 1.2.4 returned no issues on a clean drawing and flagged overlapping coordinates in the control. "
        "Its penalties grade file problems. Their size has no calibration against biological activity.",
        "A warning points to something worth checking in the drawing, such as an ambiguous bond. A clean drawing "
        "can still describe a different substance from the one in the vial.",
        "https://github.com/chembl/ChEMBL_Structure_Pipeline",
        basis="ChEMBL structure-file checks and rule-specific penalties",
        significance="Several screens can appear to agree because they all read the same mistaken drawing. Checking "
        "the original file can catch a shared error before its predictions are compared.",
    ),
    "biogen_solubility": Evidence(
        "source_evidence",
        "The reader recovered 0.0899 for Mol1 and 0.5502 for Mol2 in the original Biogen table and withheld "
        "Mol3's missing value. These measurements use log10 micrograms per millilitre at pH 6.8.",
        "This is a published measurement for the matched compound in a liquid of a specified acidity. One unit "
        "higher on the reported scale means ten times as much material dissolved per millilitre.",
        "https://github.com/molecularinformatics/Computational-ADME",
        basis="Exact chemical structure matched to Biogen's pH 6.8 solubility release",
        significance="If little material dissolved, a weak response in another experiment could reflect how much "
        "compound reached the sample. The acidity and preparation of that experiment affect the comparison.",
    ),
    "msbuddy": Evidence(
        "source_evidence",
        "For the bisphenol S reference spectrum, msbuddy 1.4.1 ranked its formula first among five in the native "
        "export. This verifies one spectrum and ion form. Its estimated error applies to the top-ranked formula.",
        "A formula lists how many atoms of each element are present. Different substances can have exactly the "
        "same list. A high rank supports the proposed atom counts while leaving their arrangement open.",
        "https://msbuddy.readthedocs.io/en/latest/quickstart.html",
        basis="msbuddy formula rankings from a named mass-spectrometry feature",
        significance="A disagreement can uncover an incorrect sample assignment or a mistaken assumption about the "
        "ion measured. A match leaves the choice between same-formula compounds for another measurement.",
    ),
    "copairs": Evidence(
        "reference_dependent",
        "In a four-profile control, average precision was 1.0 for matching cross-plate repeats and 0.5 after "
        "the comparison changed. The number of eligible matches and unrelated profiles affects this scale.",
        "Imagine hiding the treatment labels and sorting the cell measurements by resemblance. A higher score "
        "means repeats of this treatment tend to appear nearer the front of the list.",
        "https://github.com/cytomining/copairs",
        basis="Cross-plate retrieval of repeated treatment profiles with copairs",
        significance="When repeated samples resemble each other on different plates, a change in cell appearance "
        "is easier to follow up. The score alone cannot identify what caused the change.",
    ),
    "thunor": Evidence(
        "reference_dependent",
        "On five constructed time points per well, Thunor recovered one doubling per 48 hours for treated cells "
        "and one per 24 hours for controls. Real estimates depend on sampling and whether growth stabilizes.",
        "Compare the treated wells with controls from the same plate. Positive growth means the counted cells "
        "increased over the fitted period. A negative rate means their number fell.",
        "https://github.com/alubbock/thunor",
        basis="Thunor growth-rate fits to repeated cell counts in treated and control wells",
        significance="Two wells can end with similar cell counts even if one culture slowed much earlier. The "
        "time series helps distinguish a sustained change in growth from the timing of the last reading.",
    ),
    "dssp4": Evidence(
        "reference_dependent",
        "DSSP 4.2.2 returned assignments for all 46 residues in the deposited crambin structure (1CRN). "
        "Incomplete backbone coordinates or a different structural model can change the assignments.",
        "The counts tell you how much of the submitted backbone forms recognizable shapes such as helices, "
        "strands or turns. They describe the shape captured in this file.",
        "https://pdb-redo.eu/dssp/about",
        basis="DSSP 4 backbone hydrogen-bond and geometry assignments",
        significance="An unexpectedly short helix can point you to a part of the model worth inspecting. Whether "
        "that helix stays formed in solution is a separate experimental question.",
    ),
    "usalign": Evidence(
        "reference_dependent",
        "Aligning crambin chain A (1CRN) to itself matched 46 of 46 residues, scored 1.0 on both chain lengths "
        "and gave zero distance error. A short shared segment can cover much less of a different reference.",
        "The program overlays two chains. Read how much of each chain lined up alongside how closely those "
        "positions matched. The two scores can differ when the chains have different lengths.",
        "https://github.com/pylelab/USalign",
        basis="US-align comparison of nominated chains against a supplied reference structure",
        significance="A close match over a small part of a protein can hide a missing domain. Seeing the coverage "
        "helps you decide whether the comparison answers your question about the whole structure.",
    ),
    "pknca": Evidence(
        "source_evidence",
        "PKNCA summaries retain their subject, analyte, interval and units. Peak concentration and time reflect "
        "the sampling schedule. An area under the curve depends on the integration interval and method.",
        "The peak is the highest concentration seen in the samples. The area describes exposure over time. "
        "A brief high peak and a lower concentration lasting longer can yield similar total exposure.",
        "https://humanpred.github.io/pknca/",
        basis="Subject-level PKNCA results from a measured concentration-time series",
        significance="A simulation can get total exposure close while missing the size or timing of the peak. "
        "Use the matching person or animal, interval and unit when checking those predictions.",
    ),
    "pybmds": Evidence(
        "reference_dependent",
        "On the five-dose reference example, the EPA logistic fit gave 44.88 ppm at 10% extra risk and a "
        "one-sided 95% lower bound of 32.59 ppm. A different endpoint, model or study changes both values.",
        "The estimate locates the dose where the fitted curve reaches the specified increase in risk above "
        "background. The lower bound shows how far down that dose could plausibly lie under the model.",
        "https://www.epa.gov/bmds/benchmark-dose-tools-suite",
        basis="EPA dichotomous benchmark-dose model fitted to observed incidence counts",
        significance="A wide gap between the fitted dose and its lower bound shows how uncertain the estimate is. "
        "A dose suitable for people would require additional evidence beyond these study groups.",
    ),
    "toxscan_fingerprint_ames": Evidence(
        "not_verified",
        "The reference fit classified 85.1% of 731 held-out compounds correctly. Calling every compound "
        "positive would have scored 84.0%. At the 0.5 cutoff it found 587 of 614 positives and correctly "
        "cleared 35 of 117 negatives. Its ranking score (AUROC) was 0.806 overall and 0.796 for the 664 "
        "test compounds whose fingerprints were absent from training. This fit learned from 6,245 "
        "structures using a 1,024-bit radius-2 Morgan fingerprint. A benchmark for a different installed "
        "fit requires a record tied to its own weights.",
        "A higher score predicts a positive result in the bacterial mutation test. At the chosen cutoff, "
        "the reference fit detected 587 of 614 test positives and correctly identified only 35 of 117 "
        "negatives. Its 85.1% accuracy looks different once you know that 84.0% of the test set was "
        "positive. The installed model can have a different track record.",
        basis="Held-out Ames test results for a reference fit of the local molecular fingerprint model",
        significance=(
            "A flag can help prioritize a bacterial mutation test. The many false alarms and the missed "
            "positives both matter when deciding how much weight to give a single call."
        ),
    ),
    "badapple2": Evidence(
        "source_evidence",
        "The publisher reports coverage of 906 NIH assays. Its scaffold scores draw on compounds tested in "
        "at least 50 assays. The underlying counts tell you how much testing supports a score. They provide "
        "no accuracy estimate for a new compound. The screen looks for exact ring-structure matches in the "
        "August 2025 release, with assay data through November 26, 2024. It accepts reported scores from 0 "
        "to 100,000 with positive tested counts and applies no pass threshold.",
        "The score summarizes past tests of molecules that share a ring structure. A high value raises "
        "the question of whether that feature helped disturb the test. Read the number of assays and the "
        "number of active results together. A reported zero and a missing database entry have different "
        "meanings.",
        "https://chiltepin.health.unm.edu/badapple2/about.html",
        basis="Historical NIH screening results for compounds that share a ring structure",
        significance=(
            "If a candidate looks active in an assay, a second test that reads activity a different way "
            "can help distinguish a genuine effect from interference."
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
        "The authors evaluated new solutes before forming the four-model ensemble. Predictions were within "
        "tenfold of measured solubility for 78.1% on SolProp and 73.8% on Leeds. The corresponding errors "
        "(RMSE) were 0.83 and 0.95 in log10 mol/L. The local 1.0.1 ensemble reports a mean and spread for a "
        "neutral, single-fragment solid in one of ten pure organic solvents at 295 to 323 K. Its spread has "
        "no verified coverage as an error interval.",
        "A higher value predicts that more of the solid will dissolve in the named solvent at the stated "
        "temperature. One step on the scale means ten times the concentration. The published tests "
        "concerned the underlying single model. To check the ensemble estimate, measure the same solid "
        "form in that solvent.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC12365040/",
        basis="Measurements on previously unseen solutes for the single model underlying fastsolv",
        significance=(
            "A solvent comparison helps choose which sample preparations to try. If some material stays "
            "solid, the concentration available in the experiment can be lower than the amount added "
            "suggests."
        ),
    ),
    "jazzy": Evidence(
        "published_benchmark",
        "Across 3,313 external Guthrie compounds, the average absolute difference from measured hydration "
        "energy was 5.89 kJ/mol. The error measure that gives larger misses more weight (RMSE) was 9.19 "
        "kJ/mol. The fit used 292 measured values. These figures apply to total hydration energy. Jazzy "
        "0.1.4 also reports three contributions to that total and three unitless hydrogen-bond strength "
        "scores. The energy benchmark does not establish the accuracy of those separate scores or of a "
        "solubility estimate.",
        "The gas-to-water energy describes how favorable it is for a molecule to move from the gas phase "
        "into water. More negative values favor water. The three other numbers describe hydrogen bonding "
        "on separate scales. For a solid to dissolve, molecules must also leave the solid, a step this "
        "calculation leaves out.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10011384/",
        basis="Jazzy hydration-energy estimates compared with independent measurements on neutral molecules",
        significance=(
            "Two solids can dissolve to different extents even if their individual molecules interact "
            "with water equally well. This estimate helps interpret the water-interaction part of that "
            "difference."
        ),
    ),
    "crest": Evidence(
        "reference_dependent",
        "No measured recovery rate is available for how often this quick search finds an observed molecular "
        "shape. CREST ranks up to 32 shapes of one neutral, closed-shell organic molecule by their "
        "calculated gas-phase energy. Each reported gap is relative to the lowest retained shape, in "
        "kcal/mol. Shapes whose atom connections or three-dimensional chemical identity change count as "
        "rejected. The search accepts 4 to 32 heavy atoms and at most 96 atoms in total and has a "
        "240-second limit.",
        "The search compares shapes of this one molecule in the gas phase. A gap near zero means a shape "
        "has nearly the same calculated energy as the lowest one found in this run. Other shapes may "
        "have been missed, and the surrounding solvent or a protein can change their order.",
        "https://crest-lab.github.io/crest-docs/page/documentation/keywords.html",
        basis="CREST 3.0.2 gas-phase quick conformer search with no measured recovery rate",
        significance=(
            "Several low-energy shapes give a reason to check whether a later result depends on the "
            "single shape chosen as its starting point."
        ),
    ),
    "espsim": Evidence(
        "published_benchmark",
        "Across about 3,000 neutral molecules, the study found mean similarity of 0.78 between two "
        "calculated charge patterns for the same molecule. That figure measures agreement between Gasteiger "
        "and quantum RESP estimates. It gives no measured accuracy for comparing two different molecules. "
        "Locally, ESP-Sim 0.0.1 reports shape overlap from 0 to 1 and electrical overlap from -1 to 1 for a "
        "pair aligned in the same coordinate frame. Neither has a pass threshold.",
        "The calculation compares two prealigned molecules in the positions supplied. A shape score near "
        "1 means they occupy similar space. For the electrical score, values near 1 mean similar "
        "positive and negative regions, while values near -1 mean opposite patterns. Changing the "
        "alignment can change both scores.",
        "https://doi.org/10.1021/acs.jcim.1c01535",
        basis="ESP-Sim shape and charge-pattern overlap, with a published comparison between two charge models",
        significance=(
            "Two molecules can have much the same outline and still present different electrical "
            "surfaces to a binding partner. Seeing both scores helps explain why a resemblance may "
            "deserve a closer look."
        ),
    ),
    "propka": Evidence(
        "published_benchmark",
        "The published errors depended on the protein group. Root-mean-square deviations were 0.79 pKa "
        "units for Asp and Glu, 0.75 for Tyr, 0.65 for Lys and 1.00 for His. These figures describe the "
        "published parameter set. A separate test of release 3.5.1 or of groups on bound ligands has not "
        "been verified here. The screen reports each eligible group's predicted and reference pKa "
        "separately and applies no pass threshold.",
        "Each value estimates the pH at which a chemical group tends to switch between holding and "
        "releasing a proton. If the test pH is close to that value, the group's charge may be "
        "particularly sensitive to the conditions. Titrating that group can check the estimate for the "
        "structure of interest.",
        "https://pubmed.ncbi.nlm.nih.gov/26596171/",
        basis="Published comparison of PROPKA estimates with measured protein residue pKa",
        significance=(
            "A binding or stability result can change with pH. Knowing which groups may change charge "
            "helps interpret differences between experiments performed in different solutions."
        ),
    ),
    "p2rank": Evidence(
        "published_benchmark",
        "The published default model recovered 71.6% of sites on COACH420 and 72.7% on HOLO4K. Without "
        "B-factors the rates were 71.2% and 72.1%. A hit required a predicted center within 4 A of a ligand "
        "atom, allowing as many top predictions as there were known ligands. The local P2Rank 2.5.1 screen "
        "uses B-factors for X-ray structures and omits them for predicted, cryo-EM and NMR structures. The "
        "study does not establish recovery rates for those other input types.",
        "The program ranks dents on a protein surface that could accommodate a small molecule. In the "
        "published tests on structures with known ligands, roughly seven in ten known sites were "
        "recovered among the top choices under the study's scoring rule. That rate does not give the "
        "chance that a particular candidate binds there.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10353840/",
        basis="Recovery of known binding pockets on ligand-bound experimental structures",
        significance=(
            "A possible pocket gives structural evidence a location to check. Confirming where a "
            "molecule binds requires evidence for the actual protein and molecule."
        ),
    ),
    "openantigens": Evidence(
        "source_evidence",
        "The snapshot catalogues 5,328 human targets. An exact UniProt identifier match retrieves the "
        "protein's membrane or secreted class and flags for a predicted structure, deposited structure, "
        "domain annotation, family context and assembly information. The November 1, 2026 snapshot is "
        "checked against the publisher's file identities. These checks establish which records are present. "
        "The index gives no accuracy estimate for candidate binding or tissue staining.",
        "The entry describes how the human protein is situated, such as whether it sits in a membrane or "
        "is secreted. Flags point to available structural or family information. An empty flag leaves a "
        "gap in this database release. Does the lookup show binding to the candidate? Only a binding "
        "experiment does.",
        "https://openantigens.org/portal_metadata.json",
        basis="Coverage of human cell-surface and secreted proteins in the November 2026 OpenAntigens index",
        significance=(
            "A protein displayed on a cell can present a different surface from an isolated piece in "
            "solution. Its location helps explain why two experiments on the same named target might "
            "give different results."
        ),
    ),
    "dimorphite_dl": Evidence(
        "published_benchmark",
        "Dimorphite-DL v1.0 returned exactly the expected charge forms for 58.8% of reference compounds, "
        "extra forms for 40.2% and incorrect forms for 0.9%. The study used pH 6.4 to 8.4 and a precision "
        "factor of 1.0. Those results do not directly validate the configured v2.1.0 release or every pH "
        "window it accepts from 0 to 14. The local screen lists formal charges without probabilities and "
        "withholds a result if the 32-state limit is exceeded.",
        "The output lists the charge forms allowed by the rules over the selected pH range. It gives no "
        "population fractions, so the first form listed need not be the most abundant. The earlier study "
        "often returned extra possibilities, and its figures describe a different software release.",
        "https://doi.org/10.1186/s13321-019-0336-9",
        basis=(
            "Dimorphite-DL charge-form rules compared with expected states on the earlier release's "
            "development set"
        ),
        significance=(
            "Charge can influence how a molecule behaves in solution. Knowing that several forms are "
            "plausible helps a reader recognize when an interpretation depends on a single assumed form."
        ),
    ),
    "qupkake": Evidence(
        "published_benchmark",
        "The authors reported RMSE of 0.5 to 0.8 pKa units across five external experimental datasets. "
        "Error varied with the site and chemical series. Training drew on 1,551,870 ChEMBL rows with "
        "calculated estimates followed by 5,637 experimental records split 80:20. The Literature, Novartis "
        "and SAMPL sets were kept separate. The local screen uses QupKake revision f7a294e with xtb 6.4.1 "
        "to estimate acidity at each nominated site and applies no pass threshold.",
        "This value estimates how readily one particular site gains or loses a proton. A value near the "
        "assay pH means that uncertainty in the estimate could affect which charged form you expect. "
        "With several interacting sites, a single site's value cannot tell you the share of every form "
        "in the mixture.",
        "https://doi.org/10.1021/acs.jctc.4c00328",
        basis=(
            "QupKake estimates of acidity at individual sites compared with five external experimental "
            "datasets"
        ),
        significance=(
            "The same molecule can carry a different charge under different test conditions. That can "
            "help explain an apparent disagreement between results and identify when an experimental "
            "acidity measurement would be informative."
        ),
    ),
    "sygma": Evidence(
        "published_benchmark",
        "The authors recovered 68% of observed metabolites somewhere in the predicted lists and 30% among "
        "the top three. Recovery depends on which transformations the search allows. SyGMa 1.1.0 ranks "
        "products within each starting molecule using 148 phase I and 27 phase II rules. It allows one to "
        "four total cycles, with one of each phase by default. A route that retains 15% or less of the "
        "parent's heavy atoms is dropped.",
        "The list shows possible products of chemical changes to the starting molecule. A higher rank "
        "gives a reason to look for a product in a sample. The published rules missed some products that "
        "were actually observed. Neither a high rank nor an omission establishes what the sample "
        "contains.",
        "https://doi.org/10.1002/cmdc.200700312",
        basis="SyGMa's published comparison of predicted products with independently observed metabolites",
        significance=(
            "The list can help interpret a new signal in a measurement by suggesting a possible "
            "identity. Keeping the search open to other products also matters when the signal has no "
            "match on the list."
        ),
    ),
    "prodigy_affinity": Evidence(
        "published_benchmark",
        "On the 81 complexes used to develop the method, predicted and measured binding energies had a "
        "Pearson correlation of 0.73 and RMSE of 1.89 kcal/mol. The local implementation reproduced the "
        "published -13.069 kcal/mol for 1TIM. In a separate comparison for durvalumab fragment 5XJ4, it "
        "predicted 142.8 nM at 25 C against a measured 0.667 nM, about 214-fold weaker. Calculations use "
        "contacts within 5.5 A between the two named protein partners. No pass threshold is set.",
        "The calculation estimates how tightly two proteins bind from contacts in their modeled "
        "arrangement. A smaller predicted dissociation constant means tighter binding. In one local "
        "comparison the prediction was about 214 times weaker than the measurement. That example "
        "illustrates uncertainty without defining an error range for every pair.",
        "https://wenmr.science.uu.nl/prodigy/method",
        basis="PRODIGY's fit on 81 measured complexes and a separate antibody-fragment comparison",
        significance=(
            "When two protein pairs have close predictions, a direct measurement on each under the same "
            "conditions can resolve which binds more tightly."
        ),
    ),
    "toxscan": Evidence(
        "published_benchmark",
        "Across ten runs, the authors reported ranking score (AUROC) and accuracy separately. Ames scored "
        "0.879 and 87.6% (standard deviations 0.016 and 1.2%). Carcinogenicity scored 0.775 and 72.0%. For "
        "hERG channel blocking, the 10 micromolar cutoff scored 0.671 and 65.5%, while the 30 micromolar "
        "cutoff scored 0.670 and 78.3%. These figures come from Tables S1 and S2. The local reader imports "
        "26 yes/no labels and five numeric outputs from a saved export without repeating that evaluation.",
        "Each yes or no is the published model's prediction for one specific test. The performance "
        "numbers describe how the model did across its test compounds. For example, overall accuracy "
        "rose when the heart-channel cutoff changed, while the model's ability to rank blockers above "
        "nonblockers barely changed. Neither number gives the chance of harm for this compound.",
        "https://doi.org/10.1021/acs.est.5c04614.s001",
        basis=(
            "The ToxScan authors' test-set results for each exported safety endpoint"
        ),
        significance=(
            "Different safety questions require different tests. Knowing which label is backed by "
            "stronger evidence helps decide which result warrants confirmation first."
        ),
    ),
    "cypstrate": Evidence(
        "published_benchmark",
        "On a stratified 20% holdout from 1,831 compounds, agreement with observed substrate labels varied "
        "by enzyme. Matthews correlation ranged from 0.37 to 0.81 when the model could leave uncertain "
        "calls unanswered and from 0.32 to 0.70 when it answered every case. Those ranges are from the "
        "authors' study. The local v0.0.25 screen reports a call for each of up to nine enzymes and a "
        "separate 0-to-1 similarity to the closest training compound.",
        "Each label predicts whether one named liver enzyme can act on the compound. The similarity "
        "score shows how much the molecule resembles the nearest training example. The study reported "
        "different results across enzymes and across modes that allow or suppress an uncertain answer.",
        "https://doi.org/10.3390/molecules26154678",
        basis="CYPstrate predictions tested on compounds held out from the authors' enzyme dataset",
        significance=(
            "Knowing which enzyme may process a compound helps interpret a metabolism experiment. The "
            "rate of breakdown and whether the compound blocks that enzyme are separate questions."
        ),
    ),
    "bayesherg": Evidence(
        "published_benchmark",
        "On the authors' external panel at a 10 micromolar cutoff, BayeshERG identified 25 of 30 blockers "
        "and correctly cleared 12 of 14 nonblockers (83.3% sensitivity and 85.7% specificity). Two local "
        "control runs gave scores of 0.9593 for dofetilide and 0.000003 for ethanol. Those controls check "
        "the installation on two examples. For a new input the screen averages 30 model draws into a 0-to-1 "
        "score and applies no pass threshold.",
        "A value nearer 1 means the model favors a positive call for blocking a heart potassium channel. "
        "On the authors' 44-compound test it detected 25 of 30 blockers and correctly cleared 12 of 14 "
        "nonblockers. Variation between model runs reflects how the model behaves on this input. A "
        "channel measurement checks the compound itself.",
        "https://doi.org/10.1093/bib/bbac211",
        basis=(
            "BayeshERG predictions compared with channel-block measurements for 44 external compounds"
        ),
        significance=(
            "This channel helps heart cells reset electrically between beats. A predicted block can "
            "guide laboratory follow-up, while the effect on a person's heartbeat depends on additional "
            "evidence, including exposure."
        ),
    ),
    "delphi_psr": Evidence(
        "published_benchmark",
        "The provider reports mean ROC AUC 0.8821, with standard deviation 0.0312, across ten internal "
        "validation folds on private paired antibodies. This measures how well the model ranked pass and "
        "fail labels for the provider's assay. Independent performance against measured results has not "
        "been verified here. The local screen returns a 0-to-1 score per paired antibody from the pinned "
        "DELPHI v4 checkpoint, for up to 64 pairs, without applying a cutoff.",
        "The model scores whether an antibody sequence resembles ones that passed a laboratory test for "
        "sticking to unrelated proteins. Higher means cleaner on this test. A lower score suggests "
        "stickier behavior. This is not the viscosity model's 0 to 1 range, and the provider's ranking "
        "result does not establish a pass probability for this particular antibody.",
        "https://github.com/proteininnovation/delphi/blob/f3ce7ff9f87c673dd7ad4677d142edf9166d5e81/"
        "config/model_registry.yaml#L209-L223",
        basis="The provider's cross-validated antibody assay results for the DELPHI v4 checkpoint",
        significance=(
            "Binding to unrelated material can contribute to a signal attributed to the intended target. "
            "A separate measurement of this kind of stickiness helps interpret that signal."
        ),
    ),
    "ligand_caco2": Evidence(
        "published_benchmark",
        "On external NMMPDB macrocycles, the published model's rank correlation with measured permeability "
        "was 0.40 and with measured efflux was 0.19. The checkpoint used here was subsequently retrained on "
        "proprietary data, so those figures describe the earlier model. The local screen returns the two "
        "Caco-2 scores separately on their native scales, with no supplied physical units or pass "
        "threshold.",
        "The two scores rank how a compound may move across a layer of cells and how strongly transport "
        "may favor the return direction. The external study of an earlier model tracked permeability "
        "rankings modestly and efflux rankings weakly. A bidirectional cell assay measures transport in "
        "both directions for the actual compound.",
        "https://doi.org/10.1021/acsomega.5c04861.s001",
        basis=(
            "Caco-2 permeability and efflux rankings from an external macrocycle test of an earlier model"
        ),
        significance=(
            "A compound can act strongly in a test tube yet cross a cell barrier poorly. The two scores "
            "identify different transport questions to investigate when interpreting exposure."
        ),
    ),
    "spyrmsd": Evidence(
        "published_benchmark",
        "On 40,439 redocked poses, the published distance calculation agreed with Open Babel to within "
        "0.00005 A. That checks the calculation. How often a docking program recovers an experimental pose "
        "is a separate comparison. The local spyrmsd 0.9.0 screen compares heavy atoms in the supplied "
        "common frame, allowing equivalent atom assignments without moving the pose. It accepts a connected "
        "fragment of 1 to 256 heavy atoms and up to 4,096 mappings. It sets no pass distance.",
        "This distance summarizes how far the heavy atoms of a docked molecule lie from their positions "
        "in the experimental reference. Smaller means a closer match in the supplied coordinate frame. "
        "Equivalent atoms can swap labels without increasing the distance. The published comparison "
        "checked the distance calculation itself.",
        "https://doi.org/10.1186/s13321-020-00455-2",
        basis="Pose-distance calculation checked against an independent RMSD implementation",
        significance=(
            "Comparing a prediction with a known position shows whether the docking poses reproduce that "
            "example. It helps judge how much interpretation to place on proposed contacts in similar "
            "cases."
        ),
    ),
    "protein_sol": Evidence(
        "published_benchmark",
        "Hebditch and colleagues reported a correlation of 0.621 with measured solubility in a bacterial "
        "cell-free system. These measurements helped fit the model. An independent error estimate is "
        "unavailable here. The local screen reads a saved Protein-Sol report for a sequence with at least "
        "21 standard residues, preserving its percent solubility, scaled score, population reference and "
        "estimated isoelectric point. No pass threshold is applied.",
        "A higher score means the protein sequence resembles sequences that stayed more soluble in the "
        "study's bacterial cell-free system. The score is scaled from 0 to 1. A value of 0.8 does not "
        "mean that 80 percent of a prepared sample will dissolve. The intended solution and expression "
        "conditions need their own measurement.",
        "https://doi.org/10.1093/bioinformatics/btx345",
        basis="Protein-Sol predictions compared with measurements from the dataset used to fit the model",
        significance=(
            "Only the dissolved portion of a sample is available for many measurements. Knowing the "
            "amount that stays in solution helps distinguish a preparation problem from a weak "
            "biological signal."
        ),
    ),
    "cellprofiler": Evidence(
        "reference_dependent",
        "The test and control are two observed image fields. The reported difference is test mean DAB "
        "staining minus control mean DAB staining inside the supplied tissue masks. The negative field must "
        "be an isotype or no-primary control matched for specimen, tissue, region, batch, material and "
        "acquisition. CellProfiler 4.2.8 reports the individual means and medians on a normalized 0-to-1 "
        "scale. No diagnostic threshold or accuracy estimate is established for the difference.",
        "The screen subtracts the control's average brown staining from the test region's average on the "
        "same arbitrary brightness scale. A positive difference means stronger staining in the test "
        "region, while a negative value means stronger staining in the control. Repeated fields show how "
        "consistent the difference is. Binding specificity needs separate evidence.",
        "https://cellprofiler-manual.s3.amazonaws.com/CPmanual/UnmixColors.html",
        basis=(
            "Average staining in the test image compared with a matched reagent control field"
        ),
        significance=(
            "A brown region can appear in a control too. Comparing the same tissue and acquisition "
            "conditions makes it easier to judge whether the candidate adds a signal above that "
            "background."
        ),
    ),
    "epa_httk": Evidence(
        "published_benchmark",
        "An earlier study of 74 drugs and 11 environmental chemicals reported R-squared about 0.34 against "
        "human steady-state plasma concentrations inferred at an intake of 1 mg/kg/day. Coverage of the "
        "current configuration's predicted range remains unverified. The local httk 2.7.4 simulation uses "
        "1,000 modeled adults aged 18 to 79, measured human clearance and plasma binding, and the same "
        "fixed intake. It reports the 5th, 50th and 95th percentiles in mg/L without propagating "
        "laboratory-input uncertainty.",
        "The three values mark the low, middle and high parts of the predicted steady-state plasma "
        "concentrations for simulated adults at one daily intake. They describe variation among those "
        "simulations. They do not give the probability that an actual person's concentration lies in "
        "this range, and the current configuration has no verified coverage estimate.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC4560038/",
        basis="Earlier comparison of EPA httk exposure estimates with concentrations inferred from human data",
        significance=(
            "Different people can reach different circulating concentrations at the same intake. Showing "
            "that spread makes clear what a single average would hide when comparing exposure estimates."
        ),
    ),
    "canagliflozin_pbpk": Evidence(
        "reference_dependent",
        "The recorded simulation recovered 30.37% of the dose in urine and 57.58% in feces. The study means "
        "were 32.5% and 60.4%, differences of 2.13 and 2.82 percentage points. This is a check on a "
        "familiar drug in a model developed and evaluated using 22 clinical studies. The control runs model "
        "0.8.0 at a fixed 188 mg oral dose over 170 hours and also reports six first-day concentration "
        "peaks. It gives no estimate for a new candidate.",
        "This reference run always simulates the same drug. Its predicted recovery in urine and feces "
        "came within about two to three percentage points of the study averages. The study also "
        "contributed to model development, so agreement here checks expected behavior on a familiar "
        "case.",
        "https://doi.org/10.20944/preprints202601.2095.v1",
        basis="Canagliflozin model check against seven-day recovery measured in six study participants",
        significance=(
            "A reference run makes changes in the installed simulation easier to notice. Confidence in a "
            "different compound still depends on evidence for that compound."
        ),
    ),
    "pksim": Evidence(
        "reference_dependent",
        "No comparison with measured concentrations is recorded for the selected model. For one simulated "
        "individual, PK-Sim 12.3.173 reports the highest exported concentration and its sampled time. The "
        "area under the curve covers only the sampled interval, using the export's concentration and time "
        "units. The screen fits no peak between time points and applies no exposure cutoff. Population runs "
        "are excluded.",
        "The curve predicts concentrations over time for the selected person, dose, and blood or tissue "
        "location. The displayed peak is the largest value in the exported file. A coarse grid can step "
        "straight over the true peak. The area under the curve covers only the times shown.",
        "https://docs.open-systems-pharmacology.org/working-with-pk-sim/pk-sim-documentation/pk-sim-simulations",
        basis="Concentration estimates taken at the exported times of one configured PK-Sim simulation",
        significance=(
            "Peak concentration and the length of exposure answer different questions. The time points "
            "and sampling location determine which measured concentration curve makes a fair comparison."
        ),
    ),
    "scscore": Evidence(
        "published_benchmark",
        "SCScore ranked the product above its reactant in 90.8% of held-out pairs. Training used roughly 12 "
        "million Reaxys reactions, so this comparison tests reaction ordering rather than agreement with "
        "measured cost or yield. The released full-Reaxys network uses a 1024-bit radius-2 chiral Morgan "
        "fingerprint and verified weights. Scores run from 1 to 5. For 2 to 256 candidates, the screen ranks all "
        "successful results from lowest complexity up, with ties sharing a rank. It withholds the ranking if any "
        "score is missing and sets no cutoff.",
        "A score closer to 5 means the molecule looks more complex under patterns learned from published "
        "reactions. The model learned how starting materials and products compare. It supplies no "
        "recipe, number of steps, yield or cost for the proposed molecule.",
        "https://doi.org/10.1021/acs.jcim.7b00622.s001",
        basis="SCScore's complexity ranking tested on held-out Reaxys reaction pairs",
        significance=(
            "Molecules with similar scores can differ considerably in the effort needed to make them. "
            "Reviewing an actual route can change which candidate is practical to obtain."
        ),
    ),
    "molprobity_geometry": Evidence(
        "reference_dependent",
        "The backbone and side-chain angle checks use quality-filtered MolProbity Top8000 reference "
        "distributions. CCTBX 2025.11 reports favored, allowed and outlier counts, with each outlier percentage "
        "calculated over the sites eligible for that check. Rotalyze uses the 8000 rotamer tables. Separately, "
        "Probe2 counts serious clashes per 1,000 eligible atoms after Reduce2 rebuilds hydrogens with flips off. "
        "That result was cross-checked against CCTBX's own clashscore. The panel reports no combined score, "
        "percentile, pass cutoff or predictive error rate.",
        "The three results highlight unusual backbone angles, side-chain angles and close contacts "
        "between atoms. Each uses its own count and scale. An outlier indicates a place to inspect in "
        "the model. On its own it cannot establish that the protein adopts a different shape.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5734394/",
        basis="MolProbity geometry references and a CCTBX cross-check of the Probe2 clashscore",
        significance=(
            "A questionable local arrangement can affect a proposed contact even when the rest of a "
            "structure looks plausible. The location of an outlier helps decide which structural claims "
            "need a closer check."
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
        "In a local control, imatinib in its 1IEP pose scored -12.513 kcal/mol. Moving it by 3 angstroms changed "
        "the score to +72.033. This shows sensitivity to the supplied coordinates. Trott and Olson fitted the "
        "scoring function to PDBbind affinities, but this local comparison establishes no held-out affinity "
        "error or pass threshold. Only Vina 1.2.7 is accepted. The reader checks the ligand is inside the box "
        "and uniquely matches each mmCIF heavy atom to both prepared PDBQT files within 0.000501 angstroms per "
        "axis before rescoring.",
        "This calculation scores the supplied position of the molecule. More negative values mean the "
        "scoring rules favor that arrangement. An unfavorable value can reflect atoms placed too close "
        "together. Small differences between scores do not establish which compound binds more tightly.",
        "https://doi.org/10.1002/jcc.21334",
        basis="AutoDock Vina 1.2.7 score for a supplied pose, checked before and after a known displacement",
        significance=(
            "Two placements of the same molecule can receive very different scores. Inspecting the pose "
            "can reveal when a ranking depends on the placement rather than a real difference between "
            "compounds."
        ),
    ),
    "ligand_alerts": Evidence(
        "reference_dependent",
        "A hit means the supplied structure matches a listed pattern. The screen has no measured rate for "
        "predicting assay interference. It uses the PAINS A, B and C lists (2010), BRENK (2008) and the NIH list "
        "from RDKit. Any match counts under a program threshold of 0. The separate property windows use mass up "
        "to 500 Da, MolLogP up to 5, NHOHCount up to 5 and NOCount up to 10. The 1997 Lipinski lipophilicity "
        "limits depend on the estimator: ClogP 5 and MLogP 4.15. This implementation uses Wildman-Crippen "
        "MolLogP. QED at least 0.5 and synthetic accessibility up to 6.0 on a 1-to-10 scale are program "
        "defaults. They supply no experimental pass mark.",
        "A flag identifies a chemical pattern associated with interference in some tests. The same "
        "pattern can occur in a compound with real activity. The size and other property limits are "
        "screening conventions. A molecule outside a window needs interpretation in the context of the "
        "intended experiment.",
        "https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures",
        basis="Published substructure alert lists and property rules applied to the supplied molecule",
        significance=(
            "A second assay with a different way of detecting activity can help distinguish a real "
            "result from interference. This avoids discarding or advancing a molecule on its structure "
            "alone."
        ),
    ),
    "peptide_rbc_evidence": Evidence(
        "source_evidence",
        "Each admitted row contains a measured hemolysis percentage from 0 to 100. The source must mark its "
        "controls as accepted. Failed, unreported or blank control status leaves the row blocked. Each "
        "measurement retains its positive concentration (uM, ug/mL or mg/mL), positive exposure time in minutes, "
        "species (one of nine) and sample type (washed red cells or whole blood). The reader counts qualifying "
        "observations and the human subset. Replicates remain separate. No units are converted, no model is "
        "fitted and no cutoff is applied.",
        "The percentage describes the extent of red blood cell breakage reported by the source test at its stated "
        "concentration and exposure time. Read each repeat alongside its controls. A low value in one "
        "setting leaves the result in another buffer or another species open.",
        basis=(
            "Supplied red-cell hemolysis readings with accepted controls for the reported assay"
        ),
        significance=(
            "This is direct evidence about the particular preparation tested. Matching those conditions "
            "helps a reader see which questions about contact with blood have already been examined."
        ),
    ),
    "solubility": Evidence(
        "source_evidence",
        "The reader checks whether each reported score can be traced to a method and source. It supplies no "
        "independent accuracy estimate or shared pass threshold across methods. It accepts a finite numeric "
        "score from the run's solubility.tsv or solubility.csv. Conflicting scores, method names or units block "
        "a row. An entire file is withheld when it exceeds 1,048,576 bytes or 32 rows. A native per-residue "
        "Aggrescan3D export uses a different format and is rejected.",
        "Each row carries a result from the named source. Check what the method measured or predicted "
        "and which way its scale runs. Scores from different methods may describe different properties, "
        "such as clumping or the amount that remains dissolved.",
        basis="Supplied solubility or aggregation results traced to each study's method and scale",
        significance=(
            "Comparing like measurements avoids ranking two candidates simply because their studies used "
            "different scales. A measurement in the intended formulation can settle a disagreement that "
            "the imported scores leave open."
        ),
    ),
    "toxicology_table": Evidence(
        "source_evidence",
        "The panel compares each reading with a program convention of 10,000 nM. A value at or below the line is "
        "flagged, and a bound decides only when every value it admits falls on one side. The threshold is shared "
        "across all ten axes and has no published calibration here. They comprise hERG, NaV1.5, five CYPs, P-gp, "
        "BCRP and BSEP. Each axis reports its lowest finite, non-negative reading and its count. The reader "
        "prefers toxicology.tsv over toxicology.csv and requires nanomolar units. A column labelled only with a "
        "protein or analyte name needs an explicit nM unit. Micromolar entries are rejected.",
        "Each entry is a reported concentration for an assay on a named protein. A smaller concentration "
        "means the reported effect occurred at a lower concentration in that assay. The project's 10 "
        "micromolar line flags results for review. A bound that straddles the line decides nothing about "
        "which side contains the true value.",
        basis="Supplied nanomolar measurements and upper or lower bounds for ten off-target proteins",
        significance=(
            "The assay name, units and any greater-than or less-than sign affect how the result can "
            "guide follow-up. A flagged laboratory measurement alone cannot establish harm at a "
            "particular exposure."
        ),
    ),
}

_ADMET_RELEASE = "https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv"
# Each ADMET-AI head names the task it was scored on, because one release's holdout number
# belongs to that task alone and says nothing about the other heads in the same package.
for _key, (_basis, _summary, _interpretation, _significance) in {
    "ligand_solubility": (
        "The provider's AqSolDB test of the ADMET-AI water-solubility model",
        "The provider reports R-squared 0.817 and a mean absolute error of 0.692 log units for 9,980 compounds. "
        "The original AqSolDB paper lists 9,982 from nine sources. One signed value per canonical graph on the "
        "base-10 logarithm of molar solubility in water; the provider row must read log(mol/L) while this screen "
        "reports log10(mol/L), and any finite number is accepted with no bounds. Five SHA-256 checked regression "
        "members run on CPU. No solubility measured here has been compared with it, and no cutoff is applied.",
        "A higher value means the model expects more of the compound to dissolve in water. A change of one unit "
        "means a tenfold change in concentration. The published average error corresponds to roughly a factor of "
        "five. An individual prediction may miss by more, especially if the salt, solid form or liquid differs "
        "from the reference data.",
        "If some material settles out, the amount dissolved can be smaller than the amount added. Knowing that "
        "difference helps explain an unexpectedly weak test result.",
    ),
    "ligand_ames": (
        "The provider's holdout test of the ADMET-AI bacterial mutation model",
        "The provider reports ROC AUC 0.882 and average precision 0.896 for a task listing 7,255 compounds. The "
        "release table leaves the split, number of repeats and variability unspecified. The screen reports one "
        "ADMET-AI v2.0.1 probability per canonical molecular graph for the TDC AMES bacterial reverse-mutation "
        "label, accepted only inside 0 to 1, from a five-member Chemprop classification ensemble whose weights "
        "are SHA-256 checked against the installed wheel and run on CPU. No Ames measurement made here has been "
        "compared with it, and the code applies no pass cutoff.",
        "A score near one means the model favors a positive bacterial mutation test. A score near zero favors a "
        "negative result. The published figures describe how the model ranked compounds with known test results. "
        "A score of 0.8 alone does not give an individual chemical an established 80 percent chance of a positive "
        "test.",
        "This flags a specific safety question early. A bacterial mutation test on the compound provides evidence "
        "about that question. Human cancer risk needs other evidence.",
    ),
    "ligand_microsomal_clearance": (
        "The provider's test of the ADMET-AI model against AstraZeneca human liver microsome measurements",
        "The provider reports R-squared 0.277 and a mean absolute error of 26.74 uL/min/mg on a task listing "
        "1,102 compounds from assay CHEMBL3301370. One ADMET-AI v2.0.1 regression value per canonical graph, in "
        "microlitres per minute per milligram of microsomal protein, accepted only as a finite number at or above "
        "zero, from the five-member CPU ensemble whose human endpoint row and bounds are rechecked before use. "
        "Nothing here has been measured against a microsomal incubation; the code sets no cutoff and claims no "
        "half-life.",
        "A higher prediction means faster disappearance in a lab preparation containing human liver enzymes. "
        "Across the published comparison the model accounted for about a quarter of the variation, with an "
        "average error of about 27 units on the displayed scale. A small difference between two predictions "
        "deserves little weight by itself.",
        "Rapid breakdown in the lab is one possible explanation for low drug exposure. Estimating how long a dose "
        "lasts in a person also requires information about the rest of the body.",
    ),
    "ligand_dili": (
        "The provider's holdout figures for ADMET-AI on historical liver-injury labels from 475 drugs",
        "The provider reports ROC AUC 0.881 and average precision 0.878 on the task drawn from 475 drugs in the "
        "historical Xu et al. set. The training split membership is unverified. The labels differ from FDA "
        "DILIrank 2.0. Each canonical graph gets one ADMET-AI v2.0.1 probability for the binary TDC DILI label, "
        "and a value is accepted only after the loader confirms the release row is the human head bounded 0 to 1. "
        "No liver measurement here has been compared with the score, and no pass cutoff is applied.",
        "A higher score means the model favors the label assigned to drugs associated with liver injury in the "
        "historical dataset. The benchmark describes how well it ordered those 475 drugs. An individual patient's "
        "likelihood of liver injury at a particular dose is a separate question.",
        "A flag gives the safety team a reason to examine liver findings and exposure together. A low score "
        "leaves that review open, particularly for drugs unlike the historical examples.",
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
    "Octant CYP3A4 measurements of inhibition for the same compound",
    "For an exact chemical identifier match, the lookup reports the median of that compound's nanomolar IC50 "
    "readings and how many were available. The converted release contains 1,084 rows and reports no spread for "
    "that median. Reads the converted CYP3A4 subset built from the OpenADMET Octant inhibition release under CC "
    "BY 4.0, whose potency column is a negative log10 molar pIC50 turned into nanomolar before storage; the "
    "unconverted table is refused at lookup, so a 6 cannot be read as 6 nanomolar when it means 1,000. The "
    "10,000 nanomolar cut stored beside the reading is this program's convention. The release measures CYP3A4 "
    "only.",
    "The database reports how much of this exact compound was needed to halve the activity of CYP3A4, an enzyme "
    "involved in breaking down many medicines. A smaller concentration means stronger inhibition in that test. "
    "If there are several readings, the middle value and the count are shown. The spread is unknown, and the "
    "other nine safety proteins are outside this lookup.",
    "The result helps flag a potential interaction with medicines that use the same enzyme. Whether it matters in "
    "practice depends partly on the concentration the compound reaches.",
)
_group(
    "chembl_panel", "source_evidence",
    "Published ChEMBL measurements for the compound, grouped by assay and endpoint",
    "IC50, Ki and Kd measurements contribute to a median only when the unit is nanomolar and the reported "
    "relation is exactly equals. Bounded readings are counted separately. Several groups can therefore have "
    "results without one overall value. Reads measured ChEMBL activity for the nominated compound, matched by "
    "InChIKey against ten named targets, CHEMBL240 for the hERG channel through CHEMBL6020 for the bile salt "
    "export pump, over the public EBI interface with no release pinned. The 10,000 nanomolar cut stored beside "
    "each axis is this program's convention.",
    "Each row summarizes published measurements for this compound in one assay. Two concentrations can describe "
    "different things, such as binding strength and the amount needed to halve activity. To keep those "
    "differences visible, each assay keeps its own number. A result reported only as above or below a limit is "
    "counted separately.",
    "Looking at the original assays can show whether an apparent safety concern rests on several consistent "
    "measurements or on one result obtained under different conditions.",
)
_group(
    "bindingdb_exact", "source_evidence",
    "BindingDB measurements matched by the full InChIKey recomputed from the submitted structure",
    "This lookup returns published measurements with their sources. Prediction error is inapplicable to the "
    "retrieval step, and matching the identifier does not verify the original assay. Reads the local BindingDB "
    "panel subset, matching on a full InChIKey recomputed from the SMILES by RDKit because BindingDB's own ligand "
    "key agreed with RDKit on only 64.60 per cent of 4,000 sampled rows. Only rows whose relation is exactly "
    "equals count; each endpoint, curation marking and study source keeps its own median in nanomolar, so several "
    "groups leave no single value. Multichain preparations are not filtered by default. The 10,000 nanomolar axis "
    "cut is this program's convention, not a published rule.",
    "The compound identifier matches a published measurement. Within the same test, a smaller concentration "
    "generally means less compound was needed for the reported effect or binding. Read the endpoint and study "
    "beside the value. A missing target entry leaves that target untested in this lookup. Repeating the assay on "
    "your own material checks whether the published result holds under your conditions.",
    "Published measurements can reveal a concern worth checking on the intended material. Keeping the study and "
    "target attached prevents a result for one protein preparation from being applied to another.",
)
_group(
    "hpa", "source_evidence",
    "Human Protein Atlas blood concentration for the matched target protein",
    "An albumin control returned 42,500,000,000,000 pg/L (42.5 g/L). This checks identity and units on one "
    "reference protein. It does not measure accuracy across donors or targets. Reads the target's blood "
    "concentration in pg/L from the Human Protein Atlas search API, requesting columns g,gs,up,blconcms,blconcia "
    "and matching the accession exactly, since the search is fuzzy. The immunoassay column is preferred as the "
    "calibrated one and the record names which answered. Published strata exist (Anderson and Anderson, Mol Cell "
    "Proteomics 1:845-867, 2002) but no concentration is published as a cut, so it stays untested until a caller "
    "names one.",
    "The number estimates how much of the target protein was found in a litre of reference blood. A large value "
    "indicates more circulating protein in that reference. The record identifies the measurement method. An "
    "individual patient's level, the amount in a particular tissue and the dose that would bind it all require "
    "other evidence.",
    "A protein present in blood can be encountered before a treatment reaches the intended tissue. Knowing its "
    "measured concentration helps researchers judge how representative their experimental samples are.",
)
_group(
    "plasma_fold", "source_evidence",
    "Reported changes in plasma protein levels from the named studies in the supplied table",
    "A fivefold fall (ratio 0.2) and a fivefold rise (ratio 5) both produce 5. Linear fold or fold_change values "
    "are folded around 1. For log2_fold_change, the magnitude is 2 raised to the absolute input value. Read from "
    "a supplied plasma_fold table, not predicted: no public per-target API reports it, UKB-PPP giving "
    "associations, not fold changes. The largest sourced magnitude for the target is a hit at or above "
    "--plasma-fold-max; with no flag it records threshold_not_set, and with no source, study, reference or doi "
    "cell, source_not_named.",
    "This gives the size of a reported difference between groups. A value of five can mean five times as much "
    "protein or one fifth as much. Both changes have the same magnitude here. When several studies are supplied, "
    "the screen reports the largest change, so consult its source for direction and context.",
    "An increase and a decrease can suggest different explanations even when this card shows the same number. A "
    "group comparison alone also leaves individual variation unknown.",
)
_group(
    "string_network", "source_evidence",
    "Physical interaction partners listed for the human target in the STRING database",
    "A control lookup returned one physical partner for human lactase. This checks retrieval for one target. The "
    "count has no verified error estimate for effects in living cells. Counts distinct physical interaction "
    "partners for one identifier from STRING's interaction_partners endpoint at species=9606, required_score=700 "
    "and network_type=physical; a response reaching the 2000 cap is recorded as censored. The physical network is "
    "asked because the score filter does not restrict evidence channel: IL5 returns 80 partners by default and 4 "
    "on physical evidence. No published absolute degree defines a hub, so the count stays untested until a caller "
    "names a cut.",
    "The count is the number of partners the database lists for this human protein under the stated evidence "
    "filter. A larger count means more recorded connections. A capped count is a lower bound. An empty response "
    "also occurs when a name cannot be resolved, so it cannot establish that the protein acts alone.",
    "The list puts a target in biological context. It identifies relationships to investigate while leaving open "
    "which ones operate in a particular tissue or change after treatment.",
)
_group(
    "uniref", "source_evidence",
    "Other reviewed human proteins in the target's UniRef50 sequence cluster",
    "A control lookup found zero other reviewed human cluster members for human lactase. This checks how a "
    "singleton is reported. Its sensitivity to all related proteins has not been established here. Counts the "
    "other reviewed human proteins sharing the target's UniRef50 cluster, so the stored quantity is a member "
    "count and not an identity; it is labelled uniref50_cluster_human_members with units human_cluster_members "
    "for that reason. The 50 per cent clustering boundary is UniProt's own (Suzek et al., Bioinformatics "
    "31:926-932, 2015). Any other member is a hit; a singleton is recorded untested, never clear, and 25 or more "
    "members is recorded as truncated.",
    "This counts other reviewed human proteins in the target's sequence cluster. Three means three listed "
    "relatives. It gives no percentage similarity to any one of them. A singleton leaves the search inconclusive "
    "because relatives outside the cluster can still share a region of interest.",
    "A named relative can provide a useful comparison when assessing whether an observed effect belongs to the "
    "intended protein. Cluster membership alone cannot show that both proteins respond alike.",
)
_group(
    "ensembl_paralog", "source_evidence",
    "Aligned protein sequences of related human genes in Ensembl Compara",
    "In a lactase control, three of four reported homologies had a usable identity score. This checks how missing "
    "comparisons are handled and leaves the biological meaning of any match a separate question. Reports the "
    "closest human paralogue's whole-alignment per cent identity, 0 to 100, labelled "
    "ensembl_compara_paralogues_identity, units percent_identity; both directions of each pair are read and the "
    "larger kept. Asked over REST for one gene symbol, type=paralogues, target_taxon=9606, only for a UniRef50 "
    "singleton and only once a caller names a paralogue identity cut, which has no default. Counts are "
    "deliberately discarded: ERBB2 holds 53 paralogues at median 17.4 per cent.",
    "The percentage describes how many aligned positions match in the closest reported human gene relative's "
    "protein. It describes the full alignment. Even a modest overall match can include a similar local region, "
    "and a high percentage does not demonstrate binding to both proteins.",
    "The identity and name of the closest relative give a concrete comparison for a selectivity assessment. The "
    "percentage alone gives no estimate of how a person would respond.",
)
_group(
    "cath_s95", "source_evidence",
    "Comparison with protein domains labelled in the CATH S95 v4.4.0 structure index",
    "For 1UBQ, the search selected 3rulA00 from 417 rows and returned CATH code 3.10.20.90, matching the authors' "
    "reader. This agreement on one example gives no held-out accuracy estimate. Reports cumulative CATH class, "
    "architecture, topology and superfamily codes for the chain of interest, from a foldseek search over "
    "CathDomainList.S95.v4.4.0 and an index of 73,535 labelled domains. A superfamily hit needs E-value under "
    "0.061144, length-ratio coverage over 0.459063 and TM-score over 0.634640; a topology hit needs 0.476641, "
    "0.741603 and 0.513274; that TM-score alone is a neighbour with no code. The six cuts carry no recorded "
    "source.",
    "The code names a group of known protein domains with a similar shape. More levels give a more specific "
    "assignment, down to a family when the match supports one. A short or missing code means the search could "
    "support only a broad group or none. The label describes resemblance and does not establish function.",
    "A family name helps readers find relevant reference structures. A broad shape match can still include "
    "proteins with very different activities, so it supports a broader comparison.",
)
_group(
    "foldseek_search", "source_evidence",
    "A Foldseek comparison with the closest structural match in the installed index",
    "A ubiquitin control returned 1,000 hits. The best query- and target-normalised scores were 0.8711 and "
    "0.9864. An accuracy estimate for detecting previously unseen folds has not been verified here. Reports the "
    "best match's TM-score, the larger of the query-length and target-length normalisations, from foldseek "
    "easy-search with --alignment-type 1. At or above 0.5 the design is recorded as a known fold, below it as "
    "novel; 0.5 is cited to Xu and Zhang, Bioinformatics 26(7):889-895 (2010), which says strictly above 0.5 "
    "while this code is inclusive at 0.5. The E-value cut is a deliberately permissive, uncalibrated 1e6.",
    "A high score means a chain resembles a structure in the searched collection. Check which chain matched and "
    "how much aligned. In a two-chain model, the known partner can supply the best hit. A low score only says "
    "that this search did not find a close shape in its index.",
    "Knowing which chain matched prevents familiar partner geometry from being mistaken for evidence about the "
    "proposed design. A database search alone cannot establish that a structure is new.",
)
_group(
    "mmseqs", "source_evidence",
    "MMseqs2 sequence alignment against the installed UniProt human reference proteome",
    "A lysozyme control matched human accession P61626 at full identity and coverage. Recovering this known "
    "sequence tests the search. Agreement with measured cross-reactivity has not been established. Reports the "
    "strongest off-target alignment's identity as a fraction 0 to 1, coverage being the smaller of query and "
    "target coverage. MMseqs2 easy-search runs at -s 7.5 against UP000005640_9606; a hit must clear identity 0.5, "
    "coverage 0.5 and E-value 1e-3, after accessions named as the intended target are dropped. All three cuts are "
    "program defaults marked suggested; no published cross-reactivity identity cut exists to adopt.",
    "The reported fraction describes matching sequence letters in the strongest human alignment that met all "
    "three search filters. Zero means no qualifying match in this reference set. Sequence resemblance can "
    "identify a related protein, but neither a match nor its absence determines what the design binds.",
    "The named match gives researchers a specific human sequence to account for when interpreting the design. "
    "Evidence of binding to that protein would have to come from a different measurement.",
)
_group(
    "posebusters", "reference_dependent",
    "PoseBusters 0.6.5 checks of chemical and geometric plausibility in the submitted pose",
    "The upstream study reports separate pass rates for all ligands and for those actually measured. Both omit "
    "all_atoms_connected and inchi_convertible. A quoted pass rate needs its denominator and rule set. "
    "PoseBusters 0.6.5 returns one boolean per rule: 12 in ligand-only mode, for sanitization, radicals, bond "
    "lengths and angles, internal clashes, ring flatness and energy, and 22 in docking mode, adding distance and "
    "volume-overlap tests against protein, cofactors and waters. An incomplete set records "
    "pose_checks_incomplete. A stored run is accepted only if measured equals total ligands and the rate sits on "
    "0 to 1.",
    "Each rule checks one feature of the proposed three-dimensional arrangement, such as a bond length or an "
    "overlap with the surrounding protein. A failure points to the feature to inspect. Passing says the checks "
    "that ran found no violation. For a batch, read the number actually checked alongside the pass rate.",
    "A suspicious pose can make a contact look convincing on screen. Finding the geometric problem helps "
    "distinguish a drawing error from a conclusion about whether the real molecules bind.",
)
_group(
    "stereochemistry", "reference_dependent",
    "Agreement of local three-dimensional arrangements with a supplied chemical reference",
    "A biotin control scored 1.0 against itself and 0.0 against its mirror. This checks two known cases. No "
    "general error rate or cutoff was established. ChiralAccuracy, in-repo, compares each stereogenic centre and "
    "E/Z double bond with a supplied reference, on ligand atoms, reporting three endpoints: tetrahedral centres, "
    "non-tetrahedral centres and double bonds. A centre counts correct when its best-matching template lies in "
    "the reference's near-tied set. Despite the percent_correct column names the values are means on 0 to 1, "
    "while an attached observation may carry a per cent unit to 100.",
    "Some atoms or double bonds can be arranged in distinct ways even when the same atoms are connected. This "
    "screen compares those arrangements with the supplied reference. A value of one on the fractional scale means "
    "every assessed feature matched. On a percentage scale the equivalent value is 100.",
    "A change in the arrangement of atoms can change which molecule the drawing represents. Checking it helps "
    "ensure that a lab measurement and a model refer to the intended chemical form.",
)
_group(
    "ccd_geometry", "reference_dependent",
    "Bond lengths inside residues compared with Chemical Component Dictionary reference lengths",
    "In the repository, 0.04 is a test ceiling on the organic-organic mean, with a 0.01 margin above the native "
    "median. The reported typical range is 1 to 2.5 per cent. These values do not establish a universal pass "
    "threshold. This reader shows stored internal_residue_bond columns: the mean relative gap between each "
    "intra-residue bond and its Chemical Component Dictionary ideal, split into organic-organic, metal-organic "
    "and metal-metal with measured and total counts. Dimensionless, zero being exact; a bond drops when its "
    "lookup fails. No default metric set runs it, so values must pre-exist. No independent error estimate is "
    "reported for this calculation.",
    "The screen compares bonds inside individual residues with their reference lengths and averages the relative "
    "differences. Near zero means close agreement for the bonds that had a reference entry. Check the number "
    "covered, since missing entries drop out of the average.",
    "This helps locate questionable local geometry before interpreting a model. A small average over a few bonds "
    "gives little information about the rest of the structure.",
)
_group(
    "clashes", "reference_dependent",
    "Atom pairs flagged by a fixed overcrowding rule in the submitted structure",
    "A native ubiquitin control returned zero flagged clashes. That example checks the rule on one structure. Its "
    "ability to predict folding or binding has not been measured here. The screen reports "
    "frac_atoms_clashing_1p5A: the fraction of all atoms in the file with a non-bonded neighbour under 1.5 A, "
    "excluding bonded pairs and pairs of two fixed-input atoms, plus five always-reported category splits. The "
    "denominator is the whole complex, target chains included, so a binder-only figure would be larger. The panel "
    "applies no value cut; a pre-oracle filter and a pass criterion demand zero inter-residue polymer-ligand "
    "clashing, and a refold test demands zero bar lone ions.",
    "The fraction counts atoms with an unusually close unbonded neighbour under this distance rule. A larger "
    "value means more atoms are flagged. The denominator includes the whole complex, so a local problem in a "
    "small chain may barely move the overall number. Zero means the rule found no qualifying overlaps.",
    "An overlap can make a modelled contact misleading. Inspecting the flagged region helps distinguish a "
    "coordinate problem from a conclusion about the real molecule.",
)
_group(
    "bond_length", "reference_dependent",
    "Model bonds checked against the distance limits for each element pair in atomworks 3.0.4",
    "Native ubiquitin gave zero flagged bonds. Stretching a bond changed the fraction to 0.00329. This tests "
    "whether the calculation responds to a known coordinate change, without establishing an experimental error "
    "rate. The screen reports bond_length.frac_unreasonable: the fraction of the model's bonds that atomworks "
    "3.0.4 filter_bonds_by_distance removes as too long, over 1.7 A for C, H, N and O only, over 2.4 A once P or "
    "S joins those, over 3.6 A otherwise. Its docstring says 1.8 A there; the 1.7 A constant runs. Bond endpoints "
    "must be finite, and only the overall fraction reaches the panel. No config or panel band applies; one refold "
    "test demands zero.",
    "This is the share of listed bonds whose atoms sit farther apart than the screen allows for their elements. "
    "Zero means all listed bonds fell within those limits. The fraction counts flagged bonds and gives no "
    "information about how closely the other bonds match their ideal lengths.",
    "An unusually long bond can reveal a connectivity or coordinate problem in the input file. Finding it helps "
    "prevent a later calculation from interpreting a file error as chemistry.",
)
_group(
    "interface_geometry", "reference_dependent",
    "Surface burial and nearby atoms where the selected chain meets its partners",
    "For the 1TIM reference complex the calculated buried area was 3,239.869 A^2. This example supplies a "
    "geometry check. It cannot calibrate the scores to binding strength. biotite_sasa_kdtree_v3, one binder chain "
    "against the rest: dsasa_total_a2, buried A^2 over both sides; atom pairs within 5.0 A; N/O pairs within 3.5 "
    "A; donor-for-acceptor buried unsatisfied polar atoms, 2.4-3.5 A; shape_complementarity, Lawrence and Colman "
    "1993, probe 1.7 A, w 0.5. Every term reports no_cut; BindCraft's Rosetta values ride alongside as reference "
    "on their own scale: 7 interface residues (a project default, not published), 3 polar contacts (DEFINITION "
    "DIFFERS), 4 buried unsatisfied. No independent error estimate is reported for this method.",
    "The panel measures how much surface becomes buried where the two partners meet and counts nearby atoms. A "
    "large area means a broad contact in the submitted pose. The polar-contact estimates depend on geometry "
    "because the file lacks hydrogen positions. None of these quantities measures how tightly the partners bind.",
    "Two models of the same partners can show very different contact surfaces. The separate measurements help "
    "explain where their pictures differ before comparing either with an experiment.",
)
_group(
    "prolif", "reference_dependent",
    "Contact types reported by ProLIF for residue pairs in the supplied ligand pose",
    "The first bundled Vina pose gave eight typed contacts. Moving the partners apart gave zero. This checks that "
    "the fingerprint responds to separation. Method prolif_ifp_v2 runs prolif.Fingerprint, pinned "
    "prolif>=2.1,<2.2 (Bouysset and Fiorucci 2021), folding eight ProLIF names into five: Hydrophobic, "
    "PiStacking, HBDonor and HBAcceptor into hbond, Anionic and Cationic into salt_bridge, XBAcceptor and XBDonor "
    "into halogen. One finite pose is required, and each residue-pair column's boolean flag is summed, so a count "
    "is flagged residue pairs, not atom pairs. Counts report no_cut: no published pass mark. No independent error "
    "estimate is reported for this method.",
    "Each number counts pairs of residues that meet the software's rules for a particular contact type in the "
    "supplied pose. Several atom contacts within one pair can still count once. The assigned hydrogen positions "
    "can affect the result. More flagged pairs do not establish stronger binding.",
    "The breakdown lets readers see whether two proposed poses place the same groups together. A contact seen in "
    "one drawing is a hypothesis about the real complex.",
)
_group(
    "geometric_fingerprint", "reference_dependent",
    "Native heavy-atom proximity counts and ring-centre distances in one ligand pose",
    "One test pose gave 65 hydrophobic proximities. Separating the partners reduced all classes to zero. This "
    "checks distance counting for a known movement. Method native_geometric_ifp_v2 counts heavy-atom pairs inside "
    "project cutoffs in A: hydrophobic 4.5 (ligand carbon with no N/O/F neighbour vs protein carbon), hbond 3.5 "
    "on N/O/F pairs, pi_stacking 5.5 between aromatic ring centroids, salt_bridge 4.5 from ligand formal charge "
    "to Asp/Glu or Arg/Lys/His, halogen 3.5 from ligand Cl, Br, I to protein N/O/F. Counts are neighbour tallies, "
    "not contacts. Every entry is no_cut: no published pass mark for these counts. No independent error estimate "
    "is reported for this method.",
    "The counts describe nearby atoms or ring centres in the supplied pose. For example, two suitable atoms "
    "close together can count as a possible hydrogen bond even when their hydrogens are missing from the file. A "
    "larger tally means more qualifying neighbours. These tallies are not on the per-residue scale of the typed "
    "ProLIF contact counts. Neither count directly measures binding strength.",
    "A single total can conceal very different arrangements. The breakdown helps explain why two drawings score "
    "differently without treating a close approach as an experimentally observed interaction.",
)
_group(
    "contact_surface", "reference_dependent",
    "Distance-weighted contact surface on the partners facing the selected chain",
    "The 1TIM dimer measured 995.78 A^2 on the facing side. Separated partners gave zero. These checks show the "
    "calculation responds to separation. contact_ms is a distance-weighted interfacial area in A^2, each buried "
    "dot counted as area times exp(-weight x squared nearest distance), after Lawrence and Colman 1993; TorchCMS "
    "runs at probe 1.7 A, weight 0.5. It is the target-side figure: the surface of every chain other than the "
    "named chain of interest. The disease screen asks that side only, on cpu; asking for the target chain returns "
    "the binder-side figure. Above 0 is an interface, 0 none, null not measured. No pass threshold or independent "
    "binding error estimate is established.",
    "The number describes how much surface on the facing partners lies close to the chain you selected. Closer "
    "surface points carry more weight. Switching chains changes which side is measured. This is not the "
    "buried-area number, which uses a different surface calculation. Zero means no contact under this "
    "definition, while a missing value means there was no measurement.",
    "This makes comparisons of how two models fit together interpretable. Choosing a different side or using a "
    "different surface calculation can change the number even for the same pair of structures.",
)
_group(
    "dockq", "reference_dependent",
    "DockQ v2 reference-complex score checked on matching and displaced partners",
    "The 1TIM complex scored 1.0000 against itself and 0.0111 after a partner was displaced. These controls show "
    "how relative position affects the agreement score. global_dockq is the 0-to-1 figure the DockQ v2 executable "
    "prints as Total DockQ, read through --json, with v2's automatic chain mapping; it is run as a subprocess "
    "since DockQ pins numpy<2. Bands are the authors' own (Mirabello and Wallner, Bioinformatics 40(10) 2024): "
    "0.80 high, 0.49 medium, 0.23 acceptable, below that incorrect. dockq_sum adds the interfaces, is capped at "
    "their count and measured 3.0 on a three-chain identity test. dockq_min has no default. No independent error "
    "estimate is reported for this method.",
    "A score near one means the partners lie together much as they do in the supplied reference complex. Near "
    "zero means their relative placement differs. The published bands describe agreement with a known "
    "arrangement. This is not the same scale as the Fnat fraction, which counts recovered contacts alone. "
    "Binding strength requires a separate measurement.",
    "When a reference exists, this score helps judge whether a model reproduces the way its partners meet. Each "
    "partner can have a plausible shape even when the two are placed incorrectly.",
)
_group(
    "lddt", "reference_dependent",
    "All-atom lDDT from Biotite comparing local distances with a reference structure",
    "Identical and translated coordinates both scored 1.0. A local displacement scored 0.8738, and averaging two "
    "predictions against one reference gave 0.9369. These check distinct properties of the implementation. "
    "all_atom_lddt is a 0-to-1 local distance difference score from biotite's lddt (biotite>=1.6.0) in "
    "AllAtomLDDT: inclusion_radius 15.0 A, an occupancy>0 mask on the reference, symmetry resolved at subunit "
    "then atom level up to 720 assignments. Atom counts must match and the reference must be one per prediction "
    "or shared, or it returns NaN; several predictions average into one figure. No pass threshold or independent "
    "error estimate is established.",
    "This compares distances between nearby atoms in the model with those in a reference. A score near one means "
    "most assessed distances are similar. The result is a score, not a distance in A like the C-alpha screen "
    "reports. Turning the whole structure leaves these local distances unchanged. An average can conceal a local "
    "region that fits poorly.",
    "A structure may have the right overall outline while placing neighbouring atoms differently. This score "
    "helps distinguish local packing disagreement from a harmless change in the drawing's orientation.",
)
_group(
    "fnat", "reference_dependent",
    "Reference interface contacts recovered at the CAPRI 5.0 A heavy-atom cut",
    "Self-comparison recovered all 124 reference contacts. After the chains were separated, none were recovered. "
    "This tests known arrangements. fnat is on 0-1: reference interface residue pairs the model reproduces, over "
    "the reference count, a contact being a residue pair with heavy atoms within 5.0 A, the CAPRI convention. Two "
    "distinct chains are required; residues correspond by chain, number and insertion code. fnonnat is the "
    "model's contact fraction absent from the reference. Method id fnat_capri_v2; iRMSD and LRMSD are not "
    "computed, so this is not DockQ. fnat_min has no default. No independent error estimate is reported for this "
    "method.",
    "The fraction tells you how many residue contacts in the reference complex also appear in the model. One "
    "means all reference contacts were recovered. Extra contacts are counted separately. A contact fraction uses "
    "a different scale from the banded DockQ score. Different chain labels or residue numbering can make "
    "equivalent contacts appear missing.",
    "This helps determine whether two structures show the partners meeting in the same place. Checking the "
    "correspondence first avoids treating a numbering difference as a change in the interface.",
)
_group(
    "ca_rmsd", "reference_dependent",
    "Aligned backbone distances between the partial-diffusion output and its starting structure",
    "For the same ubiquitin pair, reversed atom order once produced 12.637 A. Matching all 76 backbone positions "
    "one to one gave 0.000003 A. Correct atom correspondence is essential to this comparison. "
    "ca_rmsd_to_input.rmsd is a distance in A from StructureComparisonMetric: metric_type rmsd, protein C-alpha "
    "align and subset masks, match_selected_positions true, partial_diffusion batches, biotite superposition. The "
    "stored value is a plain RMSD; the median reduces across designs. No pass cut is configured. Eight displaced "
    "atoms gave 1.628457 A against an independent double-precision fit.",
    "The number summarizes how far matched backbone points moved from the starting structure after the two "
    "shapes were aligned. A value near zero means the starting shape was retained. Large movements count more "
    "heavily in the average, and an incorrect pairing of points can inflate it. This distance is not on the "
    "0-to-1 scale used to describe agreement between local atom neighbourhoods.",
    "A small change may be desirable when preserving a region and uninformative when exploring alternatives. The "
    "design goal determines how to interpret the distance.",
)
_group(
    "openfe", "reference_dependent",
    "OpenFE hybrid-topology repeats, both legs of each molecule-pair comparison",
    "The reader matched the OpenFE 1.13.0 command-line output to printed precision on nine published TYK2 "
    "comparisons, including all 54 per-repeat estimates and MBAR errors. This checks the reader against the "
    "original software. read_openfe_rbfe reads RelativeHybridTopologyProtocolResult JSON for one directed ligand "
    "edge, requires both legs under one mapping, solvent and settings fingerprint, and reports ddG in kcal/mol as "
    "complex mean minus solvent mean. Uncertainty is the quadrature of each leg's sample SD across repeats, as in "
    "OpenFE 1.12+, so one repeat leaves it null; per-repeat MBAR errors are kept apart. Agreement with "
    "experimental affinity and a pass threshold have not been established.",
    "The calculation predicts a change in binding when going from the first named molecule to the second. In "
    "this direction a negative value favors the second molecule. Check the spread across repeated runs as well "
    "as the sampling error within each run. A small predicted difference relative to those uncertainties gives "
    "weak evidence for an ordering. Measured binding for both molecules provides an experimental check on the "
    "predicted difference.",
    "A ranking is useful only if its direction and precision are clear. Reporting these alongside the comparison "
    "lets readers see when the calculations leave two compounds effectively unresolved.",
)
_group(
    "alchemlyb", "reference_dependent",
    "Independent calculation from the energy derivatives of one archived simulation stage",
    "In two benzene-in-water stages, the recalculated values were +1.8461 +/- 0.0175 for Coulomb interactions and "
    "-1.8262 +/- 0.0382 kcal/mol for van der Waals interactions. The check used 84,021 samples from 21 windows "
    "and excluded 4 ns per window. analyze_ti_stage reads one dH/dlambda stage from a Parquet table declaring "
    "kelvin temperature and kT derivatives, needs regular spacing after the time cut and two samples per window "
    "after decorrelate_dhdl, fits alchemlyb's TI estimator, converts with to_kcalmol and returns delta G from "
    "first to last lambda with the propagated standard error of decorrelated window means. No experimental error "
    "estimate or pass threshold is established.",
    "The signed energy value covers one specified stage of a simulation. Reversing the direction changes the "
    "meaning of the sign. The accompanying error describes variation in the sampled data. Other stages and their "
    "signs are needed to assemble a full free-energy comparison.",
    "A precise value for one stage can be mistaken for a complete result. Its main use here is to check one "
    "contribution and its uncertainty before interpreting the combined calculation.",
)
_group(
    "pmx", "reference_dependent",
    "PyMBAR recalculation of a pmx energy-change report from the original work records",
    "Three water-phase tutorial runs gave -8.85, -8.86 and -9.15 kJ/mol, with errors of 0.33, 0.32 and 0.34 "
    "kJ/mol respectively. The comparison checks whether the recorded work reproduces the reported estimate. "
    "read_pmx_bar takes a pmx analyze_dhdl.py report's BAR dG and analytical error in kJ/mol, re-fits BAR with "
    "PyMBAR from both original work files scaled by pmx's gas constant 0.00831447215 kJ/(mol K) times the "
    "recorded temperature, and rebuilds the error from pmx's BAR.calc_err work-overlap variance; a mismatch past "
    "printed rounding is refused, and each direction needs two work samples. Its bootstrap error is not "
    "reproducible. Agreement with experimental affinity and a pass threshold have not been established.",
    "This independently recalculates the reported energy change for one transformation using the recorded "
    "temperature and work in both directions. Agreement within printing precision verifies that arithmetic for "
    "the supplied files. The error describes sampling uncertainty. A one-stage result in kilojoules does not "
    "compare with the kilocalorie figures for a whole binding calculation without matching the physical quantity "
    "and converting units.",
    "A reversed transformation or inconsistent inputs can lead to opposite conclusions about the same comparison. "
    "Rechecking the original work records can expose that discrepancy.",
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
    "Per-residue fluctuation and overall spread across the supplied shapes of one protein chain",
    "For a ten-frame local example containing 212 residues, the mean fluctuation was 0.995 A (0.99487 before "
    "rounding). This checks the reported units and precision on one ensemble. dynamics.measure superposes every "
    "frame onto the first by Kabsch, then reports per-residue fluctuation about the ensemble mean, that mean's "
    "drift from frame one, the mean shape spread and the radius of gyration, in A rounded to three decimals, for "
    "5 to 2000 frames of one identical chain of at least 8 residues. All three DynamicsLimits cuts default to "
    "null, so an unconfigured call returns untested behind rmsf_threshold_not_set. No experimental error estimate "
    "or pass threshold is established.",
    "The supplied shapes are aligned, then the screen measures how much each part of the chain varies across "
    "them. The readings are distances in angstroms. A larger fluctuation marks a region that moves more in this "
    "collection. A small value says it stayed similar in the supplied frames. The recorded collection may cover "
    "only some of the molecule's possible movements.",
    "A single picture cannot show which regions varied across the available shapes. The spread helps readers "
    "decide how much confidence to place in the position of a particular loop or chain end.",
)
_group(
    "ligand_composition", "reference_dependent",
    "Mass recorded for one ligand, checked against its stated chemical formula when available",
    "Seven reference weights differ from IUPAC 2024. For example, the table uses 65.409 for Zn while the newer "
    "value is 65.38. Keeping the table's original convention makes the comparison with the deposited mass "
    "consistent. Reads _chem_comp.formula_weight for the one named non-water component, to four decimals. If "
    "absent or unusable it sums _chem_comp.formula over the Chemical Component Dictionary's vintage of the IUPAC "
    "conventional weights, rounds to three decimals and labels it iupac_conventional. They are compared at the "
    "coarser precision, half up; a mismatch is formula_weights_disagree. Two or more components return ambiguous. "
    "No pass band applies.",
    "The mass in daltons comes from the file's named chemical component or its formula. When both are available "
    "the screen checks that they agree at the reported precision. A mismatch calls for checking the component "
    "record. The number describes the entry in the file and carries no performance threshold.",
    "A mass discrepancy can expose a mix-up between the molecule intended for testing and the one in the "
    "structure file. Resolving that discrepancy helps keep subsequent results attached to the correct compound.",
)
_group(
    "protein_composition", "reference_dependent",
    "Average mass calculated from the amino acids of the unmodified linear chain",
    "Using the module's Chemical Component Dictionary atomic weights, mostly of 2005 vintage, reproduced all "
    "eleven deposited component formula weights checked. Five no longer matched exactly using IUPAC's 2024 "
    "values. The record holds a count of each standard residue that occurs plus average_molecular_mass_Da, summed "
    "from free-amino-acid formulas with one water removed per peptide bond and stored to four decimals under "
    "mass_basis unmodified_linear_chain. Being arithmetic, it has no cut.",
    "The screen counts the amino acids in the sequence and calculates the average mass of an unmodified linear "
    "chain. Added tags, attached sugars or other changes can shift the mass of a real sample. A discrepancy gives "
    "a reason to check the assumed form and sample identity.",
    "An expected mass gives the laboratory a starting point for interpreting a measured mass. Different sequences "
    "can have the same mass, so agreement is one identity check among others.",
)
_group(
    "sequence_diversity", "reference_dependent",
    "Counts of distinct sequences, matching positions and shared five-residue stretches in one batch",
    "A control read three of four submitted designs and found two distinct sequences. This checks that unreadable "
    "entries and exact duplicates are accounted for separately. A prediction error rate does not apply to an "
    "exact count. A cohort calculation, not a per-design one: it reports how many designed chains were readable, "
    "how many are distinct strings, and, for equal-length pairs only, maximum and mean positional identity with "
    "single-linkage group counts at identity 0.9. Unequal-length pairs are counted as uncompared, never aligned; "
    "shared five-residue windows are a Jaccard similarity at any length. The 0.9 is a reading aid, not a pass "
    "band; above 200 chains only counts are reported.",
    "Subtract the number of distinct sequences from the number read to find the number of exact repeats. "
    "Position-by-position comparisons cover equal-length pairs only. If none qualify, that comparison is missing, "
    "even though exact counts and, when reported, shared five-letter stretches can still be informative.",
    "Eight copies of one sequence can occupy eight test slots while exploring only one design. Reporting distinct "
    "sequences alongside total submissions shows how much variety a batch actually contains.",
)
# Each physicochemical descriptor keeps its own record. They run on one scale apiece, and a
# threshold calibrated for one of them says nothing about the others.
_group(
    "gravy", "reference_dependent",
    "Sequence average using the Kyte-Doolittle scale for how strongly each amino acid tends to avoid water",
    "For the reference protein ubiquitin, this screen and Biopython both gave -0.48947 using the published "
    "amino-acid values from Arg -4.5 to Ile 4.5. This checks the arithmetic. The separate sequence verdict "
    "uses 0.1 as its upper limit. Its success rate for predicting whether a designed protein stays dissolved "
    "has not been measured here.",
    "Each amino acid has a score for how strongly it prefers oil to water. GRAVY averages those scores "
    "across the chain. Higher values indicate a greater tendency to avoid water. Two chains can share this "
    "average even when one exposes an oily patch and the other buries it inside its folded shape.",
    "If little protein stays dissolved, the amount available for testing can be much smaller than the "
    "amount added. The average can flag a reason to measure how much stays in solution in the intended "
    "buffer.",
    source="https://web.expasy.org/protparam/protparam-doc.html",
)
_group(
    "instability", "reference_dependent",
    "Guruprasad’s dipeptide instability index, developed by comparing amino-acid pairs in proteins with different lifetimes in cells",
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
    "Sequence-based charge calculation using the Bjellqvist values for an unmodified protein chain",
    "For ubiquitin, this screen and Biopython agreed to four decimal places on net charge (-0.6897 at pH 7.4) "
    "and on the balance point (pH 6.5616). Both use the same underlying rules. The calculation searches pH 0 "
    "to 14 and reports a reason if it cannot locate the balance point. Agreement with a laboratory charge "
    "measurement remains unverified.",
    "The first value estimates whether the chain carries more positive or negative charge at pH 7.4. The "
    "second gives its theoretical balance point, the pH where those charges cancel. Charge and pH use "
    "different scales. Both calculations assume an unmodified chain, so the balance point of a real sample "
    "can shift.",
    "Charge influences how a protein moves during separation. If the sample moves differently from the "
    "prediction, measuring its balance point helps distinguish a difference in the material from a problem "
    "with the separation.",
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
    "Surface-based aggregation score from Aggrescan3D, listed as an external executable only",
    "In a separate check, the authors’ program gave a mean of -1.46904 for ubiquitin. Moving the whole "
    "structure without changing its shape left all 76 residue scores unchanged. No code here runs it or "
    "reads its native output. The picker displays a supplied observation in its original units. Conversion "
    "to an amount of clumping in a sample remains unverified.",
    "This method asks whether a folded protein exposes patches associated with clumping. The external tool "
    "is never run and never read in its native format by this picker. A separately supplied observation can "
    "appear with its endpoint and units. Without an observation, the result is untested.",
    "Folding can hide a water-avoiding stretch or bring several stretches together on the surface. A "
    "documented surface score can help explain why proteins with similar sequence averages behave "
    "differently in solution.",
    source="https://pubmed.ncbi.nlm.nih.gov/25883144/",
)
_group(
    "bindingdb_chemprop", "not_verified",
    "Historical test of a BindingDB message-passing network on held-out chemical families",
    "A local fit used 3,087 compound-target pairs. Each target had one test split by molecular scaffold. For "
    "Nav1.5, BCRP and BSEP respectively, errors in log10 nanomolar (RMSE) were 0.626, 0.736 and 0.619 on 157, "
    "107 and 43 held-out compounds. R-squared was 0.439, 0.314 and -0.020. For BSEP, predicting the test "
    "average gave a smaller squared error. These figures apply to that fit. The configured model has no "
    "verified error in this record.",
    "The model learns patterns of atoms and chemical bonds. For each named protein, a lower predicted "
    "concentration suggests a stronger interaction in the underlying assay. In the recorded test the "
    "bile-salt pump estimate did worse than using the test average. The two model studies used different "
    "test splits, so comparison with the forest is not a head-to-head score.",
    "If the two models disagree about the same target, measuring that interaction can resolve a decision "
    "that their predictions alone leave open. Agreement still needs a check because the two fits draw on "
    "related data.",
)
_group(
    "bindingdb_forest", "not_verified",
    "Historical held-out comparisons for an ExtraTrees fit in this repository using BindingDB measurements",
    "An earlier fit used scaffold-balanced 80/10/10 splits. Across three splits, errors in log10 nanomolar "
    "(RMSE) were 0.592 for Nav1.5, 0.631 for BCRP and 0.535 for BSEP. Those correspond to 3.9-, 4.3- and "
    "3.4-fold differences in concentration. Rank correlations were 0.777, 0.715 and 0.587 over 639, 321 and "
    "132 test rows, respectively. That earlier dataset pooled assay types. This record contains no verified "
    "error for the configured forest.",
    "This model compares patterns of chemical features to estimate activity on each named protein. A lower "
    "predicted concentration suggests a stronger interaction. Historical errors were on the scale of three "
    "to four times the concentration. The accuracy of the current fit and its coverage of similar compounds "
    "determine how much weight to give a small difference.",
    "The three targets play different roles in heart signalling, transport out of cells and movement of "
    "bile salts. A prediction can help choose which interaction to measure. Effects on a person also depend "
    "on actual exposure.",
)
_group(
    "anarcii", "reference_dependent",
    "ANARCII 2.0.8 position labels checked on a deposited antibody fragment and a non-antibody control",
    "For the deposited antibody fragment 1N8Z, the program assigned 120 positions on the heavy chain and 107 "
    "on the light chain. Reversing the input order preserved those assignments to the correct chains. It "
    "declined ubiquitin, the non-antibody control. The labels use IMGT numbering and the region boundaries of "
    "Lefranc et al. (2003). These examples supply neither an accuracy rate across antibodies nor a calibrated "
    "cutoff for the per-chain score.",
    "The tool assigns standard position labels to the building blocks in an antibody chain. This lets you "
    "line up corresponding loops even when the chains differ in length. It also proposes a chain type. The "
    "accompanying score has no established cutoff here. A curated reference numbering can help resolve a "
    "doubtful assignment.",
    "A change reported at the wrong position can look as though it belongs to a different loop. Consistent "
    "numbering lets people compare the same part of two antibodies when reviewing a result.",
)
_group(
    "antibody_chemistry", "reference_dependent",
    "Sequence flags compared with observed chemical changes in 131 clinical-stage antibodies",
    "Lu et al. (2019) observed modification at 47% of NG sites and 19% of DG sites in the second heavy-chain "
    "binding loop. Those rates describe specific sites and study conditions. This screen counts matches to "
    "the published patterns of Lu and Xu et al. A deposited antibody pair yielded 17 flags, six in loops. The "
    "count verifies pattern detection. It does not measure which sites changed in the sample or establish a "
    "pass threshold.",
    "Each flag marks a short pattern of amino acids that can undergo a chemical change. The count tells you "
    "how many matching sites were found. A site buried inside the folded protein can behave differently "
    "from an exposed one. A zero count covers only the patterns this method checked.",
    "Two batches with the same starting sequence can acquire different chemical changes during handling or "
    "storage. The flagged positions give an analyst places to look when comparing those batches.",
)
_group(
    "bindingdb_fingerprint", "reference_dependent",
    "BindingDB chemical-similarity matches checked against compound identity",
    "A release compound retrieved its own chemical identifier, and helium had no match at exact similarity. "
    "The routine search returns up to five neighbours per target with fingerprint similarity at least 0.35 on "
    "a 0-to-1 scale. Each neighbour carries its own lowest qualifying concentration in nanomolar. Those "
    "controls check attribution. No accuracy has been established for transferring a neighbour’s measurement "
    "to the candidate.",
    "The likeness score compares patterns of atoms in two molecules on a scale from zero to one. The "
    "concentration beside it was measured for the named database compound. Check the exact-match flag and "
    "the original assay before assigning the value to your compound.",
    "A measured neighbour can serve as a comparison sample. Even a small structural difference can change "
    "activity, so placing both compounds in the same assay answers a question similarity alone leaves open.",
)
_group(
    "gtopdb", "source_evidence",
    "GtoPdb reference measurements for the named compound, with separate identity and status checks",
    "A control search retrieved two analogues across two target families. Separate controls distinguished "
    "exact identity and reported, negated or unknown withdrawal status. Release 2026.3.1 covers 9,365 "
    "interactions, 1,477 targets and 4,891 compounds across 95 channel and receptor families in ten classes. "
    "The search considers up to five analogues at fingerprint similarity 0.4 or above, with up to six hits "
    "per family class. These limits describe coverage. They give no accuracy for predicting the candidate’s "
    "activity.",
    "The lookup lists proteins that the database compound interacted with and gives the concentration "
    "reported for that interaction. Check which compound each row names. A similar structure can have a "
    "different effect. A market withdrawal by itself gives no reason for the withdrawal.",
    "The list can bring an unexpected target into view when planning a follow-up assay. Knowing which "
    "relative was measured and under what conditions helps distinguish a lead worth checking from a "
    "coincidence.",
)
_group(
    "foldseek_clustering", "reference_dependent",
    "Foldseek grouping checked with duplicate structures and a different protein",
    "Two copies of ubiquitin (1UBQ) grouped together. Chain A of 1TIM formed a separate group in the same "
    "run. That control checks a known repeat and a different structure. New groups depend on the batch, the "
    "TM-score threshold of 0.5 and the alignment and coverage settings. Only group membership is recorded. "
    "Two members of the same group need not meet the threshold when compared directly.",
    "A cluster label groups modelled chains that the program judged structurally similar in this batch. "
    "Different sequences can belong to the same cluster. The number of clusters depends on the structures "
    "and settings, and the label gives no measure of how well any one protein works.",
    "If most models share one shape, an experimental panel chosen by name alone may repeatedly sample that "
    "shape. Representatives from several groups can cover more of the structural variety the run actually "
    "produced.",
)
_group(
    "psea", "reference_dependent",
    "P-SEA structure assignments checked on complete and incomplete backbone coordinates",
    "In a control structure, removing one backbone alpha-carbon left 75 residues scored. Removing all "
    "alpha-carbons yielded no fractions. Biotite 1.6.0 assigns helix, sheet or loop from the available trace "
    "using rules adapted from P-SEA (Labesse et al., 1997). The fractions cover only scored residues. A "
    "longest continuous span of five or fewer flags a result for review. These input checks supply no "
    "estimate of agreement with experimentally assigned structures.",
    "The screen follows one backbone atom per amino acid and estimates the share of the readable chain in "
    "helices (spirals), sheets or loops. A high loop fraction can also come from missing coordinates or a "
    "very short trace. Check the longest continuous stretch alongside the fractions.",
    "These fractions help check whether the supplied model shows the shape features expected for the "
    "design. A short or incomplete trace can account for an apparent mismatch, even when the protein itself "
    "is well structured.",
)
_group(
    "deepsp", "local_benchmark",
    "DeepSP port compared with 480 reference values published by the original developers",
    "The local port reproduced all 480 published DeepSP values for 16 antibodies. The largest relative "
    "difference was 2.1e-05, within the regression-test tolerance of 1e-4. The 30 values for each antibody "
    "describe hydrophobic surface patches and positive and negative charge across ten regions. A missing "
    "light chain withheld a result in a local control. Matching these reference values checks the "
    "implementation. It establishes no experimental aggregation rate or pass threshold.",
    "Each reported column pairs an antibody region with one estimated property. It describes a "
    "water-avoiding surface patch or the distribution of positive or negative charge. The model learned "
    "from simulations, so reproducing its published numbers checks the calculation only.",
    "Two antibodies with similar overall charge can distribute it differently around their surfaces. Those "
    "differences can help frame a comparison of how concentrated samples behave during handling.",
)
_METHODS["deepviscosity"] = Evidence(
    "published_benchmark",
    "Kalejaye et al. (2025) reported 87.5% accuracy on 16 test antibodies. On a second set of 38 in a "
    "different buffer, the model called every sample high and scored 89.5% accuracy. It therefore identified "
    "none of the low-viscosity samples in that set. The training set had 229 antibodies (162 low, 67 high), "
    "with 80.7% training and 88.2% grouped-validation accuracy. The 102-model ensemble uses 0.5 to call "
    "viscosity above 20 cP at 150 mg/mL in 20 mM histidine buffer, pH 6.0. The local port matched the "
    "original probabilities within 4.6e-07.",
    "The model scores whether an antibody solution would exceed the study's thickness threshold at the "
    "stated concentration and in the stated buffer. A higher score favours the high-viscosity class. The "
    "score cannot tell you the actual thickness. Changing the formulation calls for a new measurement.",
    "https://doi.org/10.1080/19420862.2025.2483944",
    basis="Predicted viscosity classes compared with measurements in two antibody test sets",
    significance=(
        "A thicker solution can take more force to move through a needle. Measuring viscosity at the "
        "intended concentration helps assess a delivery device under the conditions in which it would be "
        "used."
    ),
)
_group(
    "boltz_affinity", "not_verified",
    "Saved Boltz-2 predictions compared with the producing program’s output file",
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
    "GearNet alpha-carbon checkpoint labels checked against CATH reference assignments for two structures",
    "For both 1UBQ and 1TIM the checkpoint reported class 3. It assigned architecture 3.10 to 1UBQ and 3.20 "
    "to 1TIM, matching CATH S95 in the controls after rotation and translation. Release 1.0 contains 1,472 "
    "labels for 1,336 outputs in its topology map, so that level is withheld. The declared training corpus "
    "contains 214,564 structures before splitting. The two controls check those particular assignments and "
    "supply no held-out accuracy for the checkpoint.",
    "The model assigns labels for the overall shape and arrangement of a protein backbone. With the "
    "released files the most detailed label is withheld because the label list and model output have "
    "different sizes. When comparing this call with the reference search, remember that both rest on the "
    "same labelling scheme.",
    "A broad shape label helps choose structures for comparison. Two proteins in the same class can have "
    "different functions, so a class match alone gives limited support for assuming that they act alike.",
)
