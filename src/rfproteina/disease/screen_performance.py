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
    summary = "The local model manifest reports held-out RMSE in log10(nM). " + ", ".join(estimates) + "."
    if missing:
        summary += " No verified estimate for " + ", ".join(missing) + "."
    return Evidence(
        "local_benchmark", summary,
        "The error above is counted in powers of ten, so being wrong by one unit means being wrong tenfold in "
        "concentration. The same compound can appear in more than one test split, which flatters the score a "
        "little. Two compounds predicted within about one unit of each other are not reliably ranked against each "
        "other; measure both in the same assay on the same target before preferring one.",
        basis="Held-out scaffolds from local model evaluation",
        significance=(
            "NaV1.5, BCRP and BSEP are proteins a compound is meant to miss rather than hit. A strong binder that "
            "goes unnoticed here is the kind of problem that surfaces late, in animal work or in a clinic."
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
                f"At the halfway cut it caught {metrics['tp'] / metrics['test_positives']:.1%} of the structures "
                f"that really do test positive and {metrics['tn'] / metrics['test_negatives']:.1%} of those that "
                f"really test negative. Answering positive every time would have scored "
                f"{metrics['test_positives'] / metrics['n_test']:.1%}, so read the model against that floor and "
                "not against perfection. Use the score to decide which compounds reach the bench test first.",
                basis="Held-out Ames structures from the released ToxScan test partition",
                significance=(
                    "The Ames test asks whether a compound damages DNA in bacteria. One that does usually cannot "
                    "be developed at all, so learning it early saves the months a late failure costs."
                ),
            )
    if operation == "compute" and installed and key in {"bindingdb_forest", "bindingdb_chemprop"}:
        evidence = _bindingdb_benchmark("forest" if key == "bindingdb_forest" else "chemprop") or evidence
    if evidence is None:
        evidence = Evidence(
            "not_verified", "A validation estimate for this method and endpoint has not been verified.",
            "Nobody has measured how often this screen is right, so its number can place candidates in an order "
            "but cannot tell you the chance that order is wrong. Run it on samples with known results before "
            "letting it decide anything.",
            basis="Validation estimate unavailable",
            significance=(
                "An unchecked screen looks exactly like a checked one on the page. Treating the two alike is how a "
                "design gets promoted on a number that was never tested against a known answer."
            ),
        )
    if operation == "recorded_evidence" and evidence.status == "published_benchmark":
        evidence = replace(evidence, summary=evidence.summary + " Check the producer version on the saved observation.")
    return evidence.as_record()


_METHODS = {
    "toxscan_fingerprint_ames": Evidence(
        "not_verified",
        "A 1024-bit Morgan radius-2 fingerprint over explicit hydrogens, chirality off, feeds a 1024-1024-512-512-1 "
        "network (Adam, learning rate 0.0003, batch 64, dropout 0.1, seed 42). Scores run 0 to 1, YES at or above 0.5. "
        "The reference CPU fit trained on 6,245 structures and on 731 held out reports AUROC 0.806 and 85.1% accuracy, "
        "against 84.0% for calling everything positive; on the 664 whose fingerprints were absent from training AUROC "
        "was 0.796. At 0.5 it found 587 of 614 positives but 35 of 117 negatives.",
        "A higher score predicts a positive result in the bacterial mutation test. At the chosen cutoff, "
        "the reference fit detected 587 of 614 test positives and correctly cleared only 35 of 117 "
        "negatives. Its 85.1% accuracy looks different once you know that 84.0% of the test set was "
        "positive. The installed model can have a different track record.",
        basis="Local Morgan-fingerprint refit on the ToxScan Ames labels, with a held-out receipt bound to its weights",
        significance=(
            "A flag can help prioritize a bacterial mutation test. The many false alarms and the missed "
            "positives both matter when deciding how much weight to give a single call."
        ),
    ),
    "badapple2": Evidence(
        "source_evidence",
        "Local HierS enumeration (RDKit 2024.3.3, ScaffoldGraph 1.1.1; at most 5 ring systems, 128 scaffold keys, 32 "
        "candidates, 80 heavy atoms) matches each scaffold exactly in the publisher's digest-pinned 2025-08-08 dump, "
        "data cutoff 2024-11-26. A match returns the pScore, accepted only in 0 to 100,000 and with positive assay, "
        "substance and sample tested counts, plus active and tested counters and in_drug. Its source page describes "
        "906 NIH assays, scoring scaffolds from compounds tested in at least 50. No pScore band or candidate-level "
        "accuracy exists.",
        "The score summarizes past tests of molecules that share a ring structure. A high value raises "
        "the question of whether that feature helped disturb the test. Read the number of assays and the "
        "number of active results together. A reported zero and a missing database entry have different "
        "meanings.",
        "https://chiltepin.health.unm.edu/badapple2/about.html",
        basis="Publisher's historical per-scaffold PubChem pScore and assay counters, matched on an exact HierS key",
        significance=(
            "If a candidate looks active in an assay, a second test that reads activity a different way "
            "can help distinguish a genuine effect from interference."
        ),
    ),
    "metfrag": Evidence(
        "published_benchmark",
        "MetFrag 2.6.11, pinned by jar digest, scores one positive-ion [M+H]+ spectrum, giving a raw FragmenterScore "
        "and explained-peak count for up to 32 structures over 3 to 500 peaks. A candidate whose neutral mass plus a "
        "proton misses the precursor by more than the declared 0.5 to 50 ppm tolerance is refused, not scored; "
        "fragment windows reach 100 ppm and 0.05 Da. On fragmentation alone against all of PubChem, release 2.2 ranked "
        "the right structure first for 30 of 473 merged spectra; the local screen scores only a supplied shortlist, a "
        "different task.",
        "Each peak represents a fragment detected in the sample. MetFrag ranks the proposed structures "
        "by how well their fragments explain those peaks. Two structures with the same atoms arranged "
        "differently can explain similar patterns. A reference sample measured under comparable "
        "conditions can help distinguish them.",
        "https://doi.org/10.1186/s13321-016-0115-9",
        basis=(
            "MetFrag 2.6.11 fragment scoring of one supplied spectrum, benchmarked as release 2.2 on reference spectra"
        ),
        significance=(
            "The shortlist helps a laboratory decide which reference samples to compare before assigning "
            "a chemical identity to a peak."
        ),
    ),
    "fastsolv": Evidence(
        "published_benchmark",
        "For each nominated solid the four pinned 1.0.1 checkpoints (Zenodo 13943074, each checked by MD5, SHA-256 and "
        "exact byte length) return log10 molar solubility plus a four-model standard deviation, in one of ten pure "
        "organic solvents at 295 to 323 K, for neutral single-fragment solutes of 4 to 50 heavy atoms; a value outside "
        "-20 to 3 is refused. The authors report held-out-solute RMSE 0.83 on SolProp and 0.95 on Leeds, with 78.1 and "
        "73.8 per cent within tenfold, measured before forming the four-model ensemble. The spread carries no "
        "calibrated interval.",
        "A higher value predicts that more of the solid will dissolve in the named solvent at the stated "
        "temperature. One step on the scale means ten times the concentration. The published tests "
        "concerned the underlying single model. To check the ensemble estimate, measure the same solid "
        "form in that solvent.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC12365040/",
        basis="fastsolv organic-solvent ensemble: held-out-solute errors published for the single model beneath it",
        significance=(
            "A solvent comparison helps choose which sample preparations to try. If some material stays "
            "solid, the concentration available in the experiment can be lower than the amount added "
            "suggests."
        ),
    ),
    "jazzy": Evidence(
        "published_benchmark",
        "For one neutral form Jazzy 0.1.4 returns a gas-to-water hydration free energy in kJ/mol, split into apolar, "
        "polar and interaction parts that must sum to the total within 0.00021, plus three dimensionless sums on a "
        "separate scale: carbon-hydrogen donor strength, donor strength for hydrogens on other heteroatoms, and "
        "acceptor strength. Geometry: one seed-11 ETDG and MMFF94 conformer, kallisto 1.0.10 charges. On 3,313 "
        "external Guthrie compounds the authors reported MAE 5.89 and RMSE 9.19 kJ/mol; the fit used 292 measured "
        "values. Charged forms are refused.",
        "The gas-to-water energy describes how favorable it is for a molecule to move from the gas phase "
        "into water. More negative values favor water. The three other numbers describe hydrogen bonding "
        "on separate scales. For a solid to dissolve, molecules must also leave the solid, a step this "
        "calculation leaves out.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10011384/",
        basis="Jazzy 0.1.4 hydrogen-bond hydration model, tested on the external Guthrie hydration energies",
        significance=(
            "Two solids can dissolve to different extents even if their individual molecules interact "
            "with water equally well. This estimate helps interpret the water-interaction part of that "
            "difference."
        ),
    ),
    "crest": Evidence(
        "reference_dependent",
        "crest.screen_run checks the pinned CREST 3.0.2 binary by size and SHA-256, runs it as --quick --gfn2 --imtdgc "
        "on two threads under a 240 second cap, keeps only frames whose connectivity and 3D stereochemistry still "
        "match the molecule, counting the rest rejected, sorts the keepers by total electronic energy in Hartree and "
        "reports up to 32, each with its gap from the lowest kept conformer, Hartree times 627.509474 for kcal/mol. "
        "Input is one neutral closed-shell organic molecule, 4 to 32 heavy atoms, at most 96 atoms. No measured "
        "recovery rate, no cutoff.",
        "The search compares shapes of this one molecule in the gas phase. A gap near zero means a shape "
        "has nearly the same calculated energy as the lowest one found in this run. Other shapes may "
        "have been missed, and the surrounding solvent or a protein can change their order.",
        "https://crest-lab.github.io/crest-docs/page/documentation/keywords.html",
        basis="Pinned CREST 3.0.2 gas-phase GFN2-xTB quick conformer search with no measured recovery rate",
        significance=(
            "Several low-energy shapes give a reason to check whether a later result depends on the "
            "single shape chosen as its starting point."
        ),
    ),
    "espsim": Evidence(
        "published_benchmark",
        "For one prealigned pair in a shared frame whose every axis span is at most 48 A, the screen reports two "
        "separate numbers: an RDKit heavy-atom shape Tanimoto bounded 0 to 1, and an analytic Gaussian electrostatic "
        "Carbo index bounded -1 to 1 on Gasteiger charges at 12 iterations, from pinned ESP-Sim 0.0.1 sources. No "
        "cutoff is applied. The cited study compared each molecule's own Gasteiger and quantum RESP potentials across "
        "about 3,000 neutral molecules for a mean Carbo similarity of 0.78: charge-model agreement, not error against "
        "a measured pair.",
        "The calculation compares two prealigned molecules in the positions supplied. A shape score near "
        "1 means they occupy similar space. For the electrical score, values near 1 mean similar "
        "positive and negative regions, while values near -1 mean opposite patterns. Changing the "
        "alignment can change both scores.",
        "https://doi.org/10.1021/acs.jcim.1c01535",
        basis="ESP-Sim 0.0.1 shape and Gasteiger-charge electrostatic overlap for one prealigned ligand pair",
        significance=(
            "Two molecules can have much the same outline and still present different electrical "
            "surfaces to a binding partner. Seeing both scores helps explain why a resemblance may "
            "deserve a closer look."
        ),
    ),
    "propka": Evidence(
        "published_benchmark",
        "PROPKA 3.5.1 reports, per titratable group in the input, a predicted pKa and its separate reference model "
        "pKa, with parameter and bond files pinned by SHA-256. Scale: the parameterization of Olsson, Sondergaard, "
        "Rostkowski and Jensen (DOI 10.1021/ct100578z), whose published RMS deviations from measured protein residue "
        "pKa are 0.79 (Asp, Glu), 0.75 (Tyr), 0.65 (Lys) and 1.00 (His). No error is recorded here for the 3.5.1 "
        "release or bound-ligand groups. No pKa cutoff is applied; disulfide, covalently coupled and untitratable "
        "groups get no value.",
        "Each value estimates the pH at which a chemical group tends to switch between holding and "
        "releasing a proton. If the test pH is close to that value, the group's charge may be "
        "particularly sensitive to the conditions. Titrating that group can check the estimate for the "
        "structure of interest.",
        "https://pubmed.ncbi.nlm.nih.gov/26596171/",
        basis="PROPKA 3.5.1 empirical group pKa on supplied coordinates, benchmarked on measured protein residue pKa",
        significance=(
            "A binding or stability result can change with pH. Knowing which groups may change charge "
            "helps interpret differences between experiments performed in different solutions."
        ),
    ),
    "p2rank": Evidence(
        "published_benchmark",
        "P2Rank 2.5.1 ranks candidate pockets on the nominated receptor, taking the B-factor model for a declared "
        "X-ray structure and the AlphaFold profile, which excludes that feature, for a predicted, cryo-EM or NMR "
        "source. Published top-n recovery on ligand-bound experimental structures was 71.6 per cent on COACH420 and "
        "72.7 per cent on HOLO4K with the default model, and 71.2 per cent and 72.1 per cent without B-factors, taking "
        "n as the ligand count and a centre within 4 A of a ligand atom as a hit. No cutoff is applied to either "
        "reported pocket number.",
        "The program ranks dents on a protein surface that could accommodate a small molecule. In the "
        "published tests on structures with known ligands, roughly seven in ten known sites were "
        "recovered among the top choices under the study's scoring rule. That rate does not give the "
        "chance that a particular candidate binds there.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10353840/",
        basis="P2Rank 2.5.1 pocket ranking on one nominated receptor, benchmarked on ligand-bound structures",
        significance=(
            "A possible pocket gives structural evidence a location to check. Confirming where a "
            "molecule binds requires evidence for the actual protein and molecule."
        ),
    ),
    "openantigens": Evidence(
        "source_evidence",
        "The pinned snapshot holds 5,328 human cell-surface and secreted targets; it is refused unless the metadata "
        "declares 5,328 targets all ok and its three files match sizes 1,275,884, 4,168,724 and 1,844 bytes and pinned "
        "SHA-256 digests, re-checked at each lookup and re-hashed on change. A lookup is an exact unsuffixed UniProt "
        "accession match giving one of four topology buckets (GPI, Multipass, Secreted, Single-pass) and five "
        "booleans: AlphaFold model, PDB, InterPro, family context, assembly needs. Binding and staining are not "
        "scored, so no accuracy applies.",
        "The entry describes how the human protein is situated, such as whether it sits in a membrane or "
        "is secreted. Flags point to available structural or family information. An empty flag leaves a "
        "gap in this database release. Does the lookup show binding to the candidate? Only a binding "
        "experiment does.",
        "https://openantigens.org/portal_metadata.json",
        basis="Pinned 2026-11-01 OpenAntigens human index coverage, held to pinned file sizes and SHA-256 digests",
        significance=(
            "A protein displayed on a cell can present a different surface from an isolated piece in "
            "solution. Its location helps explain why two experiments on the same named target might "
            "give different results."
        ),
    ),
    "dimorphite_dl": Evidence(
        "published_benchmark",
        "The screen enumerates the charge forms the pinned rule table allows for a nominated ligand in a declared pH "
        "window, rule file fixed by SHA-256, precision factor 1.0, a 32-state budget that refuses rather than "
        "truncates; each state carries its formal charge and no score. At pH 6.4 to 8.4 and the same precision, "
        "Dimorphite-DL v1.0 returned exactly the expected states for 58.8% of its reference compounds, excess for "
        "40.2% and incorrect for 0.9%. That study did not test the configured v2.1.0 release, and the code accepts any "
        "window in 0 to 14.",
        "The output lists the charge forms allowed by the rules over the selected pH range. It gives no "
        "population fractions, so the first form listed need not be the most abundant. The earlier study "
        "often returned extra possibilities, and its figures describe a different software release.",
        "https://doi.org/10.1186/s13321-019-0336-9",
        basis="Dimorphite-DL 2.1.0 SMARTS protonation rules, scored as v1.0 on its own development compounds",
        significance=(
            "Charge can influence how a molecule behaves in solution. Knowing that several forms are "
            "plausible helps a reader recognize when an interpretation depends on a single assumed form."
        ),
    ),
    "qupkake": Evidence(
        "published_benchmark",
        "QupKake returns one microscopic pKa in pKa units per nominated site, at pinned revision f7a294e with xtb "
        "6.4.1 on CPU and embedding seed 42. Two graph classifiers nominate acidic and basic sites at the released "
        "strict zero-logit cut; a pair model regresses the value, under no band or pass cut. On five external "
        "experimental sets the authors reported RMSE of 0.5 to 0.8 pKa units, varying by site and series. Declared "
        "fit: 1,551,870 ChEMBL rows with ChemAxon estimates, then 5,637 experimental records split 80:20, with "
        "Literature, Novartis and SAMPL separate.",
        "This value estimates how readily one particular site gains or loses a proton. A value near the "
        "assay pH means that uncertainty in the estimate could affect which charged form you expect. "
        "With several interacting sites, a single site's value cannot tell you the share of every form "
        "in the mixture.",
        "https://doi.org/10.1021/acs.jctc.4c00328",
        basis=(
            "QupKake GFN2-xTB micro-pKa models at pinned revision f7a294e, read against the authors' external pKa sets"
        ),
        significance=(
            "The same molecule can carry a different charge under different test conditions. That can "
            "help explain an apparent disagreement between results and identify when an experimental "
            "acidity measurement would be informative."
        ),
    ),
    "sygma": Evidence(
        "published_benchmark",
        "Each parent is expanded with pinned SyGMa 1.1.0 tables, 148 phase I and 27 phase II rules under fixed SHA-256 "
        "digests, over 1 to 4 total cycles, one of each by default. A product's score multiplies the empirical rule "
        "weights along its best permitted route, each above 0 and at most 1; ranks run within one parent, and a route "
        "retaining 15 per cent or less of the parent's heavy atoms is dropped. The authors recovered 68 per cent of "
        "observed metabolites on an independent set, 30 per cent inside the top three, recovery depending on the "
        "enumeration settings.",
        "The list shows possible products of chemical changes to the starting molecule. A higher rank "
        "gives a reason to look for a product in a sample. The published rules missed some products that "
        "were actually observed. Neither a high rank nor an omission establishes what the sample "
        "contains.",
        "https://doi.org/10.1002/cmdc.200700312",
        basis="SyGMa 1.1.0 rule enumeration: the authors' independent recovery test of the published rule weights",
        significance=(
            "The list can help interpret a new signal in a measurement by suggesting a possible "
            "identity. Keeping the search open to other products also matters when the signal has no "
            "match on the list."
        ),
    ),
    "prodigy_affinity": Evidence(
        "published_benchmark",
        "prodigy._calculate builds the two named chain groups from complete standard protein residues, excluding "
        "nonpolymer ones, and runs prodigy_prot with a 5.5 A interpartner heavy-atom contact radius at 25 C by "
        "default, recording predicted_delta_g_kcal_mol and a derived dissociation constant in mol/L. Vangone and "
        "Bonvin's 81-complex development set gave Pearson r 0.73 and RMSE 1.89 kcal/mol. Locally the reader reproduced "
        "the authors' -13.069 kcal/mol on 1TIM, but on durvalumab fragment 5XJ4 it returned 142.8 nM at 25 C where "
        "surface plasmon resonance measured 0.667 nM, about 214-fold weaker. No pass threshold.",
        "The calculation estimates how tightly two proteins bind from contacts in their modeled "
        "arrangement. A smaller predicted dissociation constant means tighter binding. In one local "
        "comparison the prediction was about 214 times weaker than the measurement. That example "
        "illustrates uncertainty without defining an error range for every pair.",
        "https://wenmr.science.uu.nl/prodigy/method",
        basis="PRODIGY contact and non-interacting-surface fit, beside this repository's own antibody-fragment control",
        significance=(
            "When two protein pairs have close predictions, a direct measurement on each under the same "
            "conditions can resolve which binds more tightly."
        ),
    ),
    "toxscan": Evidence(
        "published_benchmark",
        "Reads a saved author CSV export: 26 yes/no classification labels and 5 numeric displays on the exporter's own "
        "scale. Performance is the authors' mean test-set AUROC (Table S1) and fraction correct (Table S2), with "
        "standard deviations over ten random-seed runs: Ames 0.879 (SD 0.016) and 87.6% (SD 1.2%); carcinogenicity "
        "0.775 and 72.0%; hERG at the 10 micromolar IC50 cutoff 0.671 and 65.5%, and at 30 micromolar 0.670 AUROC yet "
        "78.3% accuracy. No cut is applied to any label, and no local re-test exists.",
        "Each yes or no is the published model's prediction for one specific test. The performance "
        "numbers describe how the model did across its test compounds. For example, overall accuracy "
        "rose when the heart-channel cutoff changed, while the model's ability to rank blockers above "
        "nonblockers barely changed. Neither number gives the chance of harm for this compound.",
        "https://doi.org/10.1021/acs.est.5c04614.s001",
        basis=(
            "Per-endpoint AUROC and fraction correct from the ToxScan authors' own test partitions, keyed to export "
            "columns"
        ),
        significance=(
            "Different safety questions require different tests. Knowing which label is backed by "
            "stronger evidence helps decide which result warrants confirmation first."
        ),
    ),
    "cypstrate": Evidence(
        "published_benchmark",
        "The pinned CYPstrate v0.0.25 image, run offline on CPU, returns Substrate or Non-substrate for each nominated "
        "molecule and each requested isoform, one to all nine supported human CYP isoforms, plus the MACCS Tanimoto "
        "similarity to its nearest training compound, 0 to 1, with no cutoff. The authors report Matthews correlation "
        "from 0.37 to 0.81 in best-performance mode, which may abstain, and from 0.32 to 0.70 in full-coverage mode, "
        "which may not, on a stratified 20 per cent holdout of their 1,831-compound development set. Neither range is "
        "retested here.",
        "Each label predicts whether one named liver enzyme can act on the compound. The similarity "
        "score shows how much the molecule resembles the nearest training example. The study reported "
        "different results across enzymes and across modes that allow or suppress an uncertain answer.",
        "https://doi.org/10.3390/molecules26154678",
        basis="CYPstrate per-isoform substrate classifiers: the authors' own holdout from their 1,831-compound set",
        significance=(
            "Knowing which enzyme may process a compound helps interpret a metabolism experiment. The "
            "rate of breakdown and whether the compound blocks that enzyme are separate questions."
        ),
    ),
    "bayesherg": Evidence(
        "published_benchmark",
        "Mean hERG-blocker probability, 0 to 1, over 30 Monte Carlo dropout draws of the digest-pinned GIST-CSBL "
        "checkpoint on CPU, unseeded upstream; its two variance terms must reconcile with mean(p)(1-mean(p)) to a "
        "relative tolerance of 1e-5. On the authors' external set 1 (44 compounds, blocker set by an IC50 cutoff of 10 "
        "micromolar) it identified 25 of 30 blockers, 83.3% sensitivity, and 12 of 14 nonblockers, 85.7% specificity. "
        "Local controls returned 0.9593 for dofetilide and 0.000003 for ethanol on two runs. No probability cut is "
        "applied.",
        "A value nearer 1 means the model favors a positive call for blocking a heart potassium channel. "
        "On the authors' 44-compound test it detected 25 of 30 blockers and correctly cleared 12 of 14 "
        "nonblockers. Variation between model runs reflects how the model behaves on this input. A "
        "channel measurement checks the compound itself.",
        "https://doi.org/10.1093/bib/bbac211",
        basis=(
            "One published external hERG panel for the pinned BayeshERG checkpoint, read as a 30-draw Monte Carlo mean"
        ),
        significance=(
            "This channel helps heart cells reset electrically between beats. A predicted block can "
            "guide laboratory follow-up, while the effect on a person's heartbeat depends on additional "
            "evidence, including exposure."
        ),
    ),
    "delphi_psr": Evidence(
        "published_benchmark",
        "The pinned checkpoint, Zenodo 21823887, 7,204,447 verified bytes, is a four-layer eight-head transformer over "
        "one-hot VH and VL windows of 135 residues each plus the IMGT 105-117 HCDR3 of up to 25, returning the softmax "
        "probability of the assay pass class, bounded to 0-1. The Institute for Protein Innovation's registry reports "
        "mean ROC AUC 0.8821, SD 0.0312, in 10-fold internal validation on private paired antibodies; nothing here "
        "checks it. At most 64 pairs are scored on CPU. No cutoff is applied and no held-out error against a measured "
        "PSR exists here.",
        "The model scores whether an antibody sequence resembles ones that passed a laboratory test for "
        "sticking to unrelated proteins. Higher means cleaner on this test. A lower score suggests "
        "stickier behavior. This is not the viscosity model's 0 to 1 range, and the provider's ranking "
        "result does not establish a pass probability for this particular antibody.",
        "https://github.com/proteininnovation/delphi/blob/f3ce7ff9f87c673dd7ad4677d142edf9166d5e81/"
        "config/model_registry.yaml#L209-L223",
        basis="Provider-reported cross-validated discrimination of the pinned DELPHI v4 paired one-hot PSR checkpoint",
        significance=(
            "Binding to unrelated material can contribute to a signal attributed to the intended target. "
            "A separate measurement of this kind of stickiness helps interpret that signal."
        ),
    ),
    "ligand_caco2": Evidence(
        "published_benchmark",
        "Two signed native model scores per compound, efflux ratio from Caco2ER and apparent permeability from "
        "Caco2Papp, come from the pinned AstraZeneca GNN-MTL checkpoint (Zenodo 16948542, SHA-256 and length fixed) "
        "under a runtime pinned to Chemprop 2.3.1, qualified against the published Chemprop 2.1.0 artifact; the two "
        "MDCK heads stay hidden. On external NMMPDB macrocycles the published baseline reached Spearman 0.40 for "
        "permeability and 0.19 for efflux, before that checkpoint was retrained on proprietary rows. Any finite value "
        "is taken; no units, no cutoff.",
        "The two scores rank how a compound may move across a layer of cells and how strongly transport "
        "may favor the return direction. The external study of an earlier model tracked permeability "
        "rankings modestly and efflux rankings weakly. A bidirectional cell assay measures transport in "
        "both directions for the actual compound.",
        "https://doi.org/10.1021/acsomega.5c04861.s001",
        basis=(
            "AstraZeneca Caco-2 GNN-MTL: external macrocycle test of an earlier model, not of the retrained checkpoint"
        ),
        significance=(
            "A compound can act strongly in a test tube yet cross a cell barrier poorly. The two scores "
            "identify different transport questions to investigate when interpreting exposure."
        ),
    ),
    "spyrmsd": Evidence(
        "published_benchmark",
        "spyrmsd 0.9.0 symmrmsd runs with center and minimize both off, so the value is the smallest heavy-atom "
        "root-mean-square deviation in A between the redocked pose and its experimental reference in their declared "
        "common frame, minimized only over element- and heavy-isotope-labelled graph mappings, for 1 to 256 heavy "
        "atoms in one connected fragment and at most 4,096 mappings. The record's published comparison on 40,439 "
        "redocked poses agreed with Open Babel to within 0.00005 A, checking the arithmetic, not pose recovery. No "
        "pass threshold applies anywhere.",
        "This distance summarizes how far the heavy atoms of a docked molecule lie from their positions "
        "in the experimental reference. Smaller means a closer match in the supplied coordinate frame. "
        "Equivalent atoms can swap labels without increasing the distance. The published comparison "
        "checked the distance calculation itself.",
        "https://doi.org/10.1186/s13321-020-00455-2",
        basis="Symmetry-corrected heavy-atom pose RMSD checked against an independent RMSD implementation",
        significance=(
            "Comparing a prediction with a known position shows whether the docking poses reproduce that "
            "example. It helps judge how much interpretation to place on proposed contacts in similar "
            "cases."
        ),
    ),
    "protein_sol": Evidence(
        "published_benchmark",
        "Nothing is computed here. The reader parses the native seq_prediction.txt, requires exactly the columns ID, "
        "percent-sol, scaled-sol, population-sol and pI, and accepts a row within 0 to 1 for scaled-sol and "
        "population-sol, 0 to 100 for per cent and pH 0 to 14; all four values are kept, scaled-sol is the stored "
        "unit, and matching needs at least 21 standard residues. The record cites Hebditch et al. 2017 correlation "
        "0.621 with measured E. coli cell-free solubility on the data used to fit the model; no held-out error is "
        "verified and no threshold applies.",
        "A higher score means the protein sequence resembles sequences that stayed more soluble in the "
        "study's bacterial cell-free system. The score is scaled from 0 to 1. A value of 0.8 does not "
        "mean that 80 percent of a prepared sample will dissolve. The intended solution and expression "
        "conditions need their own measurement.",
        "https://doi.org/10.1093/bioinformatics/btx345",
        basis="Protein-Sol's own native report, read back after its fit to Niwa cell-free solubility data",
        significance=(
            "Only the dissolved portion of a sample is available for many measurements. Knowing the "
            "amount that stays in solution helps distinguish a preparation problem from a weak "
            "biological signal."
        ),
    ),
    "cellprofiler": Evidence(
        "reference_dependent",
        "The digest-pinned CPU-only CellProfiler 4.2.8 image runs UnmixColors with its hematoxylin and DAB presets, "
        "then MeasureImageIntensity inside the supplied mask; mean and median DAB are kept only within 0 to 1 on "
        "CellProfiler's normalized scale (arbitrary units) with a matching masked-pixel count. The reported figure is "
        "the signed test-minus-negative mean DAB. The negative field must be an isotype or no-primary control matching "
        "on material, specimen, tissue, region, batch and acquisition, with a different reagent. No cut or diagnostic "
        "accuracy exists.",
        "The screen subtracts the control's average brown staining from the test region's average on the "
        "same arbitrary brightness scale. A positive difference means stronger staining in the test "
        "region, while a negative value means stronger staining in the control. Repeated fields show how "
        "consistent the difference is. Binding specificity needs separate evidence.",
        "https://cellprofiler-manual.s3.amazonaws.com/CPmanual/UnmixColors.html",
        basis=(
            "Masked-region DAB stain intensity from CellProfiler 4.2.8 unmixing, against a matched reagent control "
            "field"
        ),
        significance=(
            "A brown region can appear in a control too. Comparing the same tissue and acquisition "
            "conditions makes it easier to judge whether the candidate adds a signal above that "
            "background."
        ),
    ),
    "epa_httk": Evidence(
        "published_benchmark",
        "httk 2.7.4 draws 1,000 adults aged 18 to 79 by direct NHANES resampling and reports 5th, 50th and 95th "
        "percentile plasma steady-state concentration in mg/L from the 3compartmentss model at a fixed 1 mg/kg/day "
        "oral intake, in vitro uncertainty off. It runs only on measured human clearance with p at most 0.05 and "
        "unbound plasma fraction 1e-4 to 1. An earlier httk study of 74 drugs and 11 environmental chemicals reported "
        "R-squared about 0.34 against human steady-state concentrations inferred at that intake; this configuration's "
        "coverage is unverified.",
        "The three values mark the low, middle and high parts of the predicted steady-state plasma "
        "concentrations for simulated adults at one daily intake. They describe variation among those "
        "simulations. They do not give the probability that an actual person's concentration lies in "
        "this range, and the current configuration has no verified coverage estimate.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC4560038/",
        basis="EPA httk 2.7.4 adult-population oral simulation on measured human clearance and plasma binding inputs",
        significance=(
            "Different people can reach different circulating concentrations at the same intake. Showing "
            "that spread makes clear what a single average would hide when comparing exposure estimates."
        ),
    ),
    "canagliflozin_pbpk": Evidence(
        "reference_dependent",
        "The control simulates a 188 mg oral dose over 170 hours with canagliflozin SBML model 0.8.0 under "
        "libroadrunner 2.11.0, reporting six first-day peaks in umol/L for gut lumen, liver tissue, kidney plasma and "
        "venous plasma plus venous M5 and M7, and excreta in umol. Seven-day recovery is converted to per cent of "
        "molar dose beside FDA review means of 32.5% in urine and 60.4% in feces from 6 participants; the recorded "
        "0.8.0 run gave 30.37% and 57.58%, low by 2.13 and 2.82 points. The authors used 22 clinical studies for "
        "calibration and evaluation.",
        "This reference run always simulates the same drug. Its predicted recovery in urine and feces "
        "came within about two to three percentage points of the study averages. The study also "
        "contributed to model development, so agreement here checks expected behavior on a familiar "
        "case.",
        "https://doi.org/10.20944/preprints202601.2095.v1",
        basis="Fixed 188 mg oral canagliflozin control on the pinned 0.8.0 SBML model against its own recovery study",
        significance=(
            "A reference run makes changes in the installed simulation easier to notice. Confidence in a "
            "different compound still depends on evidence for that compound."
        ),
    ),
    "pksim": Evidence(
        "reference_dependent",
        "For one nominated compound the screen runs a prepared individual human PK-Sim 12.3.173 model, refusing "
        "population runs, reading each selected output path from the exported CSV: peak concentration is the largest "
        "value on that grid, peak time is the grid point where it occurs, with no fitted maximum or extrapolation, and "
        "the trapezoidal AUC covers only the sampled interval, in the export's own concentration and time units. No "
        "cutoff, dose target or exposure band is applied, and this repository records no comparison with measured "
        "concentrations.",
        "The curve predicts concentrations over time for the selected person, dose, and blood or tissue "
        "location. The displayed peak is the largest value in the exported file. A coarse grid can step "
        "straight over the true peak. The area under the curve covers only the times shown.",
        "https://docs.open-systems-pharmacology.org/working-with-pk-sim/pk-sim-documentation/pk-sim-simulations",
        basis="One configured individual human PK-Sim 12.3.173 simulation read off its own exported time grid",
        significance=(
            "Peak concentration and the length of exposure answer different questions. The time points "
            "and sampling location determine which measured concentration curve makes a fair comparison."
        ),
    ),
    "scscore": Evidence(
        "published_benchmark",
        "Each molecule scores 1 to 5 as 1 plus 4 times the sigmoid of the released full-Reaxys 1024-bit Boolean "
        "network output, on a 1024-bit radius-2 chiral Morgan fingerprint, weights pinned by SHA-256. In one "
        "comparison of 2 to 256 candidates it adds dense ranks, lowest complexity first, ties sharing a rank, only if "
        "all scored. Training signal: product-over-reactant ordering over roughly 12 million Reaxys reactions; the "
        "release scored products above their reactants on 90.8% of held-out pairs. No cutoff exists and no error "
        "against measured cost is recorded.",
        "A score closer to 5 means the molecule looks more complex under patterns learned from published "
        "reactions. The model learned how starting materials and products compare. It supplies no "
        "recipe, number of steps, yield or cost for the proposed molecule.",
        "https://doi.org/10.1021/acs.jcim.7b00622.s001",
        basis="SCScore full-Reaxys 1024-bit Boolean network, ordered on held-out Reaxys product and reactant pairs",
        significance=(
            "Molecules with similar scores can differ considerably in the effort needed to make them. "
            "Reviewing an actual route can change which candidate is practical to obtain."
        ),
    ),
    "molprobity_geometry": Evidence(
        "reference_dependent",
        "CCTBX 2025.11 Ramalyze and Rotalyze give favored, allowed and outlier counts for backbone and side-chain "
        "torsions on their own denominators, as outlier per cent; Probe2 gives serious clashes per 1,000 eligible "
        "atoms after Reduce2 rebuilds hydrogens with flips off, cross-checked against CCTBX's own clashscore. Rotalyze "
        "reads the 8000 rotamer tables; the torsion references are the quality-filtered MolProbity Top8000 "
        "distributions, while Probe2 reads the submitted positions. No percentile, combined score or cutoff is "
        "computed; no held-out error exists.",
        "The three results highlight unusual backbone angles, side-chain angles and close contacts "
        "between atoms. Each uses its own count and scale. An outlier indicates a place to inspect in "
        "the model. On its own it cannot establish that the protein adopts a different shape.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5734394/",
        basis="Three CCTBX 2025.11 whole-model readouts: two MolProbity torsion references and a Probe2 clashscore",
        significance=(
            "A questionable local arrangement can affect a proposed contact even when the rest of a "
            "structure looks plausible. The location of an outlier helps decide which structural claims "
            "need a closer check."
        ),
    ),
    "tnp_profile": Evidence(
        "reference_dependent",
        "Six descriptors on TNP's NanoBodyBuilder2 model of the VHH: total CDR length and CDR3 length in residues; "
        "CDR3 compactness in residues per A; and the PSH, PPC and PNC patch scores on TNP's scale, Kyte-Doolittle "
        "hydrophobicity, pH 7.4. Each carries the release's flag, calibrated on 36 clinical-stage VHHs that also sat "
        "in its 108-domain Fc-fusion panel. On the archived caplacizumab VHH1 model TNP reproduced both loop lengths, "
        "but its published positive-charge score, 0.5694 amber, recalculated to 0.0000 green. No developability-assay "
        "accuracy is recorded.",
        "This single-domain antibody profile compares loop lengths, packing and surface patches with a "
        "set of antibodies that reached clinical studies. A flag means a feature is unusual for that "
        "group. The sequence fixes the loop lengths, while the estimated patches can change when a "
        "different structure is used.",
        "https://doi.org/10.1038/s42003-026-09594-y",
        basis="TNP 0.1.0 descriptor flag ranges calibrated on 36 clinical-stage VHH domains",
        significance=(
            "A comparison with familiar antibodies can highlight an unusual feature worth examining. An "
            "independent measurement can show whether that feature actually affects the behavior of the "
            "sample."
        ),
    ),
    "vina_pose": Evidence(
        "reference_dependent",
        "RunPoses.score matches every mmCIF heavy atom uniquely to both prepared PDBQT files within 0.000501 A per "
        "axis, checks the ligand is in the box, then runs the located Vina binary as --score_only --scoring vina --cpu "
        "1 --seed 1 --spacing 0.375 under a 120 second cap, records its SHA-256, refuses any version but 1.2.7 and "
        "reads the Estimated Free Energy of Binding in kcal/mol. Trott and Olson fitted the function on PDBbind "
        "affinities. Locally 1IEP imatinib scored -12.513; a 3 A shift raised it to +72.033. No pass threshold, no "
        "held-out affinity error.",
        "This calculation scores the supplied position of the molecule. More negative values mean the "
        "scoring rules favor that arrangement. An unfavorable value can reflect atoms placed too close "
        "together. Small differences between scores do not establish which compound binds more tightly.",
        "https://doi.org/10.1002/jcc.21334",
        basis="AutoDock Vina 1.2.7 score-only rescoring of a pose checked atom by atom against its structure",
        significance=(
            "Two placements of the same molecule can receive very different scores. Inspecting the pose "
            "can reveal when a ranking depends on the placement rather than a real difference between "
            "compounds."
        ),
    ),
    "ligand_alerts": Evidence(
        "reference_dependent",
        "Runs PAINS A, B, C (Baell and Holloway 2010), BRENK (Brenk et al. 2008) and the NIH set from RDKit's local "
        "FilterCatalogParams; any match is a hit at threshold 0, a module convention. Windows: MolWt at most 500 Da; "
        "Wildman-Crippen MolLogP at most 5, Lipinski 1997's ClogP cut read on another estimator whose MLogP cut is "
        "4.15; NHOHCount at most 5, NOCount at most 10, the counts that rule used; QED at least 0.5 and synthetic "
        "accessibility at most 6.0 on Ertl and Schuffenhauer's 1-to-10 scale, defaults with no pass mark. No "
        "interference rate is measured.",
        "A flag identifies a chemical pattern associated with interference in some tests. The same "
        "pattern can occur in a compound with real activity. The size and other property limits are "
        "screening conventions. A molecule outside a window needs interpretation in the context of the "
        "intended experiment.",
        "https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures",
        basis="RDKit FilterCatalog substructure hits plus Lipinski-style descriptor windows on the parsed SMILES",
        significance=(
            "A second assay with a different way of detecting activity can help distinguish a real "
            "result from interference. This avoids discarding or advancing a molecule on its structure "
            "alone."
        ),
    ),
    "peptide_rbc_evidence": Evidence(
        "source_evidence",
        "One measured hemolysis percentage per row, 0 to 100 per cent, with its concentration in uM, ug/mL or mg/mL "
        "and exposure time in minutes, both positive. A row is admitted only where controls_qc reads accepted; failed, "
        "not_reported and blank each refuse it with a named blocker. Species must be one of nine and matrix either "
        "washed_rbc or whole_blood. Replicates stay separate rows and are never averaged; the record counts qualified "
        "observations and the human subset. Nothing is fitted or unit-converted and no cutoff is applied, so no model "
        "error applies.",
        "The percentage records how many red blood cells broke open in the source test at its stated "
        "concentration and exposure time. Read each repeat alongside its controls. A low value in one "
        "setting leaves the result in another buffer or another species open.",
        basis=(
            "User-supplied red-cell hemolysis readings admitted only where the source reported accepted assay controls"
        ),
        significance=(
            "This is direct evidence about the particular preparation tested. Matching those conditions "
            "helps a reader see which questions about contact with blood have already been examined."
        ),
    ),
    "solubility": Evidence(
        "source_evidence",
        "This reads a solubility.tsv or solubility.csv beside a run; a file past 1,048,576 bytes or past 32 rows is "
        "withheld whole, not trimmed, and a row is stored only with a finite numeric score plus both a method and a "
        "source, since a bare number has no scale and an unsourced one cannot be traced. Two differing score columns "
        "in one row, or two differing method or unit cells, are refused rather than reconciled, and a native "
        "Aggrescan3D per-residue CSV is refused outright. No cross-method threshold is applied, so this reader has no "
        "accuracy figure of its own.",
        "Each row carries a result from the named source. Check what the method measured or predicted "
        "and which way its scale runs. Scores from different methods may describe different properties, "
        "such as clumping or the amount that remains dissolved.",
        basis="Run-supplied solubility or aggregation rows kept with each producer's own method, study and scale",
        significance=(
            "Comparing like measurements avoids ranking two candidates simply because their studies used "
            "different scales. A measurement in the intended formulation can settle a disagreement that "
            "the imported scores leave open."
        ),
    ),
    "toxicology_table": Evidence(
        "source_evidence",
        "Reads toxicology.tsv ahead of toxicology.csv. Cells must be nanomolar; a micromolar cell is never rescaled, "
        "and a column named only for the protein or the analyte needs an explicit nM unit cell first. Ten axes: hERG, "
        "NaV1.5, five CYPs, P-gp, BCRP and BSEP. A reading at or below 10,000 nM is a hit, the same cut on every axis, "
        "stored as program_convention_10uM and marked NOT A PUBLISHED THRESHOLD. The lowest finite non-negative cell "
        "is the reading, n_readings counts that axis's cells, and a bound decides only when every value it admits "
        "falls on one side.",
        "Each entry is a reported concentration for an assay on a named protein. A smaller concentration "
        "means the reported effect occurred at a lower concentration in that assay. The project's 10 "
        "micromolar line flags results for review. A bound that straddles the line decides nothing about "
        "which side contains the true value.",
        basis="Operator-supplied nanomolar panel readings and inequality bounds for ten named off-target proteins",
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
def _group(keys: str, status: str, basis: str, summary: str, interpretation: str, significance: str = "") -> None:
    evidence = Evidence(status, summary, interpretation, basis=basis, significance=significance)
    for key in keys.split():
        _METHODS[key] = evidence


_group(
    "octant", "source_evidence",
    "Published Octant measurements of CYP3A4 inhibition for the same compound",
    "The lookup reports the middle IC50 value in nanomolar for an exact chemical identifier match, together with "
    "the number of readings. The converted release contains 1,084 rows and reports no spread for that median. "
    "Reads the converted CYP3A4 subset built from the OpenADMET Octant inhibition release under CC BY 4.0, whose "
    "potency column is a negative log10 molar pIC50 turned into nanomolar before storage; the unconverted table "
    "is refused at lookup, so a 6 cannot be read as 6 nanomolar when it means 1,000. The 10,000 nanomolar cut "
    "stored beside the reading is this program's convention. The release measures CYP3A4 only.",
    "The database reports how much of this exact compound was needed to halve the activity of CYP3A4, an enzyme "
    "involved in breaking down many medicines. A smaller concentration means stronger inhibition in that test. If "
    "there are several readings, the middle value and the count are shown. Their spread is unknown.",
    "The result helps flag a potential interaction with medicines that use the same enzyme. Whether it matters in "
    "practice depends partly on the concentration the compound reaches.",
)
_group(
    "chembl_panel", "source_evidence",
    "Published ChEMBL measurements for the compound, grouped by assay and by what was measured",
    "For exact nanomolar IC50, Ki or Kd measurements, each assay and endpoint keeps its own median. Bounded "
    "readings are counted separately. Several groups can therefore have results without one overall value. Reads "
    "measured ChEMBL activity for the nominated compound, matched by InChIKey against ten named targets, "
    "CHEMBL240 for the hERG channel through CHEMBL6020 for the bile salt export pump, over the public EBI "
    "interface with no release pinned. The 10,000 nanomolar cut stored beside each axis is this program's "
    "convention.",
    "Each row summarizes published measurements for this compound in one assay. Two concentrations can describe "
    "different things, such as binding strength and the amount needed to halve activity. Compare like with like. "
    "A result reported only as above or below a limit is counted separately.",
    "Looking at the original assays can show whether an apparent safety concern rests on several consistent "
    "measurements or on one result obtained under different conditions.",
)
_group(
    "bindingdb_exact", "source_evidence",
    "BindingDB measurements for the exact chemical identifier recomputed from each structure",
    "This lookup returns published measurements with their sources. Prediction error is inapplicable to the "
    "retrieval step, and matching the identifier does not verify the original assay. Reads the local BindingDB "
    "panel subset, matching on a full InChIKey recomputed from the SMILES by RDKit because BindingDB's own ligand "
    "key agreed with RDKit on only 64.60 per cent of 4,000 sampled rows. Only rows whose relation is exactly "
    "equals count; each endpoint, curation marking and study source keeps its own median in nanomolar, so several "
    "groups leave no single value. Multichain preparations are not filtered by default. The 10,000 nanomolar axis "
    "cut is this program's convention, not a published rule.",
    "The compound identifier matches a published measurement. Within the same test, a smaller concentration "
    "generally means less compound was needed for the reported effect or binding. Read the endpoint and study "
    "beside the value. A missing target entry leaves that target untested in this lookup.",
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
    "Distance-based counts of nearby atoms and ring centres in one ligand pose",
    "One test pose gave 65 hydrophobic proximities. Separating the partners reduced all classes to zero. This "
    "checks distance counting for a known movement. Method native_geometric_ifp_v2 counts heavy-atom pairs inside "
    "project cutoffs in A: hydrophobic 4.5 (ligand carbon with no N/O/F neighbour vs protein carbon), hbond 3.5 "
    "on N/O/F pairs, pi_stacking 5.5 between aromatic ring centroids, salt_bridge 4.5 from ligand formal charge "
    "to Asp/Glu or Arg/Lys/His, halogen 3.5 from ligand Cl, Br, I to protein N/O/F. Counts are neighbour tallies, "
    "not contacts. Every entry is no_cut: no published pass mark for these counts. No independent error estimate "
    "is reported for this method.",
    "The counts describe nearby atoms or ring centres in the supplied pose. For example, two suitable atoms close "
    "together can count as a possible hydrogen bond even when their hydrogens are missing from the file. A larger "
    "tally means more qualifying neighbours. It gives no direct measure of binding strength.",
    "A single total can conceal very different arrangements. The breakdown helps explain why two drawings score "
    "differently without treating a close approach as an experimentally observed interaction.",
)
_group(
    "contact_surface", "reference_dependent",
    "Distance-weighted area on the surfaces facing the selected chain",
    "The 1TIM dimer measured 995.78 A^2 on the facing side. Separated partners gave zero. These checks show the "
    "calculation responds to separation. contact_ms is a distance-weighted interfacial area in A^2, each buried "
    "dot counted as area times exp(-weight x squared nearest distance), after Lawrence and Colman 1993; TorchCMS "
    "runs at probe 1.7 A, weight 0.5. It is the target-side figure: the surface of every chain other than the "
    "named chain of interest. The disease screen asks that side only, on cpu; asking for the target chain returns "
    "the binder-side figure. Above 0 is an interface, 0 none, null not measured. No pass threshold or independent "
    "binding error estimate is established.",
    "The number describes how much surface on the facing partners lies close to the chain you selected. Closer "
    "surface points carry more weight. Switching the selected chain changes which side is measured. Zero means no "
    "contact under this definition, while a missing value means there was no measurement.",
    "This makes comparisons of how two models fit together interpretable. Choosing a different side or using a "
    "different surface calculation can change the number even for the same pair of structures.",
)
_group(
    "dockq", "reference_dependent",
    "DockQ v2 comparison with a reference complex, checked on matching and displaced partners",
    "The 1TIM complex scored 1.0000 against itself and 0.0111 after a partner was displaced. These controls show "
    "how relative position affects the agreement score. global_dockq is the 0-to-1 figure the DockQ v2 executable "
    "prints as Total DockQ, read through --json, with v2's automatic chain mapping; it is run as a subprocess "
    "since DockQ pins numpy<2. Bands are the authors' own (Mirabello and Wallner, Bioinformatics 40(10) 2024): "
    "0.80 high, 0.49 medium, 0.23 acceptable, below that incorrect. dockq_sum adds the interfaces, is capped at "
    "their count and measured 3.0 on a three-chain identity test. dockq_min has no default. No independent error "
    "estimate is reported for this method.",
    "A score near one means the partners lie together much as they do in the supplied reference complex. Near "
    "zero means their relative placement differs. The published bands describe agreement with a known "
    "arrangement. They do not measure binding strength or establish which arrangement occurs in a new experiment.",
    "When a reference exists, this score helps judge whether a model reproduces the way its partners meet. Each "
    "partner can have a plausible shape even when the two are placed incorrectly.",
)
_group(
    "lddt", "reference_dependent",
    "Local distances between atoms compared with a reference structure using Biotite",
    "Identical and translated coordinates both scored 1.0. A local displacement scored 0.8738, and averaging two "
    "predictions against one reference gave 0.9369. These check distinct properties of the implementation. "
    "all_atom_lddt is a 0-to-1 local distance difference score from biotite's lddt (biotite>=1.6.0) in "
    "AllAtomLDDT: inclusion_radius 15.0 A, an occupancy>0 mask on the reference, symmetry resolved at subunit "
    "then atom level up to 720 assignments. Atom counts must match and the reference must be one per prediction "
    "or shared, or it returns NaN; several predictions average into one figure. No pass threshold or independent "
    "error estimate is established.",
    "This compares distances between nearby atoms in the model with those in a reference. A score near one means "
    "most assessed distances are similar. Rotating or moving the whole structure leaves those internal distances "
    "unchanged. An average can conceal a local region that fits poorly.",
    "A structure may have the right overall outline while placing neighbouring atoms differently. This score "
    "helps distinguish local packing disagreement from a harmless change in the drawing's orientation.",
)
_group(
    "fnat", "reference_dependent",
    "Fraction of reference interface contacts recovered under the CAPRI distance rule",
    "Self-comparison recovered all 124 reference contacts. After the chains were separated, none were recovered. "
    "This tests known arrangements. fnat is on 0-1: reference interface residue pairs the model reproduces, over "
    "the reference count, a contact being a residue pair with heavy atoms within 5.0 A, the CAPRI convention. Two "
    "distinct chains are required; residues correspond by chain, number and insertion code. fnonnat is the "
    "model's contact fraction absent from the reference. Method id fnat_capri_v2; iRMSD and LRMSD are not "
    "computed, so this is not DockQ. fnat_min has no default. No independent error estimate is reported for this "
    "method.",
    "The fraction tells you how many residue contacts in the reference complex also appear in the model. One "
    "means all reference contacts were recovered. Extra contacts in the model are counted separately. Different "
    "chain labels or residue numbering can make equivalent contacts appear missing.",
    "This helps determine whether two structures show the partners meeting in the same place. Checking the "
    "correspondence first avoids treating a numbering difference as a change in the interface.",
)
_group(
    "ca_rmsd", "reference_dependent",
    "Aligned backbone distances from the starting structure used in partial diffusion",
    "For the same ubiquitin pair, reversed atom order once produced 12.637 A. Matching all 76 backbone positions "
    "one to one gave 0.000003 A. Correct atom correspondence is essential to this comparison. "
    "ca_rmsd_to_input.rmsd is a distance in A from StructureComparisonMetric: metric_type rmsd, protein C-alpha "
    "align and subset masks, match_selected_positions true, partial_diffusion batches, biotite superposition. The "
    "stored value is a plain RMSD; the median reduces across designs. No pass cut is configured. Eight displaced "
    "atoms gave 1.628457 A against an independent double-precision fit.",
    "The number summarizes how far matched backbone points moved from the starting structure after the two shapes "
    "were aligned. A value near zero means the starting shape was retained. Large movements count more heavily in "
    "the average, and an incorrect pairing of points can inflate it. The value measures departure from the input.",
    "A small change may be desirable when preserving a region and uninformative when exploring alternatives. The "
    "design goal determines how to interpret the distance.",
)
_group(
    "openfe", "reference_dependent",
    "Repeated OpenFE calculations in the bound and solvent settings for the same molecule pair",
    "The reader matched the OpenFE 1.13.0 command-line output to printed precision on nine published TYK2 "
    "comparisons, including all 54 per-repeat estimates and MBAR errors. This checks the reader against the "
    "original software. read_openfe_rbfe reads RelativeHybridTopologyProtocolResult JSON for one directed ligand "
    "edge, requires both legs under one mapping, solvent and settings fingerprint, and reports ddG in kcal/mol as "
    "complex mean minus solvent mean. Uncertainty is the quadrature of each leg's sample SD across repeats, as in "
    "OpenFE 1.12+, so one repeat leaves it null; per-repeat MBAR errors are kept apart. Agreement with "
    "experimental affinity and a pass threshold have not been established.",
    "The calculation predicts a change in binding when going from the first named molecule to the second. In this "
    "direction a negative value favors the second molecule. Check the spread across repeated runs as well as the "
    "sampling error within each run. A small predicted difference relative to those uncertainties gives weak "
    "evidence for an ordering.",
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
    "Independent check of a pmx energy-change report against the original work records",
    "Three water-phase tutorial runs gave -8.85, -8.86 and -9.15 kJ/mol, with errors of 0.33, 0.32 and 0.34 "
    "kJ/mol respectively. The comparison checks whether the recorded work reproduces the reported estimate. "
    "read_pmx_bar takes a pmx analyze_dhdl.py report's BAR dG and analytical error in kJ/mol, re-fits BAR with "
    "PyMBAR from both original work files scaled by pmx's gas constant 0.00831447215 kJ/(mol K) times the "
    "recorded temperature, and rebuilds the error from pmx's BAR.calc_err work-overlap variance; a mismatch past "
    "printed rounding is refused, and each direction needs two work samples. Its bootstrap error is not "
    "reproducible. Agreement with experimental affinity and a pass threshold have not been established.",
    "This independently recalculates the reported energy change for one transformation using the recorded "
    "temperature and work in both directions. Agreement within printing precision verifies that arithmetic for "
    "the supplied files. The error describes sampling uncertainty. Agreement alone does not establish agreement "
    "with a binding experiment.",
    "A reversed transformation or inconsistent inputs can lead to opposite conclusions about the same comparison. "
    "Rechecking the original work records can expose that discrepancy.",
)
_group(
    "openmm", "reference_dependent",
    "OpenMM energies for the complex and two partners, each prepared independently",
    "Six preparations of the same 1TIM input gave differences from -79.28 to +26.21 kcal/mol. Even the sign "
    "depended on preparation. rescore_complex cuts the input into complex, receptor and ligand subsets via "
    "biotite, prepares each alone through PDBFixer when present, hydrogens at pH 7.0, minimised by default, then "
    "returns three OpenMM energies in kcal/mol under GBn2 and amber14-all.xml; dg_bind is E(complex) - "
    "E(receptor) - E(ligand). The -5.0 kcal/mol bar is labelled a suggested default for an external energy "
    "function; the built-in path returns untested behind independently_prepared_subsystems.",
    "The screen evaluates energies for the complex and its two partners after preparing each separately. "
    "Repeating the preparation of one reference structure even changed the sign of the difference. The component "
    "values can help inspect the setup, but the difference supplies no reliable ranking of binders here.",
    "A change in preparation can look like a change in binding energy. Keeping those effects apart prevents an "
    "unstable calculation from deciding which design appears stronger.",
)
_group(
    "dynamics", "reference_dependent",
    "Variation across the supplied three-dimensional shapes of one protein chain",
    "For a ten-frame local example containing 212 residues, the mean fluctuation was 0.995 A (0.99487 before "
    "rounding). This checks the reported units and precision on one ensemble. dynamics.measure superposes every "
    "frame onto the first by Kabsch, then reports per-residue fluctuation about the ensemble mean, that mean's "
    "drift from frame one, the mean shape spread and the radius of gyration, in A rounded to three decimals, for "
    "5 to 2000 frames of one identical chain of at least 8 residues. All three DynamicsLimits cuts default to "
    "null, so an unconfigured call returns untested behind rmsf_threshold_not_set. No experimental error estimate "
    "or pass threshold is established.",
    "The supplied shapes are aligned, then the screen measures how much each part of the chain varies across "
    "them. A large value marks a region that moves more in this collection. A small value says it stayed similar "
    "in the supplied frames. The recorded collection may cover only some of the molecule's possible movements.",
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
    "Kyte-Doolittle 1982 mean per-residue hydropathy of the designed chain against this program's own 0.1 bar",
    "The arithmetic mean uses the Kyte-Doolittle 1982 scale carried by ExPASy ProtParam and BioPython, from "
    "Arg -4.5 to Ile 4.5. The separate sequence verdict accepts GRAVY at or below 0.1 as a program "
    "convention. This repository records no held-out error against measured solubility or aggregation for "
    "designed chains.",
    "Each amino acid has a score for how strongly it prefers oil to water. GRAVY averages those scores "
    "across the chain. Higher values indicate a greater tendency to avoid water. Two chains can share this "
    "average even when one exposes an oily patch and the other buries it inside its folded shape.",
    "If little protein stays dissolved, the amount available for testing can be much smaller than the "
    "amount added. The average can flag a reason to measure how much stays in solution in the intended "
    "buffer.",
)
_group(
    "instability", "reference_dependent",
    "Guruprasad 1990 dipeptide instability index read against the published ExPASy stability cut of 40",
    "The index sums weights for adjacent amino-acid pairs and scales the total by ten divided by chain "
    "length. The Guruprasad study related the index to how long proteins persisted in cells. The separate "
    "sequence verdict uses the published threshold strictly below 40. No validation for storage lifetime, "
    "melting temperature or degradation of the designed chain is recorded here. Chains shorter than two "
    "residues produce no value.",
    "The index weights pairs of neighbouring amino acids. A value below 40 falls on the side associated "
    "with longer-lived proteins in the original study. The cutoff cannot be read against the hydropathy "
    "number. A melting experiment answers a separate question about how a protein responds to heat.",
    "A protein can break down in cells yet keep its shape during storage, or behave the other way around. "
    "Identify which kind of stability matters before using this flag to choose a follow-up measurement.",
)
_group(
    "protein_charge", "reference_dependent",
    "Bjellqvist 1994 pKa set bisected for this chain's isoelectric point and its net charge at pH 7.4",
    "Net charge at pH 7.4 sums Henderson-Hasselbalch terms over the Bjellqvist et al. 1994 set used by ExPASy Compute "
    "pI/Mw: Lys 10.0, Arg 12.0, His 5.98, Asp 4.05, Glu 4.45, Cys 9.0 and Tyr 10.0, with termini at 7.50 and 3.55 "
    "unless the end residue has its own value. The isoelectric point is bisected over pH 0 to 14 to a bracket of 1e-9 "
    "and stored to four decimals; a chain whose charge never crosses zero records a named blocker instead. Both carry "
    "charge_basis unmodified_linear_chain. No pass band and no measured-charge error apply here.",
    "The first value estimates whether the chain carries more positive or negative charge at pH 7.4. The "
    "second gives its theoretical balance point, the pH where those charges cancel. Charge and pH use "
    "different scales. Both calculations assume an unmodified chain, so the balance point of a real sample "
    "can shift.",
    "Charge influences how a protein moves during separation. If the sample moves differently from the "
    "prediction, measuring its balance point helps distinguish a difference in the material from a problem "
    "with the separation.",
)
_group(
    "aggrescan", "reference_dependent",
    "AGGRESCAN 2007 sequence window profile on the Sanchez de Groot 2005 aggregation-propensity scale",
    "Per-residue values come from the Sanchez de Groot et al. 2005 scale, Asp -1.836 to Ile 1.822, averaged over a "
    "window of 5 residues at or below length 75, 7 to 175, 9 to 300 and 11 above, with a virtual basic residue (mean "
    "of Lys and Arg) before the chain and a virtual acidic one (mean of Asp and Glu) after. The stored na4vss is the "
    "profile sum over length times 100. Hot spots are runs of five or more residues strictly above -0.02, broken by "
    "proline. A chain shorter than its window is blocked. No pass band and no validation figure exist here.",
    "The screen scores short, overlapping stretches and combines them into one number for the chain. A "
    "higher total suggests a greater tendency to clump on this sequence scale. The -0.02 threshold belongs "
    "to the window-average scale. The picker reports the total and window length, so a result here does not "
    "locate a patch.",
    "Clumps can change how much protein is available in an assay. A short stretch might be tucked inside "
    "the folded protein, so measuring clumping in the intended liquid helps determine whether the sequence "
    "signal matters.",
)
_group(
    "aggrescan3d", "reference_dependent",
    "Aggrescan3D structure-based surface aggregation score, declared as an external executable only",
    "No code here runs it or parses its native residue-profile CSV. The catalogue checks for the "
    "executable, and its generic evidence reader can display a supplied numeric observation for the named "
    "candidate and method. The producer's endpoint and unit identify that observation. The catalogue "
    "supplies no validated threshold or accuracy estimate for a whole-structure score.",
    "This method asks whether a folded protein exposes patches associated with clumping. The external tool "
    "is never run and never read in its native format by this picker. A separately supplied observation can "
    "appear with its endpoint and units. Without an observation, the result is untested.",
    "Folding can hide a water-avoiding stretch or bring several stretches together on the surface. A "
    "documented surface score can help explain why proteins with similar sequence averages behave "
    "differently in solution.",
)
_group(
    "bindingdb_chemprop", "not_verified",
    "Chemprop message-passing network fit in this repository on BindingDB nanomolar for Nav1.5, BCRP and BSEP",
    "A Chemprop directed message-passing network, bond messages at depth 3, width 300, mean aggregation, early-stopped "
    "on validation loss at patience 20 and reloaded from its best checkpoint. The recorded CPU fit on 3,087 "
    "axis-compound pairs, one scaffold split per endpoint, gives RMSE in log10 nanomolar of 0.626 for Nav1.5 with "
    "R-squared 0.439 over 157 held-out compounds, 0.736 for BCRP with 0.314 over 107, and 0.619 for BSEP over 43, "
    "whose R-squared of -0.020 is worse than predicting the held-out mean. The catalogue entry states no verified "
    "error.",
    "The model learns patterns of atoms and chemical bonds. For each named protein, a lower predicted "
    "concentration suggests a stronger interaction in the underlying assay. In the recorded test the "
    "bile-salt pump estimate did worse than using the test average. The comparison with the forest uses "
    "different test molecules and is not a head-to-head score.",
    "If the two models disagree about the same target, measuring that interaction can resolve a decision "
    "that their predictions alone leave open. Agreement still needs a check because the two fits draw on "
    "related data.",
)
_group(
    "bindingdb_forest", "not_verified",
    "ExtraTrees fit in this repository on BindingDB log10 nanomolar for Nav1.5, BCRP and BSEP",
    "An ExtraTrees ensemble of 1,000 trees over Morgan count fingerprints, radius 2 on 2,048 bits, predicting log10 "
    "nanomolar for three axes no installed predictor covers, under scaffold-balanced 80/10/10 splits. The repository "
    "holds two answers: historical three-split figures on an earlier pooled corpus give RMSE 0.592 log10, a 3.9-fold "
    "error, Spearman 0.777 over 639 test rows for Nav1.5, 0.631, 4.3-fold, 0.715 over 321 for BCRP and 0.535, "
    "3.4-fold, 0.587 over 132 for BSEP, while the catalogue entry states no verified error for the configured fit.",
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
    "ANARCII 2.0.8 IMGT position labelling, checked by deposited-Fab controls and not by an accuracy figure",
    "ANARCII 2.0.8 assigns each residue an IMGT unique-numbering position and names the chain type; its per-chain "
    "score is stored verbatim, with no scale, calibration or minimum, none published. Regions are fixed lookups: CDR1 "
    "at IMGT 27-38, CDR2 56-65, CDR3 105-117, frameworks 1-26, 39-55, 66-104 and 118-128, conserved cysteines 23 and "
    "104, after Lefranc et al., Dev Comp Immunol 27:55-77 (2003). Any other scheme is refused. No numbering accuracy "
    "is recorded; a control run gave 120 heavy and 107 light positions on a deposited Fab and declined ubiquitin.",
    "The tool assigns standard position labels to the building blocks in an antibody chain. This lets you "
    "line up corresponding loops even when the chains differ in length. It also proposes a chain type. The "
    "accompanying score has no established cutoff here. A curated reference numbering can help resolve a "
    "doubtful assignment.",
    "A change reported at the wrong position can look as though it belongs to a different loop. Consistent "
    "numbering lets people compare the same part of two antibodies when reviewing a result.",
)
_group(
    "antibody_chemistry", "reference_dependent",
    "Published antibody liability motif lists with the modification rates seen in 131 clinical-stage antibodies",
    "Motif counts over the IMGT-numbered domain: Asn deamidation dipeptides NG, NS, NN, NT, NH and Asp isomerisation "
    "dipeptides DG, DS, DD, DT, DH from Lu et al., mAbs 11(1):45-57 (2019); every Met and Trp as an oxidation site; "
    "each cysteine outside the IMGT 23/104 pair; and N-X-S or N-X-T sequons with X not Pro, from Xu et al., mAbs "
    "11(2):239-264 (2019). pass_cut is null: no published motif-count threshold. Lu et al. saw modification in 47 per "
    "cent of CDRH2 NG and 19 per cent of CDRH2 DG. No solvent exposure is computed and no accuracy is recorded.",
    "Each flag marks a short pattern of amino acids that can undergo a chemical change. The count tells you "
    "how many matching sites were found. A site buried inside the folded protein can behave differently "
    "from an exposed one. A zero count covers only the patterns this method checked.",
    "Two batches with the same starting sequence can acquire different chemical changes during handling or "
    "storage. The flagged positions give an analyst places to look when comparing those batches.",
)
_group(
    "bindingdb_fingerprint", "reference_dependent",
    "Morgan fingerprint neighbours in BindingDB reported with their own measured potency",
    "Retrieves up to five measured BindingDB compounds per panel axis by Morgan fingerprint, radius 2 over 2,048 bits, "
    "keeping those at or above the default Tanimoto similarity of 0.35 and reporting it to four decimals on a unitless "
    "0 to 1 scale. Each neighbour carries its own most potent determinate reading in nanomolar, not a median, and a "
    "neighbour sharing the query InChIKey is flagged rather than merged. No held-out error for carrying a neighbour's "
    "potency to the nominated compound exists, and the code forbids writing these values into a measured column.",
    "The likeness score compares patterns of atoms in two molecules on a scale from zero to one. The "
    "concentration beside it was measured for the named database compound. Check the exact-match flag and "
    "the original assay before assigning the value to your compound.",
    "A measured neighbour can serve as a comparison sample. Even a small structural difference can change "
    "activity, so placing both compounds in the same assay answers a question similarity alone leaves open.",
)
_group(
    "gtopdb", "source_evidence",
    "Curated GtoPdb secondary pharmacology of the release compounds nearest the nominated structure",
    "Reads the local GtoPdb off-target subset, which at release 2026.3.1 holds 9,365 curated interactions over 1,477 "
    "targets and 4,891 compounds spanning 95 channel and GPCR families in ten family classes. Up to five analogues at "
    "Morgan Tanimoto 0.4 or above contribute up to six hits per family class, each in nanomolar and ordered most "
    "potent first, with approved and withdrawn analogues named. Every concentration belongs to the named release "
    "compound, flagged when it shares the query InChIKey; no error for carrying one to the nominated compound is "
    "recorded.",
    "The lookup lists proteins that the database compound interacted with and gives the concentration "
    "reported for that interaction. Check which compound each row names. A similar structure can have a "
    "different effect. A market withdrawal by itself gives no reason for the withdrawal.",
    "The list can bring an unexpected target into view when planning a follow-up assay. Knowing which "
    "relative was measured and under what conditions helps distinguish a lead worth checking from a "
    "coincidence.",
)
_group(
    "foldseek_clustering", "reference_dependent",
    "Foldseek easy-cluster grouping of one run's chain-of-interest structures into structural clusters",
    "Foldseek easy-cluster groups this run's single-chain structures using a TM-score threshold of 0.5 and "
    "the configured alignment and coverage rules. Each design receives a cluster identifier. The record "
    "contains no pairwise distances, and cluster membership does not guarantee that every pair in the group "
    "meets the threshold. A local control grouped two copies of 1UBQ together and put chain A of 1TIM in "
    "its own cluster.",
    "A cluster label groups modelled chains that the program judged structurally similar in this batch. "
    "Different sequences can belong to the same cluster. The number of clusters depends on the structures "
    "and settings, and the label gives no measure of how well any one protein works.",
    "If most models share one shape, an experimental panel chosen by name alone may repeatedly sample that "
    "shape. Representatives from several groups can cover more of the structural variety the run actually "
    "produced.",
)
_group(
    "psea", "reference_dependent",
    "Helix, sheet and loop fractions from the C-alpha-only P-SEA rules in biotite 1.6.0",
    "biotite 1.6.0 annotate_sse labels each residue helix, sheet or coil from C-alpha atoms alone, on P-SEA windows "
    "from Labesse 1997: helix at C-alpha separations of 5.3 +/- 0.5 and 6.4 +/- 0.6 A and an angle of 89 +/- 12 "
    "degrees, strand at 6.7, 9.9 and 12.4 A and an angle of 124 +/- 14 degrees. The screen keeps the three fractions, "
    "over scored residues only, and the longest C-alpha run. No value cut exists; a span of five or fewer, where "
    "biotite returns all coil, prompts review. Biotite warns it can deviate from official P-SEA; no held-out error "
    "exists.",
    "The screen follows one backbone atom per amino acid and estimates the share of the readable chain in "
    "helices (spirals), sheets or loops. A high loop fraction can also come from missing coordinates or a "
    "very short trace. Check the longest continuous stretch alongside the fractions.",
    "These fractions help check whether the supplied model shows the shape features expected for the "
    "design. A short or incomplete trace can account for an apparent mismatch, even when the protein itself "
    "is well structured.",
)
_group(
    "deepsp", "local_benchmark",
    "DeepSP's thirty aggregation and charge descriptors, checked only against DeepSP's own published CSV",
    "Thirty columns in DeepSP's own order: three families, SAP_pos, SCM_neg and SCM_pos, over ten regions from CDRH1 "
    "to Fv, a sequence-only surrogate for the structure-derived spatial aggregation propensity and spatial charge map, "
    "MIT-licensed, by Lai et al. The torch port reproduces all 480 published values; the module records a worst "
    "relative error of 2.1e-05, while the test holding it asserts only below 1e-4. That is agreement with DeepSP, not "
    "a measurement: the labels are simulation-derived, so no published pass mark exists and no threshold applies.",
    "Each reported column pairs an antibody region with one estimated property. It describes a "
    "water-avoiding surface patch or the distribution of positive or negative charge. The model learned "
    "from simulations, so reproducing its published numbers checks the calculation only.",
    "Two antibodies with similar overall charge can distribute it differently around their surfaces. Those "
    "differences can help frame a comparison of how concentrated samples behave during handling.",
)
_METHODS["deepviscosity"] = Evidence(
    "published_benchmark",
    "102 networks read DeepSP's 30 descriptors and return the mean probability viscosity tops 20 cP at 150 mg/mL in 20 "
    "mM histidine/histidine-HCl, pH 6.0; at or above 0.5 is high. Kalejaye et al., mAbs 17(1) (2025) report 87.5 per "
    "cent accuracy on a 16-antibody test set and 89.5 per cent on a 38-antibody set called high viscosity throughout, "
    "against 80.7 per cent training and 88.2 per cent leave-one-group-out accuracy over 229 antibodies, 162 low, 67 "
    "high. No accuracy is computed here; the port matches upstream to 4.6e-07. No centipoise; pass_cut is null.",
    "The model scores whether an antibody solution would exceed the study's thickness threshold at the "
    "stated concentration and in the stated buffer. A higher score favours the high-viscosity class. The "
    "score cannot tell you the actual thickness. Changing the formulation calls for a new measurement.",
    "https://doi.org/10.1080/19420862.2025.2483944",
    basis="DeepViscosity 102-network ensemble accuracy on two independent antibody viscosity test sets",
    significance=(
        "A thicker solution can take more force to move through a needle. Measuring viscosity at the "
        "intended concentration helps assess a delivery device under the conditions in which it would be "
        "used."
    ),
)
_group(
    "boltz_affinity", "not_verified",
    "Stored Boltz-2 affinity-head output read back on its own log10 micromolar scale",
    "parse_affinity reads affinity_<stem>.json beside a Boltz-2 prediction, returning affinity_log10_ic50_um, a "
    "predicted log10 of IC50 in micromolar, so 6 minus it is dimensionless pIC50, plus affinity_binder_probability "
    "from affinity_probability_binary, refused outside 0 to 1 or absent; no file returns nothing. The refold oracle "
    "keeps this head out of its structural confidences. The reader reproduced the Boltz 2.2.1 writer's 1.06079 and "
    "0.26298 for the study's first human tankyrase-2 compound. No checkpoint benchmark, no cutoff.",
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
    "NVIDIA Proteina GearNet alpha-carbon checkpoint predicting CATH class, architecture and topology labels",
    "Predicts CATH class, architecture and topology from alpha-carbon coordinates with three independent heads, "
    "loading gearnet_ca.pth and cath_label_mapping.pt from NVIDIA's proteina_additional_files 1.0; the declared corpus "
    "is 214,564 CATH-labelled PDB structures before splitting. A head whose label map misses its output count is "
    "withheld: the released 1.0 topology map holds 1,472 labels for 1,336 outputs. No held-out accuracy for this "
    "checkpoint exists here; a control gave class 3 for both 1UBQ and 1TIM, architecture 3.10 for 1UBQ and 3.20 for "
    "1TIM.",
    "The model assigns labels for the overall shape and arrangement of a protein backbone. With the "
    "released files the most detailed label is withheld because the label list and model output have "
    "different sizes. When comparing this call with the reference search, remember that both rest on the "
    "same labelling scheme.",
    "A broad shape label helps choose structures for comparison. Two proteins in the same class can have "
    "different functions, so a class match alone gives limited support for assuming that they act alike.",
)
