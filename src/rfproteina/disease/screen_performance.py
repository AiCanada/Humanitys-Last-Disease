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
        "A score near 1 means this locally fitted model expects the bacterial mutation test to come back positive; "
        "near 0 it expects negative. It is barely better than calling everything positive, 85 per cent right against "
        "84 per cent, and it mislabelled 82 of 117 true negatives. So a flag is weak news and a clear is the "
        "informative answer. This is a different predictor from the saved author export, and the two scores are not "
        "comparable. The bacterial test settles it.",
        basis="Local Morgan-fingerprint refit on the ToxScan Ames labels, with a held-out receipt bound to its weights",
        significance=(
            "A mutagen found late ends a series and can harm people already dosed. This score only picks the queue for "
            "the bacterial test, and because it flags almost everything, a clear buys more than a flag does."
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
        "This is a count of history, not a prediction. A high score means molecules sharing this ring skeleton turned "
        "up active across many unrelated past screens, which more often means they disturb the test than that they "
        "work. A low score, a reported zero included, means no such record. It says nothing about this exact molecule, "
        "no pass mark is set, and the number sits on its own scale: it cannot be read against an alert count or a "
        "measured concentration.",
        "https://chiltepin.health.unm.edu/badapple2/about.html",
        basis="Publisher's historical per-scaffold PubChem pScore and assay counters, matched on an exact HierS key",
        significance=(
            "A frequent-hitter skeleton gives hits that vanish on confirmation. Months of follow-up chemistry can go "
            "into a compound that was never touching the intended target at all."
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
        "The score rises with how much of the measured breakage pattern a structure can account for, and the "
        "explained-peak count says how many measured peaks it matched. A high score with many explained peaks means "
        "that structure fits the data; a low score means it does not. It cannot prove identity, because isomers, "
        "molecules built from the same atoms arranged differently, often explain the same peaks just as well. A pure "
        "reference sample on the same instrument settles it.",
        "https://doi.org/10.1186/s13321-016-0115-9",
        basis=(
            "MetFrag 2.6.11 fragment scoring of one supplied spectrum, benchmarked as release 2.2 on reference spectra"
        ),
        significance=(
            "Name the wrong structure from a spectrum and the whole follow-up chases a molecule that was never in the "
            "sample, while the real one goes unwatched."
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
        "Each number is how much of the solid dissolves in one named solvent at one temperature, on a scale where "
        "every whole step is tenfold. Higher means more dissolves. On the two published tests, between a fifth and a "
        "quarter of compounds missed the measured value by more than tenfold. The number is for that solvent only, "
        "never for water, and the solid form you actually weigh out can change it. Weighing out a saturated sample "
        "settles it.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC12365040/",
        basis="fastsolv organic-solvent ensemble: held-out-solute errors published for the single model beneath it",
        significance=(
            "Pick the wrong solvent and the material never goes into solution for the reaction, the assay or the dose, "
            "and the batch is lost to a precipitate rather than to chemistry."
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
        "The main number is the energy of moving one molecule out of gas and into water, which is what gas-to-water "
        "hydration means. A large negative value means water takes the molecule up readily; a value near zero means "
        "water offers it little. The three strength numbers sit on a different, unitless scale, so read them on their "
        "own and never average them into the energy. None of it predicts whether a solid dissolves. A measured "
        "hydration energy settles it.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10011384/",
        basis="Jazzy 0.1.4 hydrogen-bond hydration model, tested on the external Guthrie hydration energies",
        significance=(
            "A compound water will not take up tends to crash out of a watery formulation or stick to the glass, so "
            "the dose reaching the experiment is smaller than the one that was weighed out."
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
        "This offers several plausible shapes for one molecule and ranks them by how much energy each costs in empty "
        "space. A shape near zero is one the method thinks the molecule takes easily; a larger number means a strained "
        "shape it would rather avoid. It cannot say which shape wins in water or inside a protein pocket, and the "
        "energies compare only shapes of this one molecule from this one run. An experimental structure of the "
        "molecule settles it.",
        "https://crest-lab.github.io/crest-docs/page/documentation/keywords.html",
        basis="Pinned CREST 3.0.2 gas-phase GFN2-xTB quick conformer search with no measured recovery rate",
        significance=(
            "Docking and free-energy work start from a chosen shape. Start from one the molecule rarely takes and "
            "every careful number that follows is precise about the wrong thing."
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
        "Two scores for one pair of molecules that somebody has already stacked on top of each other, which is what "
        "prealigned means. The shape score runs from 0 to 1, higher meaning the two fill space the same way. The "
        "electrostatic score runs from -1 to 1: near 1 the two carry the same pattern of positive and negative "
        "patches, near -1 the pattern is reversed. These are different scales, so read each on its own. Neither is a "
        "chance of binding. A binding assay settles that.",
        "https://doi.org/10.1021/acs.jcim.1c01535",
        basis="ESP-Sim 0.0.1 shape and Gasteiger-charge electrostatic overlap for one prealigned ligand pair",
        significance=(
            "Swapping in a molecule that looks alike but carries the opposite charge pattern is how a promising "
            "replacement loses its affinity, or starts gripping a protein nobody aimed at."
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
        "Each number is one site's acidity: the pH at which half the copies of that site still hold their proton. Well "
        "below that pH the site keeps its proton; well above it, the site gives the proton up. Whether that leaves the "
        "site negative or merely neutral depends on which group it is, and this number does not say. It is a "
        "protein-group estimate, so the error from a small-molecule pKa screen does not carry over to it. Titrating "
        "that group settles it.",
        "https://pubmed.ncbi.nlm.nih.gov/26596171/",
        basis="PROPKA 3.5.1 empirical group pKa on supplied coordinates, benchmarked on measured protein residue pKa",
        significance=(
            "Get a site's charge wrong and the design pairs with the wrong partner, or the assay runs at a pH where "
            "the contact you were counting on is simply not there."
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
        "This points at the dents on a protein surface where a small molecule could sit, and ranks them. On known "
        "structures it put a real site among its top picks about seven times in ten. Each pocket carries a score and a "
        "separate confidence between 0 and 1; neither is a concentration and neither says how tightly anything will "
        "bind. For a computed structure there is no such recovery figure at all. A soaked crystal shows where a "
        "molecule really binds.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10353840/",
        basis="P2Rank 2.5.1 pocket ranking on one nominated receptor, benchmarked on ligand-bound structures",
        significance=(
            "Designing into the wrong dent wastes a round of chemistry: the molecules bind somewhere that does "
            "nothing, and flat results get read as a failed idea rather than a wrong site."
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
        "This looks up what is already known about the protein a binder aims at: whether it sits in the membrane, how "
        "many times it crosses it, or whether it floats free, and whether anyone has solved its shape or described its "
        "family. A set flag means such evidence exists and is worth reading. An unset flag means this release has a "
        "gap there, not that the protein lacks the feature. It says nothing about whether any candidate binds. Only a "
        "binding experiment does.",
        "https://openantigens.org/portal_metadata.json",
        basis="Pinned 2026-11-01 OpenAntigens human index coverage, held to pinned file sizes and SHA-256 digests",
        significance=(
            "Present a target the wrong way and the assay measures nothing. A protein that normally threads through a "
            "membrane will not behave as a free-floating piece, and a good binder tested against that setup looks "
            "dead."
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
        "This screen answers with a list, not a number: these are the charge forms the rules treat as possible in the "
        "pH range you declared. A long list means several forms are plausible and the experiment should allow for all "
        "of them. The list carries no population fractions, so nothing here says which form is most common, and it is "
        "not on a pKa scale, so it cannot be read against a predicted pKa. Measured ionization data settles it.",
        "https://doi.org/10.1186/s13321-019-0336-9",
        basis="Dimorphite-DL 2.1.0 SMARTS protonation rules, scored as v1.0 on its own development compounds",
        significance=(
            "Dose or assay the wrong charge form and solubility, membrane crossing and binding can all be wrong at "
            "once, so the compound fails for a reason that has nothing to do with its design."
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
        "The number is the acidity of one site on the molecule: the pH at which half the copies of that site still "
        "hold their proton. Near the assay pH, a shift of half a unit can flip which form dominates, changing charge "
        "and solubility. It cannot tell you how much of each form is present at once, and it is a small-molecule site "
        "value, not a protein-group value, so its error and a protein pKa screen's error are not interchangeable. A "
        "measured pKa settles it.",
        "https://doi.org/10.1021/acs.jctc.4c00328",
        basis=(
            "QupKake GFN2-xTB micro-pKa models at pinned revision f7a294e, read against the authors' external pKa sets"
        ),
        significance=(
            "Charge decides what a molecule dissolves in and what it sticks to. A compound that is neutral in the vial "
            "but charged at the assay pH can lose its binding and look like a failed design."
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
        "This is a list of molecules the body might turn the parent into, ordered by how often the steps behind each "
        "one have been reported in people. A high rank means a well-trodden route, not a measured product. A low rank, "
        "or absence, rules nothing out: the original test missed about a third of the products that were really seen. "
        "The rank is not a probability. Mass spectrometry on real samples is what confirms any of them.",
        "https://doi.org/10.1002/cmdc.200700312",
        basis="SyGMa 1.1.0 rule enumeration: the authors' independent recovery test of the published rule weights",
        significance=(
            "The body often changes a drug before it acts, and the change can be the harmful part. Knowing what to "
            "look for decides which peaks a laboratory hunts for instead of discarding as noise."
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
        "This estimates how tightly two proteins hold each other from the way their surfaces touch. A more negative "
        "energy, or a smaller predicted concentration, means tighter. On the one antibody case checked here it was "
        "wrong by more than a hundredfold in the loose direction, so treat it as a rough sort rather than a "
        "measurement. It cannot separate two close candidates. A laboratory binding measurement on the actual pair "
        "settles it.",
        "https://wenmr.science.uu.nl/prodigy/method",
        basis="PRODIGY contact and non-interacting-surface fit, beside this repository's own antibody-fragment control",
        significance=(
            "An estimate this far out can make a genuinely tight binder look ordinary and get it dropped, or flatter a "
            "weak one into taking the slot a real lead needed in the next round of work."
        ),
    ),
    "toxscan": Evidence(
        "published_benchmark",
        "Reads a saved author CSV export: 26 yes/no classification labels and 5 numeric displays on the exporter's own "
        "scale. Performance is the authors' mean test-set AUROC (Table S1) and fraction correct (Table S2), with "
        "standard deviations over ten random-seed runs: Ames 0.879 (SD 0.016) and 87.6% (SD 1.2%); carcinogenicity "
        "0.775 and 72.0%; hERG at the 10 micromolar IC50 cutoff 0.671 and 65.5%, and at 30 micromolar 0.670 AUROC yet "
        "78.3% accuracy. No cut is applied to any label, and no local re-test exists.",
        "Each label is the study model's yes-or-no guess for one lab test. The score beside it says how well that "
        "model put known positives above known negatives in its own test data: 1.0 is perfect, 0.5 a coin flip. "
        "Sorting was good for the bacterial mutation test, far weaker for heart-channel blocking, where the two "
        "measures disagree on which cutoff did better. A label gives no concentration, and the local fingerprint score "
        "is a separate predictor. Running the assay settles it.",
        "https://doi.org/10.1021/acs.est.5c04614.s001",
        basis=(
            "Per-endpoint AUROC and fraction correct from the ToxScan authors' own test partitions, keyed to export "
            "columns"
        ),
        significance=(
            "A compound that mutates DNA or blocks the heart's potassium channel is usually caught late, after a year "
            "of chemistry. These labels decide which assay runs first, so a mis-ranked one hides the liability that "
            "later kills the series."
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
        "Each answer is a yes or a no for one liver enzyme: does that enzyme act on this molecule. It does not say how "
        "fast, or how much of the breakdown runs that way. One mode refuses to answer when its voters disagree, and a "
        "refusal is a real result, not a no. Agreement with the real thing varied widely by enzyme, and that agreement "
        "score is not a probability; no cut is set on it. A measurement with the single enzyme settles it.",
        "https://doi.org/10.3390/molecules26154678",
        basis="CYPstrate per-isoform substrate classifiers: the authors' own holdout from their 1,831-compound set",
        significance=(
            "If one enzyme does most of the breakdown, anything that blocks it, another drug or even grapefruit, can "
            "push the dose up unexpectedly. Knowing which enzyme tells you which clash to test."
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
        "A score near 1 means the model expects the molecule to block the heart's main potassium channel; near 0 it "
        "expects no block. Five known blockers out of thirty were missed in that 44-compound panel, so a low score "
        "does not clear a compound. This is a probability, not a concentration: it cannot be read against the "
        "nanomolar readings in the supplied panel, and the code refuses to write it into a concentration column. A "
        "patch-clamp recording settles it.",
        "https://doi.org/10.1093/bib/bbac211",
        basis=(
            "One published external hERG panel for the pinned BayeshERG checkpoint, read as a 30-draw Monte Carlo mean"
        ),
        significance=(
            "Blocking that channel stretches the heart's electrical cycle and has pulled approved drugs off the "
            "market. A wrong ranking either spends scarce patch-clamp slots on safe molecules or advances the one that "
            "is not safe."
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
        "Polyreactivity means an antibody that sticks to many unrelated proteins instead of only its target. This "
        "gives the chance that one paired antibody would pass one laboratory's stickiness filter. Higher means "
        "cleaner; lower means stickier and worth testing first. It ranks candidates for that single filter and is not "
        "a measured result. Its 0 to 1 range is not the viscosity model's 0 to 1 range, so the two cannot be compared. "
        "Running the assay settles it.",
        "https://github.com/proteininnovation/delphi/blob/f3ce7ff9f87c673dd7ad4677d142edf9166d5e81/"
        "config/model_registry.yaml#L209-L223",
        basis="Provider-reported cross-validated discrimination of the pinned DELPHI v4 paired one-hot PSR checkpoint",
        significance=(
            "A sticky antibody binds proteins it was never aimed at, so a strong result in a binding test can come "
            "from the stickiness rather than the target. Ranking the stickiest first keeps scarce assay slots for "
            "leads worth measuring."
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
        "These are two bare model outputs with no units, so only their order across your own compounds means anything. "
        "A higher permeability score ranks the molecule as crossing a sheet of gut cells more easily; a higher efflux "
        "score ranks it as more pushed back out. Neither proves a pump is involved. On the published external test, "
        "permeability rankings tracked measurement modestly and efflux rankings weakly. A bidirectional cell assay "
        "settles either one.",
        "https://doi.org/10.1021/acsomega.5c04861.s001",
        basis=(
            "AstraZeneca Caco-2 GNN-MTL: external macrocycle test of an earlier model, not of the retrained checkpoint"
        ),
        significance=(
            "An oral drug that cannot cross the gut lining, or that gets pushed straight back out, never reaches the "
            "blood at a useful dose, however well it works in a test tube."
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
        "This is the typical distance between the atoms of a docked molecule and the same atoms in the experimentally "
        "observed pose, in angstroms. Small means the prediction reproduced the real pose; large means it did not. "
        "Identical parts of a molecule may swap places without penalty. Nothing is superimposed first, so a wrong "
        "position in the pocket counts. It depends wholly on the reference. Being a distance, it does not compare with "
        "the geometry fractions.",
        "https://doi.org/10.1186/s13321-020-00455-2",
        basis="Symmetry-corrected heavy-atom pose RMSD checked against an independent RMSD implementation",
        significance=(
            "Docking guides which compounds get made. If poses do not reproduce known ones, the chemistry it suggests "
            "is guesswork, and effort goes to molecules chosen for a contact that is not there."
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
        "This is a score between 0 and 1 for how readily the chain should stay dissolved, judged from letters alone, "
        "with three more numbers beside it. Higher means more likely to stay in solution, lower more likely to come "
        "out as a pellet. It was fitted on bacterial cell-free expression, so it says nothing about your host, buffer "
        "or formulation. Measuring how much stays dissolved in your conditions settles it. Its 0-to-1 scale is not "
        "comparable with the AGGRESCAN or DeepSP numbers.",
        "https://doi.org/10.1093/bioinformatics/btx345",
        basis="Protein-Sol's own native report, read back after its fit to Niwa cell-free solubility data",
        significance=(
            "A protein that will not dissolve cannot be made at a useful strength, so a candidate that behaves well on "
            "the bench can turn out impossible to fill into a vial at the dose a patient would need."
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
        "The number says how much darker the stained region is than its control, on an arbitrary brightness scale from "
        "0 to 1. A positive value means more brown staining in the candidate field; a negative value means the control "
        "stained more, and the screen keeps those. There is no pass mark, and its size carries no agreed meaning. It "
        "cannot show the antibody bound the intended protein. Repeat fields and matched controls show how much is "
        "noise; specificity needs separate evidence.",
        "https://cellprofiler-manual.s3.amazonaws.com/CPmanual/UnmixColors.html",
        basis=(
            "Masked-region DAB stain intensity from CellProfiler 4.2.8 unmixing, against a matched reagent control "
            "field"
        ),
        significance=(
            "Staining that looks specific but is not sends a binder into animal work against the wrong protein. A real "
            "signal lost to a mismatched control throws away the only human-tissue evidence there was."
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
        "These three numbers are the blood level a steady daily dose would settle at, for a low, a middle and a high "
        "adult. A high value means the body holds on to the compound, so the same dose reaches more of it; a low value "
        "means it is cleared away. The spread is person-to-person variation, not model error, and the values are "
        "simulated, not measured. The one historical check accounted for about a third of the differences between "
        "compounds. Measured blood levels settle it.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC4560038/",
        basis="EPA httk 2.7.4 adult-population oral simulation on measured human clearance and plasma binding inputs",
        significance=(
            "Exposure is what turns a dose into an effect. Get it wrong and a safe-looking margin disappears, because "
            "the same milligram reaches far more of the body in some adults than in others."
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
        "This is a fixed rehearsal on one known drug, not a result about any candidate: the screen refuses to be "
        "pointed at one. Recovery came out about 2 to 3 percentage points below the measured study means. That study "
        "is one the model was built on, so close agreement is expected and shows only that the installed model and "
        "solver still run as recorded. Nothing here transfers to another compound. The matched clinical study settles "
        "that.",
        "https://doi.org/10.20944/preprints202601.2095.v1",
        basis="Fixed 188 mg oral canagliflozin control on the pinned 0.8.0 SBML model against its own recovery study",
        significance=(
            "This control is the only thing that catches a broken install or a changed solver. If it drifts unnoticed, "
            "the organ concentrations read off this same model go into comparisons that then point the wrong way."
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
        "These are simulated blood and tissue concentrations over time for the compound, dose and schedule that were "
        "configured. A high peak with a large area means plenty of drug reaching the body; low values mean little. The "
        "simulator only reports values at the times it was asked to print, so a coarse grid can step straight over the "
        "true peak and make a modest maximum look real. Measured concentrations at the same dose, route and sampling "
        "site settle it.",
        "https://docs.open-systems-pharmacology.org/working-with-pk-sim/pk-sim-documentation/pk-sim-simulations",
        basis="One configured individual human PK-Sim 12.3.173 simulation read off its own exported time grid",
        significance=(
            "Exposure decides whether a dose does anything at all or overshoots into harm. Trust a simulated peak that "
            "the time grid stepped over and a safety margin gets reported where there is none."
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
        "A number from 1 to 5 estimating how hard a molecule looks to make, with 5 looking hardest. It was learned "
        "from the pattern that what comes out of a reaction is usually more complex than what went in, so it ranks "
        "molecules against each other and nothing more. It knows no route, no price and no step that might fail. Other "
        "ease-of-synthesis scores use their own scales, so a cut from one of those must never be read against this "
        "number. A chemist costing a real route settles it.",
        "https://doi.org/10.1021/acs.jcim.7b00622.s001",
        basis="SCScore full-Reaxys 1024-bit Boolean network, ordered on held-out Reaxys product and reactant pairs",
        significance=(
            "Picking the harder molecule by accident buys months of chemistry and a price per gram that can stop the "
            "programme before any biology is tested."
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
        "Real proteins place their backbone and side-chain angles in a few preferred arrangements, and real structures "
        "rarely have atoms touching too hard. These three numbers say how often this model departs from what good "
        "experimental structures do. Read each on its own denominator; they are not one score, and they are not "
        "comparable with the separate 1.5 A clash fraction. Only an experimental structure can confirm the model.",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5734394/",
        basis="Three CCTBX 2025.11 whole-model readouts: two MolProbity torsion references and a Probe2 clashscore",
        significance=(
            "Odd angles and hard contacts are the fingerprints of a model that was never physically settled. Picking "
            "one to make and test costs months of bench time, because the protein that comes back will not match the "
            "picture."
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
        "A VHH is a single small antibody domain. This measures how long its binding loops are, how tightly the "
        "longest one packs, and how much greasy, positive or negative surface sits near those loops, then marks each "
        "against the range seen in domains that reached the clinic. An unusual mark is a place to look, not a failure. "
        "The loop lengths are stable. The surface patch numbers shift when the structure is modelled again. A "
        "developability assay settles it.",
        "https://doi.org/10.1038/s42003-026-09594-y",
        basis="TNP 0.1.0 descriptor flag ranges calibrated on 36 clinical-stage VHH domains",
        significance=(
            "Greasy or strongly charged patches beside the binding loops are where domains clump together in the vial, "
            "and a clumped batch cannot be filled. Catching it early redirects the engineering while changes are still "
            "cheap."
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
        "This grades one pose you hand it; it never searches for a better one. A strongly negative number means the "
        "scoring rules like how those atoms sit together, and a positive number usually means atoms are jammed into "
        "each other, as the shifted control shows. It cannot give a measured strength of binding, and small gaps "
        "between compounds are not dependable. Its kcal/mol is a fitted docking score, not a calculated free energy, "
        "so do not read one against the other.",
        "https://doi.org/10.1002/jcc.21334",
        basis="AutoDock Vina 1.2.7 score-only rescoring of a pose checked atom by atom against its structure",
        significance=(
            "Ranking candidates on this alone drops molecules that would have worked and advances ones that only "
            "looked good on paper, and the mistake surfaces only after the binding assay has been paid for."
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
        "A hit means the molecule carries a fragment known for misbehaving in test tubes, not that it will. The "
        "windows are rules of thumb for a pill: size and oil-loving limits from a 1997 paper, drug-likeness and "
        "ease-of-synthesis limits with no published pass mark. The oil-loving number comes from a different calculator "
        "than the limit of 5 was set on, and the two hydrogen-counting bars are blind to sulfur. A count of hits is "
        "not a scaffold score. Only the assay settles it.",
        "https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures",
        basis="RDKit FilterCatalog substructure hits plus Lipinski-style descriptor windows on the parsed SMILES",
        significance=(
            "An interfering compound reads as a winner in the first assay and in nothing after, costing a team months. "
            "A molecule far outside these windows tends to drop out of solution in the vial or never get absorbed once "
            "it is dosed."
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
        "Red blood cells can burst when a peptide damages their outer skin, and this reports the share that burst in a "
        "test somebody has already run. A high percentage means heavy damage at that dose over that soaking time. A "
        "low one means little damage at those exact conditions. It is a reading, not a prediction, so it says nothing "
        "about another dose, another buffer or another species. Repeating the test on the intended formulation settles "
        "it.",
        basis=(
            "User-supplied red-cell hemolysis readings admitted only where the source reported accepted assay controls"
        ),
        significance=(
            "A peptide that bursts red cells at the dose it needs to work spills haemoglobin into the blood, which "
            "strains the kidneys. Reading the test that already exists avoids dosing an animal to learn it."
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
        "This screen measures nothing itself. It shows numbers somebody else produced, each tagged with the tool and "
        "the study it came from. Whether a value is good or bad depends entirely on that tool's own scale, so two rows "
        "from different tools cannot be ranked against each other or averaged into one figure. Nothing here sets a "
        "pass line. Read the original method's own definition, then measure solubility in the formulation you actually "
        "intend to use.",
        basis="Run-supplied solubility or aggregation rows kept with each producer's own method, study and scale",
        significance=(
            "Reading one tool's number against another tool's limit is how a workable drug gets dropped, or a hopeless "
            "one carried into costly formulation work, for a reason nobody ever measured."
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
        "These are concentrations somebody measured, in nanomolar, copied through with their units and bound signs. A "
        "low number means the compound acts on that protein at a low dose, which you do not want. The 10 micromolar "
        "line that turns a number into a flag is this project's own working convention with no paper behind it, so a "
        "flag is a prompt to repeat the assay. A bound that straddles the line decides nothing. A model probability is "
        "not a concentration and never belongs here.",
        basis="Operator-supplied nanomolar panel readings and inequality bounds for ten named off-target proteins",
        significance=(
            "Hitting the heart channel, a liver enzyme or the bile pump is what turns a working molecule into a "
            "withdrawn drug. Reading one of these numbers against the wrong scale either kills a good compound or lets "
            "a dangerous one through."
        ),
    ),
}

_ADMET_RELEASE = "https://github.com/swansonk14/admet_ai/blob/v_2.0.1/admet_ai/resources/data/admet.csv"
# Each ADMET-AI head names the task it was scored on, because one release's holdout number
# belongs to that task alone and says nothing about the other heads in the same package.
for _key, (_basis, _summary, _interpretation, _significance) in {
    "ligand_solubility": (
        "ADMET-AI aqueous solubility head: a provider regression figure for the AqSolDB water task, no local retest",
        "One signed value per canonical graph on the base-10 logarithm of molar solubility in water; the provider row "
        "must read log(mol/L) while this screen reports log10(mol/L), and any finite number is accepted with no "
        "bounds. Five SHA-256 checked regression members run on CPU. The release metadata gives R-squared 0.817 and "
        "mean absolute error 0.692 log units for a task it lists at 9,980 compounds, against 9,982 from nine sources "
        "in the original AqSolDB paper. No solubility measured here has been compared with it, and no cutoff is "
        "applied.",
        "The value is a logarithm, so each whole step is a tenfold change in how much dissolves. Less negative means "
        "more dissolves in plain water. The typical miss, 0.692, is close to fivefold, so two compounds within that "
        "are not really separated. It says nothing about your buffer, your salt or the solid you weigh out. fastsolv "
        "answers in the same units for named organic solvents, so the two numbers are not interchangeable. A "
        "saturation measurement settles it.",
        "A compound that will not dissolve cannot be dosed or even tested properly. It drops out of solution in the "
        "vial, and every potency number measured on it is then wrong.",
    ),
    "ligand_ames": (
        "ADMET-AI Ames head: the provider's own bacterial mutagenicity holdout figures, with no local retest",
        "The screen reports one ADMET-AI v2.0.1 probability per canonical molecular graph for the TDC AMES bacterial "
        "reverse-mutation label, accepted only inside 0 to 1, from a five-member Chemprop classification ensemble "
        "whose weights are SHA-256 checked against the installed wheel and run on CPU. The release metadata gives ROC "
        "AUC 0.882 and average precision 0.896 for a task it lists at 7,255 compounds, with no split, replicate or "
        "spread field. No Ames measurement made here has been compared with it, and the code applies no pass cutoff.",
        "The number runs from 0 to 1. Near 1 the molecule looks like compounds that turned a bacterial mutation test "
        "positive; near 0 like those that stayed negative. It is a resemblance score, not a result, and it carries no "
        "dose and no cancer risk. Only the bacterial test run on your own compound settles it. It shares the 0-to-1 "
        "form of the liver-injury score but answers a different test, so the two are not interchangeable.",
        "A compound that damages DNA cannot be given to people, so it fails late and can take a whole chemical series "
        "with it. Screening first decides which molecules are worth making and sending to the real test.",
    ),
    "ligand_microsomal_clearance": (
        "ADMET-AI microsomal clearance head: a provider regression figure for the AstraZeneca human microsomal task",
        "One ADMET-AI v2.0.1 regression value per canonical graph, in microlitres per minute per milligram of "
        "microsomal protein, accepted only as a finite number at or above zero, from the five-member CPU ensemble "
        "whose human endpoint row and bounds are rechecked before use. The release metadata gives R-squared 0.277 and "
        "mean absolute error 26.74 uL/min/mg for a task it lists at 1,102 compounds, source assay CHEMBL3301370. "
        "Nothing here has been measured against a microsomal incubation; the code sets no cutoff and claims no "
        "half-life.",
        "This is a rate: how fast liver enzymes in a test tube use up the compound. A high number means it disappears "
        "quickly, so a dose may be gone before it works; a low number means it lingers. The model is weak here, "
        "accounting for under a third of the differences between compounds, and it is typically out by about 27 units. "
        "It gives no half-life in the body. A liver-microsome stability run settles it.",
        "A compound the liver clears too fast needs an impossible dose or constant dosing, and one cleared too slowly "
        "builds up. Either can end a programme that works perfectly in a dish.",
    ),
    "ligand_dili": (
        "ADMET-AI liver-injury head: provider holdout figures for a 475-drug historical label task, no local retest",
        "Each canonical graph gets one ADMET-AI v2.0.1 probability for the binary TDC DILI label, and a value is "
        "accepted only after the loader confirms the release row is the human head bounded 0 to 1. The release "
        "metadata gives ROC AUC 0.881 and average precision 0.878 for a task it lists at 475 drugs, drawn from the Xu "
        "et al. historical set and declared not to be FDA DILIrank 2.0; training split membership is unverified. No "
        "liver measurement here has been compared with the score, and no pass cutoff is applied.",
        "The score runs from 0 to 1 and says only how much the molecule resembles drugs labelled as having injured a "
        "liver. A high score is a reason to look harder, not a diagnosis; a low score is not a clearance. Only 475 "
        "drugs sit behind that label set, so the score is coarse. It shares the 0-to-1 form of the Ames score but "
        "answers a different question. Liver enzyme readings in a real study, or a test on liver cells, settle it.",
        "Liver injury tends to surface late, after people have been dosed, and it ends programmes rather than just "
        "adding monitoring. Flagging it early changes which candidate goes forward.",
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
    "Octant release CYP3A4 measurements for one exact compound match, converted to nanomolar",
    "Reads the converted CYP3A4 subset built from the OpenADMET Octant inhibition release under CC BY 4.0, whose "
    "potency column is a negative log10 molar pIC50 turned into nanomolar before storage; the unconverted table is "
    "refused at lookup, so a 6 cannot be read as 6 nanomolar when it means 1,000. A full InChIKey match returns the "
    "median of that compound's nanomolar IC50 readings and their count, no spread; conversion kept 1,084 release rows. "
    "The 10,000 nanomolar cut stored beside the reading is this program's convention. The release measures CYP3A4 "
    "only.",
    "This is a measured result for the identical molecule against CYP3A4, a liver enzyme that breaks down medicines. A "
    "small concentration means a little of the molecule was enough to block it; a large one means it mostly does not. "
    "Several readings are reduced to their middle value, so the number hides how much they varied. It does not say "
    "whether the enzyme breaks this molecule down, or how fast the body clears it, and it says nothing about the other "
    "nine safety proteins.",
    "If the compound blocks this enzyme, another medicine taken at the same time is broken down more slowly and can "
    "build up to a harmful level. That is what limits which drugs can be taken together.",
)
_group(
    "chembl_panel", "source_evidence",
    "Recorded ChEMBL activity rows for the nominated compound, kept apart by assay and endpoint",
    "Reads measured ChEMBL activity for the nominated compound, matched by InChIKey against ten named targets, "
    "CHEMBL240 for the hERG channel through CHEMBL6020 for the bile salt export pump, over the public EBI interface "
    "with no release pinned. IC50, Ki and Kd rows count only where the unit is nanomolar and the relation is exactly "
    "equals; each endpoint and assay identifier keeps its own median, bounded readings are counted apart, and several "
    "groups leave no single value. The 10,000 nanomolar cut stored beside each axis is this program's convention.",
    "These are published laboratory results for your compound, carried with the assay they came from. A small "
    "concentration means a little of the compound was enough to act on that protein, which is the unwanted direction "
    "for a safety protein; a large one means it takes much more. The same pair can measure differently from one assay "
    "to the next, so each assay keeps its own number instead of being pooled. A reading given only as above or below a "
    "value is not a number.",
    "Blocking a liver enzyme or a heart channel is what forces a drug to be given alone, at a lower dose, or not at "
    "all. Found early it changes the molecule; found late it restricts who can take it.",
)
_group(
    "bindingdb_exact", "source_evidence",
    "BindingDB panel rows whose recomputed full InChIKey equals the nominated compound's",
    "Reads the local BindingDB panel subset, matching on a full InChIKey recomputed from the SMILES by RDKit because "
    "BindingDB's own ligand key agreed with RDKit on only 64.60 per cent of 4,000 sampled rows. Only rows whose "
    "relation is exactly equals count; each endpoint, curation marking and study source keeps its own median in "
    "nanomolar, so several groups leave no single value. Multichain preparations are not filtered by default. The "
    "10,000 nanomolar axis cut is this program's convention, not a published rule. No held-out error applies to a "
    "table read.",
    "This is a laboratory measurement somebody published for this exact molecule, not an estimate, and it is a "
    "concentration. A small number means a small amount of the compound was enough to act on that safety protein, so "
    "it hits it hard. A large number means it takes a lot, so the compound mostly leaves that protein alone. It says "
    "nothing about a protein nobody measured, and nothing about what happens in a living body. Repeating the assay on "
    "your own material confirms it.",
    "A published hit on one of these ten safety proteins is a liability someone has already paid to measure. Missing "
    "it means funding animal work on a compound the literature had already ruled out.",
)
_group(
    "hpa", "source_evidence",
    "Human Protein Atlas blood-concentration reading for the target accession, in picograms per litre",
    "Reads the target's blood concentration in pg/L from the Human Protein Atlas search API, requesting columns "
    "g,gs,up,blconcms,blconcia and matching the accession exactly, since the search is fuzzy. The immunoassay column "
    "is preferred as the calibrated one and the record names which answered. Published strata exist (Anderson and "
    "Anderson, Mol Cell Proteomics 1:845-867, 2002) but no concentration is published as a cut, so it stays untested "
    "until a caller names one. No held-out error exists; a control read albumin at 42,500,000,000,000 pg/L (42.5 g/L).",
    "A high concentration means a lot of the target is already in the blood, so much of a dose is mopped up before it "
    "reaches the diseased tissue. A low concentration means little is circulating. This is one reference figure, not "
    "the patient's: it says nothing about spread between donors or assays, nor about target in tissue. The two assay "
    "types reported are not interchangeable, and this is a concentration, not the partner count. A measurement in the "
    "intended samples settles it.",
    "An abundant circulating target sets the dose instead of the disease setting it. Get that wrong and the drug is "
    "given far too low to work, or far too high to be safe in a patient.",
)
_group(
    "plasma_fold", "source_evidence",
    "Supplied plasma fold-change rows carrying a named study, reduced to one linear magnitude",
    "Read from a supplied plasma_fold table, not predicted: no public per-target API reports it, UKB-PPP giving "
    "associations, not fold changes. A fold or fold_change cell is linear; log2_fold_change becomes 2 to its absolute "
    "value; a linear ratio folds about 1 as the larger of the value and its reciprocal, so a fivefold fall, 0.2, and "
    "rise, 5, both measure 5. The largest sourced magnitude for the target is a hit at or above --plasma-fold-max; "
    "with no flag it records threshold_not_set, and with no source, study, reference or doi cell, source_not_named.",
    "This says how far the target protein's level in blood differs between sick people and healthy ones. A magnitude "
    "of 1 means the two groups hold the same amount. A large magnitude means the amount swings a lot. The direction is "
    "dropped on purpose, so a steep fall and a steep rise look identical here. It is only as good as the study the "
    "supplied table names, and it is not a model score. Measuring the protein in the intended patient group settles "
    "it.",
    "If the target's level swings with the disease, one dose meets a different amount of protein in each patient: too "
    "little drug in one, wasted drug in the next, and a trial that never settles on a dose.",
)
_group(
    "string_network", "source_evidence",
    "STRING physical-network partner degree for the target at high confidence",
    "Counts distinct physical interaction partners for one identifier from STRING's interaction_partners endpoint at "
    "species=9606, required_score=700 and network_type=physical; a response reaching the 2000 cap is recorded as "
    "censored. The physical network is asked because the score filter does not restrict evidence channel: IL5 returns "
    "80 partners by default and 4 on physical evidence. No published absolute degree defines a hub, so the count stays "
    "untested until a caller names a cut. No held-out error exists; a lactase control held one physical partner.",
    "A high count means the target sits in a crowded part of the cell's wiring, so blocking it is likely to move many "
    "other things with it. A low count means it looks comparatively isolated. An empty answer is reported as untested, "
    "not as a clean result, because an unrecognised name and a genuinely unconnected protein look identical here. This "
    "is a count of partners and shares no scale with a blood concentration. Cell and animal work settles the knock-on "
    "effects.",
    "Hitting a heavily connected protein moves far more than the disease does. That is how a drug that lands exactly "
    "on its target still produces harm and a dose you cannot safely raise.",
)
_group(
    "uniref", "source_evidence",
    "UniProt UniRef50 cluster membership for the target accession, restricted to reviewed human entries",
    "Counts the other reviewed human proteins sharing the target's UniRef50 cluster, so the stored quantity is a "
    "member count and not an identity; it is labelled uniref50_cluster_human_members with units human_cluster_members "
    "for that reason. The 50 per cent clustering boundary is UniProt's own (Suzek et al., Bioinformatics 31:926-932, "
    "2015). Any other member is a hit; a singleton is recorded untested, never clear, and 25 or more members is "
    "recorded as truncated. No held-out error exists; a control gave zero other members for human lactase.",
    "A count above zero means at least one other reviewed human protein is a close relative of the target, so a binder "
    "raised against one may bind the family. A count of zero is not a clean bill of health: this grouping is built "
    "around one representative sequence and routinely misses a protein's nearest relatives. The number is a head "
    "count, not a similarity, so it must never be read against a per cent identity cut. Measured binding against each "
    "relative settles it.",
    "If the target has close relatives, a drug can switch them off too and damage healthy tissue the treatment was "
    "never aimed at. That kind of harm is usually found only after dosing begins.",
)
_group(
    "ensembl_paralog", "source_evidence",
    "Ensembl Compara paralogue identities for the target's gene symbol, restricted to human",
    "Reports the closest human paralogue's whole-alignment per cent identity, 0 to 100, labelled "
    "ensembl_compara_paralogues_identity, units percent_identity; both directions of each pair are read and the larger "
    "kept. Asked over REST for one gene symbol, type=paralogues, target_taxon=9606, only for a UniRef50 singleton and "
    "only once a caller names a paralogue identity cut, which has no default. Counts are deliberately discarded: ERBB2 "
    "holds 53 paralogues at median 17.4 per cent. No held-out error exists; a lactase control scored three of four "
    "homologies.",
    "A high per cent means the target's nearest human relative shares most of its chain, so a binder raised on one may "
    "bind the other. A low per cent means the nearest relative is distant. The number covers the whole chain rather "
    "than the patch a binder actually touches, so a modest value can still hide a shared contact surface. It runs 0 to "
    "100 and is not the cluster member count, which is a head count. Measured binding against the named relative "
    "settles it.",
    "A binder that cannot tell two family members apart switches off the healthy one as well as the sick one, which "
    "caps the dose you can give before the side effect arrives.",
)
_group(
    "cath_s95", "source_evidence",
    "Foldseek search against the CATH S95 v4.4.0 labelled domain index, read at the depth the best hit supports",
    "Reports cumulative CATH class, architecture, topology and superfamily codes for the chain of interest, from a "
    "foldseek search over CathDomainList.S95.v4.4.0 and an index of 73,535 labelled domains. A superfamily hit needs "
    "E-value under 0.061144, length-ratio coverage over 0.459063 and TM-score over 0.634640; a topology hit needs "
    "0.476641, 0.741603 and 0.513274; that TM-score alone is a neighbour with no code. The six cuts carry no recorded "
    "source. No held-out error exists; 1UBQ gave 3rulA00 and 3.10.20.90 from 417 rows, matching the authors' reader.",
    "A full four-level code means a labelled reference domain matched this chain closely enough to carry its family "
    "name across. A shorter code, or none, means the match was weaker, so only the broader shape class survived or "
    "nothing qualified. The code is a filing label, not a quality or activity score, and it names a relative rather "
    "than a function. Its cuts are its own and do not transfer to the plain shape search. A solved structure settles "
    "the assignment.",
    "Which family a design falls into tells you which published proteins to compare it against and which known "
    "failures to expect. A wrong family sends every follow-up experiment down the wrong road.",
)
_group(
    "foldseek_search", "source_evidence",
    "Foldseek structural search of each design against an operator-fetched structure index, read as a TM-score",
    "Reports the best match's TM-score, the larger of the query-length and target-length normalisations, from foldseek "
    "easy-search with --alignment-type 1. At or above 0.5 the design is recorded as a known fold, below it as novel; "
    "0.5 is cited to Xu and Zhang, Bioinformatics 26(7):889-895 (2010), which says strictly above 0.5 while this code "
    "is inclusive at 0.5. The E-value cut is a deliberately permissive, uncalibrated 1e6. No held-out error exists; a "
    "ubiquitin control returned 1,000 hits with best query- and target-normalised scores 0.8711 and 0.9864.",
    "A high score means a structure much like this design already exists in the searched collection, so its shape is "
    "not new. A low score means nothing there matched; whether that is good depends on the goal. The score alone does "
    "not say which chain answered, so read the recorded matching entry: in a two-chain file the target can match its "
    "own deposited entry rather than the binder. This 0.5 cut is this search's own, not the family classifier's. A "
    "solved structure settles it.",
    "A design that turns out to be a protein already on the shelf is not new. Patents, publications and licensing all "
    "rest on that distinction, and so does the decision to build the thing at all.",
)
_group(
    "mmseqs", "source_evidence",
    "Sensitive MMseqs2 alignment of each design against the installed UniProt human reference proteome FASTA",
    "Reports the strongest off-target alignment's identity as a fraction 0 to 1, coverage being the smaller of query "
    "and target coverage. MMseqs2 easy-search runs at -s 7.5 against UP000005640_9606; a hit must clear identity 0.5, "
    "coverage 0.5 and E-value 1e-3, after accessions named as the intended target are dropped. All three cuts are "
    "program defaults marked suggested; no published cross-reactivity identity cut exists to adopt. No held-out error "
    "against a real measurement exists; a control matched lysozyme P61626 at full identity and coverage.",
    "A high number means a human protein lines up with this design over a long stretch, matching many of the same "
    "building blocks, so a drug made from it may stick to that protein too. A reading of zero means nothing human "
    "cleared all three bars; anything reported is at least 0.5. It cannot say the design will bind, only that the "
    "chains look alike. This runs 0 to 1 and is not the paralogue identity, which runs out of 100. A binding test on "
    "the named human protein settles it.",
    "A binder that also grabs a healthy human protein causes harm far from the disease it was aimed at, and that "
    "usually surfaces late, in animal or patient safety work, after the money is spent.",
)
_group(
    "posebusters", "reference_dependent",
    "Boolean PoseBusters 0.6.5 validity and geometry rules on one nominated three-dimensional ligand pose",
    "PoseBusters 0.6.5 returns one boolean per rule: 12 in ligand-only mode, for sanitization, radicals, bond lengths "
    "and angles, internal clashes, ring flatness and energy, and 22 in docking mode, adding distance and "
    "volume-overlap tests against protein, cofactors and waters. An incomplete set records pose_checks_incomplete. A "
    "stored run is accepted only if measured equals total ligands and the rate sits on 0 to 1. The upstream aggregate "
    "publishes a rate over all ligands and another over measured ones, both omitting all_atoms_connected and "
    "inchi_convertible.",
    "These are pass-or-fail sanity rules for a drawn molecule and, in docking mode, for how it sits in the pocket. All "
    "checks passing means nothing obviously impossible was found, and a failure names the exact rule broken. Passing "
    "is not evidence that the molecule binds or does anything useful. If a stored pass rate is quoted, ask how many "
    "ligands were actually measured, because two different denominators are published.",
    "A pose that breaks these rules is a picture, not a chemical. Decisions taken from it, such as which compound to "
    "buy and test, rest on geometry the real molecule cannot adopt.",
)
_group(
    "stereochemistry", "reference_dependent",
    "Per-centre agreement with the stereoisomer templates of a supplied reference structure",
    "ChiralAccuracy, in-repo, compares each stereogenic centre and E/Z double bond with a supplied reference, on "
    "ligand atoms, reporting three endpoints: tetrahedral centres, non-tetrahedral centres and double bonds. A centre "
    "counts correct when its best-matching template lies in the reference's near-tied set. Despite the percent_correct "
    "column names the values are means on 0 to 1, while an attached observation may carry a per cent unit to 100. No "
    "cutoff applies and no held-out error exists; a control scored biotin 1.0 against itself, 0.0 against its mirror.",
    "Many molecules exist in mirror-image forms that behave differently in the body. This asks, centre by centre, "
    "whether the model chose the same handedness as the reference structure it was compared with. One means every "
    "centre matched and zero means none did, and it reflects only that one reference. Watch the scale: the same "
    "quantity appears as 0 to 1 and as a figure up to 100, and those two numbers are not interchangeable.",
    "Handedness decides activity. The mirror form of a drug can be inactive or harmful, so one flipped centre means "
    "the thing made in the laboratory is a different compound from the one intended.",
)
_group(
    "ccd_geometry", "reference_dependent",
    "Intra-residue bond lengths read against the Chemical Component Dictionary ideal for the same residue",
    "This reader shows stored internal_residue_bond columns: the mean relative gap between each intra-residue bond and "
    "its Chemical Component Dictionary ideal, split into organic-organic, metal-organic and metal-metal with measured "
    "and total counts. Dimensionless, zero being exact; a bond drops when its lookup fails. No default metric set runs "
    "it, so values must pre-exist. The repo's only numbers are one test's 0.04 ceiling on the organic-organic mean, a "
    "0.01 margin over the native median, and 1 to 2.5 per cent noted as typical. No held-out error exists.",
    "Each chemical link inside a residue is compared with the length the standard chemistry reference gives for that "
    "exact link. The result is the average gap as a share of the reference length. Near zero means textbook geometry, "
    "and a larger value means distorted residues. It cannot say whether the overall shape or the binding is right. "
    "Read the measured and total counts: a small sample misleads. It does not compare with the element-based bond "
    "check, which counts links instead.",
    "Distorted residues break what is built on them. Simulations started from such coordinates drift, and a distorted "
    "active site can invent or destroy the one contact that decides whether a molecule works.",
)
_group(
    "clashes", "reference_dependent",
    "Steric clash fraction at the screen's fixed 1.5 A non-bonded distance rule over the whole submitted model",
    "The screen reports frac_atoms_clashing_1p5A: the fraction of all atoms in the file with a non-bonded neighbour "
    "under 1.5 A, excluding bonded pairs and pairs of two fixed-input atoms, plus five always-reported category "
    "splits. The denominator is the whole complex, target chains included, so a binder-only figure would be larger. "
    "The panel applies no value cut; a pre-oracle filter and a pass criterion demand zero inter-residue polymer-ligand "
    "clashing, and a refold test demands zero bar lone ions. No held-out error exists; a control gave zero on "
    "ubiquitin.",
    "This counts atoms sitting impossibly close together. Zero means nothing in the model was counted as overlapping, "
    "and a larger fraction means more of the model is jammed into itself. It cannot say whether the shape is right, "
    "whether it folds, or whether it binds anything. Only an experimental structure of the real molecule settles that. "
    "It is not comparable with the separate MolProbity clashscore, which counts clashes per 1,000 atoms.",
    "Atoms that overlap cannot exist. A design with real overlaps is usually unbuildable, so laboratory work on it is "
    "wasted, and a docked pose with overlaps tells a binding story the physical molecule cannot reproduce.",
)
_group(
    "bond_length", "reference_dependent",
    "Element-dependent maximum bond distances from atomworks 3.0.4 applied to this model's own bonds",
    "The screen reports bond_length.frac_unreasonable: the fraction of the model's bonds that atomworks 3.0.4 "
    "filter_bonds_by_distance removes as too long, over 1.7 A for C, H, N and O only, over 2.4 A once P or S joins "
    "those, over 3.6 A otherwise. Its docstring says 1.8 A there; the 1.7 A constant runs. Bond endpoints must be "
    "finite, and only the overall fraction reaches the panel. No config or panel band applies; one refold test demands "
    "zero. No held-out error exists; a control gave zero on native ubiquitin and 0.00329 after a bond was stretched.",
    "This is the share of chemical links in the model that are stretched further apart than that pair of atoms can be "
    "bonded. Zero means every link is in range, and a rising share means parts of the molecule are pulled apart. It is "
    "a yes-or-no distance test, so it says nothing about how good the in-range links are and nothing about function. "
    "It is not comparable with the reference-dictionary bond error, which is an average size of disagreement.",
    "A stretched link means the molecule drawn is not the molecule described. Synthesis, simulation and any later "
    "docking all inherit the broken connection, so results built on it describe nothing real.",
)
_group(
    "interface_geometry", "reference_dependent",
    "Biotite SASA and KD-tree interface terms for one binder chain, beside BindCraft reference values",
    "biotite_sasa_kdtree_v3, one binder chain against the rest: dsasa_total_a2, buried A^2 over both sides; atom pairs "
    "within 5.0 A; N/O pairs within 3.5 A; donor-for-acceptor buried unsatisfied polar atoms, 2.4-3.5 A; "
    "shape_complementarity, Lawrence and Colman 1993, probe 1.7 A, w 0.5. Every term reports no_cut; BindCraft's "
    "Rosetta values ride alongside as reference on their own scale: 7 interface residues (a project default, not "
    "published), 3 polar contacts (DEFINITION DIFFERS), 4 buried unsatisfied. 1TIM buried 3,239.869 A^2. No held-out "
    "error.",
    "A large buried area with many contacts means two surfaces press together over a wide patch; near zero means they "
    "barely touch. Buried unsatisfied polar atoms are water-loving atoms sealed inside with no partner. No hydrogens "
    "are in the file, so the polar count here is only close nitrogen-oxygen pairs. It gives no binding strength; a "
    "binding measurement does. Its buried area and the contact-surface number are both in square A but defined "
    "differently, so cutoffs do not carry.",
    "A thin, loose interface lets the design slide off the target at the concentrations an experiment can reach, so "
    "the molecule gets made, shows no effect, and the failure looks like bad chemistry rather than a bad fit.",
)
_group(
    "prolif", "reference_dependent",
    "ProLIF typed interaction flags summed over residue pairs for one supplied ligand pose",
    "Method prolif_ifp_v2 runs prolif.Fingerprint, pinned prolif>=2.1,<2.2 (Bouysset and Fiorucci 2021), folding eight "
    "ProLIF names into five: Hydrophobic, PiStacking, HBDonor and HBAcceptor into hbond, Anionic and Cationic into "
    "salt_bridge, XBAcceptor and XBDonor into halogen. One finite pose is required, and each residue-pair column's "
    "boolean flag is summed, so a count is flagged residue pairs, not atom pairs. Counts report no_cut: no published "
    "pass mark. The first bundled Vina pose gave eight typed contacts, zero after separation. No held-out error.",
    "Each count says how many places on the protein make that kind of contact with the small molecule in the pose "
    "given. Higher means more of the protein is engaged; zero means none of that type. It describes one frozen pose "
    "and one set of added hydrogens, not a moving molecule, and says nothing about strength, which a binding "
    "measurement gives. These typed per-residue counts are a different scale from the native fingerprint's atom-pair "
    "tallies.",
    "Knowing which kind of contact holds a molecule is what separates a specific binder from a sticky one. Without it, "
    "a mutation chosen to break the key contact can change nothing and the result reads as noise.",
)
_group(
    "geometric_fingerprint", "reference_dependent",
    "Native heavy-atom proximity counts for one ligand pose under project distance cutoffs, no hydrogens",
    "Method native_geometric_ifp_v2 counts heavy-atom pairs inside project cutoffs in A: hydrophobic 4.5 (ligand "
    "carbon with no N/O/F neighbour vs protein carbon), hbond 3.5 on N/O/F pairs, pi_stacking 5.5 between aromatic "
    "ring centroids, salt_bridge 4.5 from ligand formal charge to Asp/Glu or Arg/Lys/His, halogen 3.5 from ligand Cl, "
    "Br, I to protein N/O/F. Counts are neighbour tallies, not contacts. Every entry is no_cut: no published pass mark "
    "for these counts. One pose gave 65 hydrophobic proximities, all classes zero on separation. No held-out error.",
    "A high count means many atoms of the right kind sit close together in that pose; zero means none. These are atom "
    "pairs within a distance, not confirmed interactions, and the hydrogen-bond count has no hydrogens behind it. They "
    "cannot say which contacts matter, how strongly the molecule binds, or whether the pose is real. A binding "
    "measurement, or a structure showing hydrogens, settles that. These raw pair counts are not on the per-residue "
    "scale of the typed ProLIF screen.",
    "Counting contacts without typing them lets a greasy, sticky molecule score as well as a specific one, so the "
    "compound that goes forward binds many proteins and dies later on selectivity.",
)
_group(
    "contact_surface", "reference_dependent",
    "Distance-weighted contact surface in A^2 of the chains facing one named design chain, Torch backend",
    "contact_ms is a distance-weighted interfacial area in A^2, each buried dot counted as area times exp(-weight x "
    "squared nearest distance), after Lawrence and Colman 1993; TorchCMS runs at probe 1.7 A, weight 0.5. It is the "
    "target-side figure: the surface of every chain other than the named chain of interest. The disease screen asks "
    "that side only, on cpu; asking for the target chain returns the binder-side figure. Above 0 is an interface, 0 "
    "none, null not measured. No pass cut, no held-out error. The 1TIM dimer measured 995.78 A^2, separated chains "
    "zero.",
    "A bigger number means more surface is packed against the chain you named; zero means they do not touch. Close "
    "contact counts for more than a near miss. The number belongs to the facing chains, not to the one you named, and "
    "naming the other side gives a different figure, so it means nothing apart from which chain it was taken for. It "
    "gives no binding strength; a binding measurement would. It is in square A but is not the buried-area number, so "
    "no cutoff carries across.",
    "A design that grazes its target instead of gripping it washes off during the experiment, so a synthesis slot and "
    "an assay run go to a candidate whose contact was never large enough to hold.",
)
_group(
    "dockq", "reference_dependent",
    "DockQ v2 reference-complex score, with 1TIM self-comparison and partner-displacement controls",
    "global_dockq is the 0-to-1 figure the DockQ v2 executable prints as Total DockQ, read through --json, with v2's "
    "automatic chain mapping; it is run as a subprocess since DockQ pins numpy<2. Bands are the authors' own "
    "(Mirabello and Wallner, Bioinformatics 40(10) 2024): 0.80 high, 0.49 medium, 0.23 acceptable, below that "
    "incorrect. dockq_sum adds the interfaces, is capped at their count and measured 3.0 on a three-chain identity "
    "test. dockq_min has no default. Controls: 1TIM 1.0000 against itself, 0.0111 after displacement. No held-out "
    "error.",
    "A score near 1 means the chains in the model sit together much as they do in the supplied reference. Near 0 means "
    "they sit differently. It only reports agreement with that one reference, so it cannot say the two parts really "
    "pair in the lab, how tightly they hold, or whether the reference is right. An experimental structure of the real "
    "complex settles that. This banded score is not the same scale as the Fnat contact fraction, so neither cut "
    "carries over.",
    "If a model is called correctly docked when it is not, the lab makes and tests a molecule that never holds its "
    "target, and a synthesis and assay round is spent on a pairing that was wrong on the screen.",
)
_group(
    "lddt", "reference_dependent",
    "All-atom lDDT from Biotite against a supplied ground-truth structure, with displacement controls",
    "all_atom_lddt is a 0-to-1 local distance difference score from biotite's lddt (biotite>=1.6.0) in AllAtomLDDT: "
    "inclusion_radius 15.0 A, an occupancy>0 mask on the reference, symmetry resolved at subunit then atom level up to "
    "720 assignments. Atom counts must match and the reference must be one per prediction or shared, or it returns "
    "NaN; several predictions average into one figure. No pass cut is configured; no held-out error. Controls: "
    "identical and translated coordinates 1.0, a local displacement 0.8738, two predictions on one reference 0.9369.",
    "Near 1 means almost every atom keeps the same close neighbours it has in the reference. Near 0 means the local "
    "packing was rebuilt. It compares neighbourhoods, not positions, so sliding or turning the whole model does not "
    "change it, which is why a translated copy still scored 1. It cannot say the reference is right, or that the "
    "molecule works; a measured structure would. It is a 0-to-1 score, not a distance in A like the C-alpha screen "
    "reports, so no cut carries between them.",
    "A design can look right overall and still have wrong packing where it matters. Pick one of those and the pocket "
    "you were counting on does not exist, so the binder you order has nothing to grip.",
)
_group(
    "fnat", "reference_dependent",
    "Recovered fraction of a reference interface's residue contacts at the CAPRI 5.0 A heavy-atom cut",
    "fnat is on 0-1: reference interface residue pairs the model reproduces, over the reference count, a contact being "
    "a residue pair with heavy atoms within 5.0 A, the CAPRI convention. Two distinct chains are required; residues "
    "correspond by chain, number and insertion code. fnonnat is the model's contact fraction absent from the "
    "reference. Method id fnat_capri_v2; iRMSD and LRMSD are not computed, so this is not DockQ. fnat_min has no "
    "default. Controls: all 124 native pairs recovered on self-comparison, zero after separation. No held-out error.",
    "1 means the model remakes every residue-to-residue touch the reference has at its interface; 0 means none. It "
    "needs a reference complex and matching residue numbering, so a renumbered file reads as disagreement even when "
    "the shape is fine. It says nothing about how strongly the parts hold; an experimental structure of the real "
    "complex would settle that. A fraction of contacts is a different scale from the banded DockQ score, and neither "
    "converts to the other.",
    "A design that touches the target in the wrong place can still pass a loose check. Then the contact residue you "
    "planned to mutate is not the one doing the work, and the next round of edits changes nothing.",
)
_group(
    "ca_rmsd", "reference_dependent",
    "C-alpha RMSD in A between a partial-diffusion output and the input backbone it was re-noised from",
    "ca_rmsd_to_input.rmsd is a distance in A from StructureComparisonMetric: metric_type rmsd, protein C-alpha align "
    "and subset masks, match_selected_positions true, partial_diffusion batches, biotite superposition. The stored "
    "value is a plain RMSD; the median reduces across designs. No pass cut is configured. Both figures for one "
    "ubiquitin pair: 12.637 A from the earlier code on reversed atom records, and 0.000003 A once all 76 C-alpha "
    "positions are matched one to one. Eight displaced atoms gave 1.628457 A against an independent double-precision "
    "fit.",
    "This is an average distance, in A, between matched backbone points after a best-fit overlay. Small means the "
    "output kept the shape it started from; large means it moved. Small is not good, only unchanged. It cannot say "
    "whether the new shape folds, binds or works, and a wrong pairing of points inflates it badly, as the two recorded "
    "figures show. A measured structure, or a function assay, settles it. Being a distance, it is not on the 0-to-1 "
    "scale of the local-neighbour score.",
    "Ask for a variant and get a copy, and the round is wasted. Ask to keep a working motif and let it drift, and the "
    "design loses the one piece of geometry the whole molecule was built around.",
)
_group(
    "openfe", "reference_dependent",
    "Completed OpenFE hybrid-topology repeats, both legs, with between-repeat spread as the uncertainty",
    "read_openfe_rbfe reads RelativeHybridTopologyProtocolResult JSON for one directed ligand edge, requires both legs "
    "under one mapping, solvent and settings fingerprint, and reports ddG in kcal/mol as complex mean minus solvent "
    "mean. Uncertainty is the quadrature of each leg's sample SD across repeats, as in OpenFE 1.12+, so one repeat "
    "leaves it null; per-repeat MBAR errors are kept apart. It matched the OpenFE 1.13.0 CLI to printed precision on "
    "nine published TYK2 edges and all 54 per-repeat estimates and MBAR errors. No measured-affinity error, no cutoff.",
    "This compares two related molecules in the same pocket, not one molecule on its own. A negative number means the "
    "second molecule is predicted to be held more tightly than the first; a positive one, less tightly. Two error "
    "figures travel with it: the spread between repeated runs, and each run's own sampling error. If the gap between "
    "the molecules is no bigger than those, the ranking is not real. Measured binding for both molecules settles it.",
    "Chemists use these rankings to pick which molecule to make next. A gap that is really just run-to-run noise sends "
    "a programme down a dead-end series and burns the synthesis slots a real improvement needed.",
)
_group(
    "alchemlyb", "reference_dependent",
    "alchemlyb thermodynamic integration re-fitted on one archived stage of energy derivatives",
    "analyze_ti_stage reads one dH/dlambda stage from a Parquet table declaring kelvin temperature and kT derivatives, "
    "needs regular spacing after the time cut and two samples per window after decorrelate_dhdl, fits alchemlyb's TI "
    "estimator, converts with to_kcalmol and returns delta G from first to last lambda with the propagated standard "
    "error of decorrelated window means. Two benzene-in-water stages, 84,021 samples, 21 windows, 4 ns cut per window, "
    "gave Coulomb +1.8461 +/- 0.0175 and van der Waals -1.8262 +/- 0.0382 kcal/mol. No measured error, no cutoff.",
    "This is one leg of a longer calculation, not a finished answer about binding. The number is the energy cost of "
    "switching a molecule's interactions off or on in one setting. A large value either way means that switch costs a "
    "lot; a small one means it barely matters. The error beside it only says how well the simulation was sampled, not "
    "whether the physics is right. The legs must be added up before anything means binding, and a measured binding "
    "number settles that total.",
    "Quoting one leg as if it were the whole answer can make a molecule look far better or far worse than the finished "
    "calculation would, so the wrong compound is handed to the chemistry team.",
)
_group(
    "pmx", "reference_dependent",
    "pmx nonequilibrium work report re-fitted from both original integrated-work files by PyMBAR",
    "read_pmx_bar takes a pmx analyze_dhdl.py report's BAR dG and analytical error in kJ/mol, re-fits BAR with PyMBAR "
    "from both original work files scaled by pmx's gas constant 0.00831447215 kJ/(mol K) times the recorded "
    "temperature, and rebuilds the error from pmx's BAR.calc_err work-overlap variance; a mismatch past printed "
    "rounding is refused, and each direction needs two work samples. Three water-phase tutorial runs gave -8.85, -8.86 "
    "and -9.15 kJ/mol, errors 0.33, 0.32, 0.34. Its bootstrap error is not reproducible. No measured-affinity error, "
    "no cutoff.",
    "This re-does the arithmetic behind a free-energy number someone else ran, and either matches it or refuses. The "
    "number is the energy cost of one step of a transformation; the figure beside it says how shaky it is. A big value "
    "means the step costs a lot of energy; a value no bigger than its own error says nothing. It is in kilojoules and "
    "covers one step, so it does not compare with the kilocalorie figures from OpenFE or alchemlyb. A bench binding "
    "measurement settles it.",
    "A free-energy number nobody re-checked can carry a flipped direction or the wrong temperature, so a team "
    "synthesises the weaker of two molecules and only finds out months later at the bench.",
)
_group(
    "openmm", "reference_dependent",
    "Three independently prepared single-structure implicit-solvent energies and their difference",
    "rescore_complex cuts the input into complex, receptor and ligand subsets via biotite, prepares each alone through "
    "PDBFixer when present, hydrogens at pH 7.0, minimised by default, then returns three OpenMM energies in kcal/mol "
    "under GBn2 and amber14-all.xml; dg_bind is E(complex) - E(receptor) - E(ligand). Six preparations of one 1TIM "
    "input gave -79.28 to +26.21 kcal/mol, a sign change. The -5.0 kcal/mol bar is labelled a suggested default for an "
    "external energy function; the built-in path returns untested behind independently_prepared_subsystems.",
    "Putting the very same coordinates through this six times moved the answer from strongly favourable to strongly "
    "unfavourable, so the difference cannot rank one binder against another at all. Read the three component energies "
    "as a check that the setup is sane, not as a verdict. A high or low value here tells you about the preparation, "
    "not about the molecule. Only a measured binding constant from a laboratory assay answers the real question.",
    "Treating this difference as a binding score would drop good binders and promote bad ones on the strength of how "
    "the hydrogens happened to be added on the day, and nothing downstream would flag it.",
)
_group(
    "dynamics", "reference_dependent",
    "Per-residue fluctuation, drift and spread across supplied conformers of one single chain",
    "dynamics.measure superposes every frame onto the first by Kabsch, then reports per-residue fluctuation about the "
    "ensemble mean, that mean's drift from frame one, the mean shape spread and the radius of gyration, in A rounded "
    "to three decimals, for 5 to 2000 frames of one identical chain of at least 8 residues. All three DynamicsLimits "
    "cuts default to null, so an unconfigured call returns untested behind rmsf_threshold_not_set. A ten-frame local "
    "ensemble gave mean fluctuation 0.995 A, 0.99487 unrounded, over 212 residues. No measured error, no cutoff.",
    "These numbers say how far parts of one chain move between the shapes handed in. Large values mark loops or ends "
    "that swing about; small values mark a chain that holds the shape it was drawn in. Nothing here says whether that "
    "movement is good or bad, because no published cut exists and this program will not invent one. The figures are "
    "distances in angstroms and cannot be read against an energy number. Watching the real molecule move in the "
    "laboratory settles it.",
    "A design that folds as drawn and then flops around loses the surface a partner has to grip, so it fails in the "
    "assay for a reason no single still picture of the same design would have shown.",
)
_group(
    "ligand_composition", "reference_dependent",
    "Formula weight of the single named non-water component, cross-checked against that component's formula",
    "Reads _chem_comp.formula_weight for the one named non-water component, to four decimals. If absent or unusable it "
    "sums _chem_comp.formula over the Chemical Component Dictionary's vintage of the IUPAC conventional weights, "
    "rounds to three decimals and labels it iupac_conventional. They are compared at the coarser precision, half up; a "
    "mismatch is formula_weights_disagree. Seven table weights differ from IUPAC 2024, Zn 65.409 against 65.38, kept "
    "so computed and deposited weights agree. Two or more components return ambiguous. No pass band applies.",
    "This is arithmetic on what the structure file says, not a prediction. The number is the mass, in daltons, of the "
    "one small molecule named in that file. A mismatch warning means the mass written in the file and the chemical "
    "formula written beside it do not agree, which usually means the wrong component or a typing slip. It says nothing "
    "about activity or safety, and this screen sets no limit on it. Weighing the real material settles it.",
    "If the component in the file is not the molecule you think it is, every docking score, dose and synthesis plan "
    "built on it is for the wrong compound, and nobody finds out until the material is made.",
)
_group(
    "protein_composition", "reference_dependent",
    "Residue counts and average unmodified-chain mass on the Chemical Component Dictionary weight vintage",
    "The record holds a count of each standard residue that occurs plus average_molecular_mass_Da, summed from "
    "free-amino-acid formulas with one water removed per peptide bond and stored to four decimals under mass_basis "
    "unmodified_linear_chain. Element masses come from the module's _ATOMIC_WEIGHT table, the Chemical Component "
    "Dictionary's mostly-2005 vintage of the IUPAC conventional weights: all eleven deposited components checked "
    "reproduce their formula weight exactly, and five stop doing so with IUPAC's 2024 values. Being arithmetic, it has "
    "no cut.",
    "This is a tally, not a prediction: how many of each residue the chain carries, and what the whole chain should "
    "weigh. Its use is identity, because the weight a mass spectrometer reports back ought to match. It assumes a bare "
    "chain with nothing attached, so sugars, disulfide links or a purification tag will shift the real weight away "
    "from it. Weighing the purified material settles it. There is no good or bad value here and no line to pass.",
    "If the measured weight does not match the expected one, the vial does not hold what the label says, and every "
    "result taken on that material describes some other molecule.",
)
_group(
    "sequence_diversity", "reference_dependent",
    "Position-by-position identity and shared five-residue windows across one run's designed chains",
    "A cohort calculation, not a per-design one: it reports how many designed chains were readable, how many are "
    "distinct strings, and, for equal-length pairs only, maximum and mean positional identity with single-linkage "
    "group counts at identity 0.9. Unequal-length pairs are counted as uncompared, never aligned; shared five-residue "
    "windows are a Jaccard similarity at any length. The 0.9 is a reading aid, not a pass band; above 200 chains only "
    "counts are reported. No held-out error applies; a control read three of four submissions and found two distinct.",
    "Readable chains minus distinct chains is how many were duplicates. A group count near the number of designs means "
    "they really differ; a group count of one means they are near-copies. Because the requested length is a range, "
    "most runs have no two chains of the same length, so nothing is compared position by position. The counts still "
    "stand. This is a letter-by-letter comparison and says nothing about shape, which the structural clustering "
    "answers on its own scale.",
    "Every other screen reads one design at a time, so eight copies of one sequence pass each test eight times and a "
    "run's hit rate reads eight times better than it really is.",
)
# Each physicochemical descriptor keeps its own record. They run on one scale apiece, and a
# threshold calibrated for one of them says nothing about the others.
_group(
    "gravy", "reference_dependent",
    "Kyte-Doolittle 1982 mean per-residue hydropathy of the designed chain against this program's own 0.1 bar",
    "GRAVY is the sum of Kyte-Doolittle 1982 hydropathy over the chain divided by its length, on the twenty-residue "
    "table ExPASy ProtParam and BioPython carry, which runs from Arg -4.5 to Ile 4.5; it is stored to four decimals, "
    "and a chain that is not a polypeptide is blocked as not_a_polypeptide rather than scored. The GRAVY side passes "
    "at or below 0.1, recorded as gravy_max with gravy_max_source program_convention and logged as a convention "
    "carrying no citation. This repository records no held-out error for GRAVY against any measured property.",
    "This is one number for how strongly the whole chain prefers oil to water, averaged residue by residue. A high "
    "positive value means mostly water-avoiding, which tends to go with sticking and clumping. A negative value means "
    "it prefers water. Being an average, it cannot say where an oily patch sits, or whether folding buries it. A "
    "solubility or aggregation measurement settles it. The 0.1 bar is this program's own choice and belongs to this "
    "scale and no other number here.",
    "A chain that is too oily sticks to itself, to tubing and to glass. The batch clouds, the yield falls, and "
    "material is lost on the column and in the vial before anyone can test whether the molecule works.",
)
_group(
    "instability", "reference_dependent",
    "Guruprasad 1990 dipeptide instability index read against the published ExPASy stability cut of 40",
    "The index is (10/L) times the sum of Guruprasad, Reddy and Pandit 1990 DIWV weights over every consecutive "
    "dipeptide, the table ExPASy ProtParam and BioPython carry, whose entries run from -15.91 to 58.28; a chain "
    "shorter than two residues returns nan and is gated out rather than scored. The index side passes strictly below "
    "40.0, recorded as instability_max with source expasy_protparam_guruprasad_1990 and a published citation behind "
    "it. No held-out shelf-life, degradation or melting error is recorded here.",
    "This counts which neighbouring residue pairs turned up often in short-lived proteins and which in long-lived "
    "ones, then scales that total by chain length. Below 40 is the published guess that the protein holds together. At "
    "40 or above the guess is that it may not. It is a tally over letter pairs, not a measurement, and ignores the "
    "folded shape. A melting temperature or a stability run settles it. The 40 belongs to this index and cannot be "
    "read against the hydropathy number.",
    "A protein that breaks down on the shelf loses strength between the day it is made and the day it is given, so a "
    "dose labelled full strength is weaker in the patient and the batch has to be made again.",
)
_group(
    "protein_charge", "reference_dependent",
    "Bjellqvist 1994 pKa set bisected for this chain's isoelectric point and its net charge at pH 7.4",
    "Net charge at pH 7.4 sums Henderson-Hasselbalch terms over the Bjellqvist et al. 1994 set used by ExPASy Compute "
    "pI/Mw: Lys 10.0, Arg 12.0, His 5.98, Asp 4.05, Glu 4.45, Cys 9.0 and Tyr 10.0, with termini at 7.50 and 3.55 "
    "unless the end residue has its own value. The isoelectric point is bisected over pH 0 to 14 to a bracket of 1e-9 "
    "and stored to four decimals; a chain whose charge never crosses zero records a named blocker instead. Both carry "
    "charge_basis unmodified_linear_chain. No pass band and no measured-charge error apply here.",
    "Two separate numbers come out. One is the chain's overall electrical charge at the pH of blood. The other is the "
    "pH at which that overall charge would be zero. Both are worked out from the letters alone, assuming a plain bare "
    "chain, so attached sugars, disulfide links and buried residues move the truth away from them. A measured "
    "titration settles it. A charge and a pH are different scales, so neither of the two numbers reads against the "
    "other.",
    "Near the pH where a protein carries no net charge it tends to come out of solution. At the wrong pH the material "
    "clouds in the vial, grips the purification column, or is cleared from the blood before it reaches its target.",
)
_group(
    "aggrescan", "reference_dependent",
    "AGGRESCAN 2007 sequence window profile on the Sanchez de Groot 2005 aggregation-propensity scale",
    "Per-residue values come from the Sanchez de Groot et al. 2005 scale, Asp -1.836 to Ile 1.822, averaged over a "
    "window of 5 residues at or below length 75, 7 to 175, 9 to 300 and 11 above, with a virtual basic residue (mean "
    "of Lys and Arg) before the chain and a virtual acidic one (mean of Asp and Glu) after. The stored na4vss is the "
    "profile sum over length times 100. Hot spots are runs of five or more residues strictly above -0.02, broken by "
    "proline. A chain shorter than its window is blocked. No pass band and no validation figure exist here.",
    "This scores every short stretch of the chain for how strongly that stretch tends to clump, then reports one total "
    "for the whole chain alongside how many stretches cross the clumping line. A higher total, and more such "
    "stretches, means more clump-prone sequence. It reads letters only, so a stretch folded away inside still counts. "
    "Light scattering on purified protein settles it. The -0.02 line sits on the window-average scale, not on the "
    "whole-chain total.",
    "Clumped protein is both wasted and unsafe. Visible particles fail a vial inspection, and clumps are the form of a "
    "protein drug most likely to provoke an immune response that neutralises the next dose.",
)
_group(
    "aggrescan3d", "reference_dependent",
    "Aggrescan3D structure-based surface aggregation score, declared as an external executable only",
    "The catalogue declares Aggrescan3D as a structure screen whose availability is tested only by looking for an "
    "aggrescan or a3d executable on the service path. No code here runs it, parses its output or holds a threshold for "
    "its score, and the supplied-solubility reader explicitly refuses its native per-residue CSV as "
    "solubility_residue_profile, because a residue column is not a whole-structure score. No cutoff and no validation "
    "figure exist for it, so this screen reports untested rather than a number.",
    "This screen is meant to score clumping on the folded shape rather than on the letters, telling a sticky patch "
    "left on the outside from one tucked away inside. Nothing here can produce that number: the tool is named but "
    "never run and never read, so there is no value, and no line to compare one against. Running the tool yourself, or "
    "measuring aggregation, is what would answer it. Its score is a different scale from the sequence AGGRESCAN total "
    "and cannot be read against it.",
    "A sticky patch on the outside of the folded protein is what actually starts clumping. Miss it and a candidate "
    "that looks fine on paper fails later at concentration, in the vial or in the syringe.",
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
    "A computer estimate of how strongly your molecule sticks to a heart sodium channel, a cell-efflux pump and the "
    "liver's bile-salt pump, from a model that learns the molecule's shape, not a fixed chemical checklist. A small "
    "predicted concentration means strong sticking, a large one weak. For the bile pump it scored worse than guessing "
    "the average, so read it as no information. Its errors come from a different split than the forest's, so the two "
    "are not a head-to-head score.",
    "Where this network and the ExtraTrees model disagree about one molecule, that is the signal to measure it. "
    "Averaging them into one comfortable number is how a real liability reaches animal work unchallenged.",
)
_group(
    "bindingdb_forest", "not_verified",
    "ExtraTrees fit in this repository on BindingDB log10 nanomolar for Nav1.5, BCRP and BSEP",
    "An ExtraTrees ensemble of 1,000 trees over Morgan count fingerprints, radius 2 on 2,048 bits, predicting log10 "
    "nanomolar for three axes no installed predictor covers, under scaffold-balanced 80/10/10 splits. The repository "
    "holds two answers: historical three-split figures on an earlier pooled corpus give RMSE 0.592 log10, a 3.9-fold "
    "error, Spearman 0.777 over 639 test rows for Nav1.5, 0.631, 4.3-fold, 0.715 over 321 for BCRP and 0.535, "
    "3.4-fold, 0.587 over 132 for BSEP, while the catalogue entry states no verified error for the configured fit.",
    "A computer estimate, not a measurement, of how strongly your molecule sticks to a heart sodium channel, a pump "
    "that pushes compounds out of cells, and the liver's bile-salt pump. A small predicted concentration means strong "
    "sticking; a large one means weak. The only errors on record are from an earlier version of this model, where a "
    "typical miss was three to four times the concentration. The record flags a molecule unlike anything it learned "
    "from. An assay settles it.",
    "A strong hit on any of these three, a heart channel, a drug-efflux pump, the liver's bile-salt pump, that is "
    "missed here shows up later in animal work, when redesigning the molecule costs far more.",
)
_group(
    "anarcii", "reference_dependent",
    "ANARCII 2.0.8 IMGT position labelling, checked by deposited-Fab controls and not by an accuracy figure",
    "ANARCII 2.0.8 assigns each residue an IMGT unique-numbering position and names the chain type; its per-chain "
    "score is stored verbatim, with no scale, calibration or minimum, none published. Regions are fixed lookups: CDR1 "
    "at IMGT 27-38, CDR2 56-65, CDR3 105-117, frameworks 1-26, 39-55, 66-104 and 118-128, conserved cysteines 23 and "
    "104, after Lefranc et al., Dev Comp Immunol 27:55-77 (2003). Any other scheme is refused. No numbering accuracy "
    "is recorded; a control run gave 120 heavy and 107 light positions on a deposited Fab and declined ubiquitin.",
    "This step measures nothing. It puts a standard position number on every residue of an antibody domain, so the "
    "same loop can be compared from one antibody to the next, and it says whether the chain is a heavy one or a light "
    "one. The confidence number the tool returns is kept exactly as it came, on a scale this project has no reading "
    "for, so it is not a pass mark. It cannot say whether the antibody binds anything. Checking the labels against a "
    "hand-curated numbering settles it.",
    "Put the loops in the wrong place and a weak spot inside the binding site gets filed as scaffold, so the one "
    "residue worth changing is never looked at and two antibodies get compared at mismatched positions.",
)
_group(
    "antibody_chemistry", "reference_dependent",
    "Published antibody liability motif lists with the modification rates seen in 131 clinical-stage antibodies",
    "Motif counts over the IMGT-numbered domain: Asn deamidation dipeptides NG, NS, NN, NT, NH and Asp isomerisation "
    "dipeptides DG, DS, DD, DT, DH from Lu et al., mAbs 11(1):45-57 (2019); every Met and Trp as an oxidation site; "
    "each cysteine outside the IMGT 23/104 pair; and N-X-S or N-X-T sequons with X not Pro, from Xu et al., mAbs "
    "11(2):239-264 (2019). pass_cut is null: no published motif-count threshold. Lu et al. saw modification in 47 per "
    "cent of CDRH2 NG and 19 per cent of CDRH2 DG. No solvent exposure is computed and no accuracy is recorded.",
    "This searches an antibody's sequence for chemical weak spots. It is a pattern match, not a measurement. A high "
    "count means many places where the protein could change by itself in storage: a side group dropping off, an atom "
    "flipping to its mirror form, oxygen adding on, or a sugar attaching. Zero means none is present. It cannot say "
    "whether any will change, since that depends on how exposed each spot is, which is not worked out. A stress test "
    "on the real protein settles it.",
    "A spot that changes by itself in the vial turns one drug into a mixture, and the changed form can lose its grip "
    "on the target. Finding those spots before manufacturing costs far less than finding them afterwards.",
)
_group(
    "bindingdb_fingerprint", "reference_dependent",
    "Morgan fingerprint neighbours in BindingDB reported with their own measured potency",
    "Retrieves up to five measured BindingDB compounds per panel axis by Morgan fingerprint, radius 2 over 2,048 bits, "
    "keeping those at or above the default Tanimoto similarity of 0.35 and reporting it to four decimals on a unitless "
    "0 to 1 scale. Each neighbour carries its own most potent determinate reading in nanomolar, not a median, and a "
    "neighbour sharing the query InChIKey is flagged rather than merged. No held-out error for carrying a neighbour's "
    "potency to the nominated compound exists, and the code forbids writing these values into a measured column.",
    "The screen finds published molecules that look like yours and shows what those were measured at. Unless a row is "
    "flagged as the same molecule, the concentration belongs to the look-alike, not to you. The likeness score runs "
    "from 0 to 1 and is not a concentration, so it must never be read against a concentration limit. A close "
    "look-alike with a strong hit is a reason to test your own molecule. A distant one says very little. Only an assay "
    "on your molecule settles it.",
    "Treating a look-alike's result as your own number either hides a liability until an animal study finds it, or "
    "raises a false alarm that kills a good molecule for no reason.",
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
    "This asks what else close relatives of your compound are known to hit, across many proteins rather than a short "
    "list. Each concentration belongs to the relative that was measured, unless the row is flagged as your own "
    "compound. The likeness score runs from 0 to 1 and is not a concentration, so it cannot be read against a "
    "concentration limit. A relative that was withdrawn from the market, or one potent at a low concentration, is a "
    "reason to counter-test.",
    "What ends a programme is often a protein nobody checked rather than the intended target. A relative that was "
    "taken off the market is the cheapest early warning this file can give.",
)
_group(
    "foldseek_clustering", "reference_dependent",
    "Foldseek easy-cluster grouping of one run's chain-of-interest structures into structural clusters",
    "Assigns each design a cluster identifier from foldseek easy-cluster over the run's single-chain chain-of-interest "
    "files, at --alignment-type 1, --cov-mode 0, --min-seq-id 0.0 and --tmscore-threshold 0.5, so two designs share a "
    "cluster when their structures align above a TM-score of 0.5. The output is a label, not a score: no per-design "
    "distance is kept, and the cluster count depends entirely on the cohort submitted. No held-out error exists; a "
    "control clustered two copies of 1UBQ together and put chain A of 1TIM in its own cluster.",
    "Many clusters across a run mean the designs really are different shapes. One cluster holding most of them means "
    "the run produced near-copies under different names, so a bench panel drawn from it would test the same molecule "
    "many times over. The label says nothing about whether any design is good, nor how far apart two clusters sit. "
    "Clusters are relative to this batch alone, and adding or removing designs can change them. Solved structures "
    "settle real shape.",
    "Eight copies of one design look like eight shots on goal and are one. A panel built on them spends the whole "
    "budget on a single candidate, and one failure then takes the entire run down with it.",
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
    "Protein chains fold into spirals called helices, flat strands called sheets, and loose connecting loops. This "
    "reports what share of the chain is each, judged from one atom per residue. A high helix share means a helical "
    "design, and a high loop share means little regular structure. It cannot say the fold is correct or stable. Very "
    "short or broken traces come back as all loop, and residues with no measured centre atom are left out.",
    "Structure content is the quickest check that a design is the kind of protein that was ordered. An all-loop chain "
    "usually will not hold a shape, and a shapeless protein cannot present the surface a binder needs.",
)
_group(
    "deepsp", "local_benchmark",
    "DeepSP's thirty aggregation and charge descriptors, checked only against DeepSP's own published CSV",
    "Thirty columns in DeepSP's own order: three families, SAP_pos, SCM_neg and SCM_pos, over ten regions from CDRH1 "
    "to Fv, a sequence-only surrogate for the structure-derived spatial aggregation propensity and spatial charge map, "
    "MIT-licensed, by Lai et al. The torch port reproduces all 480 published values; the module records a worst "
    "relative error of 2.1e-05, while the test holding it asserts only below 1e-4. That is agreement with DeepSP, not "
    "a measurement: the labels are simulation-derived, so no published pass mark exists and no threshold applies.",
    "These thirty numbers split an antibody into ten regions and score each region three ways: how strongly it tends "
    "to clump, how much negative charge sits on its surface, and how much positive. Higher clumping scores point at "
    "where trouble would start. The numbers imitate a computer simulation, not a laboratory result, and need a paired "
    "heavy and light chain. Measuring aggregation or viscosity on the real antibody settles it. They share no scale "
    "with the Protein-Sol score.",
    "An antibody with the wrong surface clumps or turns syrupy once concentrated, and a syrupy drug cannot be pushed "
    "through a thin needle, which is what forces a patient onto a drip instead of an injection at home.",
)
_METHODS["deepviscosity"] = Evidence(
    "published_benchmark",
    "102 networks read DeepSP's 30 descriptors and return the mean probability viscosity tops 20 cP at 150 mg/mL in 20 "
    "mM histidine/histidine-HCl, pH 6.0; at or above 0.5 is high. Kalejaye et al., mAbs 17(1) (2025) report 87.5 per "
    "cent accuracy on a 16-antibody test set and 89.5 per cent on a 38-antibody set called high viscosity throughout, "
    "against 80.7 per cent training and 88.2 per cent leave-one-group-out accuracy over 229 antibodies, 162 low, 67 "
    "high. No accuracy is computed here; the port matches upstream to 4.6e-07. No centipoise; pass_cut is null.",
    "This is the chance that one antibody would be thick and syrupy when packed at high strength in one particular "
    "buffer. Near 1 means thick, near 0 means it flows. It is a probability and never a thickness reading, and it "
    "holds only at the one strength and buffer it was fitted at. Its 0 to 1 range has nothing to do with the "
    "stickiness model's 0 to 1 range, so those two numbers cannot be compared. Measuring flow in the intended "
    "formulation settles it.",
    "https://doi.org/10.1080/19420862.2025.2483944",
    basis="DeepViscosity 102-network ensemble accuracy on two independent antibody viscosity test sets",
    significance=(
        "A thick antibody will not go through a fine needle, so a pen the patient uses at home becomes an hour in an "
        "infusion chair. Reading it from sequence costs far less than discovering it after a formulation run."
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
    "Two separate numbers arrive here and they are not on the same scale. The first is a predicted concentration "
    "written as a logarithm: smaller means the model expects a stronger compound, and each step of one means a tenfold "
    "change. The second is the model's own confidence, from zero to one, that the pair binds at all. Never read a cut "
    "taken from one against the other. A dose-response experiment on the actual compound settles both.",
    "Mistaking the logarithm for a concentration in nanomolar shifts an estimate by a thousandfold, which is the "
    "difference between a dose that works and one far too large to give safely.",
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
    "This is a filing label guessed from the backbone alone, with no matching reference structure behind it. Agreement "
    "with the search-based assignment is reassuring but not independent: both rest on the same labelling scheme, and "
    "this one was fitted on it. No confidence number is reported, so a wrong label looks exactly like a right one, and "
    "with the released map the deepest level is withheld every time. A solved structure settles the family.",
    "Two screens that agree because they learned the same labels look like corroboration and are not, so a family call "
    "gets more confidence than it earned and the wrong comparison set is chosen.",
)
