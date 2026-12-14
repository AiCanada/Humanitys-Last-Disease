"""Offline audit of the NIEHS reference bundle. No candidate or scoring interface.

The external evaluation sheet is the expected side of a future comparison. Nothing
here writes predictions, reads a candidate directory, or enables a provider.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import struct
from collections import Counter
from contextlib import closing
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path
from typing import TYPE_CHECKING
from zipfile import ZipFile

if TYPE_CHECKING:
    from openpyxl.workbook.workbook import Workbook

# Pinned NIEHS release 4e047e02320e01849932fe8cbbbc230d1e3c8d53.
FILES = {
    "Sedykh_Ocutox_SuppInfo.xlsx": "a9eea2a89ed3f599fcfcd0c7da238732017f7dd52ddf5978865659eb6eeb0b70",
    "ECHA_TEST_predictions_110321_FIN.xlsx": "a583f1ac5969cd3258d54d422fa0a0d12315902e40be334559580c17211c5df4",
    "ECHA_PROPS.xlsx": "57a4e23365811b9329caaa46aac22362b3e7fbd6f5d33b46b6131a90387a3db2",
    "r-scripts_etc.zip": "1eaf557ac5c05dbfee86522d10733408e5eafd1033ffda07a0def894006b76aa",
    "datasets.zip": "44499fd636b06c6104814c372e6d4e96b3ee998583e8ced1b469697f5ec7e3b7",
    "ECHA1k_preds.zip": "9772956ac5dbccf00fd18d06221a6f589269731390b4070d309e94530e6388a0",
    "models-text.zip": "4baa5dc768fb762b8dcf749527f020fd1684339671fab181a876dde4c9e8b99a",
}
MODEL_SET = "8e926fe3e434f0249a6d6b55b6866790392a299406e3d93709d980e0aa92e2bf"

# Sedykh et al., Table 6, doi:10.1021/acs.chemrestox.1c00443. Integer percentages.
METRICS = ("sensitivity", "specificity", "balanced_accuracy", "ppv", "npv", "coverage")
TABLE_6 = {
    "EPA_CORR_HI_MAIN": (68, 65, 67, 26, 92, 89),
    "EPA_CORR_HI_MIX": (74, 66, 70, 28, 93, 90),
    "EPA_IRR_HI_MAIN": (74, 60, 67, 32, 90, 86),
    "EPA_IRR_HI_MIX": (68, 67, 68, 33, 90, 88),
    "EPA_ANY_HI_MAIN": (83, 51, 67, 37, 90, 83),
    "EPA_ANY_HI_MIX": (73, 62, 68, 37, 88, 78),
    "GHS_CORR_HI_MAIN": (51, 76, 64, 27, 90, 86),
    "GHS_CORR_HI_MIX": (67, 75, 71, 32, 93, 85),
    "GHS_IRR_HI_MAIN": (70, 66, 68, 34, 90, 89),
    "GHS_IRR_HI_MIX": (74, 66, 70, 35, 91, 79),
    "GHS_ANY_HI_MAIN": (72, 68, 70, 39, 89, 82),
    "GHS_ANY_HI_MIX": (62, 70, 66, 38, 86, 83),
}
CATEGORIES = ("Cat 1", "Cat 2A", "Cat 2B", "NonIrritating")


def require(ok: object, reason: str) -> None:
    if not ok:
        raise ValueError(reason)


def digest(path: Path) -> str:
    require(path.is_file() and not path.is_symlink(), "Missing or linked NIEHS reference file")
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_models(root: Path, names: list[str], labels: list[str]) -> dict:
    """Match the complete ordered R XDR character vector without executing serialized R objects."""
    paths = sorted((root / "models-rds").glob("*.rds"))
    require(len(paths) == len(names) == len(set(names)) == 96, "Model roster mismatch")
    fitted = {p.stem for p in paths}
    missing = set(names) - fitted
    extra = fitted - set(names)
    # Keep the SVM variants distinct. Matching endpoint names cannot establish model equivalence.
    require(all(k.endswith("_svmRadialWeights") for k in missing)
            and {k.removesuffix("Weights") for k in missing} == extra, "Unexpected difference in model roster")
    with ZipFile(root / "models-text.zip") as cv, ZipFile(root / "ECHA1k_preds.zip") as scored:
        require({f"models-text/{name}.txt" for name in fitted} == {k for k in cv.namelist() if k.endswith(".txt")},
                "Cross-validation identities differ from the fitted models")
        expected = {f"ECHA1K_{name}.txt" for name in fitted}
        archived = set(scored.namelist())
        absent, additional = expected - archived, archived - expected
        require(len(archived) == len(scored.namelist()) == 96
                and all(k.endswith("_extraTrees.txt") for k in absent)
                and all("_DV1_" in k or "_DV2_" in k for k in additional), "Unexpected individual result files")
    manifest = "".join(f"{p.name} {digest(p)}\n" for p in paths)
    require(hashlib.sha256(manifest.encode()).hexdigest() == MODEL_SET, "Fitted model digest mismatch")
    # STRSXP with ASCII CHARSXPs. Matching isolated descriptor names can give false positives.
    vector = struct.pack(">II", 16, len(labels)) + b"".join(
        struct.pack(">II", 0x40009, len(label)) + label.encode("ascii") for label in labels
    )
    for path in paths:
        with gzip.open(path) as stream:
            data = stream.read()
        require(data.startswith(b"X\n") and data.count(vector) == 1, "Model descriptor vector mismatch")
        if path.stem in extra:
            require(struct.pack(">II", 0x40009, 9) + b"svmRadial" in data
                    and b"svmRadialWeights" not in data, "SVM method identity needs review")
    return {"matching_model_names": len(fitted - extra), "svm_identity_mismatches": len(extra),
            "missing_extra_trees_results": len(absent), "additional_dv_results": len(additional),
            "supplement_svm": "svmRadialWeights", "released_svm": "svmRadial"}


def descriptors(root: Path, supplement: Workbook, properties: Workbook) -> dict:
    with ZipFile(root / "r-scripts_etc.zip") as scripts:
        labels = scripts.read("ocutox_dscr_lbl_mod.txt").decode("ascii").splitlines()
        require(len(labels) == len(set(labels)) == 813 and labels[0] == "pH", "Unexpected descriptor list")
        for stem in ("cas_main", "cas_mix", "echa1k_main", "echa1k_mix"):
            with scripts.open(stem + ".txt") as stream:
                header = stream.readline().decode("ascii").strip().split("\t")
                require(header == ["CASNUM", *labels], "Weighted input header mismatch")
    with ZipFile(root / "datasets.zip") as datasets:
        require(len(set(datasets.namelist())) == len(datasets.namelist()) == 24, "Expected 24 datasets")
        for name in datasets.namelist():
            with datasets.open(name) as stream:
                header = stream.readline().decode("ascii").strip().split("\t")
                require(header == ["CASNUM", "ACT", *labels], "Training dataset header mismatch")
    training = supplement["DESCR"].values
    # Column E separates the component metadata from the ordered input vector.
    require(list(next(training)) == ["CC_ID", "CURATED_COMPONENT", "(#Heavy atoms)", "MW", None, *labels],
            "Unexpected component columns")
    require(sum(1 for row in training if row[0] is not None and row[4] is None) == 567, "Component count mismatch")
    matrix = list(next(properties["mtx"].values))
    require(matrix[0] == "CC_ID" and matrix.count("MW") == 1 and len(matrix) == 815
            and [k for k in matrix[1:] if k != "MW"] == labels, "Unresolved external matrix columns")
    models = supplement["MODELS"].values
    next(models)
    roster = check_models(root, [row[0] for row in models if row[0] is not None], labels)
    return {**roster, "model_files": 96, "datasets": 24, "weighted_tables": 4, "components": 567,
            "model_descriptors": 813, "external_matrix_descriptors": 814, "external_only_column": "MW"}


def percent(number: Decimal) -> int:
    return int((100 * number).quantize(Decimal(1), rounding=ROUND_HALF_UP))


def table_6(records: list[tuple]) -> dict:
    """Calculate each endpoint and preparation separately, retaining the full coverage denominator."""
    discrepancies = []
    excluded = {}
    rounded_matches = 0
    for col, (name, expected) in enumerate(TABLE_6.items(), 5):
        active = CATEGORIES[:{"CORR": 1, "IRR": 2, "ANY": 3}[name.split("_")[1]]]
        counts = Counter((row[4] in active, row[col] >= .55) for row in records if not .45 < row[col] < .55)
        excluded[name] = len(records) - counts.total()
        tp, tn, fp, fn = (Decimal(counts[pair]) for pair in ((True, True), (False, False),
                                                              (False, True), (True, False)))
        sensitivity, specificity = tp / (tp + fn), tn / (tn + fp)
        # Report the rounding convention separately. The primary comparison always uses the raw counts.
        from_display = percent(Decimal(percent(sensitivity) + percent(specificity)) / 200)
        rounded_matches += int(from_display == expected[2])
        metrics = (sensitivity, specificity, (sensitivity + specificity) / 2, tp / (tp + fp), tn / (tn + fn),
                   Decimal(counts.total()) / len(records))
        for measure, value, published in zip(METRICS, metrics, expected, strict=True):
            if percent(value) != published:
                difference = {"endpoint": name, "metric": measure, "published_percent": published,
                              "calculated_percent": percent(value), "unrounded_fraction": float(value)}
                if measure == "balanced_accuracy":
                    difference["from_rounded_components_percent"] = from_display
                discrepancies.append(difference)
    return {"metrics_checked": len(METRICS) * len(TABLE_6), "differences": discrepancies,
            "balanced_accuracy_matches_using_displayed_components": rounded_matches,
            "borderline_exclusions_by_method": excluded}


def compare_workbooks(supplement: Workbook, detail: Workbook) -> dict:
    """Use primary record IDs. Multiple records can share a representative structure."""
    source, scores = detail["data"].values, detail["predictions"].values
    next(source)
    headings = next(scores)
    require(all(headings.count(k) == 1 for k in TABLE_6), "Missing or duplicated prediction field")
    fields = [headings.index(k) for k in TABLE_6]
    by_id = {}
    for info, predictions in zip(source, scores, strict=True):
        require(info[0] and info[0] not in by_id and predictions[0] == f"RN{info[2]}", "Unmatched detailed row")
        by_id[info[0]] = (info, predictions)
    require(len(by_id) == 922, "Unexpected detailed record count")
    rows = supplement["ECHA_TEST"].values
    require([h.split()[0] for h in next(rows)[5:17]] == list(TABLE_6), "Unexpected endpoint order")
    records = list(rows)
    require(len(records) == 673 and len({r[3] for r in records}) == 670, "External record count mismatch")
    require(Counter(r[4] for r in records) == dict(zip(CATEGORIES, (108, 35, 15, 515), strict=True)),
            "Unexpected reference classifications")
    for row in records:
        require(row[0] in by_id, "Missing or repeated external identifier")
        info, scores = by_id.pop(row[0])
        require((row[1], row[3], row[4].casefold()) == (info[1], info[7], info[14].casefold()),
                "Identity or curated classification mismatch")
        require(all(type(row[j]) in (int, float) and row[j] in (0, .25, .5, .75, 1) and row[j] == scores[k]
                    for j, k in enumerate(fields, 5)), "Published prediction mismatch")
        require(math.isfinite(row[19]) and row[19] == scores[29] and row[18] == scores[30]
                and row[18] == ("YES" if row[19] <= 3 else "NO"), "Applicability mismatch")
    require(len(by_id) == 249 and all(item[0][14] == "-" for item in by_id.values()), "Unexpected exclusions")
    require(Counter(r[21] for r in records) == {"YES": 525, "NO": 148}, "Component overlap count mismatch")
    return {"external_records": len(records), "distinct_structures": 670, "matching_reference_fields": 673 * 12,
            "excluded_records": len(by_id), "applicability": dict(Counter(r[18] for r in records)),
            "component_overlap": 148, "table_6": table_6(records)}


def audit(root: Path) -> dict:
    from openpyxl import load_workbook

    require(all(digest(root / name) == value for name, value in FILES.items()), "Invalid NIEHS reference bundle")

    def workbook(file: str) -> closing[Workbook]:
        return closing(load_workbook(root / file, read_only=True, data_only=True, keep_links=False))

    with (
        workbook("Sedykh_Ocutox_SuppInfo.xlsx") as supplement,
        workbook("ECHA_PROPS.xlsx") as properties,
        workbook("ECHA_TEST_predictions_110321_FIN.xlsx") as detail,
    ):
        return {**descriptors(root, supplement, properties), **compare_workbooks(supplement, detail)}


if __name__ == "__main__":
    print(json.dumps(audit(Path("source")), allow_nan=False))
