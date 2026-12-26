"""Offline checks of H5AD raw-count import, control provenance and readback."""

import hashlib
import json
import math

import numpy as np
import pytest
from scipy import sparse

from rfproteina.disease import cellgemma
from rfproteina.disease.catalogue_screen import InputError
from scripts import build_cellgemma_controls as builder
from tests.test_disease_cellgemma import _manifest, _snapshot

h5py = pytest.importorskip("h5py")
h5ad = pytest.importorskip("rfproteina.disease.cellgemma_h5ad")


def _frame(parent, name, index):
    group = parent.create_group(name)
    group.attrs["_index"] = "names"
    group.create_dataset("names", data=index, dtype=h5py.string_dtype())
    return group


def _categories(parent, name, labels, codes):
    group = parent.create_group(name)
    group.attrs["encoding-type"] = "categorical"
    group.create_dataset("categories", data=labels, dtype=h5py.string_dtype())
    group.create_dataset("codes", data=codes, dtype="i1")


def _example(path, storage="dense", location="X"):
    array = np.array([[0, 2, 1, 3, 101], [10, 20, 30, 40, 60], [2, 0, 1, 1, 30], [1, 7, 20, 10, 50]], dtype="f8")
    with h5py.File(path, "w") as data:
        obs = _frame(data, "obs", ["row-1", "row-2", "row-3", "row-4"])
        _categories(obs, "condition", ["other", "selected-group"], [1, 0, 1, -1])
        raw = data.create_group("raw") if location == "raw.X" else data
        var = _frame(raw, "var", ["gapdh", "myc", "tp53", "extra", "excluded"])
        var.create_dataset("symbol", data=["gapdh", "myc", "tp53", "extra", "excluded"], dtype=h5py.string_dtype())
        _categories(var, "gene_type", ["protein_coding", "lncRNA"], [0, 0, 0, 0, 1])
        if raw != data:
            _frame(data, "var", ["irrelevant"])
        if location != "X":
            data.create_dataset("X", data=np.ones((4, 1 if location == "raw.X" else 5)))
        target = "X" if location == "raw.X" else location
        if storage == "dense":
            raw.create_dataset(target, data=array)
        else:
            matrix = getattr(sparse, storage + "_matrix")(array)
            group = raw.create_group(target)
            group.attrs["encoding-type"] = storage + "_matrix"
            group.attrs["shape"] = matrix.shape
            for key in ("indices", "indptr", "data"):
                group.create_dataset(key, data=getattr(matrix, key))


@pytest.fixture
def run(tmp_path, monkeypatch):
    _snapshot(tmp_path / "model")
    monkeypatch.setenv("CELLGEMMA_MODEL", str(tmp_path / "model"))
    folder = tmp_path / "run"
    folder.mkdir()
    return folder


def _prepare(run, **kwargs):
    options = {"dataset": "tahoe", "matrix": "X", "gene_column": None, "biotype_column": "gene_type",
               "where": ("condition", "selected-group"), "target_sum": 20.0, "assay_matched": False}
    return h5ad.prepare_control(run.parent / "input.h5ad", run, **{**options, **kwargs})


@pytest.mark.parametrize("storage", ["dense", "csr", "csc"])
@pytest.mark.parametrize("location", ["X", "raw.X", "layers/counts"])
def test_count_pipeline_preserves_order_scale_and_provenance(run, storage, location, monkeypatch):
    path = run.parent / "input.h5ad"
    _example(path, storage, location)
    # Force multiple reads, including splits in the middle of sparse rows and columns.
    monkeypatch.setattr(h5ad, "_BLOCK", 2)
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    control, source = _prepare(run, matrix=location, gene_column="symbol" if location != "X" else None)
    doc = json.loads((run / control).read_bytes())
    proof = json.loads((run / source).read_bytes())
    # Two controls contribute 2 counts per panel gene, plus 4 counts from a fourth coding gene.
    # Exclude the noncoding gene and the other two cells before the library total is determined.
    assert doc["genes"] == ["MYC", "TP53", "GAPDH"]
    assert doc["expression"] == pytest.approx([math.log1p(4)] * 3)
    assert proof["selected_cell_count"] == 2 and proof["cell_count"] == 4
    assert proof["coding_gene_count"] == 4 and proof["coding_count_total"] == 10
    assert proof["h5ad_sha256"] == sha == hashlib.sha256(path.read_bytes()).hexdigest()
    assert proof["control_sha256"] == hashlib.sha256((run / control).read_bytes()).hexdigest()
    assert proof["mean_delta_global_sha256"] == cellgemma.read_decoder_mean("tahoe").sha256
    assert "selected-group" not in str(proof) and "row-1" not in str(proof) and str(path) not in str(proof)
    spec = _manifest(run, control_file=control, control_source_file=source)
    with pytest.raises(InputError, match="cell_index"):
        cellgemma.prepare_job(run, spec)
    spec.pop("cell_index")
    with pytest.raises(InputError, match="control_source_file"):
        cellgemma.prepare_job(run, {key: value for key, value in spec.items() if key != "control_source_file"})
    job = cellgemma.prepare_job(run, spec)
    assert job["cell_id"] is None and job["control_assay_matched"] is False
    assert job["baseline"] == pytest.approx([math.log1p(4) + 0.5, 0, math.log1p(4)])
    assert job["control_expression"] == pytest.approx(doc["expression"])
    (run / control).write_bytes((run / control).read_bytes() + b" ")
    with pytest.raises(InputError, match="control_sha256"):
        cellgemma.prepare_job(run, spec)


@pytest.mark.parametrize("storage", ["csr", "csc"])
@pytest.mark.parametrize("block", [1, 3, 5])
def test_sparse_reads_are_bounded_across_empty_and_split_axes(tmp_path, monkeypatch, storage, block):
    values = np.zeros((13, 11), dtype=np.int32)
    values[3, 1:10] = np.arange(1, 10)
    values[1:11, 7] = np.arange(1, 11)
    values[8, 2:6] = 13
    selected = np.arange(len(values)) % 4 != 1
    matrix = getattr(sparse, storage + "_matrix")(values)
    monkeypatch.setattr(h5ad, "_BLOCK", block)
    original = h5py.Dataset.__getitem__

    def bounded_read(self, key):
        assert isinstance(key, slice)
        limit = block + int(self.name == "/indptr")
        assert len(range(*key.indices(len(self)))) <= limit
        return original(self, key)

    with h5py.File(tmp_path / "blocks.h5ad", "w") as group:
        group.attrs["encoding-type"] = storage + "_matrix"
        for key in ("data", "indices", "indptr"):
            group.create_dataset(key, data=getattr(matrix, key), dtype="u8")
        monkeypatch.setattr(h5py.Dataset, "__getitem__", bounded_read)
        result = h5ad._pseudobulk(group, selected, values.shape[1])
    np.testing.assert_array_equal(result, values[selected].sum(axis=0))


@pytest.mark.parametrize("storage", ["csr", "csc"])
@pytest.mark.parametrize("case", ["decrease", "short", "overflow"])
def test_late_sparse_corruption_cannot_publish_partial_counts(run, monkeypatch, storage, case):
    path = run.parent / "input.h5ad"
    _example(path, storage)
    monkeypatch.setattr(h5ad, "_BLOCK", 2)
    with h5py.File(path, "r+") as data:
        pointers = data["X/indptr"]
        if case == "decrease":
            pointers[-2] = pointers[-3] - 1
        else:
            pointers[-1] += -1 if case == "short" else 1
    with pytest.raises(InputError, match="pointers"):
        _prepare(run)
    assert not list(run.iterdir())


@pytest.mark.parametrize("value", [-1, 0.25, float("nan"), float("inf"), 2**53])
def test_invalid_raw_counts_leave_no_output(run, value):
    path = run.parent / "input.h5ad"
    _example(path)
    with h5py.File(path, "r+") as handle:
        handle["X"][0, 0] = value
    with pytest.raises(InputError, match="raw counts"):
        _prepare(run)
    assert not list(run.iterdir())


@pytest.mark.parametrize(("case", "why"), [
    ("missing", "lacks"), ("duplicate", "Duplicate"), ("biotype", "annotation"), ("ensembl", "HGNC"),
    ("categories", "category"), ("no_counts", "empty"), ("empty_panel", "no positive"),
    ("external", "linked"), ("soft", "linked"), ("pointers", "pointers"), ("bounds", "index"),
])
def test_bad_annotations_storage_and_inputs_are_not_silently_repaired(run, case, why):
    path = run.parent / "input.h5ad"
    _example(path, "csr" if case in {"pointers", "bounds"} else "dense")
    with h5py.File(path, "r+") as data:
        if case in {"missing", "duplicate", "ensembl"}:
            data["var/names"][0] = {"missing": "other", "duplicate": "MyC", "ensembl": "ENSG000001.1"}[case]
        elif case == "biotype":
            data["var/gene_type/codes"][0] = -1
        elif case == "categories":
            data["obs/condition/codes"][0] = 2
        elif case in {"no_counts", "empty_panel"}:
            data["X"][:, :4 if case == "no_counts" else 3] = 0
        elif case in {"external", "soft"}:
            del data["X"]
            data["X"] = h5py.ExternalLink("other.h5ad", "X") if case == "external" else h5py.SoftLink("obs")
        elif case == "pointers":
            data["X/indptr"][1] = -1
        elif case == "bounds":
            data["X/indices"][0] = 5
    with pytest.raises(InputError, match=why):
        _prepare(run)
    assert not list(run.iterdir())


@pytest.mark.parametrize("options", [
    {"target_sum": 0}, {"target_sum": -1}, {"target_sum": math.nan}, {"target_sum": math.inf},
    {"where": ("condition", "absent")}, {"gene_column": "missing"}, {"matrix": "layers/missing"},
    {"matrix": "raw.X"}, {"matrix": "unrelated"}, {"dataset": "l1000"},
])
def test_unsupported_options_fail_before_publication(run, options):
    _example(run.parent / "input.h5ad")
    with pytest.raises(InputError):
        _prepare(run, **options)
    assert not list(run.iterdir())


@pytest.mark.parametrize("occupied", ["tahoe.custom.json", "tahoe.custom.source.json"])
def test_custom_control_publication_preserves_existing_files(run, occupied):
    _example(run.parent / "input.h5ad")
    (run / occupied).write_bytes(b"original")
    with pytest.raises(FileExistsError):
        _prepare(run)
    assert list(run.iterdir()) == [run / occupied]
    assert (run / occupied).read_bytes() == b"original"


def test_cli_demands_a_selection_and_returns_run_local_filenames(run, capsys):
    path = run.parent / "input.h5ad"
    _example(path)
    args = ["from-h5ad", str(path), "--dataset", "k562", "--run-dir", str(run),
            "--matrix", "X", "--biotype-column", "gene_type", "--target-sum", "100"]
    with pytest.raises(SystemExit):
        builder.main(args)
    assert not list(run.iterdir())
    capsys.readouterr()
    assert builder.main([*args, "--all-cells", "--assay-matched"]) == 0
    selected = json.loads(capsys.readouterr().out)
    assert selected == {"dataset": "k562", "control_file": "k562.custom.json",
                        "control_source_file": "k562.custom.source.json"}
    proof = json.loads((run / selected["control_source_file"]).read_bytes())
    assert proof["selected_cell_count"] == 4 and proof["assay_matched"] is True
    assert not (run / "cellgemma.json").exists()


def _hgnc_input(run):
    path = run.parent / "input.h5ad"
    _example(path)
    with h5py.File(path, "r+") as handle:
        handle["var/names"][:] = ["ENSG00001.4", "HGNC:2", "tp53", "Extra", "ENSG00005"]
    table = run.parent / "ref.txt"
    table.write_text(
        "symbol\thgnc_id\tlocus_group\tstatus\tensembl_gene_id\n"
        "GAPDH\tHGNC:1\tprotein-coding gene\tApproved\tENSG00001\n"
        "MYC\tHGNC:2\tprotein-coding gene\tApproved\tENSG00002\n"
        "TP53\tHGNC:3\tprotein-coding gene\tApproved\tENSG00003\n"
        "EXTRA\tHGNC:4\tprotein-coding gene\tApproved\tENSG00004\n"
        "EXCLUDED\tHGNC:5\tnon-coding RNA\tApproved\tENSG00005\n",
        encoding="utf-8",
    )
    return table


def test_hgnc_resolution_uses_stable_identifiers_and_records_table_identity(run):
    table = _hgnc_input(run)
    control, source = _prepare(run, hgnc=table, biotype_column=None)
    doc = json.loads((run / control).read_bytes())
    assert doc["genes"] == ["MYC", "TP53", "GAPDH"]
    assert doc["expression"] == pytest.approx([math.log1p(4)] * 3)
    receipt = json.loads((run / source).read_bytes())
    assert receipt["hgnc_sha256"] == hashlib.sha256(table.read_bytes()).hexdigest()
    assert receipt["coding_count_total"] == 10
    assert str(table) not in str(receipt)


@pytest.mark.parametrize("symbol", ["EXTRA_GENE", "EXTRA@"])
def test_off_panel_coding_names_contribute_to_library_total_only(run, symbol):
    table = _hgnc_input(run)
    table.write_text(table.read_text().replace("EXTRA", symbol))
    with h5py.File(run.parent / "input.h5ad", "r+") as handle:
        handle["var/names"][3] = "HGNC:4"
    control, source = _prepare(run, hgnc=table, biotype_column=None)
    doc = json.loads((run / control).read_bytes())
    assert doc["genes"] == ["MYC", "TP53", "GAPDH"]
    assert doc["expression"] == pytest.approx([math.log1p(4)] * 3)
    assert json.loads((run / source).read_bytes())["coding_count_total"] == 10


@pytest.mark.parametrize("case", ["ambiguous", "unassigned", "invalid_header", "conflict", "missing_annotation"])
def test_hgnc_annotation_refuses_ambiguous_or_unsupported_mappings(run, case):
    table = _hgnc_input(run)
    content = table.read_text()
    if case == "ambiguous":
        content += "OTHER\tHGNC:6\tprotein-coding gene\tApproved\tENSG00001\n"
    elif case == "unassigned":
        content = content.replace("Approved\tENSG00001", "Withdrawn\tENSG00001")
    elif case == "invalid_header":
        content = content.replace("ensembl_gene_id", "unknown")
    elif case == "conflict":
        content = content.replace("protein-coding gene", "non-coding RNA")
    table.write_text(content)
    with pytest.raises(InputError, match="HGNC|biotype"):
        _prepare(run, hgnc=table if case != "missing_annotation" else None,
                 biotype_column=None if case == "missing_annotation" else "gene_type")
    assert not list(run.iterdir())


def test_measured_only_preview_preserves_observed_counts_and_never_decodes(run, capsys):
    path = run.parent / "input.h5ad"
    _example(path, "csc")
    with h5py.File(path, "r+") as handle:
        handle["var/names"][0] = "offpanel"
    with pytest.raises(InputError, match="lacks 1 coding genes.*--measured-only"):
        _prepare(run)
    assert not list(run.iterdir())
    args = ["from-h5ad", str(path), "--dataset", "tahoe", "--run-dir", str(run), "--measured-only",
            "--where", "condition", "selected-group", "--matrix", "X", "--biotype-column", "gene_type",
            "--target-sum", "20"]
    with pytest.raises(SystemExit):
        builder.main([*args, "--assay-matched"])
    capsys.readouterr()
    assert builder.main(args) == 0
    logs = capsys.readouterr()
    assert "No expression estimates" in logs.err
    files = json.loads(logs.out)
    assert files["control_file"] == "tahoe.measured.json"
    proof = json.loads((run / files["control_source_file"]).read_bytes())
    assert proof["gene_count"] == 2 and proof["decoder_gene_count"] == 3
    assert proof["coding_count_total"] == 10 and proof["assay_matched"] is False
    spec = _manifest(run, **files)
    spec.pop("cell_index")
    job = cellgemma.prepare_job(run, spec)
    assert job["control_assay_matched"] is False and "2 of 3 decoder genes" in job["control_source_dataset"]
    assert job["genes"] == ["MYC", "TP53"] and "GAPDH" not in job["prompt"]
    assert job["control_expression"] == pytest.approx([math.log1p(4)] * 2)
    assert job["baseline"] == pytest.approx([math.log1p(4) + 0.5, 0])
    payload = {**job, "text": "+MYC -GAPDH", "discarded_token_count": 1,
               "prompt_token_count": 40, "generated_token_count": 9, "ended_with_stop_token": True,
               "genes": [{"symbol": "MYC", "direction": "up", "model_rank": 0,
                          "predicted_expression": 1.0, "predicted_lfc": 1.0}]}
    checked = cellgemma._check_worker_payload(job, payload)
    assert checked["status"] == "partial" and "unmatched" in checked["blocker"]
    assert checked["genes"] == [{"symbol": "MYC", "direction": "up", "model_rank": 0}]
    assert cellgemma._expression_profile(job, checked) == {}


@pytest.mark.parametrize("case", [
    "assay", "mode", "count", "h5ad", "control", "mean", "pair", "reorder", "unknown", "no_source",
])
def test_measured_preview_is_bound_to_its_scope_panel_and_source(run, case):
    path = run.parent / "input.h5ad"
    _example(path)
    with h5py.File(path, "r+") as handle:
        handle["var/names"][0] = "offpanel"
    control, source = _prepare(run, measured_only=True)
    spec = _manifest(run, control_file=control, control_source_file=source)
    spec.pop("cell_index")
    proof = json.loads((run / source).read_bytes())
    if case == "assay":
        proof["assay_matched"] = True
    elif case == "mode":
        proof["measured_only"] = False
    elif case == "count":
        proof["decoder_gene_count"] = 2
    elif case in {"h5ad", "control", "mean"}:
        del proof[{"h5ad": "h5ad_sha256", "control": "control_sha256", "mean": "mean_delta_global_sha256"}[case]]
    elif case == "pair":
        spec["control_source_file"] = "other.json"
        (run / "other.json").write_bytes((run / source).read_bytes())
    elif case == "no_source":
        spec.pop("control_source_file")
    else:
        panel = json.loads((run / control).read_bytes())
        panel["genes"] = ["TP53", "MYC"] if case == "reorder" else ["MYC", "OFFPANEL"]
        (run / control).write_text(json.dumps(panel))
        proof["control_sha256"] = hashlib.sha256((run / control).read_bytes()).hexdigest()
    (run / source).write_text(json.dumps(proof))
    with pytest.raises(InputError, match="measured-only|control_source_file"):
        cellgemma.prepare_job(run, spec)


def test_measured_preview_cannot_be_marked_matched_or_fabricate_overlap(run):
    path = run.parent / "input.h5ad"
    _example(path)
    with pytest.raises(InputError, match="cannot be marked"):
        _prepare(run, measured_only=True, assay_matched=True)
    with h5py.File(path, "r+") as handle:
        handle["var/names"][:3] = ["OTHER1", "OTHER2", "OTHER3"]
    with pytest.raises(InputError, match="no measured coding genes"):
        _prepare(run, measured_only=True)
    assert not list(run.iterdir())


@pytest.mark.parametrize("field", [
    "assay_matched", "source_dataset", "control_sha256", "mean_delta_global_sha256", "h5ad_sha256", "decoder_gene_count",
])
def test_full_import_cannot_drop_provenance_or_implicitly_enable_estimates(run, field):
    _example(run.parent / "input.h5ad")
    control, source = _prepare(run)
    spec = _manifest(run, control_file=control, control_source_file=source)
    spec.pop("cell_index")
    proof = json.loads((run / source).read_bytes())
    del proof[field]
    (run / source).write_text(json.dumps(proof))
    with pytest.raises(InputError, match="H5AD custom control"):
        cellgemma.prepare_job(run, spec)


def _nullable(group, key, encoding, values, mask):
    part = group.create_group(key)
    part.attrs["encoding-type"] = encoding
    dtype = h5py.string_dtype() if encoding == "nullable-string-array" else None
    part.create_dataset("values", data=values, dtype=dtype)
    part.create_dataset("mask", data=mask, dtype=bool)
    return part


@pytest.mark.parametrize(("encoding", "values", "condition"), [
    ("nullable-string-array", ["0", "0", "0", "00"], "0"),
    ("nullable-string-array", ["control", "control", "control", "CONTROL"], "control"),
    ("nullable-boolean", [False, False, False, True], "false"),
    ("nullable-boolean", [True, True, True, False], "TRUE"),
    ("nullable-integer", [0, 0, 0, 1], "0"),
    ("nullable-integer", [-3, -3, -3, 7], "-3"),
])
def test_nullable_annotations_are_typed_and_ignore_masked_placeholders(run, monkeypatch, encoding, values, condition):
    path = run.parent / "input.h5ad"
    _example(path)
    monkeypatch.setattr(h5ad, "_ANNOTATION_BLOCK", 1)
    with h5py.File(path, "r+") as data:
        obs, var = data["obs"], data["var"]
        obs.attrs["_index"] = "observation_ids"
        var.attrs["_index"] = "feature_ids"
        _nullable(obs, "observation_ids", "nullable-string-array", ["s1", "s2", "s3", "s4"], [False] * 4)
        _nullable(var, "feature_ids", "nullable-string-array", var["symbol"].asstr()[:], [False] * 5)
        _nullable(obs, "cohort", encoding, values, [False, True, False, False])
    control, source = _prepare(run, where=("cohort", condition))
    report = json.loads((run / source).read_bytes())
    assert report["selected_cell_count"] == 2 and report["coding_count_total"] == 10
    assert json.loads((run / control).read_bytes())["expression"] == pytest.approx([math.log1p(4)] * 3)


@pytest.mark.parametrize(("labels", "key"), [
    ([1, 10], "10"), ([False, True], "true"), ([0, 2**63 + 5], str(2**63 + 5)),
])
def test_numeric_and_boolean_categories_skip_negative_one_codes(run, monkeypatch, labels, key):
    path = run.parent / "input.h5ad"
    _example(path)
    monkeypatch.setattr(h5ad, "_ANNOTATION_BLOCK", 2)
    with h5py.File(path, "r+") as data:
        dtype = "u8" if key == str(2**63 + 5) else None
        cat = data["obs"].create_group("cohort")
        cat.attrs["encoding-type"] = "categorical"
        cat.create_dataset("codes", data=[1, -1, 1, 0], dtype="i1")
        cat.create_dataset("categories", data=labels, dtype=dtype)
    _, source = _prepare(run, where=("cohort", key))
    report = json.loads((run / source).read_bytes())
    assert report["selected_cell_count"] == 2 and report["coding_count_total"] == 10


@pytest.mark.parametrize(("values", "condition", "why"), [
    ([True, False, True, False], "1", "boolean"),
    ([0, 1, 0, 1], "00", "integer"),
    ([0, 1, 0, 1], "0.0", "integer"),
    ([0, 1, 0, 1], str(2**63), "range"),
    ([0.0, 1.5, 0.0, 1.5], "0", "observation"),
])
def test_selector_does_not_coerce_between_types(run, values, condition, why):
    path = run.parent / "input.h5ad"
    _example(path)
    with h5py.File(path, "r+") as data:
        data["obs"].create_dataset("cohort", data=values)
    with pytest.raises(InputError, match=why):
        _prepare(run, where=("cohort", condition))
    assert not list(run.iterdir())


@pytest.mark.parametrize("case", [
    "no-mask", "short-mask", "non-boolean", "link-mask", "unknown", "type", "masked-gene", "masked-biotype",
])
def test_nullable_corruption_does_not_publish_any_files(run, case):
    path = run.parent / "input.h5ad"
    _example(path)
    with h5py.File(path, "r+") as data:
        col = _nullable(data["obs"], "cohort", "nullable-integer", [0, 1, 0, 1], [False] * 4)
        if case in ("no-mask", "short-mask", "non-boolean", "link-mask"):
            del col["mask"]
            if case == "short-mask":
                col.create_dataset("mask", data=[False] * 3)
            if case == "non-boolean":
                col.create_dataset("mask", data=[0] * 4)
            if case == "link-mask":
                col["mask"] = h5py.ExternalLink("outside.h5ad", "mask")
        elif case in ("type", "unknown"):
            col.attrs["encoding-type"] = "nullable-boolean" if case == "type" else "unsupported"
        elif case == "masked-gene":
            _nullable(data["var"], "label", "nullable-string-array", data["var/symbol"].asstr()[:],
                      [True, False, False, False, False])
        elif case == "masked-biotype":
            _nullable(data["var"], "biotype", "nullable-string-array", ["protein_coding"] * 5,
                      [True, False, False, False, False])
    with pytest.raises(InputError):
        _prepare(run, where=("cohort", "0"), gene_column="label" if case == "masked-gene" else None,
                 biotype_column="biotype" if case == "masked-biotype" else "gene_type")
    assert not list(run.iterdir())
