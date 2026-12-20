"""Exercise the public archive download routes without contacting live services."""

import json
from io import BytesIO
from pathlib import Path
from urllib.error import HTTPError

import pytest
from biotite.structure.io.pdbx import (
    BinaryCIFBlock,
    BinaryCIFCategory,
    BinaryCIFColumn,
    BinaryCIFFile,
    CIFFile,
)

from rfproteina.disease import sources
from rfproteina.disease.sources import fetch_structure_cif, options_from_rcsb
from rfproteina.disease.structure_csv import csv_structure_options
from rfproteina.disease.structures import download_selected


def _model(block_id: str, entry_id: str) -> bytes:
    file = BinaryCIFFile()
    file[block_id] = block = BinaryCIFBlock()
    block["entry"] = BinaryCIFCategory({"id": [entry_id]})
    block["atom_site"] = BinaryCIFCategory({"id": [1, 2, 3]})
    block["test_metadata"] = BinaryCIFCategory({"note": BinaryCIFColumn(["two words", "", ""], mask=[0, 1, 2])})
    output = BytesIO()
    file.write(output)
    return output.getvalue()


@pytest.mark.parametrize("entry", ["AF_AFP20930F10", "MA_MATEST01"])
def test_mixed_search_download_preserves_exact_entry_and_categories(tmp_path: Path, entry: str) -> None:
    rows = options_from_rcsb(
        {"result_set": [{"identifier": "4PCW_1"}, {"identifier": entry + "_1", "predicted": True}]},
        accession="P20930",
        group="protein",
    )
    files = {
        "https://files.rcsb.org/download/4PCW.cif": b"data_4PCW\n#\n",
        f"https://models.rcsb.org/{entry}.bcif": _model(entry, entry),
    }
    output = download_selected(rows, tmp_path, lambda row: fetch_structure_cif(row, read=files.pop))
    assert not files
    assert output[0].read_bytes() == b"data_4PCW\n#\n"
    assert output[1].name == f"protein_{entry}_1.cif"
    model = CIFFile.read(output[1])
    assert model[entry]["entry"]["id"].as_item() == entry
    assert model[entry]["atom_site"].row_count == 3
    assert model[entry]["test_metadata"]["note"].as_array(str).tolist() == ["two words", ".", "?"]
    assert json.loads(output[1].with_suffix(".source.json").read_text())["entry_id"] == entry


def test_imports_keep_rcsb_model_ids_and_fall_back_only_to_the_same_fragment(tmp_path: Path, monkeypatch) -> None:
    path = tmp_path / "ids.csv"
    path.write_text("ID\naf_afp20930f10\nma_matest01\nAF-P20930-F10\nAF-P00533-4-F1\n")
    rows = csv_structure_options(path)
    assert [row.entry_id for row in rows] == ["AF_AFP20930F10", "MA_MATEST01", "AF-P20930-F10", "AF-P00533-4-F1"]
    assert all(row.source == "rcsb" and row.predicted for row in rows[:2])

    requests = []

    def absent(request, timeout):
        requests.append(request.full_url)
        raise HTTPError(request.full_url, 404, "Not Found", {}, None)

    monkeypatch.setattr(sources, "urlopen", absent)
    files = {"https://models.rcsb.org/AF_AFP20930F10.bcif": _model("AF_AFP20930F10", "AF_AFP20930F10")}
    assert fetch_structure_cif(rows[2], read=files.pop).startswith(b"data_AF_AFP20930F10")
    assert requests == ["https://alphafold.ebi.ac.uk/api/prediction/P20930"]
    assert not files
    with pytest.raises(HTTPError):
        fetch_structure_cif(rows[3], read=files.pop)
    assert requests[1:] == ["https://alphafold.ebi.ac.uk/api/prediction/P00533"]


def test_bad_model_responses_never_replace_existing_files(tmp_path: Path) -> None:
    entry = "AF_AFP20930F10"
    other = "AF_AFP20930F1"
    rows = options_from_rcsb({"result_set": [{"identifier": entry + "_1"}]}, accession="P20930", group="protein")
    dest = tmp_path / f"protein_{entry}_1.cif"
    dest.write_bytes(b"existing")
    for data in (b"", b"<html>error</html>", _model(other, other), _model(entry, other)):
        with pytest.raises(ValueError, match=entry):
            download_selected(rows, tmp_path, lambda row, raw=data: fetch_structure_cif(row, read=lambda _: raw))
        assert dest.read_bytes() == b"existing"
        assert not dest.with_suffix(".source.json").exists()


def test_missing_download_does_not_block_later_files_or_return_partial_success(tmp_path: Path) -> None:
    rows = options_from_rcsb(
        {"result_set": [{"identifier": "1ABC_1"}, {"identifier": "4PCW_1"}]}, accession="", group="protein"
    )

    def fetch(row):
        if row.entry_id == "1ABC":
            raise HTTPError("https://example.org", 404, "Not Found", {}, None)
        return b"data_4PCW\n#\n"

    with pytest.raises(ValueError, match=r"1ABC chain 1 .*HTTP 404.*Saved 1 of 2"):
        download_selected(rows, tmp_path, fetch)
    assert not (tmp_path / "protein_1ABC_1.cif").exists()
    assert (tmp_path / "protein_4PCW_1.cif").read_bytes() == b"data_4PCW\n#\n"
