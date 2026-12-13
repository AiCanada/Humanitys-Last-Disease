"""First-column import uses only local CSV data and never resolves an identifier."""

from pathlib import Path

import pytest

from rfproteina.disease.structure_csv import read_structure_ids


def test_read_structure_ids_handles_spreadsheets_and_preserves_first_occurrence(tmp_path: Path) -> None:
    path = tmp_path / "structures.CsV"
    path.write_bytes(
        (
            '\r\n"Structure ID",Notes\r\n'
            '" 1ycr ","comma, quote ""and""\r\nnewline"\r\n'
            "af-p00533-4-f2,2TCI\r\n"
            "  \r\n"
            "P00533-4,=1+1\r\n"
            "PDB_00001ycr\r\n"
            "a0ab40d056,untouched\r\n"
            "pdb_1234abCd\r\n"
            "AF-P00533-4-F2\r\n"
            "P00533-4\r\n"
            "1YCR\r\n"
        ).encode("utf-8-sig")
    )
    assert read_structure_ids(path) == ("1YCR", "AF-P00533-4-F2", "P00533-4", "A0AB40D056", "PDB_1234ABCD")


@pytest.mark.parametrize(
    "header",
    ["", "ID", "identifier", "Structure_ID", "PDB ID", "pdb_code", "AlphaFold-ID", "UniProt ID", "UniProt accession"],
)
def test_optional_header(tmp_path: Path, header: str) -> None:
    path = tmp_path / "ids.csv"
    path.write_text(f"{header}\n3io4\nP00533\naf-p00533-f1\n", encoding="utf-8")
    assert read_structure_ids(path) == ("3IO4", "P00533", "AF-P00533-F1")


@pytest.mark.parametrize("first", ["-ID", "unrecognized header", "=PDB", "https://example.org/1YCR"])
def test_invalid_first_record_is_not_a_header(tmp_path: Path, first: str) -> None:
    path = tmp_path / "ids.csv"
    path.write_text(f"{first}\n1YCR\n", encoding="utf-8")
    with pytest.raises(ValueError, match="row 1"):
        read_structure_ids(path)


@pytest.mark.parametrize(
    "invalid",
    [
        "https://example.org/1YCR",
        "../1YCR",
        r"C:\structures\1YCR.cif",
        "1YCR.pdb",
        "=1YCR",
        "+1YCR",
        "-1YCR",
        "@1YCR",
        "P00533-",
        "P00533-2-F1",
        "AF-P00533-F",
        "PDB_1234",
        "ABCD",
        "1YCR_A",
        "ID",
        "1YCR\x00",
        "",
    ],
)
def test_invalid_first_column_rejects_entire_file_at_physical_row(tmp_path: Path, invalid: str) -> None:
    path = tmp_path / "ids.csv"
    path.write_text(f'ID,notes\n1YCR,"two\nlines"\n\n{invalid},2TCI\n', encoding="utf-8")
    with pytest.raises(ValueError, match="row 5"):
        read_structure_ids(path)


@pytest.mark.parametrize("data", ["", " \n\n", "Structure ID,other\n\n"])
def test_no_ids(tmp_path: Path, data: str) -> None:
    path = tmp_path / "ids.csv"
    path.write_text(data, encoding="utf-8")
    with pytest.raises(ValueError, match="no structure IDs"):
        read_structure_ids(path)


def test_bad_file_or_csv(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match=r"\.csv"):
        read_structure_ids(tmp_path / "ids.txt")
    path = tmp_path / "ids.csv"
    with pytest.raises(ValueError, match="Cannot read"):
        read_structure_ids(path)
    path.write_bytes(b"ID\n1YCR\n\xff")
    with pytest.raises(ValueError, match="UTF-8"):
        read_structure_ids(path)
    path.write_text('ID\n1YCR\n"2TCI,unclosed\nmore\n', encoding="utf-8")
    with pytest.raises(ValueError, match="Malformed CSV row 3"):
        read_structure_ids(path)
