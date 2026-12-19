"""First-column import uses only local CSV data and never resolves an identifier."""

from pathlib import Path

import pytest

from rfproteina.disease.sources import gene_search_names, structures_for_gene
from rfproteina.disease.structure_csv import (
    csv_structure_options,
    expand_gene_options,
    merge_imported_options,
    read_structure_ids,
)
from rfproteina.disease.structures import StructureOption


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
    [
        "",
        "ID",
        "identifier",
        "Structure_ID",
        "PDB ID",
        "pdb_code",
        "AlphaFold-ID",
        "UniProt ID",
        "UniProt accession",
        "Gene ID",
    ],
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
        "A",
        "invalid",
        "not an id",
        "IL--17A",
        "IL17A-",
        "IL\t17A",
        '"IL\n17A"',
        "1 YCR",
        "P00 533",
        "Gene ID",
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


def test_reading_gene_ids_stays_local(tmp_path: Path) -> None:
    path = tmp_path / "ids.csv"
    path.write_text("Gene ID\nIL17A\nIL-17A\nIL 17A\n1YCR\n", encoding="utf-8")
    assert read_structure_ids(path) == ("IL17A", "IL-17A", "1YCR")
    rows = csv_structure_options(path)
    assert [(row.entry_id, row.source) for row in rows] == [
        ("IL17A", "gene"),
        ("IL-17A", "gene"),
        ("1YCR", "rcsb"),
    ]


@pytest.mark.parametrize("header", ["Gene", "Gene ID", "gene_symbol", "HGNC"])
def test_gene_header_disambiguates_letter_only_symbols(tmp_path: Path, header: str) -> None:
    path = tmp_path / "ids.csv"
    path.write_text(f"{header}\negfr\nEGFR\n1ycr\nP00533\n", encoding="utf-8")
    rows = csv_structure_options(path)
    assert [(row.entry_id, row.source) for row in rows] == [
        ("EGFR", "gene"),
        ("1YCR", "rcsb"),
        ("AF-P00533-F1", "alphafold"),
    ]


def test_mixed_ids_work_without_a_header(tmp_path: Path) -> None:
    path = tmp_path / "ids.csv"
    path.write_text("il17a\n1ycr\nAF-P00533-F1\n", encoding="utf-8")
    assert read_structure_ids(path) == ("IL17A", "1YCR", "AF-P00533-F1")


def test_hyphenated_gene_is_also_asked_without_the_hyphen() -> None:
    assert gene_search_names("IL-17A") == ("IL-17A", "IL17A")
    assert gene_search_names("IL17A") == ("IL17A",)
    assert gene_search_names("AF-P00533-F") == ()
    assert gene_search_names("IL17A-") == ()


def test_aliases_share_metadata_and_keep_distinct_chains() -> None:
    queries, lookups = [], []

    def post(url, query):
        queries.append(query["query"]["parameters"]["value"])
        return {"result_set": [{"identifier": "1ABC_A"}, {"identifier": "1ABC_a"}]}

    def get(url):
        lookups.append(url)
        return {"struct": {"title": "Example"}}

    rows = structures_for_gene("IL-17A", post=post, get=get)
    assert queries == ["IL-17A", "IL17A"]
    assert len(lookups) == 1
    assert [row.chain for row in rows] == ["A", "a"]


def _gene(symbol: str) -> StructureOption:
    return StructureOption(
        group="gene",
        accession=symbol,
        entry_id=symbol,
        chain="",
        title=f"Gene {symbol}",
        predicted=False,
        source="gene",
        methodology_known=False,
    )


def _deposit(entry: str, chain: str) -> StructureOption:
    return StructureOption(
        group="gene",
        accession="Q16552",
        entry_id=entry,
        chain=chain,
        title="IL-17A",
        predicted=False,
        source="rcsb",
    )


def test_a_gene_id_downloads_each_deposited_structure() -> None:
    rows = expand_gene_options(
        [_gene("IL17A")],
        lambda symbol: [_deposit("4HSA", "A"), _deposit("4HSA", "B")] if symbol == "IL17A" else [],
    )
    assert [(row.entry_id, row.chain) for row in rows] == [("4HSA", "A"), ("4HSA", "B")]


def test_a_gene_with_no_deposited_structure_is_reported() -> None:
    with pytest.raises(ValueError, match="IL17A"):
        expand_gene_options([_gene("IL17A")], lambda symbol: [])


def test_duplicate_imports_check_existing_rows_and_preserve_metadata() -> None:
    existing = _deposit("1ABC", "A")
    other = _deposit("1ABC", "a")
    untouched = _deposit("2XYZ", "B")
    imported = expand_gene_options(
        [_gene("IL17A"), _deposit("1ABC", "A")],
        lambda symbol: [_deposit("1abc", "A"), other],
    )
    assert len(imported) == 2
    rows, checked = merge_imported_options([existing, untouched], imported)
    assert rows == [other, existing, untouched]
    assert checked == {existing, other}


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
