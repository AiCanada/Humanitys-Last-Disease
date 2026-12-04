"""Exercise a second fielded PubMed search against retained and rejected identity terms."""

import json
from urllib.parse import parse_qs, urlsplit

import pytest

from rfproteina.disease import hotspot_sources as sources


def _run(*, initial=("31", "17"), found=("31", "17"), alternate="same", fault=None, total=None):
    accession = "P01315" if alternate == "uniprot" else "Q6PKG0"
    organism, taxon = ("Sus scrofa", 9823) if alternate == "uniprot" else ("Homo sapiens", 9606)
    source = {"ncbi_scientific_name": organism, "ncbi_taxonomy_id": taxon, "ncbi_common_names": ["human"]}
    if alternate != "uniprot":
        source["rcsb_gene_name"] = [{"value": "LARP1"}]
    entity = {
        "rcsb_entity_source_organism": [source], "rcsb_polymer_entity": {"pdbx_description": "Construct label"},
        "rcsb_polymer_entity_align": [{
            "provenance_source": "SIFTS", "reference_database_name": "UniProt",
            "reference_database_accession": accession, "aligned_regions": [{"ref_beg_seq_id": 1, "length": 20}],
        }],
    }
    original = sources._entity_query(entity, ("A",))
    interaction = '("binding"[Title/Abstract] OR "interface"[Title/Abstract] OR "interaction"[Title/Abstract])'
    translated = f'"LARP1"[Title/Abstract] AND "{organism}"[All Fields] AND {interaction}'
    calls = []

    def read(url, accept):
        calls.append(url)
        if url.startswith("https://rest.uniprot.org/"):
            return json.dumps({
                "primaryAccession": accession if fault != "accession" else "MISMATCH",
                "entryType": "UniProtKB reviewed (Swiss-Prot)" if fault != "unreviewed" else "unreviewed",
                "organism": {"taxonId": taxon if fault != "organism" else 10090},
                "proteinDescription": {"recommendedName": {"fullName": {"value": "Insulin"}}},
            }).encode()
        term, = parse_qs(urlsplit(url).query)["term"]
        first = term == original.query
        if not first and fault == "outage":
            raise TimeoutError()
        ids = initial if first else found
        page = {
            "count": str(len(ids) if total is None else total), "retmax": str(len(ids)), "retstart": "0",
            "idlist": list(ids),
            "querytranslation": translated if first else (term if fault != "translation" else '"binding"[tiab]'),
        }
        if first or fault == "second_warning":
            dropped = [f'"{accession}"[All Fields]', '"Construct label"[tiab]']
            if fault == "species":
                dropped.append(f'"{organism}"[All Fields]')
            page["warninglist"] = {"quotedphrasesnotfound": dropped, "outputmessages": [] if ids else ["No items found."]}
        return json.dumps({"esearchresult": page}).encode()

    return original, sources._protein_search_page(original, entity, read), calls


def test_followup_reproduces_ordered_search_and_exposes_both_queries():
    original, (search, count, ids, problems), calls = _run()
    assert len(calls) == 2 and count == 2 and ids == ["31", "17"] and not problems
    assert search.query != original.query and search.initial_query == original.query and search.initial_matched == 2
    assert search.recovery and "LARP1" in search.query and "Construct label" not in search.query


def test_confirmation_preserves_total_and_bounded_window_for_a_larger_result():
    page = tuple(str(n) for n in range(101, 101 + sources._PROTEIN_SEARCH_LIMIT))
    original, (search, count, ids, issues), calls = _run(initial=page, found=page, total=62)
    assert search.initial_query == original.query and len(calls) == 2
    assert count == search.initial_matched == 62 and ids == list(page)
    assert issues == [f"The PubMed search returned the first {len(page)} of 62 matching records"]


@pytest.mark.parametrize(("fault", "found"), [
    ("translation", ("31", "17")), ("outage", ("31", "17")), ("second_warning", ("31", "17")),
    ("species", ("31", "17")), (None, ("17", "31")), (None, ("31",)),
])
def test_unconfirmed_result_keeps_the_original_ids_and_warning(fault, found):
    original, (search, count, ids, problems), _ = _run(fault=fault, found=found)
    assert search == original and count == 2 and ids == ["31", "17"] and problems == [sources._QUERY_PROBLEM]


@pytest.mark.parametrize(("method", "token", "requests"), [
    ("human", '"Humans"[MeSH Terms]', 2), ("uniprot", '"Insulin"[Title/Abstract]', 3),
])
def test_empty_query_recovers_via_verified_names_and_keeps_the_original_count(method, token, requests):
    original, (search, count, ids, problems), calls = _run(initial=(), alternate=method)
    assert len(calls) == requests and token in search.query and search.initial_query == original.query
    assert search.initial_matched == 0 and count == 2 and len(ids) == 2 and not problems


@pytest.mark.parametrize("fault", ["accession", "organism", "unreviewed"])
def test_name_from_different_or_unreviewed_uniprot_record_cannot_launch_a_followup(fault):
    original, (search, count, ids, problems), calls = _run(initial=(), alternate="uniprot", fault=fault)
    assert len(calls) == 2 and search == original and count == 0 and not ids and problems == [sources._QUERY_PROBLEM]
