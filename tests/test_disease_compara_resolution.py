"""Offline regression cases for a symbol returning multiple Compara trees."""

from http.client import HTTPException

import pytest

from rfproteina.disease import screen_board
from rfproteina.disease.research import LookupMissError
from rfproteina.disease.target_liability import _paralog_record

_ACCESSION = "Q0ZZZ0"
_SYMBOL = "TESTQUERY"
_QUERY = "ENSG99999999991"
_OTHER = "ENSG99999999992"
_FIRST = "ENSG99999999993"
_SECOND = "ENSG99999999994"
_LOOKUP = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{_SYMBOL}?content-type=application/json"
_GENE = {"db_type": "core", "object_type": "Gene", "species": "homo_sapiens", "display_name": _SYMBOL, "id": _QUERY}
_SINGLETON = {
    "state": "untested",
    "blocker": "cluster_singleton_not_evidence",
    "measurement": 0,
    "cluster": f"UniRef50_{_ACCESSION}",
    "paralogs": [],
    "method": "uniref50_cluster_human_members",
    "units": "human_cluster_members",
}


def _pair(source, target, left, right):
    return {"source": {"id": source, "perc_id": left}, "target": {"id": target, "perc_id": right}}


def _trees():
    return [
        {"id": _OTHER, "homologies": []},
        {"id": _QUERY, "homologies": [_pair(_QUERY, _FIRST, 41, 60), _pair(_QUERY, _SECOND, 72.5, 32)]},
    ]


def _record(trees, resolution, limit=72.5):
    calls = []

    def read(url):
        if "uniref/search" in url:
            return {"results": [{"id": _SINGLETON["cluster"]}]}
        if "fields=accession,gene_names" in url:
            return {"results": [{"primaryAccession": _ACCESSION}]}
        if "fields=gene_primary" in url:
            calls.append("symbol")
            return {"results": [{"genes": [{"geneName": {"value": _SYMBOL}}]}]}
        if f"/homology/symbol/homo_sapiens/{_SYMBOL}?" in url:
            calls.append("homology")
            return {"data": trees}
        assert url == _LOOKUP
        calls.append("resolve")
        if isinstance(resolution, Exception):
            raise resolution
        return resolution

    result = _paralog_record(_ACCESSION, read, limit)
    expected = [] if limit is None else ["symbol", "homology"]
    if limit is not None and len(trees) > 1:
        expected.append("resolve")
    assert calls == expected
    return result


@pytest.mark.parametrize("reverse", [False, True])
def test_only_the_resolved_tree_contributes_to_the_count_and_maximum(reverse):
    trees = _trees()
    if reverse:
        trees.reverse()
    record = _record(trees, _GENE)
    assert record["compara_examined"] == record["compara_scored"] == 2
    assert record["method"] == "ensembl_compara_paralogues_identity"
    assert record["units"] == "percent_identity"
    assert record["measurement"] == record["threshold"] == 72.5
    assert record["closest_paralog"] == _SECOND
    assert record["state"] == "hit" and record["blocker"] is None


def test_stronger_score_in_an_unrelated_tree_is_ignored():
    trees = _trees()
    trees[0]["homologies"] = [_pair(_OTHER, _FIRST, 99.0, 98.0)]
    result = _record(trees, _GENE, limit=80)
    assert result["state"] == "clear" and result["measurement"] == 72.5
    assert result["compara_examined"] == result["compara_scored"] == 2


@pytest.mark.parametrize("resolution", [
    None, [], {}, {k: v for k, v in _GENE.items() if k != "id"},
    {**_GENE, "display_name": "DIFFERENT"},
    {**_GENE, "display_name": _SYMBOL.lower()},
    {**_GENE, "species": "other_species"},
    {**_GENE, "object_type": "Transcript"},
    {**_GENE, "db_type": "otherfeatures"},
    LookupMissError("missing symbol"), OSError("unavailable"), ValueError("invalid JSON"), HTTPException("error"),
])
def test_invalid_or_unavailable_mapping_keeps_singleton_unresolved(resolution):
    assert _record(_trees(), resolution) == {**_SINGLETON, "compara_blocker": "compara_gene_ambiguous"}


@pytest.mark.parametrize("identifier", [
    "ENSG9999999999", "ENSG999999999991", "ENSG9999999999X", "ENST99999999991", _QUERY + ".1", _QUERY.lower(),
])
def test_an_invalid_gene_identifier_is_rejected_even_when_a_tree_matches(identifier):
    trees = _trees()
    trees[1] = {"id": identifier, "homologies": []}
    result = _record(trees, {**_GENE, "id": identifier})
    assert result == {**_SINGLETON, "compara_blocker": "compara_gene_ambiguous"}


@pytest.mark.parametrize("problem", ["duplicate", "absent", "conflicting_source", "missing_id", "missing_source"])
def test_mapping_requires_one_tree_and_consistent_source_ids(problem):
    trees = _trees()
    if problem == "duplicate":
        trees[0]["id"] = _QUERY
    elif problem == "absent":
        trees[1]["id"] = _FIRST
    elif problem == "missing_id":
        del trees[1]["homologies"][1]["source"]["id"]
    elif problem == "missing_source":
        del trees[1]["homologies"][1]["source"]
    else:
        trees[1]["homologies"][0]["source"]["id"] = _OTHER
    assert _record(trees, _GENE) == {**_SINGLETON, "compara_blocker": "compara_gene_ambiguous"}


def test_malformed_selected_tree_does_not_clear_the_singleton():
    trees = _trees()
    trees[1]["homologies"] = None
    assert _record(trees, _GENE) == {**_SINGLETON, "compara_blocker": "compara_gene_ambiguous"}


def test_board_explains_an_unresolved_match_only_when_present():
    record = _record(_trees(), LookupMissError("missing symbol"))
    assert "--paralog-identity-max" not in "".join(screen_board._todo("paralog", record))
    details = "".join(screen_board._detail_lines("paralog", record))
    assert "could not verify a unique match" in details and "Ensembl ID" in details
    assert "compara_gene_ambiguous" not in details
    assert "unique match" not in "".join(screen_board._detail_lines("paralog", _SINGLETON))


def test_single_tree_without_a_tree_id_still_uses_the_original_reader():
    result = _record([{"homologies": [_pair(_QUERY, _FIRST, 42, 80)]}], None)
    assert result["state"] == "hit" and result["measurement"] == 80
    assert result["closest_paralog"] == _FIRST


def test_unset_limit_skips_symbol_homology_and_resolution():
    assert _record(_trees(), None, limit=None) == _SINGLETON
