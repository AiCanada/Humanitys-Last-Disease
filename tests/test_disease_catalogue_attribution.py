"""MCP attribution covers every active and historical catalogue entry."""

import json
from urllib.parse import urlsplit

from rfproteina.disease import catalogue_attribution, catalogue_methods
from rfproteina.disease.catalogue_attribution import get_catalogue_attribution
from tests.helpers import PROJECT_ROOT


def test_every_catalogue_method_has_source_backed_json_attribution():
    assert set(catalogue_attribution._ATTRIBUTIONS) == set(catalogue_methods.HISTORY_BY_KEY)
    credits = (PROJECT_ROOT / "CITATIONS.md").read_text(encoding="utf-8")
    for method in catalogue_methods.HISTORY_BY_KEY:
        record = get_catalogue_attribution(method)
        assert record is not None
        assert set(record) == {"licence", "scope", "source", "citations"}
        assert record["licence"] and record["scope"]
        assert json.loads(json.dumps(record)) == record
        assert record["citations"]
        assert all(cite["label"] and set(cite) == {"label", "url"} for cite in record["citations"])
        for url in [record["source"], *(cite["url"] for cite in record["citations"])]:
            assert urlsplit(url).scheme == "https" and urlsplit(url).hostname
            assert url in credits, (method, url)


def test_attribution_is_scoped_to_the_actual_asset():
    model = get_catalogue_attribution("cellgemma")
    assert model["licence"] == "Apache-2.0"
    assert "model weights" in model["scope"] and "external control" in model["scope"]
    assert model["citations"][0]["url"].endswith("/cellgemma-report.pdf")
    assert "repository" in get_catalogue_attribution("biogen_solubility")["licence"]
    assert "depositor" in get_catalogue_attribution("tox21_interference")["licence"]
    assert len(get_catalogue_attribution("dssp4")["citations"]) == 2
    assert get_catalogue_attribution("unregistered") is None


def test_each_lookup_owns_its_nested_citations():
    record = get_catalogue_attribution("cellgemma")
    record["citations"][0]["label"] = "Changed by caller"
    record["citations"].clear()
    record["licence"] = "Changed by caller"
    fresh = get_catalogue_attribution("cellgemma")
    assert fresh["licence"] == "Apache-2.0"
    assert fresh["citations"][0]["label"].startswith("Wang et al.")
