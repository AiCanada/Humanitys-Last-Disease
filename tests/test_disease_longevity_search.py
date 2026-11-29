"""The new landing mode uses only curated lookups before the common picker."""

import json

import pytest

from rfproteina.disease import cli, ui
from rfproteina.disease.longevity import (
    LONGEVITY_ACCESSIONS,
    LONGEVITY_MIN_POLYMER_LENGTH,
    LONGEVITY_ROWS_PER_TARGET,
    LONGEVITY_SEARCH_ACTION,
    LONGEVITY_SEARCH_LABEL,
    search_longevity_structures,
)
from rfproteina.disease.sources import RCSB_SEARCH_URL, UNIPROT_ATTRIBUTE, entry_url
from rfproteina.disease.trace import search_trace
from tests.helpers.disease import block_live_calls, refuse_prompt

_IDS = {"Q96EB6": "4I5I", "P42345": "5H64", "O43524": "2UZK"}


def _post(posted):
    def return_panels(url, payload):
        assert url == RCSB_SEARCH_URL, "longevity must never query the disease ontology"
        options = payload["request_options"]
        assert options["paginate"]["rows"] == LONGEVITY_ROWS_PER_TARGET
        assert options["results_content_type"] == ["experimental"]
        assert payload["return_type"] == "polymer_entity"
        assert payload["query"]["logical_operator"] == "and"
        match, length = payload["query"]["nodes"]
        assert length["parameters"] == {
            "attribute": "entity_poly.rcsb_sample_sequence_length",
            "operator": "greater_or_equal",
            "value": LONGEVITY_MIN_POLYMER_LENGTH,
        }
        query = match["parameters"]
        assert query["attribute"] == UNIPROT_ATTRIBUTE
        assert query["operator"] == "exact_match"
        posted.append(query["value"])
        entry = _IDS.get(query["value"])
        return {"result_set": [{"identifier": f"{entry}_1"}]} if entry else {"result_set": []}

    return return_panels


def _get(url):
    assert url in {entry_url(value) for value in _IDS.values()}
    info = {"structure_determination_methodology": "experimental"}
    if url == entry_url("2UZK"):
        info["polymer_entity_count_DNA"] = 1
    return {
        "struct": {"title": "Human reference structure"},
        "rcsb_entry_info": info,
    }


def test_longevity_queries_bounded_human_accessions_and_normalizes_rcsb_rows():
    posted = []
    cache = {}
    rows = search_longevity_structures(post=_post(posted), get=_get, records=cache)
    assert tuple(posted) == LONGEVITY_ACCESSIONS
    assert [(r.entry_id, r.accession, r.source) for r in rows] == [
        (entry_id, accession, "rcsb") for accession, entry_id in _IDS.items()
    ]
    assert all(r.methodology_known and not r.predicted for r in rows)
    assert set(cache) == set(_IDS.values())
    dna_complex = [r for r in rows if r.entry_id == "2UZK"]
    assert [r.group for r in dna_complex] == ["protein"]
    assert "DNA & RNA" in dna_complex[0].campaigns


def test_longevity_form_action_preserves_intent_and_has_no_disease_prerequisite(monkeypatch):
    monkeypatch.setattr(ui, "load_model_choices", lambda: {})
    html = ui.render_options(ui.OptionForm())
    assert f'value="{LONGEVITY_SEARCH_ACTION}" formnovalidate>{LONGEVITY_SEARCH_LABEL}</button>' in html
    assert 'name="disease" value="" required' in html
    posted = {"__action": [LONGEVITY_SEARCH_ACTION], "disease": ["Asthma"]}
    form = ui.form_from_fields(posted)
    args = cli.build_parser().parse_args(ui.to_argv(form))
    assert args.longevity_search and args.disease is None
    assert ui.draft_from_fields(posted).longevity_search
    assert ui._form_from_namespace(args).longevity_search
    ordinary = ui.form_from_fields({"longevity_search": ["yes"], "disease": ["Asthma"]})
    assert not ordinary.longevity_search and ordinary.disease == "Asthma"


def test_landing_longevity_uses_standard_picker_before_downloading(tmp_path, monkeypatch, capsys):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    posted, pages, fetched = [], [], []
    reports = {}

    def exchange(page):
        pages.append(page)
        if 'name="binder_kind"' in page:
            assert LONGEVITY_SEARCH_LABEL in page
            return {"__action": [LONGEVITY_SEARCH_ACTION], "out_dir": [str(tmp_path)], "confirm_inference": ["yes"]}
        if 'name="pick"' in page:
            assert "do not demonstrate human age reversal" in page
            assert "4I5I" in page and "5H64" in page
            assert "2UZK entity 1 FOXO3 (O43524)" in page
            assert "https://pubmed.ncbi.nlm.nih.gov/18765803/" in page
            assert "https://pubmed.ncbi.nlm.nih.gov/21113150/" not in page  # no TERT match
            assert not fetched, "no coordinate download before structure selection"
            number = next(r["number"] for r in reports["structure_options"] if r["entry_id"] == "5H64")
            return {"pick": [str(number)]}
        if '<p class="step-title">Confirm inference</p>' in page:
            assert fetched == ["5H64"]
            return {}
        pytest.fail("Expected landing, structure picker and inference confirmation only.")

    def fetch(row):
        fetched.append(row.entry_id)
        return b"data_X\n#\n"

    code = cli.main(
        ["--ui"], post=_post(posted), get=_get, fetch=fetch, exchange=exchange, read_line=refuse_prompt,
        read_json=lambda _url: {}, report=reports.__setitem__,
    )
    captured = capsys.readouterr()
    assert code == 0, captured.err
    assert "2UZK entity 1 FOXO3 (O43524)" in captured.out
    assert fetched == ["5H64"]
    assert tuple(posted) == LONGEVITY_ACCESSIONS
    assert len(pages) == 3


@pytest.mark.parametrize("unavailable", [False, True], ids=["no-matches", "service-error"])
def test_longevity_can_retry_from_the_landing_page(tmp_path, monkeypatch, unavailable):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    attempts = 0

    def post(url, payload):
        if attempts == 1:
            if unavailable:
                raise OSError("RCSB unavailable")
            return {"result_set": []}
        return _post([])(url, payload)

    def exchange(page):
        nonlocal attempts
        if 'name="binder_kind"' in page:
            attempts += 1
            if attempts == 1:
                return {"__action": [LONGEVITY_SEARCH_ACTION], "out_dir": [str(tmp_path)]}
            assert attempts == 2
            assert ("RCSB unavailable" if unavailable else "No atomic structures found") in page
            assert 'name="longevity_search" value="yes"' in page
            return {"longevity_search": ["yes"], "out_dir": [str(tmp_path)]}
        if 'name="pick"' in page:
            assert "4I5I" in page
            return {"pick": ["1"]}
        assert '<p class="step-title">Confirm inference</p>' in page
        return {}

    assert cli.main(
        ["--ui"], post=post, get=_get, read_json=lambda _: {}, fetch=lambda _: b"data_X\n#\n",
        exchange=exchange, read_line=refuse_prompt,
    ) == 0
    assert attempts == 2


def test_local_longevity_override_is_identified_without_live_study_attribution(tmp_path, monkeypatch):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    path = tmp_path / "local.json"
    path.write_text(json.dumps([{
        "entry_id": "4I5I", "chain": "A", "group": "protein", "accession": "Q96EB6",
        "title": "Local list", "predicted": False, "source": "rcsb",
    }]), encoding="utf-8")
    pages = []

    def exchange(page):
        pages.append(page)
        if 'name="binder_kind"' in page:
            assert 'name="longevity_search" value="yes"' in page
            return {"longevity_search": ["yes"], "structures_json": [str(path)], "out_dir": [str(tmp_path)]}
        if 'name="pick"' in page:
            assert "Local structure file used" in page and "4I5I" in page
            assert "Longevity studies for these targets" not in page
            return {"pick": ["1"]}
        assert '<p class="step-title">Confirm inference</p>' in page
        return {}

    assert cli.main(
        ["--ui", "--longevity-search", "--structures-json", str(path)], read_json=lambda _: {},
        fetch=lambda _: b"data_X\n#\n", exchange=exchange, read_line=refuse_prompt,
    ) == 0
    assert len(pages) == 3


def test_longevity_trace_does_not_claim_disease_or_pathway_searches():
    trace = search_trace(live_structures=True, live_disease=True, focus=None, collected={}, longevity=True)
    assert [s.name for s in trace.services] == ["Curated human longevity panel", "RCSB PDB"]
    assert all(accession in trace.services[0].role for accession in LONGEVITY_ACCESSIONS)
    local = search_trace(live_structures=False, live_disease=True, focus=None, collected={}, longevity=True)
    assert [(s.name, s.status) for s in local.services] == [
        ("Local structure file", "used"), ("RCSB PDB", "not_performed"),
    ]
