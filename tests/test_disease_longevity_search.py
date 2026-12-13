"""The new landing mode uses only curated lookups before the common picker."""

import io
import json
import sys
from http.client import IncompleteRead
from pathlib import Path
from urllib.error import HTTPError

import pytest

from rfproteina.disease import cli, sources, ui
from rfproteina.disease.longevity import (
    LONGEVITY_ACCESSIONS,
    LONGEVITY_MIN_POLYMER_LENGTH,
    LONGEVITY_ROWS_PER_TARGET,
    LONGEVITY_SEARCH_ACTION,
    LONGEVITY_SEARCH_LABEL,
    LONGEVITY_STUDIES,
    LONGEVITY_TARGETS,
    longevity_study_groups,
    search_longevity_panel,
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


def _results_by_accession(responses):
    def post(url, query):
        assert url == RCSB_SEARCH_URL
        accession = query["query"]["nodes"][0]["parameters"]["value"]
        value = responses.get(accession, [])
        if isinstance(value, Exception):
            raise value
        if isinstance(value, list):
            return {"result_set": [{"identifier": identifier} for identifier in value]}
        return value

    return post


def test_partial_search_preserves_shared_entities_order_progress_and_retry_cache():
    responses = {
        "Q96EB6": ["4i5i_1", "4I5I_1"],
        "P42345": IncompleteRead(b""),
        "P54646": ["PDB_00004I5I_1", "4I5I_2"],
        "O43524": ["2UZK_1"],
    }
    reads, progress, cache = [], [], {}

    def get(url):
        reads.append(url)
        return _get(url)

    panel = search_longevity_panel(
        post=_results_by_accession(responses), get=get, records=cache, progress=lambda *args: progress.append(args)
    )
    assert [(r.entry_id, r.chain) for r in panel.rows] == [("4I5I", "1"), ("4I5I", "2"), ("2UZK", "1")]
    assert list(panel.targets) == ["Q96EB6", "P54646", "O43524"]
    assert "4I5I entity 1 matches SIRT1, PRKAA2" in panel.summary
    assert "MTOR" not in panel.summary and "MTOR lookup failed" in panel.warnings[0]
    assert set(reads) == {entry_url("4I5I"), entry_url("2UZK")} and len(reads) == 2
    assert [step[0] for step in progress] == list(range(len(LONGEVITY_TARGETS) + 1))
    responses["P42345"] = ["5H64_1"]
    reads.clear()
    retry = search_longevity_panel(post=_results_by_accession(responses), get=get, records=cache)
    assert reads == [entry_url("5H64")]
    assert not retry.warnings and "P42345" in retry.targets


def test_shared_hit_keeps_both_study_groups_even_with_one_selectable_row():
    panel = search_longevity_panel(
        post=_results_by_accession({"Q96EB6": ["4I5I_1"], "P42345": ["4I5I_1"]}), get=_get
    )
    assert len(panel.rows) == 1
    assert list(panel.targets) == ["Q96EB6", "P42345"]
    html = ui._longevity_studies_html(panel.targets)
    assert "Satoh et al." in html and "Harrison et al." in html
    recommendations = html.split('id="longevity-papers"', 1)[0]
    assert "SIRT1 (Q96EB6)" in recommendations and "MTOR (P42345)" in recommendations


def test_panel_rejects_malformed_entities_before_deposit_lookup():
    responses = {
        "Q96EB6": ["4I5I", "4I5I_", "4I5I_0", "4I5I_A", "AF-Q96EB6-F1_1", "../x_2"],
        "P42345": {"result_set": [None, {"identifier": 123}]},
        "P54646": {"result_set": "broken"},
        "P43490": {"error": "invalid request"},
        "O43524": ["2UZK_1", "2UZK_-2"],
    }
    panel = search_longevity_panel(post=_results_by_accession(responses), get=_get)
    assert [(r.entry_id, r.chain) for r in panel.rows] == [("2UZK", "1")]
    assert list(panel.targets) == ["O43524"]
    assert len(panel.warnings) == 5
    assert all(name in " ".join(panel.warnings) for name in ("SIRT1", "MTOR", "PRKAA2", "NAMPT", "FOXO3"))


@pytest.mark.parametrize("bad", [None, {}, {"struct": "bad"}, {"rcsb_entry_info": []}, "computational", "unknown"])
def test_panel_retries_unverified_metadata_without_marking_it_experimental(bad):
    post = _results_by_accession({"Q96EB6": ["4I5I_1"], "P42345": ["5H64_1"]})
    cache = {}

    def get(url):
        if url == entry_url("4I5I"):
            return {"rcsb_entry_info": {"structure_determination_methodology": bad}} if isinstance(bad, str) else bad
        return _get(url)

    result = search_longevity_panel(post=post, get=get, records=cache)
    assert list(cache) == ["5H64"]
    assert list(result.targets) == ["P42345"] and len(result.rows) == 1
    assert "4I5I (SIRT1)" in result.warnings[0]
    assert len(search_longevity_panel(post=post, get=_get, records=cache).rows) == 2


def test_unavailable_metadata_is_not_a_successful_empty_search():
    with pytest.raises(ValueError, match="4I5I"):
        search_longevity_panel(post=_results_by_accession({"Q96EB6": ["4I5I_1"]}), get=lambda url: {})


def test_retry_recovers_truncated_reads_and_stops_on_permanent_http_errors(monkeypatch):
    pauses = []
    monkeypatch.setattr(sources.time, "sleep", pauses.append)

    def read():
        if not pauses:
            raise IncompleteRead(b"")
        return {"ok": True}

    assert sources._retry(RCSB_SEARCH_URL, read) == {"ok": True}
    assert pauses == [1]

    def rejected():
        raise HTTPError(RCSB_SEARCH_URL, 400, "bad query", {}, None)

    with pytest.raises(HTTPError):
        sources._retry(RCSB_SEARCH_URL, rejected)
    assert pauses == [1]


def test_longevity_panel_and_study_links_are_unique_and_complete():
    targets = {target.accession: target for target in LONGEVITY_TARGETS}
    assert len(targets) == len(LONGEVITY_TARGETS) == 19
    assert {target.symbol for target in targets.values()} == {
        symbol for study in LONGEVITY_STUDIES for symbol in study.symbols
    }
    assert len({study.pmid for study in LONGEVITY_STUDIES}) == len(LONGEVITY_STUDIES) == 100
    assert len({study.doi.casefold() for study in LONGEVITY_STUDIES}) == 100
    page = ui._longevity_studies_html(targets)
    for study in LONGEVITY_STUDIES:
        assert page.count(f'href="https://pubmed.ncbi.nlm.nih.gov/{study.pmid}/"') == 1
        assert page.count(f'href="https://doi.org/{study.doi}"') == 1
    assert "Genes &amp; Development" in page
    assert "Turritopsis dohrnii" in page
    assert "TUR_r2.0.1" in page
    assert "PRJNA734867" in page and "GCA_027922465.2" in page
    assert "62,566 nuclei" in page and "SAHA" in page
    assert page.count('href="https://doi.org/10.1016/j.cell.2026.11.015"') == 1
    assert page.count('href="https://pubmed.ncbi.nlm.nih.gov/43166464/"') == 1
    primary = page.split('id="longevity-study-43166466"', 1)[1].split("</li>", 1)[0]
    assert "Grigorenko et al." in primary and "10.1016/j.cell.2026.10.048" in primary
    assert "Commentary by" in primary and "Rechsteiner et al." in primary


def test_longevity_index_matches_visible_groups_and_counts_only_primary_studies():
    targets = {target.accession: target for target in LONGEVITY_TARGETS}
    for matches in (targets, {"Q96EB6": targets["Q96EB6"]}):
        page = ui._longevity_studies_html(matches)
        groups = longevity_study_groups(matches)
        assert page.count('href="#longevity-group-') == len(groups)
        assert page.count('href="#longevity-index"') == len(groups)
        for number, (heading, studies) in enumerate(groups.items(), 1):
            assert f'href="#longevity-group-{number}">{heading} · {len(studies)}</a>' in page
            assert page.count(f'id="longevity-group-{number}"') == 1
    assert "SIRT1 (Q96EB6) · 5" in page
    assert "Turritopsis dohrnii (immortal jellyfish) · 6" in page
    assert "MTOR (P42345)" not in page


def test_longevity_guide_links_every_paper_once():
    guide = (Path(__file__).resolve().parents[1] / "docs/disease-longevity-search.md").read_text(encoding="utf-8")
    for study in LONGEVITY_STUDIES:
        assert guide.count(f"https://doi.org/{study.doi})") == 1
        if study.commentary:
            assert guide.count(f"https://doi.org/{study.commentary.doi})") == 1


def test_jellyfish_comparisons_link_each_matched_target_to_its_shared_paper():
    expected = {
        "SIRT1": (43166466, "chromatin remodeling"),
        "MTOR": (43166466, "nutrient-sensing"),
        "PRKAA2": (36037356, "cyst formation"),
        "NAMPT": (36037356, "NAD⁺"),
        "FOXO3": (43166466, "FoxO"),
        "TERT": (36037356, "POT1"),
    }
    assert {target.symbol for target in LONGEVITY_TARGETS if target.comparison} == set(expected)
    for target in LONGEVITY_TARGETS:
        page = ui._longevity_studies_html({target.accession: target})
        if target.symbol not in expected:
            assert 'class="comparison"' not in page
            continue
        pmid, phrase = expected[target.symbol]
        assert page.count('class="comparison"') == 1
        note = page.split('class="comparison"', 1)[1].split("</p>", 1)[0]
        assert f'href="#longevity-study-{pmid}"' in note and phrase in note
        assert page.count(f'id="longevity-study-{pmid}"') == 1


def test_longevity_groups_follow_matched_proteins_and_shared_studies():
    targets = {target.accession: target for target in LONGEVITY_TARGETS}
    groups = longevity_study_groups(targets)
    assert [paper.pmid for paper in groups["PRKAA2 (P54646)"]] == [
        15574588, 17900900, 21331044, 23312286, 25199830, 28281664, 29107506, 42810392, 42445996,
    ]
    assert [paper.pmid for paper in groups["KL (Q9UEF7), APOE (P02649)"]] == [32282020]
    assert [paper.pmid for paper in groups["Turritopsis dohrnii (immortal jellyfish)"]] == [
        31619459, 34132809, 36037356, 36519838, 43166466, 42635858,
    ]
    myc = ui._longevity_studies_html({"P01106": targets["P01106"]})
    assert "Ocampo et al." in myc and "Lu et al." not in myc
    oct4 = ui._longevity_studies_html({"Q01860": targets["Q01860"]})
    assert "Ocampo et al." in oct4 and "Lu et al." in oct4
    assert "MYC (P01106)" not in oct4
    assert "Belloy et al." not in oct4
    assert not longevity_study_groups({})


def test_offline_study_list_filters_without_lookups_or_session_files(monkeypatch, capsys):
    block_live_calls(monkeypatch)
    monkeypatch.setattr(cli, "start_log", lambda *args: pytest.fail("offline listing must not open a run"))
    assert cli.main(["longevity-studies"], read_line=refuse_prompt) == 0
    output = capsys.readouterr().out
    for study in LONGEVITY_STUDIES:
        assert output.count(f"https://doi.org/{study.doi}") == 1
    assert "NAD⁺" in output and "ε4" in output
    assert cli.main(["longevity-studies", "kl", "Q9UEF7", "p02649"]) == 0
    filtered = capsys.readouterr().out
    assert filtered.count("Belloy et al.") == 1
    assert "Kurosu et al." in filtered and "Satoh et al." not in filtered
    assert cli.main(["longevity-studies", "KL", "missing"]) == 2
    rejected = capsys.readouterr()
    assert "MISSING" in rejected.err and not rejected.out


def test_report_keeps_the_same_literature_decision_independent_of_ratings(tmp_path, monkeypatch, capsys):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    assert cli.main(["longevity-studies", "--recommendations-json", *_IDS]) == 0
    expected = json.loads(capsys.readouterr().out)
    reports = {}
    assert cli.main(
        ["--longevity-search", "--out-dir", str(tmp_path / "list")],
        post=_post([]), get=_get, read_json=lambda url: {}, read_line=refuse_prompt, report=reports.__setitem__,
        fetch=lambda row: pytest.fail("literature recommendations must leave structure picks unchanged"),
    ) == 0
    assert json.loads(json.dumps(reports["longevity_recommendations"])) == expected
    # The separate provider search defaults to downloads. Check that an explicit pick survives either rating.
    for rating in (5, 95):
        directory = tmp_path / str(rating)
        fetched = []
        assert cli.main(
            ["--longevity-search", "--research", "grok", "--out-dir", str(directory), "--pick", "1"],
            post=_post([]), get=_get, read_json=lambda url: {}, read_line=lambda _: "no",
            complete=lambda *args, rating=rating: json.dumps({"rating": rating, "reason": "Fixture", "ideas": ""}),
            fetch=lambda row, fetched=fetched: fetched.append(row.entry_id) or b"data_X\n#\n",
        ) == 0
        assert fetched == ["4I5I"]
        report = json.loads((directory / "target_research.json").read_text(encoding="utf-8"))
        assert report["longevity_recommendations"] == expected
        assert report["ranking"] and len(report["ranking"]) == len(_IDS)


def test_study_listing_tolerates_redirected_windows_output(monkeypatch):
    stream = io.TextIOWrapper(io.BytesIO(), encoding="cp1252", write_through=True)
    monkeypatch.setattr(sys, "stdout", stream)
    assert cli.main(["longevity-studies", "NAMPT", "APOE", "P54646"]) == 0
    output = stream.buffer.getvalue().decode("cp1252")
    assert all(paper in output for paper in ("Stein & Imai", "Belloy et al.", "Rallis et al."))


def test_partial_search_and_citations_survive_back_to_picker(tmp_path, monkeypatch):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    pages, posted, fetched = [], [], []

    def post(url, payload):
        if payload["query"]["nodes"][0]["parameters"]["value"] == "P42345":
            posted.append("P42345")
            raise OSError("target unavailable")
        return _post(posted)(url, payload)

    def exchange(page):
        page = page.partition("</form>")[0]
        pages.append(page)
        if len(pages) == 1:
            return {"__action": [LONGEVITY_SEARCH_ACTION], "out_dir": [str(tmp_path)]}
        if len(pages) in {2, 4}:
            assert "Partial results" in page and "MTOR lookup failed" in page
            assert "Satoh et al." in page and "Harrison et al." not in page
            assert "Longevity research recommendations" in page and "MTOR (P42345)" not in page
            assert "2 of 19 human targets" in page
            if len(pages) == 4:
                assert 'name="pick" value="1" checked' in page
                return {"__nav": ["forward"], "pick": ["1"]}
            return {"pick": ["1"]}
        assert 'name="generate_with"' in page
        if len(pages) == 3:
            return {"__nav": ["review_selection"]}
        assert len(pages) == 5
        return {}

    code = cli.main(
        ["--ui"], post=post, get=_get, fetch=lambda row: fetched.append(row.entry_id) or b"data_X\n#\n",
        exchange=exchange, read_line=refuse_prompt, read_json=lambda _: {},
    )
    assert code == 0 and len(pages) == 5
    assert tuple(posted) == LONGEVITY_ACCESSIONS and fetched == ["4I5I"]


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
            assert page.count("Flachsbart et al.") == 3
            assert "Flachsbart et al., Experimental Gerontology (2006)" in page
            assert "Flachsbart et al., PNAS (2009)" in page
            assert "Flachsbart et al., Nature Communications (2017)" in page
            assert "https://doi.org/10.1038/s41467-017-02183-y" in page
            assert "https://doi.org/10.1016/j.cell.2026.10.048" in page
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
    assert captured.out.count("Flachsbart et al.") == 3
    assert "https://doi.org/10.1016/j.exger.2005.09.008" in captured.out
    assert "https://doi.org/10.1038/s41467-017-02183-y" in captured.out
    assert captured.out.count("Turritopsis dohrnii comparison") == 3
    assert "chromatin remodeling" in captured.out and "cyst formation" not in captured.out
    assert captured.out.count("https://doi.org/10.1016/j.cell.2026.11.015") == 1
    assert [r["symbol"] for r in reports["longevity_recommendations"]] == ["FOXO3", "MTOR", "SIRT1"]
    assert "Jaskelioff" not in captured.out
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
            assert "Longevity research recommendations" not in page
            assert "Turritopsis dohrnii" not in page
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
