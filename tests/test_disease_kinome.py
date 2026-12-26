"""AlphaFold Kinome discovery, provenance and selection without network access."""

import json
import re
from dataclasses import replace
from datetime import datetime
from http.client import IncompleteRead
from pathlib import Path

import pytest

from rfproteina.disease import cli, ui
from rfproteina.disease.hotspot_preview import Card, Evidence
from rfproteina.disease.kinome import KINOME_API, KINOME_LICENSE, KinomeContext, KinomeFiltering, search_kinome
from rfproteina.disease.sources import ALPHAFOLD_API, MAX_STRUCTURE_ROWS, RCSB_SEARCH_URL, UNIPROT_ATTRIBUTE
from rfproteina.disease.structures import (
    KINASES,
    StructureOption,
    campaign_pick_numbers,
    options_from_records,
    save_returned_structures,
    structure_selector,
)
from tests.helpers.disease import asthma_catalog, block_live_calls, refuse_prompt

SUBSTRATE = StructureOption("protein", "P04637", "1YCR", "B", "Example", False, "rcsb")
GRAPH = "https://data.rcsb.org/graphql"


def _url(accession):
    return f"{KINOME_API}/{accession}?confidence_threshold=high"


def _site(number, *pairs, substrate="P04637", confidence="high", residue="S"):
    return {
        "substrate_accession": substrate,
        "unp_residue_name": residue,
        "unp_residue_number": number,
        "confidence_classification": confidence,
        "site_prediction_confidence": 4.22,
        "kinases": [
            {"kinase_accession": accession, "kinase_name": f"K<{accession}>", "score": score}
            for accession, score in pairs
        ],
    }


def _deposit(entry, *accessions, chain="A", method="experimental", entity="1"):
    return {
        "rcsb_id": entry,
        "struct": {"title": f"Test deposit {entry}"},
        "rcsb_entry_info": {"structure_determination_methodology": method},
        "polymer_entities": [
            {
                "rcsb_polymer_entity_container_identifiers": {
                    "entity_id": entity,
                    "asym_ids": [chain],
                    "uniprot_ids": list(accessions),
                }
            }
        ],
    }


def _model(accession):
    return {
        "modelEntityId": f"AF-{accession}-F1",
        "uniprotAccession": accession,
        "cifUrl": f"https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v6.cif",
    }


def _unused(*args):
    pytest.fail(f"Unexpected lookup {args}")


def _transport(annotations, hits, entries=(), models=None):
    calls = []

    def read(url):
        calls.append(url)
        if url.startswith(KINOME_API):
            reply = {_url(key): value for key, value in annotations.items()}[url]
        else:
            reply = {f"{ALPHAFOLD_API}/{key}": value for key, value in (models or {}).items()}[url]
        if isinstance(reply, Exception):
            raise reply
        return reply

    def post(url, query):
        if url == GRAPH:
            ids = query["variables"]["ids"]
            assert len(ids) == len(set(ids)) <= 100
            calls.append(tuple(ids))
            return {"data": {"entries": [e for e in entries if e["rcsb_id"] in ids]}}
        assert url == RCSB_SEARCH_URL and query["return_type"] == "polymer_entity"
        assert query["request_options"]["results_content_type"] == ["experimental"]
        assert query["request_options"]["paginate"] == {"start": 0, "rows": 20}
        params = query["query"]["parameters"]
        assert params["attribute"] == UNIPROT_ATTRIBUTE and params["operator"] == "exact_match"
        accession = params["value"]
        calls.append(accession)
        reply = hits[accession]
        if isinstance(reply, Exception):
            raise reply
        return {"result_set": [{"identifier": item} for item in reply]}

    return {"read": read, "post": post, "get": _unused}, calls


def test_limits_are_per_distinct_site_and_protein_with_all_repeated_evidence():
    keys = [f"P{i:05}" for i in range(1, 15)]
    sites = [
        _site(1, (keys[0], 0.3), (keys[1], 0.7), (keys[0], 0.8), (keys[2], 0.9)),
        _site(1, (keys[3], 0.65)),  # Duplicate site cannot buy a fourth slot.
        _site(2, (keys[0], 0.1), confidence="very high", residue="T"),
        _site(3, (keys[3], 1.0), confidence="medium"),
        _site(4, (keys[3], 1.0), confidence="very low"),
        *[_site(i, (key, i / 20)) for i, key in enumerate(keys[4:], start=5)],
    ]
    second = _site(6, (keys[3], 0.8), (keys[0], 0.9), substrate="Q00987")
    transport, calls = _transport(
        {"P04637": {"results": sites}, "Q00987": {"results": [second]}},
        {key: [] for key in keys},
        models={key: [] for key in keys},
    )
    original = [SUBSTRATE, replace(SUBSTRATE, accession="Q00987", chain="A")]
    rows, result = search_kinome(original, **transport)
    assert rows == original and not result.failures
    first = [p for p in result.predictions if p.substrate == "P04637"]
    assert {p.kinase for p in first} == {*keys[:3], *keys[-7:]}
    assert [(p.site, p.score, p.confidence) for p in first if p.kinase == keys[0]] == [
        ("S1", 0.8, "high"),
        ("T2", 0.1, "very high"),
    ]
    assert len(result.predictions) == 13 and len(result.no_structures) == 11
    assert calls.count(keys[0]) == calls.count(f"{ALPHAFOLD_API}/{keys[0]}") == 1
    assert calls.count(keys[3]) == 1
    assert result.filtering == {
        "P04637": KinomeFiltering(scored_sites=12, scored_kinases=14, scored_pairs=15, retained_pairs=11)
    }
    contexts = result.review_context(rows, {1, 2})
    first_card, second_card = (contexts[structure_selector(r)] for r in rows)
    assert (first_card.site_count, first_card.candidate_count) == (9, 10)
    assert first_card.filtering == result.filtering["P04637"] and second_card.filtering is None
    shown = ui._kinome_review(first_card)
    assert "Phosphosites <b>9 of 12</b>" in shown
    assert "Kinases retained <b>10 of 14</b>" in shown
    assert "Scores retained <b>11 of 15</b>" in shown
    assert "Scores retained <b>13 of 17</b>" in ui.render_structures(rows, kinome=result)


def test_trimming_scores_is_visible_even_when_every_kinase_and_site_remains(tmp_path):
    keys = ["P00001", "P00002", "P00003", "P00004"]
    pairs = [(key, i / 10) for i, key in enumerate(keys)]
    sites = [
        _site(1, *pairs),
        _site(1, *pairs),  # Repeated measurements do not raise the denominator.
        _site(2, *zip(keys[::-1], [0, 0.1, 0.2, 0.3], strict=True)),
        _site(3, ("Q00987", 0.4), confidence="medium"),
        _site(4, ("P00005", float("nan"))),
    ]
    transport, _ = _transport(
        {"P04637": {"results": sites}}, {key: [] for key in keys}, models={key: [] for key in keys}
    )
    rows, search = search_kinome([SUBSTRATE, SUBSTRATE], **transport)
    assert search.filtering == {
        "P04637": KinomeFiltering(scored_sites=2, scored_kinases=4, scored_pairs=8, retained_pairs=6)
    }
    context = search.review_context(rows, {1, 2})[structure_selector(SUBSTRATE)]
    assert context.incomplete and (context.site_count, context.candidate_count) == (2, 4)
    for html in (ui._kinome_review(context), ui.render_structures(rows, kinome=search)):
        assert "Scores retained <b>6 of 8</b>" in html
    # The explanatory note belongs to the cards in this review only.
    card = Card(structure_selector(SUBSTRATE), "1YCR", "B")
    other = replace(card, selector="unrelated")
    review = {card.selector: context}
    limit_note = "The checklist keeps up to"
    assert ui.render_inference(2, hotspot_cards=[other, card], kinome_context=review).count(limit_note) == 1
    assert limit_note not in ui.render_inference(1, hotspot_cards=[other], kinome_context=review)
    assert limit_note not in ui.render_inference(1, hotspots="manual", hotspot_cards=[card], kinome_context=review)
    search.save(tmp_path)
    record = json.loads((tmp_path / "alphafold_kinome.json").read_text())
    assert record["filtering"]["P04637"] == {
        "scored_sites": 2,
        "scored_kinases": 4,
        "scored_pairs": 8,
        "retained_pairs": 6,
    }
    assert len(record["predictions"]) == 6
    assert "P00005" not in json.dumps(record)


@pytest.mark.parametrize("unusable", [(), (("P00001", None),)])
def test_late_scores_preserve_first_seen_order_for_ties(unusable):
    sites = [_site(1, *unusable), _site(2, ("P00002", 0.5)), _site(1, ("P00001", 0.5))]
    transport, _ = _transport(
        {"P04637": {"results": sites}}, {"P00001": [], "P00002": []}, models={"P00001": [], "P00002": []}
    )
    rows, result = search_kinome([SUBSTRATE], **transport)
    assert [p.site for p in result.predictions] == ["S1", "S2"]
    assert result.scored_pairs == 2 and not result.filtering
    assert result.review_context(rows, {1})[structure_selector(SUBSTRATE)].incomplete


def test_resolve_only_unambiguous_exact_accessions_and_never_send_local_names():
    rows = [
        SUBSTRATE,
        replace(SUBSTRATE, group="gene", accession="TP53", chain="2"),
        replace(SUBSTRATE, accession="", entry_id="AF-P04637-2-F1", predicted=True),
        replace(SUBSTRATE, accession="P04637", entry_id="AF-P04637-2-F1", predicted=True),
        replace(SUBSTRATE, accession="X", entry_id="1ABC", title="Kinase P00533"),
        replace(SUBSTRATE, accession="Q00987", source="upload", entry_id="2XYZ"),
        replace(SUBSTRATE, accession="P04637-extra", entry_id="private", title="P04637"),
        replace(SUBSTRATE, group="dna", accession="P00533"),
        replace(SUBSTRATE, accession="", entry_id="AF_AFP04637F1", predicted=True),
        replace(SUBSTRATE, accession="", entry_id="1YCR", chain="Z"),
    ]
    transport, calls = _transport(
        {"P04637": {"results": []}, "P04637-2": {"results": []}},
        {},
        [_deposit("1YCR", "P04637", entity="2", chain="B"), _deposit("1ABC", "P00533", "Q00987", chain="B")],
    )
    _, result = search_kinome(rows, **transport)
    assert result.substrates == {"P04637": [1, 2, 9], "P04637-2": [3]}
    assert result.skipped_rows == [4, 5, 6, 7, 10]
    assert result.no_predictions == ["P04637", "P04637-2"] and not result.failures
    assert len(calls) == 3
    assert set(calls) == {("1YCR", "1ABC"), _url("P04637"), _url("P04637-2")}


def test_verified_pdb_rows_reuse_and_append_after_every_original_group():
    original = [
        SUBSTRATE,
        replace(
            SUBSTRATE,
            entry_id="1H10",
            accession="P31749",
            chain="A",
            methodology_known=False,
            campaigns=("Proteins", "Small Molecules"),
        ),
        replace(SUBSTRATE, group="rna"),
    ]
    ids = [f"2{i:03}_1" for i in range(21)]
    entries = [_deposit("1H10", "P31749"), *[_deposit(item[:4], "P31749") for item in ids]]
    transport, calls = _transport(
        {"P04637": {"results": [_site(15, ("P31749", 0.6))]}, "P31749": {"results": []}},
        {"P31749": ["1h10_1", *ids]},
        entries[::-1],
    )
    rows, result = search_kinome(original, **transport)
    assert not result.failures
    assert [structure_selector(r) for r in rows[:3]] == [structure_selector(r) for r in original]
    assert [r.entry_id for r in rows[3:]] == [item[:4] for item in ids[:19]]
    assert rows[1].campaigns == ("Proteins", "Small Molecules", KINASES)
    assert rows[1].methodology_known and not rows[1].predicted
    assert result.matches == {"P31749": [2, *range(4, 23)]}
    assert len(campaign_pick_numbers(rows, [KINASES])) == MAX_STRUCTURE_ROWS
    assert all(not row.predicted and row.source == "rcsb" for row in rows[3:])
    assert not any(str(call).startswith(ALPHAFOLD_API) for call in calls)


def test_model_fallback_reuses_rcsb_fragment_and_selects_the_exact_isoform():
    compact = replace(SUBSTRATE, accession="P31749", entry_id="AF_AFP31749F1", chain="1", predicted=True)
    transport, calls = _transport(
        {"P04637": {"results": [_site(15, ("P31749", 0.9), ("Q13535-2", 0.7))]}, "P31749": {"results": []}},
        {"P31749": [], "Q13535-2": []},
        models={"P31749": [_model("P31749")], "Q13535": [_model("Q13535"), _model("Q13535-2")]},
    )
    rows, result = search_kinome([SUBSTRATE, compact], **transport)
    assert not result.failures
    assert result.matches == {"P31749": [2], "Q13535-2": [3]}
    assert structure_selector(rows[1]) == structure_selector(compact)
    assert rows[2].entry_id == "AF-Q13535-2-F1"
    assert all(row.predicted and KINASES in row.campaigns for row in rows[1:])
    assert calls.count(f"{ALPHAFOLD_API}/Q13535") == 1


def test_partial_results_never_substitute_other_entities_isoforms_or_models(tmp_path):
    bad = _deposit("2BAD", "Q13535")
    bad["polymer_entities"][0]["rcsb_polymer_entity_container_identifiers"]["reference_sequence_identifiers"] = [
        {"database_name": "UniProt", "database_accession": "Q13535", "database_isoform": "Q13535-2"}
    ]
    transport, calls = _transport(
        {
            "P04637": {
                "results": [
                    _site(15, ("Q13535", 0.57), ("P78527", 0.55), ("Q13315", 0.58)),
                    _site(16, ("P31749", 0.4)),
                    _site(17, ("Q00534", 1.0), substrate="P04637-2"),
                ]
            },
            "Q00987": IncompleteRead(b"private data"),
        },
        {
            "Q13535": ["1ABC_1", "2BAD_1", "3BAD_1", "4BAD_1", "5BAD_1", "6BAD", "7BAD_1"],
            "Q13315": OSError("private data"),
            "P78527": [],
            "P31749": [],
        },
        [
            _deposit("1ABC", "Q13535"),
            bad,
            _deposit("3BAD", "Q13535", method="computational"),
            _deposit("4BAD", "Q13535", entity="2"),
            _deposit("5BAD", "Q13535", method=""),
        ],
        models={"P78527": [_model("P78527-2")], "P31749": [_model("P31749-2"), _model("P31749")]},
    )
    rows, result = search_kinome([SUBSTRATE, replace(SUBSTRATE, accession="Q00987", chain="A")], **transport)
    assert [row.entry_id for row in rows[2:]] == ["1ABC", "AF-P31749-F1"]
    assert result.matches == {"Q13535": [3], "P31749": [4]}
    assert not result.no_predictions and not result.no_structures
    assert f"{ALPHAFOLD_API}/Q13315" not in calls
    assert {(f.source, f.identifier) for f in result.failures} == {
        ("AlphaFold Kinome", "P04637"),
        ("AlphaFold Kinome", "Q00987"),
        ("RCSB PDB", "Q13315"),
        ("RCSB PDB", "Q13535"),
        ("RCSB PDB", "7BAD"),
        *(("RCSB PDB", f"Q13535 / {n}BAD_1") for n in range(2, 6)),
        ("AlphaFold DB", "P78527"),
    }
    result.save(tmp_path)
    text = (tmp_path / "alphafold_kinome.json").read_text()
    assert "private data" not in text
    record = json.loads(text)
    assert record["license_url"] == KINOME_LICENSE and record["source"] == "AlphaFold Kinome"
    assert datetime.fromisoformat(record["retrieved_at"]).tzinfo is not None
    assert record["settings"]["kinases_per_site"] == 3 and record["settings"]["kinases_per_protein"] == 10
    assert record["matches"] == result.matches and len(record["failures"]) == 10
    assert record["predictions"][0]["site"] == "S15"
    page = ui.render_structures(rows, kinome=result)
    assert "Lookup problems (10)" in page and "No high or very high confidence predictions" not in page


def test_no_predictions_and_lookup_failure_are_distinct():
    transport, _ = _transport({"P04637": {"results": []}, "Q00987": {}}, {})
    rows, result = search_kinome([SUBSTRATE, replace(SUBSTRATE, accession="Q00987", chain="A")], **transport)
    assert result.no_predictions == ["P04637"]
    assert [f.identifier for f in result.failures] == ["Q00987"]
    page = ui.render_structures(rows, kinome=result)
    assert "No high or very high confidence predictions for</span> P04637" in page
    assert "Lookup problems (1)" in page and "Invalid response" in page
    contexts = result.review_context(rows, {1, 2})
    empty, failed = (ui._kinome_review(contexts[structure_selector(row)]) for row in rows)
    assert "No high or very high confidence predictions." in empty and "incomplete" not in empty
    assert "Kinome lookup incomplete." in failed and "No high" not in failed


def test_empty_scores_cannot_establish_a_negative_result(tmp_path):
    partial = replace(SUBSTRATE, accession="Q00987", chain="A")
    transport, _ = _transport(
        {
            "P04637": {"results": [_site(1)]},
            "Q00987": {"results": [_site(1, substrate="Q00987"), _site(2, ("P31749", 0.7), substrate="Q00987")]},
        },
        {"P31749": []},
        models={"P31749": []},
    )
    rows, search = search_kinome([SUBSTRATE, partial], **transport)
    assert not search.no_predictions
    assert {f.identifier for f in search.failures} == {"P04637", "Q00987"}
    review = search.review_context(rows, {1, 2})
    for row, expected in zip(rows, [0, 1], strict=True):
        context = review[structure_selector(row)]
        assert context.incomplete and context.site_count == expected
        assert "No high" not in ui._kinome_review(context)
    search.save(tmp_path)
    saved = json.loads((tmp_path / "alphafold_kinome.json").read_text())
    assert not saved["no_predictions"] and len(saved["failures"]) == 2


def test_review_rejects_stale_positions_and_colliding_uploads_but_accepts_appends():
    other = replace(SUBSTRATE, accession="Q00987", chain="A")
    transport, _ = _transport({"P04637": {"results": []}, "Q00987": {"results": []}}, {})
    rows, search = search_kinome([SUBSTRATE, other], **transport)
    expected = search.review_context(rows, {1, 2})
    assert len(expected) == 2
    assert not search.review_context(rows, {-1, 0, 3})
    assert search.review_context(rows[:1], {1, 2}) == search.review_context(rows, {1})
    assert not search.review_context(rows[::-1], {1, 2})
    for changed in (rows[::-1], rows[:1]):
        stale = ui.render_structures(changed, kinome=search)
        assert "Kinome results hidden because the checklist changed." in stale
        assert "No high or very high confidence predictions for" not in stale
    # An accession change leaves the download selector unchanged.
    edited = [replace(SUBSTRATE, accession="P04637-2"), other]
    assert search.review_context(edited, {1, 2}) == search.review_context(rows, {2})
    extended = [*rows, replace(other, chain="X", kinome_input=False)]
    assert search.review_context(extended, {1, 2, 3}) == expected
    ranked = ui.render_structures(extended, kinome=search, ranking=[{"number": 2}, {"number": 1}])
    assert "No high or very high confidence predictions for" in ranked
    assert "Kinome results hidden" not in ranked
    upload = replace(SUBSTRATE, source="upload")
    assert not search.review_context([*rows, upload], {1, 3})
    assert search.review_context([*rows, upload], {1}) == search.review_context(rows, {1})


def test_only_consistent_checked_duplicates_share_a_review_card():
    transport, _ = _transport({"P04637": {"results": []}}, {})
    duplicate = replace(SUBSTRATE, title="Other label", kinome_input=False)
    conflict = replace(duplicate, accession="P04637-2")
    rows, search = search_kinome([conflict, SUBSTRATE, duplicate], **transport)
    assert search.substrates == {"P04637": [2]}
    assert len({structure_selector(row) for row in rows}) == 1
    expected = search.review_context(rows, {2})
    assert len(expected) == 1 and search.review_context(rows, {2, 3}) == expected
    assert not search.review_context(rows, {1, 2})
    assert not search.review_context(rows, {1, 2, 3})
    assert not search.review_context(rows, {3})


def test_kinome_review_keeps_substrate_counts_and_kinase_roles_separate():
    dual = replace(SUBSTRATE, accession="P31749", entry_id="1H10", chain="A")
    sites = [_site(1, ("P31749", 0.9), ("Q13535", 0.7)), _site(2, ("P31749", 0.8))]
    partial = [_site(3, ("Q13535", 0.9), substrate="P31749"), {}]
    transport, calls = _transport(
        {"P04637": {"results": sites}, "P31749": {"results": partial}},
        {"P31749": ["1H10_1"], "Q13535": ["2NEW_1"]},
        [_deposit("1H10", "P31749"), _deposit("2NEW", "Q13535")],
    )
    rows, search = search_kinome([SUBSTRATE, dual], **transport)
    before = calls.copy()
    keys = [structure_selector(row) for row in rows]
    context = search.review_context(rows, {1, 2, 3})
    assert context == {
        keys[0]: KinomeContext("P04637", (), 2, 2, False),
        keys[1]: KinomeContext("P31749", ("P31749",), 1, 1, True),
        keys[2]: KinomeContext(None, ("Q13535",), 0, 0, False),
    }
    assert search.review_context(rows, {3}) == {keys[2]: context[keys[2]]}
    assert calls == before
    # A single downloaded card cannot stand for conflicting substrate identifiers.
    conflict = replace(SUBSTRATE, accession=dual.accession)
    assert not search.review_context([SUBSTRATE, conflict], {1, 2})
    assert not search.review_context([replace(SUBSTRATE, source="upload")], {1})


@pytest.mark.parametrize("studies, state", [(0, "none"), (1, "recommended"), (2, "choose_site")])
def test_kinome_cannot_create_or_change_a_hotspot_choice(studies, state):
    selector = structure_selector(SUBSTRATE)
    evidence = tuple(Evidence("Supported by a study", "Example", choice_id=f"choice-{i}") for i in range(studies))
    card = Card(selector, "1YCR", "B", status="Choices available", evidence=evidence)
    context = {selector: KinomeContext("P04637", (), 2, 1, False)}
    plain = ui.render_inference(1, hotspot_cards=[card])
    page = ui.render_inference(1, hotspot_cards=[card], kinome_context=context)
    assert f'data-hotspot-outcome="{state}"' in page
    assert "Phosphosites <b>2" in page and KINOME_LICENSE in page
    assert re.findall(r"<input\b[^>]*>", page) == re.findall(r"<input\b[^>]*>", plain)
    assert "kinome-review hint" not in ui.render_inference(
        1, hotspot_cards=[card], hotspots="manual", kinome_context=context
    )


def _reopen(path):
    rows, numbered = cli._load_records(path, "local", post=_unused, get=_unused)
    assert numbered
    return rows


def test_refresh_reuses_rows_and_never_promotes_a_discovery_after_an_empty_search(tmp_path):
    hits, _ = _transport(
        {"P04637": {"results": [_site(15, ("P31749", 0.9))]}},
        {"P31749": ["1H10_1"]},
        [_deposit("1H10", "P31749")],
    )
    rows, original = search_kinome([SUBSTRATE], **hits)
    assert original.matches == {"P31749": [2]}
    rows[1] = replace(rows[1], campaigns=("Proteins", KINASES, "Small Molecules"))
    saved = save_returned_structures(tmp_path, rows)
    assert [r["kinome_input"] for r in json.loads(saved.read_text())["structures"]] == [True, False]

    for response in ({"results": []}, OSError("offline")):
        transport, calls = _transport({"P04637": response}, {})
        refreshed, search = search_kinome(_reopen(saved), **transport)
        assert calls == [_url("P04637")]
        assert search.substrates == {"P04637": [1]} and not search.skipped_rows
        assert not search.predictions and not search.matches
        assert bool(search.failures) == isinstance(response, OSError)
        assert refreshed == [SUBSTRATE, replace(rows[1], campaigns=("Proteins", "Small Molecules"))]
        assert not campaign_pick_numbers(refreshed, [KINASES])
        assert 'class="badge">Kinome' not in ui.render_structures(refreshed, kinome=search)
        saved = save_returned_structures(tmp_path, refreshed)

    restored, search = search_kinome(_reopen(saved), **hits)
    assert [structure_selector(row) for row in restored] == [structure_selector(row) for row in rows]
    assert search.matches == {"P31749": [2]} and not restored[1].kinome_input
    assert restored[1].campaigns == ("Proteins", "Small Molecules", KINASES)


def test_overlap_uses_row_origin_even_for_two_structures_of_the_same_kinase(tmp_path):
    shared = replace(SUBSTRATE, accession="P31749", entry_id="1H10", chain="A")
    transport, calls = _transport(
        {"P04637": {"results": [_site(15, ("P31749", 0.9))]}, "P31749": {"results": []}},
        {"P31749": ["1H10_1", "2NEW_1"]},
        [_deposit("1H10", "P31749"), _deposit("2NEW", "P31749")],
    )
    rows = [SUBSTRATE, shared]
    for _ in range(2):
        rows, search = search_kinome(rows, **transport)
        assert search.substrates == {"P04637": [1], "P31749": [2]}
        assert search.matches == {"P31749": [2, 3]}
        assert [row.kinome_input for row in rows] == [True, True, False]
        saved = save_returned_structures(tmp_path, rows)
        rows = _reopen(saved)
    assert calls.count(_url("P31749")) == 2
    search.save(tmp_path)
    # The old format recorded the overlap only in the companion search.
    payload = json.loads(saved.read_text())
    for row in payload["structures"]:
        del row["kinome_input"]
    saved.write_text(json.dumps(payload))
    assert _reopen(saved) == rows
    numbered = tmp_path / "structure_options.json"
    numbered.write_text(json.dumps(payload["structures"]))
    assert _reopen(numbered) == rows
    # A moved checklist must still avoid recursive discovery without its companion.
    for legacy in (payload, payload["structures"]):
        assert [r.kinome_input for r in options_from_records(legacy)] == [True, False, False]
    (tmp_path / "alphafold_kinome.json").write_text("{")
    assert _reopen(saved) == options_from_records(payload)


def test_explicit_origins_override_old_evidence_and_legacy_skipped_inputs_stay_eligible(tmp_path):
    match = replace(SUBSTRATE, campaigns=("Proteins", KINASES))
    saved = save_returned_structures(tmp_path, [match, SUBSTRATE, replace(match, kinome_input=False)])
    payload = json.loads(saved.read_text())
    for row in payload["structures"][:2]:
        del row["kinome_input"]
    saved.write_text(json.dumps(payload))
    evidence = {
        "source": "AlphaFold Kinome",
        "substrates": {"P04637": [3]},
        "skipped_rows": [1],
        "matches": {"P04637": [1, 2]},
    }
    (tmp_path / "alphafold_kinome.json").write_text(json.dumps(evidence))
    assert [r.kinome_input for r in _reopen(saved)] == [True, False, False]
    payload["structures"][2]["kinome_input"] = "false"
    with pytest.raises(ValueError, match="kinome_input"):
        options_from_records(payload)


def test_legacy_companion_cannot_override_conflicting_protein_accessions(tmp_path):
    rows = [
        replace(SUBSTRATE, accession="p00001-2", campaigns=(KINASES,)),
        replace(SUBSTRATE, accession="A0AB40D056"),
        replace(SUBSTRATE, group="gene", accession="Example", campaigns=(KINASES,)),
    ]
    records = json.loads(save_returned_structures(tmp_path, rows).read_text())["structures"]
    for record in records:
        del record["kinome_input"]
    path = tmp_path / "alphafold_kinome.json"

    def origins(substrate, kinase):
        path.write_text(
            json.dumps(
                {
                    "source": "AlphaFold Kinome",
                    "substrates": {substrate: [1], "P00003": [3]},
                    "matches": {kinase: [2]},
                }
            )
        )
        return [r.kinome_input for r in options_from_records(records, kinome_path=path)]

    assert origins("P00001-2", "A0AB40D056") == [True, False, True]
    assert origins("P00001", "A0AB40D055") == [False, True, True]
    assert origins("P00001-3", "P00002") == [False, True, True]


@pytest.mark.parametrize(
    "group, entry, accession, conflict",
    [
        ("protein", "AF-P00001-2-F3", "P00001-2", "P00001"),
        ("gene", "AF_AFA0AB40D056F3", "A0AB40D056", "A0AB40D055"),
    ],
)
def test_legacy_alias_cannot_hide_a_conflicting_model_accession(tmp_path, group, entry, accession, conflict):
    model = replace(SUBSTRATE, group=group, entry_id=entry, accession="Alias", predicted=True, campaigns=(KINASES,))
    records = json.loads(save_returned_structures(tmp_path, [model]).read_text())["structures"]
    del records[0]["kinome_input"]
    path = tmp_path / "alphafold_kinome.json"

    def is_input(key):
        path.write_text(json.dumps({"source": "AlphaFold Kinome", "substrates": {key: [1]}}))
        return options_from_records(records, kinome_path=path)[0].kinome_input

    assert is_input(accession.lower())
    assert not is_input(conflict)
    assert not is_input("invalid")


def test_saved_evidence_only_restores_origins_for_matching_records(tmp_path):
    shared = replace(SUBSTRATE, accession="P31749", entry_id="1H10", chain="A")
    transport, _ = _transport(
        {"P04637": {"results": [_site(1, ("P31749", 0.9))]}, "P31749": {"results": []}},
        {"P31749": ["1H10_1", "2NEW_1"]},
        [_deposit("1H10", "P31749"), _deposit("2NEW", "P31749")],
    )
    rows, search = search_kinome([SUBSTRATE, shared], **transport)
    search.save(tmp_path)
    path = tmp_path / "alphafold_kinome.json"
    legacy = json.loads(save_returned_structures(tmp_path, rows).read_text())["structures"]
    for record in legacy:
        del record["kinome_input"]

    def origins(records):
        return [r.kinome_input for r in options_from_records(records, kinome_path=path)]

    assert origins(legacy) == [True, True, False]
    assert origins(legacy[::-1]) == [False, True, True]
    assert origins([dict(r, number=n) for n, r in enumerate(legacy[::-1], 1)]) == [False, True, True]
    assert origins([legacy[0], dict(legacy[1], accession="P31749-2"), legacy[2]]) == [True, False, False]
    assert origins([*legacy, dict(legacy[1], number=4)]) == [True, True, False, False]
    # An invalid identity table must never fall back to trusting positions.
    evidence = json.loads(path.read_text())
    for invalid in (None, {}, [], [False, "bad", 3]):
        path.write_text(json.dumps(dict(evidence, row_keys=invalid)))
        assert origins(legacy) == [True, False, False]
        assert origins([legacy[0], dict(legacy[1], kinome_input=True)]) == [True, True]
    del evidence["row_keys"]
    path.write_text(json.dumps(evidence))
    assert origins(legacy) == [True, True, False]
    assert origins(legacy[::-1]) == [False, True, True]
    for stale_number in (1, 3, "2", None):
        assert origins([legacy[0], dict(legacy[1], number=stale_number)]) == [True, False]
    assert origins([legacy[0], dict(legacy[1], selector=legacy[0]["selector"])]) == [True, False]


def test_saved_checklist_opens_without_a_disease_and_new_imports_follow_saved_numbers(tmp_path, monkeypatch):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    stale = replace(SUBSTRATE, entry_id="1OLD", accession="Q00987", campaigns=("Proteins", KINASES), kinome_input=False)
    saved = save_returned_structures(tmp_path, [replace(SUBSTRATE, group="rna", entry_id="1RNA"), SUBSTRATE, stale])
    output = tmp_path / "reopened"
    transport, calls = _transport({"P04637": {"results": []}}, {})
    pages = []

    def exchange(page):
        pages.append(page)
        if len(pages) == 1:
            assert 'name="disease" value="" required' not in page
            assert f'name="structures_json" value="{saved}"' in page
            return {"structures_json": [str(saved)], "out_dir": [str(output)], "binder_kind": ["protein"]}
        if len(pages) == 2:
            assert f"{KINASES}: 0 structures." in page and "No high or very high" in page
            return {"pick": ["2"]}
        assert len(pages) == 3 and 'name="generate_with"' in page
        assert "No high or very high confidence predictions." in page
        return {"accept": ["count"], "generations_per_structure": ["0"]}

    assert (
        cli.main(
            ["--ui", "--structures-json", str(saved)],
            exchange=exchange,
            read_json=transport["read"],
            post=_unused,
            get=_unused,
            read_line=refuse_prompt,
            runner=_unused,
            fetch=lambda row: b"data_test\n#\n" if row == SUBSTRATE else _unused(row),
        )
        == 0
    )
    assert len(pages) == 3 and calls == [_url("P04637")]
    refreshed = output / "returned_structures.json"
    assert _reopen(refreshed)[2] == replace(stale, campaigns=("Proteins",))

    extra = tmp_path / "ids.csv"
    extra.write_text("P00533\n")
    upload = tmp_path / "local.cif"
    upload.write_text("data_local\n#\n")
    reported = {}
    assert (
        cli.main(
            [
                "--structures-json",
                str(refreshed),
                "--structures-csv",
                str(extra),
                "--target-structure",
                str(upload),
                "--out-dir",
                str(tmp_path / "combined"),
            ],
            report=reported.__setitem__,
            post=_unused,
            get=_unused,
            read_line=refuse_prompt,
            runner=_unused,
            fetch=_unused,
        )
        == 0
    )
    assert [row["entry_id"] for row in reported["structure_options"]] == [
        "1RNA",
        "1YCR",
        "1OLD",
        "AF-P00533-F1",
        "local",
    ]


@pytest.mark.parametrize("review", [True, False])
def test_kinase_overlap_and_structure_filters(review):
    transport, _ = _transport(
        {"P04637": {"results": [_site(15, ("P31749", 0.9), ("Q13535", 0.6))]}},
        {"P31749": ["1H10_1"], "Q13535": []},
        [_deposit("1H10", "P31749")],
        {"Q13535": [_model("Q13535")]},
    )
    rows, search = search_kinome([SUBSTRATE], **transport)
    assert rows[-1].predicted and rows[-1].source == "alphafold"
    fields = {"campaign": [KINASES]}

    def exchange(page):
        assert f'name="campaign" value="{KINASES}"' in page
        assert f'data-campaigns="Proteins|{KINASES}"' in page
        assert f"{KINASES}: 2 structures" in page
        assert "K&lt;P31749&gt;" in page and "K<P31749>" not in page
        assert "P04637</a>" in page and "<td>S15</td><td>high</td><td>0.9</td>" in page
        assert "do not demonstrate binding" in page and KINOME_LICENSE in page
        return fields

    panel = ui.OptionPanel(exchange)

    def picked():
        return panel.choose_structures(rows, reviewing={SUBSTRATE} if review else None, kinome=search)[2]

    assert picked() == "2,3"
    fields.update(predicted=["exclude"], pick=["3"])
    assert picked() == "2"
    fields["campaign"].append("Proteins")
    assert picked() == "1,2"
    fields.update(predicted=["include"], experimental=["exclude"])
    assert picked() == "3"


def test_choose_retry_and_review_use_one_search_and_one_saved_numbering(tmp_path, monkeypatch):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    source = tmp_path / "import.csv"
    source.write_text("P04637\n")
    output = tmp_path / "output"
    transport, calls = _transport(
        {"P04637": {"results": [_site(15, ("P31749", 0.9))]}},
        {"P31749": ["1H10_1"]},
        [_deposit("1H10", "P31749")],
    )
    fetched, pages = [], []

    def exchange(page):
        pages.append(page)
        if len(pages) == 1:
            return {"structures_csv": [str(source)], "out_dir": [str(output)], "binder_kind": ["protein"]}
        if len(pages) in (2, 3, 5):
            assert "S15" in page and f"{KINASES}: 1 structure." in page
            assert (output / "alphafold_kinome.json").is_file()
            if len(pages) == 2:
                assert 'name="pick" value="1" checked' in page
                return {"next": ["ask"]}
            if len(pages) == 5:
                assert 'name="pick" value="2" checked' in page and "Review selected structures" in page
            return {"campaign": [KINASES]}
        assert 'name="generate_with"' in page
        assert 'Predicted kinase <b translate="no">P31749</b>' in page
        assert "Phosphosites <b>" not in page
        if len(pages) == 4:
            return {"__nav": ["review_selection"]}
        assert len(pages) == 6
        return {"accept": ["count"], "generations_per_structure": ["0"]}

    code = cli.main(
        ["--ui"],
        exchange=exchange,
        read_json=transport["read"],
        post=transport["post"],
        get=_unused,
        read_line=refuse_prompt,
        runner=_unused,
        fetch=lambda row: fetched.append(row.entry_id) or b"data_test\n#\n",
    )
    assert code == 0 and len(pages) == 6
    assert calls == [_url("P04637"), "P31749", ("1H10",)] and fetched == ["1H10"]
    returned = json.loads((output / "returned_structures.json").read_text())["structures"]
    assert [r["entry_id"] for r in returned] == ["AF-P04637-F1", "1H10"]
    assert KINASES in returned[1]["campaigns"]
    assert json.loads((output / "alphafold_kinome.json").read_text())["matches"] == {"P31749": [2]}


def test_mixed_saved_rows_keep_their_numbers_through_search_individual_picks_and_review(tmp_path, monkeypatch, capsys):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setenv("XAI_API_KEY", "test-key")
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    dna = replace(SUBSTRATE, group="dna", entry_id="1DNA", accession="DNA")
    stale = replace(SUBSTRATE, entry_id="1OLD", accession="Q00987", campaigns=("Proteins", KINASES), kinome_input=False)
    saved = save_returned_structures(tmp_path, [dna, SUBSTRATE, SUBSTRATE, stale])
    output = tmp_path / "refresh"
    transport, calls = _transport(
        {"P04637": {"results": [_site(15, ("P31749", 0.9))]}},
        {"P31749": ["1H10_1"]},
        [_deposit("1H10", "P31749")],
    )
    monkeypatch.setattr(cli, "collect_record_scores", lambda *args, **kwargs: ({}, {}))
    added = replace(SUBSTRATE, entry_id="3NEW", accession="P00533", source="llm")
    monkeypatch.setattr(cli, "missing_structures", lambda *args, **kwargs: ([added], {}))
    pages, fetched, reported = [], [], {}

    def exchange(page):
        pages.append(page)
        if len(pages) == 1:
            return {
                "disease": ["Asthma"],
                "catalog": [str(asthma_catalog(tmp_path))],
                "accept_only": ["yes"],
                "structures_json": [str(saved)],
                "out_dir": [str(output)],
                "binder_kind": ["protein"],
            }
        if len(pages) in (2, 3, 5):
            assert "1. 1DNA" in page and "2. 1YCR" in page and "3. 1YCR" in page
            assert "4. 1OLD" in page and "5. 1H10" in page and f"{KINASES}: 1 structure." in page
            if len(pages) == 2:
                return {"model": ["grok|grok-4.7"], "next": ["missing"]}
            assert "6. 3NEW" in page
            if len(pages) == 3:
                return {"pick": ["3", "5"]}
            assert "Review selected structures" in page
            assert 'name="pick" value="2" checked' not in page
            assert 'name="pick" value="3" checked' in page and 'name="pick" value="5" checked' in page
            return {"pick": ["2", "3", "6"], "campaign": [KINASES]}
        assert 'name="generate_with"' in page
        if len(pages) == 4:
            return {"__nav": ["review_selection"]}
        assert len(pages) == 6
        return {"accept": ["count"], "generations_per_structure": ["0"]}

    code = cli.main(
        ["--ui"],
        exchange=exchange,
        read_json=transport["read"],
        post=transport["post"],
        get=_unused,
        read_line=refuse_prompt,
        runner=_unused,
        fetch=lambda row: fetched.append(row.entry_id) or b"data_test\n#\n",
        report=reported.__setitem__,
    )
    assert code == 0 and len(pages) == 6
    assert calls == [_url("P04637"), "P31749", ("1H10",)]
    assert fetched == ["1YCR", "1H10", "3NEW"]
    assert "1. 1DNA" in capsys.readouterr().out
    reopened = _reopen(output / "returned_structures.json")
    assert [row.entry_id for row in reopened] == ["1DNA", "1YCR", "1YCR", "1OLD", "1H10", "3NEW"]
    assert [row.kinome_input for row in reopened] == [True, True, True, False, False, False]
    assert options_from_records(reported["structure_options"]) == reopened[:5]
    choice = cli._choose(reopened, take_all=True, picks=None)
    assert choice.numbers == {1, 2, 3, 4, 5, 6}
    assert choice.downloads == [reopened[0], reopened[1], *reopened[3:]]
    refreshed, result = search_kinome(reopened, **transport)
    assert refreshed == reopened and result.matches == {"P31749": [5]}
    assert result.substrates == {"P04637": [2, 3]}


def test_duplicate_checks_survive_retry_and_review_but_download_once(tmp_path, monkeypatch):
    block_live_calls(monkeypatch)
    monkeypatch.setenv("RFD4_KEY_DIR", str(tmp_path / "keys"))
    monkeypatch.setattr(cli.HotspotPreview, "start", lambda self: None)
    saved = save_returned_structures(tmp_path, [SUBSTRATE, SUBSTRATE])
    transport, calls = _transport({"P04637": {"results": []}}, {})
    downloaded = []
    replies = iter(
        [
            {"structures_json": [str(saved)], "out_dir": [str(tmp_path / "run")], "binder_kind": ["protein"]},
            {"pick": ["1", "2"], "next": ["ask"]},
            {"pick": ["1", "2"]},
            {"__nav": ["review_selection"]},
            {"pick": ["2"]},
            {"__nav": ["review_selection"]},
            {"pick": ["2"]},
            {"accept": ["count"], "generations_per_structure": ["0"]},
        ]
    )
    checks = []

    def exchange(page):
        if 'name="pick"' in page:
            checks.append([n for n in (1, 2) if f'name="pick" value="{n}" checked' in page])
        return next(replies)

    assert (
        cli.main(
            ["--ui", "--structures-json", str(saved)],
            exchange=exchange,
            read_json=transport["read"],
            post=_unused,
            get=_unused,
            read_line=refuse_prompt,
            runner=_unused,
            fetch=lambda row: downloaded.append(row) or b"data_test\n#\n",
        )
        == 0
    )
    assert checks == [[], [1, 2], [1, 2], [2]]
    assert downloaded == [SUBSTRATE]
    assert calls == [_url("P04637")]


def test_failed_checklist_refresh_leaves_previous_file_intact(tmp_path, monkeypatch):
    saved = save_returned_structures(tmp_path, [SUBSTRATE])
    previous = saved.read_bytes()
    write = Path.write_text

    def interrupted(path, text, **kwargs):
        write(path, text[:10], **kwargs)
        raise OSError("disk full")

    monkeypatch.setattr(Path, "write_text", interrupted)
    with pytest.raises(OSError, match="disk full"):
        save_returned_structures(tmp_path, [SUBSTRATE, SUBSTRATE])
    assert saved.read_bytes() == previous
    assert list(tmp_path.iterdir()) == [saved]
