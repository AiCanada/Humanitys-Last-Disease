"""The closed page's screen, one tab per check.

The sentences in ``format_screen_lines`` stay available as the technical
record. This view is what a person reads: the verdict, which side of the scale
is favorable, the stored number drawn on that scale, and -- for a check with no
result -- the file or flag that would give it one.

Every chart is drawn from numbers the screen already stored. Nothing here
measures anything, and a chart is never drawn from a number that is absent: an
axis with no measurement draws its scale and says so, because an empty gauge
that looks like a full one reads as a result.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
from collections.abc import Mapping, Sequence
from html import escape
from string import Formatter

from rfproteina.disease import local_screen_readings, local_screens
from rfproteina.disease.cellgemma_infer import expression_scope_issues
from rfproteina.disease.chemical import MOTIF_NAMES
from rfproteina.disease.coevolution import (
    COEVOLUTION_FILE_LIMIT,
    COEVOLUTION_ROW_LIMIT,
    COEVOLUTION_SENTENCES,
    HUMAN_TOXICITY_SCOPE,
)
from rfproteina.disease.combinations import HIT_NM, PANEL_NM_SOURCE_DEFAULT, panel_cut, panel_cut_source
from rfproteina.disease.developability import ORACLE_FILE_LIMIT, ORACLE_ROW_LIMIT
from rfproteina.disease.liability import (
    _DENSITY_METHOD,
    _DR_MEDIAN_MAX,
    _MHC_I_IC50,
    _MHC_I_RANK,
    _MHC_II_IC50,
    _MHC_II_RANK,
    SUPPLIED_METHOD,
)
from rfproteina.disease.mcp_api import (
    _AXIS_GROUPS,
    _CURATED_SOURCE,
    _ames_view,
    _bond_angle_view,
    _caco2_view,
    _delphi_view,
    _dili_view,
    _httk_view,
    _microsomal_clearance_view,
    _molprobity_view,
    _pdbcheck_view,
    _peptide_rbc_view,
    _redact,
)
from rfproteina.disease.modality import HALF_LIFE_PHRASES, TRIAGE_MOTIFS, component_label
from rfproteina.disease.oligo import (
    _CONSENSUS_METHOD,
    _HUMAN_HEXAMER,
    _MURINE_MOTIF,
    SEED_WIDTH,
    TRANSCRIPTOME_FILE_LIMIT,
    TRANSCRIPTOME_MIN_BASES,
)
from rfproteina.disease.screen import _GRAVY_MAX, _INSTABILITY_MAX, _METRICS_FILE_LIMIT, one_token

# Each sentence keeps a number with its native scale, condition and unit.
_SNAPSHOT_SENTENCES = {
    **dict.fromkeys(local_screens.BY_KEY, ()),
    "tox21_interference": ("The reference has a deposited observation in {observed_conditions} of "
                           "{total_conditions} conditions for the matched chemical form.",),
    "cellgemma": (),
    "tcplfit2": (
        "Across {distinct_concentrations} concentrations, assay {assay_id} gave an activity score of {hitcall} "
        "on a scale from 0 to 1.",
    ),
    "chembl_structure_check": (
        "The issue count for the submitted drawing was {issue_count}. Its highest file-quality penalty was "
        "{highest_penalty}.",
    ),
    "biogen_solubility": (),
    "usalign": (
        "The two structures lined up over {aligned_length} building blocks. The candidate chain has {query_length} "
        "and the reference chain has {reference_length}.",
        "Against {reference_id}, the shape match scored {query_tm_score} using the candidate length and "
        "{reference_tm_score} using the reference length, on a scale up to 1. The distance error across matched "
        "positions was {rmsd_angstrom} angstroms.",
    ),
    "msbuddy": ("The proposed formula is {nominated_formula}. The measured ion {adduct} had a mass-to-charge "
                "ratio of {precursor_mz}.",),
    "dssp4": ("DSSP classified the backbone shapes of {residue_count} amino acids in the submitted structure.",),
    "copairs": ("Repeat measurements were ranked by resemblance across plates. Their average retrieval score "
                "was {mean_average_precision} on a scale up to 1, using {scored_candidate_profiles} of "
                "{candidate_profiles} candidate profiles at condition {condition_id}.",
                "The comparison included {comparison_profiles} profiles from other treatments."),
    "thunor": ("In {cell_line} at {concentration_molar} moles per litre, median growth was "
               "{treated_median_doublings_per_hour} doublings per hour in treated wells and "
               "{control_median_doublings_per_hour} in zero-dose controls.",
               "The estimate used {treated_fitted_wells} of {treated_wells} treated wells and "
               "{control_fitted_wells} of {control_wells} control wells."),
    "pybmds": ("For {endpoint}, the fitted benchmark dose was {bmd} {dose_unit}.",
               "The lower and upper dose limits were {bmdl} and {bmdu} {dose_unit}."),
    "pknca": (),
}


def _snapshot_text(value: object) -> str:
    if isinstance(value, str):
        return " ".join(str(_redact(value[:512])).split())
    if isinstance(value, float | int) and not isinstance(value, bool):
        if isinstance(value, int):
            return str(value) if value.bit_length() <= 64 else ""
        if math.isfinite(value):
            return f"{value:.6g}"
    return ""


def _snapshot_sentence(template: str, record: Mapping) -> str:
    fields = {
        name: _snapshot_text(record.get(name))
        for _, name, _, _ in Formatter().parse(template) if name is not None
    }
    return template.format_map(fields) if all(fields.values()) else ""


def _solubility_amount(record: Mapping) -> str:
    if record.get("unit") != "log10(ug/mL)":
        return ""
    relation = _snapshot_text(record.get("relation"))
    qualifier = {"<": "less than ", "<=": "at most ", ">": "more than ", ">=": "at least ", "=": "about "}.get(relation)
    value = record.get("log10_solubility")
    if qualifier is None or type(value) not in (int, float) or not _snapshot_text(value):
        return ""
    try:
        amount = 10.0 ** value
    except OverflowError:
        return ""
    if not math.isfinite(amount) or amount == 0:
        return ""
    unit = "microgram" if amount == 1 else "micrograms"
    return f"That corresponds to {qualifier}{amount:.6g} {unit} of compound per millilitre."


def _pknca_result_lines(record: Mapping) -> list[str]:
    descriptions = {"auclast": "exposure through the last measurable sample",
                    "cmax": "highest sampled concentration", "tmax": "time of the highest sampled concentration",
                    "tfirst": "time of the first measurable sample", "tlast": "time of the last measurable sample"}
    lines = []
    rows = record.get("records")
    if isinstance(rows, list):
        for row in rows:
            values = _dict(row)
            description = descriptions.get(_snapshot_text(values.get("parameter")))
            if not description or values.get("exclusion"):
                continue
            interval = ("from {start} {time_unit} onward" if values.get("end") == "Inf"
                        else "{start} to {end} {time_unit}")
            line = _snapshot_sentence(
                "Subject {subject}, " + interval + ", " + description + " ({parameter} {value} {unit}).",
                {**values, "time_unit": record.get("interval_time_unit")},
            )
            if line:
                lines.append(line)
                if len(lines) == 5:
                    break
        if len(rows) > 5:
            lines.append(f"The source table contains {len(rows)} matched rows.")
    if record.get("excluded_count") == 1:
        lines.append("One estimate was excluded or missing.")
    elif record.get("excluded_count"):
        lines.append(_snapshot_sentence("{excluded_count} estimates were excluded or missing.", record))
    return lines


def _cellgemma_scale(dataset: str | None) -> str:
    return "L1000 processed-expression scale" if dataset == "l1000" else "normalized log-expression scale"


def _cellgemma_result_lines(record: Mapping) -> list[str]:
    context = _snapshot_sentence(
        "This sample used {control_source} with the {dataset} {decoder_family_label} assay decoder.", record)
    lines = [context or _snapshot_sentence("This sample used the {dataset} decoder ({control_source}).", record)]
    if record.get("revision_source") == "unverified":
        lines.append("The local model files could not be attributed to a single download revision.")
    elif record.get("revision_source") and record.get("revision") != record.get("expected_revision"):
        lines.append("The local download records identify a different revision from the screen's reference release.")
    count = record.get("perturbation_count")
    kinds = _snapshot_text(record.get("perturbation_kinds")).replace("_", " ")
    if type(count) is int and count > 0 and _snapshot_text(count) and kinds:
        entries = "entry" if count == 1 else "entries"
        lines.append(f"The perturbation list had {count} {entries} ({kinds}).")
    supplied = record.get("control_source") == "supplied control file"
    if supplied:
        lines.append("The comparison uses the supplied control profile. Its source determines "
                     "how closely it represents untreated cells in this assay.")
    if record.get("control_source_sha256"):
        lines.append(
            _snapshot_sentence("The source record identifies the reference as {control_source_dataset}.", record)
        )
        if record.get("control_assay_matched") is None:
            lines.append("The source record does not confirm whether the reference and decoder share an assay.")
    scope_issues = expression_scope_issues(record)
    blocker = _snapshot_text(record.get("blocker")) if record.get("status") == "partial" else ""
    for issue in scope_issues:
        if issue not in blocker:
            lines.append(issue)
    if (type(record.get("up_count")) is int and record["up_count"] == 0
            and type(record.get("down_count")) is int and record["down_count"] == 0):
        return [*lines, "The sample contained no recognized signed genes. The cell's response remains unknown."]
    lines.append(_snapshot_sentence(
        "CellGemma named {up_count} upregulated and {down_count} downregulated entries relative to the "
        "typical response in this dataset. Each appearance counts once.", record))
    lines.append(_snapshot_sentence("The number of distinct genes in this sample was {distinct_gene_count}.", record))
    discarded = record.get("discarded_token_count")
    if type(discarded) is int and discarded > 0 and _snapshot_text(discarded):
        noun = "item" if discarded == 1 else "items"
        lines.append(f"The reader excluded {discarded} output {noun} it could not match to a signed gene "
                     "in this dataset.")
    if type(record.get("repeated_gene_count")) is int and record["repeated_gene_count"] > 0:
        lines.append(_snapshot_sentence("The number appearing more than once was {repeated_gene_count}.", record))
    if type(record.get("conflicting_gene_count")) is int and record["conflicting_gene_count"] > 0:
        lines.append(_snapshot_sentence("The number listed in both directions was {conflicting_gene_count}. "
                                        "This sample gives no single direction for those genes.", record))
    lines.append(_snapshot_sentence(
        "The first named gene was {first_gene} ({first_direction}) relative to the typical response.", record))
    if (record.get("ended_with_stop_token") is True and record.get("decoder_matches_perturbations") is True
            and not scope_issues):
        control = "supplied control profile" if supplied else "reference control profile"
        scale = _cellgemma_scale(record.get("dataset"))
        lines.append(_snapshot_sentence(
            f"For that gene, the predicted change from the {control} was {{first_lfc}} "
            f"on the {scale}.", record))
    elif "ended_with_stop_token" not in record:
        limit = record.get("max_new_tokens")
        generated = record.get("generated_token_count")
        if type(limit) is int and limit > 0 and type(generated) is int and generated == limit:
            lines.append("The sample used its entire output allowance.")
        lines.append("This earlier record did not capture whether the sampled list finished.")
    return lines


def _cellgemma_explorer(size: int, decoded: int) -> str:
    """Enhance an existing verified CSV on demand. No second copy of the gene data."""
    return f"""
<details class="cellgemma-profile" data-genes="{size}" data-decoded="{decoded}" hidden>
  <summary>Explore expression profile</summary>
  <div class="cg-body">
    <p class="cg-guide">Decoded genes have a model estimate. Other genes retain the dataset baseline.</p>
    <div class="cg-filters">
      <label>Gene symbol
        <input data-cg="query" type="search" placeholder="Find a gene" maxlength="32"
               autocomplete="off" spellcheck="false" enterkeyhint="search">
      </label>
      <label>Source
        <select data-cg="source" aria-label="Estimate source">
          <option value="all">All</option>
          <option value="decoder">Decoded</option>
          <option value="mean_baseline">Baseline</option>
        </select>
      </label>
      <label>Vs. control
        <select data-cg="sign" aria-label="Change from control">
          <option value="all">All</option>
          <option value="positive">Higher</option>
          <option value="negative">Lower</option>
          <option value="zero">Unchanged</option>
        </select>
      </label>
      <label>Sort by
        <select data-cg="order">
          <option value="panel">Panel order</option>
          <option value="gene">Gene symbol</option>
          <option value="expression">Highest expression</option>
          <option value="magnitude">Largest absolute change</option>
          <option value="increase">Change, highest first</option>
          <option value="decrease">Change, lowest first</option>
        </select>
      </label>
    </div>
    <div class="cg-actions">
      <span role="status" aria-atomic="true"><span>Matches</span> <b data-cg="count" translate="no"></b></span>
      <button type="button" class="nav" data-cg="reset" aria-label="Clear filters">Reset</button>
      <button type="button" class="nav" data-cg="save">Save matches (CSV)</button>
    </div>
    <p data-cg="empty" hidden>No genes match these filters.</p>
    <div data-cg="results">
      <div class="cg-table" role="region" tabindex="0" aria-label="Full expression profile">
        <table>
          <thead><tr>
            <th scope="col">Gene</th>
            <th scope="col">Predicted expression</th>
            <th scope="col">Change from control</th>
          </tr></thead>
          <tbody></tbody>
        </table>
      </div>
      <div class="cg-pages">
        <button type="button" class="nav" data-cg="prev" aria-label="Previous page">Previous</button>
        <label>Page <input data-cg="page" type="text" inputmode="numeric" maxlength="5"
                           autocomplete="off" aria-label="Page number"></label>
        <span translate="no">/ <span data-cg="pages"></span></span>
        <button type="button" class="nav" data-cg="next" aria-label="Next page">Next</button>
      </div>
      <p class="cg-guide">Bars show change from control on one scale across the full profile.
      CSV files keep the original precision.</p>
    </div>
  </div>
  <p class="notice" data-cg="error" hidden>The profile table could not be opened. Reopen the saved result.</p>
</details>"""


def cellgemma_result_html(record: Mapping, *, local_profile: bool = False) -> str:
    """Keep the summary and per-gene preview on the same validated, bounded receipt."""
    from rfproteina.disease.mcp_cellgemma import project_cellgemma

    view = project_cellgemma(record)
    summary = "".join(f"<p>{_esc(line)}</p>" for line in view["interpretation"])
    if view["status"] == "untested":
        return summary
    generated, limit = view.get("generated_token_count"), view.get("max_new_tokens")
    metrics = []
    if type(generated) is int and type(limit) is int and 0 <= generated <= limit and limit > 0:
        metrics.append(("Generated tokens", f"{generated:,} / {limit:,}"))
    download = ""
    if local_profile and "expression_profile" in record:
        import base64

        from rfproteina.disease.cellgemma import profile_csv

        data = profile_csv(record)
        if data is None:
            return '<p class="screen-readout">The full expression profile could not be verified.</p>'
        else:
            profile = record["expression_profile"]
            count = len(profile["genes"])
            decoded = len(profile["decoded_indices"])
            link = base64.b64encode(data).decode("ascii")
            metrics.extend([
                ("Genes in profile", f"{count:,}"), ("Decoded genes", f"{decoded:,}"),
                ("Baseline only", f"{count - decoded:,}"),
            ])
            download = (
                f'<a class="cellgemma-download" download="cellgemma-expression.csv" href="data:text/csv;base64,{link}">'
                'Download expression profile (CSV)</a>'
                + _cellgemma_explorer(count, decoded)
            )
    if metrics:
        items = "".join(f"<div><dt>{label}</dt><dd>{value}</dd></div>" for label, value in metrics)
        summary += f'<dl class="cellgemma-metrics">{items}</dl>'
    summary += download
    genes = view.get("genes", [])
    count = len(genes)
    omitted = view.get("gene_rows_omitted", 0)
    coverage = f" Showing {count} of {count + omitted} recorded entries." if omitted else ""
    if not genes:
        return summary + f'<p class="hint">No per-gene results are available.{coverage}</p>'

    dataset = view.get("dataset")
    control = view.get("control_source", "source unavailable")
    context = f"Dataset — {dataset or 'unavailable'}. Control — {control}."
    if any("predicted_expression" in gene for gene in genes):
        context += f" Expression and change use the {_cellgemma_scale(dataset)}."
    rows = []
    for gene in genes:
        expression = _snapshot_text(gene.get("predicted_expression")) or "Unavailable"
        change = _snapshot_text(gene.get("predicted_lfc")) or "Unavailable"
        rows.append(
            f'<tr><th scope="row">{_esc(gene["symbol"])}</th><td>{_esc(gene["direction"].capitalize())}</td>'
            f'<td>{gene["model_rank"]}</td><td>{expression}</td><td>{change}</td></tr>'
        )
    state = "Partial result" if view["status"] == "partial" else "Reported result"
    return (
        summary + '<details class="cellgemma-genes"><summary>CellGemma residuals by gene</summary>'
        f'<p>{state}. {_esc(context)}{coverage}</p>'
        '<p>Up and down compare each gene with the typical response in this dataset. '
        'The change from the control can have the opposite sign. Ranks start at zero in each direction.</p>'
        '<div tabindex="0" role="region" aria-label="CellGemma gene results"><table><thead><tr>'
        '<th scope="col">Gene</th><th scope="col">Direction vs. dataset average</th>'
        '<th scope="col">Rank in direction</th><th scope="col">Predicted expression</th>'
        '<th scope="col">Change from control</th></tr></thead><tbody>'
        + "".join(rows) + '</tbody></table></div></details>'
    )


def catalogue_result_lines(key: str, record: Mapping) -> list[str]:
    """Explain a live or saved reading in its own units, preserving qualifiers and missing values."""
    templates = _SNAPSHOT_SENTENCES.get(key)
    status = record.get("status")
    if templates is None or status not in ("reported", "partial", "untested"):
        return []
    blocker = _snapshot_text(record.get("blocker")) if status in ("partial", "untested") else ""
    blocker = _BLOCKERS.get(blocker, blocker)
    if status == "untested":
        if key == "tcplfit2" and record.get("source_activity_call") in ("active", "inactive"):
            classification = f"The source classified this result as {record['source_activity_call']}."
            return [line for line in (blocker, classification) if line]
        return [blocker] if blocker else []
    lines = [_snapshot_sentence(template, record) for template in templates]
    if key in local_screens.BY_KEY:
        provider = local_screens.BY_KEY[key]
        if not local_screen_readings.valid_record(key, record):
            return [provider.blocked or local_screen_readings.INCOMPLETE]
        for sample in record["samples"]:
            name = _snapshot_text(sample.get("candidate_id")) or "Candidate"
            if sample["status"] == "reported":
                reading = ", ".join(local_screen_readings.fields(key, sample["values"]))
                lines.append(f"{name} — {reading}.")
            elif reason := _snapshot_text(sample.get("blocker")):
                if reason in _BLOCKERS:
                    reason = " ".join(_blocker_lines(reason))
                lines.append(f"{name} — {reason}")
        lines.append(provider.limitation)
    elif key == "cellgemma":
        lines.extend(_cellgemma_result_lines(record))
    elif key == "tox21_interference":
        lines.extend(_tox21_call_lines(record))
    elif key == "tcplfit2":
        call = record.get("source_activity_call")
        lines.append(f"The source classified this result as {call}." if call in ("active", "inactive")
                     else "The source's active or inactive classification is unavailable.")
        context = _snapshot_text(record.get("ac50_context"))
        if call == "inactive":
            context = context.removeprefix("The source classified this series as inactive.").strip()
        elif call == "unknown":
            context = context.removesuffix("The source supplied no binary activity call.").strip()
        lines.append(context)
        lines.append(_snapshot_sentence("The fitted halfway-response concentration (AC50) was "
                                        "{ac50} {concentration_unit}.", record))
    elif key == "chembl_structure_check" and isinstance(record.get("issues"), list):
        for issue in record["issues"][:3]:
            lines.append(_snapshot_sentence("The checker flagged {finding} (penalty {penalty}).", _dict(issue)))
    elif key == "biogen_solubility":
        value = record.get("log10_solubility")
        if (record.get("solubility_ph") == 6.8 and record.get("relation") in ("=", "<", "<=", ">", ">=")
                and record.get("unit") == "log10(ug/mL)" and type(value) in (int, float) and _snapshot_text(value)):
            lines.append(f"Solubility at pH 6.8 was {record['relation']} {value} log10(ug/mL).")
            lines.append(_solubility_amount(record))
    elif key == "msbuddy":
        formulas = record.get("ranked_formulas")
        if isinstance(formulas, list) and formulas and "nominated_formula_rank" in record:
            rank = _snapshot_text(record["nominated_formula_rank"])
            lines.append(f"The proposed atom counts ranked {rank} of {len(formulas)} reported formulas." if rank
                         else "The proposed atom counts did not occur among the reported formulas.")
            if len(formulas) <= 5 and all(isinstance(item, str) for item in formulas):
                lines.append("In rank order, msbuddy reported " + ", ".join(map(_snapshot_text, formulas)) + ".")
            error = record.get("top_formula_estimated_fdr")
            if type(error) in (float, int) and 0 <= error <= 1:
                lines.append(f"The estimated error for the first formula was {error}.")
    elif key == "dssp4":
        if record.get("residue_index") == "derived":
            lines.append("DSSP used a temporary position index verified against the atom and polymer records. "
                         "The original file was unchanged.")
        names = {"H": "Alpha helix", "B": "Isolated strand bridge", "E": "Extended strand", "G": "3-10 helix",
                 "I": "Pi helix", "P": "Polyproline II helix", "T": "Turn", "S": "Bend", "unassigned": "Unassigned"}
        counts = _dict(record.get("assignment_counts"))
        lines.extend(f"{name} ({_snapshot_text(counts[code])})." for code, name in names.items()
                     if type(counts.get(code)) is int and _snapshot_text(counts[code]))
    elif key == "pknca":
        lines.extend(_pknca_result_lines(record))
    elif key == "thunor":
        rate = record.get("treated_median_doublings_per_hour")
        if type(rate) in (float, int) and rate < 0 and _snapshot_text(rate):
            lines.append("The negative median points to falling counts during the fitted time windows. "
                         "To check for a net loss of cells in treated wells from start to finish, "
                         "compare their first and last counts.")
    elif key == "pybmds":
        p = record.get("goodness_of_fit_p_value")
        if type(p) in (float, int) and 0 <= p <= 1:
            lines.append(f"The logistic goodness-of-fit p-value was {p}.")
        for field, phrase in (("benchmark_extra_risk", "The model was fitted for {:.3g}% extra risk above background."),
                              ("one_sided_confidence", "Each one-sided confidence limit uses {:.3g}% confidence.")):
            fraction = record.get(field)
            if type(fraction) in (int, float) and 0 < fraction <= 1:
                lines.append(phrase.format(100 * fraction))
    if status == "partial":
        lines.append(blocker)
    return [line for line in lines if line]


def _tox21_call_lines(record: Mapping) -> list[str]:
    active, differing = [], []
    outcomes = set()
    missing_samples = False
    conditions = record.get("conditions")
    if not isinstance(conditions, list):
        return []
    for condition in conditions:
        fields = _dict(condition)
        if isinstance(fields.get("missing_sample_ids"), list) and fields["missing_sample_ids"]:
            missing_samples = True
        observations = fields.get("observations")
        if not isinstance(observations, list):
            continue
        calls = {_snapshot_text(_dict(row).get("outcome")) for row in observations} - {""}
        label = _snapshot_text(fields.get("label"))
        outcomes.update(calls)
        if label and "Active" in calls:
            active.append(label)
        if label and len(calls) > 1:
            differing.append(label)
    identity_note = _snapshot_text(record.get("identity_note"))
    lines = [identity_note] if identity_note else []
    if active:
        lines.append("Tox21 called at least one sample active in " + ", ".join(active) + ".")
    if differing:
        lines.append("Samples of this chemical form received different calls in " + ", ".join(differing) + ".")
    if "Inconclusive" in outcomes:
        lines.append("An inconclusive call means the experiment left the result uncertain, "
                     "even when the fitted curve has a numerical potency.")
    if outcomes == {"Inactive"}:
        lines.append("All recorded samples were called inactive in the conditions with a deposited result.")
    if missing_samples:
        lines.append("Some sample and condition combinations have no deposited result. "
                     "Those experiments have an unknown outcome for the selected sample.")
    return lines


def _tox21_replicate_text(replicate: dict) -> str:
    number = replicate.get("replicate")
    if type(number) is not int or number < 1:
        return ""
    readings = []
    phenotype = _snapshot_text(replicate.get("phenotype"))
    if phenotype:
        readings.append(phenotype)
    potency = replicate.get("potency_um")
    potency_text = _snapshot_text(potency) if type(potency) in (int, float) else ""
    if potency_text:
        readings.append(f"fitted potency {potency_text} µM")
    return f"Repeat {number} — " + ", ".join(readings) if readings else ""


def tox21_conditions_html(record: Mapping) -> str:
    """Show the original call and its repeat readings together, even when they disagree."""
    if record.get("status") not in ("reported", "partial") or not isinstance(record.get("conditions"), list):
        return ""
    rows = []
    for condition in record["conditions"]:
        fields = _dict(condition)
        aid = fields.get("aid")
        label = _snapshot_text(fields.get("label"))
        if type(aid) is not int or aid <= 0 or not label:
            continue
        assay = f'<a href="https://pubchem.ncbi.nlm.nih.gov/bioassay/{aid}">{_esc(label)}</a>'
        observations = fields.get("observations")
        for observation in observations if isinstance(observations, list) else ():
            observed = _dict(observation)
            sid = observed.get("sid")
            outcome = _snapshot_text(observed.get("outcome"))
            if type(sid) is not int or sid <= 0 or not outcome:
                continue
            replicates = observed.get("replicates")
            readings = [_tox21_replicate_text(_dict(r)) for r in replicates] if isinstance(replicates, list) else []
            readings_html = "<br>".join(_esc(reading) for reading in readings if reading)
            rows.append(f"<tr><th scope=\"row\">{assay}</th><td>{sid}</td><td>{_esc(outcome)}</td>"
                        f"<td>{readings_html or 'No replicate reading supplied'}</td></tr>")
        missing = fields.get("missing_sample_ids")
        for sid in missing if isinstance(missing, list) else ():
            if type(sid) is int and sid > 0:
                rows.append(f'<tr><th scope="row">{assay}</th><td>{sid}</td>'
                            '<td colspan="2">No deposited observation for this sample</td></tr>')
    if not rows:
        return ""
    return ('<details class="tox21-conditions"><summary>Results by assay condition and tested sample</summary>'
            '<div tabindex="0" role="region" aria-label="Tox21 assay results"><table><thead><tr>'
            '<th scope="col">Condition</th><th scope="col">PubChem sample ID</th><th scope="col">Deposited outcome</th>'
            '<th scope="col">Replicate readings</th></tr></thead><tbody>' + "".join(rows) + '</tbody></table></div>'
            '</details>')


def recorded_observations_html(measurement: Mapping) -> str:
    """Display the attributed readings retained by the recorded-evidence screen."""
    status = measurement.get("status")
    if status not in ("recorded", "untested"):
        return ""
    observations = measurement.get("observations")
    rows = observations if isinstance(observations, list) else []
    items = []
    if status == "recorded":
        for row in rows:
            if not isinstance(row, Mapping):
                continue
            value = row.get("value")
            candidate = row.get("candidate_id")
            endpoint = row.get("endpoint")
            if not (isinstance(candidate, str) and candidate.strip() and isinstance(endpoint, str) and endpoint.strip()
                    and type(value) in (int, float) and _snapshot_text(value)):
                continue
            unit = row.get("unit")
            unit_label = _esc(unit) if isinstance(unit, str) and unit.strip() else "(unit not supplied)"
            items.append(f"<li><strong>{_esc(candidate)}</strong> &middot; {_esc(endpoint)} &mdash; "
                         f"{_esc(value)} {unit_label}</li>")
            if len(items) == 8:
                break

    omitted = _whole(measurement.get("omitted_observations")) or 0
    counted = sum(_whole(measurement.get(key)) or 0
                  for key in ("attached_observations", "metric_cells", "sample_observations"))
    total = max(counted, len(rows) + omitted)
    if items:
        noun = "reading" if total == 1 else "readings"
        parts = [f"<p>Showing {len(items)} of {total} recorded {noun} for this selection. "
                 "The labels and units come from the supplied record.</p>",
                 '<ul style="overflow-wrap:anywhere">' + "".join(items) + "</ul>"]
    elif status == "recorded" and total:
        noun = "reading" if total == 1 else "readings"
        parts = [f"<p>The record counted {total} {noun}. No individual numeric value is available to display.</p>"]
    else:
        parts = ["<p>No numeric reading is available for this selection.</p>"]
    if omitted:
        noun = "reading" if omitted == 1 else "readings"
        parts.append(f"<p>The stored list leaves out {omitted} {noun} included in the total.</p>")
    unmatched = _whole(measurement.get("unmatched_observations"))
    if unmatched:
        noun = "row" if unmatched == 1 else "rows"
        parts.append(f"<p>The reader left out {unmatched} other {noun} because the candidate name could "
                     "not be matched to this run.</p>")
    if measurement.get("candidate_scope_unverified") is True:
        parts.append("<p>The run's candidate list was unavailable. The candidate names in the observations "
                     "could not be checked against it.</p>")
    return "".join(parts)


def candidate_decisions_html(
    method: str, decisions: object, candidate_id: str | None = None, *, saved: bool = False, method_label: str = "",
    measurement: Mapping | None = None,
) -> str:
    """Render one method's recorded decisions independently of its execution status."""
    from rfproteina.disease import screen_decisions

    visible = screen_decisions.validated(decisions)
    fractions = {}
    if method == "clashes":
        if any(row["decision"] != "undecided" or "endpoint" in row for row in visible):
            return ""
        if isinstance(measurement, Mapping):
            fractions = screen_decisions.clash_fractions(measurement)
    if method == "toxscan_fingerprint_ames":
        # This provider retains only the digest, even for a single-candidate request.
        visible = [row for row in visible if re.fullmatch(r"sha256-[0-9a-f]{64}", row["candidate_id"])]
        if candidate_id is not None:
            candidate_id = "sha256-" + hashlib.sha256(candidate_id.encode()).hexdigest()
    if candidate_id is not None:
        visible = [row for row in visible if row["candidate_id"] == candidate_id]
    if not visible:
        return ""
    show_endpoint = any(row.get("endpoint") for row in visible)
    endpoint_header = '<th scope="col">Endpoint</th>' if show_endpoint else ""
    rows = []
    for decision in visible:
        name = _snapshot_text(decision["candidate_id"])
        state = decision["decision"]
        reason = screen_decisions.display_reason(
            method, decision, clash_fraction=fractions.get(decision["candidate_id"]),
        )
        endpoint = f'<td>{_esc(_snapshot_text(decision.get("endpoint")))}</td>' if show_endpoint else ""
        rows.append(
            f'<tr><th scope="row">{_esc(name)}</th>{endpoint}'
            f'<td><strong data-decision="{_esc(state)}">{_esc(state.capitalize())}</strong></td>'
            f'<td>{_esc(decision["basis"].capitalize())}</td><td>{_esc(_snapshot_text(reason))}</td></tr>'
        )
    title = "Saved candidate verdicts" if saved else "Candidate verdicts"
    if method_label:
        title += f" · {method_label}"
    context = ""
    if method == "cypstrate":
        context = (
            '<p class="hint">Both substrate and non-substrate predictions pass. An explicit abstention fails. '
            'MACCS similarity measures resemblance to a training example. Individual confidence is unavailable.</p>'
        )
    elif method == "ligand_composition":
        context = (
            '<p class="hint">This check compares the listed weight with the formula at their shared precision. '
            'At an exact midpoint either nearest value passes. Other differences fail the file check. '
            'A difference can reflect the atomic weights used by the source.</p>'
        )
    elif method == "pknca":
        context = (
            '<p class="hint">Time values are relative to the interval start. The sampling check passes when '
            'every reported peak has measurable samples on both sides. A peak at either boundary fails. '
            'Missing, excluded or inconsistent times stay undecided. This describes sampling only.</p>'
        )
    elif method == "thunor":
        context = (
            '<p class="hint">A lower treated median than the matched control passes the slower-growth check. '
            'A higher median fails. Equal medians or incomplete well fits stay undecided. '
            'This comparison applies only to the recorded plate and condition.</p>'
        )
    elif method == "copairs":
        context = (
            '<p class="hint">This check covers cross-plate profile retrieval only. Every repeat must rank '
            'above every other treatment for every profile. Ties between treatments and repeats or missing '
            'comparisons leave the check undecided. Plate layout can also affect the rankings.</p>'
        )
    elif method == "pybmds":
        context = (
            '<p class="hint">This check applies only to the logistic curve fitted to this endpoint. '
            'A goodness-of-fit p-value below 0.10 fails. A value of 0.10 or above passes. '
            'It gives no safety verdict for the compound.</p>'
        )
    elif method == "tcplfit2":
        context = (
            '<p class="hint">Only TOX21_ERa_BLA_Agonist_ratio has an activity rule. '
            'An inactive call passes and an active call fails. The source must supply the binary call. '
            'Neither the continuous score nor the AC50 determines the verdict. '
            'This check makes no general safety assessment.</p>'
        )
    elif method == "biogen_solubility":
        context = (
            '<p class="hint">Biogen reports a measurement for the matched compound. '
            'A log value of zero means 1 microgram per millilitre. '
            'A blank entry provides no measurement. No pass or fail limit applies.</p>'
        )
    elif method == "msbuddy":
        context = (
            '<p class="hint">This check applies the individual 5% error limit to the first formula from '
            'msbuddy 1.4.0 or 1.4.1. The nominated formula may rank lower or be absent. '
            'Even a matching formula cannot establish chemical identity.</p>'
        )
    elif method == "bbbscope":
        context = (
            '<p class="hint">Both BBB+ and BBB\u2212 pass the prediction availability check. '
            'An unsupported drawing in a completed batch fails even though the model skipped it. '
            'Check the scope band separately. '
            'P(BBB+) is the estimated probability of the positive class.</p>'
        )
    elif method == "bond_length" and all(row.get("endpoint") == "overlong_bonds" for row in visible):
        context = (
            '<p class="hint">Zero flagged bonds passes. Any listed bond over its element-specific limit fails. '
            'Missing or invalid measurements stay undecided. This check cannot detect missing or unusually '
            'short bonds.</p>'
        )
    elif method == "pdbcheck":
        context = (
            '<p class="hint">PDBCheck counts interchain heavy-atom contacts in the whole coordinate model. '
            'Zero steric contacts passes this check. Any steric contact fails. Tight contacts require review. '
            'Polar and carbon contact counts have no acceptance thresholds.</p>'
        )
    elif method == "bond_angle":
        context = (
            '<p class="hint">Bond angles within chemical components are measured against CCD ideal coordinates. '
            'CCD degree deviations are descriptive. CCTBX geostd restraint Z scores use their own reference '
            'means and standard deviations. Angles with |Z| greater than 4 are outliers. '
            'The local geometry criterion requires zero outliers and complete supported reference coverage. '
            'Intercomponent angles are outside these reference scopes.</p>'
        )
    elif method == "scscore":
        context = (
            '<p class="hint">SCScore estimates synthetic complexity. Higher scores indicate greater complexity. '
            'Only complete comparisons show ranks. Equal scores share a rank. '
            'Neither the score nor the rank determines a pass or fail.</p>'
        )
    elif method == "fastsolv":
        context = (
            '<p class="hint">fastsolv reports measurements only. Each solvent and temperature has a separate '
            'predicted log S and population standard deviation across four models. '
            'The spread has no calibrated confidence level. No pass or fail limit applies.</p>'
        )
    elif method == "espsim" and all(row.get("endpoint") == "electrostatic_agreement" for row in visible):
        context = (
            '<p class="hint">ESP-Sim checks electrostatic agreement with the named reference. '
            'Positive Carbo passes. Negative Carbo fails. Zero and missing scores stay undecided. '
            'Shape Tanimoto is a separate measurement. Neither score measures binding strength.</p>'
        )
    elif method == "qupkake" and all(row.get("endpoint") == "qupkake_prediction_availability" for row in visible):
        context = (
            '<p class="hint">QupKake checks prediction availability. One valid microscopic pKa passes, '
            'including zero or partial coverage. Only a completed search with no nominated sites fails. '
            'Errors and conformer failures stay undecided. This check does not measure accuracy.</p>'
        )
    elif method == "sygma" and all(row.get("endpoint") == "sygma_prediction_availability" for row in visible):
        context = (
            '<p class="hint">SyGMa checks prediction availability. At least one ranked product passes. '
            'A completed search with no eligible products fails. Errors and limits stay undecided. '
            'These results cannot establish which metabolites actually form.</p>'
        )
    elif method == "dimorphite_dl" and all(row.get("endpoint") == "dimorphite_state_availability" for row in visible):
        context = (
            '<p class="hint">Dimorphite-DL reports possible states in the declared pH range. '
            'Any validated state passes the availability check, including a neutral state. '
            'Only an explicit report of no recognized sites fails. Errors, unsupported inputs and '
            'variant limits stay undecided. This check says nothing about molecule quality.</p>'
        )
    elif method == "jazzy" and all(row.get("endpoint") == "jazzy_availability" for row in visible):
        context = (
            '<p class="hint">All seven descriptors must be returned to pass the Jazzy availability check. '
            'A candidate-specific geometry unavailable response fails. Unsupported forms and calculation errors '
            'remain undecided. Coverage counts all submitted candidates. Hydration energy has no cutoff.</p>'
        )
    elif method == "ligand_dili" and all(row.get("endpoint") == "dili_prediction" for row in visible):
        context = (
            '<p class="hint">Any valid DILI score, including zero, passes the prediction availability check. '
            'Only an explicit model abstention fails. Errors stay undecided. '
            'A pass says nothing about liver safety.</p>'
        )
    elif method == "badapple2" and all(row.get("endpoint") == "pscore_availability" for row in visible):
        context = (
            '<p class="hint">One reported scaffold pScore, including zero, passes the availability check. '
            'A completed lookup with no attributable score fails. Missing scaffolds and errors stay undecided. '
            'Each score describes historical evidence for one scaffold.</p>'
        )
    for endpoint, rate in screen_decisions.prediction_coverage(method, visible).items():
        if method == "dimorphite_dl":
            context += f'<p class="hint">Dimorphite-DL state availability · {_esc(rate)}</p>'
            continue
        label = {"bbbscope": "BBBScope", "ligand_dili": "DILI", "jazzy": "Jazzy"}.get(
            method, endpoint.removesuffix("_substrate").upper(),
        )
        context += f'<p class="hint">{_esc(label)} prediction coverage · {_esc(rate)}</p>'
    return (
        f'<div data-candidate-decisions role="region" tabindex="0" aria-label="{_esc(title)}" '
        f'data-method-key="{_esc(method)}">'
        f'{context}'
        f'<table><caption>{_esc(title)}</caption><thead><tr><th scope="col">Candidate</th>{endpoint_header}'
        '<th scope="col">Verdict</th><th scope="col">Basis</th><th scope="col">Reason</th>'
        '</tr></thead><tbody>' + "".join(rows) + '</tbody></table></div>'
    )


def catalogue_snapshot_html(screen: Mapping, candidate_id: str | None = None) -> str:
    """Show recorded values for this candidate without rerunning the tools or reading their inputs."""
    from rfproteina.disease import screen_decisions
    from rfproteina.disease.catalogue_methods import HISTORY_BY_KEY as BY_KEY
    from rfproteina.disease.screen_selection import METHODS

    selection = _dict(screen.get("method_selection"))
    decisions = screen_decisions.recorded(screen)
    labels = {key: source.label for key, source in BY_KEY.items()}
    labels.update((method.key, method.label) for method in METHODS)
    labels["ligand_dili"] = "ADMET-AI drug-induced liver injury prediction"
    verdicts = "".join(
        candidate_decisions_html(
            key, rows, candidate_id, saved=True, method_label=labels.get(key, key),
            measurement=screen_decisions.cli_measurement(screen, key) if key == "clashes" else None,
        )
        for key, rows in decisions.items()
    )
    prepared = _dict(selection.get("prepared_measurements"))
    skipped = _dict(selection.get("skipped"))
    items = []
    for key in _SNAPSHOT_SENTENCES:
        record = _dict(prepared.get(key))
        if not record and candidate_id is None and isinstance(skipped.get(key), str):
            items.append(f"<li><strong>{_esc(BY_KEY[key].label)}</strong> (skipped). "
                         f"{_esc(_snapshot_text(skipped[key]))}</li>")
            continue
        status = record.get("status")
        if key in local_screens.BY_KEY and status in ("reported", "partial"):
            if not local_screen_readings.valid_record(key, record):
                status = "untested"
                record = {"status": status, "blocker": BY_KEY[key].blocked or local_screen_readings.INCOMPLETE}
            elif candidate_id is not None:
                matching = [r for r in record["samples"] if r["candidate_id"] == candidate_id]
                if len(matching) != 1:
                    continue
                status = matching[0]["status"]
                record = {**record, "samples": matching, "candidate_id": candidate_id, "status": status,
                          "attempted": 1, "reported": int(status == "reported"), "blocker": matching[0].get("blocker")}
        if (not isinstance(status, str) or status not in {"reported", "partial", "untested"}
                or (candidate_id is not None and record.get("candidate_id") != candidate_id)):
            continue
        label = BY_KEY[key].label
        candidate = _snapshot_text(record.get("candidate_id"))
        heading = f"{label} ({candidate})" if candidate else label
        if key == "cellgemma":
            reading = cellgemma_result_html(record)
        else:
            reading = _esc(" ".join(catalogue_result_lines(key, record)))
            if key == "tox21_interference":
                reading += tox21_conditions_html(record)
        items.append(f'<li data-method-key="{_esc(key)}" data-result-status="{_esc(status)}">'
                     f'<strong>{_esc(heading)}</strong> ({_esc(status)}). {reading}</li>')
    if not items:
        return verdicts
    return (verdicts + '<section data-catalogue-history><h4>Previously recorded screening results</h4><ul>'
            + "".join(items) + "</ul></section>")

#: Every axis that can have a tab, in the order the tabs appear: the sequence
#: axes, paralog, membrane beside its siblings, the plasma axes, then the two
#: oligo axes. ``_shown_axes`` keeps only the ones a screen actually recorded.
_CATALOG: tuple[tuple[str, str, str], ...] = (
    ("immunogenicity", "sequence_liability", "Immunogenicity"),
    ("proteome_offtarget", "sequence_liability", "Proteome off-target"),
    ("mhc_i", "sequence_liability", "MHC class I"),
    ("mhc_ii", "sequence_liability", "MHC class II"),
    ("ada", "sequence_liability", "ADA"),
    ("paralog", "target_liability", "Paralog"),
    ("membrane", "sequence_liability", "Membrane"),
    ("plasma_abundance", "target_liability", "Plasma abundance"),
    ("plasma_hub", "target_liability", "Plasma hub"),
    ("plasma_fold", "target_liability", "Plasma fold"),
    ("off_target_hybridization", "nucleic_liability", "Off-target hybridization"),
    ("innate_immune", "nucleic_liability", "Innate immune"),
)
#: The tabs a screen that recorded no states falls back to, which is the
#: protein set. ``membrane`` is a peptide axis and the two oligo axes are
#: nucleic, so neither belongs in a default standing in for "the screen did not
#: say": a protein page drawing a Membrane tab would be answering a question it
#: was never asked.
_DEFAULT_AXES = frozenset(
    {
        "immunogenicity",
        "proteome_offtarget",
        "mhc_i",
        "mhc_ii",
        "ada",
        "paralog",
        "plasma_abundance",
        "plasma_hub",
        "plasma_fold",
    }
)
_AXES: tuple[tuple[str, str, str], ...] = tuple(item for item in _CATALOG if item[0] in _DEFAULT_AXES)
_TOX_AXES: tuple[tuple[str, str, str], ...] = (
    ("herg", "toxicology", "hERG"),
    ("nav1_5", "toxicology", "Nav1.5"),
    ("cyp3a4", "toxicology", "CYP3A4"),
    ("cyp2d6", "toxicology", "CYP2D6"),
    ("cyp2c9", "toxicology", "CYP2C9"),
    ("cyp1a2", "toxicology", "CYP1A2"),
    ("cyp2c19", "toxicology", "CYP2C19"),
    ("pgp", "toxicology", "P-gp"),
    ("bcrp", "toxicology", "BCRP"),
    ("bsep", "toxicology", "BSEP"),
)
_TOX_NAMES = frozenset(item[0] for item in _TOX_AXES)
_TOX_ABOUT = "A concentration in nM from the toxicology table in the output folder."
#: The two published TLR9 hexamers ``oligo`` reads, taken from that module so a
#: motif it stores on a record is the one this page is willing to print.
_CPG_MOTIFS = frozenset({_MURINE_MOTIF, _HUMAN_HEXAMER})
_STATES = frozenset({"hit", "clear", "untested"})
#: The three words the panels already use for a state, so the status grid and
#: the tabs name a state exactly as its own tab does.
_STATE_WORD = {"clear": "Clear", "hit": "Hit", "untested": "Not decided"}
_BLOCKERS = {
    # Catalogue receipts can carry a sentence as the reason, including in saved runs.
    "No result for this candidate.": "The receipt contains no reading for this candidate.",
    "The native tool could not evaluate this input.": "The selected tool could not evaluate this input.",
    "Review the ChEMBL export and generic attachments separately.": "Two ChEMBL evidence sources overlap.",
    "Check the ChEMBL activity page, assay metadata and named ligand table.": (
        "The ChEMBL export could not be verified against the nominations."
    ),
    "Check the BayeshERG reference report, structures and all three attached readings.":
        "The saved BayeshERG reference evidence could not be verified.",
    "Check the Chemprop BSEP reference archive, saved similarities and drawings.":
        "The archived Chemprop BSEP reference evidence could not be verified.",
    "Check the HPA study, control group, reference files and saved measurements.":
        "The saved HPA comparison could not be verified against its reference study.",
    "Check the archived CATH requests, labels, observations and all 24 original files.":
        "The archived CATH reference panel could not be verified.",
    "Check the complete Foldseek TM-score panel, its structures and saved observations.":
        "The Foldseek TM-score observations could not be verified against the reference panel.",
    "Check the complete GearNet reference panel, files and saved labels.":
        "The saved GearNet labels could not be verified against the reference panel.",
    "Check the saved DockQ models, references, chain mappings and global scores.":
        "The saved DockQ comparisons could not be verified against their models and chain mappings.",
    "Check the saved Ensembl comparisons, gene IDs and structure mappings.":
        "The Ensembl comparisons could not be verified against their genes and structures.",
    "Check the saved Fnat models, references, chain mappings and interface reports.":
        "The saved Fnat interface comparisons could not be verified against their model references.",
    "Check the saved MMseqs2 inputs, completion receipts and alignment tables.":
        "The saved MMseqs2 alignments could not be verified against their inputs and completion receipts.",
    "Check the saved UniRef50 source records, structures and accession mappings.":
        "The UniRef50 observations could not be verified against the archived accessions and structures.",
    "Check the two saved contact surfaces, chain labels and model files.":
        "The saved contact-surface comparison could not be verified against the nominated models.",
    "Review the AlchemTest structure, both stage records and all four measurements.":
        "The AlchemTest reference measurements could not be verified against both stages.",
    "attached_observations_unreadable": "The attached screening observation record could not be read.",
    "bench_status_missing": "The candidate's experimental record has no recorded status.",
    "no_matching_experimental_record": "No experimental record matches this candidate or the run.",
    "scientific_metric_redaction_unverified": (
        "The archived metric table could not be verified against the original scientific values."
    ),
    "source_structure_unreadable": "The structure source could not be decoded or read.",
    "source_structure_unverified": (
        "The archived structure's scientific content could not be verified against its source."
    ),
    "structure_has_no_single_model": "The structure has no unique coordinate model for the molecular handoff.",
    "structure_unreadable_or_invalid": "The structure could not be decoded or parsed as a valid coordinate model.",
    "target_interface_chain_identity_unavailable": (
        "The intended target and designed chain identities could not be resolved."
    ),
    "target_interface_intended_reference_unmapped": (
        "No modeled heavy atoms could be assigned to the nominated target accession."
    ),
    "target_interface_structure_unavailable": (
        "The source or designed structure could not be read for interface attribution."
    ),
    "target_interface_structure_size_unavailable": (
        "The coordinate model is empty or exceeds the interface attribution size limit."
    ),
    "target_interface_multiple_models": "The coordinate file contains more than one model for interface attribution.",
    "target_interface_residue_identity_unavailable": (
        "One or more target or binder residues have missing or conflicting identifiers."
    ),
    "target_interface_atom_identity_unavailable": (
        "The coordinate model has missing, alternate or duplicate atom identities."
    ),
    "target_interface_coordinates_unavailable": "Required coordinates or occupancies are unavailable or invalid.",
    "target_interface_reference_mapping_ambiguous": (
        "The source reference segments do not identify one unambiguous accession per residue."
    ),
    "target_interface_source_residue_mismatch": (
        "The designed target's residue or author-chain identities differ from its source structure."
    ),
    "target_interface_carrier_only": (
        "The binder contacts the fusion carrier and has no measured heavy-atom contact "
        "with the intended target segment within 4 Å."
    ),
    "calibrated_bond_angle_conflicting_receipts": (
        "Current verified bond-angle calibration receipts for this candidate disagree."
    ),
    "calibrated_bond_angle_incomplete_coverage": (
        "The calibrated bond-angle assessment has incomplete reference or measurement coverage."
    ),
    "calibrated_bond_angle_result_unverified": (
        "No calibrated bond-angle receipt could be verified against the current candidate structure."
    ),
    "calibrated_bond_angle_outlier_limit": (
        "The complete calibrated bond-angle assessment exceeds the local zero-outlier limit."
    ),
    "refold_criterion_failed": "The verified refold results fail the campaign's two-of-three agreement criterion.",
    "refold_criterion_unresolved": (
        "The verified refold results are insufficient to decide the campaign's agreement criterion."
    ),
    "calibrated_bond_angle_not_recorded": (
        "No calibrated bond-angle result is recorded for this candidate."
    ),
    "calibrated_bond_angle_reference_mismatch": (
        "The angle reference digest does not match the modeled components in the pinned release."
    ),
    "qualification_identity_unverified": (
        "The design, chain roles or screening record could not be verified together."
    ),
    "qualification_intended_contact_unconfirmed": (
        "The saved coordinates do not establish a contact with the intended target segment."
    ),
    "qualification_refold_not_applicable": (
        "The protein complex refold criterion does not cover this record."
    ),
    "experimental_review_invalid": (
        "The experimental review lacks a valid candidate measurement, control result or documented criterion."
    ),
    "experimental_review_source_mismatch": (
        "The review does not match the saved experimental evidence file."
    ),
    "experimental_review_identity_mismatch": (
        "The review and measurement do not agree on the candidate, target, assay or units."
    ),
    "experimental_review_decision_mismatch": (
        "The recorded decision disagrees with the measured value and its stated criterion."
    ),
    "experimental_criterion_failed": (
        "The candidate measurement fails the documented experimental criterion."
    ),
    "experimental_qualification_not_established": (
        "The available experimental records do not establish a verified candidate-specific qualification criterion."
    ),
    "too_many_ligands": "The nomination table exceeds the number of ligands allowed in one batch.",
    "unsupported_ligand": "The submitted ligand falls outside this screen's supported chemical forms.",
    "generation_plan_unreadable": "The requested design count could not be read from the generation plan.",
    "requested_count_unspecified": "The generation plan does not specify how many designs were requested.",
    "generated_protein_complex_required": "The refold check could not identify a generated protein complex.",
    "design_changed_during_refold": "The design file changed while the refold check was running.",
    "design_identity_unverified": "The refold record could not verify the design file and chain assignments.",
    "conflicting_design_identity": "The refold records disagree about the design file or chain assignments.",
    "invalid_campaign_metrics": "The refold record lacks a valid set of measurements for the campaign rules.",
    "predictor_input_or_output_missing": "A required predictor input or output file is missing.",
    "refold_output_directory_not_empty": "The refold output folder already contains files.",
    "unknown_boltz_screen": "The requested Boltz screen is not recognized.",
    "boltz2_runtime_or_local_weights_missing": "The Boltz-2 runtime or local model files are unavailable.",
    "boltz_prediction_failed": "The Boltz-2 prediction did not finish successfully.",
    "incomplete_boltz_artifacts": "The Boltz-2 output is incomplete or unreadable.",
    "Every matched native estimate was excluded or missing.": (
        "All matching estimates in the source file were missing or marked for exclusion."
    ),
    "The local provider could not process the supplied inputs.": (
        "The screening software could not finish processing these inputs, so there is no result."
    ),
    "The matched substance has no deposited observation in these thirteen conditions.": (
        "The database lists the substance but has no result for it under any of the 13 test conditions."
    ),
    "The verified reference has no exact deposited substance match for this chemical form.": (
        "The reference database has no entry matching this exact chemical form."
    ),
    "tcplfit2 could not select a fitted model.": "tcplfit2 could not choose a curve to describe the readings.",
    "invalid_cellgemma_receipt": "The saved CellGemma result could not be read.",
    "retired_no_signal": "This screen was retired after its tested use showed no useful signal.",
    "unknown_measurement": "The requested measurement is not in the current structure screen roster.",
    "bayesherg_no_usable_result": "BayesHERG did not produce a usable prediction for any nominated compound.",
    "bayesherg_unsupported_molecule": "The nominated molecular structure is outside the BayesHERG input scope.",
    "bayesherg_worker_unavailable": "The local BayesHERG worker could not complete the hERG prediction.",
    "cellprofiler_record_invalid": "The saved CellProfiler result has inconsistent or unreadable fields.",
    "cellprofiler_manifest_missing": "This run has no CellProfiler image manifest.",
    "cellprofiler_invalid_manifest": "CellProfiler could not identify the comparisons in the supplied manifest.",
    "cellprofiler_candidate_not_nominated": "The selected candidate has no image comparison in the manifest.",
    "cellprofiler_invalid_pair": "The image comparison is missing required fields or role information.",
    "cellprofiler_control_mismatch": "The test and control fields have incompatible roles or metadata.",
    "cellprofiler_image_conflict": "An image has conflicting assignments in the supplied comparisons.",
    "cellprofiler_duplicate_pair": "More than one record identifies the same image comparison.",
    "cellprofiler_runtime_unavailable": "The supported CellProfiler runtime is unavailable.",
    "cellprofiler_measurement_failed": "CellProfiler did not return valid regional stain measurements.",
    "cellprofiler_budget_exceeded": "The requested comparisons exceed the documented CellProfiler screening limits.",
    "cellprofiler_invalid_image_path": "An image or mask path does not identify a supported file inside this run.",
    "cellprofiler_file_unavailable": "An image or mask is missing, unreadable, or changed during inspection.",
    "cellprofiler_image_budget_exceeded": "An image or mask exceeds the supported file or decoded-pixel limit.",
    "cellprofiler_image_format": "A field could not be decoded as a supported brightfield color image.",
    "cellprofiler_mask_format": "A region mask is unreadable, empty or outside the supported binary mask format.",
    "cellprofiler_grid_mismatch": "The region mask and source image have incompatible grids or orientation.",
    "cellprofiler_image_reader_unavailable": "The host lacks the supported local image-reading dependencies.",
    "cellprofiler_execution_timeout": "CellProfiler exceeded the time available for the requested analysis.",
    "pksim_manifest_missing": "This run has no PK-Sim simulation manifest.",
    "canagliflozin_manifest_missing": "This run has no nomination for the oral canagliflozin reference control.",
    "canagliflozin_invalid_manifest": "The canagliflozin nomination does not specify the supported reference scenario.",
    "canagliflozin_requires_run_scope": "The canagliflozin control applies to the whole run.",
    "canagliflozin_model_missing": "The canagliflozin model file is unavailable.",
    "canagliflozin_model_integrity": "The canagliflozin model differs from the verified release.",
    "canagliflozin_solver_unavailable": "The solver for the canagliflozin model is unavailable.",
    "canagliflozin_timeout": "The canagliflozin reference simulation exceeded its time limit.",
    "canagliflozin_simulation_failed": "The canagliflozin simulation failed to produce its reference endpoints.",
    "canagliflozin_invalid_report": "The saved canagliflozin report failed validation.",
    "toxscan_manifest_missing": "This run has no nomination for a saved ToxScan export.",
    "toxscan_nomination_changed": "The current ligand structure differs from the prepared ToxScan request.",
    "toxscan_import_conflict": "This run already contains a different ToxScan export or nomination.",
    "toxscan_import_write_failed": "The verified ToxScan result could not be saved to the run.",
    "toxscan_invalid_request_digest": "The supplied request digest is invalid.",
    "toxscan_ames_select_one": "The local Ames model requires one nominated ligand.",
    "toxscan_ames_model_missing": "The local ToxScan Ames fingerprint model is missing.",
    "toxscan_ames_model_integrity": "The local Ames model failed its asset integrity checks.",
    "toxscan_ames_runtime_unavailable": "The CPU runtime for the local Ames fingerprint model is unavailable.",
    "toxscan_ames_invalid_structure": "The local Ames fingerprint model cannot represent this structure.",
    "toxscan_ames_invalid_metrics": "The local Ames model's evaluation record failed validation.",
    "toxscan_ames_invalid_report": "The local Ames prediction failed its identity or result checks.",
    "toxscan_invalid_manifest": "The ToxScan candidate nomination or export identity could not be verified.",
    "toxscan_export_missing": "The nominated ToxScan CSV is missing.",
    "toxscan_invalid_export": "The saved file could not be read as a supported ToxScan platform export.",
    "toxscan_export_digest_mismatch": "The ToxScan export differs from the file named in the nomination.",
    "toxscan_candidate_table_required": "The ToxScan export needs a named small molecule in ligand_candidates.tsv.",
    "toxscan_candidate_not_nominated": "The ToxScan export is unavailable for the selected candidate.",
    "toxscan_ambiguous_nomination": "The ToxScan candidate entry is duplicated or incomplete.",
    "toxscan_invalid_structure": "The nominated molecular structure could not be validated for ToxScan.",
    "toxscan_rdkit_unavailable": "RDKit is unavailable for matching the exported ToxScan structure to the candidate.",
    "toxscan_invalid_report": "The saved ToxScan report failed validation.",
    "toxscan_invalid_export_schema": "The CSV headers differ from the supported ToxScan platform export.",
    "toxscan_invalid_export_value": "The ToxScan CSV contains an unsupported classification or numeric value.",
    "toxscan_invalid_domain": "The ToxScan export contains an unrecognized applicability-domain label.",
    "toxscan_structure_not_found": "The export has no structure matching the nominated candidate.",
    "toxscan_ambiguous_export": "More than one exported structure matches the nominated candidate.",
    "pksim_invalid_manifest": "The supplied PK-Sim manifest could not identify valid candidate scenarios.",
    "pksim_candidate_not_nominated": "The selected candidate has no PK-Sim scenario in the manifest.",
    "pksim_molecule_mismatch": "The nominated molecule and the compound identified for this simulation differ.",
    "pksim_invalid_model": "The supplied model could not be read as a supported PK-Sim simulation.",
    "pksim_model_mismatch": "The supplied PK-Sim model does not match the model declared for this candidate.",
    "pksim_model_unregistered": "The model digest has no verified snapshot in the local PK-Sim registry.",
    "pksim_compound_mismatch": "The requested compound has no matching identity in the registered PK-Sim model.",
    "pksim_budget_exceeded": "The submitted case exceeds the supported PK-Sim screening limits.",
    "pksim_invalid_export": "The simulation output could not be attributed to a valid concentration-time series.",
    "pksim_output_missing": "The simulation export is missing a requested output path.",
    "pksim_unsupported_unit": "The simulation output uses an unsupported time or concentration unit.",
    "pksim_runtime_unavailable": "The supported local PK-Sim simulation runtime is unavailable.",
    "pksim_execution_failed": "PK-Sim stopped before it returned a usable simulation.",
    "pksim_execution_timeout": "PK-Sim exceeded the time available for this simulation.",
    "pksim_unsupported_snapshot": "The supplied PK-Sim snapshot uses an unsupported configuration.",
    "cypstrate_invalid_manifest": "The CYPstrate manifest could not identify a valid set of molecular hypotheses.",
    "cypstrate_invalid_mode": "The selected CYPstrate prediction mode is unknown.",
    "cypstrate_exposure_unspecified": "The nomination does not declare whether systemic exposure is intended.",
    "cypstrate_invalid_isoforms": "A candidate has repeated or unsupported human CYP isoforms.",
    "cypstrate_unsupported_input": "The nomination is outside the size or molecular scope of this screen.",
    "cypstrate_candidate_not_nominated": "This candidate has no nominated CYP metabolism hypothesis.",
    "cypstrate_nonsystemic": "The nomination declares a non-systemic exposure.",
    "cypstrate_unattributed_result": "The provider returned no uniquely attributable result for this molecule.",
    "cypstrate_preprocessing_failed": "The released CYPstrate preprocessing pipeline withheld this molecule.",
    "cypstrate_invalid_output": "The returned CYPstrate record does not match the released classification format.",
    "cypstrate_no_consensus": "The hard-voting model withheld a classification for this molecule and isoform.",
    "cypstrate_no_usable_results": "No requested molecule and isoform pair received a usable model result.",
    "cypstrate_image_unavailable": "The pinned CYPstrate image is unavailable on the local Docker engine.",
    "cypstrate_execution_timeout": "The local CYPstrate worker exceeded its time allowance.",
    "cypstrate_runtime_failed": "The local CYPstrate worker could not complete the calculation.",
    "candidate_missing_from_table": "The comparison names a candidate that is absent from the molecular table.",
    "duplicate_candidate_nomination": "The molecular table contains multiple rows for this candidate.",
    "invalid_molecular_nomination": "The candidate row could not be read as a complete molecule.",
    "requires_one_supported_organic_molecule": "SCScore requires one connected, closed-shell organic molecule.",
    "candidate_outside_comparison": "This candidate is outside the declared SCScore comparison.",
    "named_candidate_table_required": "SCScore requires a table of named candidate molecules.",
    "two_distinct_compounds_required": "Fewer than two distinct supported molecules remain in the comparison.",
    "no_eligible_nominations": "The selected candidates have no eligible chemical forms to score.",
    "no_valid_scscore_results": "SCScore returned no usable scores for this comparison.",
    "invalid_scscore_result": "The model returned no finite SCScore on its published scale of 1 to 5.",
    "scscore_fingerprint_unavailable": "RDKit could not generate the SCScore fingerprint for this molecule.",
    "scscore_provider_unavailable": "The local SCScore model could not run.",
    "invalid_scscore_layer_shape": "The installed SCScore network has unexpected weight dimensions.",
    "scscore_weights_digest_mismatch": "The checkpoint differs from the pinned SCScore release.",
    "duplicate_comparison_field": "A field is repeated in the SCScore comparison manifest.",
    "invalid_scscore_comparison": "The SCScore comparison manifest could not be parsed or has an unknown field.",
    "comparison_requires_two_to_256_candidates": "An SCScore comparison requires between 2 and 256 candidates.",
    "invalid_or_duplicate_comparison_candidate": "The comparison contains an invalid or repeated candidate ID.",
    "invalid_decision_evidence": "The route and cost declaration has an unsupported field or format.",
    "invalid_decision_evidence_reference": "A route or cost reference lacks a valid source identifier.",
    "invalid_resolution_declaration": "The route and cost decision requires a JSON Boolean.",
    "incomplete_route_and_cost_resolution": "The decision is marked resolved with a route or cost reference missing.",
    "spyrmsd_calculation_failed": "The symmetry-corrected pose RMSD calculation failed for this control.",
    "spyrmsd_unavailable": "The sPyRMSD provider could not be loaded.",
    "ames_input_limit_exceeded": "The Ames screen input exceeds the file or nomination limit.",
    "ames_resource_limit_exceeded": "The local Ames model exceeds its staging or scratch-space limit.",
    "unsupported_ames_structure": "The submitted graph is outside the local Ames screen's structure scope.",
    "dili_structure_unsupported": "The submitted graph is outside the local DILI screen's structure scope.",
    "dili_inputs_over_limit": "The DILI input exceeds the file or nomination limit.",
    "dili_resources_unavailable": "The installed DILI model files exceed the staging size limit.",
    "delphi_candidate_id_duplicate": "The same candidate was nominated more than once for DELPHI PSR.",
    "delphi_candidate_id_invalid": "A DELPHI nomination does not have a valid candidate identifier.",
    "delphi_candidate_not_nominated": "This candidate does not have a named DELPHI VH/VL nomination.",
    "delphi_cdr3_unsupported": "A supported heavy-chain CDR3 could not be identified within the nominated VH.",
    "delphi_chain_roles_invalid": "Antibody numbering did not identify the submitted VH and VL roles.",
    "delphi_checkpoint_invalid": "The local DELPHI model file does not match the supported PSR release.",
    "delphi_checkpoint_missing": "The supported local DELPHI PSR checkpoint was not found.",
    "delphi_domain_incomplete": "The nominated VH or VL does not cover a complete numbered variable domain.",
    "delphi_domain_length_out_of_range": "A nominated variable domain is outside the supported DELPHI length range.",
    "delphi_domain_numbering_failed": "IMGT numbering did not complete for the nominated antibody pair.",
    "delphi_domain_numbering_unavailable": "The local antibody numbering runtime is unavailable.",
    "delphi_domain_residues_unsupported": "A nominated variable domain contains unsupported residues.",
    "delphi_domains_required": "DELPHI needs a complete paired VH and VL for this candidate.",
    "delphi_inference_failed": "The DELPHI PSR model did not return an attributable prediction.",
    "delphi_no_predictions": "No eligible DELPHI PSR nomination produced a prediction.",
    "delphi_pair_header_invalid": "The DELPHI nomination table header is not recognized.",
    "delphi_pair_width_invalid": "A DELPHI nomination does not contain exactly three columns.",
    "delphi_pairs_empty": "The DELPHI nomination file contains no pairs.",
    "delphi_pairs_missing": "The DELPHI nomination file was not supplied.",
    "delphi_pairs_over_limit": "The DELPHI nomination file exceeded the file or row limit.",
    "delphi_pairs_unreadable": "The DELPHI nomination file could not be read as a regular UTF-8 table.",
    "delphi_prediction_record_invalid": "The saved DELPHI result cannot support an attributable PSR prediction.",
    "delphi_runtime_unavailable": "The local CPU runtime could not run the supported DELPHI PSR model.",
    "delphi_worker_timeout": "The DELPHI worker did not finish before its time limit.",
    "httk_ambiguous_ligand": "The nomination does not identify a single ligand and reference pair.",
    "httk_candidate_not_nominated": "This candidate has no EPA httk reference nomination.",
    "httk_human_inputs_unavailable": "The package lacks usable measured human binding or hepatocyte clearance data.",
    "httk_identity_reference_unavailable": "The pinned EPA DSSTox structure reference is missing or unreadable.",
    "httk_input_over_limit": "The EPA httk nominations or ligand table exceeded the supported limits.",
    "httk_invalid_draws": "The provider did not produce a complete set of valid population estimates.",
    "httk_invalid_ligand": "The nominated ligand could not be read as a supported molecular graph.",
    "httk_invalid_manifest": "The EPA httk manifest has invalid fields or identifiers.",
    "httk_legacy_identity_unverified": "This older EPA httk result predates independent structure verification.",
    "httk_manifest_missing": "The EPA httk reference nomination file was not supplied.",
    "httk_manifest_over_limit": "The EPA httk reference nomination file exceeded the size limit.",
    "httk_manifest_unreadable": "The EPA httk reference nomination file could not be read safely.",
    "httk_missing_ligand": "The EPA httk nomination does not match a ligand in this run.",
    "httk_model_inapplicable": "The pinned steady-state model could not be applied to this reference.",
    "httk_named_nominations_required": "EPA httk needs explicitly named ligands, not inferred run inputs.",
    "httk_no_usable_results": "None of the nominated references produced usable estimates.",
    "httk_rdkit_unavailable": "The local RDKit installation could not check the nominated ligand graph.",
    "httk_record_invalid": "The saved record does not support an attributed EPA httk estimate.",
    "httk_reference_identity_unavailable": "The package could not uniquely match the nominated CAS and DTXSID pair.",
    "httk_runtime_unavailable": "The supported local R environment and pinned httk package are not available.",
    "httk_scenario_unsupported": "The request does not use the supported adult oral reference scenario.",
    "httk_simulation_failed": "The population model did not complete for this nominated reference.",
    "httk_structure_mismatch": "The candidate's structure identity differs from the nominated EPA reference.",
    "httk_structure_unmapped": "The nominated identifiers have no unique structure in the pinned EPA reference.",
    "httk_worker_failed": "The local EPA httk process did not return an attributable result.",
    "httk_worker_timeout": "The local EPA httk process did not finish before its time limit.",
    "molprobity_candidate_ambiguous": "This MolProbity candidate does not identify a unique generated model.",
    "molprobity_candidate_not_found": "No finished structure matches this MolProbity candidate.",
    "molprobity_incomplete_heavy_atoms": "The model lacks heavy atoms required by this MolProbity check.",
    "molprobity_input_over_limit": "The selected structure exceeds the MolProbity input limit.",
    "molprobity_metric_failed": "The provider did not return a usable result for this geometry metric.",
    "molprobity_models_missing": "No finished structures are available for MolProbity geometry review.",
    "molprobity_no_eligible_contacts": "No eligible atoms were available for the clashscore calculation.",
    "molprobity_no_eligible_residues": "No eligible residues could be evaluated for this torsion check.",
    "molprobity_no_measurements": "No reportable MolProbity geometry metrics were produced.",
    "molprobity_provider_failure": "The local MolProbity geometry provider failed before returning a usable result.",
    "molprobity_record_invalid": "The saved result does not support an attributed MolProbity measurement.",
    "molprobity_reference_unavailable": "The installed cctbx geometry reference data could not be used.",
    "molprobity_runtime_unavailable": "The supported local cctbx CPU runtime is unavailable.",
    "molprobity_structure_invalid": "The selected structure could not be parsed into a valid geometry input.",
    "molprobity_b_factor_format": "CCTBX could not represent a B-factor in the submitted model.",
    "molprobity_structure_unreadable": "The selected structure could not be read safely.",
    "molprobity_timeout": "The MolProbity worker did not finish within its time limit.",
    "molprobity_too_many_models": "The selected candidate count exceeds the MolProbity screen limit.",
    "molprobity_unsupported_model": "The structure is outside the supported whole-model geometry scope.",
    "molprobity_zstd_unavailable": "The local reader cannot decode this Zstandard-compressed structure.",
    "pdbcheck_models_missing": "No finished structures are available for PDBCheck.",
    "pdbcheck_too_many_models": "The selected candidate count exceeds the PDBCheck screen limit.",
    "pdbcheck_candidate_not_found": "No finished structure matches this PDBCheck candidate.",
    "pdbcheck_candidate_ambiguous": "This PDBCheck candidate does not identify a unique generated model.",
    "pdbcheck_structure_unreadable": "The selected PDBCheck structure could not be read safely.",
    "pdbcheck_input_over_limit": "The selected structure exceeds the PDBCheck input limit.",
    "pdbcheck_zstd_unavailable": "The local reader cannot decode this Zstandard-compressed structure.",
    "pdbcheck_structure_invalid": "The selected structure could not be parsed as a valid PDBCheck input.",
    "pdbcheck_runtime_unavailable": "The supported local PDBCheck runtime is unavailable.",
    "pdbcheck_provider_failure": "PDBCheck failed to produce a usable contact measurement.",
    "pdbcheck_not_recorded": "No PDBCheck contact measurement is recorded for this candidate.",
    "pdbcheck_steric_limit": "PDBCheck found steric contacts above the local limit.",
    "pdbcheck_tight_review": "PDBCheck found tight contacts that require review.",
    "pdbcheck_conflicting_receipts": "Current PDBCheck measurements disagree for this candidate.",
    "pdbcheck_result_unverified": "No PDBCheck receipt could be verified against the saved candidate structure.",
    "pdbcheck_unsupported_model": "The structure is outside the supported PDBCheck contact model scope.",
    "pdbcheck_no_eligible_contacts": "No eligible interchain atom pairs are available for PDBCheck.",
    "pdbcheck_no_measurements": "No reportable PDBCheck contact measurements were produced.",
    "pdbcheck_pair_limit": "The number of neighboring atom pairs exceeds the PDBCheck calculation limit.",
    "pdbcheck_record_invalid": "The saved result does not support an attributed PDBCheck measurement.",
    "bond_angle_models_missing": "No finished structures are available for bond-angle geometry.",
    "bond_angle_too_many_models": "The selected candidate count exceeds the bond-angle screen limit.",
    "bond_angle_candidate_not_found": "No finished structure matches this bond-angle candidate.",
    "bond_angle_candidate_ambiguous": "This bond-angle candidate does not identify a unique generated model.",
    "bond_angle_structure_unreadable": "The selected bond-angle structure could not be read safely.",
    "bond_angle_input_over_limit": "The selected structure exceeds the bond-angle input limit.",
    "bond_angle_zstd_unavailable": "The local reader cannot decode this Zstandard-compressed structure.",
    "bond_angle_structure_invalid": "The selected structure could not be parsed as a valid bond-angle input.",
    "bond_angle_runtime_unavailable": "The local bond-angle geometry runtime is unavailable.",
    "bond_angle_provider_failure": "The bond-angle calculation failed to produce usable measurements.",
    "bond_angle_unsupported_model": "The structure is outside the supported bond-angle reference scope.",
    "bond_angle_no_measurements": "No reportable bond-angle deviations were produced.",
    "bond_angle_angle_limit": "The number of angle triplets exceeds the bond-angle calculation limit.",
    "bond_angle_no_eligible_angles": "No eligible intracomponent bond angles are available for measurement.",
    "bond_angle_reference_unavailable": "No applicable CCD ideal reference geometry was available.",
    "bond_angle_calibration_reference_unavailable": (
        "The required CCTBX geostd tables are missing or do not match the pinned release."
    ),
    "bond_angle_record_invalid": "The saved result does not support an attributed bond-angle measurement.",
    "peptide_rbc_candidate_not_nominated": "This candidate has no supplied red-cell assay observation.",
    "peptide_rbc_candidate_unknown": "An assay observation does not match a candidate in this run.",
    "peptide_rbc_candidates_unavailable": "The finished run has no candidate identities that can be checked.",
    "peptide_rbc_controls_failed": "The assay report says the required controls did not pass quality review.",
    "peptide_rbc_controls_invalid": "The assay report uses an unrecognized control status.",
    "peptide_rbc_controls_unreported": "The assay report does not document a control status.",
    "peptide_rbc_duplicate_observation": "The same candidate and observation identifiers appear more than once.",
    "peptide_rbc_empty": "The red-cell evidence file contains no observations.",
    "peptide_rbc_exposure_invalid": "This observation lacks a finite positive concentration or exposure duration.",
    "peptide_rbc_header_invalid": "The red-cell evidence table header is not recognized.",
    "peptide_rbc_identifier_invalid": "The observation has a missing or unsupported evidence identifier.",
    "peptide_rbc_matrix_unsupported": "The red-cell observation uses an unsupported assay matrix.",
    "peptide_rbc_missing": "The red-cell evidence file was not supplied.",
    "peptide_rbc_no_qualified_observations": "None of the submitted red-cell observations could be reviewed.",
    "peptide_rbc_over_limit": "The red-cell evidence file exceeded the size or row limit.",
    "peptide_rbc_readout_invalid": "The submitted percent hemolysis is not a finite value from 0 to 100.",
    "peptide_rbc_record_invalid": "The saved record cannot support an attributed red-cell assay observation.",
    "peptide_rbc_row_width_invalid": "An observation has the wrong number of fields.",
    "peptide_rbc_species_unsupported": "The erythrocyte species is missing or outside the supported panel.",
    "peptide_rbc_unit_unsupported": "The concentration unit is missing or unsupported.",
    "peptide_rbc_unreadable": "The red-cell evidence file could not be read as a regular UTF-8 table.",
    "microsomal_clearance_input_limit_exceeded": "The microsomal clearance input exceeds the file or nomination limit.",
    "microsomal_clearance_resource_limit_exceeded": "The clearance model exceeds its staging or scratch-space limit.",
    "unsupported_microsomal_clearance_structure": "The submitted graph is outside the clearance screen's scope.",
    "unsupported_caco2_structure": "The submitted graph is outside the local Caco-2 screen's structure scope.",
    "caco2_input_limit_exceeded": "The Caco-2 input exceeds the file or nomination limit.",
    "caco2_checkpoint_missing": "The pinned AstraZeneca Caco-2 checkpoint was not found.",
    "caco2_checkpoint_invalid": "The local checkpoint is unreadable or does not match the pinned Caco-2 release.",
    "caco2_runtime_unavailable": "The local Caco-2 prediction runtime could not be loaded.",
    "caco2_output_contract_mismatch": "The model output does not match the pinned Caco-2 head contract.",
    "provider_dependency_unavailable": "A required local predictor package could not be loaded.",
    "missing_provider_row": "The predictor supplied no result for the nominated compound.",
    "duplicate_provider_row": "More than one result was attributed to the same nominated compound.",
    "duplicate_candidate_id": "Several candidate rows have the same identifier.",
    "foldseek_result_invalid": "A Foldseek result has an invalid identifier or score.",
    "independently_prepared_subsystems": "The separately prepared subsystems have no shared energy reference.",
    "invalid_candidate_table_width": "A candidate row has a different number of fields from its input format.",
    "invalid_molecular_structure": "The chemistry reader could not interpret the candidate structure.",
    "invalid_provider_result": "The predictor returned an unusable value for this compound.",
    "invalid_qupkake_manifest": "The QupKake input manifest could not be read or validated.",
    "dimorphite_manifest_missing": "The declared pH window is missing.",
    "invalid_candidate_id": "The nomination does not have a valid candidate identifier.",
    "invalid_candidate_table_header": "The ligand table must have candidate_id and smiles columns in that order.",
    "expected_one_run_ligand": "The run-level ligand input must contain one molecular record.",
    "unsupported_extended_smiles": "The run-level ligand input must use plain molecular SMILES.",
    "ligand_input_exceeds_interactive_size": "The ligand table exceeds the supported input size or row count.",
    "invalid_dimorphite_manifest": "The Dimorphite-DL pH window could not be validated.",
    "dimorphite_unsupported_molecule": "This nomination is outside the supported Dimorphite-DL chemistry or size.",
    "dimorphite_candidates_over_limit": "The selection exceeds the Dimorphite-DL nomination limit.",
    "dimorphite_runtime_unavailable": "The pinned local Dimorphite-DL runtime is unavailable.",
    "dimorphite_worker_timeout": "The local Dimorphite-DL worker timed out.",
    "dimorphite_provider_failure": "Dimorphite-DL could not enumerate a supported state set.",
    "dimorphite_variant_rejected": "Dimorphite-DL encountered an invalid or incomplete state set.",
    "dimorphite_invalid_report": "The state set failed identity or report validation.",
    "dimorphite_no_states": "The selection yielded no reportable Dimorphite-DL states.",
    "dimorphite_no_candidates": "The selected input has no nominated ligand.",
    "no_recognized_sites": "The bundled Dimorphite-DL rules recognized no protonation sites in this ligand.",
    "variant_budget_exceeded": "The ligand exceeds the allowed number of potential state combinations.",
    "p2rank_manifest_missing": "The P2Rank receptor nomination is missing.",
    "invalid_p2rank_manifest": "The P2Rank receptor nomination does not use the expected name and source fields.",
    "p2rank_receptor_unreadable": "P2Rank could not read the nominated regular receptor file within its size limit.",
    "p2rank_receptor_invalid": "The nominated P2Rank receptor has invalid coordinates or structure data.",
    "p2rank_receptor_out_of_scope": "The receptor exceeds scope or lacks enough attributable amino acid residues.",
    "p2rank_structure_source_mismatch": "The declared structure source conflicts with metadata in the receptor file.",
    "p2rank_xray_b_factors_missing": "The X-ray profile requires usable crystallographic B-factors.",
    "p2rank_gemmi_unavailable": "Gemmi is needed to validate the nominated receptor.",
    "p2rank_invalid_output": "The pocket output failed P2Rank format or residue-attribution validation.",
    "p2rank_runtime_unavailable": "The verified P2Rank release or a compatible Java runtime is unavailable.",
    "p2rank_runtime_integrity": "The installed P2Rank runtime files differ from the verified release.",
    "p2rank_timeout": "P2Rank exceeded the time limit for this receptor.",
    "p2rank_provider_failure": "The local P2Rank process did not complete successfully.",
    "p2rank_output_unreadable": "The local P2Rank process did not produce a readable predictions table.",
    "propka_manifest_missing": "The nominated PROPKA structure is missing from the run manifest.",
    "invalid_propka_manifest": "The PROPKA structure nomination could not be validated.",
    "propka_candidate_mismatch": "The PROPKA structure was nominated for a different candidate.",
    "propka_structure_unreadable": "The nominated PDB file could not be read within the PROPKA input limit.",
    "propka_structure_invalid": "The nominated PROPKA structure contains invalid coordinates or PDB data.",
    "propka_structure_out_of_scope": "PROPKA requires an unambiguous single-model PDB within the supported size range.",
    "propka_gemmi_unavailable": "Gemmi is needed to validate the PROPKA structure.",
    "propka_runtime_unavailable": "The pinned PROPKA runtime and chemistry parameters could not be verified.",
    "propka_timeout": "The local PROPKA calculation exceeded its time limit.",
    "propka_provider_failure": "The local PROPKA calculation did not complete successfully.",
    "propka_invalid_report": "The PROPKA result failed group attribution or report validation.",
    "propka_no_usable_groups": "PROPKA did not return any usable group pKa estimates.",
    "crest_manifest_missing": "The CREST ligand nomination is missing.",
    "invalid_crest_manifest": "The CREST ligand nomination has invalid fields.",
    "crest_candidate_mismatch": "The selected candidate and CREST structure nomination do not match.",
    "crest_structure_unreadable": "The nominated CREST structure could not be read within the input limit.",
    "crest_invalid_structure": "The nominated SDF has invalid or inconsistent 3D coordinates or connectivity.",
    "crest_unsupported_ligand": "The nominated ligand falls outside the supported CREST chemistry or size range.",
    "crest_rdkit_unavailable": "RDKit is needed to validate the nominated CREST ligand.",
    "crest_invalid_ensemble": "The CREST conformer ensemble failed format or energy validation.",
    "crest_no_valid_conformers": "No reported CREST conformer retained the nominated connectivity and stereochemistry.",
    "crest_runtime_unavailable": "The supported local CREST executable is unavailable.",
    "crest_runtime_integrity": "The local CREST executable does not match the verified release.",
    "crest_timeout": "The CREST search exceeded its time limit.",
    "crest_scratch_limit": "The CREST search exceeded its temporary storage limit.",
    "crest_provider_failure": "The CREST search did not finish successfully.",
    "crest_output_unreadable": "CREST did not produce a readable conformer ensemble.",
    "openantigens_target_missing": "No canonical human target accession is recorded for OpenAntigens.",
    "invalid_openantigens_manifest": "The OpenAntigens target nomination is invalid.",
    "openantigens_invalid_job": "OpenAntigens could not validate the run's target metadata.",
    "openantigens_target_mismatch": "The requested target conflicts with the target recorded for the run.",
    "openantigens_target_unresolved": "The run target needs an exact canonical UniProt accession for OpenAntigens.",
    "openantigens_no_target_evidence": "The target has no matching entry in this OpenAntigens human snapshot.",
    "openantigens_requires_run_scope": "OpenAntigens reports target evidence for the whole run.",
    "openantigens_invalid_report": "The saved OpenAntigens evidence failed schema or source validation.",
    "openantigens_snapshot_unavailable": "The local OpenAntigens human snapshot is unavailable.",
    "openantigens_snapshot_integrity": "The installed OpenAntigens files differ from the verified snapshot.",
    "metfrag_manifest_missing": "The measured MetFrag spectrum nomination is missing.",
    "invalid_metfrag_manifest": "The MetFrag spectrum or instrument settings could not be validated.",
    "metfrag_peaks_unreadable": "The nominated MetFrag peak table could not be read within its size limit.",
    "metfrag_invalid_peaks": "The MetFrag peak table contains invalid, duplicate, or out-of-scope product ions.",
    "metfrag_candidates_unreadable": "The nominated MetFrag candidate table could not be validated.",
    "metfrag_no_candidates": "The MetFrag selection contains no nominated candidate.",
    "metfrag_candidates_over_limit": "The MetFrag selection exceeds the local candidate limit.",
    "metfrag_duplicate_candidate": "Two MetFrag nominations use the same candidate identifier.",
    "metfrag_candidate_scope_missing": "MetFrag candidate selection requires an exact identifier from the named table.",
    "metfrag_rdkit_unavailable": "RDKit is needed to validate the MetFrag molecular nominations.",
    "metfrag_no_precursor_matches": "No supported nomination matches the measured MetFrag precursor mass.",
    "metfrag_unsupported_candidate": "The nomination falls outside the supported MetFrag chemistry or size range.",
    "metfrag_precursor_mismatch": "The candidate falls outside the declared precursor mass tolerance.",
    "metfrag_invalid_report": "The local MetFrag report failed candidate or peak-count validation.",
    "metfrag_runtime_unavailable": "The compatible offline Java and MetFrag runtime is unavailable.",
    "metfrag_runtime_integrity": "The installed MetFrag JAR differs from the verified release.",
    "metfrag_timeout": "The local MetFrag fragmentation exceeded its time limit.",
    "metfrag_scratch_limit": "The local MetFrag fragmentation exceeded its temporary storage limit.",
    "metfrag_provider_failure": "The offline MetFrag process could not complete the search.",
    "metfrag_output_unreadable": "MetFrag did not produce a readable local candidate score table.",
    "fastsolv_manifest_missing": "The fastsolv organic-solvent conditions are missing.",
    "invalid_fastsolv_manifest": "The nominated fastsolv solvents or temperatures could not be validated.",
    "fastsolv_candidates_unreadable": "The fastsolv molecular nomination could not be read or validated.",
    "fastsolv_no_candidates": "The selection contains no nominated solute for fastsolv.",
    "fastsolv_candidates_over_limit": "The selection exceeds the fastsolv candidate limit.",
    "fastsolv_duplicate_candidate": "Two fastsolv nominations use the same candidate identifier.",
    "fastsolv_candidate_scope_missing": "fastsolv candidate selection requires an exact entry from the named table.",
    "fastsolv_rdkit_unavailable": "RDKit is needed to validate the fastsolv molecular nominations.",
    "fastsolv_unsupported_candidate": "The nominated compound is outside the fastsolv chemistry or size scope.",
    "fastsolv_no_supported_candidates": "The selection contains no supported organic solute.",
    "fastsolv_invalid_report": "The fastsolv predictions failed scope or numerical validation.",
    "fastsolv_runtime_unavailable": "The local CPU fastsolv checkpoints or descriptor dependencies are unavailable.",
    "fastsolv_runtime_integrity": "The installed fastsolv checkpoints differ from the verified release.",
    "fastsolv_timeout": "The CPU fastsolv prediction exceeded its time limit.",
    "fastsolv_provider_failure": "The local fastsolv worker could not complete the calculation.",
    "fastsolv_output_unreadable": "The local fastsolv worker did not return a readable prediction report.",
    "jazzy_candidates_unreadable": "The Jazzy molecular nominations could not be read or validated.",
    "jazzy_no_candidates": "This selection has no nominated ligand for Jazzy.",
    "jazzy_candidates_over_limit": "The selection exceeds the supported Jazzy candidate count.",
    "jazzy_duplicate_candidate": "Two Jazzy nominations use the same candidate identifier.",
    "jazzy_candidate_scope_missing": "Jazzy candidate selection requires an exact entry from the named table.",
    "jazzy_rdkit_unavailable": "RDKit is needed to validate the Jazzy molecular nominations.",
    "jazzy_invalid_report": "The Jazzy hydration report failed numerical or candidate attribution validation.",
    "jazzy_no_usable_results": "None of the Jazzy nominations produced supported hydration evidence.",
    "jazzy_unsupported_candidate": (
        "The nominated form is outside the supported Jazzy chemistry or stereochemistry scope."
    ),
    "jazzy_worker_unsupported_candidate": "The isolated Jazzy runtime found an unsupported molecular form.",
    "jazzy_geometry_unavailable": "Jazzy could not obtain a converged geometry in the fixed 3D workflow.",
    "jazzy_calculation_failed": "The local Jazzy hydration calculation could not score this geometry.",
    "jazzy_runtime_unavailable": "The isolated local Jazzy CPU environment is unavailable.",
    "jazzy_runtime_integrity": "The local Jazzy environment does not match the pinned installation.",
    "jazzy_timeout": "The local Jazzy hydration batch exceeded its time limit.",
    "jazzy_provider_failure": "The local Jazzy CPU worker did not complete successfully.",
    "jazzy_output_unreadable": "The local Jazzy worker did not return a readable hydration report.",
    "espsim_manifest_missing": "The nominated ESP-Sim pose pair is missing.",
    "invalid_espsim_manifest": "The ESP-Sim pair nomination is invalid or does not confirm a shared coordinate frame.",
    "espsim_candidate_mismatch": (
        "The nominated ESP-Sim candidate does not match the selected candidate or supplied pose."
    ),
    "espsim_reference_mismatch": "The reference SDF title does not match the nominated reference identifier.",
    "espsim_structure_unreadable": "A nominated ESP-Sim structure could not be read within its input limit.",
    "espsim_invalid_structure": (
        "A nominated ESP-Sim structure has inconsistent coordinates, bonding, or stereochemistry."
    ),
    "espsim_unsupported_structure": "A nominated ligand is outside the supported ESP-Sim chemistry or size range.",
    "espsim_frame_out_of_scope": "The combined ESP-Sim pose extent exceeds the local comparison limit.",
    "espsim_rdkit_unavailable": "RDKit is needed to validate the nominated ESP-Sim pose pair.",
    "espsim_invalid_report": "The ESP-Sim scores failed pair or numerical validation.",
    "espsim_charge_unavailable": "The electrostatic Carbo score is undefined for the qualified charge calculation.",
    "espsim_runtime_unavailable": "The verified local ESP-Sim sources or scientific runtime are unavailable.",
    "espsim_runtime_integrity": "The installed ESP-Sim scoring sources differ from the pinned release.",
    "espsim_timeout": "The local ESP-Sim comparison exceeded its time limit.",
    "espsim_provider_failure": "The local ESP-Sim worker could not complete the comparison.",
    "espsim_output_unreadable": "The local ESP-Sim worker did not return a readable comparison report.",
    "badapple2_candidates_over_limit": "The Badapple 2 selection exceeds 32 nominations.",
    "badapple2_unsupported_molecule": "This nomination is outside the supported organic-ligand or size scope.",
    "badapple2_no_nominations": "The selected input has no nominated ligand for Badapple 2.",
    "badapple2_no_scaffolds": "No eligible Badapple 2 scaffold was generated for this nomination.",
    "badapple2_no_scored_scaffolds": "The generated scaffolds have no attributable pScore in this snapshot.",
    "badapple2_scaffold_engine_unavailable": "The isolated Badapple 2 chemistry environment is unavailable.",
    "badapple2_scaffold_unsupported": "The Badapple 2 HierS worker could not process this chemical form.",
    "badapple2_scaffold_limit": "This ligand exceeds the supported Badapple 2 ring-system or scaffold limit.",
    "badapple2_database_unavailable": "The local Badapple 2 summary snapshot is missing.",
    "badapple2_database_integrity": "The Badapple 2 summary failed provenance or integrity validation.",
    "badapple2_timeout": "The local Badapple 2 scaffold worker timed out.",
    "badapple2_provider_failure": "The local Badapple 2 worker stopped before reporting its scaffold keys.",
    "badapple2_invalid_report": "The Badapple 2 scaffold evidence failed type or attribution validation.",
    "invalid_sygma_manifest": "The SyGMa input manifest could not be read or validated.",
    "invalid_sygma_scenario": "The requested SyGMa phase counts are outside the supported scenario.",
    "ligand_binder_kind_required": "This screen requires a run whose candidate is a small-molecule ligand.",
    "ligand_input_missing": "The screen could not find the selected ligand input.",
    "missing_candidate_id": "A candidate row has no identifier to link it to a result.",
    "native_tnp_failed": "The Therapeutic Nanobody Profiler failed while analysing the sample.",
    "no_attributable_site_prediction": "QupKake could not assign a result to a specific site on this compound.",
    "no_candidates": "The selected input contains no candidate rows.",
    "no_completed_compounds": "No compound returned a completed prediction.",
    "no_completed_parents": "SyGMa could not finish a metabolite search for any parent compound.",
    "no_usable_candidates": "Every candidate row has an input error.",
    "protein_sol_ambiguous": "Several Protein-Sol predictions could be assigned to this sample.",
    "protein_sol_fasta_invalid": "The FASTA accompanying the Protein-Sol report could not be read or validated.",
    "protein_sol_input_unverified": "The Protein-Sol input sequence could not be matched to this sample.",
    "protein_sol_report_invalid": "The Protein-Sol report has invalid prediction headers or rows.",
    "protein_sol_report_unreadable": "The Protein-Sol prediction file could not be read within the file limit.",
    "protein_sol_sample_missing": "The Protein-Sol report has no prediction matching this sample.",
    "protein_sol_samples_missing": "The run contains no sample sequences to match to the Protein-Sol report.",
    "protein_sol_sequence_unresolved": "Protein-Sol requires at least 21 standard amino acids in the sample.",
    "provider_timeout": "The predictor exceeded the time allowed for this calculation.",
    "provider_worker_failed": "The predictor process ended before it returned a usable result.",
    "qupkake_response_identity_mismatch": "The QupKake result identifies a different input compound.",
    "qupkake_runtime_unavailable": "The QupKake runtime could not be loaded.",
    "qupkake_timeout": "QupKake exceeded the time allowed for this compound.",
    "qupkake_worker_failed": "The QupKake process failed while analysing this compound.",
    "qupkake_worker_invalid_report": "The QupKake process returned a report the reader could not validate.",
    "rdkit_unavailable": "The chemistry reader could not load RDKit.",
    "sdf_input_unreadable": "The selected SDF structure input could not be read.",
    "sequence_shorter_than_window": "The sequence is shorter than the AGGRESCAN scoring window.",
    "site_head_incomplete": "A QupKake site predictor failed before it could establish site coverage.",
    "structure_reader_unavailable": "The protein structure reader could not be loaded.",
    "sygma_dependency_unavailable": "The metabolite worker could not load a required chemistry dependency.",
    "sygma_invalid_worker_report": "The SyGMa worker returned a report the reader could not validate.",
    "sygma_parent_timeout": "SyGMa exceeded the time allowed for this parent compound.",
    "sygma_worker_failed": "The SyGMa process failed while analysing this parent compound.",
    "tnp_provider_unavailable": "The Therapeutic Nanobody Profiler runtime could not be loaded.",
    "tnp_runtime_io_error": "The Therapeutic Nanobody Profiler could not read or write its working files.",
    "unsupported_residue": "AGGRESCAN has no residue score for at least one sequence position.",
    "candidate_requires_named_nomination": (
        "A run-level ligand has no candidate identity, so it cannot supply a candidate-scoped result."
    ),
    "compound_or_reference_unreadable": "The nominated compound or the installed reference data could not be read.",
    "compound_prediction_unavailable": "The installed model could not produce a prediction for this compound.",
    "input_unavailable": "The selected screen found no usable input.",
    "input_validation_failed": "The prepared screen input failed validation.",
    "invalid_nominated_smiles": "The nominated SMILES could not be parsed as a supported molecule.",
    "invalid_or_duplicate_nomination": "A nomination is missing a unique ID or the required structure fields.",
    "ligand_geometry_unavailable": "The nominated ligand geometry could not be checked.",
    "ligand_input_unreadable": "The nominated ligand input could not be read.",
    "no_attributable_prediction": "The model ran but returned no prediction attributable to this candidate.",
    "no_matching_reference_measurements": "No installed reference measurement matches this compound.",
    "not_selected_or_inapplicable": "This screen was not selected or does not apply to the candidate.",
    "pose_checks_incomplete": "PoseBusters did not return every required pose check.",
    "prepared_input_or_provider_unavailable": "The prepared result input or its provider could not be used.",
    "provider_or_input_unavailable": "The screen provider or its required input was unavailable.",
    "required_structure_or_measurement_unavailable": (
        "A required structure or measurement could not be read or computed."
    ),
    "requires_two_readable_designed_chains": (
        "Sequence diversity requires at least two readable designed chains."
    ),
    "solubility_candidate_missing": "The solubility table has no row for the selected candidate.",
    "solubility_run_only": "The solubility table is run-level and cannot identify the selected candidate.",
    "trained_model_unavailable": "The trained prediction model or its assets could not be loaded.",
    "no_pass_cut": "A number was measured. No pass cut applies to it, so the check stays undecided.",
    "cpg_not_consensus": (
        "The design holds CpG and none of it is one of the two consensus hexamers. "
        "Zero hexamers is not an absence of innate-immune signal: the other sensors are not scored here."
    ),
    "predictor_not_configured": "No predictor table was found for this check.",
    "predictor_unreadable": "The predictor table could not be read.",
    "peptide_column_absent": "The table carries ranks with no peptide named.",
    "allele_column_absent": "The class II table has no allele column.",
    "allele_panel_incomplete": "The seven-allele DR panel is not fully covered.",
    "no_background_for_allele": (
        "The fitted class II model carries this allele with no background scores, so a peptide cannot be "
        "placed on a percentile rank and the missing alleles were not scored."
    ),
    "rank_absent": "The panel is covered, but no row carries a rank.",
    "rank_scale_unknown": "The table does not declare a consensus method.",
    "score_absent": "The table holds no usable number.",
    "table_not_from_this_design": "The peptides in the table are not windows of this design.",
    "proteome_not_configured": "No proteome file was given, so shared 9-mers were not counted.",
    "proteome_unreadable": "The proteome file could not be read.",
    "proteome_empty": "The proteome file holds no records.",
    "proteome_too_large": "The proteome file is larger than this check will read.",
    "proteome_too_small": "The proteome file is too small to support a clear.",
    "proteome_not_protein": "The proteome file reads as DNA or RNA, so it was not used.",
    "reference_not_configured": "No reference table was found, so there is no bar to compare against.",
    "reference_unreadable": "The reference table could not be read.",
    "reference_length_unknown": "The reference scan was filtered, so its protein length is unknown.",
    "reference_method_mismatch": "The design and the reference came from different tools.",
    "reference_method_unknown": "Exactly one of the two tables declares a method.",
    "reference_allele_mismatch": "The design and the reference used different alleles.",
    "reference_allele_unknown": "One of the two tables declares no allele.",
    "reference_width_mismatch": "The design and the reference scored different peptide lengths.",
    "reference_length_inconsistent": "One reference scan states a length its own rows contradict.",
    "reference_not_tolerated_protein": "The reference names no protein from the tolerated set.",
    "reference_rows_exceed_protein": "The reference holds more rows than one protein of that length can.",
    "reference_density_implausible": "A reference protein has more than a quarter of its windows binding.",
    "reference_ic50_not_nm": "An affinity column in the reference states no unit, so there is no bar.",
    "reference_too_short_for_width": "Every tolerated reference protein is shorter than the widths scored.",
    "cell_unparsed": "A rank, affinity or score cell is neither a number nor blank.",
    "reference_cell_unparsed": "A cell in the reference table is neither a number nor blank.",
    "network_not_permitted": "Target lookup was not requested, so this number was not fetched.",
    "threshold_not_set": "The number is shown. No cut was named, so the check stays undecided.",
    "fold_not_configured": "No plasma fold table was found in the output folder.",
    "fold_not_reported": "The plasma fold table has no usable number.",
    "fold_unreadable": "The plasma fold table could not be read.",
    "fold_target_not_in_table": "The plasma fold table labels its rows and holds none for this target.",
    "fold_too_large": "The plasma fold table is larger than this screen reads.",
    "source_not_named": "The fold table does not name the study it came from.",
    "toxicology_not_configured": "No toxicology table was found in the output folder.",
    "toxicology_unreadable": "The toxicology table could not be read.",
    "toxicology_not_reported": "The toxicology table has no usable nM reading for this check.",
    "chain_not_named": "Nothing in the run named the chain of interest, so the design was not measured.",
    "coordinates_absent": "The generated file holds a sequence and no coordinates, so no interface was measured.",
    "coordinates_unusable": "The structure loaded but its coordinates could not be used.",
    "binder_chain_absent": "The chain of interest is not in the generated structure.",
    "interface_failed": "The interface measurement did not complete for this design.",
    "structure_unreadable": "The generated structure file could not be opened or decoded.",
    "metrics_failed": "GRAVY and the instability index did not return a finite number for this chain.",
    "not_a_polypeptide": "GRAVY and the instability index are defined over amino acids. This design is neither.",
    "chain_shorter_than_dipeptide": "The instability index sums over dipeptides, and this chain is one residue.",
    "solubility_not_configured": "No solubility table was found in the output folder.",
    "solubility_unreadable": "The solubility table could not be read.",
    "solubility_not_reported": "The solubility table has no row naming a score, a method and a study.",
    "solubility_residue_profile": "The supplied table contains per-residue scores.",
    "solubility_truncated": "The solubility table has more rows than this screen will read.",
    "solubility_too_large": "The solubility file is larger than this screen will read.",
    "reading_not_decisive": "The cell bounds the reading without placing it on one side of the cut.",
    "reading_not_nm": "The cell is not a non-negative nM reading.",
    "coevolution_not_configured": "No co-evolution table was found in the output folder.",
    "coevolution_unreadable": "The co-evolution table could not be read.",
    "coevolution_missing_columns": "The study table contains none of the fields for this comparison.",
    "coevolution_not_reported": "The co-evolution table has no usable row for this check.",
    "coevolution_unparsed": "A co-evolution cell could not be read as yes or no, high or low, or toxic or non-toxic.",
    "coevolution_not_classified": "Co-evolution is not named high or low.",
    "toxicity_not_classified": "Other-species toxicity is not named toxic or non-toxic.",
    "same_shape_absent": "No row names the same shape in another species.",
    "coevolution_disagreement": "Rows with the same shape name different notes.",
    "coevolution_truncated": "The co-evolution table has more data rows than this screen will judge.",
    "coevolution_too_large": "The co-evolution file is larger than this screen will read.",
    "not_requested": "The refolding oracle was not asked about this design.",
    "oracle_not_configured": "The refolding oracle is not configured.",
    "no_manifest": "No refold requests have been written for this run.",
    "manifest_unreadable": "The refold request manifest could not be read.",
    "manifest_not_a_manifest": "The refold request manifest is not in the shape this reads.",
    "scan_incomplete": "The scan does not cover the whole chain, so a clear cannot be claimed.",
    "unscored_windows": "Some window of the chain was never scored, so a zero cannot be claimed.",
    "ic50_not_nm": "An affinity column states no unit, so not every presented peptide was read.",
    "width_without_cutoff": "Every peptide scored is of a length no published binding cut covers.",
    "calis_mask_unpublished_for_allele": "This molecule's anchors are not the ones the published score masks.",
    "no_presented_ligand": "The class I table presented nothing.",
    "no_nine_mer_ligand": "The table presented ligands, but none of length 9.",
    "presented_not_in_design": "The presented peptides are not in this chain.",
    "cluster_singleton_not_evidence": "The target is alone in its UniRef50 cluster. That is not a clear.",
    "gene_not_in_compara": "Ensembl Compara holds no gene tree for the target, so its paralogs could not be measured.",
    "compara_gene_ambiguous": "Ensembl returned multiple genes and could not verify a unique match.",
    "gene_symbol_not_found": "No gene symbol was found for the accession, so Compara could not be asked for paralogs.",
    "cluster_not_found": "The paralog lookup found no cluster for the target.",
    "members_not_listed": "The cluster was found, but its members were not listed.",
    "members_truncated": "The member list came back truncated, so it cannot be counted.",
    "target_not_accession": "The target is a gene symbol and no condition spec resolved it.",
    "target_accession_ambiguous": "Two condition specs in this campaign name different accessions.",
    "target_not_named": "The run names no target at all.",
    "target_not_reported": "The atlas holds no entry for this target.",
    "concentration_not_reported": "The atlas holds no blood concentration for this target.",
    "concentration_invalid": "The atlas row contains a negative blood concentration.",
    "partners_not_listed": "The partner lookup returned no list.",
    "compara_identities_incomplete": "Some returned Ensembl records lack a usable percent identity.",
    "degree_censored": "The partner count came back censored.",
    "lookup_unavailable": "The lookup service did not answer.",
    "sequence_absent": "No designed sequence was available to measure.",
    "structure_unparsed": "A loop in the generated file could not be read as rows, so nothing was taken from it.",
    "designs_absent": "No generated structure file was found for per-design measurements.",
    "evaluation_structure_table_only": "The offline evaluator recorded inputs. This screen read only their table.",
    "designs_compressed": "The packed structure files could not be opened as text CIFs.",
    "metrics_not_configured": "No per-design metrics table was found in the output folder.",
    "metrics_aggregation_required": "The published metrics do not account for the current job tables.",
    "metrics_publication_pending": "A metrics writer has an unfinished publication in this directory.",
    "metrics_provenance_mismatch": "The published metrics differ from the CSV recorded at aggregation.",
    "metrics_provenance_unreadable": "The recorded aggregation sources could not be verified.",
    "not_evaluated": "No declared pass criterion was evaluated for this run.",
    "metrics_incomplete": "Some applicable designs lack a valid result or a required measurement.",
    "ligand_identity_mismatch": "The panel contains measurements for a different compound.",
    "ligand_identity_unverified": "The compound identity could not be verified against the panel.",
    "panel_opinions_incomplete": "At least one panel method has an unresolved reading.",
    "criteria_not_found": "The declared pass criteria could not be read.",
    "criteria_not_declared": "The pass criteria file declares none.",
    "thresholds_not_resolved": "This criterion borrows its bounds in a form this page does not resolve.",
    "metrics_not_reported": "The metrics table holds no rows.",
    "metrics_unreadable": "The metrics table could not be read.",
    "metrics_too_large": "The metrics file is larger than this screen will read.",
    "metrics_columns_repeated": "The metrics table names a column this screen reads more than once.",
    "metrics_row_too_long": "A metrics row carries more fields than its own header.",
    "metrics_row_too_short": "A metrics row stops short of its own header.",
    "metrics_row_absent": "No row of the metrics table names this design.",
    "metrics_row_ambiguous": "Two metrics rows name this design and disagree about it.",
    "metrics_row_shared": "The same metrics evidence matches multiple structure files.",
    "chain_disagreement": "The metrics table names more than one chain of interest.",
    "chain_shorter_than_window": "The chain is shorter than the 19-residue window, so it was not assessed.",
    "hydropathy_unknown": "The chain carries a letter with no hydropathy value.",
    "transcriptome_not_configured": "No reference was found for the off-target seed count.",
    "transcriptome_unreadable": "The reference could not be read.",
    "transcriptome_empty": "The reference holds no sequence.",
    "transcriptome_too_large": "The reference is larger than this screen will read.",
    "transcriptome_too_small": "The reference is too small to support a clear.",
    "transcriptome_not_nucleic": "The reference does not read as DNA or RNA.",
    "sequence_not_nucleic": "The designed chain is not a DNA or RNA sequence.",
    "chain_shorter_than_seed": "The design is shorter than one 15-base seed.",
    "design_windows_unscannable": "Every seed window of this design spans an ambiguity code, so nothing was searched.",
    "cpg_free_not_evidence": "The design carries no CpG at all. That is not a clear for the other innate sensors.",
    # The screening-extras checks: interface quality, construct synthesis, ligand
    # alerts, biosecurity, novelty, off-target, antibody developability and
    # humanness. See docs/screening-implementation-handoff.md.
    "empty_command": "A screening tool was asked to run with no command, so nothing was measured.",
    "interface_quality_failed": "The interface quality measurement did not complete for this design.",
    "module_unavailable": "The module this check runs could not be imported, so the check did not run.",
    "synthesis_failed": "The construct synthesis screen did not return a reading for this sequence.",
    "no_commec_verdict": "The biosecurity screen ran and its flag table names no recommendation for this design.",
    "no_numbered_chains": "No chain was IMGT-numbered, so there are no antibody regions to scan.",
    "oracle_unreadable": "The developability oracle's table could not be read.",
    "oracle_too_large": "The developability oracle's table is larger than this screen will read.",
    "oracle_columns_absent": (
        "The table defines none of the columns this oracle reports, so it is not that oracle's output."
    ),
    "oracle_truncated": "The developability oracle's table holds more rows than this screen will judge.",
    "oracle_not_reported": "The developability oracle's table holds no row carrying a usable score.",
    "no_rows_query_may_not_have_been_read": (
        "Foldseek returned nothing for this design. At this E-value a chain that was searched comes back with "
        "something, so the file was most likely never read, and nothing similar cannot be told from nothing searched."
    ),
    "no_scorable_peptides": "The domain yields no 9-mer of standard residues, so no human peptide was looked up.",
    "no_paired_chains_supplied": "Antibody-likeness is scored over a heavy and light pair, and none was supplied.",
}
#: What to do about a blocker. The wording follows the "What to do" column of
#: docs/reference/screen-inputs.md rather than new prose, so the panel and that
#: reference cannot drift apart.
_ACTIONS = {
    "No result for this candidate.": "Check the candidate identifier and the original screening record.",
    "The native tool could not evaluate this input.": "Review the method's input requirements.",
    "Review the ChEMBL export and generic attachments separately.": "Keep each source in a separate review.",
    "Check the ChEMBL activity page, assay metadata and named ligand table.": (
        "Check the complete activity page, assay identifiers and named ligand table."
    ),
    "Check the BayeshERG reference report, structures and all three attached readings.":
        "Check the BayeshERG reference report, structures and all three attached readings.",
    "Check the Chemprop BSEP reference archive, saved similarities and drawings.":
        "Check the Chemprop BSEP reference archive, saved similarities and drawings.",
    "Check the HPA study, control group, reference files and saved measurements.":
        "Check the HPA study, control group, reference files and saved measurements.",
    "Check the archived CATH requests, labels, observations and all 24 original files.":
        "Check the archived CATH requests, labels, observations and all 24 original files.",
    "Check the complete Foldseek TM-score panel, its structures and saved observations.":
        "Check the complete Foldseek TM-score panel, its structures and saved observations.",
    "Check the complete GearNet reference panel, files and saved labels.":
        "Check the complete GearNet reference panel, files and saved labels.",
    "Check the saved DockQ models, references, chain mappings and global scores.":
        "Check the saved DockQ models, references, chain mappings and global scores.",
    "Check the saved Ensembl comparisons, gene IDs and structure mappings.":
        "Check the saved Ensembl comparisons, gene IDs and structure mappings.",
    "Check the saved Fnat models, references, chain mappings and interface reports.":
        "Check the saved Fnat models, references, chain mappings and interface reports.",
    "Check the saved MMseqs2 inputs, completion receipts and alignment tables.":
        "Check the saved MMseqs2 inputs, completion receipts and alignment tables.",
    "Check the saved UniRef50 source records, structures and accession mappings.":
        "Check the saved UniRef50 source records, structures and accession mappings.",
    "Check the two saved contact surfaces, chain labels and model files.":
        "Check the two saved contact surfaces, chain labels and model files.",
    "Review the AlchemTest structure, both stage records and all four measurements.":
        "Review the AlchemTest structure, both stage records and all four measurements.",
    "attached_observations_unreadable": "Check the original screening attachment and restore its readable JSON record.",
    "bench_status_missing": "Supply the actual recorded experimental status and its supporting evidence.",
    "no_matching_experimental_record": (
        "Attach the experimental record with the correct run or candidate identifier if one exists."
    ),
    "scientific_metric_redaction_unverified": (
        "Compare the original and archived metric tables before using their scientific values."
    ),
    "source_structure_unreadable": "Supply the original readable coordinate structure and verify its file format.",
    "source_structure_unverified": (
        "Compare the original and archived coordinate content and annotations before trusting the archived structure."
    ),
    "structure_has_no_single_model": "Identify the exact single coordinate model for this candidate.",
    "structure_unreadable_or_invalid": (
        "Validate the original structure and regenerate the handoff from the readable model."
    ),
    "target_interface_chain_identity_unavailable": (
        "Verify the exact binder and target chain assignments in the saved coordinate model."
    ),
    "target_interface_intended_reference_unmapped": (
        "Check the source construct's UniProt accession and reference segment mapping."
    ),
    "target_interface_structure_unavailable": (
        "Supply readable original and designed coordinate models for the same candidate."
    ),
    "target_interface_structure_size_unavailable": (
        "Select an eligible single coordinate model within the interface attribution size limit."
    ),
    "target_interface_multiple_models": (
        "Identify the exact single model for the intended source or designed structure."
    ),
    "target_interface_residue_identity_unavailable": (
        "Check the source and model residue numbering, component names and insertion codes."
    ),
    "target_interface_atom_identity_unavailable": (
        "Resolve atom identities and alternate conformations using the original structure before repeating attribution."
    ),
    "target_interface_coordinates_unavailable": (
        "Check the original atom positions and occupancies before repeating the calculation."
    ),
    "target_interface_reference_mapping_ambiguous": (
        "Resolve overlapping or conflicting accession segments using the source reference records."
    ),
    "target_interface_source_residue_mismatch": (
        "Check the exact conditioned target and generated target coordinates "
        "against the same residue and chain assignments."
    ),
    "target_interface_carrier_only": (
        "Review the intended epitope on a native target construct and validate carrier and target separately."
    ),
    "calibrated_bond_angle_conflicting_receipts": (
        "Review both receipts, their reference identities and their measurement coverage before qualification."
    ),
    "calibrated_bond_angle_incomplete_coverage": (
        "Review the unresolved bonded angles and reference coverage before assessing qualification."
    ),
    "calibrated_bond_angle_result_unverified": (
        "Run or retrieve the calibrated screen for the exact saved candidate and verify its structure digest."
    ),
    "calibrated_bond_angle_outlier_limit": (
        "Review the flagged angles against their calibrated references before selecting a qualified candidate."
    ),
    "refold_criterion_failed": (
        "Review each refold method and its recorded campaign thresholds before selecting the candidate."
    ),
    "refold_criterion_unresolved": (
        "Acquire the remaining attributable refold measurements or review their individual blockers."
    ),
    "calibrated_bond_angle_not_recorded": (
        "Check the candidate's saved CCTBX geostd receipt and its coverage."
    ),
    "calibrated_bond_angle_reference_mismatch": (
        "Compare the receipt with the 2025.11 geostd tables for the modeled residues."
    ),
    "qualification_identity_unverified": (
        "Check the design checksum, chain assignments and original screening record."
    ),
    "qualification_intended_contact_unconfirmed": (
        "Check the target accession, reference mapping and contact record for this design."
    ),
    "qualification_refold_not_applicable": (
        "Review the recorded molecular type and chain roles before interpreting the refold criterion."
    ),
    "experimental_review_invalid": (
        "Check the review schema, measurement, control status and comparison fields."
    ),
    "experimental_review_source_mismatch": (
        "Compare the recorded evidence checksum with the archived measurement file."
    ),
    "experimental_review_identity_mismatch": (
        "Check the design checksum, target identifiers, protocol, endpoint and units on both records."
    ),
    "experimental_review_decision_mismatch": (
        "Check the comparison operator and threshold against the original review."
    ),
    "experimental_criterion_failed": (
        "Review the measurement, controls and criterion in the experimental evidence table."
    ),
    "experimental_qualification_not_established": (
        "Record the candidate-specific assay measurements, controls and acceptance criteria "
        "when experimental results exist."
    ),
    "too_many_ligands": "Select one candidate or use smaller batches.",
    "unsupported_ligand": "Check the original nomination against the method's documented scope.",
    "generation_plan_unreadable": "Check the saved plan before interpreting coverage.",
    "requested_count_unspecified": "Report observed counts without a planned-attempt rate.",
    "generated_protein_complex_required": "Check the selected file and its chain assignments.",
    "design_changed_during_refold": "Confirm which file belongs to this run before reviewing the result.",
    "design_identity_unverified": "Check the file digest and chain identifiers in the original receipt.",
    "conflicting_design_identity": "Compare the file digests and chain identifiers across the receipts.",
    "invalid_campaign_metrics": "Check the original output for missing or invalid fields.",
    "predictor_input_or_output_missing": "Compare the available files with the predictor's run record.",
    "refold_output_directory_not_empty": "Preserve the earlier files and use a fresh output folder.",
    "unknown_boltz_screen": "Check the method identifier against the current picker.",
    "boltz2_runtime_or_local_weights_missing": "Review the installation status on the screening host.",
    "boltz_prediction_failed": "Check the predictor log for the reported error.",
    "incomplete_boltz_artifacts": "Check the original run for missing or unreadable output files.",
    "unknown_measurement": "Refresh the screen picker and select a current measurement.",
    "bayesherg_worker_unavailable": "Check the documented BayesHERG Linux runtime and checkpoint.",
    "cellprofiler_record_invalid": "Regenerate the image comparison from the original fields and masks.",
    "cellprofiler_manifest_missing": "Supply cellprofiler.json with candidate and control fields and their masks.",
    "cellprofiler_invalid_manifest": "Check candidate names and comparison records against the manifest format.",
    "cellprofiler_candidate_not_nominated": "Select the nominated candidate or add its matched image comparison.",
    "cellprofiler_invalid_pair": "Identify the candidate, specimen, annotated region and controls for this comparison.",
    "cellprofiler_control_mismatch": "Check roles, specimens, regions and acquisition conditions for both fields.",
    "cellprofiler_image_conflict": "Verify each source image's specimen and role in the panel.",
    "cellprofiler_duplicate_pair": "Supply each comparison once and distinguish separately acquired fields.",
    "cellprofiler_runtime_unavailable": "Configure the pinned CellProfiler runtime on the screening host.",
    "cellprofiler_measurement_failed": "Check the supplied fields and masks, then rerun the local stain analysis.",
    "cellprofiler_budget_exceeded": "Select a smaller set of comparisons within the run limits.",
    "cellprofiler_invalid_image_path": "Use the documented relative filenames for images and masks stored in the run.",
    "cellprofiler_file_unavailable": "Restore the named regular file and keep it unchanged while scanning.",
    "cellprofiler_image_budget_exceeded": "Export a smaller field and its corresponding mask at the same scale.",
    "cellprofiler_image_format": "Supply a readable RGB field in a supported lossless format.",
    "cellprofiler_mask_format": "Export a nonempty binary mask for the annotated region.",
    "cellprofiler_grid_mismatch": "Export the image and its mask on the same pixel grid and orientation.",
    "cellprofiler_image_reader_unavailable": "Install the documented image reader in the screening environment.",
    "cellprofiler_execution_timeout": "Check field dimensions and runtime availability before repeating the analysis.",
    "pksim_manifest_missing": "Supply pksim.json with a prepared human model for the nominated compound.",
    "canagliflozin_manifest_missing": "Add canagliflozin_pbpk.json to the run to nominate the reference control.",
    "canagliflozin_invalid_manifest": "Select the version 1 oral_reference scenario in canagliflozin_pbpk.json.",
    "canagliflozin_requires_run_scope": "Select the whole run to simulate the fixed reference dose.",
    "canagliflozin_model_missing": "Install the published canagliflozin model release.",
    "canagliflozin_model_integrity": "Restore the verified canagliflozin model from its published release.",
    "canagliflozin_solver_unavailable": "Install the supported solver for the canagliflozin model.",
    "canagliflozin_timeout": "Retry the reference control when local CPU resources are available.",
    "canagliflozin_simulation_failed": "Check the installed model and solver before rerunning the reference control.",
    "canagliflozin_invalid_report": "Run the reference control again to obtain a validated report.",
    "toxscan_manifest_missing": "Import the downloaded CSV for a named ligand to create toxscan.json.",
    "toxscan_nomination_changed": "Prepare a request for the current structure and select its matching export.",
    "toxscan_import_conflict": "Review the existing files or import into a separate run with the intended ligand.",
    "toxscan_invalid_request_digest": "Use the 64 lowercase hexadecimal characters from the prepared request.",
    "toxscan_import_write_failed": "Check the run's available storage and write permissions before retrying.",
    "toxscan_ames_select_one": "Choose a candidate in the picker or supply its ID on the command line.",
    "toxscan_ames_model_missing": "Fit the fingerprint model using the released Ames splits and the training script.",
    "toxscan_ames_model_integrity": "Restore the matching model and evaluation files, or train a fresh local fit.",
    "toxscan_ames_runtime_unavailable": "Use the configured screening environment with its CPU dependencies.",
    "toxscan_ames_invalid_structure": "Review the exact nominated single-molecule graph and its stereochemistry.",
    "toxscan_ames_invalid_metrics": "Restore the evaluation record produced with the installed model.",
    "toxscan_ames_invalid_report": "Run the local model again on the nominated ligand.",
    "toxscan_invalid_manifest": "Check the candidate ID, ToxScan source and export digest in toxscan.json.",
    "toxscan_export_missing": "Place the saved export beside toxscan.json as toxscan.csv.",
    "toxscan_invalid_export": "Check the original ToxScan CSV and its header.",
    "toxscan_export_digest_mismatch": "Select the matching CSV or update the nomination after checking the new file.",
    "toxscan_candidate_table_required": "Supply the candidate ID and its SMILES in ligand_candidates.tsv.",
    "toxscan_candidate_not_nominated": "Select the candidate named in the ToxScan manifest and ligand table.",
    "toxscan_ambiguous_nomination": "Use one candidate-table row with its ID and a complete molecular structure.",
    "toxscan_invalid_structure": "Check the nominated candidate SMILES, including stereochemistry and charge.",
    "toxscan_rdkit_unavailable": "Install RDKit to match the candidate to the ToxScan export.",
    "toxscan_invalid_report": "Read the original matched CSV again to rebuild the report.",
    "toxscan_invalid_export_schema": "Use the original Export CSV download from the ToxScan results page.",
    "toxscan_invalid_export_value": "Check the reported labels, numeric displays and applicability fields in the CSV.",
    "toxscan_invalid_domain": "Check the original applicability-domain field in the platform export.",
    "toxscan_structure_not_found": "Check the identity and stereochemistry of the candidate against the export.",
    "toxscan_ambiguous_export": "Supply an export containing one unambiguous match for this structure.",
    "pksim_invalid_manifest": "Check the manifest fields and identify each candidate and scenario unambiguously.",
    "pksim_candidate_not_nominated": "Select a nominated candidate or prepare a PK-Sim scenario for this molecule.",
    "pksim_molecule_mismatch": "Verify the candidate's molecular nomination against the compound in the model.",
    "pksim_invalid_model": "Supply a readable model file in the documented PK-Sim input format.",
    "pksim_model_mismatch": "Check the model's identity and digest against the original export for this candidate.",
    "pksim_model_unregistered": "Register the intended PK-Sim snapshot locally and verify its digest in the manifest.",
    "pksim_compound_mismatch": "Verify the registered compound name and full InChIKey for this snapshot.",
    "pksim_budget_exceeded": "Check the documented input and simulation limits and select a bounded case.",
    "pksim_invalid_export": "Verify the simulation completed and inspect the exported time points and concentrations.",
    "pksim_output_missing": "Select the full output path in the simulation and match it exactly in the manifest.",
    "pksim_unsupported_unit": "Use a supported concentration unit for the output and a supported unit for time.",
    "pksim_runtime_unavailable": "Configure the documented PK-Sim runtime on the screening host.",
    "pksim_execution_failed": "Reproduce the nominated case in PK-Sim and inspect its configuration.",
    "pksim_execution_timeout": "Check the model and its time grid before repeating the calculation.",
    "pksim_unsupported_snapshot": "Export a supported PK-Sim scenario using the documented snapshot format.",
    "cypstrate_invalid_manifest": "Check the named candidates and fields in cypstrate.json.",
    "cypstrate_invalid_mode": "Choose best_performance or full_coverage.",
    "cypstrate_exposure_unspecified": "Set systemic to true or false for the nominated molecules.",
    "cypstrate_invalid_isoforms": "List each supported CYP isoform once per candidate.",
    "cypstrate_unsupported_input": "Supply the intended small-molecule form with at most 256 atoms.",
    "cypstrate_candidate_not_nominated": "Select a named candidate with an isoform hypothesis in cypstrate.json.",
    "cypstrate_nonsystemic": "Reserve this screen for a documented systemic metabolism question.",
    "cypstrate_unattributed_result": "Check the nominations and rerun with the pinned CYPstrate image.",
    "cypstrate_preprocessing_failed": "Review the intended compound and the authors' preprocessing scope.",
    "cypstrate_invalid_output": "Verify the pinned image and repeat the affected nomination.",
    "cypstrate_no_consensus": "Keep the abstention when planning follow-up testing for this isoform.",
    "cypstrate_no_usable_results": "Review the blocker on each requested isoform.",
    "cypstrate_image_unavailable": "Start the local Docker engine and pull the digest documented for CYPstrate.",
    "cypstrate_execution_timeout": "Retry with a smaller set of nominations.",
    "cypstrate_runtime_failed": "Check local Docker availability and the memory allocated to the engine.",
    "candidate_missing_from_table": "Add the candidate ID and its intended SMILES to ligand_candidates.tsv.",
    "duplicate_candidate_nomination": "Keep one unambiguous row per candidate ID.",
    "invalid_molecular_nomination": "Supply one candidate ID and one valid SMILES on the row.",
    "requires_one_supported_organic_molecule": "Nominate the intended single molecular form of up to 256 atoms.",
    "candidate_outside_comparison": "Select a member listed in scscore_comparison.json.",
    "named_candidate_table_required": "Supply ligand_candidates.tsv with candidate_id and smiles columns.",
    "two_distinct_compounds_required": "Nominate at least two chemically distinct, otherwise comparable candidates.",
    "no_eligible_nominations": "Review the blocker recorded for each nominated candidate.",
    "no_valid_scscore_results": "Check the individual candidate blockers and the installed checkpoint.",
    "invalid_scscore_result": "Verify the pinned model and rerun the comparison.",
    "scscore_fingerprint_unavailable": "Check the nominated chemical form and the local RDKit installation.",
    "scscore_provider_unavailable": "Check the local NumPy, RDKit and pinned SCScore installation.",
    "invalid_scscore_layer_shape": "Restore the released checkpoint with scripts/install_scscore.py.",
    "scscore_weights_digest_mismatch": "Restore the released checkpoint with scripts/install_scscore.py.",
    "duplicate_comparison_field": "Keep a single value for each field in scscore_comparison.json.",
    "invalid_scscore_comparison": "Use the documented candidates list and optional decision_evidence object.",
    "comparison_requires_two_to_256_candidates": "List the IDs of the candidates in the comparison being decided.",
    "invalid_or_duplicate_comparison_candidate": "Give each nominated molecule one distinct candidate ID.",
    "invalid_decision_evidence": "Use the documented route reference, cost reference and resolution fields.",
    "invalid_decision_evidence_reference": "Use the identifier of the review record or omit an unavailable reference.",
    "invalid_resolution_declaration": "Set resolves_comparison to true or false without quotes.",
    "incomplete_route_and_cost_resolution": "Cite both records or leave the decision open.",
    "spyrmsd_calculation_failed": "Check that the nominated poses describe the same ligand in the declared frame.",
    "spyrmsd_unavailable": "Check the sPyRMSD installation and its graph backend.",
    "ames_input_limit_exceeded": "Use a nomination file within the 1 MiB and 256-row limits.",
    "ames_resource_limit_exceeded": "Check the released classification files and available scratch space.",
    "unsupported_ames_structure": "Nominate the intended connected, closed-shell organic species explicitly.",
    "dili_structure_unsupported": "Nominate the intended connected, closed-shell organic molecule.",
    "dili_inputs_over_limit": "Use a nomination file within the 1 MiB and 256-row limits.",
    "dili_resources_unavailable": "Verify the installed classification files match the supported release.",
    "delphi_candidate_id_duplicate": "Keep one explicit VH/VL nomination for each candidate.",
    "delphi_candidate_id_invalid": "Use the documented candidate identifier format.",
    "delphi_candidate_not_nominated": "Supply the selected candidate's exact name and paired variable domains.",
    "delphi_cdr3_unsupported": "Review the full variable domain and the numbered IMGT CDR3 region.",
    "delphi_chain_roles_invalid": "Check that the heavy variable domain is in VH and the light domain in VL.",
    "delphi_checkpoint_invalid": "Verify the file against the published release digest before retrying.",
    "delphi_checkpoint_missing": "Install the documented IPI DELPHI PSR checkpoint in the local data directory.",
    "delphi_domain_incomplete": "Nominate complete variable domains without constant regions or linkers.",
    "delphi_domain_length_out_of_range": "Check that the complete variable domains fit the model's length limits.",
    "delphi_domain_numbering_failed": "Check the submitted domains and the local numbering runtime.",
    "delphi_domain_numbering_unavailable": "Verify the local CPU ANARCII installation.",
    "delphi_domain_residues_unsupported": "Provide the actual variable domains with standard amino acids only.",
    "delphi_domains_required": "Do not substitute a single-domain VHH or an unpaired chain.",
    "delphi_inference_failed": "Verify the local model and CPU runtime before retrying.",
    "delphi_no_predictions": "Review the nomination and model blockers shown here.",
    "delphi_pair_header_invalid": "Use the exact tab-separated DELPHI nomination header.",
    "delphi_pair_width_invalid": "Supply the candidate ID and both variable domains on the same row.",
    "delphi_pairs_empty": "Add at least one named pair.",
    "delphi_pairs_missing": "Supply the documented DELPHI nomination table beside the finished run.",
    "delphi_pairs_over_limit": "Split the work into files within the documented size and row limits.",
    "delphi_pairs_unreadable": "Check the encoding and use a readable regular file beside the run.",
    "delphi_prediction_record_invalid": "Re-screen the nominated antibody pair with the supported DELPHI release.",
    "delphi_runtime_unavailable": "Check that the local PyTorch CPU runtime and model are compatible.",
    "delphi_worker_timeout": "Check the local CPU runtime or submit a smaller nominated batch.",
    "httk_ambiguous_ligand": "Resolve conflicting candidate, ligand, and reference assignments before retrying.",
    "httk_candidate_not_nominated": "Supply the selected candidate's exact ID and its reviewed CAS and DTXSID pair.",
    "httk_human_inputs_unavailable": "Keep the result untested. Do not substitute predicted or animal inputs.",
    "httk_identity_reference_unavailable": "Install or restore the verified EPA DSSTox reference for this release.",
    "httk_input_over_limit": "Use files and candidate counts within the documented EPA httk limits.",
    "httk_invalid_draws": "Do not interpret an incomplete set of simulated estimates.",
    "httk_invalid_ligand": "Check that the named ligand is the intended connected small molecule.",
    "httk_invalid_manifest": "Check the documented format and exact CAS and DTXSID pair for each nominated candidate.",
    "httk_legacy_identity_unverified": "Re-screen the original ligand and nomination with the current EPA httk method.",
    "httk_manifest_missing": "Supply the documented EPA httk nomination file beside the finished run.",
    "httk_manifest_over_limit": "Use a nomination file within the documented size limit.",
    "httk_manifest_unreadable": "Use a readable regular nomination file beside the finished run.",
    "httk_missing_ligand": "Check the candidate name against the run's explicit ligand nominations.",
    "httk_model_inapplicable": "Use another method suited to the compound or experimental question.",
    "httk_named_nominations_required": "Supply the run's named ligand table with the documented nomination manifest.",
    "httk_no_usable_results": "Review the reference-specific blockers before interpreting the run.",
    "httk_rdkit_unavailable": "Check the documented RDKit installation.",
    "httk_record_invalid": "Re-screen the original nominations with the supported EPA httk runtime.",
    "httk_reference_identity_unavailable": "Check the source identifiers against the pinned package's reference data.",
    "httk_runtime_unavailable": "Install or select the documented local R and httk runtime.",
    "httk_scenario_unsupported": "Use only the documented fixed oral reference scenario.",
    "httk_simulation_failed": "Check the nominated reference and local R runtime before retrying.",
    "httk_structure_mismatch": "Check the ligand structure and stereochemistry against its EPA identifiers.",
    "httk_structure_unmapped": "Check the CAS and DTXSID against the pinned EPA DSSTox release.",
    "httk_worker_failed": "Verify the pinned local R and httk runtime before retrying.",
    "httk_worker_timeout": "Check the local R runtime or select one eligible candidate.",
    "molprobity_candidate_ambiguous": "Select a finished candidate that has one clearly attributable structure.",
    "molprobity_candidate_not_found": "Select an existing finalized candidate and its generated structure.",
    "molprobity_incomplete_heavy_atoms": "Review the supplied heavy-atom coverage before interpreting geometry.",
    "molprobity_input_over_limit": "Select a finished structure within the documented input limits.",
    "molprobity_metric_failed": "Check the relevant structure coverage and cctbx installation before retrying.",
    "molprobity_models_missing": "Use a finished run with an attributable generated structure.",
    "molprobity_no_eligible_contacts": "Check whether all-atom contacts are measurable in this structure.",
    "molprobity_no_eligible_residues": "Check whether this model contains assessable backbone or side-chain torsions.",
    "molprobity_no_measurements": "Review the model and metric blockers. No result is not a zero outlier rate.",
    "molprobity_provider_failure": "Verify the local cctbx runtime and review the selected geometry input.",
    "molprobity_record_invalid": "Re-screen the candidate with the supported runtime and original structure.",
    "molprobity_reference_unavailable": "Check the matching pinned reference data in the trusted cctbx installation.",
    "molprobity_runtime_unavailable": "Install or select the documented cctbx CPU runtime.",
    "molprobity_structure_invalid": "Check the format, atom records, and supported model scope.",
    "molprobity_b_factor_format": "Check the original B-factor field for missing or out-of-range values.",
    "molprobity_structure_unreadable": "Check the file or supply the original regular generated structure.",
    "molprobity_timeout": "Check the local runtime or run the screen for one eligible candidate.",
    "molprobity_too_many_models": "Select one named candidate or a small set of finalized models.",
    "molprobity_unsupported_model": "Review the documented supported composition and model scope.",
    "molprobity_zstd_unavailable": "Use the documented Zstandard reader or the original uncompressed structure.",
    "pdbcheck_models_missing": "Use a finished run with an attributable generated structure.",
    "pdbcheck_too_many_models": "Select one named candidate or a small set of finalized models.",
    "pdbcheck_candidate_not_found": "Select an existing finalized candidate and its generated structure.",
    "pdbcheck_candidate_ambiguous": "Select a finished candidate that has one clearly attributable structure.",
    "pdbcheck_structure_unreadable": "Check the file or supply the original regular generated structure.",
    "pdbcheck_input_over_limit": "Select a finished structure within the documented input limits.",
    "pdbcheck_zstd_unavailable": "Use the documented Zstandard reader or the original uncompressed structure.",
    "pdbcheck_structure_invalid": "Review the original atom records and model identifiers.",
    "pdbcheck_runtime_unavailable": "Install or select the supported local PDBCheck runtime.",
    "pdbcheck_provider_failure": "Check the PDBCheck runtime and the selected structure before retrying.",
    "pdbcheck_not_recorded": "Check for an attributed PDBCheck receipt for this structure.",
    "pdbcheck_steric_limit": "Check the steric contact count in the candidate's PDBCheck record.",
    "pdbcheck_tight_review": "Check the tight contacts separately from the steric contact count.",
    "pdbcheck_conflicting_receipts": "Compare the saved measurements for the same coordinate file.",
    "pdbcheck_result_unverified": "Compare the PDBCheck input checksum with the saved structure.",
    "pdbcheck_unsupported_model": "Review the supported elements, chain identifiers and model composition.",
    "pdbcheck_no_eligible_contacts": "Check that the structure contains eligible atoms in at least two chains.",
    "pdbcheck_no_measurements": "Review the candidate-specific contact blockers.",
    "pdbcheck_pair_limit": "Review the selected coordinates for excessive overlap.",
    "pdbcheck_record_invalid": "Re-screen the candidate with the supported runtime and original structure.",
    "bond_angle_models_missing": "Use a finished run with an attributable generated structure.",
    "bond_angle_too_many_models": "Select one named candidate or a small set of finalized models.",
    "bond_angle_candidate_not_found": "Select an existing finalized candidate and its generated structure.",
    "bond_angle_candidate_ambiguous": "Select a finished candidate that has one clearly attributable structure.",
    "bond_angle_structure_unreadable": "Check the file or supply the original regular generated structure.",
    "bond_angle_input_over_limit": "Select a finished structure within the documented input limits.",
    "bond_angle_zstd_unavailable": "Use the documented Zstandard reader or the original uncompressed structure.",
    "bond_angle_structure_invalid": (
        "Review atom positions, component identifiers and connectivity in the original file."
    ),
    "bond_angle_runtime_unavailable": "Install or select the supported local geometry runtime and CCD reference data.",
    "bond_angle_provider_failure": "Check the local geometry runtime and the selected structure before retrying.",
    "bond_angle_unsupported_model": "Review the model scope and chemical component identities.",
    "bond_angle_no_measurements": "Review the candidate-specific geometry blockers.",
    "bond_angle_angle_limit": "Inspect the supplied covalent graph and select a model within the documented limits.",
    "bond_angle_no_eligible_angles": (
        "Check that the structure contains connected heavy-atom triplets within components."
    ),
    "bond_angle_reference_unavailable": "Check the local CCD references for the nominated components.",
    "bond_angle_calibration_reference_unavailable": (
        "Verify the installed CCTBX geostd files against the 2025.11 release."
    ),
    "bond_angle_record_invalid": "Re-screen the candidate with the supported runtime and original structure.",
    "peptide_rbc_candidate_not_nominated": "Supply the selected candidate's exact ID and its matching lab evidence.",
    "peptide_rbc_candidate_unknown": "Check the observation against the finished run's candidate inventory.",
    "peptide_rbc_candidates_unavailable": "Use a finished peptide run with an attributable design inventory.",
    "peptide_rbc_controls_failed": "Keep the failed result separate. Ask the lab for a qualified report.",
    "peptide_rbc_controls_invalid": "Use the lab's documented status in the supported format.",
    "peptide_rbc_controls_unreported": "Obtain the lab's documented positive and negative control assessment.",
    "peptide_rbc_duplicate_observation": "Give each distinct observation its own ID for that candidate.",
    "peptide_rbc_empty": "Supply at least one lab observation with its conditions and attribution.",
    "peptide_rbc_exposure_invalid": "Use the concentration and duration recorded by the lab.",
    "peptide_rbc_header_invalid": "Use the exact tab-separated header from the screen reference.",
    "peptide_rbc_identifier_invalid": "Use opaque IDs for the candidate, observation, formulation, source and context.",
    "peptide_rbc_matrix_unsupported": "Keep washed-cell and whole-blood evidence distinct.",
    "peptide_rbc_missing": "Place the documented evidence table beside the finished run.",
    "peptide_rbc_no_qualified_observations": "Review the row-specific blockers before drawing any conclusion.",
    "peptide_rbc_over_limit": "Use a file within the documented size and row limits.",
    "peptide_rbc_readout_invalid": "Use the reported exact percent. Do not convert an inequality or fill in a blank.",
    "peptide_rbc_record_invalid": "Review the source and re-screen the supplied lab record.",
    "peptide_rbc_row_width_invalid": "Supply one field per column without extra tab delimiters.",
    "peptide_rbc_species_unsupported": "Keep the lab's stated species. Do not relabel animal evidence as human.",
    "peptide_rbc_unit_unsupported": "Use the documented original unit without inferring a conversion.",
    "peptide_rbc_unreadable": "Check the encoding and use a readable regular file beside the run.",
    "microsomal_clearance_input_limit_exceeded": "Use a nomination file within the 1 MiB and 256-row limits.",
    "microsomal_clearance_resource_limit_exceeded": "Check the released regression files and available scratch space.",
    "unsupported_microsomal_clearance_structure": "Nominate the intended connected, closed-shell organic molecule.",
    "unsupported_caco2_structure": "Nominate the intended connected, closed-shell organic molecule.",
    "caco2_input_limit_exceeded": "Use a nomination file within the 1 MiB and 256-row limits.",
    "caco2_checkpoint_missing": "Ask the administrator to install the published v1 checkpoint.",
    "caco2_checkpoint_invalid": "Verify the published checkpoint against the documented SHA-256.",
    "caco2_runtime_unavailable": "Check the installed ligand-safety environment and checkpoint-read support.",
    "caco2_output_contract_mismatch": "Check the checkpoint and runtime versions before retrying.",
    "provider_dependency_unavailable": "Check the installed predictor environment and its required dependencies.",
    "missing_provider_row": "Review the nomination and rerun the selected prediction if it is in scope.",
    "duplicate_provider_row": "Check the saved result for inconsistent compound identifiers and rerun the prediction.",
    "duplicate_candidate_id": "Give each candidate row a unique identifier and run the screen again.",
    "foldseek_result_invalid": "Check the alignment table against the requested Foldseek output columns.",
    "independently_prepared_subsystems": "Check the preparation provenance before interpreting energy differences.",
    "invalid_candidate_table_width": "Check the row against the header and the delimiter of the selected format.",
    "invalid_molecular_structure": "Inspect the candidate's chemical structure in the source file.",
    "invalid_provider_result": "Inspect the predictor output for the affected compound.",
    "invalid_qupkake_manifest": "Check the selected QupKake input and its tautomer setting.",
    "invalid_sygma_manifest": "Check the selected ligand input and the phase counts in the SyGMa manifest.",
    "invalid_sygma_scenario": "Use supported integer counts for the phase I and phase II steps.",
    "ligand_binder_kind_required": "Select the run containing the small-molecule candidates.",
    "ligand_input_missing": "Check that the selected candidate file exists in the run.",
    "missing_candidate_id": "Assign a unique identifier to the row before retrying.",
    "native_tnp_failed": "Check the sample structure and the profiler's diagnostic output.",
    "no_attributable_site_prediction": "Inspect the compound's site mapping and any rejected site rows.",
    "no_candidates": "Check that the selected input file contains the intended compounds.",
    "no_completed_compounds": "Read the individual compound errors before retrying.",
    "no_completed_parents": "Inspect the individual parent errors before retrying the metabolite screen.",
    "no_usable_candidates": "Correct the input errors listed against the individual rows.",
    "protein_sol_ambiguous": "Keep one traceable prediction for the sample in the report.",
    "protein_sol_fasta_invalid": "Provide the FASTA used to run Protein-Sol, with unique headers.",
    "protein_sol_input_unverified": "Check the original predictor FASTA against the sample identifier and sequence.",
    "protein_sol_report_invalid": "Provide the native seq_prediction.txt with its prediction header.",
    "protein_sol_report_unreadable": "Check the encoding, size and read access of seq_prediction.txt.",
    "protein_sol_sample_missing": "Check that the predictor input and output both contain this sample.",
    "protein_sol_samples_missing": "Select a finished run with identifiable sample sequences.",
    "provider_timeout": "Inspect the predictor log for the affected input before retrying.",
    "provider_worker_failed": "Check the predictor runtime and its diagnostic output.",
    "qupkake_response_identity_mismatch": "Check the compound identifier against the worker input and repeat the run.",
    "qupkake_runtime_unavailable": "Check the configured QupKake environment and its dependencies.",
    "qupkake_timeout": "Inspect the QupKake log for this compound before retrying.",
    "qupkake_worker_failed": "Inspect the QupKake worker diagnostics for this compound.",
    "qupkake_worker_invalid_report": "Check that the QupKake worker and report reader use compatible versions.",
    "rdkit_unavailable": "Check the RDKit installation in the environment that runs this screen.",
    "sdf_input_unreadable": "Check the SDF location, read access and record format.",
    "site_head_incomplete": "Inspect the acid and base site predictor statuses for this compound.",
    "structure_reader_unavailable": "Check the structural analysis dependencies in the screening environment.",
    "sygma_dependency_unavailable": "Check the worker's chemistry dependencies and the pinned SyGMa rule files.",
    "sygma_invalid_worker_report": "Check the SyGMa worker version and inspect the failed parent report.",
    "sygma_parent_timeout": "Inspect the parent structure and its requested phase counts before retrying.",
    "sygma_worker_failed": "Inspect the SyGMa worker diagnostics for the affected parent.",
    "tnp_provider_unavailable": "Check the configured profiler runtime and its dependencies.",
    "tnp_runtime_io_error": "Check read and write access to the profiler's working directory.",
    "candidate_requires_named_nomination": (
        "Add the molecule to ligand_candidates.tsv with a unique candidate_id, or request run-level screening."
    ),
    "compound_or_reference_unreadable": "Validate the candidate structure and repair or reinstall the reference data.",
    "compound_prediction_unavailable": "Check the candidate structure and installed model assets, then retry.",
    "input_unavailable": "Supply the input listed for this screen and candidate.",
    "input_validation_failed": "Correct the reported validation detail and resubmit the prepared input.",
    "invalid_nominated_smiles": "Replace it with a valid connected SMILES for the intended compound.",
    "invalid_or_duplicate_nomination": "Give every row a unique candidate_id and all required structure fields.",
    "ligand_geometry_unavailable": "Supply a readable 3D ligand record and verify the PoseBusters environment.",
    "ligand_input_unreadable": "Check that the ligand file is regular UTF-8 with the documented header and delimiter.",
    "no_attributable_prediction": "Check model coverage and the candidate structure, or add a candidate measurement.",
    "no_matching_reference_measurements": "Supply candidate-specific measurements or another evidence source.",
    "not_selected_or_inapplicable": "Select the screen only for a compatible candidate with its required input.",
    "pose_checks_incomplete": "Inspect the pose and rerun PoseBusters until every required check reports.",
    "prepared_input_or_provider_unavailable": (
        "Verify the result manifest, referenced files, and provider installation."
    ),
    "provider_or_input_unavailable": "Verify the provider installation and supply the documented input.",
    "required_structure_or_measurement_unavailable": (
        "Supply the required readable structure and verify the screen's optional dependency."
    ),
    "requires_two_readable_designed_chains": "Supply two or more readable designed-chain sequences.",
    "solubility_candidate_missing": "Add a row using the candidate's exact candidate_id.",
    "solubility_run_only": "Add a candidate_id column and identify every candidate-level row.",
    "trained_model_unavailable": "Install the supported model bundle and confirm its configured data path.",
    "predictor_not_configured": "Add mhc_i.tsv or mhc_ii.tsv to the output folder.",
    "no_manifest": "Run the refold export first, or point --refold-dir at where it wrote.",
    "manifest_unreadable": "Check the file is readable JSON, or export the requests again.",
    "manifest_not_a_manifest": "Export the requests again so the manifest is rewritten.",
    "predictor_unreadable": "Check the encoding and the delimiter.",
    "peptide_column_absent": "Add a peptide column.",
    "allele_column_absent": "Add an allele column.",
    "allele_panel_incomplete": "Score the alleles named below.",
    "no_background_for_allele": (
        "Re-fit the class II model so every allele carries a background, or set RFD4_CLASS_II_MODEL to one that does."
    ),
    "no_rows_query_may_not_have_been_read": (
        "Check the design file parses: a chain-only CIF without occupancy and B-factor columns is dropped silently."
    ),
    "rank_absent": "The median is a percentile, so an affinity cannot stand in for it. Add a rank column.",
    "rank_scale_unknown": "Re-run with the IEDB consensus method, or add a method column.",
    "score_absent": "Check the rank or affinity column.",
    "table_not_from_this_design": "The table is another run's scan. Re-score this chain.",
    "proteome_not_configured": "Pass --proteome, or set HUMAN_PROTEOME.",
    "proteome_unreadable": "Check the file is a protein FASTA of reasonable size.",
    "proteome_empty": "Check the file is a protein FASTA of reasonable size.",
    "proteome_too_large": "Check the file is a protein FASTA of reasonable size.",
    "proteome_too_small": (
        "Use a whole protein proteome. A UniProtKB export without the Sequence column reads as one record."
    ),
    "proteome_not_protein": "This is cds.all.fa where pep.all.fa was meant.",
    "reference_not_configured": "Score the three reference proteins.",
    "reference_unreadable": "Check the encoding and the delimiter.",
    "reference_length_unknown": "Re-export the complete scan, or add a real length.",
    "reference_method_mismatch": "Score both with the same tool.",
    "reference_method_unknown": "Add a method column to both, or to neither.",
    "reference_allele_mismatch": "Score both over the same allele set.",
    "reference_allele_unknown": "Add an allele column to both, over the same alleles.",
    "reference_width_mismatch": "Score both over the same widths.",
    "reference_length_inconsistent": "Correct the stated length.",
    "reference_not_tolerated_protein": "Score albumin, IgG1 or ubiquitin.",
    "reference_rows_exceed_protein": "Keep each protein's own accession and length.",
    "reference_density_implausible": "Re-export the scan.",
    "reference_ic50_not_nm": "Name the unit in the reference's affinity column heading, in nM.",
    "reference_too_short_for_width": "Score the reference at a width its proteins are long enough for.",
    "cell_unparsed": "Most often a comma decimal from a German or French Excel export. Re-save with a dot.",
    "reference_cell_unparsed": "Most often a comma decimal from a German or French Excel export. Re-save with a dot.",
    "scan_incomplete": "Export the complete scan: every window, at every width scored.",
    "unscored_windows": "Score the windows the predictor declined, or accept that absence cannot be claimed.",
    "ic50_not_nm": "Name the unit in the affinity column heading, in nM, or drop the column.",
    "width_without_cutoff": "Score 8 to 11 residues for class I, or 13 to 25 for class II.",
    "calis_mask_unpublished_for_allele": "Report this allele on its own. No published score covers its anchors.",
    "no_nine_mer_ligand": "Include 9-mers in the scan.",
    "presented_not_in_design": "Re-score this chain.",
    "cluster_singleton_not_evidence": (
        "Name --paralog-identity-max to measure the closest paralog's identity, or curate "
        "the call into axis_evidence.json."
    ),
    "gene_not_in_compara": "Curate the call into axis_evidence.json.",
    "compara_gene_ambiguous": "Check the human gene symbol and its Ensembl ID before retrying.",
    "gene_symbol_not_found": "Retry, or curate the call into axis_evidence.json.",
    "cluster_not_found": "Retry, or curate the call into axis_evidence.json.",
    "members_not_listed": "Retry, or curate the call into axis_evidence.json.",
    "members_truncated": "Retry, or curate the call into axis_evidence.json.",
    "target_not_accession": "This check needs an accession, not a gene symbol.",
    "target_accession_ambiguous": "Name the target explicitly.",
    "target_not_named": "Supply generation.json, or a job file that names the target.",
    "partners_not_listed": "Retry.",
    "degree_censored": "Retry.",
    "network_not_permitted": "Pass --lookup-targets.",
    "lookup_unavailable": "Retry.",
    "fold_not_configured": "Add plasma_fold.tsv to the output folder.",
    "fold_not_reported": "Add a fold or log2_fold_change column with a number in it.",
    "fold_unreadable": "Check the encoding and the delimiter.",
    "fold_target_not_in_table": "Add a row for this target, or remove the label column.",
    "fold_too_large": "Keep the table under 1 MiB and 256 data rows.",
    "source_not_named": "Add a source column. A fold change without a provenance is a rumour.",
    "sequence_absent": "Check the run produced designs.",
    "structure_unparsed": "Check the file for a trailing comment or an unclosed quote on a loop row.",
    "designs_absent": "Check the run produced designs.",
    "evaluation_structure_table_only": "Use the evaluator table for each input's recorded measurements.",
    "designs_compressed": "Check the archive and its decoder, or export a readable text CIF alongside it.",
    "toxicology_not_configured": "Add toxicology.tsv to the output folder.",
    "toxicology_unreadable": "Check the encoding and the delimiter.",
    "toxicology_not_reported": "Add an nM column for this panel protein.",
    "chain_not_named": "Check the metrics file names a chain_of_interest.",
    "coordinates_absent": "Expected for an inverse-folding run, which writes sequences.",
    "coordinates_unusable": "Check the run wrote finite coordinates for this design.",
    "binder_chain_absent": "Check the chain_of_interest matches a chain in the design.",
    "interface_failed": "Check the design and the target are both in the generated file.",
    "structure_unreadable": "Check the run wrote a readable CIF for this design.",
    "metrics_failed": "Check the designed chain is a standard protein sequence.",
    "not_a_polypeptide": "Expected for a nucleic or small-molecule design. Read its own triage report instead.",
    "chain_shorter_than_dipeptide": "Expected for a one-residue design. The GRAVY beside it still applies.",
    "solubility_not_configured": "Add solubility.tsv to the output folder.",
    "solubility_unreadable": "Check the encoding and the delimiter.",
    "solubility_not_reported": "Give each row a score, the method that produced it, and a study.",
    "solubility_residue_profile": "Supply a separate whole-structure summary with its method and source.",
    "solubility_truncated": "Keep one row per method. The limit is 32 rows.",
    "solubility_too_large": "Keep the file within 1 MiB.",
    "reading_not_decisive": "Record the measured concentration, or a bound that falls clear of the cut.",
    "reading_not_nm": "Write the reading in nM.",
    "coevolution_not_configured": "Add paralog_coevolution.tsv to the output folder.",
    "coevolution_unreadable": "Check the encoding and the delimiter.",
    "coevolution_not_reported": "Name same shape, co-evolution, and other-species toxicity.",
    "coevolution_unparsed": "Use yes or no, high or low, and toxic or non-toxic.",
    "coevolution_not_classified": "Write high or low in the co-evolution column.",
    "toxicity_not_classified": "Write toxic or non-toxic.",
    "same_shape_absent": "The four transfer notes apply when the same shape is present.",
    "coevolution_disagreement": "Keep one class in the table.",
    "coevolution_truncated": f"Keep one row per species. The limit is {COEVOLUTION_ROW_LIMIT} data rows.",
    "coevolution_too_large": f"Keep the file within {COEVOLUTION_FILE_LIMIT // (1024 * 1024)} MiB.",
    "metrics_not_configured": "Evaluate the run to write inference_metrics/per_example_metrics.csv.",
    "metrics_aggregation_required": "Aggregate the metrics directory and screen again.",
    "metrics_publication_pending": "Allow the writer to finish or rerun aggregation in place to recover it.",
    "metrics_provenance_mismatch": (
        "Restore the verified table and receipt or aggregate the original jobs in a fresh directory."
    ),
    "metrics_provenance_unreadable": "Check the receipt and source files. Use verified copies to rebuild the report.",
    "not_evaluated": "Run the refolding oracle to evaluate them.",
    "metrics_incomplete": "Check the per-design metrics and the oracle results for the affected designs.",
    "ligand_identity_mismatch": "Supply measurements for the ligand named in this run.",
    "ligand_identity_unverified": "Check the run's ligand SMILES and the InChIKey on each measurement.",
    "panel_opinions_incomplete": "Inspect each method's readings and blocker.",
    "criteria_not_found": "Expected at configs/metrics/pass_criteria/all_pass_criteria.yaml.",
    "metrics_not_reported": "Check the run wrote a row per design.",
    "metrics_unreadable": "Check the encoding and the delimiter.",
    "metrics_too_large": f"Keep the file within {_METRICS_FILE_LIMIT // (1024 * 1024)} MiB.",
    "metrics_columns_repeated": "Keep one copy of each column and screen again.",
    "metrics_row_too_long": "Export the table again without the stray separator.",
    "metrics_row_too_short": "Export the table again with every row the width of its header.",
    "metrics_row_absent": "Check the table names this design in example_id.",
    "metrics_row_ambiguous": "Screen one job's table at a time, or drop the row that is out of date.",
    "metrics_row_shared": "Export a separate row with the structure path for each design.",
    "chain_disagreement": "Screen one target at a time, or name the chain in every row.",
    "chain_shorter_than_window": "A span cannot be claimed or ruled out below 19 residues.",
    "hydropathy_unknown": "Check the designed chain is a standard protein sequence.",
    "transcriptome_not_configured": "Add transcriptome.fa to the output folder, or set HUMAN_TRANSCRIPTOME.",
    "transcriptome_unreadable": "Check the file is a nucleotide FASTA of reasonable size.",
    "transcriptome_empty": "Check the file is a nucleotide FASTA of reasonable size.",
    "transcriptome_too_large": f"Keep the file within {TRANSCRIPTOME_FILE_LIMIT // (1024 * 1024)} MiB.",
    "transcriptome_too_small": f"Use a reference of at least {TRANSCRIPTOME_MIN_BASES} bases.",
    "transcriptome_not_nucleic": "This is a protein FASTA; supply the transcript sequences.",
    "sequence_not_nucleic": "Check the run wrote a nucleic chain for this design.",
    "chain_shorter_than_seed": f"A seed match cannot be claimed below {SEED_WIDTH} bases.",
    "design_windows_unscannable": "Resolve the degenerate positions, or accept that this design cannot be searched.",
    "cpg_free_not_evidence": "Curate the call into axis_evidence.json.",
    # The screening-extras checks, in the same order as _BLOCKERS above.
    "empty_command": "No input causes this. Report it as a defect in the screen.",
    "interface_quality_failed": "Check the design and the target are both in the generated file.",
    "module_unavailable": (
        "Reinstall this project's environment. The module ships in-tree, so what is missing is a dependency of it."
    ),
    "synthesis_failed": "Check the designed chain is a plain DNA or RNA sequence.",
    "no_commec_verdict": "Re-run the screen so every record gets a row, or screen this design on its own.",
    "no_numbered_chains": "Give --heavy, --light, or both, and check ANARCII accepted them.",
    "oracle_unreadable": "Check the encoding and the delimiter.",
    "oracle_too_large": f"Keep the file within {ORACLE_FILE_LIMIT // (1024 * 1024)} MiB.",
    "oracle_columns_absent": "Supply the oracle's own CSV, with its property columns named in the header.",
    "oracle_truncated": f"Keep one row per design. The limit is {ORACLE_ROW_LIMIT} rows.",
    "oracle_not_reported": "Check the property columns carry numbers.",
    "no_scorable_peptides": "Supply a variable domain of at least nine standard residues.",
    "no_paired_chains_supplied": "Pass --likeness with both --heavy and --light.",
}
#: Where one axis needs a narrower answer than the blocker alone can give --
#: which table, or which of the three --plasma cuts.
_AXIS_ACTIONS = {
    ("innate_immune", "cpg_not_consensus"): "Curate the call into axis_evidence.json.",
    ("immunogenicity", "predictor_not_configured"): "Add immunogenicity.tsv to the output folder.",
    ("immunogenicity", "no_pass_cut"): "Add mhc_i.tsv to the output folder, so the presented 9-mers are named.",
    ("mhc_i", "predictor_not_configured"): "Add mhc_i.tsv to the output folder.",
    ("mhc_ii", "predictor_not_configured"): "Add mhc_ii.tsv to the output folder.",
    ("ada", "predictor_not_configured"): "Add mhc_ii.tsv to the output folder.",
    ("plasma_abundance", "threshold_not_set"): "Pass --plasma-abundance-max.",
    ("plasma_hub", "threshold_not_set"): "Pass --plasma-hub-max.",
    ("plasma_fold", "threshold_not_set"): "Pass --plasma-fold-max.",
}
#: Where a blocker's shared sentence would be wrong on one axis, so that axis
#: states its own. Empty, and kept because the shape is worth having: the one
#: entry it held was a stopgap for ``innate_immune`` reporting ``no_pass_cut``
#: for a design holding non-consensus CpG, where a cut DOES apply and the page
#: therefore denied what its own High line asserts. ``oligo`` now names that
#: case ``cpg_not_consensus``, which is the fact being reported, so the sentence
#: belongs in ``_BLOCKERS`` with every other one and no override is needed.
_AXIS_BLOCKERS: dict[tuple[str, str], str] = {}
_SAMPLE_CAP = 8
#: Fill, edge and ink per state. One table, so a tab, a status grid cell and a
#: panel heading cannot disagree about which colour a state is.
_FILL = {"clear": "#d7eadf", "hit": "#f8dcd7", "untested": "#e2e9ef"}
_EDGE = {"clear": "#1f7a4d", "hit": "#c0392b", "untested": "#8aa0b2"}
_INK = {"clear": "#0b5c40", "hit": "#8f2318", "untested": "#3d4a57"}
#: Background of the selected tab. The darkest tone of each state, because the
#: label text turns white on it and has to stay readable.
_TAB_ON = {"clear": "#0b6e4f", "hit": "#9c2a1b", "untested": "#3d4a57"}
#: Dot fill. A verdict's dot is a solid disc of its own edge colour. The
#: undecided dot is paler than its border, so an open question reads as
#: quieter than an answer rather than as a third verdict.
_DOT = {"clear": _EDGE["clear"], "hit": _EDGE["hit"], "untested": "#cfd8e0"}
_CUT_INK = "#8a1f11"
_BAR_INK = "#3d6f8f"
_TRACK = "#e2e9ef"
_RULE = "#b7c3ce"


def screen_line_html(line: str) -> str:
    """Render a terminal record with browser disclosure rules."""
    return f"<p>{_esc(_redact(line))}</p>"


def render_closing(lines: Sequence[str], screens: Sequence[Mapping[str, object]]) -> str:
    """The Panel closed section. Screens become tabs. Other sentences stay visible."""
    parts = ['<section class="screen-board-page"><h2>Panel closed</h2>']
    if not screens:
        parts.append("".join(screen_line_html(line) for line in lines))
        parts.append("</section>")
        return "".join(parts)
    technical = [line for line in lines if _screen_sentence(line)]
    other = [line for line in lines if not _screen_sentence(line)]
    parts.append(_style())
    parts.append(
        '<p class="hint">Each tab is one check. '
        "Green is clear, red is a hit, and grey is not decided. "
        "The chart places the stored number on a low-to-high scale. "
        "A number on the favorable side can still be undecided.</p>"
    )
    for index, report in enumerate(screens):
        parts.append(_board(index, report))
    if other:
        parts.append("".join(screen_line_html(line) for line in other))
    if technical:
        rows = "".join(screen_line_html(line) for line in technical)
        parts.append(f"<details><summary>Technical record</summary>{rows}</details>")
    parts.append(_script())
    parts.append("</section>")
    return "".join(parts)


def refold_summary_html(summary: Mapping, candidate_id: str | None = None, *, saved: bool = False) -> str:
    from rfproteina.disease.binder_refold_summary import METHODS, format_counts

    samples = [row for row in summary["samples"] if candidate_id is None or row["example_id"] == candidate_id]
    if not samples:
        return ""
    passed = sum(sample["status"] == "pass" for sample in samples)
    failed = sum(sample["status"] == "fail" for sample in samples)
    unresolved = len(samples) - passed - failed
    rows = []
    for sample in samples:
        votes = []
        reasons = _dict(sample.get("reasons"))
        for key in METHODS:
            vote = sample["votes"][key]
            reason = reasons.get(key)
            note = ""
            if (vote == "untested" and isinstance(reason, str) and reason in _BLOCKERS
                    and reason != sample.get("blocker")):
                note = f'<span class="hint">{_esc(" ".join(_blocker_lines(reason)))}</span>'
            votes.append(f"<td>{_esc(vote.capitalize())}{note}</td>")
        status = sample["status"].capitalize()
        if sample.get("blocker") == "conflicting_design_identity":
            status += " · " + _BLOCKERS["conflicting_design_identity"]
        rows.append(
            f'<tr><th scope="row">{_esc(_redact(sample["example_id"]))}</th>'
            f'<td>{_esc(status)}</td>{"".join(votes)}</tr>'
        )
    title = "Saved two-of-three binder refold results" if saved else "Two-of-three binder refold results"
    return (
        f'<section class="results-tools"><h2>{title}</h2>'
        f'<p>{format_counts(passed, failed, unresolved)}</p>'
        '<table><thead><tr><th scope="col">Design</th><th scope="col">Two of three</th>'
        '<th scope="col">ESMFold2</th><th scope="col">Boltz-2 with MSA</th><th scope="col">OpenDDE</th>'
        '</tr></thead><tbody>' + "".join(rows) + '</tbody></table></section>'
    )


def _saved_method_statuses(screen: Mapping[str, object]) -> dict[str, str]:
    """Identify saved readings that may have no candidate verdict table."""
    from rfproteina.disease.screen_decisions import cli_measurement
    from rfproteina.disease.screen_selection import METHOD_IDS

    selection = _dict(screen.get("method_selection"))
    attempted = selection.get("attempted")
    if not isinstance(attempted, list):
        return {}
    skipped = _dict(selection.get("skipped"))
    statuses = {}
    for key in METHOD_IDS:
        if key not in attempted or key in skipped:
            continue
        status = cli_measurement(screen, key).get("status")
        if status in ("reported", "partial", "recorded"):
            statuses[key] = status
    return statuses


def _board(index: int, report: Mapping[str, object]) -> str:
    from rfproteina.disease.binder_refold_summary import from_screen

    screen = report.get("screen")
    if not isinstance(screen, dict):
        return "<p>This screen could not be drawn.</p>"
    entry = report.get("entry_id")
    chain = report.get("chain")
    title = _design_title(entry if isinstance(entry, str) else "", chain if isinstance(chain, str) else "")
    name = f"board-{index}"
    prefix = f"b{index}"
    shown = _shown_axes(screen)
    declared = _declared_axes(screen)
    tabs: list[str] = []
    panels: list[str] = []
    states: list[tuple[str, str, bool]] = []
    for axis, bucket, label in shown:
        record = _axis_record(screen, axis, bucket)
        state = _state(record)
        states.append((label, state, _is_declared(record)))
        checked = " checked" if not tabs else ""
        field = f"{name}-{axis}"
        tabs.append(
            f'<input type="radio" name="{name}" id="{field}"{checked}>'
            f'<label for="{field}" class="tab-{state}">'
            f'<span class="dot dot-{state}"></span>{_esc(label)}</label>'
        )
        panels.append(_panel(axis, label, record, prefix))
    states.extend(_untabbed_states(screen, shown, declared))
    refolds = from_screen(screen)
    return (
        f'<article class="axis-board"><h3>{_esc(title)}</h3>'
        f'{refold_summary_html(refolds, saved=True) if refolds is not None else ""}'
        f"{_summary(screen, prefix)}"
        f"{_status_grid(states)}"
        f"{''.join(tabs)}"
        f'<div class="axis-panels" data-saved-methods="{_esc(json.dumps(_saved_method_statuses(screen)))}">'
        f'{"".join(panels)}</div></article>'
    )


def _untabbed_states(
    screen: Mapping[str, object],
    shown: Sequence[tuple[str, str, str]],
    declared: Mapping[str, Mapping[str, object]],
) -> list[tuple[str, str, bool]]:
    """Checks the screen recorded that this page has no tab for.

    Named from the record's own key, because the alternative is to drop a
    check for want of a catalog entry -- and the one it drops is as likely to
    be the hit the heading is announcing as any other.
    """
    states = screen.get("states")
    if not isinstance(states, dict):
        return []
    tabbed = {axis for axis, _bucket, _label in shown}
    found: list[tuple[str, str, bool]] = []
    for axis, state in states.items():
        if not isinstance(axis, str) or not axis or axis in tabbed:
            continue
        text = axis.replace("_", " ")
        word = state if isinstance(state, str) and state in _STATES else "untested"
        found.append((text[:1].upper() + text[1:], word, axis in declared))
    return found


def _shown_axes(screen: Mapping[str, object]) -> tuple[tuple[str, str, str], ...]:
    """The checks this screen recorded, in catalog order.

    Protein states name the sequence and plasma checks. Ligand states name the
    safety panel and the plasma checks, so those tabs are the panel readings.
    A screen with no ``states`` keeps the protein set.
    """
    states = screen.get("states")
    if not isinstance(states, dict) or not states:
        return _AXES
    shown = tuple(item for item in (*_TOX_AXES, *_CATALOG) if item[0] in states)
    return shown or _AXES


def _status_grid(states: Sequence[tuple[str, str, bool]]) -> str:
    """Every check and its state, before any tab is opened.

    Each tab answers one question. This answers the question a reader opens the
    page with -- which of them came back with anything -- without opening every
    one.

    It lists every check the screen recorded, including one this page has no
    tab for. A peptide run can hit an axis the tab catalog does not carry, and
    the grid then showed nine chips reading Clear or Not decided under a
    heading saying a check had found a problem, with nothing naming it.

    A declared state keeps its colour, because a person's clear is still a
    clear, and says so in the word, because it is not a measured one.
    """
    if not states:
        return ""
    cells = "".join(
        f'<li class="chip chip-{state}"><span>{_esc(label)}</span>'
        f"<strong>{_esc(_state_word(state, declared))}</strong></li>"
        for label, state, declared in states
    )
    return f'<ul class="status-grid">{cells}</ul>'


def _summary(screen: Mapping[str, object], prefix: str) -> str:
    sequence = _dict(screen.get("sequence_developability"))
    interface = _dict(screen.get("designed_interface"))
    samples = _sample_rows(screen)
    gravy = _as_float(sequence.get("gravy"))
    instability = _as_float(sequence.get("instability_index"))
    gravy_only = sequence.get("sequence_pass_basis") == "gravy_only"
    contact = _as_float(interface.get("contact_ms"))
    clash = _as_float(interface.get("clash_fraction"))
    parts = [f"<p><strong>{_esc(_call_text(screen.get('call')))}</strong></p>"]
    # Beside the call, not inside a tab. "Every check in this bar is clear"
    # read as a measured clear when one axis in it was a person's declaration
    # over a measurement that said hit, and the only place saying so was a
    # paragraph below the chart of the tab that had to be opened to see it.
    told = _declared_sentence(screen)
    if told:
        parts.append(f"<p><strong>{_esc(told)}</strong></p>")
    gauges = [
        block
        for block in (
            _gauge_block(
                "GRAVY",
                gravy,
                low=(
                    "At or below 0.1 passes this check." if gravy_only else
                    "At or below 0.1 passes this half. Lower is the favorable side."
                ),
                high="Above 0.1 fails this check." if gravy_only else "Above 0.1 fails this half.",
                vmin=-1.0,
                vmax=1.0,
                threshold=_GRAVY_MAX,
                better="low",
                slug=f"{prefix}-gravy",
            ),
            _gauge_block(
                "Instability",
                instability,
                # ExPASy ProtParam: "A protein whose instability index is
                # smaller than 40 is predicted as stable." Exactly 40 is not.
                low=f"Below {_num(_INSTABILITY_MAX)} passes this half. Lower is more stable.",
                high=f"At or above {_num(_INSTABILITY_MAX)} fails this half.",
                vmin=0.0,
                vmax=max(80.0, instability or 0.0),
                threshold=_INSTABILITY_MAX,
                better="low",
                slug=f"{prefix}-instability",
            ),
        )
        if block
    ]
    if gauges:
        parts.append("<h4>Design checks</h4>")
        parts.append('<div class="metric-row">')
        parts.extend(gauges)
        parts.append("</div>")
    sentence = _sequence_sentence(sequence.get("sequence_pass"), gravy, instability, gravy_only=gravy_only)
    # "Sequence check was not recorded" on its own left the reader to guess
    # among four causes. The record now names the one that applied.
    blocker = sequence.get("sequence_blocker")
    if gravy_only and blocker == "metrics_failed":
        reason = "GRAVY did not return a finite number for this chain."
    elif gravy_only and blocker == "not_a_polypeptide":
        reason = "GRAVY is defined over amino acids. This design is not a polypeptide."
    else:
        reason = " ".join(_blocker_lines(blocker))
    if reason and sequence.get("sequence_pass") not in {True, False}:
        sentence = f"{sentence} {reason}"
    if sentence:
        parts.append(f"<p>{_esc(sentence)}</p>")
    parts.extend(_chemical_lines(_dict(screen.get("chemical_liability"))))
    parts.extend(_modality_lines(_dict(screen.get("modality_screen"))))
    if len(samples) > 1:
        charts = _sample_charts(samples)
        if charts:
            if gauges:
                parts.append("<p>The gauges are the first design. The charts are every design's own numbers.</p>")
            parts.append(charts)
    checks = [
        # First, because it is about which run this page is describing rather
        # than about any one check on it.
        *_job_mismatch_lines(screen.get("job_mismatch")),
        *_blocker_lines(_snapshot_text(screen.get("requested_designs_blocker"))),
        _flag_sentence("Checks before a refolding oracle", screen.get("pre_oracle_pass")),
        _ppi_sentence(screen),
        # Why the two flags above have nothing in them, when the table is why.
        *_blocker_lines(screen.get("metrics_blocker")),
        *_refold_lines(_dict(screen.get("refold"))),
        *_blocker_lines(screen.get("chain_blocker")),
        _contact_sentence(contact),
        _clash_sentence(clash),
        # Why the two above are empty, when they are.
        *_blocker_lines(interface.get("interface_blocker")),
        *_row_blocker_lines(screen.get("samples")),
    ]
    checks.extend(_solubility_lines(_dict(screen.get("solubility"))))
    for key, read_prediction in COMPOUND_PREDICTION_READERS.items():
        checks.extend(read_prediction(_dict(screen.get(key))))
    prepared = _dict(_dict(screen.get("method_selection")).get("prepared_measurements"))
    parts.append(catalogue_snapshot_html(screen))
    if "epa_httk" in prepared:
        checks.extend(_httk_lines(prepared["epa_httk"]))
    if "dimorphite_dl" in prepared:
        checks.extend(_dimorphite_lines(prepared["dimorphite_dl"]))
    if "p2rank" in prepared:
        checks.extend(_p2rank_lines(prepared["p2rank"]))
    if "propka" in prepared:
        checks.extend(_propka_lines(prepared["propka"]))
    if "crest" in prepared:
        checks.extend(_crest_lines(prepared["crest"]))
    if "openantigens" in prepared:
        checks.extend(_openantigens_lines(prepared["openantigens"]))
    if "canagliflozin_pbpk" in prepared:
        checks.extend(_canagliflozin_lines(prepared["canagliflozin_pbpk"]))
    if "toxscan" in prepared:
        checks.extend(_toxscan_lines(prepared["toxscan"]))
    if "toxscan_fingerprint_ames" in prepared:
        checks.extend(toxscan_ames_lines(prepared["toxscan_fingerprint_ames"]))
    if "metfrag" in prepared:
        checks.extend(_metfrag_lines(prepared["metfrag"]))
    if "fastsolv" in prepared:
        checks.extend(_fastsolv_lines(prepared["fastsolv"]))
    if "jazzy" in prepared:
        checks.extend(_jazzy_lines(prepared["jazzy"]))
    if "espsim" in prepared:
        checks.extend(_espsim_lines(prepared["espsim"]))
    if "badapple2" in prepared:
        checks.extend(_badapple2_lines(prepared["badapple2"]))
    checks.extend(_delphi_lines(_dict(screen.get("delphi_psr"))))
    checks.extend(_peptide_rbc_lines(_dict(screen.get("peptide_rbc_evidence"))))
    checks.extend(_molprobity_lines(_dict(screen.get("molprobity_geometry"))))
    checks.extend(_pdbcheck_lines(_dict(screen.get("pdbcheck"))))
    checks.extend(_bond_angle_lines(_dict(screen.get("bond_angle"))))
    checks.extend(_diversity_lines(_dict(screen.get("design_diversity"))))
    listed = "".join(f"<li>{_esc(row)}</li>" for row in checks if row)
    if listed:
        parts.append(f'<ul class="plain-metrics">{listed}</ul>')
    return "".join(parts)


def _job_mismatch_lines(record: object) -> list[str]:
    """What the job file recorded, when the screen was run against something else.

    The screen kept this and no reader ever saw it, so a run screened under the
    wrong kind or against the wrong target showed a verdict with nothing saying
    the two records describe different runs.
    """
    if not isinstance(record, Mapping) or not record:
        return []
    named = ", ".join(
        f"{one_token(key)} {one_token(value)}" for key, value in sorted(record.items()) if isinstance(key, str)
    )
    if not named:
        return []
    return [f"The job file for this run records {named}. This screen was run against other values."]


def _solubility_lines(record: Mapping[str, object]) -> list[str]:
    """Supplied solubility scores, or why there are none.

    Each displayed score retains its tool, reported unit and study.
    """
    if not record:
        return []
    found: list[str] = []
    scores = record.get("scores")
    if isinstance(scores, list):
        for item in scores:
            if not isinstance(item, Mapping):
                continue
            method = item.get("method")
            score = item.get("score")
            source = item.get("source")
            if (not isinstance(method, str) or not method.strip() or not isinstance(score, int | float)
                    or isinstance(score, bool) or not math.isfinite(score)):
                continue
            value = _num(float(score))
            unit = item.get("unit")
            if isinstance(unit, str) and unit.strip():
                value += f" {unit}"
            line = f"Solubility {value} by {method}"
            if isinstance(source, str) and source:
                line = f"{line}, from {source}"
            found.append(f"{line}. No cut applies to it.")
    dropped = record.get("incomplete_rows")
    if isinstance(dropped, int) and not isinstance(dropped, bool) and dropped:
        found.append(f"{dropped} solubility row(s) named no method or no study and were not read.")
    found.extend(_blocker_lines(record.get("solubility_blocker")))
    return found


def _ames_lines(record: Mapping[str, object]) -> list[str]:
    """Show coverage, not a mutagenicity verdict or a cut on the predictor."""
    return _admet_lines(
        _ames_view(record) if record else {}, label="ADMET-AI Ames",
        score_key="predicted_ames_probability", score_label="Predicted Ames-positive probability",
        advisory="Higher scores mean the model leans more strongly toward a positive bacterial test. The study "
                 "did not show that eight in ten compounds scoring 0.8 tested positive. The score does not "
                 "establish an experimental result or a pass.",
    )


def _dili_lines(record: Mapping[str, object]) -> list[str]:
    """Show evidence for follow-up, not a prediction of patient risk."""
    return _admet_lines(
        _dili_view(record) if record else {}, label="ADMET-AI drug-induced liver injury",
        score_key="predicted_dili_probability", score_label="Predicted DILI-positive model probability",
        advisory="This score describes how strongly the model expects the drug to carry the study's liver-injury "
                 "label. It does not establish patient risk, severity, or safety. No pass cutoff applies.",
    )


def _delphi_lines(raw: Mapping[str, object]) -> list[str]:
    """Summarize advisory PSR model scores without echoing antibody sequences or introducing a threshold."""
    if not raw:
        return []
    record = _delphi_view(raw)
    pairs = record.get("pairs", [])
    top_blocker = record.get("blocker")
    reasons = dict.fromkeys(row["blocker"] for row in pairs if row.get("blocker") and row["blocker"] != top_blocker)
    explanations = [line for reason in reasons for line in _blocker_lines(reason)]
    label = "DELPHI PSR polyreactivity"
    if record["status"] == "untested":
        return [f"{label} prediction untested.", *_blocker_lines(top_blocker), *explanations]
    found = [f"{label} model scores for {record['predicted']} of {record['attempted']} nominated VH/VL pairs."]
    if record["status"] == "partial":
        found.extend(["Some nominations could not be scored.", *explanations])
    if len(pairs) == 1:
        score = pairs[0].get("predicted_psr_pass_probability")
        if type(score) in (int, float):
            found.append(f"Predicted PSR-filter pass probability {score:.6g}.")
    found.append("Higher model scores indicate lower predicted polyreactivity. No experimental result or pass cutoff "
                 "for the overall run is implied.")
    return found


def _peptide_rbc_lines(raw: Mapping[str, object]) -> list[str]:
    """Display supplied assay observations in their original order, never as a rank or verdict."""
    if not raw:
        return []
    record = _peptide_rbc_view(raw)
    rows = record.get("observations", [])
    top_blocker = record.get("blocker")
    reasons = dict.fromkeys(row["blocker"] for row in rows if row.get("blocker") and row["blocker"] != top_blocker)
    explanations = [line for reason in reasons for line in _blocker_lines(reason)]
    if record["status"] == "untested":
        return ["Peptide red-cell compatibility evidence untested.", *_blocker_lines(top_blocker), *explanations]

    reported, human = record["reported"], record["human_reported"]
    found = [
        f"Peptide red-cell compatibility evidence for {reported} of {record['attempted']} supplied observations. "
        f"Human observations {human}. Non-human observations {reported - human}.",
    ]
    matrix_labels = {"washed_rbc": "washed red cells", "whole_blood": "whole blood"}
    measurements = [row for row in rows if row["status"] == "reported"]
    for row in measurements[:8]:
        value, concentration, duration = (
            str(row[field]).removesuffix(".0") for field in ("hemolysis_percent", "concentration", "exposure_minutes")
        )
        found.append(
            f"{row['candidate_id']} / {row['observation_id']} ({row['species']}, {matrix_labels[row['matrix']]}) "
            f"reported {value}% hemolysis at {concentration} {row['concentration_unit']} over {duration} minutes. "
            f"Formulation {row['formulation_id']}, source {row['source_id']}, assay context {row['context_id']}."
        )
    if len(measurements) > 8:
        found.append("Only the first eight reported observations are shown here. The record contains the rest.")
    if record["status"] == "partial":
        found.extend(["Some observations could not be reviewed.", *explanations])
    found.append("Observations stay separate by species and assay conditions. The report does not establish safety.")
    return found


def _molprobity_lines(raw: Mapping[str, object]) -> list[str]:
    """Show whole-model geometry without pooling its unlike endpoints."""
    if not raw:
        return []
    record = _molprobity_view(raw)
    rows = record.get("samples", [])
    top_blocker = record.get("blocker")
    if record["status"] == "untested":
        found = ["MolProbity whole-model geometry untested.", *_blocker_lines(top_blocker)]
    else:
        found = [
            f"MolProbity whole-model geometry for {record['reported']} of {record['attempted']} selected models. "
            f"All three checks were available for {record['complete']}.",
        ]
    names = {"ramachandran": "Ramachandran", "rotamers": "Side-chain rotamer", "clashscore": "Clashscore"}
    for row in rows:
        candidate = row["candidate_id"] or "Unattributed candidate"
        metrics = row.get("metrics", {})
        if not metrics and row.get("blocker"):
            found.extend([f"{candidate} geometry untested.", *_blocker_lines(row["blocker"])])
        for key, label in names.items():
            values = metrics.get(key)
            if not values:
                continue
            if values["status"] == "untested":
                found.extend([f"{candidate} / {label} untested.", *_blocker_lines(values["blocker"])])
                continue
            if key == "clashscore":
                found.append(
                    f"{candidate} / Clashscore {values['clashes_per_1000_atoms']:.6g} serious clashes per 1,000 atoms "
                    f"({values['serious_clashes']} clashes, {values['atoms']} eligible atoms, Reduce2 and Probe2)."
                )
            else:
                found.append(
                    f"{candidate} / {label} outliers {values['outliers']} of {values['evaluated']} evaluated residues "
                    f"({values['outlier_percent']:.6g}%)."
                )
    found.append("These geometry checks do not establish binding affinity, experimental accuracy, or a verdict.")
    return found


def _pdbcheck_lines(raw: Mapping[str, object]) -> list[str]:
    """Display native contact counts separately for each attributed coordinate model."""
    if not raw:
        return []
    view = _pdbcheck_view(raw)
    if view["status"] == "untested":
        found = ["PDBCheck interchain contacts untested.", *_blocker_lines(view.get("blocker"))]
    else:
        found = [f"PDBCheck interchain contacts for {view['reported']} of {view['attempted']} selected models."]
    for row in view.get("samples", []):
        candidate = row["candidate_id"] or "Unattributed candidate"
        if row["status"] == "untested":
            found.extend([f"{candidate} interchain contacts untested.", *_blocker_lines(row["blocker"])])
            continue
        found.append(
            f"{candidate} / {row['steric']} steric, {row['tight']} tight, {row['polar']} polar and "
            f"{row['carbon']} carbon contacts ({row['eligible_atoms']} eligible atoms across "
            f"{row['eligible_chains']} chains)."
        )
    return found


def _bond_angle_lines(raw: Mapping[str, object]) -> list[str]:
    """Display CCD degrees and CCTBX restraint Z scores on their respective scales."""
    if not raw:
        return []
    view = _bond_angle_view(raw)
    if view["status"] == "untested":
        found = ["Bond-angle geometry untested.", *_blocker_lines(view.get("blocker"))]
    else:
        found = [f"Bond-angle geometry for {view['reported']} of {view['attempted']} selected models. "
                 f"Complete reference coverage for {view['complete']}."]
    for row in view.get("samples", []):
        candidate = row["candidate_id"] or "Unattributed candidate"
        calibrated = row.get("calibrated")
        if isinstance(calibrated, Mapping):
            status = calibrated["status"]
            if status == "untested":
                found.extend([f"{candidate} / CCTBX geostd bond angles untested.",
                              *_blocker_lines(calibrated.get("blocker"))])
            else:
                found.append(
                    f"{candidate} / CCTBX geostd measured {calibrated['measured_angle_count']} of "
                    f"{calibrated['angle_count']} angles. {calibrated['outlier_count']} outliers at "
                    f"|Z| > {calibrated['threshold_sigma']:g}. RMS Z {calibrated['rms_z']:.6g}, "
                    f"maximum |Z| {calibrated['max_absolute_z']:.6g}."
                )
                if status == "partial":
                    found.append("The calibrated bond-angle criterion remains unresolved because "
                                 "reference coverage is incomplete.")
                for detail in calibrated.get("outlier_details", []):
                    location = detail["residue"] + detail["insertion_code"]
                    atoms = "-".join(detail["atoms"])
                    found.append(
                        f"{candidate} / Chain {detail['chain']} residue {location} {detail['comp_id']} {atoms}. "
                        f"Observed {detail['observed_deg']:.6g} degrees, "
                        f"reference {detail['reference_deg']:.6g} degrees, "
                        f"ESD {detail['esd_deg']:.6g} degrees, Z {detail['z']:.6g}."
                    )
                if calibrated.get("outlier_details_omitted", 0):
                    found.append(f"{calibrated['outlier_details_omitted']} additional outlier locations "
                                 "are not listed.")
        if row["status"] == "untested":
            found.extend([f"{candidate} bond-angle geometry untested.", *_blocker_lines(row["blocker"])])
        if "angle_count" not in row:
            continue
        found.append(
            f"{candidate} / {row['measured_angle_count']} of {row['angle_count']} intracomponent angles measured. "
            f"Missing references {row['missing_reference_count']}, "
            f"missing connectivity {row['missing_connectivity_count']}, "
            f"unmeasurable {row['unmeasurable_count']}, intercomponent angles {row['intercomponent_angle_count']}, "
            f"components without reference {row['components_without_reference']}."
        )
        if row["status"] != "untested":
            found.append(f"{candidate} / Mean absolute deviation {row['mean_absolute_deviation_deg']:.6g} degrees, "
                         f"RMS deviation {row['rms_deviation_deg']:.6g} degrees, "
                         f"maximum absolute deviation {row['max_absolute_deviation_deg']:.6g} degrees.")
    return found


def _microsomal_clearance_lines(record: Mapping[str, object]) -> list[str]:
    """Show the native microsomal prediction, not a clearance or half-life verdict."""
    return _admet_lines(
        _microsomal_clearance_view(record) if record else {}, label="ADMET-AI human liver microsomal clearance",
        score_key="predicted_clint_ul_min_mg", score_label="Predicted microsomal intrinsic clearance",
        unit="uL/min/mg microsomal protein",
        advisory="Higher values predict faster breakdown in the liver-enzyme test. The result does not establish "
                 "systemic clearance or half-life.",
    )


def _badapple2_lines(raw: object) -> list[str]:
    from rfproteina.disease.badapple2 import report_view

    report = report_view(raw)
    if not report["molecules"]:
        return ["Badapple 2 assay evidence untested.", *_blocker_lines(report.get("blocker"))]
    lines = [f"Badapple 2 historical scaffold assay evidence, snapshot {report['snapshot']}."]
    for molecule in report["molecules"]:
        name = molecule["candidate_id"] or "Unattributed candidate"
        rows = molecule["scaffolds"]
        scored = [row for row in rows if row["status"] == "reported"]
        lines.append(f"{name} / {len(scored)} of {len(rows)} generated scaffolds have a published pScore.")
        for row in scored[:3]:
            drug = {True: "yes", False: "no", None: "unknown"}[row["in_drug"]]
            lines.append(f"Scaffold {row['id']} / pScore {row['pscore']:.6g} ({row['pscore_band']}), "
                         f"{row['nass_tested']} assays tested, in drug set {drug}.")
        for state, label in (("not_in_corpus", "No match"), ("unscored", "Missing score"),
                             ("ambiguous", "Multiple matches")):
            count = sum(row["status"] == state for row in rows)
            if count:
                lines.append(f"{label} for {count} scaffold{'s' if count != 1 else ''}.")
        if molecule["status"] == "untested":
            lines.extend(_blocker_lines(molecule.get("blocker")))
    return lines


def _espsim_lines(raw: object) -> list[str]:
    from rfproteina.disease.espsim import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["ESP-Sim pose similarity untested.", *_blocker_lines(report.get("blocker"))]
    lines = [f"ESP-Sim shape Tanimoto is {report['shape_tanimoto']:.3g} on the submitted pose pair."]
    if "electrostatic_carbo" in report:
        lines.append(f"The signed electrostatic Carbo similarity is {report['electrostatic_carbo']:.3g}.")
    else:
        lines.extend(_blocker_lines(report.get("blocker")))
    return lines


def _jazzy_lines(raw: object) -> list[str]:
    from rfproteina.disease.jazzy import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["Jazzy hydration predictions untested.", *_blocker_lines(report.get("blocker"))]
    rows = [row for row in report["candidates"] if row["status"] == "predicted"]
    lines = [f"Jazzy estimated hydration free energy for {len(rows)} of {len(report['candidates'])} nominations."]
    for row in rows[:3]:
        lines.append(
            f"{row['candidate_id']} has a predicted hydration free energy of {row['hydration_kj_mol']:.3g} kJ/mol."
        )
    return lines


def _fastsolv_lines(raw: object) -> list[str]:
    from rfproteina.disease.fastsolv import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["fastsolv organic-solvent predictions untested.", *_blocker_lines(report.get("blocker"))]
    supported = [row for row in report["candidates"] if row["status"] == "predicted"]
    count = sum(len(row["predictions"]) for row in supported)
    lines = [f"fastsolv produced {count} organic-solvent predictions for {len(supported)} candidates."]
    if report["status"] == "partial":
        lines.append("Some nominated compounds were outside the supported fastsolv chemistry scope.")
    for row in supported:
        for prediction in row["predictions"]:
            solvent = prediction["solvent"].replace("_", " ")
            lines.append(
                f"For {row['candidate_id']} in {solvent} at {prediction['temperature_k']} K, "
                f"predicted log S is {prediction['log_s']} with four-model SD "
                f"{prediction['ensemble_sd']} in log10(mol/L)."
            )
    return lines


def _metfrag_lines(raw: object) -> list[str]:
    from rfproteina.disease.metfrag import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["MetFrag MS/MS fragment evidence untested.", *_blocker_lines(report.get("blocker"))]
    rows = report["candidates"]
    matched = [row for row in rows if row["status"] == "scored"]
    noun = "candidate" if len(rows) == 1 else "candidates"
    lines = [f"MetFrag found fragment matches for {len(matched)} of {len(rows)} nominated {noun}."]
    comparison = report["comparison"]
    structures = comparison["distinct_structures"]
    tested = comparison["tested_nominations"]
    if structures == 1:
        lines.append("Only one distinct molecular structure was tested.")
    elif structures < tested:
        lines.append(f"The {tested} tested nominations represent {structures} distinct molecular structures.")
    if matched:
        tied = comparison["top_scoring_structures"]
        if tied == 1:
            row = max(matched, key=lambda item: item["fragmenter_score"])
            lines.append(f"The top raw score explained {row['explained_peaks']} of {row['used_peaks']} product peaks.")
        else:
            lines.append(f"{tied} distinct structures share the top raw FragmenterScore.")
    untested = sum(row["status"] == "untested" for row in rows)
    if untested == 1:
        lines.append("One candidate was outside the supported precursor or chemistry scope.")
    elif untested:
        lines.append(f"{untested} candidates were outside the supported precursor or chemistry scope.")
    return lines


def toxscan_ames_lines(raw: object) -> list[str]:
    from rfproteina.disease import toxscan_ames

    report = toxscan_ames.report_view(raw)
    if report["status"] != "complete":
        return ["Local ToxScan fingerprint Ames prediction untested.", *_blocker_lines(report.get("blocker"))]
    counts = report["validation"]
    lines = [
        f"The local fingerprint model gave nomination {report['candidate_id_sha256'][:12]} an Ames score "
        f"of {report['score']:.4f} (predicted {report['class_call']} at 0.5).",
        f"On {counts['n_test']:,} held-out structures it identified {counts['tp']} of {counts['test_positives']} "
        f"positives and {counts['tn']} of {counts['test_negatives']} negatives. "
        f"AUROC was {counts['roc_auc']:.3f} and accuracy was {counts['accuracy']:.1%}.",
        f"{counts['test_fingerprint_seen_in_train']} held-out structures shared a training fingerprint.",
        "Use this locally trained score to prioritize a bacterial reverse-mutation assay.",
    ]
    if report["graph_membership"] != "not_in_retained_splits":
        lines.append(f"This graph occurs in the model's {report['graph_membership']} partition.")
    if report["fingerprint_seen_in_training"]:
        lines.append("Training included this molecular fingerprint.")
    return lines


def toxscan_validation_lines(report: Mapping) -> list[str]:
    """Summarize endpoint benchmarks from a validated ToxScan projection for the board and picker."""
    benchmarks = report.get("classification_validation")
    if not benchmarks:
        return []
    calls = report["results"]["classifications"]
    # Use source order within each group and show positive findings first when the export contains many calls.
    shown = sorted(benchmarks, key=lambda name: calls[name] != "YES")[:3]
    lines = [
        "Supplementary Tables S1 and S2 report mean test-set AUROC and accuracy. "
        "AUROC measures how well the model ranked positives above negatives. "
        "Accuracy is the fraction of test labels it classified correctly."
    ]
    for name in shown:
        benchmark = benchmarks[name]
        lines.append(f"{name} was {calls[name]}. Mean AUROC was {benchmark['auroc']:.3f} and accuracy was "
                     f"{benchmark['accuracy']:.1%} for the {benchmark['assay']}.")
    if len(benchmarks) > len(shown):
        lines.append(f"The detailed result includes means and standard deviations for all {len(benchmarks)} "
                     "reported classification endpoints.")
    return lines


def _toxscan_lines(raw: object) -> list[str]:
    from rfproteina.disease import toxscan_validation
    from rfproteina.disease.mcp_api import _toxscan_view

    report = _toxscan_view(raw)
    if report["status"] == "untested":
        return ["ToxScan export untested.", *_blocker_lines(report.get("blocker"))]
    candidate = report.get("candidate_id") or f"the nomination with ID digest {report['candidate_id_sha256'][:12]}"
    calls = {name: value for name, value in report["results"]["classifications"].items() if value is not None}
    displays = sum(value is not None for value in report["results"]["source_displays"].values())
    positives = [name for name, decision in calls.items() if decision == "YES"]
    if report["identity_check_version"] == 1:
        lines = [f"An earlier reader recorded a ToxScan export for {candidate}.",
                 "Re-import the original export to verify stereochemistry with the current reader."]
    else:
        lines = [f"The saved ToxScan export matches {candidate}."]
    if calls:
        lines.append(f"ToxScan marked {len(positives)} of {len(calls)} reported classification endpoints positive.")
    if len(calls) < 26:
        lines.append(f"The export left {26 - len(calls)} of 26 classification labels blank.")
    if positives:
        lines.append(f"Positive endpoint labels were {', '.join(positives)}.")
    lines.extend(toxscan_validation_lines(report))
    lines.append({
        "in_domain": "ToxScan placed this structure inside its applicability domain.",
        "out_of_domain": "ToxScan placed this structure outside its applicability domain. "
                         "Interpret the labels cautiously when planning confirmation assays.",
        "unreported": "The export leaves the applicability domain unreported. "
                      "Review the labels pending confirmation that this structure is in domain.",
    }[report["applicability_domain"]])
    if report["similarity_score"] is not None:
        lines.append(f"The mean Tanimoto similarity to the ten closest training structures "
                     f"was {report['similarity_score']:.4g}.")
    disagreement = toxscan_validation.domain_disagreement(report["applicability_domain"], report["similarity_score"])
    if disagreement:
        lines.append(disagreement)
    if displays:
        lines.append(f"The picker shows numerical values for {displays} of 5 regression endpoints on the source scale. "
                     "Conversion to physical quantities remains unverified.")
    else:
        lines.append("All five numerical endpoint fields were blank in the export.")
    return lines


def _canagliflozin_lines(raw: object) -> list[str]:
    from rfproteina.disease.canagliflozin import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["Canagliflozin reference control untested.", *_blocker_lines(report.get("blocker"))]

    def amount(name: str) -> str:
        row = report["measurements"][name]
        return f"{row['value']:.4g} {row['unit']}"

    comparison = report["recovery_168h"]
    urine = comparison["urine"]
    feces = comparison["feces"]
    return [
        f"The canagliflozin reference model simulated a {report['dose_mg']:g} mg oral dose "
        f"over {report['duration_h']:g} hours.",
        f"In the first 24 hours, peak parent concentrations were {amount('gut_lumen_parent_cmax_0_24h')} "
        f"in the gut lumen, {amount('liver_tissue_parent_cmax_0_24h')} in liver tissue and "
        f"{amount('kidney_plasma_parent_cmax_0_24h')} in kidney plasma.",
        f"Venous plasma canagliflozin peaked at {amount('venous_parent_cmax_0_24h')} after "
        f"{amount('venous_parent_tmax_0_24h')}. Exposure over the first 24 hours (AUC) was "
        f"{amount('venous_parent_auc_0_24h')}.",
        f"Peak venous plasma concentrations over the first 24 hours were {amount('venous_m5_cmax_0_24h')} "
        f"for metabolite M5 and {amount('venous_m7_cmax_0_24h')} for M7.",
        f"By 48 hours, cumulative urinary excretion was {amount('urine_m5_48h')} for M5 and "
        f"{amount('urine_m7_48h')} for M7.",
        f"By 168 hours, recovery in urine (parent, M5 and M7) was {amount('urine_total_168h')}. "
        f"Recovery in feces (parent, M7 and M9) was {amount('feces_total_168h')}.",
        f"The model recovered {urine['simulated_percent_dose']:.2f}% of the dose in urine and "
        f"{feces['simulated_percent_dose']:.2f}% in feces. FDA Clinical Pharmacology Review Table 15 "
        f"reports mean radiolabel recovery of {urine['study_mean_percent_dose']:g}% and "
        f"{feces['study_mean_percent_dose']:g}%, respectively, in {comparison['study_n']} participants.",
        f"Modeled recovery minus the study mean was {urine['difference_percentage_points']:+.2f} percentage points "
        f"for urine and {feces['difference_percentage_points']:+.2f} percentage points for feces.",
        "For comparison with chip sampling, expand this screen's result in the picker or open screen.json "
        "to find the modeled concentrations by compartment and elapsed time.",
    ]


def _openantigens_lines(raw: object) -> list[str]:
    from rfproteina.disease.openantigens import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["OpenAntigens human target context untested.", *_blocker_lines(report.get("blocker"))]
    target = report["target"]
    name = f"{report['target_accession']} ({target['entry_name']})"
    lines = [f"OpenAntigens classifies {name} as {target['topology']}, in snapshot {report['release']}."]
    references = [label for key, label in (
        ("has_pdb", "PDB evidence"), ("has_alphafold_structure", "AlphaFold model"),
        ("has_interpro", "InterPro annotation"), ("has_family_context", "family context"),
    ) if target[key]]
    if references:
        lines.append(f"The index records {', '.join(references)} for this target.")
    if target["has_assembly_requirements"]:
        lines.append("The index flags assembly requirements for experimental review.")
    return lines


def _crest_lines(raw: object) -> list[str]:
    from rfproteina.disease.crest import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["CREST conformer sampling untested.", *_blocker_lines(report.get("blocker"))]
    rows = report["conformers"]
    lines = [f"CREST retained {len(rows)} conformers from the gas-phase GFN2-xTB search."]
    if len(rows) > 1:
        lines.append(f"Their relative energies span 0 to {rows[-1]['relative_energy_kcal_mol']:.2f} kcal/mol.")
    if report["rejected_conformers"]:
        lines.append(f"{report['rejected_conformers']} conformers failed connectivity or stereochemistry validation.")
    if report["omitted_conformers"]:
        lines.append(f"The output limit omitted {report['omitted_conformers']} higher-energy conformers.")
    return lines


def _propka_lines(raw: object) -> list[str]:
    from rfproteina.disease.propka import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["PROPKA group pKa untested.", *_blocker_lines(report.get("blocker"))]
    groups = [row for row in report["groups"] if row["pka"] is not None]
    lines = [f"PROPKA estimated pKa for {len(groups)} of {len(report['groups'])} reported groups."]
    if report.get("incomplete_input"):
        lines.append("PROPKA issued a warning or the input lacked a terminal atom.")
    if any(row["pka"] is None and row["kind"] == "protein" and row["residue_name"] == "CYS"
           for row in report["groups"]):
        lines.append("Unscored groups can include cysteines in disulfide bonds.")
    if "assay_ph" in report:
        lines.append(f"The nominated assay pH is {report['assay_ph']:g}.")
    for row in groups[:3]:
        chain = f"chain {row['chain']} " if row["chain"] else ""
        coupling = " (coupled)" if row["coupled"] else ""
        lines.append(
            f"{chain}{row['residue_name']} {row['residue_number']} {row['atom_name']} has an estimated pKa "
            f"of {row['pka']:.2f} and a model-compound pKa of {row['model_pka']:.2f}{coupling}."
        )
    return lines


def _p2rank_lines(raw: object) -> list[str]:
    from rfproteina.disease.p2rank import report_view

    report = report_view(raw)
    if report["status"] == "untested":
        return ["P2Rank receptor pocket prediction untested.", *_blocker_lines(report.get("blocker"))]
    pockets = report["pockets"]
    lines = [f"P2Rank reported {len(pockets)} receptor pockets with the {report['profile']} profile."]
    for pocket in pockets[:3]:
        center = ", ".join(f"{value:.3f}" for value in pocket["center_angstrom"])
        lines.append(
            f"Pocket {pocket['rank']} / score {pocket['score']:.3g}, "
            f"model probability {pocket['probability']:.3g}, center ({center}) Å."
        )
    return lines


def _dimorphite_lines(raw: object) -> list[str]:
    from rfproteina.disease.dimorphite import report_view

    report = report_view(raw)
    if not report["molecules"]:
        return ["Dimorphite-DL untested.", *_blocker_lines(report.get("blocker"))]
    rows = [f"Dimorphite-DL ligand protonation review at pH {report['ph_min']:g} to {report['ph_max']:g}."]
    for molecule in report["molecules"]:
        name = molecule["candidate_id"] or "Unattributed candidate"
        if molecule["status"] == "complete":
            count = len(molecule["states"])
            charges = sorted({state["formal_charge"] for state in molecule["states"]})
            labels = ", ".join(f"{charge:+d}" if charge else "0" for charge in charges)
            rows.append(f"{name} / {count} candidate protonation state(s), formal charges {labels}.")
        else:
            rows.extend([f"{name} / Dimorphite-DL untested.", *_blocker_lines(molecule["blocker"])])
    return rows


def _httk_lines(raw: object) -> list[str]:
    """Display adult-population variability without a threshold or clinical interpretation."""
    record = _httk_view(raw)
    if record["status"] == "untested":
        found = ["EPA httk population exposure untested.", *_blocker_lines(record.get("blocker"))]
    else:
        found = [f"EPA httk estimated total plasma steady-state concentration for "
                 f"{record['reported']} of {record['attempted']} nominated candidates."]
    for row in record.get("members", []):
        candidate = row["candidate_id"] or "Unattributed candidate"
        if row["status"] == "untested":
            found.extend([f"{candidate} / EPA httk untested.", *_blocker_lines(row["blocker"])])
        else:
            found.append(
                f"{candidate} / 5th percentile {row['p05']:.6g}, median {row['median']:.6g}, "
                f"95th percentile {row['p95']:.6g} mg/L."
            )
            assays = row["human_in_vitro"]
            found.append(
                f"Human hepatocyte intrinsic clearance {assays['clint_ul_min_per_million_hepatocytes']:.6g} "
                f"µL/min/10⁶ cells ({assays['clint_reference']}). Fraction unbound in human plasma "
                f"{assays['fraction_unbound_plasma']:.6g} ({assays['fraction_unbound_plasma_reference']})."
            )
    if record["status"] != "untested":
        found.append(
            "These percentiles model adult population variability at a fixed oral reference intake of 1 mg/kg/day. "
            f"The screen matched each reported ligand structure to its CAS and DTXSID in "
            f"{record['provider']['identity_source']}. Clinical exposure and safety require separate evidence."
        )
    return found


def _prediction_display_rows(record: Mapping) -> tuple[list[tuple[str, Mapping]], list[str]]:
    """Label a bounded set of projected compounds using only the nominations matched to each."""
    compounds = record["compounds"]
    if len(compounds) == 1:
        return [("", compounds[0])], []
    names: dict[str, list[str]] = {}
    for nomination in record.get("inputs", []):
        compound_id = nomination.get("compound_id")
        name = nomination.get("candidate_id")
        if compound_id and name and _snapshot_text(name) == name:
            names.setdefault(compound_id, []).append(name)
    rows = []
    for index, compound in enumerate(compounds[:_SAMPLE_CAP], start=1):
        heading = f"Compound {index}"
        aliases = names.get(compound["compound_id"], [])
        if aliases:
            labels = ", ".join(aliases[:3])
            if len(aliases) > 3:
                remaining = len(aliases) - 3
                labels += f" and {remaining} other {'name' if remaining == 1 else 'names'}"
            heading += f" (submitted as {labels})"
        rows.append((heading + ". ", compound))
    note = []
    if len(compounds) > _SAMPLE_CAP:
        note.append(f"Showing the first {_SAMPLE_CAP} of {len(compounds)} distinct compounds in the order "
                    "they were submitted. The full result contains the rest.")
    return rows, note


def _caco2_lines(raw: Mapping[str, object]) -> list[str]:
    """Read both Caco-2 heads separately, on their native model scale."""
    if not raw:
        return []
    record = _caco2_view(raw)
    inputs, compounds = record["inputs"], record["compounds"]
    top_blocker = record.get("blocker")
    heads = ("efflux_ratio", "apparent_permeability")
    compound_heads = [head for compound in compounds for head in compound["heads"].values()]
    reasons = dict.fromkeys(
        row["blocker"] for row in [*inputs, *compound_heads]
        if row.get("blocker") and row["blocker"] != top_blocker
    )
    explanations = [line for reason in reasons for line in _blocker_lines(reason)]
    if record["status"] == "untested":
        return ["AstraZeneca Caco-2 prediction untested.", *_blocker_lines(top_blocker), *explanations]

    scored, complete, total = (record[key] for key in ("unique_predicted", "unique_complete", "unique_compounds"))
    found = [f"AstraZeneca Caco-2 GNN-MTL returned at least one native model score for {scored} of {total} "
             f"distinct nominated compounds. Both scores were available for {complete} of {total}."]
    if record["status"] == "partial":
        found.extend(["Some nominations or model heads were not evaluated.", *explanations])
    rows, overflow = _prediction_display_rows(record)
    for prefix, compound in rows:
        scores = []
        for name, label in zip(heads, ("Efflux ratio", "Apparent permeability"), strict=True):
            head = compound["heads"][name]
            if head["status"] == "predicted":
                scores.append(f"{label} native model score {head['model_score']:.6g}.")
            elif prefix:
                scores.append(f"{label} score unavailable.")
        if prefix:
            found.append(prefix + " ".join(scores))
        else:
            found.extend(scores)
    found.extend(overflow)
    found.append("These scores have no physical units or pass cutoff. They do not establish a transporter or oral "
                 "bioavailability.")
    return found


def _admet_lines(
    record: Mapping[str, object], *, label: str, score_key: str, score_label: str, advisory: str, unit: str = "",
) -> list[str]:
    """Summarize a projected candidate report without adding a gate or exposing structures."""
    top_blocker = record.get("blocker")
    reasons: dict[str, None] = {}
    for key in ("inputs", "compounds"):
        rows = record.get(key)
        if isinstance(rows, list):
            for row in rows:
                reason = row.get("blocker")
                if isinstance(reason, str) and reason != top_blocker:
                    reasons[reason] = None
    explanations = [line for reason in reasons for line in _blocker_lines(reason)]
    status = record.get("status")
    if status == "untested":
        return [f"{label} prediction untested.", *_blocker_lines(top_blocker), *explanations]
    predicted, nominated = record.get("unique_predicted"), record.get("unique_compounds")
    if not (type(predicted) is int and type(nominated) is int and 0 < predicted <= nominated):
        return []
    if status not in ("predicted", "partial"):
        return []
    coverage = f"{label} predictions for {predicted} of {nominated} distinct nominated compounds."
    found = [coverage]
    if status == "partial":
        found.append("Some nominations or compounds were not evaluated.")
        found.extend(explanations)
    rows, overflow = _prediction_display_rows(record)
    suffix = f" {unit}" if unit else ""
    for prefix, compound in rows:
        value = compound.get(score_key)
        if type(value) in {int, float}:
            found.append(f"{prefix}{score_label} {value:.6g}{suffix}.")
        elif prefix:
            found.append(f"{prefix}No score was available.")
    found.extend(overflow)
    found.append(advisory)
    return found


# Both the screening picker and the run report explain the same attributed results.
COMPOUND_PREDICTION_READERS = {
    "ligand_ames": _ames_lines,
    "ligand_dili": _dili_lines,
    "ligand_microsomal_clearance": _microsomal_clearance_lines,
    "ligand_caco2": _caco2_lines,
}


def _diversity_lines(record: Mapping[str, object]) -> list[str]:
    """Show batch counts and distinguish positional identity from window similarity."""
    designs = _whole(record.get("designs"))
    distinct = _whole(record.get("distinct"))
    if designs is None or designs < 2 or distinct is None or not 1 <= distinct <= designs:
        return []
    found = [f"Batch diversity. Readable designs {designs}, distinct sequences {distinct}."]
    if unreadable := _whole(record.get("unreadable_designs")):
        found.append(f"Unreadable designs excluded from comparisons {unreadable}.")
    pairwise = record.get("pairwise")
    if pairwise == "not_performed":
        limit = _whole(record.get("limit"))
        reason = f" because the batch exceeded the limit of {limit} designs" if limit else ""
        found.append(f"Pairwise comparisons skipped{reason}.")
        return found
    if pairwise == "not_compared":
        found.append("Positional identity unavailable because no two readable designs share a length.")
    elif pairwise == "measured":
        compared = _whole(record.get("compared_pairs"))
        omitted = _whole(record.get("uncompared_pairs"))
        if compared and omitted is not None and compared + omitted == designs * (designs - 1) // 2:
            found.append(f"Positional identity measured for {compared} of {compared + omitted} pairs.")
        groups = _whole(record.get("groups"))
        if groups and groups <= designs:
            line = f"Identity groups {groups}"
            largest = _whole(record.get("largest_group"))
            if largest and 1 < largest <= designs:
                line += f", largest group {largest}"
            found.append(f"{line}.")
    width = _whole(record.get("kmer_width"))
    if width:
        values = []
        for label, key in (("mean", "mean_similarity"), ("maximum", "max_similarity")):
            value = _as_float(record.get(key))
            if value is not None and 0 <= value <= 1:
                values.append(f"{label} {_num(value)}")
        if values:
            found.append(f"Similarity of {width}-residue windows (Jaccard), {', '.join(values)}.")
    return found


def _row_blocker_lines(samples: object) -> list[str]:
    """Designs that were not measured against exactly one metrics row.

    Counted rather than listed: the reason is the same for every design it
    applies to, and a run of two hundred would otherwise print it two
    hundred times. First-seen order, so the line does not move between two
    renders of the same screen.
    """
    if not isinstance(samples, list):
        return []
    counts: dict[str, int] = {}
    for sample in samples:
        if not isinstance(sample, Mapping):
            continue
        reason = sample.get("row_blocker")
        if isinstance(reason, str) and reason:
            counts[reason] = counts.get(reason, 0) + 1
    found: list[str] = []
    for reason, number in counts.items():
        for line in _blocker_lines(reason):
            found.append(f"{number} design(s): {line}")
    return found


def _curated_lines(record: Mapping[str, object]) -> list[str]:
    """What a curated call was curated on, or that nothing was stated.

    Some axes have no measured clear at all, so a curated one is the only
    way they ever clear and a reader has nothing else to go on. Saying the
    basis was not stated is part of that: it is a fact about the record.
    """
    found = record.get("curated")
    if isinstance(found, Mapping):
        lines: list[str] = []
        reason = found.get("reason")
        study = found.get("source")
        if isinstance(reason, str) and reason:
            lines.append(f"The stated reason is {reason}")
        if isinstance(study, str) and study:
            lines.append(f"The stated source is {study}")
        return lines
    if found == "basis_not_stated":
        return ["No reason or source was recorded with it."]
    return []


def _refold_lines(record: Mapping[str, object]) -> list[str]:
    """Each declared pass criterion this run was evaluated against.

    Only the ones that were evaluated. A run with no refolding oracle has
    eleven criteria with no column, and printing eleven lines saying so
    would bury the checks that do have an answer under the ones that cannot.
    The run-level reason is printed once instead.
    """
    if not record:
        return []
    found: list[str] = []
    criteria = record.get("criteria")
    if isinstance(criteria, list):
        for item in criteria:
            if not isinstance(item, Mapping):
                continue
            name = item.get("name")
            state = item.get("state")
            if isinstance(name, str) and state == "incomplete":
                measured, expected = item.get("rows_measured"), item.get("rows_expected")
                found.append(f"{name} has complete results for {measured} of {expected} applicable rows.")
                continue
            if not isinstance(name, str) or state not in {"pass", "fail"}:
                continue
            word = "passes" if state == "pass" else "fails"
            line = f"{name.replace('_', ' ')} {word} the criterion in the evaluation table"
            missed = item.get("failed_thresholds")
            if isinstance(missed, list) and missed:
                # Which bound, not just that one was missed: a ptm floor
                # and an aligned RMSD ask for different work.
                details = ", ".join(str(piece) for piece in missed)
                line = f"{line}. The checkout's default bounds were missed for {details}"
            found.append(f"{line}.")
    found.extend(_blocker_lines(record.get("refold_blocker")))
    return found


def _blocker_lines(blocker: object) -> list[str]:
    """One sentence naming a blocker and what to do about it."""
    if not isinstance(blocker, str) or not blocker:
        return []
    said = _BLOCKERS.get(blocker, blocker.replace("_", " "))
    action = _ACTIONS.get(blocker, "")
    return [f"{said} {action}".strip()]


def blocker_description(blocker: str) -> dict[str, str] | None:
    """Return the existing explanation and action for a named blocker."""
    if blocker not in _BLOCKERS:
        return None
    return {"blocker": blocker, "explanation": _BLOCKERS[blocker], "action": _ACTIONS.get(blocker, "")}


def _panel(axis: str, label: str, record: Mapping[str, object], prefix: str) -> str:
    state = _state(record)
    low, high, about = _guidance(axis, record)
    measurement = _as_float(record.get("measurement"))
    parts = [
        '<article class="axis-panel">',
        f"<h3>{_esc(label)}</h3>",
        f'<p class="axis-status status-{state}">{_esc(_status(state, declared=_is_declared(record)))}</p>',
        f"<p>{_esc(about)}</p>",
        *_todo(axis, record),
        _axis_chart(axis, record, measurement, slug=f"{prefix}-{axis}"),
        '<div class="guide">',
        f"<p><strong>Low. </strong>{_esc(low)}</p>",
        f"<p><strong>High. </strong>{_esc(high)}</p>",
        "</div>",
        *_detail_lines(axis, record),
        "</article>",
    ]
    return "".join(parts)


def _todo(axis: str, record: Mapping[str, object]) -> list[str]:
    """Why a check has no result, and the file or flag that would give it one.

    Above the chart, because on a screen where nothing was configured this is
    the whole content of the tab and the chart below it is an empty scale.
    """
    blocker = record.get("blocker")
    if not isinstance(blocker, str) or not blocker:
        return []
    said = _AXIS_BLOCKERS.get((axis, blocker)) or _BLOCKERS.get(blocker, blocker.replace("_", " "))
    action = _AXIS_ACTIONS.get((axis, blocker)) or _ACTIONS.get(blocker, "")
    if axis == "paralog" and blocker == "cluster_singleton_not_evidence" and record.get("compara_blocker"):
        action = ""  # The caller already supplied a limit and the follow-up lookup was attempted.
    body = f"{said} {action}" if action else said
    return [f'<p class="axis-todo">{_esc(body)}</p>']


def _tox_guide(axis: str, record: Mapping[str, object]) -> tuple[str, str, str]:
    """The three guide sentences for one panel axis, stated at that axis's own cut.

    One number used to be written out for all ten panel proteins, so the page
    could state a bar the verdict had not been taken against. The cut is per
    axis, and ``toxicology._record`` stores the one each reading was judged
    against under ``threshold`` for exactly this reason -- reading
    :data:`rfproteina.disease.combinations.PANEL_NM` live instead meant that
    after the owner moved an axis's cut, a stored hit of 4000 nM was shown
    beside a guide saying anything above 3000 nM is clear. A record written
    before the per-axis cut existed carries no threshold, and the live table is
    then the only cut there is.

    It also says where that number came from: ``program_convention`` means a
    convention this program applies, with no publication behind it, and
    anything else is named as the record names it.
    """
    cut = _as_float(record.get("threshold"))
    if cut is None:
        cut = panel_cut(axis)
    source = record.get("threshold_source")
    if not isinstance(source, str) or not source:
        source = panel_cut_source(axis)
    if source == PANEL_NM_SOURCE_DEFAULT:
        basis = f"The cut is {cut:g} nM ({cut / 1000:g} uM), a program convention."
    else:
        basis = f"The cut is {cut:g} nM ({cut / 1000:g} uM); its source is recorded as {source}."
    return (
        f"At or below {cut:g} nM is a hit on this panel protein.",
        f"Above {cut:g} nM is clear on this panel protein.",
        f"{_TOX_ABOUT} {basis}",
    )


def _guidance(axis: str, record: Mapping[str, object]) -> tuple[str, str, str]:
    """Low text, high text, and what the check is.

    Low is the left end of the chart. High is the right end. For ADA the left
    end is the concerning side, because a lower rank is stronger binding. The
    record is read where one axis states its own cut rather than a constant.
    """
    if axis in _TOX_NAMES:
        return _tox_guide(axis, record)
    rank_i = _num(_MHC_I_RANK)
    ic50_i = _num(_MHC_I_IC50)
    rank_ii = _num(_MHC_II_RANK)
    ic50_ii = _num(_MHC_II_IC50)
    ada = _num(_DR_MEDIAN_MAX)
    guides = {
        "immunogenicity": (
            "At or below 0 is the favorable side. Every scored 9-mer at or below 0 can clear when the scan applies.",
            (
                "Above 0 is the concerning side. A presented 9-mer above 0 is a hit. "
                "A whole-chain score above 0 is reported and stays undecided "
                "until a class I table names the presented 9-mers."
            ),
            "Calis 2013 class I score of a 9-residue window. The stored number is the highest window.",
        ),
        "proteome_offtarget": (
            "Zero shared 9-mers is the only measured clear. One shared 9-mer is a hit.",
            "A higher count is more exact 9-mer identity with the proteome file.",
            (
                "Exact 9-mer identity between the design and a protein FASTA. "
                "A 9-mer that differs by one residue is not counted."
            ),
        ),
        "mhc_i": (
            (
                "For a protein, fewer binders per 100 windows than the tolerated proteins is the clear side. "
                f"A peptide is clear when nothing binds at rank {rank_i} or IC50 {ic50_i} nM."
            ),
            "More binders than the tolerated proteins is a hit. A strong rank or a tight IC50 is a predicted binder.",
            (
                "Class I binding from the table in the output folder, "
                "compared with tolerated proteins when that reference is present."
            ),
        ),
        "mhc_ii": (
            (
                "For a protein, fewer binders per 100 residues than the tolerated proteins is the clear side. "
                f"A peptide is clear when nothing binds at rank {rank_ii} or IC50 {ic50_ii} nM."
            ),
            "More binders than the tolerated proteins is a hit.",
            (
                "Class II binding from the table in the output folder, "
                "compared with tolerated proteins when that reference is present."
            ),
        ),
        "ada": (
            (
                f"At or below {ada} is the concerning side. "
                "A median rank that low is predicted to bind across the DR panel."
            ),
            f"A median rank above {ada} is the weaker-binding side.",
            "Paul 2015 median rank on a seven-allele DR panel. A lower rank is stronger binding.",
        ),
        "paralog": (
            (
                "Fewer other human proteins in the same UniRef50 cluster is the quieter side. "
                "A count of zero is not a clear."
            ),
            "One or more other human proteins in the cluster is a hit.",
            "Whether another reviewed human protein shares the target's UniRef50 cluster.",
        ),
        "membrane": (
            "No 19-residue window above 1.6 mean hydropathy is the soluble side.",
            "One such window is a span, and one span is a hit.",
            (
                "Kyte-Doolittle 1982 mean hydropathy over a 19-residue window. "
                "A chain shorter than the window is not assessed."
            ),
        ),
        "off_target_hybridization": (
            "No exact 15-base seed of the design occurs in the supplied reference.",
            "One seed occurring in the reference is a hit.",
            (
                "Exact 15-base seeds of the design and its reverse complement, counted "
                "against transcriptome.fa in the output folder. The clear is a clear "
                "against that file, whose size and digest are recorded with it."
            ),
        ),
        # Both published rules, because ``oligo.innate_immune_record`` reads
        # both and GTCGTT is not an instance of the murine formula -- its
        # second base is a pyrimidine. Naming only the murine one presented a
        # hit driven by the human hexamer as a purine-purine-CG-pyrimidine-
        # pyrimidine match the reader could not find in the chain. The motif
        # names and the method sentence come from that module so the page and
        # the record cannot drift apart.
        "innate_immune": (
            (
                f"Neither hexamer in the design: no {_MURINE_MOTIF} "
                f"(purine-purine-CG-pyrimidine-pyrimidine) and no {_HUMAN_HEXAMER}."
            ),
            (
                f"One hexamer of either rule is a hit. {_HUMAN_HEXAMER} is not an "
                f"instance of {_MURINE_MOTIF}, so a hit can be on either one alone."
            ),
            (
                f"{_CONSENSUS_METHOD}. A CpG-free design cannot present either, "
                "which is not a clear for the other innate sensors."
            ),
        ),
        "plasma_abundance": (
            "A lower blood concentration is less antigen already in circulation.",
            ("A higher concentration is more antigen in the blood. " "It becomes a hit only against a cut you name."),
            "Blood concentration of the target, in picograms per litre.",
        ),
        "plasma_hub": (
            "Fewer high-confidence physical partners is the quieter side.",
            (
                "A higher partner count means the target connects more proteins. "
                "It becomes a hit only against a cut you name."
            ),
            "How many physical interaction partners the target has at high confidence.",
        ),
        "plasma_fold": (
            "A magnitude of one means the groups have the same level.",
            "Larger magnitudes indicate a greater change between groups.",
            "The chart compares the linear fold magnitude with the configured cutoff.",
        ),
    }
    return guides[axis]


def _axis_chart(axis: str, record: Mapping[str, object], measurement: float | None, *, slug: str) -> str:
    """The chart for one check, drawn from what the record actually holds."""
    threshold = _as_float(record.get("threshold"))
    if axis in {"mhc_i", "mhc_ii"} and measurement is not None:
        references = _reference_rows(record)
        if references:
            # The bar is the one the record carries, which ``liability`` writes
            # only when the comparison was made. A scan that covered part of
            # the chain keeps the per-protein densities and no bar -- "under the
            # highest of three" was never established, and the error of a
            # partial scan runs toward clear. Taking the highest density as the
            # cut anyway drew that line and put the design on the clear side of
            # it under "The dashed line is the cut".
            bar = _as_float(record.get("reference_density"))
            rows = [("This design", measurement, True), *((name, value, False) for name, value in references)]
            if bar is None:
                beside = _bars(rows, title="Design beside the tolerated proteins", slug=slug)
                if not beside:
                    return ""
                return f"{beside}<p>No cut is drawn. This design was not compared with them.</p>"
            return _marked(_bars(rows, cut=bar, title="Design compared with tolerated proteins", slug=slug), bar)
    better = "low"
    vmin = 0.0
    vmax = max(1.0, measurement or 0.0, threshold or 0.0)
    cuts: tuple[float, ...] = () if threshold is None else (threshold,)
    if axis == "ada":
        better = "high"
        vmax = 100.0
        cuts = (_DR_MEDIAN_MAX,)
    elif axis == "immunogenicity":
        vmin = -1.0
        vmax = 1.0
        cuts = (0.0,)
    elif axis == "proteome_offtarget":
        vmax = max(1.0, measurement or 0.0)
        cuts = (0.0,)
    elif axis == "paralog":
        vmax = max(1.0, measurement or 0.0)
        cuts = ()
    elif axis == "plasma_fold":
        # Historical raw measurements did not specify their scale.
        measurement = _as_float(record.get("linear_fold_magnitude"))
        if measurement is None:
            return ""
        vmin = min(1.0, threshold if threshold is not None else 1.0)
        vmax = max(2.0, measurement, threshold or 0.0)
        better = "low" if threshold is not None else "none"
    elif axis in _TOX_NAMES:
        better = "high"
        cut = HIT_NM if threshold is None else threshold
        vmin = 0.0
        vmax = max(cut * 2.0, measurement or 0.0)
        cuts = (cut,)
    if measurement is None:
        return ""
    chart = _gauge(measurement, vmin=vmin, vmax=vmax, cuts=cuts, better=better, slug=slug)
    return _marked(chart, cuts[0] if cuts else None, count=len(cuts))


def _reference_rows(record: Mapping[str, object]) -> list[tuple[str, float]]:
    """Each tolerated protein's density, or the one number the bar was taken from.

    The per-protein densities are what the comparison was actually made over,
    and a design sitting under the highest of three says more than a design
    sitting under an unnamed bar.
    """
    densities = record.get("reference_densities")
    rows: list[tuple[str, float]] = []
    if isinstance(densities, dict):
        for name, value in densities.items():
            number = _as_float(value)
            if isinstance(name, str) and name and number is not None:
                rows.append((name, number))
    if rows:
        rows.sort(key=lambda item: item[0])
        return rows
    single = _as_float(record.get("reference_density"))
    return [] if single is None else [("Tolerated proteins", single)]


def _detail_lines(axis: str, record: Mapping[str, object]) -> list[str]:
    lines: list[str] = []
    opinions = record.get("opinions")
    if isinstance(opinions, list):
        for entry in opinions:
            if isinstance(entry, Mapping):
                label = " / ".join(str(entry[key]) for key in ("method", "assay_source", "endpoint") if entry.get(key))
                value = entry.get("measurement")
                reading = f" ({entry.get('qualifier', '')}{value} nM)" if value is not None else ""
                lines.append(f"{label} reported {entry.get('state')}{reading}.")
    if axis == "immunogenicity" and record.get("presentation") == "not_configured":
        lines.append(
            "This score scans the whole chain. It stays undecided until a class I table names the presented 9-mers."
        )
    windows = record.get("positive_windows")
    if isinstance(windows, int) and not isinstance(windows, bool):
        lines.append(f"{windows} nine-residue windows scored above 0.")
    if record.get("method") == SUPPLIED_METHOD:
        lines.append("The number came from a table you supplied. A supplied score does not clear or hit.")
    if record.get("method") == _DENSITY_METHOD and _as_float(record.get("measurement")) is not None:
        lines.append("The number is binding peptides per 100 windows.")
    binding = record.get("binding_peptides")
    if isinstance(binding, int) and not isinstance(binding, bool):
        lines.append(f"{binding} peptides in the table were counted as binding.")
    unscored = record.get("unscored_peptides")
    if isinstance(unscored, int) and not isinstance(unscored, bool) and unscored:
        lines.append(f"{unscored} windows were named but never scored.")
    alleles = record.get("alleles")
    if isinstance(alleles, int) and not isinstance(alleles, bool):
        lines.append(f"The DR panel is {alleles} alleles.")
    kmers = record.get("proteome_kmers")
    if isinstance(kmers, int) and not isinstance(kmers, bool):
        lines.append(f"The proteome file held {kmers} distinct 9-mers.")
    cluster = record.get("cluster")
    if isinstance(cluster, str) and cluster:
        lines.append(f"The UniRef50 cluster is {cluster}.")
    # The study behind a plasma_fold number. "source" is where the STATE came
    # from, so the provenance this axis refuses to be measured without has a key
    # of its own; a screen written before that split carries neither.
    study = record.get("fold_source")
    if isinstance(study, str) and study:
        lines.append(f"The fold table names {study}.")
    fold_column = record.get("fold_column")
    raw = _as_float(record.get("measurement"))
    if fold_column in ("fold", "fold_change", "log2_fold_change") and raw is not None:
        lines.append(f"The supplied {fold_column} value is {_num(raw)}.")
    source = record.get("source")
    threshold = _as_float(record.get("threshold"))
    if threshold is not None:
        lines.append(f"The named cut is {_num(threshold)}.")
    if source == "axis_evidence":
        lines.append("A curated call is recorded for this check.")
        lines.extend(_curated_lines(record))
        measured = record.get("measured_state")
        if isinstance(measured, str) and measured and measured != record.get("state"):
            lines.append(f"The measurement said {measured.replace('_', ' ')}.")
    lines.extend(_named_ids("Alleles not covered", record.get("missing_alleles")))
    if axis == "proteome_offtarget":
        lines.extend(_named_ids("Designs with a shared 9-mer", record.get("failed")))
    # A supplied table is one scan, and a run holds many designs. The
    # state above was recorded for all of them; this is the list it was
    # actually taken from.
    lines.extend(_named_ids("Designs this table does not cover", record.get("uncovered_examples")))
    if axis == "paralog":
        lines.extend(_blocker_lines(record.get("compara_blocker")))
        label = ("Closest reported paralog" if record.get("method") == "ensembl_compara_paralogues_identity"
                 else "Other proteins in the cluster")
        lines.extend(_named_ids(label, record.get("paralogs")))
        lines.extend(_coevolution_detail(record))
    if axis == "immunogenicity":
        lines.extend(_named_ids("Designs with a positive window", record.get("positive_examples")))
    if axis == "innate_immune":
        lines.extend(_motif_site_lines(record))
    if axis == "off_target_hybridization":
        lines.extend(_seed_reference_lines(record))
    units = record.get("units")
    if units == "pg/L":
        lines.append("The number is picograms per litre.")
    elif isinstance(units, str) and units:
        lines.append(f"The stored unit is {units}.")
    readings = record.get("n_readings")
    if isinstance(readings, int) and not isinstance(readings, bool) and readings > 1:
        lines.append(f"The reading is the lowest of {readings} cells.")
    lines.extend(_named_ids("Columns that did not parse", record.get("unparsed_columns")))
    return [f"<p>{_esc(line)}</p>" for line in lines]


def _motif_site_lines(record: Mapping[str, object]) -> list[str]:
    """Which published rule fired on the innate-immune axis, and where.

    ``oligo.innate_immune_record`` stores the motif that matched at each
    position rather than merging the two rules, because the murine consensus
    does not match the human hexamer at all. Nothing on this page read it, so
    every hit was presented under the murine formula and the reader had no way
    to find the hexamer in the chain. The CpG count comes along because it is
    the number the undecided case turns on and the measurement is not it.
    """
    found: list[str] = []
    sites = record.get("motif_sites")
    if isinstance(sites, list):
        named: list[str] = []
        for site in sites:
            if not isinstance(site, Mapping):
                continue
            position = site.get("position")
            motif = site.get("motif")
            if isinstance(position, bool) or not isinstance(position, int) or position < 1:
                continue
            if not isinstance(motif, str) or motif not in _CPG_MOTIFS:
                continue
            named.append(f"base {position}, {motif}")
        if named:
            text = "Motif hexamers: " + "; ".join(named[:_SAMPLE_CAP])
            if len(named) > _SAMPLE_CAP:
                text = f"{text}, and {len(named) - _SAMPLE_CAP} more"
            found.append(f"{text}.")
    count = record.get("cpg_count")
    if isinstance(count, int) and not isinstance(count, bool) and count >= 0:
        found.append(f"The design holds {count} CpG.")
    return found


def _seed_reference_lines(record: Mapping[str, object]) -> list[str]:
    """The reference file a seed count was taken against.

    The guide for this axis says the reference's size and digest are recorded
    with the verdict. They were -- in ``screen.json``, which this page's reader
    never opens -- so "a clear against that file" named no file at all and
    could not be checked against anything.
    """
    name = record.get("reference_file")
    if not isinstance(name, str) or not name:
        return []
    line = f"The reference is {name}"
    bases = record.get("reference_bases")
    if isinstance(bases, int) and not isinstance(bases, bool) and bases >= 0:
        line = f"{line}, {bases} bases"
    digest = record.get("reference_digest")
    if isinstance(digest, str) and digest:
        line = f"{line}, digest {digest}"
    return [f"{line}."]


def _marked(chart: str, threshold: float | None, *, count: int = 1) -> str:
    if threshold is None:
        return chart
    if count > 1:
        # Plasma fold is judged on magnitude, so its cut is drawn on both sides.
        return chart + "<p>The dashed lines are the cut.</p>"
    return chart + "<p>The dashed line is the cut.</p>"


def _gauge_block(
    title: str,
    value: float | None,
    *,
    low: str,
    high: str,
    vmin: float,
    vmax: float,
    threshold: float | None,
    better: str,
    slug: str,
) -> str:
    if value is None:
        return ""
    shown = _num(value)
    cuts: tuple[float, ...] = () if threshold is None else (threshold,)
    return (
        "<div>"
        f"<p><strong>{_esc(title)}</strong> {_esc(shown)}</p>"
        f"{_gauge(value, vmin=vmin, vmax=vmax, cuts=cuts, better=better, slug=slug)}"
        f"{_marked('', threshold)}"
        f"<p><strong>Low. </strong>{_esc(low)}</p>"
        f"<p><strong>High. </strong>{_esc(high)}</p>"
        "</div>"
    )


def _gauge(
    value: float | None,
    *,
    vmin: float,
    vmax: float,
    cuts: Sequence[float] = (),
    better: str,
    slug: str,
) -> str:
    """One number on a low-to-high scale, with the favorable side shaded.

    A cut splits the track into a favorable band and a concerning one, which is
    what a reader is looking for. Without a cut there is no boundary to draw, so
    a direction is a gradient and no direction is a plain track: shading a band
    there would invent a line the screen never measured against.
    """
    lo, hi = _bounds(value, vmin, vmax, cuts)
    width = 400.0
    left = 30.0
    track = f'<rect x="{left:.0f}" y="40" width="{width:.0f}" height="14" rx="7"'
    zones = _zones(lo, hi, cuts, better, left, width, slug)
    if zones:
        body = zones
    elif better in {"low", "high"}:
        grad = _esc(f"scale-{slug}")
        start, end = ("#1f7a4d", "#c47b12") if better == "low" else ("#c47b12", "#1f7a4d")
        body = (
            f'<defs><linearGradient id="{grad}"><stop offset="0" stop-color="{start}"/>'
            f'<stop offset="1" stop-color="{end}"/></linearGradient></defs>'
            f'{track} fill="url(#{grad})"/>'
        )
    else:
        body = f'{track} fill="{_TRACK}"/>'
    rule = f'{track} fill="none" stroke="{_RULE}"/>'
    marks: list[str] = []
    for cut in cuts:
        cx = left + _frac(cut, lo, hi) * width
        marks.append(
            f'<line x1="{cx:.1f}" y1="34" x2="{cx:.1f}" y2="60" '
            f'stroke="{_CUT_INK}" stroke-width="1.5" stroke-dasharray="3 2"/>'
            f'<text x="{cx:.1f}" y="30" text-anchor="{_anchor(cx, left, width)}" font-size="10" '
            f'fill="{_CUT_INK}">{_esc(_num(cut))}</text>'
        )
    vx = left + _frac(value, lo, hi) * width
    marks.append(
        f'<line x1="{vx:.1f}" y1="32" x2="{vx:.1f}" y2="62" stroke="#17202a" stroke-width="2"/>'
        f'<circle cx="{vx:.1f}" cy="47" r="4" fill="#17202a"/>'
        f'<text x="{vx:.1f}" y="16" text-anchor="{_anchor(vx, left, width)}" font-size="11" '
        f'font-weight="700">{_esc(_num(value))}</text>'
    )
    # The ends are printed only when a number sits between them. Where nothing
    # was measured the range is this drawing's own padding rather than anything
    # the screen holds, and printing it reads as a measured span of 0 to 1.
    ends = ""
    if value is not None:
        ends = (
            f'<text x="{left:.0f}" y="72" font-size="10" fill="#52616e">{_esc(_num(lo))}</text>'
            f'<text x="{left + width:.0f}" y="72" text-anchor="end" font-size="10" '
            f'fill="#52616e">{_esc(_num(hi))}</text>'
        )
    return (
        '<svg viewBox="0 0 460 88" role="img" class="scale-chart">'
        f"<title>{_esc('Low to high scale')}</title>"
        f"<desc>{_esc(_gauge_words(value, lo, hi, cuts))}</desc>"
        f"{body}{rule}{''.join(marks)}{ends}"
        f'<text x="{left:.0f}" y="85" font-size="11">Low</text>'
        f'<text x="{left + width:.0f}" y="85" text-anchor="end" font-size="11">High</text>'
        "</svg>"
    )


def _zones(
    lo: float,
    hi: float,
    cuts: Sequence[float],
    better: str,
    left: float,
    width: float,
    slug: str,
) -> str:
    """The favorable and concerning bands, clipped to the rounded track."""
    if not cuts or better not in {"low", "high", "middle"}:
        return ""
    edges = [left + _frac(cut, lo, hi) * width for cut in cuts]
    right = left + width
    if better == "middle":
        if len(edges) < 2:
            # A two-sided cut with one line drawn would shade half the scale
            # favorable on the strength of a boundary that is not there.
            return ""
        spans = [
            (left, edges[0], "hit"),
            (edges[0], edges[-1], "clear"),
            (edges[-1], right, "hit"),
        ]
    elif better == "low":
        spans = [(left, edges[0], "clear"), (edges[0], right, "hit")]
    else:
        spans = [(left, edges[0], "hit"), (edges[0], right, "clear")]
    clip = _esc(f"track-{slug}")
    bands = "".join(
        f'<rect x="{start:.1f}" y="40" width="{max(0.0, end - start):.1f}" height="14" fill="{_FILL[kind]}"/>'
        for start, end, kind in spans
    )
    return (
        f'<defs><clipPath id="{clip}">'
        f'<rect x="{left:.0f}" y="40" width="{width:.0f}" height="14" rx="7"/>'
        f"</clipPath></defs>"
        f'<g clip-path="url(#{clip})">{bands}</g>'
    )


def _gauge_words(value: float | None, lo: float, hi: float, cuts: Sequence[float]) -> str:
    """The same chart in a sentence, for a reader who cannot see it."""
    if value is None:
        return ""
    said = f"The number is {_num(value)}. Scale {_num(lo)} to {_num(hi)}."
    if not cuts:
        return said
    named = ", ".join(_num(cut) for cut in cuts)
    return f"{said} The cut is {named}."


def _bars(
    rows: Sequence[tuple[str, float | None, bool]],
    *,
    cut: float | None = None,
    title: str,
    slug: str,
    highlight: str = "#17202a",
) -> str:
    """Horizontal bars with a shared scale, and the cut as a dashed line.

    Horizontal, because the names are accessions and example ids rather than
    short labels, and a vertical chart turns those into overlapping text.
    """
    measured = [(name, value, mark) for name, value, mark in rows if value is not None]
    if not measured:
        return ""
    numbers = [value for _name, value, _mark in measured]
    lo = min([0.0, *numbers, cut if cut is not None else 0.0])
    hi = max([0.0, *numbers, cut if cut is not None else 0.0])
    if hi <= lo:
        hi = lo + 1.0
    left = 150.0
    width = 270.0
    zero = left + _frac(0.0, lo, hi) * width
    height = 10 + 22 * len(measured)
    parts: list[str] = []
    for index, (name, value, mark) in enumerate(measured):
        y = 6 + index * 22
        parts.append(f'<text x="0" y="{y + 12}" font-size="11" fill="#26323d">{_esc(_clip(name))}</text>')
        x = left + _frac(value, lo, hi) * width
        start, end = (zero, x) if x >= zero else (x, zero)
        fill = highlight if mark else _BAR_INK
        parts.append(
            f'<rect x="{start:.1f}" y="{y + 2:.0f}" width="{max(1.0, end - start):.1f}" height="14" rx="3" '
            f'fill="{fill}"/>'
            f'<text x="{end + 5:.1f}" y="{y + 13:.0f}" font-size="10" fill="#26323d">{_esc(_num(value))}</text>'
        )
    if cut is not None:
        cx = left + _frac(cut, lo, hi) * width
        parts.append(
            f'<line x1="{cx:.1f}" y1="2" x2="{cx:.1f}" y2="{height - 4:.0f}" '
            f'stroke="{_CUT_INK}" stroke-width="1.5" stroke-dasharray="3 2"/>'
        )
    return (
        f'<svg viewBox="0 0 460 {height}" role="img" class="scale-chart" data-chart="{_esc(slug)}">'
        f"<title>{_esc(title)}</title>"
        f"{''.join(parts)}</svg>"
    )


def _sample_charts(samples: list[tuple[str, float | None, float | None, object]]) -> str:
    """Every design's instability and GRAVY, against the cut each one is judged on."""
    shown = samples[:_SAMPLE_CAP]
    # Named above each chart, because the two have different scales and the
    # same row names: unlabelled, the second one reads as more of the first.
    instability_rows = [(name, value, passed is False) for name, value, _gravy, passed in shown if value is not None]
    gravy_rows = [(name, value, passed is False) for name, _instability, value, passed in shown if value is not None]
    parts: list[str] = []
    if len(samples) > _SAMPLE_CAP and (instability_rows or gravy_rows):
        parts.append(f"<p>Showing the first {_SAMPLE_CAP} of {len(samples)} designs.</p>")
    if instability_rows:
        parts.append('<p class="chart-name">Instability</p>')
        parts.append(
            _bars(
                instability_rows,
                cut=_INSTABILITY_MAX,
                title="Instability of each design",
                slug="samples-instability",
                highlight=_EDGE["hit"],
            )
        )
    if gravy_rows:
        parts.append('<p class="chart-name">GRAVY</p>')
        parts.append(
            _bars(
                gravy_rows,
                cut=_GRAVY_MAX,
                title="GRAVY of each design",
                slug="samples-gravy",
                highlight=_EDGE["hit"],
            )
        )
    return "".join(parts)


def _style() -> str:
    rules = [
        ".axis-board { margin: 0 0 16px; }",
        ".axis-board > input { position: absolute; opacity: 0; width: 1px; height: 1px; }",
        ".axis-board > label { display: inline-flex; align-items: center; gap: 6px; "
        "margin: 0 6px 6px 0; padding: 4px 10px; "
        "border: 1px solid #b7c3ce; border-radius: 999px; background: #f4f7f9; font-size: 12px; "
        "font-weight: 600; cursor: pointer; }",
        ".axis-board > input:focus + label { outline: 2px solid #0b6e4f; }",
        ".axis-board > input:checked + label { color: #fff; }",
        ".axis-board > input:checked + label .dot { background: #fff; border-color: #fff; }",
        f".axis-board > input:checked + label.tab-hit {{ background: {_TAB_ON['hit']}; "
        f"border-color: {_TAB_ON['hit']}; }}",
        f".axis-board > input:checked + label.tab-clear {{ background: {_TAB_ON['clear']}; "
        f"border-color: {_TAB_ON['clear']}; }}",
        f".axis-board > input:checked + label.tab-untested {{ background: {_TAB_ON['untested']}; "
        f"border-color: {_TAB_ON['untested']}; }}",
        # Unselected tabs carry the state as a ring and a dot, so the row reads
        # green / red / grey at a glance without one tab having to be open.
        f".axis-board > label.tab-untested {{ box-shadow: inset 0 0 0 2px {_EDGE['untested']}; "
        f"background: {_FILL['untested']}; color: {_INK['untested']}; }}",
        f".axis-board > label.tab-hit {{ box-shadow: inset 0 0 0 2px {_EDGE['hit']}; "
        f"background: {_FILL['hit']}; color: {_INK['hit']}; }}",
        f".axis-board > label.tab-clear {{ box-shadow: inset 0 0 0 2px {_EDGE['clear']}; "
        f"background: {_FILL['clear']}; color: {_INK['clear']}; }}",
        ".dot { width: 9px; height: 9px; border-radius: 50%; border: 1px solid; flex: none; }",
        f".dot-clear {{ background: {_DOT['clear']}; border-color: {_EDGE['clear']}; }}",
        f".dot-hit {{ background: {_DOT['hit']}; border-color: {_EDGE['hit']}; }}",
        f".dot-untested {{ background: {_DOT['untested']}; border-color: {_EDGE['untested']}; }}",
        ".status-grid { list-style: none; display: grid; gap: 5px; margin: 10px 0; padding: 0; "
        "grid-template-columns: repeat(auto-fit, minmax(118px, 1fr)); }",
        ".status-grid .chip { border: 1px solid; border-radius: 8px; padding: 4px 7px; font-size: 12px; "
        "line-height: 1.25; }",
        ".status-grid .chip span { display: block; font-weight: 600; }",
        ".status-grid .chip strong { font-weight: 700; }",
        f".chip-clear {{ background: {_FILL['clear']}; border-color: {_EDGE['clear']}; color: {_INK['clear']}; }}",
        f".chip-hit {{ background: {_FILL['hit']}; border-color: {_EDGE['hit']}; color: {_INK['hit']}; }}",
        f".chip-untested {{ background: {_FILL['untested']}; border-color: {_EDGE['untested']}; "
        f"color: {_INK['untested']}; }}",
        ".axis-panel { display: none; }",
        ".axis-board > input:checked ~ .axis-panels { border: 1px solid #d5dee6; border-radius: 10px; "
        "background: #fbfdfe; padding: 10px 12px 2px; }",
        ".axis-panel h3 { margin: 0 0 4px; font-size: 15px; }",
        ".axis-status { font-weight: 700; margin: 0 0 6px; }",
        f".status-hit {{ color: {_INK['hit']}; }} "
        f".status-clear {{ color: {_INK['clear']}; }} "
        f".status-untested {{ color: {_INK['untested']}; }}",
        ".axis-todo { margin: 0 0 8px; padding: 7px 9px; border-left: 3px solid #8aa0b2; "
        "background: #eef3f7; border-radius: 0 7px 7px 0; }",
        ".guide, .metric-row { display: grid; gap: 8px; grid-template-columns: 1fr 1fr; }",
        ".guide p, .metric-row p { margin: 0 0 4px; }",
        ".guide { margin: 6px 0 8px; }",
        ".scale-chart { width: 100%; height: auto; max-width: 460px; display: block; margin: 2px 0 6px; }",
        ".chart-name { margin: 8px 0 0; font-size: 12px; font-weight: 700; color: #3d4a57; }",
        ".plain-metrics { margin: 6px 0 10px; padding-left: 18px; }",
        "details { margin: 8px 0 12px; }",
    ]
    # One rule per tab the widest board can hold, not per tab the protein board
    # holds. A ligand board draws the ten panel proteins and the three plasma
    # checks, and with nine rules its last four tabs opened nothing: clicking
    # one unchecked the first and showed an empty box. A rule past the end of a
    # narrower board matches nothing, because nth-of-type is scoped to each
    # board.
    for index in range(1, len(_TOX_AXES) + len(_CATALOG) + 1):
        rules.append(
            ".axis-board > input:nth-of-type("
            f"{index}):checked ~ .axis-panels > .axis-panel:nth-child({index}) {{ display: block; }}"
        )
    rules.append("@media (max-width: 700px) { .guide, .metric-row { grid-template-columns: 1fr; } }")
    return "<style>" + " ".join(rules) + "</style>"


def _script() -> str:
    """Keep Enter on a tab from submitting the page.

    The tabs are radio inputs inside the panel's one form, and Enter in a form
    control activates a submit button. On this page that button is Close, so
    arrowing to a tab and pressing Enter ended the run instead of opening the
    tab. Space still ticks the radio, which is what opens it.
    """
    return (
        "<script>\n"
        'document.querySelectorAll(".axis-board > input").forEach(function (tab) {\n'
        '  tab.addEventListener("keydown", function (event) {\n'
        '    if (event.key === "Enter") event.preventDefault();\n'
        "  });\n"
        "});\n"
        "</script>"
    )


def _screen_sentence(line: str) -> bool:
    return (
        line.startswith("Screen ")
        or line.startswith("Screen:")
        or line.startswith("Measured ")
        or line.startswith("Measured:")
    )


def _design_title(entry: str, chain: str) -> str:
    if entry and chain:
        return f"{entry} chain {chain}"
    if entry:
        return entry
    return "This design"


def _axis_record(screen: Mapping[str, object], axis: str, bucket: str) -> dict[str, object]:
    group = screen.get(bucket)
    if not isinstance(group, dict):
        return {}
    record = group.get(axis)
    return dict(record) if isinstance(record, dict) else {}


def _state(record: Mapping[str, object]) -> str:
    state = record.get("state")
    if isinstance(state, str) and state in _STATES:
        return state
    return "untested"


def _is_declared(record: Mapping[str, object]) -> bool:
    """Whether a person declared this axis's state in ``axis_evidence.json``.

    ``screen._stamp_source`` stamps that source and clears the blocker, so
    nothing else on the record says the state was not measured.
    """
    return record.get("source") == _CURATED_SOURCE


def _declared_axes(screen: Mapping[str, object]) -> dict[str, Mapping[str, object]]:
    """Every axis of this screen whose state a person declared.

    The block names come from ``mcp_api``, which already names the declared
    axes beside the call for the MCP reader, so the page and that verdict
    cannot look in different places.
    """
    found: dict[str, Mapping[str, object]] = {}
    for name in _AXIS_GROUPS:
        group = screen.get(name)
        if not isinstance(group, Mapping):
            continue
        for axis, record in group.items():
            if isinstance(axis, str) and axis and isinstance(record, Mapping) and _is_declared(record):
                found[axis] = record
    return found


def _declared_sentence(screen: Mapping[str, object]) -> str:
    """The axes behind the call that nobody measured, and what they measured as.

    A ``screened_clear`` resting on a person's call reads exactly like one
    every axis was measured clear for. Where the measurement disagreed, that
    is named too: the record keeps it under ``measured_state`` and it is the
    part of a verdict a reader cannot reconstruct.
    """
    found = _declared_axes(screen)
    if not found:
        return ""
    pieces: list[str] = []
    for axis in sorted(found):
        record = found[axis]
        said = axis.replace("_", " ")
        measured = record.get("measured_state")
        if isinstance(measured, str) and measured and measured != record.get("state"):
            said = f"{said}, which measured {measured.replace('_', ' ')}"
        pieces.append(said)
    return "Declared by a person, not measured: " + "; ".join(pieces) + "."


def _state_word(state: str, declared: bool) -> str:
    word = _STATE_WORD.get(state, state)
    return f"{word} (declared)" if declared else word


def _status(state: str, *, declared: bool = False) -> str:
    if state == "hit":
        said = "Hit. This check found a problem."
    elif state == "clear":
        said = "Clear on this check."
    else:
        said = "Not decided."
    if declared:
        return f"{said} Declared by a person, not measured."
    return said


def _call_text(call: object) -> str:
    if call == "axis_hit":
        return "Hit. At least one check found a problem."
    if call == "screened_clear":
        return "Every check in this bar is clear."
    return "Not decided. At least one check in the bar has no result."


def _sequence_sentence(
    passed: object, gravy: float | None, instability: float | None, *, gravy_only: bool = False,
) -> str:
    if gravy_only and isinstance(passed, bool):
        result = "passed" if passed else "failed"
        relation = "at or below" if passed else "above"
        return f"GRAVY-only sequence check {result}. GRAVY is {relation} {_num(_GRAVY_MAX)}."
    if passed is True:
        # ExPASy ProtParam states the stability rule as "smaller than 40", and
        # ``sequence_pass`` applies it strictly, so the page says "below" and
        # not "at or below". The GRAVY half is this project's own bar and is
        # still inclusive.
        return (
            "Sequence check passed. GRAVY is at or below "
            f"{_num(_GRAVY_MAX)} and instability is below {_num(_INSTABILITY_MAX)}."
        )
    if passed is False:
        reasons: list[str] = []
        if gravy is not None and gravy > _GRAVY_MAX:
            reasons.append(f"GRAVY {_num(gravy)} is above {_num(_GRAVY_MAX)}")
        if instability is not None and instability >= _INSTABILITY_MAX:
            reasons.append(f"instability {_num(instability)} is not below {_num(_INSTABILITY_MAX)}")
        if reasons:
            return "Sequence check failed. " + ", and ".join(reasons) + "."
        return "Sequence check failed."
    return ""


def _modality_lines(record: Mapping[str, object]) -> list[str]:
    """The drug-type report. An absent record draws nothing."""
    kind = record.get("binder_kind")
    if kind == "protein":
        heading, rows = "Protein sequence triage", _polypeptide_rows(record)
    elif kind == "peptide":
        heading, rows = "Peptide sequence triage", _polypeptide_rows(record)
    elif kind == "nucleic":
        heading, rows = "Oligonucleotide triage", _oligo_rows(record)
    elif kind == "ligand":
        heading, rows = "Small-molecule composition", _ligand_rows(record)
    else:
        return []
    if not rows:
        return []
    items = "".join(f"<li>{_esc(row)}</li>" for row in rows if row)
    return [f"<h4>{heading}</h4>", f'<ul class="plain-metrics">{items}</ul>']


def _polypeptide_rows(record: Mapping[str, object]) -> list[str]:
    length = record.get("length")
    rows = []
    if isinstance(length, int) and not isinstance(length, bool) and length > 0:
        rows.append(f"Length {length} residues.")
    index = _as_float(record.get("aliphatic_index"))
    if index is not None and index >= 0:
        unusual = record.get("nonstandard_count")
        partial = isinstance(unusual, int) and not isinstance(unusual, bool) and unusual > 0
        if partial or record.get("aliphatic_index_basis") == "known_residues_lower_bound":
            rows.append(f"Aliphatic index lower bound {_num(index)}, from identified residues.")
        else:
            rows.append(f"Aliphatic index {_num(index)}.")
    else:
        lower_bound = _as_float(record.get("aliphatic_index_lower_bound"))
        if lower_bound is not None and lower_bound >= 0:
            rows.append(f"Aliphatic index lower bound {_num(lower_bound)}, from identified residues.")
    mass = _as_float(record.get("molecular_weight"))
    if mass is not None and mass > 0:
        origin = ""
        if record.get("molecular_weight_source") == "iupac_conventional":
            origin = ", from the amino-acid formulas"
        rows.append(f"Molecular weight {_num(mass)}{origin}.")
    for row in (
        _extinction_sentence(record),
        _absorbance_sentence(record),
        _half_life_sentence(record),
        _composition_sentence(record),
        _atom_sentence(record),
        *_complexity_rows(record),
        _triage_motif("Furin cleavage motif", record, "furin"),
        _triage_motif("Asp-Pro", record, "acid_cleavage"),
        _glutamine_sentence(record),
        _nonstandard_sentence(record),
        _run_sentence(
            "Longest same-residue run",
            record.get("longest_homopolymer"),
            record.get("homopolymer_start"),
            residue=_one_letter(record.get("homopolymer_residue")),
        ),
        _run_sentence(
            "Longest hydrophobic run",
            record.get("longest_hydrophobic_run"),
            record.get("hydrophobic_run_start"),
        ),
        _transmembrane_sentence(record),
        _aggrescan_sentence(record),
    ):
        if row:
            rows.append(row)
    if not rows:
        return []
    rows.append("These counts are a report. No pass band applies to them.")
    return rows


def _extinction_sentence(record: Mapping[str, object]) -> str:
    reduced = _whole(record.get("extinction_280_reduced"))
    paired = _whole(record.get("extinction_280_cystine"))
    parts: list[str] = []
    if reduced is not None:
        parts.append(f"{reduced} with cystines reduced")
    if paired is not None:
        parts.append(f"{paired} with cystines paired")
    if not parts:
        return ""
    return "Extinction at 280 nm is " + " and ".join(parts) + "."


def _absorbance_sentence(record: Mapping[str, object]) -> str:
    parts: list[str] = []
    reduced = _whole(record.get("extinction_280_reduced"))
    paired = _whole(record.get("extinction_280_cystine"))
    if reduced is not None and reduced > 0:
        number = _as_float(record.get("absorbance_280_reduced"))
        if number is not None and number > 0:
            parts.append(f"{_num(number)} with cystines reduced")
    if paired is not None and paired > 0:
        number = _as_float(record.get("absorbance_280_cystine"))
        if number is not None and number > 0:
            parts.append(f"{_num(number)} with cystines paired")
    if not parts:
        return ""
    return "Absorbance 0.1% (1 g/L) is " + " and ".join(parts) + "."


def _half_life_sentence(record: Mapping[str, object]) -> str:
    clauses: list[str] = []
    for key, label in (
        ("half_life_mammalian", "mammalian"),
        ("half_life_yeast", "yeast"),
        ("half_life_ecoli", "E. coli"),
    ):
        phrase = record.get(key)
        if isinstance(phrase, str) and phrase in HALF_LIFE_PHRASES:
            clauses.append(f"{label} {phrase}")
    if not clauses:
        return ""
    return "N-end rule half-life: " + ", ".join(clauses) + "."


def _composition_sentence(record: Mapping[str, object]) -> str:
    composition = record.get("residue_composition")
    if not isinstance(composition, dict):
        return ""
    parts: list[str] = []
    for letter in "ACDEFGHIKLMNPQRSTVWY":
        count = composition.get(letter)
        if isinstance(count, bool) or not isinstance(count, int) or count <= 0:
            continue
        parts.append(f"{letter} {count}")
    if not parts:
        return ""
    return "Composition " + ", ".join(parts) + "."


def _atom_sentence(record: Mapping[str, object]) -> str:
    atoms = record.get("atom_counts")
    if not isinstance(atoms, dict):
        return ""
    parts: list[str] = []
    for element in ("C", "H", "N", "O", "S"):
        count = atoms.get(element)
        if isinstance(count, bool) or not isinstance(count, int) or count <= 0:
            continue
        parts.append(f"{element} {count}")
    if not parts:
        return ""
    return "Atoms " + ", ".join(parts) + "."


def _complexity_rows(record: Mapping[str, object]) -> list[str]:
    rows: list[str] = []
    entropy = _as_float(record.get("sequence_entropy_bits"))
    if entropy is not None and entropy >= 0:
        shown = _num(entropy)
        word = "bit" if shown == "1" else "bits"
        rows.append(f"Sequence entropy {shown} {word}.")
    residue = record.get("most_common_residue")
    share = _as_float(record.get("most_common_fraction"))
    if (
        isinstance(residue, str)
        and len(residue) == 1
        and residue.isalpha()
        and residue.isupper()
        and share is not None
        and 0.0 <= share <= 1.0
    ):
        rows.append(f"Most common residue {residue}, share {_num(share)}.")
    distinct = record.get("distinct_residues")
    if isinstance(distinct, int) and not isinstance(distinct, bool) and distinct > 0:
        rows.append(f"Distinct residues {distinct}.")
    return rows


def _transmembrane_sentence(record: Mapping[str, object]) -> str:
    count = record.get("transmembrane_count")
    if isinstance(count, bool) or not isinstance(count, int) or count < 0:
        return ""
    if count == 0:
        return "Kyte-Doolittle span 0."
    details: list[str] = []
    spans = record.get("transmembrane_spans")
    if isinstance(spans, list):
        for span in spans:
            if not isinstance(span, dict):
                continue
            start = span.get("residue_start")
            end = span.get("residue_end")
            hydropathy = _as_float(span.get("hydropathy"))
            if isinstance(start, bool) or not isinstance(start, int) or start < 1:
                continue
            if isinstance(end, bool) or not isinstance(end, int) or end < start or hydropathy is None:
                continue
            details.append(f"Residues {start}-{end}, hydropathy {_num(hydropathy)}")
    if details:
        return f"Kyte-Doolittle span {count}. " + ". ".join(details) + "."
    return f"Kyte-Doolittle span {count}."


def _aggrescan_sentence(record: Mapping[str, object]) -> str:
    """AGGRESCAN normalized sum. A score that is not that method stays off the page."""
    found = record.get("aggrescan")
    if not isinstance(found, Mapping) or found.get("method") != "aggrescan_2007":
        return ""
    score = _as_float(found.get("na4vss"))
    count = found.get("hotspot_count")
    if score is None or isinstance(count, bool) or not isinstance(count, int) or count < 0:
        return ""
    sentence = f"AGGRESCAN normalized sum {_num(score)}. Hot spots {count}."
    if count == 0:
        return sentence
    details: list[str] = []
    spans = found.get("hotspots")
    if isinstance(spans, list):
        for span in spans:
            if not isinstance(span, dict):
                continue
            start = span.get("residue_start")
            end = span.get("residue_end")
            if isinstance(start, bool) or not isinstance(start, int) or start < 1:
                continue
            if isinstance(end, bool) or not isinstance(end, int) or end < start:
                continue
            details.append(f"Residues {start}-{end}")
    if details:
        return f"{sentence} " + ". ".join(details) + "."
    return sentence


def _whole(value: object) -> int | None:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        return None
    return value


def _oligo_rows(record: Mapping[str, object]) -> list[str]:
    length = record.get("length")
    rows: list[str] = []
    if isinstance(length, int) and not isinstance(length, bool) and length > 0:
        rows.append(f"Length {length} nucleotides.")
    fraction = _as_float(record.get("gc_fraction"))
    if fraction is not None and 0.0 <= fraction <= 1.0:
        rows.append(f"GC fraction {_num(fraction)}.")
    for row in (
        _cpg_sentence(record),
        _run_sentence("Longest G run", record.get("longest_g_run"), record.get("g_run_start")),
    ):
        if row:
            rows.append(row)
    if not rows:
        return []
    rows.append("These counts are a report. No pass band applies to them.")
    return rows


def _ligand_rows(record: Mapping[str, object]) -> list[str]:
    if record.get("composition") == "ambiguous":
        count = record.get("component_count")
        if isinstance(count, int) and not isinstance(count, bool) and count > 1:
            return [
                f"The structure names {count} non-polymer components. No single formula weight is reported.",
                "No pass band applies to this report.",
            ]
        return ["No single formula weight is reported.", "No pass band applies to this report."]
    weight = _as_float(record.get("formula_weight"))
    if weight is None:
        return []
    name = component_label(record.get("component_id"))
    origin = ""
    if record.get("formula_weight_source") == "iupac_conventional":
        origin = ", from the chemical formula"
    if name is None:
        lead = f"Formula weight {_num(weight)}{origin}."
    else:
        lead = f"Formula weight {_num(weight)} for {name}{origin}."
    return [lead, "No pass band applies to the formula weight."]


def _triage_motif(label: str, record: Mapping[str, object], prefix: str) -> str:
    count = record.get(f"{prefix}_count")
    if isinstance(count, bool) or not isinstance(count, int):
        return ""
    if count == 0:
        return f"{label} 0."
    sites = record.get(f"{prefix}_sites")
    details: list[str] = []
    if isinstance(sites, list):
        for site in sites:
            if not isinstance(site, dict):
                continue
            residue = site.get("residue")
            motif = site.get("motif")
            if isinstance(residue, bool) or not isinstance(residue, int) or residue < 1:
                continue
            if not isinstance(motif, str) or motif not in TRIAGE_MOTIFS:
                continue
            details.append(f"Residue {residue}, motif {motif}")
    if details:
        return f"{label} {count}. " + ". ".join(details) + "."
    return f"{label} {count}."


def _glutamine_sentence(record: Mapping[str, object]) -> str:
    flag = record.get("n_terminal_glutamine")
    if flag is True:
        return "N-terminal glutamine is present."
    if flag is False:
        return "N-terminal glutamine is absent."
    return ""


def _nonstandard_sentence(record: Mapping[str, object]) -> str:
    count = record.get("nonstandard_count")
    if isinstance(count, bool) or not isinstance(count, int):
        return ""
    if count == 0:
        return "Nonstandard residue 0."
    numbers = _positive_labels(record.get("nonstandard_residues"))
    if not numbers:
        return f"Nonstandard residue {count}."
    word = "Residue" if len(numbers) == 1 else "Residues"
    return f"Nonstandard residue {count}. {word} {', '.join(numbers)}."


def _run_sentence(label: str, length: object, start: object, *, residue: str | None = None) -> str:
    if isinstance(length, bool) or not isinstance(length, int):
        return ""
    if isinstance(start, bool) or not isinstance(start, int) or start < 1:
        if residue is None:
            return f"{label} {length}."
        return f"{label} {length}, residue {residue}."
    if residue is None:
        return f"{label} {length}, starting at residue {start}."
    return f"{label} {length}, residue {residue}, starting at residue {start}."


def _cpg_sentence(record: Mapping[str, object]) -> str:
    count = record.get("cpg_count")
    if isinstance(count, bool) or not isinstance(count, int):
        return ""
    if count == 0:
        return "CpG 0."
    numbers = _positive_labels(record.get("cpg_positions"))
    if not numbers:
        return f"CpG {count}."
    word = "Residue" if len(numbers) == 1 else "Residues"
    return f"CpG {count}. {word} {', '.join(numbers)}."


def _positive_labels(raw: object) -> list[str]:
    if not isinstance(raw, list):
        return []
    labels: list[str] = []
    for item in raw:
        if isinstance(item, bool) or not isinstance(item, int) or item < 1:
            continue
        labels.append(str(item))
    return labels


def _one_letter(raw: object) -> str | None:
    if not isinstance(raw, str) or len(raw) != 1 or not raw.isalpha():
        return None
    return raw


def _chemical_lines(record: Mapping[str, object]) -> list[str]:
    """The chemical report, drawn beside the sequence gauges.

    An absent record draws nothing. Counts of zero stay on the page. The
    measured line is the place that names a hotspot only when its count is
    above zero.
    """
    if not record:
        return []
    rows = [
        row
        for row in (
            _motif_sentence("Deamidation", record, "deamidation"),
            _motif_sentence("Isomerization", record, "isomerization"),
            _motif_sentence("N-glycosylation sequon", record, "glycosylation"),
            _oxidation_sentence(record),
            _free_cysteine_sentence(record),
            _charge_sentence(record),
        )
        if row
    ]
    if not rows:
        return []
    rows.append("These counts are a report. No pass band applies to them.")
    items = "".join(f"<li>{_esc(row)}</li>" for row in rows)
    return ["<h4>Chemical liability</h4>", f'<ul class="plain-metrics">{items}</ul>']


def _motif_sentence(label: str, record: Mapping[str, object], prefix: str) -> str:
    count = record.get(f"{prefix}_count")
    if isinstance(count, bool) or not isinstance(count, int):
        return ""
    if count == 0:
        return f"{label} 0."
    sites = record.get(f"{prefix}_sites")
    details: list[str] = []
    if isinstance(sites, list):
        for site in sites:
            if not isinstance(site, dict):
                continue
            residue = site.get("residue")
            motif = site.get("motif")
            if isinstance(residue, bool) or not isinstance(residue, int):
                continue
            if not isinstance(motif, str) or motif not in MOTIF_NAMES:
                continue
            details.append(f"Residue {residue}, motif {motif}")
    if details:
        return f"{label} {count}. " + ". ".join(details) + "."
    return f"{label} {count}."


def _number_text(raw: object) -> list[str]:
    if not isinstance(raw, list):
        return []
    return [str(item) for item in raw if isinstance(item, int) and not isinstance(item, bool)]


def _oxidation_sentence(record: Mapping[str, object]) -> str:
    parts = (
        _residue_sentence("Methionine", record, "methionine"),
        _residue_sentence("Tryptophan", record, "tryptophan"),
    )
    return " ".join(part for part in parts if part)


def _residue_sentence(label: str, record: Mapping[str, object], prefix: str) -> str:
    count = record.get(f"{prefix}_count")
    if isinstance(count, bool) or not isinstance(count, int):
        return ""
    if count == 0:
        return f"{label} 0."
    numbers = _number_text(record.get(f"{prefix}_residues"))
    if not numbers:
        return f"{label} {count}."
    word = "Residue" if len(numbers) == 1 else "Residues"
    return f"{label} {count}. {word} {', '.join(numbers)}."


def _free_cysteine_sentence(record: Mapping[str, object]) -> str:
    if record.get("free_cysteine") == "untested":
        return "Free cysteine was not counted. The structure file does not name disulfide partners."
    count = record.get("free_cysteine_count")
    if isinstance(count, bool) or not isinstance(count, int):
        return ""
    if count == 0:
        return "Free cysteine 0."
    numbers = _number_text(record.get("free_cysteine_residues"))
    if not numbers:
        return f"Free cysteine {count}."
    word = "Residue" if len(numbers) == 1 else "Residues"
    return f"Free cysteine {count}. {word} {', '.join(numbers)}."


def _charge_sentence(record: Mapping[str, object]) -> str:
    point = _as_float(record.get("isoelectric_point"))
    charge = _as_float(record.get("net_charge_ph74"))
    if point is None or charge is None:
        return ""
    return (
        f"Isoelectric point {_num(point)}. Net charge at pH 7.4 is {_num(charge)}. " "The pKa set is Bjellqvist 1994."
    )


def _flag_sentence(label: str, value: object) -> str:
    if value is True:
        return f"{label}: passed."
    if value is False:
        return f"{label}: failed."
    return ""


def _ppi_sentence(screen: Mapping[str, object]) -> str:
    value = screen.get("ppi_pass")
    blocker = screen.get("ppi_blocker")
    if value is True:
        return "PPI pass: passed."
    if value is False:
        return "PPI pass: failed."
    if isinstance(blocker, str) and blocker:
        said = _BLOCKERS.get(blocker)
        if said is not None:
            return said
        text = blocker.replace("_", " ")
        return text if text.endswith(".") else f"{text}."
    return ""


def _contact_sentence(value: float | None) -> str:
    if value is None:
        return ""
    if value > 0:
        return f"Contact surface {_num(value)}. Above 0 means the design touches the target. Higher is more contact."
    return "Contact surface 0. The design has no measured contact with the target."


def _clash_sentence(value: float | None) -> str:
    if value is None:
        return ""
    return f"Clash fraction {_num(value)}. Lower is the favorable side. 0 means no counted clash."


def _sample_rows(screen: Mapping[str, object]) -> list[tuple[str, float | None, float | None, object]]:
    """Each stored design: its name, instability, GRAVY, and its sequence verdict."""
    samples = screen.get("samples")
    if not isinstance(samples, list):
        return []
    rows: list[tuple[str, float | None, float | None, object]] = []
    for item in samples:
        if not isinstance(item, dict):
            continue
        name = item.get("example_id")
        label = name if isinstance(name, str) and name else "design"
        rows.append(
            (
                label,
                _as_float(item.get("instability_index")),
                _as_float(item.get("gravy")),
                item.get("sequence_pass"),
            )
        )
    return rows


def _coevolution_detail(record: Mapping[str, object]) -> list[str]:
    """The transfer note stored beside the UniRef50 count."""
    lines: list[str] = []
    signal = record.get("coevolution_signal")
    blocker = record.get("coevolution_blocker")
    if not blocker and isinstance(signal, str) and signal in COEVOLUTION_SENTENCES:
        lines.append(COEVOLUTION_SENTENCES[signal])
        lines.append(HUMAN_TOXICITY_SCOPE)
        lines.append("This note is stored beside the UniRef50 count.")
        # Inside the branch, because the count is how many rows agreed on THIS
        # note. Printed outside it, a table refused for naming two different
        # notes still opened with "The same note is on 2 rows." -- a sentence
        # the three below it go on to deny.
        rows = record.get("coevolution_rows")
        if isinstance(rows, int) and not isinstance(rows, bool) and rows > 1:
            lines.append(f"The same note is on {rows} rows.")
    lines.extend(_named_ids("Other species named", record.get("coevolution_species")))
    named = record.get("coevolution_signals")
    if isinstance(named, list):
        sentences = [
            COEVOLUTION_SENTENCES[item] for item in named if isinstance(item, str) and item in COEVOLUTION_SENTENCES
        ]
        if sentences:
            lines.append("The rows name: " + " ".join(sentences))
    if isinstance(blocker, str) and blocker:
        said = _BLOCKERS.get(blocker, blocker.replace("_", " "))
        action = _ACTIONS.get(blocker, "")
        lines.append(f"{said} {action}".strip())
        if record.get("human_toxicity_state") == "untested" and blocker != "coevolution_not_configured":
            lines.append(HUMAN_TOXICITY_SCOPE)
    return lines


def _named_ids(caption: str, value: object) -> list[str]:
    if not isinstance(value, list):
        return []
    names = [str(item) for item in value if isinstance(item, str) and item]
    if not names:
        return []
    shown = names[:_SAMPLE_CAP]
    text = f"{caption}: {', '.join(shown)}"
    if len(names) > _SAMPLE_CAP:
        text = f"{text}, and {len(names) - _SAMPLE_CAP} more"
    return [text + "."]


def _dict(value: object) -> dict[str, object]:
    return dict(value) if isinstance(value, dict) else {}


def _as_float(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, int | float):
        return None
    number = float(value)
    if not math.isfinite(number):
        return None
    return number


def _num(value: float) -> str:
    if float(value).is_integer():
        return str(int(value))
    return f"{value:.4f}".rstrip("0").rstrip(".")


def _clip(name: str, limit: int = 24) -> str:
    """A row label short enough for the chart's name column."""
    return name if len(name) <= limit else name[: limit - 1] + "…"


def _anchor(x: float, left: float, width: float) -> str:
    """Keep a chart label inside the drawing rather than centred off the edge."""
    if x < left + 24:
        return "start"
    if x > left + width - 24:
        return "end"
    return "middle"


def _bounds(
    value: float | None,
    vmin: float,
    vmax: float,
    cuts: Sequence[float] = (),
) -> tuple[float, float]:
    """Round scale ends, wide enough for the number and every cut.

    Round, because the ends are printed: a scale reading -1.08 to 1.08 is the
    padding talking, not the measurement. The ends step outward instead, so a
    value never sits exactly on the edge where its own label would be clipped.
    """
    lo, hi = vmin, vmax
    for number in (value, *cuts):
        if number is None:
            continue
        lo = min(lo, number)
        hi = max(hi, number)
    if hi <= lo:
        hi = lo + 1.0
    step = _nice_step((hi - lo) / 4.0)
    lo = math.floor(lo / step) * step
    hi = math.ceil(hi / step) * step
    if value is not None:
        if value >= hi:
            hi += step
        if value <= lo:
            lo -= step
    if hi <= lo:
        hi = lo + step
    return round(lo, 6), round(hi, 6)


def _nice_step(raw: float) -> float:
    """1, 2, 2.5 or 5 times a power of ten, at or above ``raw``."""
    if not math.isfinite(raw) or raw <= 0:
        return 1.0
    power = 10.0 ** math.floor(math.log10(raw))
    for multiple in (1.0, 2.0, 2.5, 5.0):
        if raw <= multiple * power:
            return multiple * power
    return 10.0 * power


def _frac(value: float, lo: float, hi: float) -> float:
    if hi <= lo:
        return 0.0
    return min(1.0, max(0.0, (value - lo) / (hi - lo)))


def _esc(value: object) -> str:
    return escape(str(value), quote=True)
