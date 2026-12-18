"""Report the campaign's two-of-three criterion on one snapshot of refold measurements."""

from __future__ import annotations

import math
import re
from collections import defaultdict
from collections.abc import Iterable, Mapping

METHODS = ("esmfold2", "boltz2_msa", "opendde")
CAMPAIGN_CRITERIA = {
    "ipsae_min": (">=", 0.5, "dimensionless"),
    "iptm": (">=", 0.5, "dimensionless"),
    "target_aligned_binder_ca_rmsd": ("<", 2.2, "Å"),
}
_SHA256 = re.compile(r"[0-9a-fA-F]{64}")
_Fingerprint = tuple[str, str, tuple[str, ...]]


def format_counts(passed: int, failed: int, unresolved: int) -> str:
    """Show the pass rate among all designs in the displayed selection."""
    total = passed + failed + unresolved
    if not total:
        return "No designs with recorded identifiers."
    return f"{passed}/{total} passed ({passed / total:.1%}), {failed} failed, {unresolved} unresolved."


def campaign_thresholds(metrics: object) -> bool | None:
    """Return a verdict only when all three campaign measurements are valid."""
    if not isinstance(metrics, Mapping):
        return None
    ipsae = metrics.get("ipsae_min")
    iptm = metrics.get("iptm")
    pose = metrics.get("target_aligned_binder_ca_rmsd")
    if any(type(value) not in (int, float) for value in (ipsae, iptm, pose)):
        return None
    if not (0 <= ipsae <= 1 and 0 <= iptm <= 1 and 0 <= pose < math.inf):
        return None
    return (
        ipsae >= CAMPAIGN_CRITERIA["ipsae_min"][1]
        and iptm >= CAMPAIGN_CRITERIA["iptm"][1]
        and pose < CAMPAIGN_CRITERIA["target_aligned_binder_ca_rmsd"][1]
    )


def _fingerprint(row: Mapping) -> _Fingerprint | None:
    digest = row.get("design_sha256")
    binder = row.get("binder_chain")
    targets = row.get("target_chains")
    if not isinstance(digest, str) or not _SHA256.fullmatch(digest):
        return None
    if not isinstance(binder, str) or not binder.strip() or binder in {".", "?"}:
        return None
    if not isinstance(targets, list | tuple) or not targets:
        return None
    if any(not isinstance(t, str) or not t.strip() or t in {".", "?", binder} for t in targets):
        return None
    if len(set(targets)) != len(targets):
        return None
    return digest.lower(), binder, tuple(sorted(targets))


def _reason(value: object, fallback: str) -> str:
    return value if isinstance(value, str) and value.strip() else fallback


def _method_vote(method: str, rows: list[Mapping], missing: str) -> tuple[str, str]:
    if not rows:
        return "untested", missing
    if len(rows) != 1:
        return "untested", "duplicate_candidate_results"
    row = rows[0]
    if row.get("method") != method:
        return "untested", "method_identity_mismatch"
    if row.get("status") != "scored" or row.get("blocker"):
        return "untested", _reason(row.get("blocker"), "method_untested")
    if _fingerprint(row) is None:
        return "untested", "design_identity_unverified"
    verdict = campaign_thresholds(row.get("metrics"))
    if verdict is None:
        return "untested", "invalid_campaign_metrics"
    if row.get("meets_campaign_thresholds") is not verdict:
        return "untested", "campaign_verdict_unverified"
    return ("pass" if verdict else "fail"), ""


def summarize(measurements: Mapping[str, object], *, candidates: Iterable[str] | None = None) -> dict | None:
    """Count one vote per method and candidate in a single run and screening selection.

    A supplied candidate list defines the cohort, including candidates lacking results.
    Otherwise the candidate IDs come from the method reports present in the snapshot.
    """
    if not isinstance(measurements, Mapping) or not any(method in measurements for method in METHODS):
        return None
    by_name: dict[str, dict[str, list[Mapping]]] = defaultdict(lambda: defaultdict(list))
    missing = dict.fromkeys(METHODS, "method_report_absent")
    for method in METHODS:
        if method not in measurements:
            continue
        report = measurements[method]
        if not isinstance(report, Mapping) or report.get("method") != method or not isinstance(
            report.get("samples"), list
        ):
            missing[method] = "invalid_method_report"
            continue
        missing[method] = _reason(report.get("blocker"), "candidate_result_absent")
        for row in report["samples"]:
            name = row.get("example_id") if isinstance(row, Mapping) else None
            if isinstance(name, str) and name.strip():
                by_name[name][method].append(row)

    cohort = by_name if candidates is None else candidates
    names = sorted({name for name in cohort if isinstance(name, str) and name.strip()})
    counts = {"pass": 0, "fail": 0, "unresolved": 0}
    samples = []
    for name in names:
        groups = by_name[name]
        identities = {
            fingerprint
            for method, rows in groups.items()
            for row in rows
            if row.get("method") == method and row.get("status") == "scored" and not row.get("blocker")
            and (fingerprint := _fingerprint(row)) is not None
        }
        votes = {}
        reasons = {}
        for method in METHODS:
            vote, reason = _method_vote(method, groups.get(method, []), missing[method])
            if len(identities) > 1 and vote != "untested":
                vote, reason = "untested", "conflicting_design_identity"
            votes[method] = vote
            if reason:
                reasons[method] = reason
        passed = sum(vote == "pass" for vote in votes.values())
        failed = sum(vote == "fail" for vote in votes.values())
        status = "pass" if passed >= 2 else "fail" if failed >= 2 else "unresolved"
        sample = {"example_id": name, "status": status, "votes": votes, "pass_votes": passed, "fail_votes": failed}
        if reasons:
            sample["reasons"] = reasons
        if len(identities) > 1:
            sample["blocker"] = "conflicting_design_identity"
        samples.append(sample)
        counts[status] += 1
    return {"counts": counts, "samples": samples}


def from_screen(screen: Mapping[str, object]) -> dict | None:
    """Reconstruct the result from a finished screen's observations and selected scope."""
    selection = screen.get("method_selection")
    if not isinstance(selection, Mapping):
        return None
    structures = selection.get("structure_measurements")
    reports = dict(structures) if isinstance(structures, Mapping) else {}
    selected = selection.get("selected")
    if "selected" in selection:
        if not isinstance(selected, list):
            return None
        skipped = selection.get("skipped")
        reports = {key: reports[key] for key in METHODS if key in selected and key in reports}
        for key in METHODS:
            if key not in selected:
                continue
            reason = skipped.get(key) if isinstance(skipped, Mapping) else None
            if reason or key not in reports:
                reports[key] = {"method": key, "samples": [], "blocker": _reason(reason, "method_report_absent")}
    names = None
    if "samples" in screen:
        samples = screen["samples"]
        if not isinstance(samples, list):
            return None
        names = {
            row["example_id"] for row in samples if isinstance(row, Mapping) and isinstance(row.get("example_id"), str)
        }
    if "candidate_id" in selection:
        name = selection["candidate_id"]
        if not isinstance(name, str) or not name.strip():
            return None
        names = {name} if names is None else names.intersection({name})
    return summarize(reports, candidates=names)
