"""Read one snapshot of existing run outputs for a generation report."""

from __future__ import annotations

import hashlib
import json
import re
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease.archive_redaction import digest_matches
from rfproteina.disease.binder_refold_summary import METHODS, from_screen
from rfproteina.disease.generation_report_locale import tr
from rfproteina.disease.generation_run_status import generation_run_status
from rfproteina.disease.generation_screen_results import ScreenReading, native_history_readings, screen_readings
from rfproteina.disease.provenance import NOT_RECORDED
from rfproteina.disease.publish import scrub_for_upload
from rfproteina.disease.screen import job_file_for_directory, read_screen, sample_cifs
from rfproteina.disease.structures import StructureOption

if TYPE_CHECKING:
    from rfproteina.disease.generation_report_structures import StructurePanel


@dataclass(frozen=True)
class RunInput:
    directory: Path | None
    option: StructureOption | None = None
    returncode: int | None = None
    planned: int | None = None
    screen_status: str | None = None


@dataclass(frozen=True)
class RefoldReport:
    """The selected cohort only. Each method has pass, fail and untested counts."""

    passed: int
    failed: int
    unresolved: int
    votes: dict[str, tuple[int, int, int]]
    sample_votes: dict[str, dict[str, str]] = field(default_factory=dict)


@dataclass(frozen=True)
class RunReport:
    """Generated counts readable files. Screened counts matching saved sample rows."""

    target: str
    entry_id: str
    chain: str
    status: str
    planned: int | None
    generated: int
    unreadable: int
    missing: int | None
    screened: int
    refolds: RefoldReport | None
    methods: tuple[str, ...]
    notes: tuple[str, ...]
    counts_available: bool = True
    readings: tuple[ScreenReading, ...] = ()
    screen_call: str = ""
    hit_count: int | None = None
    untested_count: int | None = None
    structures: tuple[StructurePanel, ...] = field(default=(), repr=False)
    hotspot_conditioned: bool | None = None


@dataclass(frozen=True)
class GenerationReport:
    disease: str
    runs: tuple[RunReport, ...]


def _identifier(value: object) -> str:
    """Exclude paths, credentials and free-form fields from identifier columns."""
    if isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9_.-]{1,80}", value) and scrub_for_upload(value) == value:
        return value
    return ""


def _metadata(path: Path | None) -> dict:
    if path is None or path.is_symlink() or not path.is_file():
        return {}
    try:
        value = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, ValueError, RecursionError):
        return {}
    return value if isinstance(value, dict) else {}


def _current_traces(directory: Path) -> Iterator[dict]:
    """Ignore traces for other outputs left in a reused directory."""
    files = None
    for path in (directory / "research_traces").glob("*.json"):
        trace = _metadata(path)
        if not trace:
            continue
        if files is None:
            try:
                files = {name: p.relative_to(directory).as_posix() for name, p in sample_cifs(directory).items()}
            except (OSError, ValueError):
                return
        name = trace.get("example_id")
        saved_path = trace.get("structure_file")
        if name in (None, "", NOT_RECORDED):
            if saved_path not in (None, "", NOT_RECORDED):
                if saved_path not in files.values():
                    continue
            elif files and path.stem not in files:
                continue
        elif not isinstance(name, str) or name not in files or saved_path not in (None, "", NOT_RECORDED, files[name]):
            continue
        yield trace


def _identity(run: RunInput) -> tuple[str, str, str]:
    if option := run.option:
        if option.source == "upload":
            return "Local upload", "", ""
        return _identifier(option.accession), _identifier(option.entry_id), _identifier(option.chain)
    directory = run.directory
    if directory is None:
        return "", "", ""
    archive = _metadata(directory / "generation.json")
    target = _identifier(archive.get("target_id"))
    entry, chain = _identifier(archive.get("entry_id")), _identifier(archive.get("chain"))
    if not target:
        target = _identifier(_metadata(job_file_for_directory(directory)).get("target_id"))
    # Older uploads used the same filename stem for both identifiers, sometimes without a trace.
    if target and target == entry:
        return "Unverified local identifier", "", ""
    # Never construct a hybrid label from unrelated targets, entries or chains.
    identities = set()
    for trace in _current_traces(directory):
        structure, selected = trace.get("target_structure"), trace.get("selected_target")
        if not isinstance(structure, dict):
            continue
        if structure.get("source") == "upload":
            return "Local upload", "", ""
        if not isinstance(selected, dict):
            continue
        accession = _identifier(selected.get("accession"))
        traced_entry = _identifier(structure.get("entry_id"))
        if accession and accession == traced_entry:
            return "Unverified local identifier", "", ""
        identities.add((accession, traced_entry, _identifier(structure.get("chain"))))
    if len(identities) == 1:
        accession, traced_entry, traced_chain = identities.pop()
        if target in ("", accession) and entry in ("", traced_entry) and chain in ("", traced_chain):
            return accession, traced_entry, traced_chain
    return target, entry, chain


def _refolds(result: Mapping[str, object] | None, sample_order: tuple[str, ...]) -> RefoldReport | None:
    # Use the same verified, selection-aware votes as the offline refold summary.
    # Aggregate screen calls and unrelated pass flags cannot supply votes.
    if not result or not result["samples"]:
        return None
    votes = {}
    for method in METHODS:
        tally = Counter(sample["votes"][method] for sample in result["samples"])
        votes[method] = (tally["pass"], tally["fail"], tally["untested"])
    counts = result["counts"]
    by_id = {
        row["example_id"]: {
            method: "unverified" if row.get("reasons", {}).get(method) == "design_identity_unverified" else vote
            for method, vote in row["votes"].items()
        }
        for row in result["samples"]
    }
    per_sample = {f"Sample {i}": by_id[name] for i, name in enumerate(sample_order, 1) if name in by_id}
    return RefoldReport(counts["pass"], counts["fail"], counts["unresolved"], votes, per_sample)


def _scored_rows(selection: object, summary: Mapping | None) -> dict[str, dict[str, Mapping]]:
    """Index only individual rows accepted by this screen's existing refold summary."""
    if not summary or not isinstance(selection, Mapping):
        return {}
    reports = selection.get("structure_measurements")
    if not isinstance(reports, Mapping):
        return {}
    votes = {row["example_id"]: row["votes"] for row in summary["samples"]}
    result: dict[str, dict[str, Mapping]] = {}
    for method in METHODS:
        report = reports.get(method)
        if not isinstance(report, Mapping) or not isinstance(report.get("samples"), list):
            continue
        for row in report["samples"]:
            name = row.get("example_id") if isinstance(row, Mapping) else None
            if isinstance(name, str) and votes.get(name, {}).get(method) in ("pass", "fail"):
                result.setdefault(name, {})[method] = row
    return result


def _checked_screen(
    directory: Path,
    saved: Mapping,
    sample_order: tuple[str, ...],
    panels: tuple[StructurePanel, ...],
    scored_rows: Mapping[str, Mapping[str, Mapping]],
) -> Mapping:
    """Withhold mismatched observations throughout the report, without altering the saved screen."""
    from rfproteina.utils.metrics_files import file_sha256

    illustrated = {panel.label: panel.scores for panel in panels}
    rejected: dict[str, set[str]] = {}
    files = None
    for index, name in enumerate(sample_order, 1):
        rows = scored_rows.get(name)
        if not rows:
            continue
        scores = illustrated.get(f"Sample {index}")
        if scores is not None:
            # The illustration reader already checked both the file bytes and the chain assignments.
            invalid = rows.keys() - scores.keys()
        else:
            # Some saved files have no printable view. Their method records still need a matching digest.
            try:
                if files is None:
                    files = sample_cifs(directory)
                digest = file_sha256(files[name]) if name in files else None
            except (OSError, ValueError):
                digest = None
            invalid = {
                method
                for method, row in rows.items()
                if digest is None or not digest_matches(directory, files[name], row["design_sha256"], digest)
            }
        for method in invalid:
            rejected.setdefault(method, set()).add(name)
    if not rejected:
        return saved

    selection = saved["method_selection"]
    reports = dict(selection["structure_measurements"])
    for method, names in rejected.items():
        samples = []
        for row in reports[method]["samples"]:
            name = row.get("example_id") if isinstance(row, Mapping) else None
            if isinstance(name, str) and name in names:
                row = {"example_id": name, "method": method, "blocker": "design_identity_unverified"}
            samples.append(row)
        # Stored method totals also contain the rejected rows. Retain only the per-sample evidence.
        reports[method] = {"method": method, "samples": samples, "status": "partial", "unverified": len(names)}
    return {**saved, "method_selection": {**selection, "structure_measurements": reports}}


def _screen_stamp(path: Path) -> tuple[int, ...] | None:
    try:
        stat = path.stat()
    except FileNotFoundError:
        return None
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _saved_conditioning(directory: Path) -> bool | None:
    """Require a consistent saved instruction for every design in this run.

    Contact in a resulting structure cannot establish how the run was requested.
    Do not infer the comparison group from a folder name or an absent setting.
    """
    from rfproteina.disease.trace import _spec_fields, _spec_path

    try:
        path = _spec_path(directory)
        if path is None or path.is_symlink():
            return None
        raw = path.read_bytes()
        hotspot = _spec_fields(raw.decode("utf-8-sig"))[1]
        digest = hashlib.sha256(raw).hexdigest()
        files = {key: p.relative_to(directory).as_posix() for key, p in sample_cifs(directory).items()}
    except (OSError, ValueError):
        return None
    if not files or hotspot in ("", NOT_RECORDED):
        return None
    seen = set()
    for trace in (directory / "research_traces").glob("*.json"):
        data = _metadata(trace)
        sample = data.get("example_id")
        if not isinstance(sample, str) or sample not in files:
            continue
        params = data.get("design_parameters")
        if (
            sample in seen
            or data.get("structure_file") != files[sample]
            or not isinstance(params, dict)
            or params.get("spec_digest") != digest[:16]
            or params.get("hotspot") != hotspot
        ):
            return None
        seen.add(sample)
    if seen != files.keys():
        return None
    job = _metadata(job_file_for_directory(directory))
    selection = job.get("hotspot_selection")
    if selection is not None and not isinstance(selection, dict):
        return None
    if hotspot == "not_set":
        if "hotspot_conditioning" in job or (selection is not None and selection.get("mode") != "none"):
            return None
        return False
    if (
        selection
        and selection.get("mode") in ("manual", "selected")
        and selection.get("generation_spec_sha256") == digest
        and job.get("hotspot_conditioning")
    ):
        return True
    return None


def _run_report(run: RunInput) -> RunReport:
    identity = _identity(run)
    status = "unknown" if run.returncode is None else "completed" if run.returncode == 0 else "failed"
    directory = run.directory
    if directory is None or not directory.is_dir():
        note = tr("No local output found.", "Aucun fichier de sortie trouvé sur cet ordinateur.")
        return RunReport(*identity, status, run.planned, 0, 0, run.planned, 0, None, (), (note,))
    screen_path = directory / "screen.json"
    try:
        before = _screen_stamp(screen_path)
        snapshot = generation_run_status(directory, expected=run.planned)
    except (OSError, ValueError, RecursionError):
        return RunReport(
            *identity,
            status,
            run.planned,
            0,
            0,
            None,
            0,
            None,
            (),
            (
                tr(
                    "Output counts unavailable. Run metadata was unreadable, inconsistent or changed during the scan.",
                    "Décompte non disponible. Les métadonnées de l\u2019exécution étaient illisibles ou incohérentes, "
                    "ou ont changé pendant l\u2019analyse.",
                ),
            ),
            counts_available=False,
        )
    generation, screening = snapshot["generation"], snapshot["screening"]
    notes = []
    readings = ()
    screen_call = ""
    sample_order = ()
    scored_rows = {}
    accepted = summary = None
    legacy = False
    hits = untested_count = None
    plan, missing = snapshot["requested_designs"], generation["missing"]
    exclude_screen = status == "failed" or run.screen_status in ("failed", "skipped")
    methods: tuple[str, ...] = ()
    refolds = None
    screened = screening["matched"]
    if run.screen_status in ("failed", "skipped"):
        screened = 0
        notes.append(
            tr(
                f"Screening {run.screen_status}. Previous screening results were excluded.",
                ("Échec du criblage." if run.screen_status == "failed" else "Criblage omis.")
                + " Les résultats des criblages précédents ont été exclus.",
            )
        )
    elif status == "failed":
        screened = 0
        notes.append(
            tr(
                "Request failed. Existing screen results cannot be attributed to this attempt.",
                "Échec de la demande. Les résultats de criblage existants ne peuvent pas être attribués à cet essai.",
            )
        )
    elif screening["report"] not in ("per_sample", "legacy"):
        record = {"missing": "absent", "invalid": "non valide"}.get(screening["report"], screening["report"])
        notes.append(
            tr(
                f"Per-sample screening unavailable. Screen record is {screening['report']}.",
                f"Criblage par échantillon non disponible. Le dossier de criblage est {record}.",
            )
        )
    else:
        try:
            saved = read_screen(directory)
            if before != _screen_stamp(screen_path):
                saved = None
                screened = 0
        except (OSError, ValueError, RecursionError):
            saved = None
            screened = 0
        legacy = screening["report"] == "legacy"
        if not saved or (
            not legacy and (not isinstance(saved.get("samples"), list) or len(saved["samples"]) != screened)
        ):
            notes.append(
                tr(
                    "Screen records could not all be matched to readable outputs. Refold totals withheld.",
                    "Il n\u2019a pas été possible d\u2019associer toutes les "
                    "fiches de criblage à des fichiers de sortie lisibles. "
                    "Les totaux de repliement ne sont pas présentés.",
                )
            )
            if screening["stale"]:
                notes.append(
                    tr(
                        "A saved file checksum did not match. Use the original run folder to verify the screen.",
                        "Une somme de contrôle ne correspond pas à la valeur enregistrée. "
                        "Vérifiez le criblage dans le dossier d\u2019origine de l\u2019exécution.",
                    )
                )
        elif saved.get("job_mismatch"):
            screened = 0
            notes.append(
                tr(
                    "Screen and job metadata disagree. Refold totals withheld.",
                    "Les métadonnées du criblage et de la tâche divergent. "
                    "Les totaux de repliement ne sont pas présentés.",
                )
            )
        else:
            selection = saved.get("method_selection")
            selected = selection.get("selected") if isinstance(selection, dict) else None
            if isinstance(selected, list):
                methods = tuple(dict.fromkeys(name for value in selected if (name := _identifier(value))))
            if call := _identifier(saved.get("call")):
                screen_call = call
                notes.append(f"Saved screen call was {call}.")
            if isinstance(hit_list := saved.get("hits"), list):
                hits = len(hit_list)
            if isinstance(untested := saved.get("untested"), list):
                untested_count = len(untested)
                if untested_count:
                    noun = "axis" if untested_count == 1 else "axes"
                    notes.append(f"{untested_count} screening {noun} remained untested.")
            if legacy:
                notes.append(
                    tr(
                        "Saved aggregate only. Individual results cannot be matched to designs.",
                        "Seul le résultat global est enregistré. Impossible "
                        "d\u2019associer les résultats individuels aux conceptions.",
                    )
                )
            else:
                sample_order = tuple(row["example_id"] for row in saved["samples"])
            summary = None if legacy else from_screen(saved)
            scored_rows = _scored_rows(selection, summary)
            accepted = saved
    if accepted is None and snapshot["requested_source"] == "screen_snapshot":
        plan = missing = None
    elif extra := generation["extra"]:
        notes.append(
            tr(f"Found {extra} additional outputs outside the plan.", f"Fichiers de sortie hors plan\u00a0: {extra}.")
        )
        if missing:
            notes.append(
                tr(
                    "The planned-attempt rate is unavailable because some outputs fall outside the plan.",
                    "Le taux relatif aux essais prévus n\u2019est pas disponible, "
                    "car certains fichiers ne figurent pas au plan.",
                )
            )
    panels = ()
    conditioned = None
    if generation["readable"] and status != "failed":
        from rfproteina.disease.generation_report_structures import structure_panels

        panels = structure_panels(directory, identity[1], identity[2], sample_order, scored_rows=scored_rows)
        screen_consistent = exclude_screen or (not screening["stale"] and not screening["duplicate_ids"])
        if screen_consistent and not generation["unreadable"]:
            conditioned = _saved_conditioning(directory)
        if len(panels) < generation["readable"]:
            notes.append(
                tr(
                    f"Structure views available for {len(panels)} of {generation['readable']} readable files. "
                    "Some files lack usable coordinates or chain assignments.",
                    f"Fichiers lisibles avec vue de la structure\u00a0: {len(panels)} sur {generation['readable']}. "
                    "Il manque des coordonnées utilisables ou des attributions de chaînes dans certains fichiers.",
                )
            )
    if accepted is not None:
        if scored_rows:
            checked = _checked_screen(directory, accepted, sample_order, panels, scored_rows)
            if checked is not accepted:
                notes.append(
                    tr(
                        "Refold results were withheld where the file or chain assignments did not match.",
                        "Les résultats de repliement ne sont pas présentés lorsque les fichiers ou les attributions "
                        "de chaînes ne correspondent pas.",
                    )
                )
                accepted = checked
                summary = from_screen(accepted)
        refolds = _refolds(summary, sample_order)
        readings = screen_readings(accepted, summary, legacy=legacy)
    if not exclude_screen and generation["readable"]:
        readings += native_history_readings(directory, sample_order)
    return RunReport(
        *identity,
        status,
        plan,
        generation["readable"],
        generation["empty"] + generation["unreadable"],
        missing,
        screened,
        refolds,
        methods,
        tuple(notes),
        readings=readings,
        screen_call=screen_call,
        hit_count=hits,
        untested_count=untested_count,
        structures=panels,
        hotspot_conditioned=conditioned,
    )


def _saved_study(directory: Path | None) -> str | None:
    """Use confirmed metadata only. Never print a search query or directory name."""
    if directory is None:
        return None
    name = _metadata(directory / "generation.json").get("disease_name")
    if isinstance(name, str) and name.strip():
        return name.strip()
    names = set()
    for trace in _current_traces(directory):
        info = trace.get("disease_input")
        if isinstance(info, dict) and isinstance(name := info.get("confirmed_name"), str) and name.strip():
            names.add(name.strip())
    return names.pop() if len(names) == 1 else None


def generation_report_title(disease: str | None, studies: Iterable[str | None]) -> str:
    """Use the same redacted study title in the generation report and its handoff."""
    if disease is None:
        names = set(studies)
        disease = (
            names.pop()
            if len(names) == 1 and None not in names
            else tr("Saved generation runs", "Exécutions de génération enregistrées")
        )
    name = " ".join(scrub_for_upload(disease).split())
    # A slash between phrases or study abbreviations can be punctuation.
    # Ignore it only for the path check, keeping the supplied title intact.
    checked = re.sub(r"(?<=\S) / (?=\S)", " ", name)
    checked = re.sub(r"(?<![\w.-])[A-Z][A-Z0-9]*/[A-Z][A-Z0-9]*(?![\w.-])", "", checked)
    if not name or "/" in checked or "\\" in name or "<home>" in name or "[redacted]" in name:
        name = tr("Local study", "Étude locale")
    return name


def build_generation_report(disease: str | None, runs: Iterable[RunInput]) -> GenerationReport:
    """Keep every request in caller order, including failed requests with no files."""
    if disease is None:
        runs = tuple(runs)
    name = generation_report_title(disease, (_saved_study(run.directory) for run in runs))
    return GenerationReport(name, tuple(_run_report(run) for run in runs))
