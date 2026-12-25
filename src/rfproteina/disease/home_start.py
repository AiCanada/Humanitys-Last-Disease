"""Start one Home-page execution for a saved run.

Proteina, each screen, and each binder refold have their own start. This module
names them and starts the one that was asked for. It does not probe whether a
screen is installed, and a test can replace the launcher so nothing is generated.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease.binder_refold_summary import METHODS as REFOLD_IDS
from rfproteina.disease.dispatch import local_job_token, start_local
from rfproteina.disease.shards import MODIFIED_EXPERIMENT, ORIGINAL_EXPERIMENT, model_overrides

if TYPE_CHECKING:
    from rfproteina.disease.validation_checks import ValidationCheck

_SPEC_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,80}\.yaml\Z")
_CKPT_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,120}\Z")
_SPEC_LIMIT = 1_000_000
_REFOLDS = frozenset(REFOLD_IDS)
_MODELS = {"original": "Original RFD4", "modified": "Modified Low Toxic"}
_DESIGNS = (
    ("refine", "Refine geometry"),
    ("diversify", "Diversify variants"),
    ("sequence", "Redesign sequence and side chains"),
)
_RESULTS = (
    ("results-fasta", "Binder only to FASTA Proteina"),
    ("results-af3", "Prepare binder for AlphaFold 3 Server"),
    ("results-af2", "Retrieve AlphaFold 2 model"),
    ("results-af3-import", "Retrieve AlphaFold 3 model"),
    ("results-combined-fasta", "Replicate the combined structure"),
    ("results-af3c-prepare", "Prepare the combined structure for AlphaFold 3 Server"),
    ("results-af2c", "Retrieve AlphaFold 2 model of the complex"),
    ("results-af3c", "Retrieve AlphaFold 3 model of the complex"),
    ("results-human-propose", "Propose what not to bind to"),
    ("results-human-compare", "Compare the output against what not to bind to"),
    ("results-dynamics-run", "Generate an ensemble and measure it"),
    ("results-dynamics-draw", "Draw the ensemble"),
)
_DESIGN_IDS = {key for key, _label in _DESIGNS}
_RESULT_IDS = {key for key, _label in _RESULTS}
_STRUCTURE_LIMIT = 12_000_000
_PAYLOAD_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,80}\Z")
_MODIFIED_UNAVAILABLE = (
    "Modified Low Toxic needs a checkpoint file, so Original RFD4 is the model this page can generate with."
)
_SECRET_MARKS = ("sk-", "xai-", "hf_", "ghp_", "github_pat_", "nvapi-", "AKIA")
_DID_NOT_START = "That did not start."


@dataclass(frozen=True)
class StartReceipt:
    """What the page can say about one start.

    ``state`` is ``running``, ``finished``, or ``failed``. ``job`` is present
    only for a local child this process can still report on. The sentence names
    no folder from this machine.
    """

    sentence: str
    state: str
    job: str | None = None


def offerings() -> dict[str, object]:
    """Proteina, every screen, and every refold, as labels only."""
    # Loading the optional tools is unnecessary while the desktop server starts.
    from rfproteina.disease.screen_selection import METHODS

    screens = []
    refolds = []
    for method in METHODS:
        group = refolds if method.key in _REFOLDS else screens
        group.append({"id": method.key, "label": method.label})
    return {
        "proteina": {"id": "proteina", "label": "Proteina"},
        "designs": [{"id": key, "label": label} for key, label in _DESIGNS],
        "screens": screens,
        "refolds": refolds,
        "results": [{"id": key, "label": label} for key, label in _RESULTS],
        "validation": [{"id": check.key, "label": check.label} for check in _validation_checks()],
    }


def usable_checkpoint(path: Path | None) -> Path | None:
    """A regular checkpoint file Home may generate with, or None.

    The returned path is for the launcher. Callers that speak to the page use
    :func:`checkpoint_choices`, which names the file and not its folder.
    """
    if path is None:
        return None
    candidate = Path(path)
    if _CKPT_NAME.fullmatch(candidate.name) is None or candidate.is_symlink() or not candidate.is_file():
        return None
    try:
        resolved = candidate.resolve()
    except OSError:
        return None
    if resolved.name != candidate.name or resolved.is_symlink() or not resolved.is_file():
        return None
    return resolved


def checkpoint_choices(modified: Path | None) -> dict[str, object]:
    """Original RFD4 and Modified Low Toxic, without a folder from this machine."""
    ready = usable_checkpoint(modified)
    note = f"Modified Low Toxic uses {ready.name}." if ready is not None else _MODIFIED_UNAVAILABLE
    return {
        "selected": "original",
        "note": note,
        "choices": [
            {"id": "original", "label": _MODELS["original"], "available": True},
            {"id": "modified", "label": _MODELS["modified"], "available": ready is not None},
        ],
    }


def start_proteina(
    run: Path,
    *,
    model: str = "original",
    modified_ckpt: Path | None = None,
    generations: int | None = None,
) -> StartReceipt:
    """Start generation from the one condition spec in ``run``.

    ``model`` is ``original`` or ``modified``. ``generations`` is the generation
    page's count, one positive whole number of designs for that structure.
    The new samples go to ``home-proteina`` inside that run. The reply names
    that folder, the model, and the process, not a path on this machine.
    ``running`` means a child was accepted. A launch error is ``failed`` and
    carries no token.
    """
    if model not in _MODELS:
        raise ValueError("Choose Original RFD4 or Modified Low Toxic.")
    if generations is not None and (type(generations) is not int or generations < 1):
        raise ValueError("Generations per structure must be a positive whole number.")
    chosen = usable_checkpoint(modified_ckpt) if model == "modified" else None
    if model == "modified" and chosen is None:
        raise ValueError(_MODIFIED_UNAVAILABLE)
    spec = _condition_spec(run)
    overrides = model_overrides(chosen)
    expected = MODIFIED_EXPERIMENT if model == "modified" else ORIGINAL_EXPERIMENT
    if f"inference_experiment={expected}" not in overrides:
        raise ValueError(
            _MODIFIED_UNAVAILABLE if model == "modified" else "Choose Original RFD4 or Modified Low Toxic."
        )
    if generations is not None:
        overrides = [*overrides, f"num_replicates={generations}"]
    argv = [
        "rfd4-generate",
        *overrides,
        f"inputs={spec.name}",
        "out_dir=home-proteina",
        "+disease.host=local",
    ]
    command = _public_command(argv)
    count = f"{generations} generations per structure with " if generations is not None else ""
    preview = f"Proteina will generate {count}{_MODELS[model]} from the condition spec in the selected run."
    failed, pid = _launch(argv, spec.parent)
    if failed is not None:
        return failed
    return StartReceipt(
        f"{preview} Proteina started, process {pid}. "
        f"Output goes to home-proteina in that run. Command: {command}",
        "running",
        local_job_token(argv, spec.parent),
    )


def _validation_checks() -> tuple[ValidationCheck, ...]:
    from rfproteina.disease.validation_checks import CHECKS

    return CHECKS


def plan_for(run: Path) -> dict[str, object]:
    """Which screens and validation checks apply to this saved run.

    Reasons that would carry a folder from this machine are left out.
    """
    folder = _run_dir(run)
    return {"screens": _screen_plan(folder), "refolds": _refold_plan(folder), "validation": _validation_plan(folder)}


def start_design(run: Path, mode: str, *, model: str = "original", modified_ckpt: Path | None = None) -> StartReceipt:
    """Start refine, diversify, or in-model sequence redesign for one generated structure."""
    if mode not in _DESIGN_IDS:
        raise ValueError("Choose refine, diversify, or sequence.")
    if model not in _MODELS:
        raise ValueError("Choose Original RFD4 or Modified Low Toxic.")
    folder = _run_dir(run)
    chain, path = _one_generated_structure(folder)
    try:
        data = path.read_bytes()
    except OSError:
        raise ValueError("That generated structure could not be read.") from None
    if len(data) > _STRUCTURE_LIMIT:
        raise ValueError("That structure is too large to start from here.")
    from rfproteina.disease.results_compare import looks_like_pdb

    if looks_like_pdb(data.decode("utf-8-sig", errors="replace")):
        raise ValueError("Proteina reads mmCIF. This source is PDB.")
    if mode == "sequence":
        from rfproteina.disease.design_spec import prepare_edited_inverse_fold

        destination = path.parent / "edited-inverse-fold"
        sentence, command = prepare_edited_inverse_fold(data, destination, designed_chain=chain)
    else:
        from rfproteina.disease.design_spec import prepare_partial_diffusion

        destination = path.parent / "post-design"
        sentence, command = prepare_partial_diffusion(data, destination, mode=mode, designed_chain=chain)
    argv = _with_checkpoint(command.split(), model, modified_ckpt)
    public = _public_command(argv)
    failed, pid = _launch(argv, destination)
    if failed is not None:
        return failed
    return StartReceipt(
        f"{sentence} Proteina started, process {pid}. Command: {public}",
        "running",
        local_job_token(argv, destination),
    )


def start_results(run: Path, action: str) -> StartReceipt:
    """Run one results-page action on the saved run and keep any text inside it."""
    if action not in _RESULT_IDS:
        raise ValueError("Choose a listed results action.")
    folder = _run_dir(run)
    catalog, reader = _structure_catalog(folder)
    from rfproteina.disease.results_actions import perform

    try:
        done = perform(action, catalog, reader, (), directories=(folder,))
    except (OSError, ValueError):
        raise ValueError("That action did not start.") from None
    sentence = _public_reason(done.sentence) or "That action finished."
    name = done.payload_name if _PAYLOAD_NAME.fullmatch(done.payload_name or "") else ""
    if done.payload and name:
        destination = folder / "home-results"
        if destination.is_symlink():
            raise ValueError("That action did not start.")
        try:
            destination.mkdir(exist_ok=True)
            target = destination / name
            if target.is_symlink() or target.resolve().parent != destination.resolve():
                raise ValueError("That action did not start.")
            target.write_text(done.payload, encoding="utf-8", newline="\n")
        except OSError:
            raise ValueError("That action did not start.") from None
        sentence = f"{sentence} The text is in home-results in that run."
    return _receipt(sentence)


def start_validation(run: Path, check: str) -> StartReceipt:
    """Run one output-file check and return a sentence without a folder."""
    labels = {item.key: item.label for item in _validation_checks()}
    if check not in labels:
        raise ValueError("Choose a listed validation check.")
    folder = _run_dir(run)
    from rfproteina.disease.validation_checks import run_validation_checks

    try:
        result = run_validation_checks((folder,), (check,), name_files=False)
    except ValueError as error:
        reason = _public_reason(str(error))
        detail = f" {reason}" if reason else ""
        raise ValueError(f"{labels[check]} did not start.{detail}") from None
    detail = _public_reason(result.get(check, ""))
    tail = f" {detail}" if detail else ""
    return _receipt(f"{labels[check]} finished.{tail}")


def start_screen(run: Path, method: str) -> StartReceipt:
    """Run one listed screen on ``run`` and say how it finished."""
    label = _listed(method, "screens")
    if label is None:
        raise ValueError("Choose a listed screen.")
    return _execute(run, method, label)


def start_refold(run: Path, method: str) -> StartReceipt:
    """Run one listed binder refold on ``run`` and say how it finished."""
    label = _listed(method, "refolds")
    if label is None:
        raise ValueError("Choose a listed refold.")
    return _execute(run, method, label)


def _listed(method: str, group: str) -> str | None:
    rows = offerings()[group]
    if not isinstance(rows, list):
        return None
    for row in rows:
        if row["id"] == method:
            return str(row["label"])
    return None


def _execute(run: Path, method: str, label: str) -> StartReceipt:
    folder = _run_dir(run)
    from rfproteina.disease import catalogue_history
    from rfproteina.disease.screen_panel import run as run_methods

    try:
        results = run_methods(folder, None, "explicit", (method,))
    except (OSError, RuntimeError, ValueError):
        raise ValueError(f"{label} did not start.") from None
    if method in catalogue_history.NATIVE_METHODS:
        try:
            catalogue_history.save(folder, None, results)
        except (OSError, ValueError):
            return _receipt(_outcome(label, results) + " The screening receipt could not be saved.")
    return _receipt(_outcome(label, results))


def _outcome(label: str, results: object) -> str:
    if not isinstance(results, list) or len(results) != 1 or not isinstance(results[0], dict):
        return f"{label} did not start."
    row = results[0]
    status = row.get("status")
    if type(status) is not str or not status.isidentifier():
        status = "untested"
    reason = _public_reason(row.get("reason"))
    if status == "inapplicable":
        detail = f" {reason}" if reason else ""
        return f"{label} was not started.{detail}"
    if reason and status in {"untested", "failed"}:
        return f"{label} finished as {status}. {reason}"
    message = f"{label} finished with status {status}."
    if row.get("id") == "bond_angle":
        from rfproteina.disease.bond_angle_screen import CALIBRATION_METHOD
        from rfproteina.disease.screen_decisions import validated

        decisions = [item["decision"] for item in validated(row.get("candidate_decisions"))
                     if item.get("endpoint") == CALIBRATION_METHOD]
        if decisions:
            message += (f" Calibrated geometry recorded {decisions.count('pass')} passing, "
                        f"{decisions.count('fail')} failing, {decisions.count('undecided')} unresolved.")
    return message


def _screen_plan(folder: Path) -> list[dict[str, object]]:
    return _choice_plan(folder, screens=True)


def _refold_plan(folder: Path) -> list[dict[str, object]]:
    return _choice_plan(folder, screens=False)


def _choice_plan(folder: Path, *, screens: bool) -> list[dict[str, object]]:
    from rfproteina.disease.screen_panel import choices_for

    try:
        choices = choices_for(folder, None)
    except (OSError, ValueError):
        return []
    rows = []
    for choice in choices:
        key = choice.method.key
        if (key not in _REFOLDS) != screens:
            continue
        rows.append(
            {
                "id": key,
                "installed": bool(choice.installed),
                "applicable": bool(choice.applicable),
                "recommended": bool(choice.recommended and choice.installed and choice.applicable),
                "reason": _public_reason(choice.reason),
            }
        )
    return rows


def _validation_plan(folder: Path) -> list[dict[str, object]]:
    from rfproteina.disease.validation_checks import plan_validation_checks

    try:
        choices = plan_validation_checks((folder,))
    except (OSError, ValueError):
        return []
    return [
        {
            "id": choice.key,
            "installed": bool(choice.installed),
            "recommended": bool(choice.recommended and choice.installed),
            "reason": _public_reason(choice.reason),
        }
        for choice in choices
    ]


def _with_checkpoint(argv: list[str], model: str, modified_ckpt: Path | None) -> list[str]:
    if model == "original":
        return argv
    chosen = usable_checkpoint(modified_ckpt)
    if chosen is None:
        raise ValueError(_MODIFIED_UNAVAILABLE)
    overrides = model_overrides(chosen)
    if f"inference_experiment={MODIFIED_EXPERIMENT}" not in overrides:
        raise ValueError(_MODIFIED_UNAVAILABLE)
    rest = [token for token in argv[1:] if not token.startswith("inference_experiment=")]
    return [argv[0], *overrides, *rest]


def _one_generated_structure(folder: Path) -> tuple[str, Path]:
    from rfproteina.disease.screen import designed_chain, sample_cifs

    try:
        chain = designed_chain(folder)
        samples = {name: path for name, path in sample_cifs(folder).items() if _inside(folder, path)}
    except (OSError, ValueError):
        chain, samples = "", {}
    if not chain:
        raise ValueError("Refinement needs one binder chain.")
    if len(samples) != 1:
        raise ValueError("Refinement starts from one generated structure, and this run does not have exactly one.")
    return chain, next(iter(samples.values()))


def _structure_catalog(folder: Path) -> tuple[list[dict[str, object]], object]:
    from rfproteina.disease.screen import designed_chain, sample_cifs

    try:
        chain = designed_chain(folder)
        samples = sample_cifs(folder)
    except (OSError, ValueError):
        chain, samples = "", {}
    blobs: dict[str, bytes] = {}
    catalog: list[dict[str, object]] = []
    chains = [chain] if chain else []
    for name, path in samples.items():
        if not _inside(folder, path):
            continue
        try:
            if path.stat().st_size > _STRUCTURE_LIMIT:
                continue
            blobs[name] = path.read_bytes()
        except OSError:
            continue
        catalog.append({"sample": name, "complex_token": name, "binder_chains": chains})

    def reader(token: str) -> bytes | None:
        return blobs.get(token)

    return catalog, reader


def _inside(folder: Path, path: Path) -> bool:
    if path.is_symlink():
        return False
    try:
        resolved = path.resolve()
    except OSError:
        return False
    return resolved.is_file() and folder.resolve() in resolved.parents


def _launch(argv: list[str], cwd: Path) -> tuple[StartReceipt | None, int]:
    """A failure receipt, or ``None`` and the accepted process id."""
    try:
        pid = start_local(argv, cwd=cwd)
    except OSError as error:
        return StartReceipt(_launch_failure(error), "failed"), 0
    return None, pid


def _launch_failure(error: OSError) -> str:
    """A fixed launch failure. A path or a key-shaped detail is left out."""
    detail = _public_reason(error.strerror or "")
    if not detail or any(mark in detail for mark in _SECRET_MARKS):
        return _DID_NOT_START
    return f"{_DID_NOT_START} {detail}"


def _receipt(sentence: str) -> StartReceipt:
    """A finished action, or a failure when the sentence says the work did not run or failed."""
    failed = (
        " did not start." in sentence
        or " was not started." in sentence
        or " finished as failed." in sentence
        or sentence.endswith(" finished as failed")
    )
    return StartReceipt(sentence, "failed" if failed else "finished")


def _public_command(argv: list[str]) -> str:
    """The launch line with any token that could carry a folder removed."""
    return " ".join(token for token in argv if not any(mark in token for mark in ("\\", "/", ":")))


def _public_reason(value: object) -> str:
    """A short explanation that cannot carry a path from this machine."""
    if type(value) is not str:
        return ""
    text = " ".join(value.split())
    if not text or len(text) > 180 or any(mark in text for mark in ("\\", "/", ":")):
        return ""
    return text


def _run_dir(run: Path) -> Path:
    folder = Path(run).resolve()
    if not folder.is_dir():
        raise ValueError("Select a saved run.")
    return folder


def _condition_spec(run: Path) -> Path:
    folder = _run_dir(run)
    found: list[Path] = []
    for path in folder.iterdir():
        if path.is_symlink() or not path.is_file() or _SPEC_NAME.fullmatch(path.name) is None:
            continue
        try:
            if path.stat().st_size > _SPEC_LIMIT or path.resolve().parent != folder:
                continue
        except OSError:
            continue
        found.append(path)
    if len(found) != 1:
        raise ValueError("Proteina needs one condition spec in the selected run.")
    return found[0]
