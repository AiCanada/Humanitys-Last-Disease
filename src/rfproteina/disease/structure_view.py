"""Interactive protein ribbons and atomic views of a finished design.

The disease view is the chain whose sequence the condition spec fixed, taken from
the structure that was designed against. The second view is that chain with the
generated binder. The third is the binder on its own. The atomic view shows every
atom in the chosen chains. Nothing here is a measurement, and a picture of a design is
not a cure.
"""

from __future__ import annotations

import json
import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from html import escape
from pathlib import Path

import yaml

from rfproteina.disease.design_spec import _atom_site_rows, cif_text
from rfproteina.disease.logs import log
from rfproteina.disease.screen import base_name, designed_chain, sample_cifs
from rfproteina.disease.secondary_structure import (
    ATOMIC_DETAIL_LEGEND,
    SECONDARY_STRUCTURE_LEGEND,
    SECONDARY_STRUCTURE_NAVIGATOR,
    SECONDARY_STRUCTURE_SCRIPT,
    pdb_view_cif,
)

_SELECT_CHAIN = re.compile(r"""sel\(\s*['"]([A-Za-z0-9]+)(?:/|['"])""")
_MISSING = frozenset({".", "?"})
_SPEC_WALK = 8
_VIEWER_PATH = Path(__file__).resolve().parents[3] / "website" / "vendor" / "3Dmol-min.js"
_VIEWER_BYTES: bytes | None = None
_EDITOR_DIR = _VIEWER_PATH.parents[2] / "game-ui"
_EDITOR_MODULES = (
    "locale", "structure-model", "structure-templates", "structure-io", "structure-lighting",
    "mp4", "structure-export", "structure-studio", "structure-view", "structure-canvas",
    "structure-recovery", "structure-editor",
)


def editor_asset(path: str) -> tuple[bytes, str] | None:
    """Use the same desktop editor in standalone Results and the Game UI."""
    try:
        if path == "/viewer/structure-editor.js":
            scripts = ((_EDITOR_DIR / f"{key}.js").read_bytes() for key in _EDITOR_MODULES)
            return b"\n;\n".join(scripts), "application/javascript"
        if path == "/viewer/structure-editor.css":
            return (_EDITOR_DIR / "structure-editor.css").read_bytes(), "text/css"
        if path == "/viewer/structure-editor.fr-CA.json":
            # Reuse the shared captions without shipping the rest of the
            # desktop's menus and workflow prompts in standalone Results.
            locales = _EDITOR_DIR / "locales"
            phrases = json.loads((locales / "structure-editor.fr-CA.json").read_text(encoding="utf-8"))
            editor = "\n".join(
                (_EDITOR_DIR / name).read_text(encoding="utf-8")
                for name in ("structure-editor.js", "structure-recovery.js", "structure-studio.js", "structure-view.js")
            )
            captions = {"Home", "Helix", "Coil", "Chain", "Chains", "Disease", "Binder", "This run", "Retrieved model"}
            for section in ("shell", "forms", "viewer", "workspace"):
                common = json.loads((locales / f"{section}.fr-CA.json").read_text(encoding="utf-8"))
                # In addition to editor controls, the viewer uses dynamic
                # captions for hover readouts and labels inside WebGL.
                phrases.update({
                    k: v for k, v in common.items()
                    if section == "viewer" or k in captions or f'"{k}"' in editor
                })
            return json.dumps(phrases).encode(), "application/json"
    except OSError:
        return None
    return None


@dataclass(frozen=True)
class StructureTrio:
    """One generated sample and the two files the three views are drawn from."""

    sample: str
    title: str
    disease_file: Path
    disease_chains: tuple[str, ...]
    complex_file: Path
    target_chains: tuple[str, ...]
    binder_chains: tuple[str, ...]


def structure_trios(output_dir: Path, *, entry_id: str, chain: str) -> list[StructureTrio]:
    """The disease structure, the complex, and the binder for each generated sample.

    A sample whose file cannot be read is left out. The others are still shown.
    """
    samples = sample_cifs(output_dir)
    if not samples:
        return []
    spec = _spec_path(output_dir)
    fixed, disease_source = _fixed_labels(spec) if spec is not None else ([], None)
    try:
        designed = designed_chain(output_dir)
    except (OSError, ValueError):
        designed = ""
    title = _title(entry_id, chain)
    disease_labels, source_is_pdb = _label_chains(disease_source)
    disease_chains = _source_chains(disease_labels, fixed, source_is_pdb)
    trios: list[StructureTrio] = []
    for sample, path in samples.items():
        labels, _ = _label_chains(path)
        if not labels:
            log().warning("a generated structure could not be drawn")
            continue
        targets, binders = _split(labels, fixed, designed)
        if disease_source is not None and disease_chains:
            disease_file: Path = disease_source
            shown_disease = tuple(disease_chains)
        else:
            disease_file = path
            shown_disease = tuple(_source_chains(labels, targets, False))
        trios.append(
            StructureTrio(
                sample=sample,
                title=title,
                disease_file=disease_file,
                disease_chains=shown_disease,
                complex_file=path,
                target_chains=tuple(targets),
                binder_chains=tuple(binders),
            )
        )
    return trios


def catalog_entry(trio: StructureTrio, disease_token: str, complex_token: str) -> dict[str, object]:
    """The fields the page's viewer reads. Paths stay out of this record."""
    return {
        "sample": trio.sample,
        "title": trio.title,
        "disease_token": disease_token,
        "disease_chains": list(trio.disease_chains),
        "complex_token": complex_token,
        "target_chains": list(trio.target_chains),
        "binder_chains": list(trio.binder_chains),
        # Filled in later, by a results-page retrieval. Present and empty from
        # the start so the viewer has one shape to read rather than two, and so
        # an overlay with nothing in it says "no model retrieved yet" instead
        # of failing on a missing field.
        "af2_token": "",
        "af2_detail": "",
        "af3_token": "",
        "af3_detail": "",
        "af2c_token": "",
        "af2c_detail": "",
        "af3c_token": "",
        "af3c_detail": "",
    }


def render_structure_views(catalog: Sequence[dict[str, object]], *, cellgemma_token: str = "") -> str:
    """The three viewers, or nothing when this run has no generated structure."""
    if not catalog:
        return ""
    options: list[str] = []
    for index, item in enumerate(catalog):
        sample = str(item.get("sample", ""))
        title = str(item.get("title", ""))
        label = f"{sample} — {title}" if title else sample
        options.append(f'<option value="{index}">{escape(label)}</option>')
    picker = ""
    if len(catalog) > 1:
        picker = '<label class="atom-sample">Design ' f'<select id="atom-sample">{"".join(options)}</select></label>'
    cellgemma_link = ""
    if cellgemma_token:
        hidden = "" if catalog[0]["complex_token"] == cellgemma_token else " hidden"
        cellgemma_link = (
            f'<a id="atom-cellgemma-result" href="#screen-cellgemma-result" '
            f'data-structure-token="{escape(cellgemma_token)}"{hidden}>CellGemma result for this candidate</a>'
        )
    payload = json.dumps(list(catalog), ensure_ascii=True).replace("<", "\\u003c")
    return f"""<section class="atom-views">
<style>{_ATOM_STYLE}</style>
<h2>Structures</h2>
<p class="hint atom-view-help">Drag to rotate. Scroll to zoom. Click or tap to pin details, then tap again to clear.</p>
<p class="atom-missing" role="status" hidden>The 3D viewer did not load.</p>
<div class="atom-options">
<label class="atom-sample">Display
<select id="atom-representation"><option value="ribbons">Ribbons</option>
<option value="both" selected>Ribbons and atoms</option><option value="atoms">Atoms</option></select></label>
<label class="atom-sample">Color structures by
<select id="atom-color-mode"><option value="secondary">Protein secondary structure</option>
<option value="role" selected>Structure role</option></select></label>
{picker}
</div>
<p class="hint" data-role-colors>Gray carbon is the disease structure. Dark green carbon is the binder.
Orange carbon marks other atoms.</p>
<p class="atom-legend" data-role-colors><span><i class="swatch disease"></i>Disease</span>
<span><i class="swatch binder"></i>Binder</span>
<span><i class="swatch other"></i>Other</span></p>
<div data-secondary-colors hidden><p class="atom-legend">{SECONDARY_STRUCTURE_LEGEND}</p>
<p class="hint">Ligands, ions, and water use element colors. Inspect an atom for its component
or its protein secondary-structure code and assignment source.</p></div>
<p class="atom-title"></p>
<p class="atom-tools"><a href="#original-structure-folding">Folding tools</a>
{cellgemma_link}</p>
<div class="atom-grid">
{_figure("atom-disease", "Disease structure")}
{_figure("atom-complex", "Disease structure with binder")}
{_figure("atom-binder", "Binder")}
</div>
<h2>Retrieved AlphaFold models</h2>
<p class="hint">Each overlay draws a retrieved model over this run's own structure, in the
same frame. The line under each one says what was
compared, over how many residues, and where the model came from. An overlay stays empty
until a model has been retrieved for it.</p>
<p class="atom-legend" data-role-colors><span><i class="swatch retrieved"></i>Retrieved model</span>
<span><i class="swatch binder"></i>This run</span></p>
<p class="hint" data-secondary-colors hidden>Retrieved models are translucent. This run's structure is opaque.</p>
<div class="atom-grid">
{_figure("atom-af2", "AlphaFold 2 model with binder")}
{_figure("atom-af3", "AlphaFold 3 model with binder")}
</div>
<h2>Retrieved models of the combined structure</h2>
<p class="hint">The same two services asked the other question: whether the whole complex is
reproduced, not just the binder. Each detail line gives the fit over both chains, each chain
on its own, and -- the one that matters -- how far the binder sits from where it belongs once
the target is superposed.</p>
<div class="atom-grid">
{_figure("atom-af2c", "AlphaFold 2 model with the combined structure")}
{_figure("atom-af3c", "AlphaFold 3 model with the combined structure")}
</div>
<script type="application/json" id="atom-catalog">{payload}</script>
<script src="/viewer/3dmol.js"></script>
<link rel="stylesheet" href="/viewer/structure-editor.css">
<script src="/viewer/structure-editor.js"></script>
<script>{SECONDARY_STRUCTURE_SCRIPT}</script>
<script>{_VIEWER_SCRIPT}</script>
</section>
"""


def viewer_javascript() -> bytes | None:
    """The vendored 3Dmol build, or None when this checkout does not have it."""
    global _VIEWER_BYTES
    if _VIEWER_BYTES is not None:
        return _VIEWER_BYTES
    if not _VIEWER_PATH.is_file():
        return None
    try:
        _VIEWER_BYTES = _VIEWER_PATH.read_bytes()
    except OSError:
        return None
    return _VIEWER_BYTES


def _atom_preview(stage_id: str) -> str:
    if stage_id not in {"atom-disease", "atom-complex", "atom-binder"}:
        return ""
    # Coordinate validation belongs to Move atom, not to the enclosing results form.
    coordinates = "".join(
        f'<label>{axis.upper()} (Å)<input class="atom-{axis}" type="text" inputmode="decimal" '
        f'aria-describedby="{stage_id}-selection" aria-required="true" autocomplete="off" spellcheck="false" '
        'disabled></label>'
        for axis in "xyz"
    )
    binder_download = ""
    if stage_id == "atom-binder":
        binder_download = (
            '\n<button type="button" class="atom-download-binder" disabled>'
            "Download edited binder only</button>"
        )
    sequence = ""
    if stage_id in {"atom-complex", "atom-binder"}:
        sequence = """
<button type="button" class="atom-sequence" disabled>Sequence edited structure with Proteina</button>
<fieldset class="atom-refold" hidden>
<legend>Optional refold after the sequence</legend>
<label><input class="atom-refold-af3" type="checkbox"> Prepare an AlphaFold 3 request</label>
<label><input class="atom-refold-local" type="checkbox"> Prepare a local refold request</label>
<button type="button" class="atom-refold-prepare" disabled>Record selected refold</button>
<button type="button" class="atom-sequence-read" disabled>Read designed sequence</button>
</fieldset>"""
    return f"""<details class="atom-preview" hidden>
<summary aria-describedby="{stage_id}-caption">Edit atom preview <span class="atom-edits"></span></summary>
<label class="atom-browse">Atom in view
<input class="atom-index" type="range" min="0" max="0" step="1" value="0"
 aria-describedby="{stage_id}-caption" disabled>
<span class="atom-count" aria-hidden="true"></span></label>
<p id="{stage_id}-selection" class="atom-selection"></p>
<div class="atom-coordinates">{coordinates}</div>
<details class="atom-advanced">
<summary>Advanced tools</summary>
<p>Add one or more atoms. One line each: element name chain residue comp x y z.</p>
<textarea class="atom-add-list" rows="4" spellcheck="false" autocomplete="off"
 placeholder="C CB A 1 ALA 14.000 13.200 2.100"></textarea>
<div class="atom-coordinates">
<label>Copies<input class="atom-add-copies" type="number" min="1" max="24" value="3"></label>
<label>Step (Å)<input class="atom-add-step" type="text" inputmode="decimal" value="1.5"
 autocomplete="off" spellcheck="false"></label>
</div>
<div class="atom-tools">
<button type="button" class="atom-add-line" disabled>Line from pinned atom</button>
<button type="button" class="atom-add-listed">Add listed atoms</button>
<button type="button" class="atom-add-clear" disabled>Remove added atoms</button>
</div>
<p class="atom-added"></p>
</details>
<div class="atom-tools">
<button type="button" class="atom-apply" disabled>Move atom</button>
<button type="button" class="atom-undo" disabled>Undo</button>
<button type="button" class="atom-redo" disabled>Redo</button>
<button type="button" class="atom-discard" disabled>Discard edits</button>
<button type="button" class="atom-download" disabled>Download edited structure</button>{binder_download}
{sequence}
</div>
<p class="atom-feedback" role="status"></p>
<p>Download a copy of the full structure before switching designs or models.
Close the preview to see the original coordinates. Geometry is unchecked.</p>
</details>"""


def _post_design(stage_id: str) -> str:
    """Refinement commands for a binder that already exists. The disease view is not one."""
    if stage_id not in {"atom-complex", "atom-binder"}:
        return ""
    return """<fieldset class="atom-refine">
<legend>After this design</legend>
<p>Proteina can noise and denoise the binder while the target stays fixed, or redesign the binder sequence and its \
side chains in the same model. Each button starts that run on this machine.</p>
<button type="button" class="atom-refine-geometry" disabled>Refine geometry</button>
<button type="button" class="atom-diversify" disabled>Diversify variants</button>
<button type="button" class="atom-repack" disabled>Redesign sequence and side chains</button>
<p class="atom-refine-feedback" role="status"></p>
</fieldset>"""


def _figure(stage_id: str, caption: str) -> str:
    edit = ""
    if stage_id in {"atom-disease", "atom-complex", "atom-binder"}:
        edit = (
            f'<button type="button" class="atom-edit-structure" aria-describedby="{stage_id}-caption" '
            'disabled>Edit Structure</button>'
            '<small class="atom-preview-only" hidden>Preview only. Editing needs WebGL on the main canvas.</small>'
        )
    return (
        "<figure>"
        f'<figcaption id="{stage_id}-caption">{escape(caption)}</figcaption>'
        '<div class="atom-tools atom-summary"><p class="atom-detail"></p>'
        f'<button type="button" class="atom-atomic-detail" aria-describedby="{stage_id}-caption" '
        'title="Toggle the default atomic view" '
        'aria-pressed="false" hidden>Default</button></div>'
        '<div class="atom-models" hidden></div>'
        f'<div id="{stage_id}" class="atom-stage" role="img" aria-label="{escape(caption)}"></div>'
        f'<p class="atom-tools">{edit}'
        f'<button type="button" class="atom-reset" aria-describedby="{stage_id}-caption">Reset view</button>'
        f'<button type="button" class="atom-full" aria-describedby="{stage_id}-caption" hidden>Full screen</button></p>'
        '<div class="atom-inspection">'
        '<p class="atom-status" role="status"></p>'
        '<p class="atom-hover"></p>'
        f'<p class="atom-legend atom-atomic-legend" hidden>{ATOMIC_DETAIL_LEGEND}</p>'
        f"{SECONDARY_STRUCTURE_NAVIGATOR}"
        f"{_atom_preview(stage_id)}"
        "</div>"
        f"{_post_design(stage_id)}"
        "</figure>"
    )


def _title(entry_id: str, chain: str) -> str:
    entry = entry_id.strip()
    named = chain.strip()
    if entry and named:
        return f"{entry} chain {named}"
    return entry or named


def _spec_path(output_dir: Path) -> Path | None:
    names = [base_name(output_dir), output_dir.name]
    seen: set[Path] = set()
    for name in names:
        for candidate in (output_dir / f"{name}.yaml", output_dir.parent / f"{name}.yaml"):
            if candidate in seen:
                continue
            seen.add(candidate)
            if candidate.is_file():
                return candidate
    return None


def _fixed_labels(spec: Path) -> tuple[list[str], Path | None]:
    """Chains whose sequence is fixed, and the structure that was designed against."""
    try:
        payload = yaml.safe_load(spec.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, yaml.YAMLError):
        return [], None
    if not isinstance(payload, dict):
        return [], None
    binder = payload.get("binder")
    if not isinstance(binder, dict):
        return [], None
    raw_input = binder.get("input")
    source = _find_input(spec, raw_input) if isinstance(raw_input, str) else None
    conditions = binder.get("conditions")
    sequenced = conditions.get("C_SEQ") if isinstance(conditions, dict) else None
    rows: object = None
    if isinstance(sequenced, dict):
        for key in (True, "true", "True"):
            if key in sequenced:
                rows = sequenced[key]
                break
    chains: list[str] = []
    if isinstance(rows, list):
        for row in rows:
            if not isinstance(row, dict):
                continue
            select = row.get("select")
            if not isinstance(select, str):
                continue
            match = _SELECT_CHAIN.search(select)
            if match is None:
                continue
            chain = match.group(1)
            if chain not in chains:
                chains.append(chain)
    return chains, source


def _find_input(spec: Path, raw: str) -> Path | None:
    text = raw.strip()
    if not text:
        return None
    direct = Path(text)
    if direct.is_file():
        return direct
    current = spec.parent
    for _step in range(_SPEC_WALK):
        found = current / text
        if found.is_file():
            return found
        if current.parent == current:
            return None
        current = current.parent
    return None


@dataclass
class _DisplayChain:
    authors: set[str] = field(default_factory=set)
    has_ca: bool = False
    only_hetatm: bool = True


def _label_chains(path: Path | None) -> tuple[dict[str, _DisplayChain], bool]:
    """Read chains in display order from plain or compressed coordinates."""
    if path is None:
        return {}, False
    text = cif_text(path)
    if text is None:
        return {}, False
    try:
        display = pdb_view_cif(text)
    except ValueError:
        return {}, False
    seen: dict[str, _DisplayChain] = {}
    for row in _atom_site_rows(display):
        label = row.get("label_asym_id", "").strip()
        if not label or label in _MISSING:
            continue
        chain = seen.get(label)
        if chain is None:
            chain = seen[label] = _DisplayChain()
        author = row.get("auth_asym_id", "")
        if author and author not in _MISSING:
            chain.authors.add(author)
        het = row.get("group_PDB", "").upper() == "HETATM"
        chain.only_hetatm &= het
        if row.get("label_atom_id") == "CA" and (
            not het or (row.get("type_symbol", "").upper() == "C" and row.get("label_seq_id", "").isdecimal())
        ):
            chain.has_ca = True
    return seen, display != text


def _source_chains(chains: dict[str, _DisplayChain], fixed: Sequence[str], is_pdb: bool) -> list[str]:
    """Include HETATM subchains sharing the selected polymer's deposited author chain."""
    selected = []
    for name in fixed:
        if name in chains:
            selected.append(name)
        elif is_pdb:
            selected.extend(label for label, chain in chains.items() if chain.has_ca and name in chain.authors)
    authors = {author for label in selected if chains[label].has_ca for author in chains[label].authors}
    context = [
        label for label, chain in chains.items()
        if label not in selected and chain.only_hetatm and not chain.has_ca
        and len(chain.authors) == 1 and chain.authors <= authors
    ]
    return list(dict.fromkeys(selected + context))


def _split(labels: dict[str, _DisplayChain], fixed: list[str], designed: str) -> tuple[list[str], list[str]]:
    """Disease chains and binder chains. A chain without CA is left in the complex only."""
    polymers = [label for label, chain in labels.items() if chain.has_ca]
    present = set(polymers)
    targets = [label for label in fixed if label in present]
    matched = _match_label(polymers, designed)
    if targets:
        if matched and matched not in set(targets):
            return targets, [matched]
        binders = [label for label in polymers if label not in set(targets)]
        if matched and matched in binders and len(binders) > 1:
            binders = [matched]
        return targets, binders
    if matched:
        return [label for label in polymers if label != matched], [matched]
    return [], []


def _match_label(labels: Sequence[str], designed: str) -> str | None:
    """The label a metrics chain names. ``A_1`` is label ``A`` when that chain exists."""
    text = designed.strip()
    if text in labels:
        return text
    letter = text.split("_", 1)[0]
    if letter and letter != text and letter in labels:
        return letter
    return None


_ATOM_STYLE = """
.atom-views { margin: 0 0 18px; min-width: 0; overflow-wrap: anywhere; }
section.atom-views { container: previews / inline-size; }
.atom-views [hidden] { display: none; }
.atom-legend { display: flex; flex-wrap: wrap; gap: 14px; margin: 0 0 10px;
  font-size: 12px; color: #3d4a57; }
.atom-views [data-role-colors][hidden], .atom-views [data-secondary-colors][hidden] { display: none; }
.atom-legend i { display: inline-block; width: 0.75rem; height: 0.75rem;
  margin-right: 6px; border-radius: 2px; vertical-align: -1px; }
.swatch.disease { background: #a9a9a9; }
.swatch.binder { background: #006400; }
.swatch.other { background: #ffa500; }
.swatch.retrieved { background: #1f4fd8; }
.atom-title { margin: 0 0 8px; font-weight: 700; min-height: 1.2em; }
section.atom-views > .atom-title { display: inline; margin-inline-end: 1em; }
section.atom-views > .atom-tools { display: inline-flex; gap: 14px; max-width: 100%; margin-block: 4px; }
.atom-grid { display: grid; grid-template-columns: minmax(0, 1fr); column-gap: 16px; margin-top: 8px; }
.atom-grid figure { margin: 0; min-width: 0; }
section.atom-views .atom-grid figure + figure { border-block-start: var(--divider, 1px solid var(--line, #d5dee6));
  margin-block-start: var(--separation, 14px); padding-block-start: var(--separation, 14px); }
/* Match image rows when translated titles or model controls wrap. Empty
   slots collapse. Inspection controls below each image flow independently. */
@container previews (min-width: 550px) {
  .atom-grid:has(> figure:nth-child(2):last-child) {
    grid-template-columns: repeat(2, minmax(0, 1fr)); --divider: 0; --separation: 0;
  }
}
@container previews (min-width: 764px) {
  .atom-grid:has(> figure:nth-child(3)) {
    grid-template-columns: repeat(3, minmax(0, 1fr)); --divider: 0; --separation: 0;
  }
}
@supports (grid-template-rows: subgrid) {
  section.atom-views .atom-grid > figure:not(:fullscreen, [data-fill-window]):has(.atom-stage:not([hidden])) {
    display: grid; grid-row: span 7; grid-template: subgrid / minmax(0, 1fr); row-gap: 0; align-items: start;
  }
  .atom-grid .atom-summary { grid-row: 2; }
  .atom-grid .atom-models { grid-row: 3; }
  .atom-grid .atom-stage { grid-row: 4; }
  .atom-grid .atom-stage + .atom-tools { grid-row: 5; }
  .atom-grid .atom-inspection { grid-row: 6; }
  .atom-grid .atom-refine { grid-row: 7; }
}
.atom-grid figure:fullscreen { box-sizing: border-box; display: flex; flex-direction: column;
  padding: 16px; overflow: auto; background: #fff; color: #193449; }
.atom-grid figure:fullscreen .atom-stage { flex: 1 0 150px; height: auto; }
.atom-grid figcaption { font-weight: 700; line-height: 1.35; margin: 0 0 3px; text-wrap: pretty; }
.atom-detail { min-height: 1.2em; min-width: 0; overflow-wrap: anywhere; margin: 0; color: #52616e; font-size: 12px; }
.atom-stage { position: relative; overflow: hidden; touch-action: none; box-sizing: border-box;
  background: #fff; border: 1px solid #cbd9e4; border-radius: 10px; }
section.atom-views figure:not(:fullscreen, [data-fill-window]) .atom-stage {
  width: 100%; aspect-ratio: 1; max-height: clamp(250px, 58svh, 530px);
}
.atom-stage::after { content: ""; position: absolute; inset: 0; pointer-events: none;
  box-shadow: inset 0 0 38px rgb(25 61 88 / 6%); border-radius: inherit; }
.atom-tools { display: flex; flex-wrap: wrap; gap: 6px; margin: 8px 0; }
.atom-grid .atom-stage[hidden], .atom-grid .atom-stage[hidden] + .atom-tools { display: none; }
.atom-preview-only { flex-basis: 100%; }
.atom-missing { border-inline-start: 3px solid currentColor; padding-inline-start: 10px; }
.atom-views:has(.atom-missing:not([hidden])) :is(.atom-view-help, [data-role-colors], [data-secondary-colors],
  .atom-sample:has(#atom-representation, #atom-color-mode)) { display: none; }
.atom-tools.atom-summary { align-items: center; justify-content: space-between; margin: 0 0 6px; }
.atom-summary:has(.atom-detail:empty + button[hidden]), .atom-hover:empty { display: none; }
.atom-views [data-secondary-navigator] { display: grid; gap: 2px; margin-block: 8px; font-size: 12px; }
.atom-views [data-secondary-navigator][hidden] { display: none; }
.atom-views [data-secondary-navigator] label { display: flex; flex-wrap: wrap; gap: 6px; align-items: center; }
.atom-views [data-secondary-position] { flex: 1 1 7rem; width: 100%; min-width: 0; min-height: 24px; margin: 0;
  accent-color: var(--mint, #126891); }
.atom-views [data-secondary-value] { overflow-wrap: anywhere; color: #395367; }
.atom-models { display: flex; flex-wrap: wrap; gap: 0.35rem 0.7rem; margin: 0 0 0.5rem; }
.atom-models label { display: flex; align-items: center; gap: 0.4rem; flex-wrap: wrap; min-width: 0; }
.atom-views .atom-models select { min-width: 0; max-width: 12rem; }
.atom-models small { flex-basis: 100%; }
.atom-views .atom-tools button { margin: 0; min-height: 32px; padding: 5px 10px;
  border: 1px solid #c3d1de; border-radius: 6px;
  background: #f3f7fa; color: #203d53; font-size: 12px; font-weight: 600; cursor: pointer; }
.atom-views .atom-tools button:hover { background: #e4eef5; }
.atom-views .atom-stage + .atom-tools { align-items: center; margin: 8px 0 6px; }
.atom-views .atom-stage + .atom-tools button { flex: 1 1 auto; }
@container previews (max-width: 318px) {
  .atom-views .atom-stage + .atom-tools .atom-edit-structure { flex-basis: 100%; }
}
.atom-views .atom-tools .atom-edit-structure:enabled { background: #00685f; color: #fff; border-color: #00685f; }
.atom-views .atom-tools .atom-edit-structure:enabled:hover { background: #014941; }
.atom-views .atom-tools button:disabled { opacity: .65; cursor: default; }
.atom-views .atom-tools button[aria-pressed="true"] { color: white; background: #193449; border-color: #193449; }
.atom-views .atom-atomic-legend { font-size: 12px; }
.atom-views .atom-atomic-legend[hidden], .atom-views .atom-tools button[hidden] { display: none; }
.atom-views .atom-tools button:focus-visible { outline: 2px solid #0b6e4f; outline-offset: 2px; }
.atom-preview { border: 1px solid #cfdae4; border-radius: 8px; margin-block: 8px;
  padding: 8px 10px; font-size: 12px; color: #395367; background: #f7f9fb; }
.atom-preview summary { color: #145d76; cursor: pointer; font-weight: 700; min-height: 24px; line-height: 2; }
.atom-preview[open] { background: #f1faf9; border-color: #78b6ae; }
.atom-preview p { margin: 6px 0 0; overflow-wrap: anywhere; }
.atom-browse { display: flex; flex-wrap: wrap; gap: 6px; align-items: center; margin-top: 6px; }
.atom-browse input { flex: 1 1 6rem; min-width: 0; margin: 0; accent-color: #006457; }
.atom-count { font-variant-numeric: tabular-nums; }
.atom-edits, .atom-feedback { color: #006457; font-weight: 600; }
.atom-coordinates { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 6px; margin-top: 6px; }
.atom-coordinates label { display: grid; min-width: 0; }
.atom-coordinates input { width: 100%; box-sizing: border-box; min-width: 0; font-size: 14px; }
.atom-preview .atom-tools .atom-apply:enabled { background: #006457; border-color: #006457; color: white; }
.atom-preview .atom-tools button:disabled { opacity: 0.55; cursor: default; }
.atom-refine { min-width: 0; margin: 8px 0; padding: 8px; border: 1px solid #cfdae4; border-radius: 8px; }
.atom-refine p { margin: 6px 0 0; overflow-wrap: anywhere; }
.atom-refine button { margin: 6px 6px 0 0; }
.atom-refold { flex-basis: 100%; margin: 6px 0 0; padding: 8px; border: 1px solid #78b6ae; border-radius: 8px; }
.atom-refold label { display: block; font-weight: 600; }
.atom-status, .atom-hover { margin: 4px 0 0; color: #3d4a57; font-size: 12px; line-height: 1.45; }
.atom-inspection .atom-hover:not(:empty) { padding-inline-start: 8px;
  border-inline-start: 2px solid var(--mint, #00685f); }
section.atom-views figure:has(.atom-stage[hidden]) { align-self: start; grid-row: span 7;
  border-inline-start: 3px solid var(--line, #cbd9e4); padding-inline-start: 10px; }
.atom-options { display: flex; align-items: end; flex-wrap: wrap; gap: 10px 20px; margin: 0 0 12px; }
.atom-sample { display: grid; gap: 5px; min-width: 0; margin: 0; font-weight: 700; }
.atom-views select { width: auto; min-width: 0; max-width: 100%; margin: 0; }
"""

_VIEWER_SCRIPT = """
(function () {
  var node = document.getElementById("atom-catalog");
  var missing = document.querySelector(".atom-missing");
  if (!node || !window.$3Dmol) {
    if (missing) missing.hidden = false;
    document.querySelectorAll(".atom-stage").forEach(function (stage) { stage.hidden = true; });
    document.querySelectorAll(".atom-options select").forEach(function (field) { field.disabled = true; });
    return;
  }
  var catalog = JSON.parse(node.textContent || "[]");
  var picker = document.getElementById("atom-sample");
  var cellgemmaLink = document.getElementById("atom-cellgemma-result");
  var colorMode = document.getElementById("atom-color-mode");
  var representation = document.getElementById("atom-representation");
  var secondary = window.rfSecondaryStructure;
  var title = document.querySelector(".atom-title");
  var stages = {
    af2: document.getElementById("atom-af2"),
    af3: document.getElementById("atom-af3"),
    af2c: document.getElementById("atom-af2c"),
    af3c: document.getElementById("atom-af3c"),
    disease: document.getElementById("atom-disease"),
    complex: document.getElementById("atom-complex"),
    binder: document.getElementById("atom-binder")
  };
  var viewers = {};
  var navigators = {};
  var previews = {};
  var leaveWindow = {};
  var repaint = {};
  var scenes = {};
  var cache = {};
  var ticket = 0;
  cellgemmaLink?.addEventListener("click", function () {
    var receipt = document.querySelector("#screen-cellgemma-result > details");
    if (receipt) receipt.open = true;
  });
  function field(name, cls) {
    return stages[name].parentNode.querySelector(cls);
  }
  function atomicDetail(name) {
    return field(name, ".atom-atomic-detail").getAttribute("aria-pressed") === "true";
  }
  function viewerFor(name) {
    if (viewers[name]) return viewers[name];
    if (!stages[name]) return null;
    try {
      var options = {backgroundColor: "white", antialias: true};
      viewers[name] = window.StructureLighting ?
        window.StructureLighting.createViewer($3Dmol, stages[name], options, false) :
        $3Dmol.createViewer(stages[name], options);
      window.StructureView?.previewLighting(viewers[name], false, stages[name]);
    } catch (error) {
      if (missing && !Object.keys(viewers).length) {
        if (error.message === "3D graphics are unavailable in this browser.")
          missing.textContent = "WebGL is unavailable. This browser cannot display the 3D view.";
        missing.hidden = false;
        colorMode.disabled = representation.disabled = true;
      }
      return null;
    }
    return viewers[name];
  }
  // A missing alt id is ".". "*" keeps that atom in parsers that honor altLoc.
  // Text CIF leaves altLoc unset, and paint then falls back to the chain.
  function selection(chains) {
    var sel = {altLoc: ["", ".", "?", "A"]};
    if (chains && chains.length) sel.lchain = chains.length === 1 ? chains[0] : chains;
    return sel;
  }
  function appearance(atoms, scheme, retrieved) {
    var role = {colorscheme: scheme};
    var color = role;
    if (colorMode.value === "secondary") {
      color = {colorfunc: function (atom) {
        var assignment = secondary.get(atom);
        if (assignment) return assignment.color;
        var scheme = secondary.component(atom) ? {colorscheme: "Jmol"} : role;
        return $3Dmol.getColorFromStyle(atom, scheme).getHex();
      }};
      if (retrieved) color.opacity = 0.6;
    }
    var bonded = atoms.some(function (atom) { return atom.bonds && atom.bonds.length; });
    if (!bonded) return {sphere: Object.assign({scale: 0.75}, color)};
    return {
      stick: Object.assign({radius: 0.15}, color),
      sphere: Object.assign({scale: 0.25}, color)
    };
  }
  function paintAtoms(viewer, chains, scheme, model, retrieved) {
    var sel = retrieved ? {} : selection(chains);
    if (model) sel.model = model;
    var atoms = viewer.selectedAtoms(sel);
    if (!atoms.length) {
      delete sel.altLoc;
      atoms = viewer.selectedAtoms(sel);
    }
    if (!atoms.length) return null;
    viewer.setStyle(sel, appearance(atoms, scheme, retrieved));
    return {sel: sel, atoms: atoms};
  }
  function combined(layers) {
    var present = layers.filter(Boolean);
    if (present.length < 2) return present[0];
    var visible = new Set(present.flatMap(function (layer) { return layer.atoms; }));
    return {sel: {predicate: function (atom) { return visible.has(atom); }}, atoms: Array.from(visible)};
  }
  function paintComplex(viewer, item) {
    var base = paintAtoms(viewer, null, "orangeCarbon");
    if (!base) return null;
    return combined([
      base,
      item.target_chains.length && paintAtoms(viewer, item.target_chains, "darkgrayCarbon"),
      item.binder_chains.length && paintAtoms(viewer, item.binder_chains, "darkgreenCarbon")
    ]);
  }
  function clean(value, max) {
    return String(value == null ? "" : value).replace(/[^A-Za-z0-9_.-]/g, "").slice(0, max);
  }
  function nameAtom(atom) {
    var bits = [];
    var chain = clean(atom.lchain || atom.chain, 4);
    if (chain) bits.push("chain " + chain);
    var component = secondary.component(atom);
    var residue = component ? [component.name, component.number].filter(Boolean).join(" ") :
      (clean(atom.resn, 8) + " " + clean(atom.resi, 6)).trim();
    if (residue) bits.push(residue);
    var atomName = clean(atom.atom, 6);
    var elem = clean(atom.elem, 3);
    if (atomName) bits.push(atomName);
    if (elem && elem !== atomName) bits.push("Element " + elem);
    var assignment = secondary.describe(atom);
    if (assignment) bits.push(assignment);
    return bits.join(" · ");
  }
  function chainLine(chains) {
    if (!chains || !chains.length) return "";
    return (chains.length > 1 ? "Chains " : "Chain ") + chains.join(", ");
  }
  function displayLayer(viewer, model, payload, layer, retrieved, detail) {
    if (!layer) return null;
    if (detail) {
      return secondary.drawRibbons(viewer, model, payload, {
        ...secondary.atomicRibbons, visibleAtoms: layer.atoms,
        opacity: retrieved ? 0.48 : secondary.atomicRibbons.opacity
      });
    }
    if (representation.value === "atoms") return null;
    var ribbons = secondary.drawRibbons(viewer, model, payload, {
      visibleAtoms: layer.atoms,
      colorMode: colorMode.value,
      roleColor: atom => $3Dmol.getColorFromStyle(atom, atom.style.stick || atom.style.sphere).getHex(),
      opacity: retrieved ? 0.48 : 1
    });
    if (!ribbons) return null;
    // Keep components and incomplete regions in their full atomic representation.
    var covered = {model: model, predicate: atom => ribbons.atoms.has(atom) && !secondary.component(atom)};
    if (representation.value === "ribbons") {
      viewer.setStyle({model: model, predicate: atom => covered.predicate(atom) || ribbons.unobserved.has(atom)}, {});
      // Invisible pick volumes keep the residue readout and pins available
      // without drawing a second copy of the backbone.
      viewer.setStyle({model: model, predicate: atom => atom.atom === "CA" && covered.predicate(atom)},
        {clicksphere: {radius: 1.65}});
    } else {
      var opacity = retrieved ? 0.6 : 1;
      // Preserve the same per-chain palette as the ribbon when thinning
      // the atoms. Reading atom.style inside a later color callback would
      // read the replacement style and lose the original role.
      var palette = {colorscheme: "Jmol"};
      if (colorMode.value === "role") {
        var colors = new Map();
        for (const atom of layer.atoms) {
          if (covered.predicate(atom)) {
            colors.set(atom, $3Dmol.getColorFromStyle(atom, atom.style.stick || atom.style.sphere).getHex());
          }
        }
        palette = {colorfunc: atom => colors.get(atom)};
      }
      viewer.setStyle(covered, {
        stick: {radius: 0.075, ...palette, opacity: opacity},
        sphere: {scale: 0.14, ...palette, opacity: opacity}
      });
    }
    return ribbons;
  }
  function registerColors(name, layers, paint, models, payloads) {
    var viewer = viewers[name];
    var drawn = layers.filter(Boolean);
    var count = drawn.reduce(function (n, layer) { return n + layer.atoms.length; }, 0);
    var hasAssignment = drawn.some(function (layer) { return layer.atoms.some(atom => secondary.get(atom)); });
    var status = field(name, ".atom-status");
    var ribbons = [];
    function paintDetailAtoms() {
      var pinned = viewer._atomPin;
      var highlight = pinned && new Set(navigators[name].selected()?.members || [pinned]);
      layers.forEach(function (layer, i) {
        if (layer) secondary.paintAtomicLayer(viewer, layer.sel, ribbons[i], highlight, i > 0 ? 0.6 : 1);
      });
    }
    scenes[name].paintDetailAtoms = paintDetailAtoms;
    function displayLayers() {
      var detail = atomicDetail(name);
      var editing = previews[name]?.active();
      ribbons = layers.map(function (layer, i) {
        if (editing) return null;
        return displayLayer(viewer, models[i], payloads[i], layer, i > 0, detail);
      });
      if (detail) paintDetailAtoms();
      var hasRibbon = ribbons.some(Boolean);
      field(name, ".atom-atomic-legend").hidden = !detail || !hasRibbon;
      var summary = count + (count === 1 ? " atom. " : " atoms. ");
      if (editing) {
        summary += "Atom preview. Labels and bonds come from the original structure.";
      } else if (detail) {
        summary += "Atoms are colored by element. Pin a residue or component to show its carbon atoms in gold.";
      } else if (hasRibbon && representation.value === "ribbons") {
        summary += "Point at a residue or component to inspect it.";
      } else {
        summary += "Every heavy atom is drawn. Point at an atom to name it.";
      }
      if (!editing && (detail || colorMode.value === "secondary") && !hasAssignment) {
        summary += " No protein secondary-structure assignment is available in this view.";
      } else if (!editing && representation.value !== "atoms" && !hasRibbon) {
        summary += " No continuous ribbon is available.";
      }
      status.textContent = summary;
    }
    displayLayers();
    field(name, ".atom-atomic-detail").hidden = false;
    if (previews[name]) field(name, ".atom-preview").hidden = false;
    var ready = Boolean(scenes[name] && scenes[name].sourceToken);
    ["refine-geometry", "diversify", "repack"].forEach(function (key) {
      var button = field(name, ".atom-" + key);
      if (button) button.disabled = !ready;
    });
    repaint[name] = function () {
      ribbons.forEach(function (ribbon) { ribbon?.remove(); });
      if (!atomicDetail(name)) paint();
      displayLayers();
    };
  }
  function clearPin(viewer) {
    if (viewer._atomLabel) viewer.removeLabel(viewer._atomLabel);
    viewer._atomLabel = null;
    viewer._atomPin = null;
  }
  function forget(viewer) {
    if (!viewer) return;
    clearPin(viewer);
    viewer._atomView = null;
    viewer._atomLook = null;
  }
  function restore(viewer) {
    if (!viewer || !viewer._atomView) return;
    if (viewer._atomLook && viewer.lookingAt && viewer.lookingAt.copy) {
      viewer.lookingAt.copy(viewer._atomLook);
      if (viewer.camera && viewer.camera.lookAt) viewer.camera.lookAt(viewer.lookingAt);
    }
    viewer._atomView.restore();
  }
  function previewEditor() {
    if (window.parent !== window) {
      try { return window.parent.StructureEditor || window.StructureEditor; } catch {}
    }
    return window.StructureEditor;
  }
  function clearScene(name) {
    var editButton = field(name, ".atom-edit-structure");
    if (editButton) {
      previewEditor()?.cancelPreview?.(editButton);
      editButton.onclick = null;
      editButton.disabled = true;
    }
    previews[name]?.clear();
    delete repaint[name];
    delete scenes[name];
    field(name, ".atom-atomic-detail").hidden = true;
    field(name, ".atom-atomic-legend").hidden = true;
    navigators[name].clear();
    var hover = field(name, ".atom-hover");
    if (viewers[name]) {
      forget(viewers[name]);
      viewers[name].clear();
    }
    if (hover) { hover.textContent = ""; hover.dataset.pinned = ""; }
  }
  function blank(name, message) {
    clearScene(name);
    if (viewers[name]) viewers[name].render();
    stages[name].hidden = message !== "Loading atoms…";
    var status = field(name, ".atom-status");
    status.hidden = false;
    status.textContent = message;
  }
  function load(token) {
    if (!cache[token]) {
      cache[token] = fetch("/structure/view/" + token, {cache: "no-store"}).then(function (response) {
        if (!response.ok) throw new Error("missing");
        return response.json();
      });
      cache[token].catch(function () { delete cache[token]; });
    }
    return cache[token];
  }
  function frame(viewer, painted, stage) {
    viewer._atomView?.resetLens?.();
    viewer.zoomTo(painted.sel);
    var atomic = representation.value === "atoms";
    if (window.StructureView?.previewFrame) {
      viewer._atomView = window.StructureView.previewFrame(viewer, stage, atomic ? 0.85 : 1.02, painted.atoms);
    } else {
      // Standalone previews can run without the shared camera helper.
      // Apply the usual margin, then fit a narrow pane to its short edge.
      if (atomic) viewer.zoom(0.85, 0);
      else viewer.zoom(1.02, 0);
      var aspect = stage.clientWidth / stage.clientHeight || 1;
      if (aspect < 1) viewer.zoom(aspect, 0);
      var home = viewer.getView();
      viewer._atomView = {restore: function () { viewer.setView(home); }};
    }
    viewer._atomLook = viewer.lookingAt && viewer.lookingAt.clone ? viewer.lookingAt.clone() : null;
  }
  function atomDescription(atom, modelName) {
    return (modelName ? modelName + " · " : "") + nameAtom(atom);
  }
  function pinLabel(name, atom) {
    var viewer = viewers[name];
    if (!previews[name]?.active()) return secondary.addLabel(viewer, atom);
    if (![atom.x, atom.y, atom.z].every(displayNumber)) return null;
    return viewer.addLabel(clean(atom.atom || atom.elem, 8) || "Atom", {
      position: {x: atom.x, y: atom.y, z: atom.z}, alignment: "bottomLeft",
      fontSize: 13, fontColor: "white", backgroundColor: 0x006457
    });
  }
  function displayNumber(value) {
    return Number.isFinite(value) && Number.isFinite(Math.fround(value));
  }
  function readCoordinate(input) {
    const value = input.value.trim();
    return /^[+-]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:e[+-]?[0-9]+)?$/i.test(value) ? Number(value) : NaN;
  }
  // Each viewer owns its parsed display atoms. Never modify the shared payload.
  function atomPreview(name, panel) {
    const control = key => panel.querySelector(".atom-" + key);
    const inputs = ["x", "y", "z"].map(control);
    const slider = control("index");
    const downloadButton = control("download");
    const binderDownloadButton = control("download-binder");
    const edits = new Map();
    const additions = [];
    const undo = [], redo = [];
    let downloading;
    const active = () => panel.open && !panel.hidden;
    const position = atom => [atom.x, atom.y, atom.z];
    const same = (a, b) => a.every((value, i) => value === b[i]);
    const pinned = () => active() && viewers[name]?._atomPin;
    slider.addEventListener("input", () => {
      const scene = scenes[name];
      const index = Number(slider.value);
      if (!active() || !scene?.atoms || !Number.isInteger(index) || index < 0 || index > scene.atoms.length) return;
      scene.pick(index ? scene.atoms[index - 1] : null);
    });
    function updateDownload() {
      const scene = scenes[name];
      const disabled = !active() || !scene?.sourceToken || (!edits.size && !additions.length) || downloading === scene;
      downloadButton.disabled = disabled;
      if (binderDownloadButton) binderDownloadButton.disabled = disabled;
      const sequenceButton = control("sequence");
      if (sequenceButton) sequenceButton.disabled = disabled;
      const refoldButton = control("refold-prepare");
      const readButton = control("sequence-read");
      const refoldPane = control("refold");
      if (refoldButton && refoldPane) {
        refoldButton.disabled = refoldPane.hidden || !chosenRefold().length || downloading === scene;
      }
      if (readButton && refoldPane) readButton.disabled = refoldPane.hidden || downloading === scene;
    }
    function sync(message = "") {
      const atom = pinned();
      const atoms = active() ? scenes[name].atoms : [];
      const index = atom ? atoms.indexOf(atom) + 1 : 0;
      slider.disabled = !atoms.length;
      slider.max = String(atoms.length);
      slider.value = String(index);
      const count = index + " of " + atoms.length;
      control("count").textContent = count;
      slider.setAttribute("aria-valuetext", atom ? count + " · " + nameAtom(atom) : "No atom pinned");
      const current = atom && position(atom);
      const valid = current && current.every(displayNumber);
      const original = valid && (edits.get(atom)?.original || current);
      control("selection").textContent = valid
        ? nameAtom(atom) + " · Original (Å) " + original.join(", ")
        : atom ? "This atom has no usable coordinates." : "Click an atom or use the slider to pin one.";
      inputs.forEach((input, i) => {
        input.disabled = !valid;
        input.value = valid ? String(current[i]) : "";
      });
      const moved = edits.size ? edits.size + (edits.size === 1 ? " atom moved" : " atoms moved") : "";
      const added = additions.length
        ? additions.length + (additions.length === 1 ? " atom added" : " atoms added") : "";
      control("edits").textContent = moved || added ? " · " + [moved, added].filter(Boolean).join(" · ") : "";
      const addedLine = control("added");
      if (addedLine) addedLine.textContent = additions.length
        ? additions.map(atom => atom.element + " " + atom.name + " " + atom.chain + " " + atom.seq).join("; ")
        : "";
      const clearAdded = control("add-clear");
      if (clearAdded) clearAdded.disabled = !additions.length;
      const lineButton = control("add-line");
      if (lineButton) lineButton.disabled = !valid;
      control("apply").disabled = !valid;
      control("undo").disabled = !undo.length;
      control("redo").disabled = !redo.length;
      control("discard").disabled = !undo.length && !redo.length;
      control("feedback").textContent = message;
      updateDownload();
    }
    function editRecords() {
      return Array.from(edits, ([atom, {original, next: [x, y, z]}]) => (
        {row: atom.serial, original, x, y, z}
      ));
    }
    function additionRecords() {
      return additions.map(atom => ({...atom}));
    }
    function drawAdded() {
      const viewer = viewers[name];
      if (!viewer) return;
      if (viewer._addedShapes) viewer._addedShapes.forEach(shape => viewer.removeShape?.(shape));
      viewer._addedShapes = additions.map(atom => viewer.addSphere({
        center: {x: atom.x, y: atom.y, z: atom.z}, radius: 0.45, color: 0xc9a227
      }));
      viewer.render();
    }
    function parseAtomLine(line) {
      const parts = line.trim().split(/\\s+/);
      if (parts.length !== 8) return null;
      const [element, atomName, chain, seq, comp, x, y, z] = parts;
      const coordinates = [x, y, z].map(Number);
      const residue = Number(seq);
      if (!Number.isInteger(residue) || residue < 1 || !coordinates.every(displayNumber)) return null;
      if (![element, atomName, chain, comp].every(value => /^[A-Za-z0-9]+$/.test(value))) return null;
      return {element: element.toUpperCase(), name: atomName, chain, seq: residue, comp: comp.toUpperCase(),
        x: coordinates[0], y: coordinates[1], z: coordinates[2]};
    }
    function rememberAdded(atoms, message) {
      additions.push(...atoms);
      drawAdded();
      refresh(message);
    }
    function chosenRefold() {
      return ["af3", "local"].filter(key => control("refold-" + key)?.checked);
    }
    function refresh(message) {
      const viewer = viewers[name];
      repaint[name]();
      // Label positions are copies, so a moved pin needs a new label.
      if (viewer._atomLabel) viewer.removeLabel(viewer._atomLabel);
      viewer._atomLabel = viewer._atomPin ? pinLabel(name, viewer._atomPin) : null;
      viewer.render();
      sync(message);
    }
    function move(atom, next) {
      const original = edits.get(atom)?.original || position(atom);
      if (same(original, next)) edits.delete(atom);
      else edits.set(atom, {original, next});
      [atom.x, atom.y, atom.z] = next;
    }
    function apply() {
      const atom = pinned();
      if (!atom || control("apply").disabled) return;
      const before = position(atom);
      const after = inputs.map(readCoordinate);
      if (!after.every(displayNumber)) {
        control("feedback").textContent = "Enter a finite number in the display range for each axis.";
        inputs[after.findIndex(value => !displayNumber(value))].focus();
        return;
      }
      if (same(before, after)) return sync("Position unchanged.");
      undo.push({atom, before, after});
      redo.length = 0;
      move(atom, after);
      refresh("Atom moved in this preview.");
    }
    function replay(from, to, key, message) {
      if (!active() || !from.length) return;
      const change = from.pop();
      to.push(change);
      move(change.atom, change[key]);
      refresh(message + " " + nameAtom(change.atom));
    }
    function discard() {
      for (const [atom, edit] of edits) [atom.x, atom.y, atom.z] = edit.original;
      edits.clear();
      additions.length = 0;
      undo.length = redo.length = 0;
      drawAdded();
      const pane = control("refold");
      if (pane) {
        pane.hidden = true;
        for (const key of ["af3", "local"]) {
          const box = control("refold-" + key);
          if (box) box.checked = false;
        }
      }
    }
    async function download(button, binderOnly = false) {
      if (button.disabled) return;
      const scene = scenes[name];
      const part = binderOnly ? "binder" : "structure";
      const query = binderOnly ? "?scope=binder" : "";
      // The text CIF parser uses zero-based source rows even when a pane filters atoms.
      const changes = editRecords();
      const feedback = control("feedback");
      if (changes.some(({row}) => !Number.isSafeInteger(row) || row < 0)) {
        feedback.textContent = "An edited atom could not be mapped to the source structure.";
        return;
      }
      downloading = scene;
      updateDownload();
      feedback.textContent = "Preparing edited " + part + "…";
      let message;
      try {
        const response = await fetch("/structure/edit/" + scene.sourceToken + query, {
          method: "POST",
          headers: {"Content-Type": "application/json"},
          body: JSON.stringify({edits: changes, additions: additionRecords()}),
          redirect: "error"
        });
        const mime = response.headers.get("Content-Type")?.split(";")[0];
        if (!response.ok) {
          const fallback = {
            404: "The source structure is no longer available.",
            413: "There are too many edits for one download.",
            422: "The edited coordinates could not be saved in the source format."
          };
          message = fallback[response.status] || "Could not download the edited " + part + ".";
          if (response.status === 422 && mime === "text/plain") {
            const reason = (await response.text()).trim();
            if (reason && reason.length <= 200) message = reason;
          }
          return;
        }
        const extension = {"chemical/x-mmcif": "cif", "chemical/x-pdb": "pdb"}[mime];
        if (!extension) throw new Error("Unexpected structure format.");
        const url = URL.createObjectURL(await response.blob());
        const link = document.createElement("a");
        link.href = url;
        link.download = "edited-" + part + "." + extension;
        document.body.appendChild(link);
        try {
          link.click();
        } finally {
          link.remove();
          setTimeout(() => URL.revokeObjectURL(url), 1000);
        }
        message = "Download started.";
      } catch {
        message ||= "Could not download the edited " + part + ".";
      } finally {
        if (downloading === scene) {
          downloading = undefined;
          updateDownload();
          if (active()) feedback.textContent = message;
        }
      }
    }
    panel.addEventListener("toggle", () => {
      if (panel.hidden || !repaint[name]) return;
      // Opening the inline tools supersedes an earlier request for a full copy.
      const editButton = field(name, ".atom-edit-structure");
      if (panel.open && editButton) previewEditor()?.cancelPreview?.(editButton);
      for (const [atom, edit] of edits) [atom.x, atom.y, atom.z] = panel.open ? edit.next : edit.original;
      refresh();
    });
    inputs.forEach(input => input.addEventListener("keydown", event => {
      if (event.key !== "Enter" || event.isComposing) return;
      event.preventDefault();
      apply();
    }));
    async function sequence(refold, action) {
      const button = control(action === "read" ? "sequence-read" : refold.length ? "refold-prepare" : "sequence");
      if (!button || button.disabled) return;
      const changes = action === "read" ? [] : editRecords();
      const feedback = control("feedback");
      if (changes.some(({row}) => !Number.isSafeInteger(row) || row < 0)) {
        feedback.textContent = "An edited atom could not be mapped to the source structure.";
        return;
      }
      const scene = scenes[name];
      downloading = scene;
      updateDownload();
      feedback.textContent = action === "read"
        ? "Reading the designed sequence…"
        : refold.length ? "Recording the optional refold…" : "Preparing the Proteina sequence input…";
      let message;
      try {
        const body = {refold, action};
        if (action !== "read") {
          body.edits = changes;
          body.additions = additionRecords();
        }
        const response = await fetch("/structure/sequence/" + scene.sourceToken, {
          method: "POST",
          headers: {"Content-Type": "application/json"},
          body: JSON.stringify(body),
          redirect: "error"
        });
        const reason = (await response.text()).trim();
        if (!response.ok) {
          message = reason && reason.length <= 400 ? reason : "Could not prepare the Proteina sequence input.";
          return;
        }
        message = reason;
        const pane = control("refold");
        if (pane) pane.hidden = false;
      } catch {
        message = "Could not prepare the Proteina sequence input.";
      } finally {
        if (downloading === scene) {
          downloading = undefined;
          updateDownload();
          if (active()) feedback.textContent = message;
        }
      }
    }
    control("apply").addEventListener("click", apply);
    async function refine(mode) {
      const button = field(name, ".atom-" +
        (mode === "refine" ? "refine-geometry" : mode === "diversify" ? "diversify" : "repack"));
      const feedback = field(name, ".atom-refine-feedback");
      if (!button || button.disabled || !feedback) return;
      const scene = scenes[name];
      const changes = edits.size ? editRecords() : [];
      if (changes.some(({row}) => !Number.isSafeInteger(row) || row < 0)) {
        feedback.textContent = "An edited atom could not be mapped to the source structure.";
        return;
      }
      downloading = scene;
      updateDownload();
      feedback.textContent = "Preparing the Proteina run…";
      let message;
      try {
        const body = {mode};
        if (changes.length) body.edits = changes;
        if (additions.length) body.additions = additionRecords();
        const response = await fetch("/structure/refine/" + scene.sourceToken, {
          method: "POST",
          headers: {"Content-Type": "application/json"},
          body: JSON.stringify(body),
          redirect: "error"
        });
        const reason = (await response.text()).trim();
        message = reason && (response.ok || reason.length <= 400)
          ? reason
          : "Could not prepare the Proteina run.";
      } catch {
        message = "Could not prepare the Proteina run.";
      } finally {
        if (downloading === scene) {
          downloading = undefined;
          updateDownload();
          feedback.textContent = message;
        }
      }
    }
    control("add-listed")?.addEventListener("click", () => {
      const lines = (control("add-list").value || "").split(/\\n/).map(line => line.trim()).filter(Boolean);
      const atoms = lines.map(parseAtomLine);
      if (!lines.length || atoms.some(atom => !atom)) {
        control("feedback").textContent = "Each added atom needs: element name chain residue comp x y z.";
        return;
      }
      if (additions.length + atoms.length > 10000) {
        control("feedback").textContent = "Too many atoms to add in one preview.";
        return;
      }
      rememberAdded(atoms, atoms.length === 1 ? "1 atom added." : atoms.length + " atoms added.");
    });
    control("add-line")?.addEventListener("click", () => {
      const atom = pinned();
      const copies = Number(control("add-copies").value);
      const step = readCoordinate(control("add-step"));
      if (!atom || !Number.isInteger(copies) || copies < 1 || copies > 24 || !displayNumber(step)) {
        control("feedback").textContent = "A line needs a pinned atom, 1 to 24 copies, and a finite step.";
        return;
      }
      const chain = atom.chain || "A";
      const seq = Number(atom.resi) || 1;
      const comp = atom.resn || "UNK";
      const atoms = Array.from({length: copies}, (_, index) => ({
        element: "C", name: "C" + (index + 1), chain, seq, comp: String(comp).slice(0, 3),
        x: atom.x + step * (index + 1), y: atom.y, z: atom.z
      }));
      const list = control("add-list");
      list.value = atoms.map(item => [
        item.element, item.name, item.chain, item.seq, item.comp, item.x, item.y, item.z
      ].join(" ")).join(String.fromCharCode(10));
      rememberAdded(atoms, copies === 1 ? "1 atom added from the pin." : copies + " atoms added from the pin.");
    });
    control("add-clear")?.addEventListener("click", () => {
      additions.length = 0;
      drawAdded();
      refresh("Added atoms removed.");
    });
    field(name, ".atom-refine-geometry")?.addEventListener("click", () => refine("refine"));
    field(name, ".atom-diversify")?.addEventListener("click", () => refine("diversify"));
    field(name, ".atom-repack")?.addEventListener("click", () => refine("sequence"));
    control("sequence")?.addEventListener("click", () => sequence([], "prepare"));
    control("refold-prepare")?.addEventListener("click", () => sequence(chosenRefold(), "prepare"));
    control("sequence-read")?.addEventListener("click", () => sequence(chosenRefold(), "read"));
    for (const key of ["af3", "local"]) {
      control("refold-" + key)?.addEventListener("change", updateDownload);
    }
    downloadButton.addEventListener("click", () => download(downloadButton));
    binderDownloadButton?.addEventListener("click", () => download(binderDownloadButton, true));
    control("undo").addEventListener("click", () => replay(undo, redo, "before", "Undid move for"));
    control("redo").addEventListener("click", () => replay(redo, undo, "after", "Redid move for"));
    control("discard").addEventListener("click", () => {
      if (!active()) return;
      discard();
      refresh("All edits discarded.");
    });
    return {active, sync, clear() {
      panel.hidden = true;
      panel.open = false;
      downloading = undefined;
      discard();
      sync();
    }};
  }
  function pinAtom(name, atom, modelName) {
    var viewer = viewers[name];
    var hover = field(name, ".atom-hover");
    clearPin(viewer);
    if (atom) {
      viewer._atomPin = atom;
      viewer._atomLabel = pinLabel(name, atom);
    }
    hover.dataset.pinned = atom ? atomDescription(atom, modelName) : "";
    hover.textContent = hover.dataset.pinned;
    previews[name]?.sync();
    if (atomicDetail(name)) scenes[name].paintDetailAtoms();
    viewer.render();
  }
  function watch(name, painted, model, payload, modelName) {
    if (!painted) return [];
    var viewer = viewers[name];
    var hover = field(name, ".atom-hover");
    var scene = scenes[name];
    viewer.setHoverable(painted.sel, true, function (atom) {
      if (scenes[name] === scene) hover.textContent = atomDescription(atom, modelName);
    }, function () {
      if (scenes[name] === scene) hover.textContent = hover.dataset.pinned || "";
    });
    function pick(pinned) {
      if (scenes[name] !== scene) return;
      navigators[name].select(pinned);
      pinAtom(name, pinned, modelName);
    }
    // Only single-model panes have previews. Keep the exact visible objects,
    // including atoms without a residue entry, in the same order as the view.
    if (previews[name]) {
      scene.atoms = painted.atoms;
      scene.pick = pick;
    }
    viewer.setClickable(painted.sel, true, function (atom) {
      pick(viewer._atomPin === atom ? null : atom);
    });
    var entries = secondary.residues(model, payload.secondary_residues, painted.atoms);
    if (!modelName) return entries;
    return entries.map(function (entry) {
      return Object.assign({}, entry, {text: modelName + " · " + entry.text, modelName: modelName});
    });
  }
  function show(name, tokens, paint, mine) {
    var status = field(name, ".atom-status");
    stages[name].hidden = false;
    var viewer = viewerFor(name);
    if (!viewer) {
      stages[name].hidden = true;
      status.textContent = "The 3D viewer did not load.";
      return;
    }
    if (missing) missing.hidden = true;
    colorMode.disabled = representation.disabled = false;
    status.hidden = false;
    status.textContent = "Loading atoms…";
    var failure = tokens.length > 1 ? "That model could not be drawn." : "This structure could not be loaded.";
    Promise.all(tokens.map(load)).then(function (payloads) {
      if (mine !== ticket) return;
      var choices = payloads.map(payload => secondary.modelIds(payload));
      var selected = choices.map(ids => ids[0]);
      var layerNames = tokens.length > 1 ? ["This run", "Retrieved model"] : [""];
      function drawModels() {
        if (mine !== ticket) return;
        try {
          // Switching models can restore a previously empty view. The
          // renderer needs a measurable canvas before fitting the camera.
          stages[name].hidden = false;
          clearScene(name);
          scenes[name] = {sourceToken: tokens.length === 1 ? tokens[0] : null};
          var models = payloads.map((payload, i) =>
            secondary.addModel(viewer, payload, selected[i], {altLoc: "*"}));
          viewer.setStyle({}, {});
          var layers = paint(viewer, models);
          var visible = combined(layers);
          if (!visible) {
            blank(name, "This view has no atoms to draw.");
            return;
          }
          var entries = layers.flatMap(function (layer, i) {
            var description = layerNames[i];
            if (selected[i]) description += (description ? " · " : "") + "Model " + secondary.displayId(selected[i]);
            return watch(name, layer, models[i], payloads[i], description);
          });
          navigators[name].setEntries(entries);
          var editButton = field(name, ".atom-edit-structure");
          if (editButton && window.StructureEditor) {
            var editor = previewEditor();
            editButton.disabled = editor.canDisplay === false;
            var note = field(name, ".atom-preview-only");
            if (note) note.hidden = !editButton.disabled;
            editButton.onclick = async function () {
              var item = catalog[picker?.value || 0];
              var chains = name === "disease" ? item.disease_chains : name === "binder" ? item.binder_chains : null;
              if (previews[name]?.active()) {
                field(name, ".atom-feedback").textContent = "Close the atom preview to edit a separate copy.";
                return;
              }
              try {
                var options = {
                  data: payloads[0], rendered: models[0].selectedAtoms({}), annotations: secondary,
                  chains: chains, pin: viewer._atomPin,
                  roles: colorMode.value !== "role" ? null : name === "disease" ? {target: item.disease_chains} :
                    {target: item.target_chains, binder: item.binder_chains},
                  view: viewer.getView().slice(), slab: viewer.getSlab(), optics: viewer._atomView?.optics?.(),
                  viewSize: [stages[name].clientWidth, stages[name].clientHeight],
                  name: (item.sample || "Structure") + " · " + field(name, "figcaption").textContent,
                  frame: Math.max(0, choices[0].indexOf(selected[0])),
                  binderUrl: name === "binder" ? "/structure/copy/" + tokens[0] + "?scope=binder" : null
                };
                // Capture the enlarged camera before restoring the small preview.
                leaveWindow[name]?.();
                if (editor !== window.StructureEditor && document.fullscreenElement) {
                  document.exitFullscreen().catch(function () {});
                }
                await editor.open(options, editButton);
              } catch (error) { status.textContent = error.message; }
            };
          }
          registerColors(name, layers, function () { paint(viewer, models); }, models, payloads);
          frame(viewer, visible, stages[name]);
          viewer.resize();
          viewer.render();
        } catch (error) {
          blank(name, failure);
        }
      }
      var controls = field(name, ".atom-models");
      choices.forEach(function (ids, i) {
        if (ids.length < 2) return;
        var label = document.createElement("label");
        label.textContent = layerNames.length === 1 ? "Model" : i === 0 ? "Model from this run" : "Retrieved model";
        var select = document.createElement("select");
        select.setAttribute("aria-describedby", "atom-" + name + "-caption");
        for (const id of ids) {
          var option = document.createElement("option");
          option.value = id;
          option.textContent = secondary.displayId(id);
          select.appendChild(option);
        }
        select.value = selected[i];
        select.addEventListener("change", function () {
          if (mine !== ticket || !ids.includes(select.value) || selected[i] === select.value) return;
          selected[i] = select.value;
          drawModels();
        });
        label.appendChild(select);
        controls.appendChild(label);
        controls.hidden = false;
      });
      if (!controls.hidden && tokens.length > 1 && field(name, ".atom-detail").textContent) {
        var note = document.createElement("small");
        note.textContent = "The comparison above uses the alignment recorded at retrieval.";
        controls.appendChild(note);
      }
      drawModels();
    }).catch(function () {
      if (mine === ticket) blank(name, failure);
    });
  }
  function overlay(name, item, mine) {
    var token = item[name + "_token"];
    var detail = field(name, ".atom-detail");
    detail.textContent = item[name + "_detail"] || "";
    if (!token) {
      blank(name, item[name + "_detail"] || "No model retrieved yet.");
      return;
    }
    show(name, [item.complex_token, token], function (viewer, models) {
      var own = combined([
        (name === "af2c" || name === "af3c") && item.target_chains.length &&
          paintAtoms(viewer, item.target_chains, "darkgrayCarbon", models[0]),
        item.binder_chains.length && paintAtoms(viewer, item.binder_chains, "darkgreenCarbon", models[0])
      ]);
      return [own, paintAtoms(viewer, null, "blueCarbon", models[1], true)];
    }, mine);
  }
  function draw(index) {
    var item = catalog[index];
    var mine = ++ticket;
    if (!item) return;
    if (cellgemmaLink) cellgemmaLink.hidden = item.complex_token !== cellgemmaLink.dataset.structureToken;
    // Captions identify the new sample immediately. Retire its predecessor's
    // atoms and callbacks before the new requests have a chance to settle.
    names.forEach(function (name) {
      var controls = field(name, ".atom-models");
      controls.hidden = true;
      controls.replaceChildren();
      blank(name, "Loading atoms…");
    });
    if (title) {
      var named = item.sample && item.title ? item.sample + " — " + item.title : "";
      title.textContent = named || item.sample || item.title || "";
    }
    field("disease", ".atom-detail").textContent = chainLine(item.disease_chains);
    var complexLine = [];
    if (item.target_chains.length) complexLine.push("Disease " + item.target_chains.join(", "));
    if (item.binder_chains.length) complexLine.push("Binder " + item.binder_chains.join(", "));
    field("complex", ".atom-detail").textContent = complexLine.join(" · ");
    field("binder", ".atom-detail").textContent = chainLine(item.binder_chains);
    if (!item.disease_chains.length) blank("disease", "This view has no atoms to draw.");
    else show("disease", [item.disease_token], function (viewer) {
      return [paintAtoms(viewer, item.disease_chains, "darkgrayCarbon")];
    }, mine);
    show("complex", [item.complex_token], function (viewer) {
      return [paintComplex(viewer, item)];
    }, mine);
    if (!item.binder_chains.length) blank("binder", "This view has no atoms to draw.");
    else show("binder", [item.complex_token], function (viewer) {
      return [paintAtoms(viewer, item.binder_chains, "darkgreenCarbon")];
    }, mine);
    ["af2", "af3", "af2c", "af3c"].forEach(function (name) { overlay(name, item, mine); });
  }
  var names = Object.keys(stages);
  names.forEach(function (name) {
    var root = field(name, "[data-secondary-navigator]");
    root.querySelector("[data-secondary-position]").setAttribute("aria-describedby", "atom-" + name + "-caption");
    navigators[name] = secondary.navigator(root, function (entry) {
      if (viewers[name]) pinAtom(name, entry && entry.atom, entry && entry.modelName);
    });
    var panel = field(name, ".atom-preview");
    if (panel) previews[name] = atomPreview(name, panel);
    field(name, ".atom-reset").addEventListener("click", function () { restore(viewers[name]); });
    var figure = stages[name].parentNode;
    var detailButton = field(name, ".atom-atomic-detail");
    detailButton.addEventListener("click", function () {
      if (!repaint[name]) return;
      var enabled = !atomicDetail(name);
      detailButton.setAttribute("aria-pressed", String(enabled));
      var viewer = viewers[name];
      secondary.atomicBackground(viewer, stages[name], enabled);
      window.StructureView?.previewLighting(viewer, enabled, stages[name]);
      if (!enabled && (document.fullscreenElement === figure || leaveWindow[name])) {
        viewer.setViewStyle({style: "ambientOcclusion", strength: 0.8});
      }
      repaint[name]();
      viewer.render();
    });
    if ((document.fullscreenEnabled && figure.requestFullscreen) || window.StructureView?.fillPreview) {
      var full = field(name, ".atom-full");
      var returnToPreview;
      full.hidden = false;
      function syncScreen() {
        var expanded = document.fullscreenElement === figure || !!leaveWindow[name];
        full.textContent = expanded ? "Exit full screen" : "Full screen";
        var viewer = viewers[name];
        if (viewer) {
          viewer.setViewStyle(expanded || atomicDetail(name) ? {style: "ambientOcclusion", strength: 0.8} : {});
          viewer._atomView?.resize?.();
          viewer.resize();
          viewer.render();
        }
        if (!expanded && returnToPreview) {
          returnToPreview();
          returnToPreview = null;
        }
      }
      async function toggleScreen() {
        if (leaveWindow[name]) return leaveWindow[name]();
        if (document.fullscreenElement === figure) return document.exitFullscreen();
        returnToPreview = window.StructureView?.previewReturn?.(full);
        if (document.fullscreenEnabled && figure.requestFullscreen) {
          try { await figure.requestFullscreen(); return; }
          catch (error) { if (!window.StructureView?.fillPreview) throw error; }
        }
        if (!figure.isConnected || leaveWindow[name]) return;
        leaveWindow[name] = window.StructureView.fillPreview(figure, full, function () {
          delete leaveWindow[name];
          syncScreen();
        });
        syncScreen();
      }
      full.addEventListener("click", function () {
        toggleScreen().catch(function () { field(name, ".atom-status").textContent = "Full screen is unavailable."; });
      });
      figure.addEventListener("fullscreenchange", syncScreen);
    }
  });
  function updateColors() {
    var bySecondary = colorMode.value === "secondary";
    document.querySelectorAll("[data-role-colors]").forEach(function (node) { node.hidden = bySecondary; });
    document.querySelectorAll("[data-secondary-colors]").forEach(function (node) { node.hidden = !bySecondary; });
    Object.keys(repaint).forEach(function (name) {
      if (atomicDetail(name)) return;
      repaint[name]();
      viewers[name].render();
    });
  }
  colorMode.addEventListener("change", updateColors);
  representation.addEventListener("change", updateColors);
  updateColors();
  if (picker) picker.addEventListener("change", function () { draw(Number(picker.value)); });
  draw(0);
  function resizeAll() {
    Object.keys(viewers).forEach(function (name) {
      if (!stages[name].hidden) viewers[name]._atomView?.resize?.();
    });
  }
  if (window.ResizeObserver) {
    var observer = new ResizeObserver(resizeAll);
    names.forEach(function (name) { if (stages[name]) observer.observe(stages[name]); });
  } else window.addEventListener("resize", resizeAll);
})();
"""
