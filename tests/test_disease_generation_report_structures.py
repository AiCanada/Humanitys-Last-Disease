"""Saved display data stays local to each run and uses the screen's numbering."""

import gzip
import hashlib
import json
from dataclasses import replace
from io import BytesIO
from pathlib import Path

import numpy as np
from PIL import Image
from pypdf import PdfReader

from rfproteina.disease.generation_benchmarks import DEFAULT_BENCHMARKS
from rfproteina.disease.generation_report_data import GenerationReport, RunInput, build_generation_report
from rfproteina.disease.generation_report_images import PALETTE, _ribbon, ribbon_image
from rfproteina.disease.generation_report_pdf import render_generation_report_pdf
from rfproteina.disease.generation_report_structures import Backbone, _backbones, structure_panels
from rfproteina.disease.secondary_structure import SECONDARY_STRUCTURE_LEGEND
from tests.test_disease_generation_report_pdf import sample_report
from tests.test_disease_secondary_structure import _atom, _cif

_HEAD = """data_fixture
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
"""
_BODY = """ATOM CA UNK T B 1 10 2 3 5
ATOM CA UNK B Z 1 20 2 3 5
ATOM CA UNK B Z 3 99 2 3 6
ATOM CA UNK T B 2 11 2 3 5
ATOM CA UNK B Z 2 21 2 3 5
"""
_STRANDS = """#
loop_
_entity_poly.pdbx_strand_id
_entity_poly.pdbx_seq_one_letter_code
T XXX
B XX
"""


def _directory(root: Path) -> Path:
    directory = root / "private-run"
    (directory / "inference_samples").mkdir(parents=True)
    directory.with_suffix(".yaml").write_text(
        """binder:
  input: original.cif
  conditions:
    C_SEQ:
      true:
        - select: "sel('T')"
""",
        encoding="utf-8",
    )
    return directory


def _save(directory: Path, index: int, text: str) -> None:
    path = directory / "inference_samples" / f"binder_{index}_generated.cif"
    path.write_text(text, encoding="utf-8")


def test_saved_display_uses_distinct_frames_exact_labels_and_first_model(tmp_path):
    directory = _directory(tmp_path)
    _save(directory, 0, _HEAD + _BODY + _STRANDS)
    (tmp_path / "original.cif").write_text(_HEAD + _BODY.replace("10 2 3", "40 2 3"), encoding="utf-8")
    (panel,) = structure_panels(directory, "PRIVATE", "1", ("binder_0",))
    assert panel.original and panel.label == "Sample 1"
    assert panel.source[0].points[0] == (40, 2, 3)
    assert panel.target[0].chain == "T" and panel.target[0].points == ((10, 2, 3), (11, 2, 3))
    assert panel.binder[0].chain == "B" and panel.binder[0].points == ((20, 2, 3), (21, 2, 3))
    assert panel.binder[0].codes == "??" and panel.binder[0].numbers == (1, 2)
    assert panel.binder[0].guides == (None, None)
    assert panel.sequences == (("B", "XX"),)
    assert all(private not in repr(panel) for private in ("private-run", "PRIVATE", "binder_0", ".cif"))


def test_pdf_traces_match_observed_viewer_anchors_and_preserve_numbering_gaps():
    rows = [
        _atom(1, model=5, alt="A", occupancy=0.1, xyz=(9, 9, 9)),
        _atom(1, model=6, xyz=(100, 100, 100)),
        _atom(1, model=5, alt="B", occupancy=0.9, xyz=(1, 2, 3)),
        _atom(2, model=5, name="C", xyz=(2, 2, 3)),
        _atom(2, model=5, name="CA", xyz=(4, 2, 3)),
        _atom(2, model=5, chain="Q", xyz=(20, 20, 20)),
        _atom(2, model=5, name="O", xyz=(2, 3, 3)),
        _atom(3, model=5, occupancy=0),
        _atom(4, model=5, xyz=(7, 2, 3)),
        _atom(5, model=5, xyz=(10, 2, 3)),
    ]
    text = _cif(rows, conf=[("HELX_P", "P", 1, 1), ("TURN_P", "P", 4, 4)], sheets=[("P", 2, 3)])
    trace = _backbones(text, ("P",))["P"]
    assert trace == Backbone(
        "P",
        ((1, 2, 3), (4, 2, 3), (7, 2, 3), (10, 2, 3)),
        "HEC?",
        (1, 2, 4, 5),
        (None, (0, 1, 0), None, None),
    )


def test_pdf_traces_omit_ambiguous_positions_and_keep_conflicting_codes_unassigned():
    rows = [
        _atom(1, xyz=(1, 2, 3)),
        _atom(2, xyz=(4, 2, 3)),
        _atom(2, xyz=(4, 4, 3)),
        _atom(3, name="N"),
        _atom(4, xyz=(7, 2, 3)),
        _atom(4, name="O", occupancy=0),
        _atom(4, name="C"),
    ]
    text = _cif(rows, conf=[("HELX_P", "P", 1, 3)], sheets=[("P", 1, 1), ("P", 4, 4)])
    trace = _backbones(text, ("P",))["P"]
    assert trace.numbers == (1, 4) and trace.codes == "?E"
    assert trace.guides == (None, None)
    assert Backbone("Q", ()).codes == ""


def test_ribbon_profiles_show_wide_helices_round_coils_and_sheet_arrowheads():
    points = np.array([(3.0 * i, 0.0, 0.0) for i in range(5)])

    def profile(code):
        vertices, *_ = _ribbon(points, np.full(len(points), code), np.zeros_like(points), 10)
        # Each cross section has 12 vertices. The last two sections are duplicated for end caps.
        sections = vertices.reshape(-1, 12, 3)[:-2]
        return np.ptp(sections[:, :, 1:], axis=1)

    coil = profile("C")
    helix = profile("H")
    strand = profile("E")
    assert np.allclose(coil, coil[0, 0])
    assert helix.max() > 3 * coil.max() and helix.min() < coil.min()
    assert strand[-9].max() > strand[5].max() > strand[-1].max()


def test_ribbon_image_matches_viewer_colors_and_leaves_numbering_gaps_blank():
    for code in "HEC":
        assert PALETTE[code] in SECONDARY_STRUCTURE_LEGEND
    points = tuple((3.0 * i, 0.0, 0.0) for i in range(6))
    trace = Backbone("A", points, "HHEECC", (1, 2, 3, 5, 6, 7))
    png = ribbon_image((trace,), (), 200, 100)
    assert png is not None
    pixels = np.asarray(Image.open(BytesIO(png)), dtype=int)
    red, green, blue = pixels.transpose(2, 0, 1)
    assert ((red > green + 20) & (red > blue)).any()
    assert ((blue > red + 50) & (green > red + 20)).any()
    assert np.all(pixels[:, 198:202] == 255)


def test_binder_is_dark_blue_in_detail_and_complex_only():
    target = Backbone("A", tuple((3.0 * i, 0.0, 0.0) for i in range(6)), "HHEECC")
    binder = replace(target, chain="B", points=tuple((x, y + 8, z) for x, y, z in target.points))

    def dark_blue_mask(targets, binders):
        png = ribbon_image(targets, binders, 200, 100)
        assert png is not None
        red, green, blue = np.asarray(Image.open(BytesIO(png)), dtype=int).transpose(2, 0, 1)
        # Exclude the target's cyan-blue sheets even where shading makes them dark.
        return (green < 100) & (blue > red + 45) & (blue - green > 2 * (green - red))

    assert not dark_blue_mask((target,), ()).any()
    assert dark_blue_mask((), (binder,)).sum() > 100
    complex_mask = dark_blue_mask((target,), (binder,))
    assert complex_mask[:, 200:].sum() > 100
    assert not complex_mask[:, :200].any()


def test_saved_screen_ordinals_survive_unreadable_and_unscreened_files(tmp_path):
    directory = _directory(tmp_path)
    _save(directory, 0, "unreadable")
    _save(directory, 1, _HEAD + _BODY)
    _save(directory, 2, _HEAD + _BODY.replace("20 2 3", "25 2 3"))
    _save(directory, 3, _HEAD + _BODY + _STRANDS + "B XXX\n")
    panels = structure_panels(directory, "", "", ("binder_0", "binder_2", "binder_1"))
    assert [item.label for item in panels] == ["Sample 2", "Sample 3", "Design 4"]
    assert [item.binder[0].points[0][0] for item in panels] == [25, 20, 20]
    assert all(not item.original and item.source == item.target for item in panels)
    assert all(not item.sequences for item in panels)


def test_saved_display_handles_compression_multiple_chains_and_duplicate_screen_ids(tmp_path):
    directory = _directory(tmp_path)
    text = _HEAD + _BODY + "ATOM CA UNK D D 1 30 2 3 5\n" + _STRANDS + "D X\n"
    path = directory / "inference_samples" / "binder_0_generated.cif.gz"
    path.write_bytes(gzip.compress(text.encode()))
    original = path.read_bytes()
    (panel,) = structure_panels(directory, "", "", ("binder_0", "binder_0"))
    assert panel.label == "Design 1"
    assert [b.chain for b in panel.binder] == ["B", "D"]
    assert panel.sequences == (("B", "XX"), ("D", "X"))
    assert path.read_bytes() == original


def test_missing_or_ambiguous_roles_produce_no_invented_panel(tmp_path):
    assert not structure_panels(tmp_path / "absent", "", "", ())
    directory = tmp_path / "unassigned"
    (directory / "inference_samples").mkdir(parents=True)
    _save(directory, 0, _HEAD + _BODY + _STRANDS)
    assert not structure_panels(directory, "", "", ())


def test_pdf_has_three_images_printable_sequence_and_consistent_screen_number(tmp_path):
    directory = _directory(tmp_path)
    _save(directory, 0, _HEAD + _BODY + _STRANDS)
    (tmp_path / "original.cif").write_text(_HEAD + _BODY, encoding="utf-8")
    screen = {"call": "untested", "samples": [{"example_id": "binder_0"}]}
    (directory / "screen.json").write_text(json.dumps(screen))
    report = build_generation_report("Illustrated study", [RunInput(directory)])
    pdf = PdfReader(BytesIO(render_generation_report_pdf(report, DEFAULT_BENCHMARKS)))
    illustrated = next(p for p in pdf.pages if "ILLUSTRATED DESIGNS" in p.extract_text())
    assert len(illustrated.images) == 3
    operations = illustrated.get_contents().operations
    objects = illustrated["/Resources"]["/XObject"]
    assert sum(op == b"Do" and objects[args[0]]["/Subtype"] == "/Image" for args, op in operations) == 3
    assert sum(op == b"re" and args[3] == 2.5 for args, op in operations) == 2
    text = " ".join(illustrated.extract_text().split())
    for caption in (
        "Protein secondary structure",
        "H · Helix",
        "E · Sheet strand",
        "C · Coil",
        "Unassigned",
        "Dark blue marks the binder.",
        "Disease structure",
        "Binder detail",
        "Designed binder",
        "Bound complex",
        "Disease structure with binder",
        "Binder amino acid sequence",
        "Residue",
        "Sample 1",
    ):
        assert caption in text
    assert "2 binder residues" in text and "XX" in text and "XXX" not in text
    assert all(private not in text for private in ("binder_0", "private-run", "original.cif"))
    assert "Generation group unverified" in " ".join(p.extract_text() for p in pdf.pages)


def test_long_sequences_paginate_without_losing_or_duplicating_residues(tmp_path):
    directory = _directory(tmp_path)
    _save(directory, 0, _HEAD + _BODY + _STRANDS)
    (panel,) = structure_panels(directory, "", "", ())
    panel = replace(panel, sequences=(("B", "X" * 2003),))
    run = replace(sample_report().runs[0], structures=(panel,))
    pdf = PdfReader(BytesIO(render_generation_report_pdf(GenerationReport("Study", (run,)), ())))
    pages = [p.extract_text() for p in pdf.pages if "ILLUSTRATED DESIGNS" in p.extract_text()]
    assert len(pages) >= 2 and all("Binder amino acid sequence" in page for page in pages)
    assert "".join(pages).count("X") == 2003


def test_local_pairs_keep_different_inputs_separate_and_default_rates_historical():
    plain = replace(sample_report().runs[0], hotspot_conditioned=False)
    conditioned = replace(plain, hotspot_conditioned=True, generated=15)

    def comparison(other, benchmarks):
        report = GenerationReport("Study", (plain, other))
        pdf = PdfReader(BytesIO(render_generation_report_pdf(report, benchmarks)))
        text = next(p.extract_text() for p in pdf.pages if "Screening with and without hotspots" in p.extract_text())
        return " ".join(text.split())

    same = comparison(conditioned, DEFAULT_BENCHMARKS)
    assert "3/12 (25.0%)" in same and "3/15 (20.0%)" in same
    assert "No target in these runs" not in same
    assert "5/31 (16.1%)" in same and "23/70 (32.9%)" in same
    assert "Historical screening comparison" in same and "PD-L1 contact" in same
    different = comparison(replace(conditioned, chain="Z"), ())
    assert "No target in these runs has both generation groups" in different
    assert "Historical" not in different and "23/70" not in different


def test_saved_group_requires_matching_design_and_spec_evidence(tmp_path):
    directory = _directory(tmp_path)
    _save(directory, 0, _HEAD + _BODY)
    traces = directory / "research_traces"
    traces.mkdir()
    trace = traces / "result.json"
    spec = directory.with_suffix(".yaml")

    def group():
        return build_generation_report("Study", [RunInput(directory)]).runs[0].hotspot_conditioned

    assert group() is None
    record = {
        "example_id": "binder_0",
        "structure_file": "inference_samples/binder_0_generated.cif",
        "design_parameters": {"hotspot": "not_set", "spec_digest": hashlib.sha256(spec.read_bytes()).hexdigest()[:16]},
    }
    trace.write_text(json.dumps(record))
    assert group() is False
    spec.write_bytes(spec.read_bytes() + b"\n")
    assert group() is None
    spec.write_bytes(spec.read_bytes() + b"C_HOT:\n")
    digest = hashlib.sha256(spec.read_bytes()).hexdigest()
    record["design_parameters"] = {"hotspot": "recorded", "spec_digest": digest[:16]}
    trace.write_text(json.dumps(record))
    assert group() is None
    receipt = {
        "hotspot_selection": {"mode": "selected", "generation_spec_sha256": digest},
        "hotspot_conditioning": {"record": "fixture"},
    }
    directory.with_suffix(".job.json").write_text(json.dumps(receipt))
    assert group() is True
    record["structure_file"] = "different.cif"
    trace.write_text(json.dumps(record))
    assert group() is None
