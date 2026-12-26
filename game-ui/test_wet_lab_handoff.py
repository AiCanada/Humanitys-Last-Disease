"""Wet lab exports preserve molecular identity, recorded evidence and archive bytes."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from openpyxl import load_workbook
from pypdf import PdfReader

from rfproteina.disease import screen
from rfproteina.disease.archive import save_generation
from rfproteina.disease.archive_redaction import FILENAME, redact_cif_author
from rfproteina.disease.codon_design import DesignConstraintError
from rfproteina.disease.generation_report_data import RunInput, build_generation_report
from rfproteina.disease.generation_run_status import generation_run_status
from rfproteina.disease.handoff_molecules import identify
from rfproteina.disease.publish import scrub_for_upload
from rfproteina.utils.metrics_files import PRIMARY, RECEIPT, file_sha256, shard_record, verified_receipt, write_receipt

if __package__:
    from . import wet_lab_handoff as handoff
    from .library import scan_library
else:
    import wet_lab_handoff as handoff
    from library import scan_library


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def cif(chains: list[tuple[str, str, list[str], str]], *, author: bool = True) -> str:
    """A small but fully labelled mmCIF, with separate entity and residue identities."""
    lines = ["data_design"]
    if author:
        lines.append("_entry.author fixture-author")
    lines.extend(("loop_", "_entity.id", "_entity.type"))
    lines.extend(f"{index} {'polymer' if kind else 'non-polymer'}" for index, (_, kind, _, _) in enumerate(chains, 1))
    lines.extend(("loop_", "_struct_asym.id", "_struct_asym.entity_id"))
    lines.extend(f"{chain} {index}" for index, (chain, _, _, _) in enumerate(chains, 1))
    lines.extend(
        (
            "loop_",
            "_entity_poly.entity_id",
            "_entity_poly.type",
            "_entity_poly.pdbx_strand_id",
            "_entity_poly.pdbx_seq_one_letter_code",
        )
    )
    lines.extend(
        f"{index} '{kind}' {chain} '{sequence}'" for index, (chain, kind, _, sequence) in enumerate(chains, 1) if kind
    )
    lines.extend(("loop_", "_entity_poly_seq.entity_id", "_entity_poly_seq.num", "_entity_poly_seq.mon_id"))
    for index, (_, kind, residues, _) in enumerate(chains, 1):
        if kind:
            lines.extend(f"{index} {pos} {name}" for pos, name in enumerate(residues, 1))
    lines.extend(
        (
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.id",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_entity_id",
            "_atom_site.label_seq_id",
            "_atom_site.auth_asym_id",
            "_atom_site.auth_seq_id",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.occupancy",
            "_atom_site.pdbx_formal_charge",
            "_atom_site.pdbx_PDB_model_num",
        )
    )
    atom = 0
    for index, (chain, kind, residues, _) in enumerate(chains, 1):
        for pos, name in enumerate(residues, 1):
            atom += 1
            label = "P" if "ribonucleotide" in kind else "CA"
            element = "P" if label == "P" else "C"
            lines.append(
                f"ATOM {atom} {element} {label} {name} {chain} {index} {pos} {chain} {pos} "
                f"{pos * 3} {index * 5} 0 1 0 1"
            )
    return "\n".join(lines) + "\n"


PROTEIN = [("T", "polypeptide(L)", ["GLY", "ALA"], "GA"), ("B", "polypeptide(L)", ["ALA", "CYS"], "AC")]


def source_run(root: Path, name: str, *, stale: bool = False, legacy: bool = False, compressed: bool = False) -> Path:
    live = root / name
    samples = live / "inference_samples"
    samples.mkdir(parents=True)
    text = cif(PROTEIN)
    path = samples / ("binder_0_generated.cif.gz" if compressed else "binder_0_generated.cif")
    path.write_bytes(gzip.compress(text.encode()) if compressed else text.encode())
    stem = "gene_TEST_A"
    (live / f"{stem}.cif").write_text(cif([PROTEIN[0]]), encoding="utf-8")
    (live / f"{stem}.yaml").write_text(
        f"binder:\n  input: {stem}.cif\n  conditions:\n    C_SEQ:\n      true:\n        - select: \"sel('T')\"\n",
        encoding="utf-8",
    )
    table = live / "inference_metrics" / PRIMARY
    table.parent.mkdir()
    metric_text = (
        "example_id,designed_structure_path,chain_of_interest,pre_oracle_pass,ppi.pass,seed\n"
        f"binder_0,/home/fixture-user/runs/inference_samples/{path.name},B_1,1,0,77\n"
    )
    table.write_bytes(metric_text.encode())
    write_receipt(table.parent / RECEIPT, table, [], [])
    if stale:
        receipt = table.parent / RECEIPT
        receipt.write_text(
            receipt.read_text().replace(file_sha256(table), _sha(scrub_for_upload(metric_text))), encoding="utf-8"
        )
    digest = _sha(redact_cif_author(text)) if stale else _sha(text)
    raw_digest = digest if stale else file_sha256(path)
    methods = {}
    for method, score in (("esmfold2", 0.631234567891), ("boltz2_msa", 0.71), ("opendde", 0.12)):
        row = {
            "example_id": "binder_0",
            "method": method,
            "status": "scored",
            "design_sha256": raw_digest,
            "binder_chain": "B",
            "target_chains": ["T"],
            "metrics": {"ipsae_min": score, "iptm": 0.6, "target_aligned_binder_ca_rmsd": 1.17},
            "meets_campaign_thresholds": score >= 0.5,
            "corpus_provenance": {"corpus": method + "-fixture"},
        }
        methods[method] = {"method": method, "samples": [row]}
    sample = {"example_id": "binder_0", "gravy": -0.1428571428571}
    if not legacy:
        sample["design_text_sha256"] = digest
    (live / "screen.json").write_text(
        json.dumps(
            {
                "screen_version": 4 if legacy else 21,
                "call": "untested",
                "samples": [sample],
                "method_selection": {"selected": list(methods), "structure_measurements": methods},
            }
        ),
        encoding="utf-8",
    )
    (live / "experimental_validation.json").write_text(
        json.dumps({"binder_0": {"status": "measured", "value": 12.3456789, "unit": "nM"}}), encoding="utf-8"
    )
    return live


def archive_run(repository: Path, live: Path, target: str, *, binder_kind: str = "protein") -> Path:
    return save_generation(
        repository / "disease_runs",
        live,
        disease_name="Example study",
        disease_id="study",
        target_id=target,
        group="gene",
        entry_id="TEST",
        chain="A",
        binder_kind=binder_kind,
    )


def folders(repository: Path) -> dict[str, Path]:
    found = {}
    scan_library(repository, run_folders=found)
    return found


class HandoffTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name).resolve()

    def test_preview_indexes_each_run_once_and_preserves_repeated_records_in_order(self) -> None:
        class ReadOnce(list):
            reads = 0

            def __iter__(self):
                self.reads += 1
                return super().__iter__()

        for name in ("first", "second"):
            archive_run(self.root, source_run(self.root, name), name)
        review = handoff.review_runs(folders(self.root))
        for run in review.runs:
            original = run.candidates[0]
            run.candidates = [replace(original, id=str(i), example=str(i)) for i in range(75)]
            run.observations = ReadOnce(
                handoff.Observation("demo", "example.csv", "", key, {"record": n, "run": run.id})
                for key in ["", "0", "9", "74"] for n in [3, 1, 3]
            )
        preview = handoff.preview(review)
        for run in review.runs:
            self.assertEqual(run.observations.reads, 1)
            self.assertEqual(len(preview["run_evidence"][run.id]), 3)
        for row in preview["candidates"]:
            expected = [3, 1, 3] if row["example_id"] in {"0", "9", "74"} else []
            self.assertEqual([entry["record"]["record"] for entry in row["evidence"]], expected)
            self.assertTrue(all(e["record"]["run"] == row["run_id"] for e in row["evidence"]))

    def test_native_structure_receipts_preserve_exact_source_and_reject_stale_designs(self) -> None:
        from rfproteina.disease import bond_angle_screen, catalogue_history, pdbcheck_screen, screen_decisions
        from rfproteina.disease.corpus_provenance import declare

        for name in ("current", "stale"):
            folder = archive_run(self.root, source_run(self.root, name), name)
            design = folder / "inference_samples/binder_0_generated.cif"
            report = {
                "method": pdbcheck_screen.METHOD,
                "model_scope": pdbcheck_screen.MODEL_SCOPE,
                "scope": "run",
                "status": "reported",
                "attempted": 1,
                "reported": 1,
                "complete": 1,
                "provider": pdbcheck_screen.PROVIDER,
                "corpus_provenance": declare(pdbcheck_screen.METHOD),
                "samples": [{
                    "candidate_id": "binder_0",
                    "status": "reported",
                    "input_sha256": file_sha256(design),
                    "eligible_atoms": 4,
                    "eligible_chains": 2,
                    "steric": 1,
                    "tight": 0,
                    "polar": 0,
                    "carbon": 0,
                }],
            }
            angle_report = {
                **report,
                "method": bond_angle_screen.METHOD,
                "model_scope": bond_angle_screen.MODEL_SCOPE,
                "provider": bond_angle_screen.PROVIDER,
                "corpus_provenance": declare(bond_angle_screen.METHOD),
                "samples": [{
                    "candidate_id": "binder_0",
                    "status": "reported",
                    "input_sha256": file_sha256(design),
                    "reference_sha256": _sha("fixture CCD ideal references"),
                    "angle_count": 2,
                    "measured_angle_count": 2,
                    "missing_reference_count": 0,
                    "missing_connectivity_count": 0,
                    "unmeasurable_count": 0,
                    "intercomponent_angle_count": 0,
                    "components_without_reference": 0,
                    "mean_absolute_deviation_deg": 1.5,
                    "rms_deviation_deg": 1.5,
                    "max_absolute_deviation_deg": 1.5,
                }],
            }
            catalogue_history.save(folder, None, [{
                "id": "pdbcheck", "status": "reported", "measurement": report,
                "candidate_decisions": screen_decisions.evaluate("pdbcheck", report),
            }, {
                "id": "bond_angle", "status": "reported", "measurement": angle_report,
                "candidate_decisions": screen_decisions.evaluate("bond_angle", angle_report),
            }])
            if name == "stale":
                design.write_text(design.read_text().replace(" 3 5 0 1 0 1", " 4 5 0 1 0 1"), encoding="utf-8")

        review = handoff.review_runs(folders(self.root))
        preview = handoff.preview(review)["candidates"]
        expected = {}
        for candidate in preview:
            native = [row for row in candidate["evidence"] if row["method"] in {"pdbcheck", "bond_angle"}]
            self.assertEqual({row["method"] for row in native}, {"pdbcheck", "bond_angle"})
            stale = candidate["target"] == "stale"
            status = "unverified" if stale else "verified"
            expected[candidate["candidate_id"]] = status
            self.assertTrue(all(row["verification"] == status for row in native))
            methods = {m["method"]: m for m in candidate["computational_review"]["measurements"]}
            self.assertEqual(pdbcheck_screen.METHOD in methods, not stale)
            self.assertEqual(bond_angle_screen.METHOD in methods, not stale)
            if stale:
                self.assertEqual(candidate["pdbcheck_status"], "unresolved")
                self.assertEqual(candidate["pdbcheck_blocker"], "pdbcheck_result_unverified")
                self.assertEqual(candidate["pdbcheck_steric"], "")
                self.assertTrue(all(row["blocker"] == "screen_receipt_design_digest_mismatch" for row in native))
                self.assertNotIn("pdbcheck: fail", candidate["screen_summary"])
                self.assertIn("bond_angle: unverified", candidate["screen_summary"])
            else:
                self.assertEqual(candidate["pdbcheck_status"], "fail")
                self.assertEqual(candidate["pdbcheck_steric"], 1)
                self.assertEqual(methods[pdbcheck_screen.METHOD]["values"]["steric"], 1)
                self.assertEqual(methods[pdbcheck_screen.METHOD]["verdict"], "fail")
                self.assertEqual(methods[bond_angle_screen.METHOD]["verdict"], "descriptive")
                self.assertEqual(methods[bond_angle_screen.METHOD]["values"]["rms_deviation_deg"], 1.5)
                self.assertNotIn("criteria", methods[bond_angle_screen.METHOD])
                self.assertEqual(candidate["scientific_qualification_status"], "verified_fail")
                self.assertIn("pdbcheck_steric_limit", candidate["scientific_qualification_blockers"])
                self.assertIn("pdbcheck: fail", candidate["screen_summary"])
                self.assertIn("bond_angle: reported", candidate["screen_summary"])

        destination = self.root / "native_receipts.zip"
        handoff.create_package(review, list(expected), destination, title="Native receipts", review_layout=False,
                               benchmarks=False, language="en")
        with ZipFile(destination) as archive:
            for method in ("pdbcheck", "bond_angle"):
                (method_file,) = [name for name in archive.namelist() if name.startswith(f"evidence/methods/{method}-")]
                method_rows = list(csv.DictReader(io.StringIO(archive.read(method_file).decode())))
                candidate_rows = [row for row in method_rows if row["scope"] == "candidate"]
                self.assertTrue(candidate_rows)
                for row in candidate_rows:
                    self.assertEqual(row["verification"], expected[row["candidate_id"]])
                    self.assertTrue(row["source_sha256"])
                if method == "bond_angle":
                    self.assertTrue(any(row["field"] == "/reference_sha256"
                                        and row["value"] == _sha("fixture CCD ideal references")
                                        for row in candidate_rows))
            statuses = list(csv.DictReader(io.StringIO(archive.read("evidence/evidence_status.csv").decode())))
            for method in ("pdbcheck", "bond_angle"):
                self.assertEqual({row["candidate_id"]: row["status"] for row in statuses
                                  if row["evidence"] == "native_screen_receipt" and row["scope"] == "candidate"
                                  and row["method"] == method}, expected)
            manifests = list(csv.DictReader(io.StringIO(archive.read("artifacts.csv").decode())))
            receipts = [row for row in manifests if row["kind"] == "run_provenance"
                        and row["source"].startswith("screen_picker_history/")]
            self.assertEqual(len(receipts), 2)
            for receipt in receipts:
                self.assertEqual(hashlib.sha256(archive.read(receipt["path"])).hexdigest(), receipt["exported_sha256"])

    def test_target_interface_attribution_withholds_carrier_only_verified_passer(self) -> None:
        live = source_run(self.root, "fusion")
        model_path = live / "inference_samples/binder_0_generated.cif"
        model = model_path.read_text().replace("B 1 3 10 0", "B 1 3 8 0")
        model_path.write_text(model, encoding="utf-8")
        target_path = live / "gene_TEST_A.cif"
        target_path.write_text(target_path.read_text() + "\n" + "\n".join([
            "loop_", "_struct_ref.id", "_struct_ref.db_name", "_struct_ref.pdbx_db_accession",
            "1 UNP P0AEX9", "2 UNP P42858", "loop_", "_struct_ref_seq.ref_id",
            "_struct_ref_seq.pdbx_strand_id", "_struct_ref_seq.pdbx_db_accession", "_struct_ref_seq.seq_align_beg",
            "_struct_ref_seq.seq_align_end", "1 T P0AEX9 1 1", "2 T P42858 2 2", "",
        ]), encoding="utf-8")
        screen_path = live / "screen.json"
        saved = json.loads(screen_path.read_text())
        saved["samples"][0]["design_text_sha256"] = _sha(model)
        for method in saved["method_selection"]["structure_measurements"].values():
            method["samples"][0]["design_sha256"] = file_sha256(model_path)
        screen_path.write_text(json.dumps(saved), encoding="utf-8")
        archive_run(self.root, live, "P42858")
        review = handoff.review_runs(folders(self.root))
        row = handoff.preview(review)["candidates"][0]
        self.assertEqual(row["refold_status"], "pass")
        self.assertTrue(row["selectable"])
        self.assertFalse(row["suggested"])
        self.assertEqual(row["target_interface_status"], "carrier_contact_only")
        assessment = row["computational_review"]
        self.assertEqual(assessment["scope"], "computational")
        self.assertEqual(assessment["verdict"], "fail")
        self.assertIn("target_interface_carrier_only", assessment["blockers"])
        (contact,) = [m for m in assessment["measurements"] if m.get("intended_accession") == "P42858"]
        self.assertEqual(contact["values"]["fusion_carrier"], 1)
        self.assertEqual(contact["values"]["intended"], 0)
        self.assertEqual(contact["distance_angstrom"], 4.0)
        self.assertEqual(row["scientific_qualification_status"], "verified_fail")
        self.assertIn("target_interface_carrier_only", row["gaps"])
        self.assertEqual(row["target_interface_accession"], "P42858")
        self.assertEqual(row["target_interface_intended_pairs"], 0)
        self.assertEqual(row["target_interface_carrier_pairs"], 1)
        observation = next(item for item in row["evidence"] if item["method"] == "target_interface_attribution")
        self.assertEqual(observation["verification"], "verified")
        self.assertEqual(observation["record"]["heavy_atom_pairs"]["fusion_carrier"], 1)
        self.assertEqual(observation["record"]["heavy_atom_pairs"]["intended"], 0)
        destination = self.root / "fusion.zip"
        handoff.create_package(review, [row["candidate_id"]], destination, title="Fusion", review_layout=False,
                               benchmarks=False, language="en")
        with ZipFile(destination) as archive:
            (method_file,) = [name for name in archive.namelist()
                              if name.startswith("evidence/methods/target_interface_attribution-")]
            rows = list(csv.DictReader(io.StringIO(archive.read(method_file).decode())))
            self.assertTrue(all(reading["verification"] == "verified" for reading in rows))
            self.assertTrue(all(reading["source_sha256"] for reading in rows))
            statuses = list(csv.DictReader(io.StringIO(archive.read("evidence/evidence_status.csv").decode())))
            self.assertTrue(any(item["evidence"] == "target_interface_attribution" and
                                item["blocker"] == "target_interface_carrier_only" for item in statuses))

    def test_calibrated_geometry_and_scientific_qualification_use_current_receipts(self) -> None:
        import math

        from rfproteina.disease import bond_angle_calibration as bc
        from rfproteina.disease import bond_angle_screen as ba
        from rfproteina.disease import catalogue_history, screen_decisions, screen_panel

        clean = {**bc._identity(), "status": "reported", "reference_sha256": _sha("calibrated reference"),
                 "angle_count": 2, "measured_angle_count": 2, "missing_reference_count": 0,
                 "missing_connectivity_count": 0, "unmeasurable_count": 0, "components_without_reference": 0}
        failing = {**clean, "outlier_count": 1, "rms_z": math.sqrt(13), "max_absolute_z": 5.0,
                   "outlier_details": [{"chain": "B", "residue": "1", "insertion_code": "", "comp_id": "ALA",
                                        "atoms": ["C", "CA", "N"], "observed_deg": 125.0,
                                        "reference_deg": 100.0, "esd_deg": 5.0, "z": 5.0}],
                   "outlier_details_omitted": 0}
        passing = {**clean, "outlier_count": 0, "rms_z": math.sqrt(2.5), "max_absolute_z": 2.0}
        partial = {**failing, "status": "partial", "angle_count": 3, "missing_reference_count": 1}

        def save_angle(
            folder: Path, values: dict | None, scope: str | None = None, *, partial_ccd: bool = False
        ) -> None:
            design = folder / "inference_samples/binder_0_generated.cif"
            model = {"candidate_id": "binder_0", "status": "reported", "input_sha256": file_sha256(design),
                     "reference_sha256": _sha("CCD reference"), "angle_count": 2, "measured_angle_count": 2,
                     "missing_reference_count": 0, "missing_connectivity_count": 0, "unmeasurable_count": 0,
                     "intercomponent_angle_count": 1, "components_without_reference": 0,
                     "mean_absolute_deviation_deg": 3.0, "rms_deviation_deg": 3.0, "max_absolute_deviation_deg": 3.0}
            if values is not None:
                model["calibrated"] = values
            report = {"method": ba.METHOD, "model_scope": ba.MODEL_SCOPE, "scope": "candidate" if scope else "run",
                      "status": "reported", "provider": ba.PROVIDER, "attempted": 1, "reported": 1, "complete": 1,
                      "samples": [model]}
            if partial_ccd:
                model.update(status="partial", angle_count=3, unmeasurable_count=1)
                report.update(status="partial", complete=0)
            catalogue_history.save(folder, scope, [{"id": ba.METHOD_ID, "status": report["status"],
                                                    "measurement": report,
                                                    "candidate_decisions": screen_decisions.evaluate(
                                                        ba.METHOD_ID, report, example="binder_0" if scope else None)}])

        pinned_failure = {**failing, "reference_sha256": bc.pinned_reference_digest({"ALA", "CYS", "GLY"})}
        pinned_partial = {**partial, "reference_sha256": pinned_failure["reference_sha256"]}
        for name, values in (("old", None), ("fail", pinned_failure), ("pass", passing), ("partial", partial),
                             ("conflict", failing), ("stale", failing), ("wrong_table", failing),
                             ("incomplete", pinned_partial)):
            folder = archive_run(self.root, source_run(self.root, name), name)
            save_angle(folder, values, partial_ccd=name == "incomplete")
            if name == "conflict":
                save_angle(folder, passing, screen_panel.candidates_for(folder)[0].key)
            if name == "stale":
                design = folder / "inference_samples/binder_0_generated.cif"
                design.write_text(design.read_text().replace(" 3 5 0 1 0 1", " 4 5 0 1 0 1"), encoding="utf-8")
        review = handoff.review_runs(folders(self.root))
        rows = {row["target"]: row for row in handoff.preview(review)["candidates"]}
        self.assertEqual(rows["old"]["calibrated_bond_angle_status"], "not_recorded")
        self.assertEqual(rows["fail"]["calibrated_bond_angle_status"], "fail")
        self.assertEqual(rows["fail"]["scientific_qualification_status"], "verified_fail")
        for name in ("old", "wrong_table", "conflict", "stale"):
            self.assertNotIn(bc.CALIBRATION_METHOD, {
                m["method"] for m in rows[name]["computational_review"]["measurements"]
            }, name)
        self.assertEqual(rows["fail"]["computational_verdict"], "fail")
        (calibration,) = [m for m in rows["fail"]["computational_review"]["measurements"]
                          if m["method"] == bc.CALIBRATION_METHOD]
        self.assertEqual(calibration["reference_sha256"], pinned_failure["reference_sha256"])
        self.assertEqual(calibration["values"]["outlier_count"], 1)
        self.assertEqual(calibration["criteria"], bc.CALIBRATION_BARS)
        incomplete = rows["incomplete"]
        self.assertIs(incomplete["calibrated_bond_angle_reference_match"], True)
        self.assertEqual(incomplete["computational_verdict"], "unresolved")
        measurements = {m["method"]: m for m in incomplete["computational_review"]["measurements"]}
        self.assertEqual(measurements[ba.METHOD]["coverage"], "partial")
        self.assertEqual(measurements[ba.METHOD]["verdict"], "descriptive")
        self.assertEqual(measurements[ba.METHOD]["values"]["unmeasurable_count"], 1)
        self.assertEqual(measurements[bc.CALIBRATION_METHOD]["coverage"], "partial")
        self.assertEqual(measurements[bc.CALIBRATION_METHOD]["verdict"], "unresolved")
        self.assertEqual(measurements[bc.CALIBRATION_METHOD]["values"]["outlier_count"], 1)
        self.assertIs(rows["fail"]["calibrated_bond_angle_reference_match"], True)
        self.assertEqual(rows["wrong_table"]["calibrated_bond_angle_status"], "fail")
        self.assertIs(rows["wrong_table"]["calibrated_bond_angle_reference_match"], False)
        self.assertEqual(rows["wrong_table"]["scientific_qualification_status"], "incomplete")
        self.assertIn("calibrated_bond_angle_reference_mismatch",
                      rows["wrong_table"]["scientific_qualification_blockers"])
        self.assertNotIn("calibrated_bond_angle_outlier_limit",
                         rows["wrong_table"]["scientific_qualification_blockers"])
        self.assertFalse(rows["wrong_table"]["suggested"])
        self.assertEqual(rows["fail"]["refold_status"], "pass")
        self.assertFalse(rows["fail"]["suggested"])
        self.assertEqual(rows["pass"]["calibrated_bond_angle_status"], "pass")
        self.assertEqual(rows["pass"]["scientific_qualification_status"], "incomplete")
        self.assertIn("calibrated_bond_angle_reference_mismatch", rows["pass"]["scientific_qualification_blockers"])
        self.assertIs(rows["pass"]["calibrated_bond_angle_reference_match"], False)
        self.assertEqual(rows["pass"]["calibrated_bond_angle_outliers"], 0)
        self.assertEqual(rows["fail"]["calibrated_bond_angle_outliers"], 1)
        self.assertIn("1 with |Z| > 4", rows["fail"]["calibrated_bond_angle_summary"])
        self.assertIn("local limit 0", rows["fail"]["calibrated_bond_angle_summary"])
        self.assertEqual(rows["conflict"]["calibrated_bond_angle_summary"], "")
        self.assertTrue(rows["pass"]["suggested"])
        self.assertEqual(rows["partial"]["calibrated_bond_angle_status"], "unresolved")
        self.assertEqual(rows["partial"]["calibrated_bond_angle_missing_reference"], 1)
        self.assertIn("Angles without a reference 1", rows["partial"]["calibrated_bond_angle_summary"])
        self.assertEqual(rows["partial"]["calibrated_bond_angle_blocker"], "calibrated_bond_angle_incomplete_coverage")
        self.assertEqual(rows["conflict"]["calibrated_bond_angle_status"], "unresolved")
        self.assertEqual(rows["conflict"]["calibrated_bond_angle_blocker"],
                         "calibrated_bond_angle_conflicting_receipts")
        self.assertFalse(rows["conflict"]["suggested"])
        self.assertEqual(rows["stale"]["calibrated_bond_angle_blocker"], "calibrated_bond_angle_result_unverified")
        self.assertEqual(rows["stale"]["scientific_qualification_status"], "incomplete")
        output = self.root / "qualification.zip"
        handoff.create_package(review, [rows["fail"]["candidate_id"]], output, title="Geometry qualification",
                               review_layout=False, benchmarks=False, language="en")
        with ZipFile(output) as archive:
            (method_file,) = [name for name in archive.namelist()
                              if name.startswith(f"evidence/methods/{bc.CALIBRATION_METHOD}-")]
            evidence = list(csv.DictReader(io.StringIO(archive.read(method_file).decode())))
            criteria = {row["field"]: (row["operator"], row["threshold"]) for row in evidence}
            self.assertEqual(criteria["/max_absolute_z"], ("<=", "4.0"))
            self.assertEqual(criteria["/outlier_count"], ("<=", "0"))
            self.assertEqual(criteria["/rms_z"], ("", ""))
            for field, unit in (("/rms_z", "dimensionless"), ("/max_absolute_z", "dimensionless"),
                                ("/threshold_sigma", "dimensionless"), ("/outlier_count", "count"),
                                ("/outlier_details/0/observed_deg", "degrees"),
                                ("/outlier_details/0/z", "dimensionless")):
                self.assertTrue(any(row["verification"] == "verified" and row["field"] == field and row["unit"] == unit
                                    for row in evidence), field)
            statuses = list(csv.DictReader(io.StringIO(archive.read("evidence/evidence_status.csv").decode())))
            self.assertTrue(any(item["evidence"] == "scientific_qualification" and item["status"] == "verified_fail"
                                for item in statuses))

    def test_reviewed_candidate_requires_current_end_to_end_evidence(self) -> None:
        from rfproteina.disease import bond_angle_calibration as bc
        from rfproteina.disease import bond_angle_screen as ba
        from rfproteina.disease import catalogue_history, pdbcheck_screen, screen_decisions

        live = source_run(self.root, "reviewed")
        model_path = live / "inference_samples/binder_0_generated.cif"
        model = model_path.read_text().replace("B 1 3 10 0", "B 1 3 8 0")
        model_path.write_bytes(model.encode())
        target_path = live / "gene_TEST_A.cif"
        target_path.write_text(target_path.read_text() + "\n" + "\n".join([
            "loop_", "_struct_ref.id", "_struct_ref.db_name", "_struct_ref.pdbx_db_accession",
            "1 UNP P42858", "loop_", "_struct_ref_seq.ref_id", "_struct_ref_seq.pdbx_strand_id",
            "_struct_ref_seq.pdbx_db_accession", "_struct_ref_seq.seq_align_beg", "_struct_ref_seq.seq_align_end",
            "1 T P42858 1 2", "",
        ]), encoding="utf-8")
        screen_path = live / "screen.json"
        saved = json.loads(screen_path.read_text())
        saved["samples"][0]["design_text_sha256"] = _sha(model)
        for method in saved["method_selection"]["structure_measurements"].values():
            method["samples"][0]["design_sha256"] = file_sha256(model_path)
        screen_path.write_text(json.dumps(saved), encoding="utf-8")
        folder = archive_run(self.root, live, "P42858")
        digest = file_sha256(folder / "inference_samples/binder_0_generated.cif")
        meta = {"candidate_id": "binder_0", "input_sha256": digest, "status": "reported"}
        counts = {"angle_count": 2, "measured_angle_count": 2, "missing_reference_count": 0,
                  "missing_connectivity_count": 0, "unmeasurable_count": 0, "components_without_reference": 0}
        angle = {**meta, **counts, "reference_sha256": _sha("CCD reference"), "intercomponent_angle_count": 1,
                 "mean_absolute_deviation_deg": 2.0, "rms_deviation_deg": 2.0, "max_absolute_deviation_deg": 2.0,
                 "calibrated": {**bc._identity(), **counts, "status": "reported", "rms_z": 1.0,
                                "max_absolute_z": 1.0, "outlier_count": 0,
                                "reference_sha256": bc.pinned_reference_digest({"ALA", "CYS", "GLY"})}}
        contacts = {**meta, "steric": 0, "tight": 0, "polar": 1, "carbon": 0, "eligible_atoms": 4, "eligible_chains": 2}
        for provider, sample in ((pdbcheck_screen, contacts), (ba, angle)):
            report = {"method": provider.METHOD, "model_scope": provider.MODEL_SCOPE, "scope": "run",
                      "status": "reported", "provider": provider.PROVIDER, "attempted": 1, "reported": 1,
                      "complete": 1, "samples": [sample]}
            catalogue_history.save(folder, None, [{
                "id": provider.METHOD_ID, "status": "reported", "measurement": report,
                "candidate_decisions": screen_decisions.evaluate(provider.METHOD_ID, report),
            }])
        fields = {"target": "P42858", "entry_id": "TEST", "target_chain": "A", "decoded_design_sha256": digest,
                  "assay_id": "fixture", "protocol_id": "test", "method": "fixture", "endpoint": "score", "unit": "u"}
        bench = folder / "experimental_validation.json"
        bench.write_text(json.dumps({"binder_0": {**fields, "status": "measured", "controls_status": "pass",
                                                 "value": 1.5}}), encoding="utf-8")
        receipt = folder / "experimental_qualification.json"
        decision = {**fields, "review_id": "audit-test", "operator": "<=", "threshold": 2.0, "decision": "pass"}
        document = {"schema_version": 1, "experimental_validation_sha256": file_sha256(bench),
                    "reviews": {"binder_0": decision, "unrelated": {"comment": "never-export-this"}}}
        locations = folders(self.root)

        def snapshot() -> tuple[handoff.Review, dict]:
            review = handoff.review_runs(locations)
            return review, handoff.preview(review)["candidates"][0]

        _, pending = snapshot()
        self.assertEqual(pending["scientific_qualification_status"], "incomplete")
        self.assertEqual(pending["computational_verdict"], "pass")
        self.assertEqual(pending["experimental_review_status"], "not_recorded")
        receipt.write_text(json.dumps(document), encoding="utf-8")
        review, row = snapshot()
        self.assertEqual(row["scientific_qualification_blockers"], "")
        self.assertEqual(row["scientific_qualification_status"], "verified_pass")
        self.assertEqual(row["experimental_review_status"], "pass")
        self.assertEqual(row["pdbcheck_status"], "pass")
        self.assertIs(row["calibrated_bond_angle_reference_match"], True)
        candidate = review.runs[0].candidates[0]
        for changes in ({"screen_status": "unverified"}, {"reference_matches": False},
                        {"target_interface": {}}, {"pdbcheck": {}}, {"refold_status": "unresolved"},
                        {"pdbcheck": {**contacts, "tight": 1}}):
            self.assertEqual(replace(candidate, **changes).scientific_qualification_status, "incomplete")
        destination = self.root / "reviewed.zip"
        handoff.create_package(review, [row["candidate_id"]], destination, title="Reviewed record",
                               review_layout=False, benchmarks=False, language="en")
        with ZipFile(destination) as archive:
            evidence = archive.read("evidence/experimental_records.csv").decode()
            self.assertIn(file_sha256(receipt), evidence)
            self.assertIn(file_sha256(bench), evidence)
            self.assertIn("audit-test", evidence)
            self.assertNotIn("never-export-this", evidence)
            self.assertIn("verified_pass", archive.read("candidates.csv").decode())
        decision.update(threshold=1.0, decision="fail")
        receipt.write_text(json.dumps(document), encoding="utf-8")
        _, failed = snapshot()
        self.assertEqual(failed["scientific_qualification_status"], "verified_fail")
        self.assertEqual(failed["computational_verdict"], "pass")
        self.assertEqual(failed["computational_review"]["experimental_review_status"], "fail")
        self.assertFalse(failed["suggested"])
        self.assertIn("experimental_criterion_failed", failed["scientific_qualification_blockers"])
        bench.write_text(bench.read_text() + "\n", encoding="utf-8")
        _, stale = snapshot()
        self.assertEqual(stale["scientific_qualification_status"], "incomplete")
        self.assertIn("experimental_review_source_mismatch", stale["scientific_qualification_blockers"])

    def test_nested_workflows_never_share_metrics_or_predictions(self) -> None:
        folder = archive_run(self.root, source_run(self.root, "nested"), "Study")
        child = folder / "inference_samples" / "child" / "run"
        child_design = child / "inference_samples/binder_0_generated.cif"
        child_design.parent.mkdir(parents=True)
        child_design.write_text(cif(PROTEIN).replace("B 1 3 10 0", "B 1 3 9 0"), encoding="utf-8")
        table = child / "inference_metrics" / PRIMARY
        table.parent.mkdir()
        table.write_text("example_id,designed_structure_path,chain_of_interest,seed\n"
                         "binder_0,inference_samples/binder_0_generated.cif,B_1,100\n", encoding="utf-8")
        write_receipt(table.parent / RECEIPT, table, [], [])
        missing = folder / "inference_samples/other/run/inference_samples/binder_0_generated.cif"
        missing.parent.mkdir(parents=True)
        missing.write_text(cif(PROTEIN), encoding="utf-8")
        result = handoff.preview(handoff.review_runs(folders(self.root)))
        rows = {row["original_structure"]: row for row in result["candidates"]}
        self.assertEqual(len(rows), 3)
        self.assertEqual(len({row["candidate_id"] for row in rows.values()}), 3)
        parent = rows["inference_samples/binder_0_generated.cif"]["metrics"]
        nested = rows[child_design.relative_to(folder).as_posix()]["metrics"]
        missing_metrics = rows[missing.relative_to(folder).as_posix()]["metrics"]
        self.assertEqual([m["values"]["seed"] for m in parent if m["values"]], ["77"])
        self.assertEqual([m["values"]["seed"] for m in nested if m["status"] == "verified"], ["100"])
        self.assertTrue(all(m["source"].startswith("inference_samples/child/run/") for m in nested))
        self.assertTrue(all(m["status"] == "missing" and not m["values"] for m in missing_metrics))

    def test_new_archive_preserves_original_receipts_and_verified_refold_votes(self) -> None:
        live = source_run(self.root, "live")
        source = live / "inference_samples/binder_0_generated.cif"
        table = live / "inference_metrics" / PRIMARY
        shard = table.parent / "individual_job_results" / "job-per_example_metrics.csv"
        shard.parent.mkdir()
        shard.write_bytes(table.read_bytes())
        with shard.open("rb") as stream:
            write_receipt(table.parent / RECEIPT, table, [shard_record(shard, stream)], [])
        screen_path = live / "screen.json"
        saved = json.loads(screen_path.read_text())
        record = saved["method_selection"]["structure_measurements"]["esmfold2"]["samples"][0]
        attempt = live / "binder_refolds/esmfold2" / _sha("binder_0") / "attempt"
        attempt.mkdir(parents=True)
        prediction_text = cif(PROTEIN).replace(" 3 5 0 1 0 1", " 33 5 0 1 0 1")
        (attempt / "prediction.cif").write_text(prediction_text, encoding="utf-8")
        (attempt / "confidence.json").write_text('{"iptm":0.6,"pae":[[0.0,1.234567891]]}', encoding="utf-8")
        record.update(
            artifacts_directory=attempt.relative_to(live).as_posix(),
            chain_mapping={"T": "T", "B": "B"},
            artifacts={"prediction": "prediction.cif", "confidence": "confidence.json"},
        )
        (attempt / "screen_result.json").write_text(json.dumps(record), encoding="utf-8")
        screen_path.write_text(json.dumps(saved), encoding="utf-8")
        run = archive_run(self.root, live, "TARGET1")
        archived = run / "inference_samples" / source.name
        archived_table = run / "inference_metrics" / PRIMARY
        self.assertNotEqual(file_sha256(source), file_sha256(archived))
        self.assertNotEqual(file_sha256(table), file_sha256(archived_table))
        self.assertEqual((table.parent / RECEIPT).read_bytes(), (archived_table.parent / RECEIPT).read_bytes())
        self.assertEqual((live / "screen.json").read_bytes(), (run / "screen.json").read_bytes())
        self.assertEqual(generation_run_status(run)["screening"]["verified_digest"], 1)
        self.assertIsNone(verified_receipt(archived_table.parent, file_sha256(archived_table))[1])
        self.assertEqual(screen._metric_rows(run)[0]["seed"], "77")
        generation = build_generation_report("Verified", [RunInput(run)]).runs[0]
        self.assertEqual(generation.refolds.passed, 1)
        self.assertEqual(set(generation.structures[0].scores), {"esmfold2", "boltz2_msa", "opendde"})
        receipt = json.loads((run / FILENAME).read_text())
        self.assertEqual(receipt["files"]["inference_samples/" + source.name]["original_sha256"], file_sha256(source))
        review = handoff.review_runs(folders(self.root))
        row = handoff.preview(review)["candidates"][0]
        self.assertTrue(row["suggested"], row)
        self.assertEqual([item["verdict"] for item in row["refolds"]], ["pass", "pass", "fail"])
        self.assertEqual(row["refolds"][0]["metrics"]["ipsae_min"], 0.631234567891)
        self.assertTrue(any(item["available"] == ["prediction", "confidence"] for item in row["artifacts"]))
        destination = self.root / "verified.zip"
        handoff.create_package(
            review,
            [row["candidate_id"]],
            destination,
            title="Verified",
            review_layout=False,
            benchmarks=False,
            language="en",
        )
        with ZipFile(destination) as archive:
            (prediction,) = [path for path in archive.namelist() if path.endswith("/prediction.cif")]
            self.assertEqual(archive.read(prediction), redact_cif_author(prediction_text).encode())
            (confidence,) = [path for path in archive.namelist() if path.endswith("/confidence.json")]
            self.assertEqual(json.loads(archive.read(confidence))["pae"][0][1], 1.234567891)
        metadata = run / "generation.json"
        changed = json.loads(metadata.read_text())
        changed["run_id"] = "another-run"
        metadata.write_text(json.dumps(changed))
        self.assertEqual(generation_run_status(run)["screening"]["stale"], 1)

    def test_stale_source_not_promoted_even_when_redaction_produces_recorded_digest(self) -> None:
        run = archive_run(self.root, source_run(self.root, "live", stale=True), "TARGET1")
        table = run / "inference_metrics" / PRIMARY
        self.assertEqual(verified_receipt(table.parent, file_sha256(table))[1], "metrics_provenance_mismatch")
        self.assertEqual(generation_run_status(run)["screening"]["stale"], 1)
        candidate = handoff.preview(handoff.review_runs(folders(self.root)))["candidates"][0]
        self.assertTrue(candidate["selectable"])
        self.assertFalse(candidate["suggested"])
        self.assertEqual(candidate["screen_status"], "unverified")
        self.assertEqual(candidate["computational_review_status"], "untested")
        self.assertEqual(candidate["computational_review"]["measurements"], [])

    def test_review_verifies_each_source_and_omits_decisions_and_configuration(self) -> None:
        folder = archive_run(self.root, source_run(self.root, "checked"), "TARGET1")
        review = handoff.review_runs(folders(self.root))
        run, = review.runs
        candidate, = run.candidates
        table, = [m for m in candidate.metrics if m["stage"] == "generation"]
        self.assertEqual(table["status"], "verified")
        observed = {"quality.score": "1.2", "quality.count": "0"}
        table["values"].update({
            **observed, "quality.seed": "42", "quality.run_seed": "13", "quality.foo_pass": "1",
            "generation.replicate": "6", "config.depth": "8", "args.depth": "9",
            "quality.threshold": "42", "quality.invalid": "NaN", "quality.infinite": "Inf",
            "quality.score_cutoff": "1", "quality.threshold_nm": "100", "quality.example_id": "42",
            "quality.replicate": "1", "quality.is_pass_flag": "1", "quality.decision": "1",
            "quality.verdict": "1", "quality.metadata.size": "7", "quality. value": "0",
        })
        candidate.metrics.extend([
            {**table, "blocker": "metrics_row_ambiguous", "values": {"foreign.score": "17"}},
            {**table, "status": "unverified", "values": {"stale.score": "17"}},
        ])
        row, = handoff.preview(review)["candidates"]
        assessment = row["computational_review"]
        self.assertEqual(assessment["review_status"], "reviewed")
        self.assertEqual(assessment["verdict"], "unresolved")
        self.assertEqual(assessment["decoded_design_sha256"], candidate.decoded_sha)
        self.assertEqual(assessment["candidate_id"], row["candidate_id"])
        self.assertEqual(assessment["run_id"], row["run_id"])
        self.assertEqual(row["computational_measurement_sets"], len(assessment["measurements"]))
        methods = {m["method"]: m for m in assessment["measurements"]}
        self.assertEqual(set(methods), {"quality", "Sequence", "esmfold2", "boltz2_msa", "opendde"})
        self.assertEqual(methods["quality"]["values"], observed)
        self.assertEqual(methods["Sequence"]["values"], {"gravy": -0.1428571428571})
        self.assertEqual(methods["Sequence"]["verdict"], "descriptive")
        self.assertTrue(methods["esmfold2"]["criteria"])
        for item in methods.values():
            self.assertTrue(item["sources"])
            for source in item["sources"]:
                self.assertEqual(source["sha256"], file_sha256(folder / source["path"]))

    def test_review_keeps_sample_methods_separate_and_uses_only_the_saved_design(self) -> None:
        live = source_run(self.root, "embedded")
        path = live / "screen.json"
        saved = json.loads(path.read_text())
        sample = saved["samples"][0]
        sample["modality_screen"] = {
            "binder_kind": "protein", "length": 2, "molecular_weight_source": "iupac_conventional",
            "molecular_weight": 192.2, "extinction_source": "pace_1995", "extinction_280_reduced": 0,
            "extinction_280_cystine": 0, "absorbance_280_reduced": None, "absorbance_280_cystine": False,
            "cutoff": 100, "passed": True,
        }
        sample["chemical_liability"] = {"pka_set": "bjellqvist_1994", "isoelectric_point": 5.5, "net_charge_ph74": -0.2}
        sample["interface_quality"] = {
            "method": "biotite_sasa_kdtree_v3", "binder_chain": "B", "interface_atom_contacts": 3,
            "sc_method": "other", "shape_complementarity": 0.2,
        }
        saved["modality_screen"] = {**sample["modality_screen"], "molecular_weight": 999}
        path.write_text(json.dumps(saved))
        folder = archive_run(self.root, live, "TARGET1")
        review = handoff.review_runs(folders(self.root))
        row, = handoff.preview(review)["candidates"]
        assessment = row["computational_review"]
        reports = [r for r in assessment["measurements"] if "screen_section" in r]
        self.assertEqual(len(reports), 4)
        self.assertEqual({r["method"]: r["values"] for r in reports}, {
            "iupac_conventional": {"molecular_weight": 192.2},
            "pace_1995": {"extinction_280_reduced": 0, "extinction_280_cystine": 0},
            "bjellqvist_1994": {"isoelectric_point": 5.5, "net_charge_ph74": -0.2},
            "biotite_sasa_kdtree_v3": {"interface_atom_contacts": 3},
        })
        source = {"path": "screen.json", "sha256": file_sha256(folder / "screen.json")}
        for report in reports:
            self.assertEqual(report["sources"], [source])
            self.assertEqual(sample[report["screen_section"]][report["method_field"]], report["method"])
            self.assertEqual((report["chain"], report["input_basis"], report["verdict"]),
                             ("B", "saved_design", "descriptive"))
        self.assertEqual(assessment["verdict"], "unresolved")
        self.assertEqual(assessment["experimental_review_status"], "not_recorded")
        self.assertEqual(row["scientific_qualification_status"], "incomplete")

    def test_sample_reports_reject_unmatched_or_incomplete_sources(self) -> None:
        live = source_run(self.root, "unmatched")
        path = live / "screen.json"
        saved = json.loads(path.read_text())
        sample = saved["samples"][0]
        sample["interface_quality"] = {
            "method": "biotite_sasa_kdtree_v3", "binder_chain": "T", "interface_atom_contacts": 5,
        }
        sample["chemical_liability"] = {"pka_set": "bjellqvist_1994", "isoelectric_point": 7, "blocker": "missing"}
        sample["modality_screen"] = {
            "binder_kind": "protein", "length": 3, "molecular_weight_source": "iupac_conventional",
            "molecular_weight": 11, "extinction_280_reduced": 5,
        }
        path.write_text(json.dumps(saved))
        archive_run(self.root, live, "TARGET1")
        review = handoff.review_runs(folders(self.root))
        run, = review.runs
        candidate, = run.candidates
        own = {r.method: r.record["record"] for r in run.observations
               if r.example == candidate.example and not r.locator and "record" in r.record}

        def reported_methods() -> set[str]:
            row, = handoff.preview(review)["candidates"]
            return {r["method"] for r in row["computational_review"]["measurements"] if "screen_section" in r}

        self.assertEqual(reported_methods(), set())
        own["modality_screen"]["length"] = 2
        self.assertEqual(reported_methods(), {"iupac_conventional"})
        own["modality_screen"]["extinction_source"] = "unknown"
        own["modality_screen"]["molecular_weight_source"] = "unknown"
        self.assertEqual(reported_methods(), set())
        own["modality_screen"]["extinction_source"] = "pace_1995"
        own["modality_screen"]["input_sha256"] = "3" * 64
        self.assertEqual(reported_methods(), set())
        del own["modality_screen"]["input_sha256"]
        self.assertEqual(reported_methods(), {"pace_1995"})
        candidate.screen_status = "unverified"
        self.assertEqual(reported_methods(), set())

    def test_public_reference_is_optional_pinned_and_never_a_candidate_result(self) -> None:
        archive_run(self.root, source_run(self.root, "missing", stale=True), "P24394")
        locations = folders(self.root)
        context = {"scope": "deposited_target_only", "status": "alternate_mapping",
                   "sifts_accession": "P24394", "deposited_accessions": ["Q53EP8"], "response_sha256": "1" * 64}
        unmapped = {"status": "untested", "blocker": "target_interface_intended_reference_unmapped"}
        with (patch.object(handoff.target_interface_attribution, "measure", return_value=unmapped),
              patch.object(handoff.handoff_reference, "lookup", return_value=context) as lookup):
            offline = handoff.review_runs(locations)
            lookup.assert_not_called()
            checked = handoff.review_runs(locations, lookup_missing_references=True)
            lookup.assert_called_once()
            self.assertNotEqual(offline.revision, checked.revision)
            with self.assertRaises(handoff.ArchiveChangedError):
                handoff.review_runs(locations, revision=checked.revision)
        row, = handoff.preview(checked)["candidates"]
        self.assertEqual(row["computational_review"]["public_target_reference"], context)
        self.assertEqual(row["computational_review"]["measurements"], [])
        self.assertEqual(row["computational_review"]["verdict"], "untested")
        self.assertEqual(row["scientific_qualification_status"], "incomplete")
        self.assertEqual(row["experimental_review_status"], "not_recorded")
        self.assertIn(unmapped["blocker"], row["computational_review"]["blockers"])
        checked.runs[0].candidates[0].public_reference["response_sha256"] = "2" * 64
        with self.assertRaises(handoff.ArchiveChangedError):
            checked.unchanged()

    def test_full_zip_shortlist_workbook_checksums_and_stale_review(self) -> None:
        first = archive_run(self.root, source_run(self.root, "first", legacy=True, compressed=True), "TARGET1")
        second = archive_run(self.root, source_run(self.root, "second"), "TARGET2")
        review = handoff.review_runs(folders(self.root))
        rows = handoff.preview(review)["candidates"]
        self.assertEqual(len(rows), 2)
        self.assertEqual({row["example_id"] for row in rows}, {"binder_0"})
        self.assertEqual(len({row["candidate_id"] for row in rows}), 2)
        legacy = next(row for row in rows if row["target"] == "TARGET1")
        self.assertTrue(legacy["selectable"])
        self.assertFalse(legacy["suggested"])
        proposed = next(row for row in legacy["components"] if row["chain"] == "B")
        self.assertEqual(proposed["aa_seq_native"], "AC")
        self.assertEqual(proposed["aa_seq_tagged"], "MGSSHHHHHHSSGENLYFQGAC")
        self.assertEqual(proposed["tagged_sequence_file"], "sequences_tagged.fasta")
        self.assertTrue(proposed["coding_sequence_file"].endswith("-coding.fasta"))
        self.assertTrue(proposed["coding_genbank_file"].endswith("-coding.gb"))
        self.assertTrue(proposed["cloning_plan_file"].endswith("-cloning.json"))
        self.assertIn("proposed_production_sequences", legacy["available_files"])
        self.assertIn("proposed_coding_insert_genbank", legacy["available_files"])
        self.assertIn("proposed_synthesis_request_draft", legacy["available_files"])
        before = {path: file_sha256(path) for run in (first, second) for path in run.rglob("*") if path.is_file()}
        output = self.root / "Wet-Lab-Handoff.zip"
        handoff.create_package(
            review,
            [legacy["candidate_id"]],
            output,
            title="Fixture",
            review_layout=False,
            benchmarks=False,
            language="en",
        )
        self.assertEqual(before, {path: file_sha256(path) for path in before})
        with ZipFile(output) as archive:
            self.assertIsNone(archive.testzip())
            names = archive.namelist()
            self.assertEqual([name for name in names if name.endswith("/design.cif")], [legacy["design_file"]])
            self.assertTrue(archive.read(legacy["design_file"]).startswith(b"data_design"))
            pdf = PdfReader(io.BytesIO(archive.read("Full-Run-Generation-Report.pdf")))
            report = "\n".join(page.extract_text() for page in pdf.pages)
            self.assertIn("TARGET1", report)
            self.assertIn("TARGET2", report)
            workbook = load_workbook(io.BytesIO(archive.read("Lab-Submission.xlsx")))
            self.assertEqual(
                workbook.sheetnames,
                ["Start Here", "Candidates", "Constructs", "Assay Requests", "Assay Results", "Review"],
            )
            for name in workbook.sheetnames[1:]:
                self.assertEqual(workbook[name]["A2"].value, legacy["candidate_id"])
                self.assertTrue(workbook[name].freeze_panes)
                self.assertTrue(workbook[name].auto_filter.ref)
            constructs = workbook["Constructs"]
            headings = {cell.value: cell.column for cell in constructs[1]}
            self.assertEqual(constructs.cell(2, headings["Exact sequence"]).value, "AC")
            native, tag = "AC", "MGSSHHHHHHSSGENLYFQG"
            sequence = tag + native
            analysis = ProteinAnalysis(sequence)
            components = list(csv.DictReader(io.StringIO(archive.read("molecular_components.csv").decode())))
            designed = next(row for row in components if row["chain"] == "B")
            self.assertEqual(designed["candidate_id"], legacy["candidate_id"])
            self.assertEqual(designed["aa_seq_native"], native)
            self.assertEqual(designed["aa_seq_tagged"], sequence)
            self.assertEqual(designed["synthesis_method"], "Recombinant (E. coli pET)")
            self.assertEqual(designed["synthesis_method_basis"], "proposed_from_saved_binder_kind")
            self.assertEqual(int(designed["length_aa"]), len(sequence))
            self.assertEqual(float(designed["mw_da_tagged"]), round(analysis.molecular_weight(), 1))
            self.assertEqual(float(designed["pi_theoretical"]), round(analysis.isoelectric_point(), 2))
            reduced, oxidized = analysis.molar_extinction_coefficient()
            self.assertEqual(int(designed["ext_coeff_reduced_m1cm1"]), reduced)
            self.assertEqual(int(designed["ext_coeff_oxidized_m1cm1"]), oxidized)
            self.assertEqual(int(designed["ext_coeff_m1cm1"]), reduced)
            self.assertEqual(designed["ext_coeff_basis"], "reduced")
            self.assertEqual(int(designed["cys_count"]), 1)
            self.assertIn("odd", designed["auto_qc_flags"].casefold())
            (record,) = SeqIO.parse(io.StringIO(archive.read("sequences_tagged.fasta").decode()), "fasta")
            self.assertEqual(
                record.id,
                f"{legacy['candidate_id']}|chain=B|component={designed['component_id']}"
                f"|MW={designed['mw_da_tagged']}Da|pI={designed['pi_theoretical']}",
            )
            self.assertEqual(str(record.seq), sequence)
            self.assertEqual(designed["tagged_sequence_file"], "sequences_tagged.fasta")
            self.assertEqual(designed["coding_host"], "ecoli")
            self.assertTrue(designed["codon_profile_source"])
            self.assertRegex(designed["codon_profile_sha256"], r"^[0-9a-f]{64}$")
            self.assertTrue(designed["coding_method"])
            (coding,) = SeqIO.parse(io.StringIO(archive.read(designed["coding_sequence_file"]).decode()), "fasta")
            dna = str(coding.seq)
            self.assertEqual(str(Seq(dna).translate()), sequence + "*")
            self.assertEqual(hashlib.sha256(dna.encode()).hexdigest(), designed["coding_dna_sha256"])
            (genbank,) = SeqIO.parse(io.StringIO(archive.read(designed["coding_genbank_file"]).decode()), "genbank")
            self.assertEqual(str(genbank.seq), dna)
            self.assertEqual(genbank.annotations["topology"], "linear")
            cds = next(feature for feature in genbank.features if feature.type == "CDS")
            self.assertEqual(cds.qualifiers["translation"], [sequence])
            self.assertEqual(int(cds.location.end), len(dna))
            self.assertEqual(str(cds.translate(genbank.seq)), sequence)
            plan = json.loads(archive.read(designed["cloning_plan_file"]))
            self.assertEqual(plan["status"], "proposed_coding_insert_only")
            self.assertEqual(plan["coding_dna_sha256"], designed["coding_dna_sha256"])
            self.assertEqual(plan["codon_profile_source"], designed["codon_profile_source"])
            self.assertEqual(plan["codon_profile_sha256"], designed["codon_profile_sha256"])
            self.assertEqual(plan["genetic_code"], 1)
            self.assertEqual(plan["terminal_stop_codon"], dna[-3:])
            self.assertEqual(plan["route_review_flags"], [])
            self.assertEqual(plan["vendor_order_status"], "not_ordered")
            self.assertEqual(plan["plasmid_status"], "not_cloned")
            self.assertIsNone(plan["vector"])
            self.assertTrue(plan["tag"]["encoded_in_insert"])
            (request,) = csv.DictReader(io.StringIO(archive.read("Synthesis-Request-Draft.csv").decode()))
            self.assertEqual(list(request), list(handoff._SYNTHESIS_REQUEST_COLUMNS))
            self.assertEqual(request["status"], "proposed_insert_not_ordered")
            self.assertEqual(request["candidate_id"], designed["candidate_id"])
            self.assertEqual(request["component_id"], designed["component_id"])
            self.assertEqual(request["coding_sequence_file"], designed["coding_sequence_file"])
            self.assertEqual(request["coding_genbank_file"], designed["coding_genbank_file"])
            self.assertEqual(request["cloning_plan_file"], designed["cloning_plan_file"])
            self.assertEqual(request["coding_dna_sha256"], hashlib.sha256(dna.encode()).hexdigest())
            self.assertEqual(request["coding_dna_sha256"], plan["coding_dna_sha256"])
            self.assertEqual(int(request["coding_length_bp"]), len(dna))
            self.assertEqual(int(request["coding_length_bp"]), plan["coding_length_bp"])
            self.assertEqual(
                float(request["coding_gc_fraction"]), plan["synthesis_screen"]["measurements"]["gc_fraction"]
            )
            self.assertEqual(request["coding_host_profile"], plan["expression_host_profile"])
            self.assertEqual(request["codon_profile_sha256"], plan["codon_profile_sha256"])
            self.assertEqual(request["encoded_tag_name"], plan["tag"]["name"])
            self.assertEqual(request["encoded_tag_position"], plan["tag"]["position"])
            self.assertEqual(request["encoded_tag_protein_sequence"], plan["tag"]["protein_sequence"])
            self.assertEqual(request["tag_encoded_in_insert"], "yes")
            self.assertEqual(request["excluded_coding_dna_motifs"], "")
            self.assertEqual(request["production_route_review"], "")
            for unresolved in (
                "vendor", "vector", "assembly_method", "flank_5p", "flank_3p", "insertion_junctions",
                "order_reference",
            ):
                self.assertEqual(request[unresolved], "")
            (record,) = SeqIO.parse(io.StringIO(archive.read(designed["sequence_file"]).decode()), "fasta")
            self.assertEqual(str(record.seq), native)
            self.assertEqual(constructs.cell(2, headings["Proposed production sequence"]).value, sequence)
            self.assertEqual(constructs.cell(2, headings["Coding host profile"]).value, "ecoli")
            self.assertEqual(constructs.cell(2, headings["Codon profile SHA-256"]).value,
                             designed["codon_profile_sha256"])
            self.assertEqual(
                constructs.cell(2, headings["Proposed coding insert GenBank"]).value,
                designed["coding_genbank_file"],
            )
            readme = archive.read("README.md").decode()
            self.assertIn(tag, readme)
            self.assertIn("Theoretical protein construct properties", readme)
            self.assertIn("cystine pairing", readme)
            self.assertIn("TEV cleavage leaves the final glycine", readme)
            self.assertIn("No vendor order or physical plasmid", readme)
            self.assertIn("Synthesis-Request-Draft.csv", readme)
            self.assertIn("Draft synthesis request worksheet", archive.read("Start-Here.html").decode())
            lab = constructs.cell(2, headings["Expression host"])
            self.assertIsNone(lab.value)
            self.assertFalse(lab.protection.locked)

            artifacts = csv.DictReader(io.StringIO(archive.read("artifacts.csv").decode()))
            for row in artifacts:
                if row["path"]:
                    self.assertEqual(hashlib.sha256(archive.read(row["path"])).hexdigest(), row["exported_sha256"])
            method_rows = [
                row
                for name in names
                if "evidence/methods/esmfold2-" in name
                for row in csv.DictReader(io.StringIO(archive.read(name).decode()))
            ]
            self.assertTrue(any(row["value"] == "0.631234567891" for row in method_rows))
        (first / "experimental_validation.json").write_text('{"status":"changed"}', encoding="utf-8")
        with self.assertRaises(handoff.ArchiveChangedError):
            handoff.review_runs(folders(self.root), revision=review.revision)

    def test_coding_insert_motif_exclusions_and_failed_export_preserve_outputs(self) -> None:
        self.assertEqual(handoff.normalize_coding_excluded_sites([" gggc "]), ("GGGC",))
        for invalid in (None, "GGGC", ["ATG"], ["ATGGN"], ["GGGC", " gggc "], ["ATGC"] * 13):
            with self.subTest(invalid=invalid), self.assertRaises(handoff.InvalidSelectionError):
                handoff.normalize_coding_excluded_sites(invalid)

        archive_run(self.root, source_run(self.root, "motifs"), "TARGET")
        review = handoff.review_runs(folders(self.root))
        candidate = handoff.preview(review)["candidates"][0]
        output = self.root / "Motif-Handoff.zip"
        handoff.create_package(
            review, [candidate["candidate_id"]], output,
            title="Motif fixture", review_layout=False, benchmarks=False, language="en",
            coding_excluded_sites=[" gggc "],
        )
        with ZipFile(output) as archive:
            components = list(csv.DictReader(io.StringIO(archive.read("molecular_components.csv").decode())))
            designed = next(row for row in components if row["chain"] == "B")
            dna_fasta = io.StringIO(archive.read(designed["coding_sequence_file"]).decode())
            dna = str(next(SeqIO.parse(dna_fasta, "fasta")).seq)
            plan = json.loads(archive.read(designed["cloning_plan_file"]))
            self.assertEqual(designed["coding_excluded_sites"], "GGGC")
            self.assertEqual(plan["coding_excluded_sites"], [{"motif": "GGGC", "reverse_complement": "GCCC"}])
            self.assertEqual(plan["coding_excluded_sites_scope"], "coding_insert_only")
            self.assertTrue(plan["coding_excluded_sites_verified_absent"])
            baseline_dna = handoff.optimize_coding_sequence(designed["aa_seq_tagged"], "ecoli").dna
            self.assertIn("GGGC", baseline_dna)
            self.assertNotEqual(dna, baseline_dna)
            self.assertNotIn("GGGC", dna)
            self.assertNotIn("GCCC", dna)
            (constrained_record,) = SeqIO.parse(
                io.StringIO(archive.read(designed["coding_genbank_file"]).decode()), "genbank"
            )
            (baseline_record,) = SeqIO.parse(
                io.StringIO(handoff._coding_genbank(designed, baseline_dna, "ecoli").decode()), "genbank"
            )
            self.assertNotEqual(constrained_record.id, baseline_record.id)
            self.assertEqual(str(constrained_record.seq), dna)
            (request,) = csv.DictReader(io.StringIO(archive.read("Synthesis-Request-Draft.csv").decode()))
            self.assertEqual(request["excluded_coding_dna_motifs"], "GGGC")
            self.assertEqual(request["coding_dna_sha256"], plan["coding_dna_sha256"])
            self.assertIn("vector junctions", archive.read("README.md").decode())
            sheet = load_workbook(io.BytesIO(archive.read("Lab-Submission.xlsx")))["Constructs"]
            headings = {cell.value: cell.column for cell in sheet[1]}
            self.assertEqual(sheet.cell(2, headings["Excluded coding DNA motifs"]).value, "GGGC")

        original = output.read_bytes()
        with self.assertRaises(FileExistsError):
            handoff.create_package(
                review, [candidate["candidate_id"]], output,
                title="Motif fixture", review_layout=False, benchmarks=False, language="en",
            )
        self.assertEqual(output.read_bytes(), original)
        impossible = self.root / "Impossible-Handoff.zip"
        with self.assertRaises(DesignConstraintError):
            handoff.create_package(
                review, [candidate["candidate_id"]], impossible,
                title="Motif fixture", review_layout=False, benchmarks=False, language="en",
                coding_excluded_sites=["ATGG"],
            )
        self.assertFalse(impossible.exists())
        self.assertEqual(list(self.root.glob(".wet-lab-handoff-*.tmp")), [])

    def test_coding_preflight_matches_multi_insert_yeast_export(self) -> None:
        for name in ("first", "second"):
            archive_run(self.root, source_run(self.root, name), name)
        review = handoff.review_runs(folders(self.root))
        ids = [row["candidate_id"] for row in handoff.preview(review)["candidates"]]
        self.assertEqual(len(ids), 2)
        with self.assertRaises(handoff.InvalidSelectionError):
            handoff.preflight_coding_inserts(review, [ids[0], ids[0]])
        with self.assertRaises(handoff.InvalidSelectionError):
            handoff.preflight_coding_inserts(review, ["unknown"])
        blocked = handoff.preflight_coding_inserts(
            review, ids, coding_host="yeast", coding_excluded_sites=["ATGG"],
        )
        self.assertEqual((blocked["eligible_count"], blocked["ready_count"], blocked["blocked_count"]), (2, 0, 2))
        self.assertTrue(all(item["status"] == "infeasible" and item["error"] for item in blocked["components"]))
        with patch.object(handoff, "_design_coding_insert", side_effect=handoff.DesignSearchLimitError("Search limit")):
            uncertain = handoff.preflight_coding_inserts(review, ids, coding_host="yeast")
        self.assertEqual(uncertain["blocked_count"], 2)
        self.assertTrue(all(item["status"] == "search_limit" for item in uncertain["components"]))
        with patch.object(handoff, "_coding_genbank", side_effect=ValueError("Not a complete CDS")):
            invalid = handoff.preflight_coding_inserts(review, ids, coding_host="yeast")
        self.assertEqual(invalid["blocked_count"], 2)
        self.assertTrue(all(item["status"] == "invalid_construct" for item in invalid["components"]))
        checked = handoff.preflight_coding_inserts(review, ids, coding_host="yeast")
        self.assertEqual((checked["eligible_count"], checked["ready_count"], checked["blocked_count"]), (2, 2, 0))
        self.assertEqual(checked["coding_host"], "yeast")
        self.assertEqual(checked["coding_excluded_sites"], [])
        self.assertEqual(len({item["coding_sequence_file"] for item in checked["components"]}), 2)
        self.assertTrue(all(item["coding_method"] and item["codon_profile_sha256"] for item in checked["components"]))
        output = self.root / "Yeast-Handoff.zip"
        handoff.create_package(
            review, ids, output, title="Yeast fixture", review_layout=False, benchmarks=False, language="en",
            coding_host="yeast",
        )
        with ZipFile(output) as archive:
            requests = list(csv.DictReader(io.StringIO(archive.read("Synthesis-Request-Draft.csv").decode())))
            self.assertEqual(len(requests), 2)
            self.assertEqual({item["coding_sequence_file"] for item in requests},
                             {item["coding_sequence_file"] for item in checked["components"]})
            for item in checked["components"]:
                (request,) = [row for row in requests if row["coding_sequence_file"] == item["coding_sequence_file"]]
                self.assertEqual(request["coding_dna_sha256"], item["coding_dna_sha256"])
                self.assertEqual(int(request["coding_length_bp"]), item["coding_length_bp"])
                self.assertEqual(float(request["coding_gc_fraction"]), item["coding_gc_fraction"])
                self.assertEqual(request["codon_profile_sha256"], item["codon_profile_sha256"])
                self.assertEqual(request["coding_host_profile"], "yeast")
                dna = "".join(archive.read(item["coding_sequence_file"]).decode("ascii").splitlines()[1:])
                self.assertEqual(hashlib.sha256(dna.encode()).hexdigest(), item["coding_dna_sha256"])

    def test_proposed_constructs_respect_peptide_chemistry_and_recorded_modality(self) -> None:
        peptide = "A" * 40 + "CC"
        definitions = [
            (
                "peptide",
                "peptide",
                [
                    ("B", "polypeptide(L)", ["ALA"] * 40 + ["CYS", "CYS"], peptide),
                    ("C", "polypeptide(L)", ["ALA", "MSE"], "A(MSE)"),
                ],
            ),
            ("dna", "nucleic", [("B", "polydeoxyribonucleotide", ["DA", "DT"], "(DA)(DT)")]),
            ("unknown", "", [PROTEIN[1]]),
        ]
        for name, binder_kind, chains in definitions:
            live = source_run(self.root, name)
            (live / "inference_samples/binder_0_generated.cif").write_text(cif([PROTEIN[0], *chains]))
            archive_run(self.root, live, name, binder_kind=binder_kind)
        review = handoff.review_runs(folders(self.root))
        shortlist = handoff.preview(review)["candidates"]
        self.assertEqual(len(shortlist), len(definitions))
        self.assertTrue(all(row["selectable"] for row in shortlist))
        previews = {row["target"]: row for row in shortlist}
        preview_components = {
            (row["target"], component["chain"]): component for row in shortlist for component in row["components"]
        }
        self.assertIn("proposed_production_sequences", previews["peptide"]["available_files"])
        for target in ("dna", "unknown"):
            self.assertNotIn("proposed_production_sequences", previews[target]["available_files"])
        for target in previews:
            self.assertNotIn("proposed_coding_insert_genbank", previews[target]["available_files"])
            self.assertNotIn("proposed_synthesis_request_draft", previews[target]["available_files"])
        self.assertEqual(preview_components["peptide", "B"]["aa_seq_tagged"], peptide)
        self.assertEqual(preview_components["peptide", "B"]["ext_coeff_m1cm1"], 125)
        self.assertEqual(preview_components["peptide", "B"]["max_intrachain_disulfide_pairs"], 1)
        self.assertEqual(preview_components["peptide", "B"]["disulfide_pairs"], "")
        self.assertEqual(preview_components["peptide", "B"]["disulfide_basis"], "unrecorded")
        self.assertIn("Disulfide status requires confirmation", preview_components["peptide", "B"]["redox_guidance"])
        self.assertIn("review CIF chemistry", preview_components["peptide", "C"]["auto_qc_flags"])
        self.assertEqual(preview_components["peptide", "C"]["tagged_sequence_file"], "")
        self.assertEqual(preview_components["unknown", "B"]["synthesis_method_basis"], "saved_binder_kind_unavailable")
        self.assertIn("Confirm synthesis method", preview_components["unknown", "B"]["auto_qc_flags"])
        self.assertEqual(preview_components["unknown", "B"]["tagged_sequence_file"], "")
        self.assertNotIn("auto_qc_flags", preview_components["dna", "B"])
        self.assertTrue(
            all(
                "auto_qc_flags" not in component
                for component in preview_components.values()
                if component["role"] == "target"
            )
        )
        no_coding = handoff.preflight_coding_inserts(
            review, [row["candidate_id"] for row in shortlist], coding_host="cho",
        )
        self.assertEqual((no_coding["eligible_count"], no_coding["blocked_count"]), (0, 0))
        self.assertEqual(no_coding["components"], [])
        output = self.root / "Constructs.zip"
        handoff.create_package(
            review,
            [row["candidate_id"] for row in shortlist],
            output,
            title="Fixture constructs",
            review_layout=False,
            benchmarks=False,
            language="en",
        )
        ids = {row["target"]: row["candidate_id"] for row in shortlist}
        with ZipFile(output) as archive:
            self.assertNotIn("Synthesis-Request-Draft.csv", archive.namelist())
            components = {
                (row["candidate_id"], row["chain"]): row
                for row in csv.DictReader(io.StringIO(archive.read("molecular_components.csv").decode()))
            }
            designed = components[ids["peptide"], "B"]
            self.assertEqual(designed["aa_seq_native"], peptide)
            self.assertEqual(designed["aa_seq_tagged"], peptide)
            self.assertEqual(designed["synthesis_method"], "SPPS")
            self.assertEqual(designed["synthesis_method_basis"], "proposed_from_saved_binder_kind")
            self.assertEqual(int(designed["length_aa"]), len(peptide))
            self.assertEqual(int(designed["ext_coeff_m1cm1"]), 125)
            self.assertEqual(int(designed["ext_coeff_reduced_m1cm1"]), 0)
            self.assertEqual(int(designed["ext_coeff_oxidized_m1cm1"]), 125)
            self.assertEqual(designed["ext_coeff_basis"], "cystine_pairing_assumed")
            self.assertEqual(designed["disulfide_pairs"], "")
            self.assertEqual(designed["mw_da_tagged_oxidized"], "")
            self.assertIn("SPPS", designed["auto_qc_flags"])
            self.assertIn("W/Y", designed["auto_qc_flags"])
            (record,) = SeqIO.parse(io.StringIO(archive.read("sequences_tagged.fasta").decode()), "fasta")
            self.assertEqual(
                record.id,
                f"{ids['peptide']}|chain=B|component={designed['component_id']}"
                f"|MW={designed['mw_da_tagged']}Da|pI={designed['pi_theoretical']}",
            )
            self.assertEqual(str(record.seq), peptide)

            modified = components[ids["peptide"], "C"]
            self.assertEqual(modified["sequence_status"], "cif_only_modified_chemistry")
            self.assertEqual(modified["monomers"], "ALA MSE")
            self.assertIn("review CIF chemistry", modified["auto_qc_flags"])
            unknown = components[ids["unknown"], "B"]
            self.assertEqual(unknown["aa_seq_native"], "AC")
            self.assertEqual(unknown["synthesis_method"], "")
            self.assertEqual(unknown["synthesis_method_basis"], "saved_binder_kind_unavailable")
            nucleic = components[ids["dna"], "B"]
            self.assertEqual(nucleic["sequence"], "AT")
            target_rows = [row for row in components.values() if row["role"] == "target"]
            for row in [modified, unknown, nucleic, *target_rows]:
                self.assertEqual(row["aa_seq_tagged"], "")
                self.assertEqual(row["mw_da_tagged"], "")
                self.assertEqual(row["pi_theoretical"], "")
                self.assertEqual(row["ext_coeff_m1cm1"], "")
                self.assertEqual(row["tagged_sequence_file"], "")
                self.assertEqual(row["coding_sequence_file"], "")
                self.assertEqual(row["coding_genbank_file"], "")
                self.assertEqual(row["cloning_plan_file"], "")
            self.assertEqual(designed["coding_sequence_file"], "")
        self.assertEqual(handoff.package_inventory(output)["proposed_synthesis_request_draft"], 0)

        run = next(run for run in review.runs if run.target == "peptide")
        candidate = run.candidates[0]
        blocked = replace(candidate, identity=replace(candidate.identity, blocker="reference_unavailable"))
        run.candidates[0] = blocked
        blocked_preview = next(
            row for row in handoff.preview(review)["candidates"] if row["candidate_id"] == blocked.id
        )
        self.assertFalse(blocked_preview["selectable"])
        self.assertEqual(blocked_preview["available_files"], [])
        self.assertTrue(all("auto_qc_flags" not in component for component in blocked_preview["components"]))

    def test_annotated_disulfides_are_distinct_from_possible_pairs_and_guide_intact_mass(self) -> None:
        chains = [
            PROTEIN[0],
            ("B", "polypeptide(L)", ["CYS", "ALA", "CYS", "CYS", "CYS"], "CACCC"),
            ("C", "polypeptide(L)", ["CYS", "GLY", "CYS"], "CGC"),
            ("D", "polypeptide(L)", ["CYS"], "C"),
        ]
        text = cif(chains)
        # Explicit SG atoms and native label coordinates support the saved bond assignments.
        for index, (chain, _, residues, _) in enumerate(chains, 1):
            for pos, residue in enumerate(residues, 1):
                if residue == "CYS":
                    text += f"ATOM {100 * index + pos} S SG CYS {chain} {index} {pos} {chain} {pos} 0 0 0 1 0 1\n"
        text += (
            "\n".join(
                [
                    "loop_",
                    "_struct_conn.id",
                    "_struct_conn.conn_type_id",
                    "_struct_conn.ptnr1_label_asym_id",
                    "_struct_conn.ptnr1_label_seq_id",
                    "_struct_conn.ptnr1_label_comp_id",
                    "_struct_conn.ptnr1_label_atom_id",
                    "_struct_conn.ptnr2_label_asym_id",
                    "_struct_conn.ptnr2_label_seq_id",
                    "_struct_conn.ptnr2_label_comp_id",
                    "_struct_conn.ptnr2_label_atom_id",
                    "ss1 disulf B 1 CYS SG B 3 CYS SG",
                    "ss2 disulf C 1 CYS SG D 1 CYS SG",
                ]
            )
            + "\n"
        )
        live = source_run(self.root, "disulfides")
        (live / "inference_samples/binder_0_generated.cif").write_text(text, encoding="utf-8")
        archive_run(self.root, live, "TARGET")
        review = handoff.review_runs(folders(self.root))
        (candidate,) = handoff.preview(review)["candidates"]
        self.assertTrue(candidate["selectable"])
        components = {row["chain"]: row for row in candidate["components"]}
        intrachain = components["B"]
        self.assertEqual(intrachain["disulfide_pairs"], 1)
        self.assertEqual(intrachain["disulfide_pair_residues"], "B:C1-B:C3")
        self.assertEqual(intrachain["max_intrachain_disulfide_pairs"], 2)
        self.assertEqual(intrachain["disulfide_basis"], "cif_annotated")
        self.assertEqual(intrachain["ext_coeff_m1cm1"], 1490 + 125)
        self.assertEqual(intrachain["ext_coeff_oxidized_m1cm1"], 1490 + 250)
        self.assertEqual(intrachain["ext_coeff_basis"], "cif_annotated_intrachain")
        self.assertEqual(intrachain["ext_coeff_native_reduced_m1cm1"], 0)
        self.assertIn("No W/Y", intrachain["auto_qc_flags"])
        self.assertIn("SHuffle", intrachain["redox_guidance"])
        self.assertIn("DTT/TCEP", intrachain["redox_guidance"])
        self.assertAlmostEqual(intrachain["mw_da_tagged"] - intrachain["mw_da_tagged_oxidized"], 2.0, places=1)
        for chain in ("C", "D"):
            row = components[chain]
            self.assertEqual(row["disulfide_pairs"], 1)
            self.assertEqual(row["disulfide_pair_residues"], "C:C1-D:C1")
            self.assertIsNone(row["mw_da_tagged_oxidized"])
            self.assertIn("interchain", row["redox_guidance"].casefold())

        output = self.root / "Disulfides.zip"
        handoff.create_package(
            review,
            [candidate["candidate_id"]],
            output,
            title="Disulfide fixture",
            review_layout=False,
            benchmarks=False,
            language="en",
        )
        with ZipFile(output) as archive:
            components = list(csv.DictReader(io.StringIO(archive.read("molecular_components.csv").decode())))
            row = next(row for row in components if row["chain"] == "B")
            self.assertEqual(row["disulfide_pairs"], "1")
            self.assertEqual(row["disulfide_pair_residues"], "B:C1-B:C3")
            self.assertEqual(float(row["mw_da_tagged_oxidized"]), intrachain["mw_da_tagged_oxidized"])
            self.assertEqual(int(row["ext_coeff_annotated_m1cm1"]), intrachain["ext_coeff_m1cm1"])
            sheet = load_workbook(io.BytesIO(archive.read("Lab-Submission.xlsx")))["Constructs"]
            headings = {cell.value: cell.column for cell in sheet[1]}
            self.assertEqual(sheet.cell(2, headings["Disulfide pairs (CIF)"]).value, 1)
            self.assertEqual(sheet.cell(2, headings["Disulfide residues (native numbering)"]).value, "B:C1-B:C3")
            readme = archive.read("README.md").decode()
            for label in ("NanoDrop / UV-Vis", "DTT/TCEP", "E. coli SHuffle", "SDS-PAGE / intact LC-MS"):
                self.assertIn(label, readme)

    def test_exact_protein_sequences_survive_redaction_across_exports(self) -> None:
        native = "AKIA" + "A" * 16
        construct = "MGSSHHHHHHSSGENLYFQG" + native
        redacted = scrub_for_upload(native)
        self.assertNotEqual(native, redacted)
        residues = ["ALA", "LYS", "ILE", "ALA"] + ["ALA"] * 16
        text = cif([PROTEIN[0], ("B", "polypeptide(L)", residues, native)])
        # An identical string in unverified author-chain metadata remains subject to scrubbing.
        for pos in range(1, len(native) + 1):
            text = text.replace(f" B 2 {pos} B {pos} ", f" B 2 {pos} {native} {pos} ")
        live = source_run(self.root, "exact-sequences")
        (live / "inference_samples/binder_0_generated.cif").write_text(text, encoding="utf-8")
        run = archive_run(self.root, live, "TARGET")
        self.assertIn(native, (run / "inference_samples/binder_0_generated.cif").read_text())
        review = handoff.review_runs(folders(self.root))
        (candidate,) = handoff.preview(review)["candidates"]
        component = next(row for row in candidate["components"] if row["chain"] == "B")
        self.assertTrue(candidate["selectable"])
        self.assertEqual(component["sequence_status"], "exact")
        self.assertEqual(component["sequence"], native)
        self.assertEqual(component["aa_seq_native"], native)
        self.assertEqual(component["aa_seq_tagged"], construct)
        self.assertEqual(component["author_chains"], redacted)

        output = self.root / "Exact-Sequences.zip"
        handoff.create_package(
            review,
            [candidate["candidate_id"]],
            output,
            title="Exact sequence fixture",
            review_layout=False,
            benchmarks=False,
            language="en",
        )
        with ZipFile(output) as archive:
            components = csv.DictReader(io.StringIO(archive.read("molecular_components.csv").decode()))
            component = next(row for row in components if row["chain"] == "B")
            self.assertEqual(component["declared_sequence"], native)
            self.assertEqual(component["sequence"], native)
            self.assertEqual(component["aa_seq_native"], native)
            self.assertEqual(component["aa_seq_tagged"], construct)
            self.assertEqual(component["author_chains"], redacted)
            (record,) = SeqIO.parse(io.StringIO(archive.read(component["sequence_file"]).decode()), "fasta")
            self.assertEqual(str(record.seq), native)
            (record,) = SeqIO.parse(io.StringIO(archive.read("sequences_tagged.fasta").decode()), "fasta")
            self.assertEqual(str(record.seq), construct)
            expected_id = f"{candidate['candidate_id']}|chain=B|component={component['component_id']}"
            self.assertTrue(record.id.startswith(expected_id + "|MW="))
            self.assertNotIn(native, record.id)
            workbook = load_workbook(io.BytesIO(archive.read("Lab-Submission.xlsx")))
            sheet = workbook["Constructs"]
            headings = {cell.value: cell.column for cell in sheet[1]}
            self.assertEqual(sheet.cell(2, headings["Exact sequence"]).value, native)
            self.assertEqual(sheet.cell(2, headings["Native amino acid sequence"]).value, native)
            self.assertEqual(sheet.cell(2, headings["Proposed production sequence"]).value, construct)

    def test_multichain_modified_and_nucleic_component_identity(self) -> None:
        chains = [PROTEIN[0], PROTEIN[1], ("C", "polypeptide(L)", ["ALA", "MSE"], "A(MSE)")]
        result = identify(cif(chains), self.root, "binder_0", "peptide", fixed=["T"], interest="B_1")
        self.assertFalse(result.blocker)
        self.assertEqual([item.chain for item in result.designed], ["B", "C"])
        self.assertEqual(result.designed[0].sequence, "AC")
        self.assertEqual(result.designed[1].monomers, ("ALA", "MSE"))
        self.assertEqual(result.designed[1].sequence_status, "cif_only_modified_chemistry")
        self.assertFalse(result.designed[1].sequence)
        dna = identify(
            cif([PROTEIN[0], ("D", "polydeoxyribonucleotide", ["DA", "DT"], "(DA)(DT)")]),
            self.root,
            "binder_0",
            "nucleic",
            fixed=["T"],
            interest="D_1",
        )
        self.assertFalse(dna.blocker)
        self.assertEqual(dna.designed[0].sequence, "AT")

    def test_charged_stereospecific_ligand_preserves_matched_smiles_sdf_and_mol(self) -> None:
        from rdkit import Chem
        from rdkit.Chem import AllChem

        smiles = "C[C@H](O)C(=O)[O-]"
        molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
        self.assertEqual(AllChem.EmbedMolecule(molecule, randomSeed=19), 0)
        heavy = Chem.RemoveHs(molecule)
        heavy.SetProp("_Name", "binder_0")
        mol = Chem.MolToMolBlock(heavy)
        (self.root / "ligand_candidates.tsv").write_text(
            f"candidate_id\tsmiles\nbinder_0\t{smiles}\n", encoding="utf-8"
        )
        (self.root / "ligand_candidates.sdf").write_text(mol + "$$$$\n", encoding="utf-8")
        (self.root / "binder_0.mol").write_text(mol, encoding="utf-8")
        lines = [cif([PROTEIN[0]])]
        for atom in molecule.GetAtoms():
            index = atom.GetIdx()
            x, y, z = molecule.GetConformer().GetAtomPosition(index)
            element = atom.GetSymbol()
            lines.append(f"HETATM {index+3} {element} {element}{index} LIG L 2 . L 1 {x} {y} {z} 1 ? 1")
        lines.extend(
            (
                "loop_",
                "_chem_comp_bond.comp_id",
                "_chem_comp_bond.atom_id_1",
                "_chem_comp_bond.atom_id_2",
                "_chem_comp_bond.value_order",
            )
        )
        for bond in heavy.GetBonds():
            left, right = bond.GetBeginAtom(), bond.GetEndAtom()
            order = {Chem.BondType.SINGLE: "SING", Chem.BondType.DOUBLE: "DOUB"}[bond.GetBondType()]
            lines.append(f"LIG {left.GetSymbol()}{left.GetIdx()} {right.GetSymbol()}{right.GetIdx()} {order}")
        text = "\n".join(lines) + "\n"
        identity = identify(text, self.root, "binder_0", "ligand", fixed=["T"], interest="L")
        self.assertFalse(identity.blocker, identity)
        (component,) = identity.designed
        self.assertEqual(component.charge, -1)
        self.assertEqual(component.smiles, Chem.MolToSmiles(Chem.MolFromSmiles(smiles)))
        self.assertEqual({path.suffix for path, _ in component.nominations}, {".tsv", ".sdf", ".mol"})
        (self.root / "ligand_candidates.tsv").write_text(
            "candidate_id\tsmiles\nbinder_0\tC[C@@H](O)C(=O)[O-]\n", encoding="utf-8"
        )
        identity = identify(text, self.root, "binder_0", "ligand", fixed=["T"], interest="L")
        self.assertIn("ligand_nomination_graph_mismatch", identity.blocker)

    def test_preview_exceeds_viewer_limit_and_keeps_unreadable_designs(self) -> None:
        run = self.root / "disease_runs/generations/example/target/gene_TEST_A"
        samples = run / "inference_samples"
        samples.mkdir(parents=True)
        (run / "generation.json").write_text(
            '{"binder_kind":"protein","target_id":"TARGET","entry_id":"TEST","chain":"A"}'
        )
        (run / "gene_TEST_A.yaml").write_text(
            "binder:\n  conditions:\n    C_SEQ:\n      true:\n        - select: \"sel('T')\"\n"
        )
        for index in range(161):
            (samples / f"binder_{index}_generated.cif").write_text(cif(PROTEIN))
        (samples / "binder_161_generated.cif").write_bytes(b"unreadable")
        (run / "screening_observations.json").write_text("invalid JSON")
        library, _ = scan_library(self.root)
        self.assertTrue(library["truncated"])
        review = handoff.preview(handoff.review_runs(folders(self.root)))
        self.assertEqual(review["counts"]["total"], 162)
        self.assertEqual(review["counts"]["blocked"], 1)
        self.assertEqual(review["counts"]["suggested"], 0)
        blocked = next(row for row in review["candidates"] if not row["selectable"])
        explanations = {item["blocker"]: item for item in blocked["blocker_explanations"]}
        self.assertEqual(blocked["identity_blocker"], "structure_unreadable_or_invalid")
        for blocker in (
            "structure_unreadable_or_invalid", "attached_observations_unreadable",
            "experimental_qualification_not_established",
        ):
            self.assertTrue(explanations[blocker]["explanation"])
            self.assertTrue(explanations[blocker]["action"])


if __name__ == "__main__":
    unittest.main()
