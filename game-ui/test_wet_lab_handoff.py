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
from zipfile import ZipFile

from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from openpyxl import load_workbook
from pypdf import PdfReader

from rfproteina.disease import screen
from rfproteina.disease.archive import save_generation
from rfproteina.disease.archive_redaction import FILENAME, redact_cif_author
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
            (record,) = SeqIO.parse(io.StringIO(archive.read(designed["sequence_file"]).decode()), "fasta")
            self.assertEqual(str(record.seq), native)
            self.assertEqual(constructs.cell(2, headings["Proposed production sequence"]).value, sequence)
            readme = archive.read("README.md").decode()
            self.assertIn(tag, readme)
            self.assertIn("Theoretical protein construct properties", readme)
            self.assertIn("cystine pairing", readme)
            self.assertIn("TEV cleavage leaves the final glycine", readme)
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
        library, _ = scan_library(self.root)
        self.assertTrue(library["truncated"])
        review = handoff.preview(handoff.review_runs(folders(self.root)))
        self.assertEqual(review["counts"]["total"], 162)
        self.assertEqual(review["counts"]["blocked"], 1)
        self.assertEqual(review["counts"]["suggested"], 0)


if __name__ == "__main__":
    unittest.main()
