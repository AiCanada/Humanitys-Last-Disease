"""Map two reviewed protein interactions from an experimental reference to a verified download."""

from __future__ import annotations

import gzip
import hashlib
import io
import math
import xml.etree.ElementTree as ET
import zlib
from collections.abc import Callable, Iterator
from dataclasses import dataclass, replace
from http.client import HTTPException
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import hotspot_sources
from rfproteina.disease.hotspot_reference_coordinates import verify_deposited_contacts
from rfproteina.disease.hotspots import HotspotPatch, resolve_study_atoms
from rfproteina.disease.sources import cif_url

if TYPE_CHECKING:
    from biotite.structure.io.pdbx import CIFFile


def _sifts_url(entry: str) -> str:
    return f"https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml/{entry.lower()}.xml.gz"


@dataclass(frozen=True)
class Contact:
    """An atom named by the experiment, with its reviewed reference SIFTS numbering."""

    uniprot_position: int
    comp_id: str
    atom: str
    reference_label: int
    reference_author: int
    partner_atom: str
    water: str = ""


@dataclass(frozen=True)
class ReferenceInterface:
    site: str
    accession: str
    partner: str
    partner_accession: str
    reference_entry: str
    reference_chain: str
    reference_partner_chain: str
    reference_author_chain: str
    reference_partner_author_chain: str
    reference_sha256: str
    reference_sifts_sha256: str
    pmid: str
    doi: str
    locator: str
    finding: str
    deposited_finding: str
    assay_subject: str
    contacts: tuple[Contact, ...]
    experimental_method: str = "X-ray crystallography"


_HSPA1A = ReferenceInterface(
    site="Human HSPA1A interface with HSPBP1", accession="P0DMV8",
    partner="Human HSPBP1", partner_accession="Q9NZL4",
    reference_entry="1XQS", reference_chain="C", reference_partner_chain="A",
    reference_author_chain="C", reference_partner_author_chain="A",
    reference_sha256="f76f3e565cdfabfe517b3718a1f3d66fe300c152fdbeb96db9443c01ee38abca",
    reference_sifts_sha256="2a55fec24187f37a75186b879b51c0576e92cd92a84d5c32074d289c1d03486b",
    pmid="15694338", doi="10.1016/j.molcel.2004.12.023",
    locator="Results, HSPBP1 contacts on Hsp70 lobe II, text accompanying Figure 5A",
    finding="Shomura et al. observed contacts on HSPA1A in a complex with HSPBP1. "
    "The selected dose-series structure contains a nucleoside ligand.",
    deposited_finding="Shomura et al. identified the HSPBP1 interface on HSPA1A lobe II. "
    "The selected HSPA1A chain resolves three of the reported contacts with its HSPBP1 partner.",
    assay_subject="The structure locates the interface. Individual HSPA1A binding energies were not measured.",
    contacts=(
        Contact(273, "THR", "OG1", 93, 273, "ASN 175 O"),
        Contact(281, "SER", "O", 101, 281, "ARG 217 NH2"),
        Contact(283, "GLU", "OE2", 103, 283, "ARG 217 NH1"),
    ),
)
_TRYPSIN = ReferenceInterface(
    site="Bovine trypsin interface with BPTI", accession="P00760",
    partner="Bovine pancreatic trypsin inhibitor (BPTI)", partner_accession="P00974",
    reference_entry="4Y0Y", reference_chain="A", reference_partner_chain="B",
    reference_author_chain="E", reference_partner_author_chain="I",
    reference_sha256="ce8c6d9b3536eeb1996188512e1cfa375a82576e9fd4dcff2773f262ad3db71f",
    reference_sifts_sha256="fd23f4e6299f3bad41efce68344f792356758d941d8cba1be5cf54530bfbeb23",
    pmid="29449928", doi="10.1039/C4SC03227F",
    locator="Results, wild-type trypsin-BPTI water network, Figure S14 and Table S4",
    finding="Two waters bridge BPTI Lys15 to a trypsin aspartate side chain and a valine backbone oxygen "
    "in the wild-type reference complex. The mapped atoms are on the trypsin side of that interface.",
    deposited_finding="In this wild-type complex two ordered waters connect BPTI Lys15 to trypsin. "
    "One contacts the aspartate side chain and the other the valine backbone oxygen.",
    assay_subject="Activity was measured for BPTI variants. The substitutions were on the inhibitor.",
    contacts=(
        Contact(194, "ASP", "OD2", 171, 191, "LYS 15 NZ", "E 444 O"),
        Contact(228, "VAL", "O", 205, 225, "LYS 15 NZ", "E 511 O"),
    ),
)

# The two HSPA1A copies belong to different author-assigned assemblies in 1XQS.
# Each copy uses its own partner chain and was checked against the reference SIFTS record.
_DEPOSITED_INTERFACES = {
    (ref.reference_entry, ref.reference_chain, ref.reference_sha256): ref
    for ref in (_HSPA1A, replace(_HSPA1A, reference_chain="D", reference_author_chain="D",
                                 reference_partner_chain="B", reference_partner_author_chain="B"), _TRYPSIN)
}


@dataclass(frozen=True)
class ReviewNote:
    title: str
    url: str
    locator: str
    finding: str
    positions: tuple[int, ...] = ()
    author_positions: tuple[int, ...] = ()


_FLCN_SHA256 = "90eb49c60987ead35adcea04f202fbc2d2eedd297ac9209356e02bbae35dfcb3"
_FLCN_NOTES = (
    ReviewNote(
        "Proposed USP7 recognition motif in folliculin", "https://pmc.ncbi.nlm.nih.gov/articles/PMC7660926/",
        "Figure 6G and supplementary Figure S8, compared with PDB 6ULG",
        "Clausen et al. detected association of full-length folliculin with USP7 C223A in cells. "
        "They proposed residues 514-520 as a recognition motif. In 6ULG this segment contacts FNIP2. "
        "The contribution of the motif to USP7 binding remains unmeasured.", tuple(range(174, 181)),
    ),
    ReviewNote(
        "Folliculin variants tested for FNIP2 binding", "https://doi.org/10.1371/journal.pgen.1009187.g005",
        "Figure 5B, with stability measurements in Table 1",
        "Full-length V400I and K508R retained FNIP2 binding. Deleting Glu510 reduced binding and "
        "also caused aggregation, leaving its direct contribution to the interface unresolved.",
    ),
    ReviewNote(
        "Phosphorylation of full-length folliculin", "https://pubmed.ncbi.nlm.nih.gov/25126726/", "Figure 5",
        "Dunlop et al. observed phosphorylation at Ser406, Ser537 and Ser542 in full-length cellular FLCN "
        "after ULK1 coexpression. All three positions are modeled in this chain.", (66, 197, 202),
    ),
)
_NOTES = {
    ("9TFX", "A", "dd07183e21dc9094e2659c72ed4bcf0c6d2900fdb80f4082aea5c6a7eba91b31"): (
        ReviewNote(
            "Arabidopsis CKA1 complex with CKB1", "https://doi.org/10.1101/2025.11.27.691040",
            "Sturm et al., preprint, Figure 7a-e and PDB 9TFY",
            "In 9TFX, CKA1 binds the small molecule InsP6. Sturm et al. also observed CKA1 and CKB1 "
            "together in solution and in the 5.5 Å structure 9TFY. The study resolves the assembly, "
            "with the individual CKA1 residues responsible for CKB1 binding still undetermined.",
        ),
        ReviewNote(
            "Reconstitution of plant casein kinase II", "https://pubmed.ncbi.nlm.nih.gov/7696877/",
            "Klimczak et al., abstract, assembly of purified recombinant subunits",
            "Purified Arabidopsis CKA1 and CKB1 assembled into a complex containing two copies of "
            "each subunit. Adding CKB1 increased the kinase activity measured with casein.",
        ),
    ),
    ("3V42", "A", _FLCN_SHA256): _FLCN_NOTES,
    ("3V42", "B", _FLCN_SHA256): _FLCN_NOTES,
    ("2CR8", "A", "aeb96e7e07c93f3fecd9ed25e2f9b5e2d703a63e0b66ce46e5be862b365c1425"): (
        ReviewNote(
            "MDM4 domain studied with p53", "https://pubmed.ncbi.nlm.nih.gov/18677113/",
            "Popowicz et al., human MDM4\u2013p53 complex, PDB 3DAB",
            "Popowicz et al. observed a p53 peptide bound to the N-terminal MDM4 construct spanning residues "
            "23\u2013111. Chain A in this download contains the MDM4 zinc-finger segment at residues 300\u2013339. "
            "The studied p53 interface lies outside this construct.",
        ),
        ReviewNote(
            "RPL11 binding specificity for MDM2", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4526736/",
            "Zheng et al., Figure 5D\u2013E, GST pull-down assays",
            "Zheng et al. observed RPL11 binding to the related protein MDM2. Wild-type MDM4 showed "
            "no comparable binding in their pull-down assays.",
        ),
    ),
    ("2FZ4", "A", "c851c21b5a8618cbd3cbb8dfad1131ab2fbcaa92fef8d611b0e5e8ad9f4f0be2"): (
        ReviewNote(
            "XPB interaction with Bax1", "https://pubmed.ncbi.nlm.nih.gov/32374860/", "Figures 1 and 2 and PDB 6P66",
            "The study measured Bax1 binding to XPB residues 234-452. This download covers native XPB 1-217, "
            "so the binding region lies outside the downloaded construct.",
        ),
    ),
    ("6NYT", "A", "272ab83a4347c5cefdcfa7edfaefee24cb4c5353fb20db844d3317fe4f689baf"): (
        ReviewNote(
            "Munc13 C2B binding assay", "https://pubmed.ncbi.nlm.nih.gov/26196145/", "Figure 1 and Methods",
            "The CaV2.2 binding assay tested two residues together in rat Munc13-1 C2B. Their individual "
            "contributions were not measured. The deposited domain carries an additional substitution.",
        ),
    ),
}


@dataclass(frozen=True)
class _Mapping:
    canonical: int
    label: int
    author: int


@dataclass(frozen=True)
class ReviewedDownload:
    entry: str
    chain: str
    sha256: str
    interface: ReferenceInterface | None = None
    notes: tuple[ReviewNote, ...] = ()
    sifts_sha256: str = ""
    mapping: tuple[_Mapping, ...] = ()
    # SIFTS PDB cross-references use the author's chain identifier.
    author_chain: str = ""
    verify_note_archive: bool = False


# Reviewed excerpts from the residue-level SIFTS XML for these exact archive bytes.
# An equivalent public construct outside these snapshots obtains its own SIFTS record.
_PINNED = {
    "7GY4": ReviewedDownload(
        "7GY4", "A", "646ce46e4e7b8e4aa21b7c0c1399a5271fb6c42ce5d6670b0037df26eefee1a9", _HSPA1A,
        sifts_sha256="d0c3a0d65468b86b322315a257a95de8ace5adb4d8f86310741458c8ff6e3a8e",
        mapping=(_Mapping(273, 278, 273), _Mapping(281, 286, 281), _Mapping(283, 288, 283)),
    ),
    "6YZC": ReviewedDownload(
        "6YZC", "A", "60c1aac5c055938eded0f8cf695c653403f46ad7867a540133201da3d16e46eb", _TRYPSIN,
        sifts_sha256="3df14f80d015c9bf9571d096810d9d9c5e64e3a8b8ecc3f115e7c754fcc46b76",
        mapping=(_Mapping(194, 171, 189), _Mapping(228, 205, 227)),
    ),
}
_HSPA1A_CONSTRUCT = "472add266aa787d2a97785e715959421bd3e9f2afcd52d943166216c1d885e22"
_TRYPSIN_CONSTRUCT = "fef138107d090c59d7bf540d8a8904e1fb5e48559210de675230fd6703101b8d"


def _compatible_interface(cif: CIFFile, chain: str) -> tuple[ReferenceInterface, str] | None:
    """Identify the reviewed protein and experimental context on the selected label chain."""
    block = cif.block
    try:
        accession = str(block["struct_ref"]["pdbx_db_accession"].as_item())
        if accession not in {_HSPA1A.accession, _TRYPSIN.accession}:
            return None
        poly = block["entity_poly"]
        entity_id = str(poly["entity_id"].as_item())
        author = str(poly["pdbx_strand_id"].as_item())
        asym = block["struct_asym"]
        chains = [label for label, entity in zip(asym["id"].as_array(str), asym["entity_id"].as_array(str), strict=True)
                  if entity == entity_id]
        if (str(block["struct_ref"]["db_name"].as_item()) != "UNP"
                or str(block["struct_ref"]["entity_id"].as_item()) != entity_id or chains != [chain]
                or author in {"", ".", "?"} or "," in author
                or str(poly["type"].as_item()) != "polypeptide(L)"
                or str(block["exptl"]["method"].as_item()) != "X-RAY DIFFRACTION"
                or set(block["entity"]["type"].as_array(str)) != {"polymer", "non-polymer", "water"}
                or str(block["pdbx_struct_assembly"]["oligomeric_count"].as_item()) != "1"):
            return None
        sequence = "".join(str(block["entity_poly"]["pdbx_seq_one_letter_code_can"].as_item()).split())
        sequence_digest = hashlib.sha256(sequence.encode()).hexdigest()
        ligands = set(block["pdbx_entity_nonpoly"]["comp_id"].as_array(str))
        if accession == _HSPA1A.accession:
            if (str(block["pdbx_deposit_group"]["group_id"].as_item()) == "G_1002087"
                    and str(block["entity_src_gen"]["pdbx_gene_src_ncbi_taxonomy_id"].as_item()) == "9606"
                    and sequence_digest == _HSPA1A_CONSTRUCT and ligands == {"GBA", "EDO", "PO4", "MG", "HOH"}):
                return _HSPA1A, author
        elif sequence_digest == _TRYPSIN_CONSTRUCT:
            # Older depositions may identify the source organism in entity_src_gen.
            # The host organism does not establish the origin of the trypsin.
            taxa = [str(block[category][field].as_item()) for category, field in (
                ("entity_src_nat", "pdbx_ncbi_taxonomy_id"), ("entity_src_gen", "pdbx_gene_src_ncbi_taxonomy_id"),
            ) if category in block and str(block[category]["entity_id"].as_item()) == entity_id]
            if set(taxa) != {"9913"}:
                return None
            if ligands == {"CA", "HOH"}:
                if (str(poly["nstd_monomer"].as_item()) == "no" and str(poly["nstd_linkage"].as_item()) == "no"
                        and "".join(str(poly["pdbx_seq_one_letter_code"].as_item()).split()) == sequence):
                    return _TRYPSIN, author
                return None
            if ligands != {"AMH", "CA", "EDO", "HOH"}:
                return None
            feature = block["pdbx_entity_instance_feature"]
            if (str(feature["comp_id"].as_item()), str(feature["feature_type"].as_item())) == (
                "AMH", "SUBJECT OF INVESTIGATION",
            ):
                return _TRYPSIN, author
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    return None


def _rows(cif: CIFFile, category: str, *fields: str) -> Iterator[tuple[str, ...]]:
    table = cif.block[category]
    return zip(*(table[field].as_array(str) for field in fields), strict=True)


def _larp1_notes(cif: CIFFile, entry: str, chain: str) -> tuple[ReviewNote, ...]:
    """Map the measured RNA site using the study's 1019-residue isoform numbering."""
    try:
        primary = [pmid for key, pmid, doi in _rows(cif, "citation", "id", "pdbx_database_id_PubMed",
                                                     "pdbx_database_id_DOI")
                   if key == "primary" and doi.lower() == "10.1093/nar/gkac696"]
        if primary != ["35979957"]:
            return ()
        entities = dict(_rows(cif, "struct_asym", "id", "entity_id"))
        target = entities[chain]
        polymers = list(_rows(cif, "entity_poly", "entity_id", "type", "pdbx_strand_id",
                              "pdbx_seq_one_letter_code", "nstd_monomer"))
        ((author, sequence),) = [(strand, seq) for entity, kind, strand, seq, _ in polymers
                                 if entity == target and kind == "polypeptide(L)"]
        rna = {entity for entity, kind, _, seq, nonstandard in polymers
               if kind == "polyribonucleotide" and nonstandard == "no" and set(seq.strip()) == {"A"}}
        if not rna or {entity for entity, *_ in polymers} != {target, *rna}:
            return ()
        refs = {ref for ref, entity, db, acc in _rows(cif, "struct_ref", "id", "entity_id", "db_name",
                                                      "pdbx_db_accession")
                if (entity, db, acc) == (target, "UNP", "Q6PKG0-3")}
        segments = [(start, end, first, last) for ref, pdb, strand, acc, start, end, first, last in _rows(
            cif, "struct_ref_seq", "ref_id", "pdbx_PDB_id_code", "pdbx_strand_id", "pdbx_db_accession",
            "db_align_beg", "db_align_end", "seq_align_beg", "seq_align_end")
            if ref in refs and (pdb.upper(), strand, acc) == (entry, author, "Q6PKG0-3")]
        ((start, end, first, last),) = segments
        domain = "".join(sequence.split())[int(first) - 1:int(last)]
        if ((start, end) != ("323", "410") or int(first) < 1 or int(last) - int(first) != 410 - 323
                or hashlib.sha256(domain.encode()).hexdigest() !=
                "f128cc219eedf315a41552a65185f644cc698d6268a050de0de4c02f31bd5a81"):
            return ()
        expected = {"333": "GLN", "336": "TYR", "348": "PHE"}
        labels = {}
        for label, entity, seq, comp, author_id, author_comp, strand, ins in _rows(
            cif, "pdbx_poly_seq_scheme", "asym_id", "entity_id", "seq_id", "mon_id", "auth_seq_num",
            "auth_mon_id", "pdb_strand_id", "pdb_ins_code",
        ):
            if (label, entity, strand) != (chain, target, author) or author_id not in expected:
                continue
            if (comp != expected[author_id] or author_comp != comp or ins not in {".", "?"} or author_id in labels
                    or int(seq) - int(first) != int(author_id) - int(start)):
                return ()
            labels[author_id] = int(seq)
        if labels.keys() != expected.keys():
            return ()
        atoms = {(int(seq), comp, author_id) for label, strand, seq, comp, author_id, atom, model in _rows(
            cif, "atom_site", "label_asym_id", "auth_asym_id", "label_seq_id", "label_comp_id", "auth_seq_id",
            "label_atom_id", "pdbx_PDB_model_num",
        ) if label == chain and strand == author and atom == "CA" and model == "1" and int(seq) in labels.values()}
        if atoms != {(label, expected[author_id], author_id) for author_id, label in labels.items()}:
            return ()
        # Deposited sequence alone can include unmodeled RNA. Check the actual first coordinate model.
        if not any(entity in rna and model == "1" and 0 < float(occ) <= 1
                   and all(math.isfinite(float(v)) for v in xyz)
                   for entity, model, occ, *xyz in _rows(cif, "atom_site", "label_entity_id", "pdbx_PDB_model_num",
                                                         "occupancy", "Cartn_x", "Cartn_y", "Cartn_z")):
            return ()
    except (IndexError, KeyError, TypeError, ValueError):
        return ()
    return (
        ReviewNote("Measured poly(A) RNA-binding site on LARP1", "https://pubmed.ncbi.nlm.nih.gov/35979957/",
                   "Figure 5B, isothermal titration calorimetry",
                   "Kozlov et al. measured weaker poly(A) binding after individual substitutions at Gln333, "
                   "Tyr336 and Phe348. These are author residue numbers in the 1019-residue LARP1 isoform. "
                   "The highlighted positions are on the protein in the selected RNA complex.",
                   tuple(labels[number] for number in expected), tuple(map(int, expected))),
        ReviewNote("LARP1 binding to the protein partner PABPC1", "https://pubmed.ncbi.nlm.nih.gov/33292040/",
                   "Figures 4C\u2013E, NMR and calorimetry with the PAM2 peptide",
                   "The PABPC1 assay used LARP1 residues 417\u2013437 of the 1019-residue isoform. "
                   "This download contains isoform residues 323\u2013410, "
                   "so the tested peptide is outside the construct."),
    )


def match_download(public_id: str, chain: str, sha256: str, *, cif: CIFFile | None = None) -> ReviewedDownload | None:
    """Recognize byte-pinned files, or identify a public download for archive and SIFTS verification."""
    if hotspot_sources.public_entry_id(public_id) != public_id:
        return None
    if ref := _DEPOSITED_INTERFACES.get((public_id, chain, sha256)):
        return ReviewedDownload(public_id, chain, sha256, ref, author_chain=ref.reference_author_chain)
    if (pinned := _PINNED.get(public_id)) is not None and (pinned.chain, pinned.sha256) == (chain, sha256):
        return pinned
    if notes := _NOTES.get((public_id, chain, sha256)):
        return ReviewedDownload(public_id, chain, sha256, notes=notes)
    if cif is not None and (notes := _larp1_notes(cif, public_id, chain)):
        return ReviewedDownload(public_id, chain, sha256, notes=notes, verify_note_archive=True)
    if cif is not None and (match := _compatible_interface(cif, chain)) is not None:
        interface, author_chain = match
        return ReviewedDownload(public_id, chain, sha256, interface, author_chain=author_chain)
    return None


def verify_archive(target: ReviewedDownload, read: Callable[[str, str], bytes]) -> None:
    try:
        content = read(cif_url(target.entry), "chemical/x-mmcif")
    except (OSError, HTTPException, ValueError) as exc:
        raise OSError("The public archive file could not be retrieved for verification.") from exc
    if hashlib.sha256(content).hexdigest() != target.sha256:
        raise ValueError("The selected CIF differs from the public archive file for this entry.")


def _public_mapping(
    target: ReviewedDownload, read: Callable[[str, str], bytes],
) -> tuple[tuple[_Mapping, ...], str]:
    assert target.interface is not None
    verify_archive(target, read)
    try:
        data = read(_sifts_url(target.entry), "application/gzip")
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as source:
            xml = source.read(8 * 1024 * 1024 + 1)
        if len(xml) > 8 * 1024 * 1024 or b"<!DOCTYPE" in xml.upper():
            raise OSError("Could not verify the size or format of the public SIFTS mapping.")
        root = ET.fromstring(xml)
    except (ET.ParseError, zlib.error, EOFError, HTTPException, OSError, ValueError) as exc:
        raise OSError("The public residue-level SIFTS mapping could not be retrieved and read.") from exc
    if root.get("dbSource") != "PDBe" or root.get("dbAccessionId", "").upper() != target.entry:
        raise ValueError("The SIFTS mapping belongs to a different structure.")
    expected = {site.uniprot_position: site.comp_id for site in target.interface.contacts}
    mapping = []
    for residue in root.iterfind(".//{*}residue"):
        pdb = [cross for cross in residue.findall("{*}crossRefDb") if cross.get("dbSource") == "PDB"
               and cross.get("dbChainId") == (target.author_chain or target.chain)
               and cross.get("dbAccessionId", "").upper() == target.entry]
        if not pdb:
            continue
        uniprot = [cross for cross in residue.findall("{*}crossRefDb") if cross.get("dbSource") == "UniProt"
                   and cross.get("dbAccessionId") == target.interface.accession]
        for cross in uniprot:
            position = cross.get("dbResNum", "")
            if not position.isdecimal() or int(position) not in expected:
                continue
            name = expected[int(position)]
            label = residue.get("dbResNum", "")
            auth = pdb[0].get("dbResNum", "")
            if (residue.get("dbSource") != "PDBe" or len(pdb) != 1 or len(uniprot) != 1
                    or not label.isdecimal() or not auth.isdecimal()
                    or residue.get("dbResName") != name or pdb[0].get("dbResName") != name):
                raise ValueError("SIFTS could not uniquely identify the studied residue on the selected chain.")
            mapping.append(_Mapping(int(position), int(label), int(auth)))
    return tuple(mapping), hashlib.sha256(xml).hexdigest()


def map_interface(
    download: ReviewedDownload, cif: CIFFile, path: Path, span: tuple[int, int], *,
    read: Callable[[str, str], bytes] | None = None,
) -> tuple[HotspotPatch, dict[str, object]]:
    """Resolve each reviewed atom on the selected chain, preserving label, author and UniProt numbering."""
    ref = download.interface
    if ref is None:
        raise ValueError("This evidence has no reviewed reference-complex interface.")
    observed = ()
    if _DEPOSITED_INTERFACES.get((download.entry, download.chain, download.sha256)) == ref:
        with path.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != ref.reference_sha256:
                raise ValueError("The selected CIF differs from the reviewed reference file.")
        observed = verify_deposited_contacts(cif, ref, sha256=download.sha256)
        if len(observed) != len(ref.contacts):
            raise ValueError("The downloaded complex does not resolve every contact named in the study.")
        mappings = tuple(_Mapping(c.uniprot_position, c.reference_label, c.reference_author) for c in ref.contacts)
        digest = ref.reference_sifts_sha256
    elif _PINNED.get(download.entry) == download:
        mappings, digest = download.mapping, download.sifts_sha256
    elif (ref, download.author_chain) == _compatible_interface(cif, download.chain):
        mappings, digest = _public_mapping(download, read or hotspot_sources._get)
    else:
        raise ValueError("The selected construct does not match the reviewed protein and experimental context.")
    mapped = {row.canonical: row for row in mappings}
    if len(mapped) != len(mappings) or set(mapped) != {contact.uniprot_position for contact in ref.contacts}:
        raise ValueError("SIFTS does not map every studied residue exactly once onto this chain.")
    if any(row.label < span[0] or row.label > span[1] for row in mappings):
        raise ValueError("The reference interface extends outside the selected target span.")

    table = cif.block["atom_site"]
    fields = ("label_asym_id", "label_seq_id", "auth_asym_id", "auth_seq_id", "label_comp_id",
              "pdbx_PDB_ins_code", "label_atom_id", "pdbx_PDB_model_num", "occupancy", "Cartn_x", "Cartn_y", "Cartn_z")
    if any(field not in table for field in fields):
        raise ValueError("The file lacks the coordinate identifiers needed to verify this interface.")
    rows = tuple(zip(*(table[field].as_array(str) for field in fields), strict=True))
    request = []
    records = []
    for index, contact in enumerate(ref.contacts):
        row = mapped[contact.uniprot_position]
        atoms = [record for record in rows if record[0] == download.chain and record[1] == str(row.label)]
        ids = {(a[2], a[3], a[4], a[5], a[7]) for a in atoms}
        if len(ids) != 1:
            raise ValueError(f"Residue {row.label} has missing or ambiguous coordinate identifiers.")
        auth_chain, number, name, insertion, model = ids.pop()
        if ((auth_chain, number, name) != (download.author_chain or download.chain, str(row.author), contact.comp_id)
                or insertion not in {".", "?"} or model != "1"):
            raise ValueError(f"Residue {row.label} does not match the SIFTS identity in the selected coordinate model.")
        if not any(a[6] == contact.atom and 0 < float(a[8]) <= 1
                   and all(math.isfinite(float(component)) for component in a[9:12]) for a in atoms):
            raise ValueError(f"No observed {contact.comp_id} {row.author} atom {contact.atom} on the selected chain.")
        request.append((row.label, contact.atom))
        records.append({
            "comp_id": contact.comp_id, "auth_seq_id": row.author, "label_seq_id": row.label,
            "uniprot_position": row.canonical, "label_atom_id": contact.atom,
            "reference_auth_seq_id": contact.reference_author, "reference_label_seq_id": contact.reference_label,
            "reference_partner_atom": contact.partner_atom,
            **({"reference_water": contact.water} if contact.water else {}),
            **({"observed_contact": observed[index]} if observed else {}),
        })
    patch = resolve_study_atoms(path, download.chain, *span, tuple(request))
    return patch, {
        "reference_entry": ref.reference_entry, "reference_chain": ref.reference_chain,
        "reference_partner_chain": ref.reference_partner_chain, "reference_auth_chain": ref.reference_author_chain,
        "reference_partner_auth_chain": ref.reference_partner_author_chain, "partner": ref.partner,
        "accession": ref.accession, "partner_accession": ref.partner_accession, "assay_subject": ref.assay_subject,
        "reference_url": f"https://www.rcsb.org/structure/{ref.reference_entry}",
        "reference_sha256": ref.reference_sha256, "reference_sifts_url": _sifts_url(ref.reference_entry),
        "reference_sifts_xml_sha256": ref.reference_sifts_sha256, "target_sifts_url": _sifts_url(download.entry),
        "target_sifts_xml_sha256": digest, "target_auth_chain": download.author_chain or download.chain,
        "positions": records, **({"observed_in_download": True} if observed else {}),
    }
