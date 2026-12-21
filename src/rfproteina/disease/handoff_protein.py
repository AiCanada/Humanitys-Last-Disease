"""Theoretical properties and preparation warnings for laboratory constructs."""

from Bio.Data.IUPACData import atom_weights
from Bio.SeqUtils.ProtParam import ProteinAnalysis

DEFAULT_TAG = "MGSSHHHHHHSSGENLYFQG"
_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
PROTEIN_METRIC_FIELDS = (
    "aa_seq_native",
    "synthesis_method",
    "aa_seq_tagged",
    "length_aa",
    "mw_da_tagged",
    "pi_theoretical",
    "ext_coeff_m1cm1",
    "ext_coeff_reduced_m1cm1",
    "ext_coeff_oxidized_m1cm1",
    "ext_coeff_basis",
    "cys_count",
    "auto_qc_flags",
    "mw_da_native",
    "ext_coeff_native_reduced_m1cm1",
    "ext_coeff_native_oxidized_m1cm1",
    "cys_count_native",
    "max_intrachain_disulfide_pairs",
    "mw_da_tagged_oxidized",
    "ext_coeff_annotated_m1cm1",
)


def compute_protein_metrics(
    native_seq: str,
    synthesis_method: str,
    tag: str = DEFAULT_TAG,
    *,
    annotated_intrachain_pairs: int | None = None,
) -> dict:
    """Analyze the proposed construct, with the tag retained for recombinant expression.

    The native sequence has independent theoretical properties. Synthesis
    method must be specified before reporting construct properties. Masses use
    average atomic weights. Reduced and maximally paired extinction estimates
    describe possible oxidation states. A validated positive intrachain pair
    count also permits estimates for those annotated disulfides.
    Explicit terminal acetylation and amidation are kept in the native sequence
    and flagged because ProtParam models an unmodified linear peptide.
    """
    native_seq = native_seq.strip().upper()
    synthesis_method = synthesis_method.strip()
    metrics: dict[str, str | int | float | None] = dict.fromkeys(PROTEIN_METRIC_FIELDS)
    metrics.update(aa_seq_native=native_seq, synthesis_method=synthesis_method, aa_seq_tagged="", ext_coeff_basis="")
    clean_seq = native_seq.removeprefix("AC-").removesuffix("-NH2")
    modified_termini = clean_seq != native_seq
    if not clean_seq or set(clean_seq) - _AMINO_ACIDS:
        metrics["auto_qc_flags"] = (
            "WARN: Exact canonical amino-acid sequence unavailable; construct metrics unavailable"
        )
        return metrics

    is_peptide = synthesis_method.upper().startswith("SPPS")
    is_recombinant = synthesis_method.upper().startswith("RECOMBINANT")
    native_analysis = ProteinAnalysis(clean_seq)
    native_reduced, native_oxidized = native_analysis.molar_extinction_coefficient()
    native_cys = clean_seq.count("C")
    metrics.update(
        mw_da_native=round(native_analysis.molecular_weight(), 1),
        ext_coeff_native_reduced_m1cm1=native_reduced,
        ext_coeff_native_oxidized_m1cm1=native_oxidized,
        cys_count_native=native_cys,
        max_intrachain_disulfide_pairs=native_cys // 2,
    )
    flags = []
    if modified_termini:
        flags.append("WARN: Terminal modifications excluded from theoretical MW and pI; verify modified product")
    if not (clean_seq.count("W") or clean_seq.count("Y")):
        sample = "for the native sequence"
        if is_recombinant:
            sample = "after tag cleavage" if set(tag.upper()) & {"W", "Y"} else "before and after tag cleavage"
        flags.append(
            f"WARN: No W/Y residues (A280 may approach zero {sample}, consider A205 or compatible Bradford/BCA)"
        )
    if not (is_peptide or is_recombinant):
        flags.append("WARN: Confirm synthesis method before assigning tag and construct metrics")
        metrics["auto_qc_flags"] = "; ".join(flags)
        return metrics
    if is_recombinant and modified_termini:
        flags.append("WARN: Confirm recombinant construct and terminal modifications before applying tag")
        metrics["auto_qc_flags"] = "; ".join(flags)
        return metrics

    full_seq = clean_seq if is_peptide else tag.strip().upper() + clean_seq
    if set(full_seq) - _AMINO_ACIDS:
        flags.append("WARN: Expression tag contains noncanonical residues; construct metrics unavailable")
        metrics["auto_qc_flags"] = "; ".join(flags)
        return metrics

    analyzed = native_analysis if is_peptide else ProteinAnalysis(full_seq)
    reduced, oxidized = analyzed.molar_extinction_coefficient()
    cys_count = full_seq.count("C")
    if cys_count % 2:
        flags.append(f"WARN: Odd number of Cysteines ({cys_count}); check for unpaired Cys")
    if is_peptide and len(full_seq) > 40:
        flags.append("WARN: Length >40 aa; SPPS yield may drop, consider recombinant expression")

    assume_cystine = cys_count >= 2
    mass = analyzed.molecular_weight()
    metrics.update(
        aa_seq_tagged=full_seq,
        length_aa=len(full_seq),
        mw_da_tagged=round(mass, 1),
        pi_theoretical=round(analyzed.isoelectric_point(), 2),
        ext_coeff_m1cm1=oxidized if assume_cystine else reduced,
        ext_coeff_reduced_m1cm1=reduced,
        ext_coeff_oxidized_m1cm1=oxidized,
        ext_coeff_basis="cystine_pairing_assumed" if assume_cystine else "reduced",
        cys_count=cys_count,
    )
    if annotated_intrachain_pairs is not None:
        if (
            type(annotated_intrachain_pairs) is int
            and 0 < annotated_intrachain_pairs <= native_cys // 2
            and cys_count == native_cys
            and not modified_termini
        ):
            annotated_extinction = reduced + 125 * annotated_intrachain_pairs
            metrics.update(
                ext_coeff_m1cm1=annotated_extinction,
                ext_coeff_annotated_m1cm1=annotated_extinction,
                ext_coeff_basis="cif_annotated_intrachain",
                mw_da_tagged_oxidized=round(mass - 2 * atom_weights["H"] * annotated_intrachain_pairs, 1),
            )
        else:
            flags.append("WARN: Annotated disulfide count is incompatible with the construct. Review CIF chemistry")
    metrics["auto_qc_flags"] = "; ".join(flags) if flags else "OK"
    return metrics
