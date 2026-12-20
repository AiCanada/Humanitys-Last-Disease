"""Theoretical properties and preparation warnings for laboratory constructs."""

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
)


def compute_protein_metrics(native_seq: str, synthesis_method: str, tag: str = DEFAULT_TAG) -> dict:
    """Analyze the proposed construct, with the tag retained for recombinant expression.

    Synthesis method must be specified before reporting construct properties.
    The two extinction coefficients describe reduced cysteines and maximal
    cystine pairing, respectively. Neither value establishes the oxidation state.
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
    if not (is_peptide or is_recombinant):
        metrics["auto_qc_flags"] = "WARN: Confirm synthesis method before assigning tag and construct metrics"
        return metrics
    if is_recombinant and modified_termini:
        metrics["auto_qc_flags"] = "WARN: Confirm recombinant construct and terminal modifications before applying tag"
        return metrics

    full_seq = clean_seq if is_peptide else tag.strip().upper() + clean_seq
    if set(full_seq) - _AMINO_ACIDS:
        metrics["auto_qc_flags"] = "WARN: Expression tag contains noncanonical residues; construct metrics unavailable"
        return metrics

    analyzed = ProteinAnalysis(full_seq)
    reduced, oxidized = analyzed.molar_extinction_coefficient()
    cys_count = full_seq.count("C")
    flags = []
    if modified_termini:
        flags.append("WARN: Terminal modifications excluded from theoretical MW and pI; verify modified product")
    if not (full_seq.count("W") or full_seq.count("Y")):
        flags.append("WARN: No W/Y residues (weak A280; consider Bradford/BCA or A205)")
    if cys_count % 2:
        flags.append(f"WARN: Odd number of Cysteines ({cys_count}); check for unpaired Cys")
    if is_peptide and len(full_seq) > 40:
        flags.append("WARN: Length >40 aa; SPPS yield may drop, consider recombinant expression")

    assume_cystine = cys_count >= 2
    metrics.update(
        aa_seq_tagged=full_seq,
        length_aa=len(full_seq),
        mw_da_tagged=round(analyzed.molecular_weight(), 1),
        pi_theoretical=round(analyzed.isoelectric_point(), 2),
        ext_coeff_m1cm1=oxidized if assume_cystine else reduced,
        ext_coeff_reduced_m1cm1=reduced,
        ext_coeff_oxidized_m1cm1=oxidized,
        ext_coeff_basis="cystine_pairing_assumed" if assume_cystine else "reduced",
        cys_count=cys_count,
        auto_qc_flags="; ".join(flags) if flags else "OK",
    )
    return metrics
