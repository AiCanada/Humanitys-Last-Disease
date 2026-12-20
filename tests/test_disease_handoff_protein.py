import pytest
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from rfproteina.disease.handoff_protein import DEFAULT_TAG, PROTEIN_METRIC_FIELDS, compute_protein_metrics


def test_recombinant_metrics_include_standard_tag():
    result = compute_protein_metrics("acdcw", "Recombinant (E. coli pET)")
    construct = DEFAULT_TAG + "ACDCW"
    analysis = ProteinAnalysis(construct)
    reduced, paired = analysis.molar_extinction_coefficient()

    assert tuple(result) == PROTEIN_METRIC_FIELDS
    assert result["aa_seq_native"] == "ACDCW"
    assert result["aa_seq_tagged"] == construct
    assert result["length_aa"] == len(construct)
    assert result["mw_da_tagged"] == round(analysis.molecular_weight(), 1)
    assert result["pi_theoretical"] == round(analysis.isoelectric_point(), 2)
    assert result["ext_coeff_reduced_m1cm1"] == reduced
    assert result["ext_coeff_oxidized_m1cm1"] == paired
    assert result["ext_coeff_m1cm1"] == paired
    assert result["ext_coeff_basis"] == "cystine_pairing_assumed"
    assert result["auto_qc_flags"] == "OK"


def test_spps_warnings_and_no_tag():
    sequence = "A" * 40 + "C"
    result = compute_protein_metrics(sequence, "spps (chemical)")

    assert result["aa_seq_tagged"] == sequence
    assert result["length_aa"] == 41
    assert result["cys_count"] == 1
    assert result["ext_coeff_m1cm1"] == 0
    assert result["ext_coeff_basis"] == "reduced"
    assert "No W/Y residues" in result["auto_qc_flags"]
    assert "Odd number of Cysteines (1)" in result["auto_qc_flags"]
    assert "Length >40 aa" in result["auto_qc_flags"]


def test_explicit_terminal_modifications_keep_original_notation():
    result = compute_protein_metrics("Ac-ACW-NH2", "SPPS")

    assert result["aa_seq_native"] == "AC-ACW-NH2"
    assert result["aa_seq_tagged"] == "ACW"
    assert result["length_aa"] == 3
    assert "Terminal modifications excluded" in result["auto_qc_flags"]


@pytest.mark.parametrize(
    ("sequence", "method", "tag", "warning"),
    [
        ("ACW", "unknown", DEFAULT_TAG, "Confirm synthesis method"),
        ("AXW", "SPPS", DEFAULT_TAG, "Exact canonical amino-acid sequence unavailable"),
        ("AW-WW", "SPPS", DEFAULT_TAG, "Exact canonical amino-acid sequence unavailable"),
        ("", "SPPS", DEFAULT_TAG, "Exact canonical amino-acid sequence unavailable"),
        ("AC-ACW", "Recombinant", DEFAULT_TAG, "Confirm recombinant construct"),
        ("ACW", "Recombinant", "TAGX", "Expression tag contains noncanonical"),
    ],
)
def test_unavailable_construct_metrics(sequence, method, tag, warning):
    result = compute_protein_metrics(sequence, method, tag)
    assert not result["aa_seq_tagged"]
    assert result["mw_da_tagged"] is None
    assert result["pi_theoretical"] is None
    assert result["ext_coeff_m1cm1"] is None
    assert warning in result["auto_qc_flags"]
