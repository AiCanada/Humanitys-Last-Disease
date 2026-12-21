import pytest
from Bio.Data.IUPACData import atom_weights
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
    native = ProteinAnalysis("ACDCW")
    assert result["mw_da_native"] == round(native.molecular_weight(), 1)
    native_reduced, native_oxidized = native.molar_extinction_coefficient()
    assert result["ext_coeff_native_reduced_m1cm1"] == native_reduced
    assert result["ext_coeff_native_oxidized_m1cm1"] == native_oxidized
    assert result["cys_count_native"] == 2
    assert result["max_intrachain_disulfide_pairs"] == 1
    assert result["mw_da_tagged_oxidized"] is None
    assert result["ext_coeff_annotated_m1cm1"] is None


def test_native_a280_warning_remains_visible_when_tag_contains_tyrosine():
    result = compute_protein_metrics("ACCCCA", "Recombinant")
    assert result["ext_coeff_native_reduced_m1cm1"] == 0
    assert result["ext_coeff_reduced_m1cm1"] > 0
    assert "No W/Y residues" in result["auto_qc_flags"]
    assert "after tag cleavage" in result["auto_qc_flags"]
    unaromatic_tag = compute_protein_metrics("ACCCCA", "Recombinant", tag="MGSSHHHHHH")
    assert unaromatic_tag["ext_coeff_reduced_m1cm1"] == 0
    assert "before and after tag cleavage" in unaromatic_tag["auto_qc_flags"]


def test_annotated_intrachain_pairs_define_partial_oxidation_estimates():
    result = compute_protein_metrics("ACCCCA", "Recombinant", annotated_intrachain_pairs=1)
    analysis = ProteinAnalysis(DEFAULT_TAG + "ACCCCA")
    assert result["max_intrachain_disulfide_pairs"] == 2
    assert result["ext_coeff_annotated_m1cm1"] == result["ext_coeff_reduced_m1cm1"] + 125
    assert result["ext_coeff_m1cm1"] == result["ext_coeff_annotated_m1cm1"]
    assert result["ext_coeff_oxidized_m1cm1"] == result["ext_coeff_reduced_m1cm1"] + 250
    assert result["ext_coeff_basis"] == "cif_annotated_intrachain"
    assert result["mw_da_tagged_oxidized"] == round(analysis.molecular_weight() - 2 * atom_weights["H"], 1)


def test_native_properties_remain_available_when_synthesis_route_is_unknown():
    result = compute_protein_metrics("ACW", "unknown")
    native = ProteinAnalysis("ACW")
    assert result["mw_da_native"] == round(native.molecular_weight(), 1)
    assert result["ext_coeff_native_reduced_m1cm1"] == native.molar_extinction_coefficient()[0]
    assert result["cys_count_native"] == 1
    assert result["max_intrachain_disulfide_pairs"] == 0
    assert result["mw_da_tagged"] is None
    assert result["cys_count"] is None


@pytest.mark.parametrize("tag, pairs", [(DEFAULT_TAG, 2), ("HC", 1)])
def test_incompatible_annotated_pairs_leave_annotation_estimates_blank(tag, pairs):
    result = compute_protein_metrics("ACCW", "Recombinant", tag=tag, annotated_intrachain_pairs=pairs)
    assert result["mw_da_tagged_oxidized"] is None
    assert result["ext_coeff_annotated_m1cm1"] is None
    assert result["ext_coeff_basis"] == "cystine_pairing_assumed"
    assert "review cif chemistry" in result["auto_qc_flags"].lower()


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
