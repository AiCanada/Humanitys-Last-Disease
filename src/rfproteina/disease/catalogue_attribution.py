"""Publisher attribution for the methods in the post-generation screening catalogue."""

from typing import NamedTuple


class _Attribution(NamedTuple):
    licence: str
    scope: str
    source: str
    citations: tuple[tuple[str, str], ...]


_ATTRIBUTIONS = {
    "flps": _Attribution(
        "BSD-3-Clause", "fLPS 2.0 default windows.",
        "https://github.com/pmharrison/flps2",
        (("fLPS 2.0", "https://github.com/pmharrison/flps2"),),
    ),
    "liability_predictor": _Attribution(
        "MIT", "Six released XGBoost interference classifiers.",
        "https://github.com/jimmyjbling/LiabilityPredictor",
        (("LiabilityPredictor", "https://github.com/jimmyjbling/LiabilityPredictor"),),
    ),
    "metapredict": _Attribution(
        "MIT", "metapredict V3 CPU.",
        "https://github.com/idptools/metapredict",
        (("metapredict", "https://github.com/idptools/metapredict"),),
    ),
    "amesformer": _Attribution(
        "MIT", "Corrected AmesFormer-Pro.",
        "https://github.com/luke-a-thompson/AmesFormer",
        (("AmesFormer-Pro", "https://github.com/luke-a-thompson/AmesFormer"),),
    ),
    "ocular_toxicity_qsar": _Attribution(
        "Apache-2.0", "NIEHS OCUTOXDB ensemble.",
        "https://github.com/NIEHS/OcularToxicityQSAR",
        (("OcularToxicityQSAR", "https://github.com/NIEHS/OcularToxicityQSAR"),),
    ),
    "aiki_sol": _Attribution(
        "Apache-2.0", "Aiki-Sol v2 canonical 147k.",
        "https://github.com/aikium-public/aiki-sol",
        (("Aiki-Sol v2", "https://github.com/aikium-public/aiki-sol"),),
    ),
    "carcpnu": _Attribution(
        "MIT code and CC BY 4.0 fitted parameters", "CarcPNU v1.0.0 graph ensemble and PNU fingerprints.",
        "https://github.com/gityuling/CarcPNU",
        (("CarcPNU", "https://github.com/gityuling/CarcPNU"),),
    ),
    "lilly_medchem_rules": _Attribution(
        "Apache-2.0", "Lilly Medchem Rules default pipeline.",
        "https://github.com/IanAWatson/Lilly-Medchem-Rules",
        (("Lilly Medchem Rules", "https://github.com/IanAWatson/Lilly-Medchem-Rules"),),
    ),
    "picalculax": _Attribution(
        "BSD-3-Clause", "pICalculax rule tables and charge model.",
        "https://github.com/EBjerrum/pICalculax",
        (("pICalculax", "https://github.com/EBjerrum/pICalculax"),),
    ),
    "bbbscope": _Attribution(
        "MIT", "BBBScope application and released classifiers. Credit the B3DB dataset separately.",
        "https://github.com/yboulaamane/BBBScope", (("BBBScope", "https://github.com/yboulaamane/BBBScope"),),
    ),
    "biogen_solubility": _Attribution(
        "MIT (repository licence)",
        "The original Computational-ADME repository includes the Biogen study CSV. "
        "Identify the release that supplied the measurements.",
        "https://github.com/molecularinformatics/Computational-ADME",
        (("Fang et al. (2023)", "https://doi.org/10.1021/acs.jcim.3c00160"),),
    ),
    "cellgemma": _Attribution(
        "Apache-2.0",
        "Google's CellGemma E4B model weights. Credit the source and release of any external control separately.",
        "https://huggingface.co/google/cellgemma-e4b",
        ((
            "Wang et al. (2026), Predicting Transcriptional Responses to Diverse Perturbations with CellGemma",
            "https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf",
        ),),
    ),
    "chembl_structure_check": _Attribution(
        "MIT",
        "ChEMBL Structure Pipeline software. ChEMBL database records have their own terms.",
        "https://github.com/chembl/ChEMBL_Structure_Pipeline",
        (("Bento et al. (2020)", "https://doi.org/10.1186/s13321-020-00456-1"),),
    ),
    "copairs": _Attribution(
        "BSD-3-Clause",
        "The copairs software used to assess replicate profiles.",
        "https://github.com/cytomining/copairs",
        (("Kalinin et al. (2025)", "https://doi.org/10.1038/s41467-025-60306-2"),),
    ),
    "dssp4": _Attribution(
        "BSD-2-Clause",
        "The DSSP 4 implementation distributed as mkdssp. Cite the original method and the version 4 publication.",
        "https://github.com/PDB-REDO/dssp",
        (
            ("Kabsch and Sander (1983)", "https://doi.org/10.1002/bip.360221211"),
            ("Hekkelman et al. (2025)", "https://doi.org/10.1002/pro.70208"),
        ),
    ),
    "msbuddy": _Attribution(
        "Apache-2.0",
        "The msbuddy software that produced the supplied formula rankings. "
        "Credit separately supplied spectral references under their own terms.",
        "https://github.com/Philipbear/msbuddy",
        (("Xing et al. (2023)", "https://doi.org/10.1038/s41592-023-01850-x"),),
    ),
    "pknca": _Attribution(
        "AGPL-3",
        "The upstream PKNCA R package. Record the version used to produce the supplied analysis.",
        "https://cran.r-project.org/web/packages/PKNCA/index.html",
        (("Denney, Duvvuri and Buckeridge (2015)", "https://cran.r-project.org/web/packages/PKNCA/citation.html"),),
    ),
    "pybmds": _Attribution(
        "MIT",
        "EPA BMDS software. EPA asks for the pybmds and bmdscore versions and the date the fit was run.",
        "https://github.com/USEPA/BMDS",
        (("EPA guidance for citing BMDS results", "https://www.epa.gov/bmds/citing-bmds-results"),),
    ),
    "tcplfit2": _Attribution(
        "MIT with the accompanying LICENSE file",
        "The tcplfit2 R package. Record the producer version for the supplied concentration-response fit.",
        "https://cran.r-project.org/web/packages/tcplfit2/index.html",
        (("tcplfit2 software release", "https://doi.org/10.32614/CRAN.package.tcplfit2"),),
    ),
    "thunor": _Attribution(
        "GPL-3.0",
        "The Thunor Core software used to analyse cell proliferation.",
        "https://github.com/alubbock/thunor",
        (("Lubbock et al. (2021)", "https://doi.org/10.1093/nar/gkab424"),),
    ),
    "tox21_interference": _Attribution(
        "PubChem depositor-specific terms",
        "Measured Tox21 counterscreen records. Credit Tox21/NCATS and each PubChem BioAssay ID used.",
        "https://pubchem.ncbi.nlm.nih.gov/docs/downloads",
        (("Borrel et al. (2020)", "https://pubmed.ncbi.nlm.nih.gov/32132587/"),),
    ),
    "usalign": _Attribution(
        "US-align upstream permission and notice terms",
        "US-align software. The authors list additional references for particular alignment modes.",
        "https://github.com/pylelab/USalign/blob/master/LICENSE",
        (("Zhang et al. (2022)", "https://doi.org/10.1038/s41592-022-01585-1"),),
    ),
}


def get_catalogue_attribution(method_id: str) -> dict[str, object] | None:
    """Return a fresh JSON record for a registered method, or None for an unknown ID."""
    entry = _ATTRIBUTIONS.get(method_id)
    if entry is None:
        return None
    return {
        "licence": entry.licence,
        "scope": entry.scope,
        "source": entry.source,
        "citations": [{"label": label, "url": url} for label, url in entry.citations],
    }
