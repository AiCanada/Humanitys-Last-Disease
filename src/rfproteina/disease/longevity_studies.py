"""Primary studies for the longevity panel, grouped by human target or model organism."""

from dataclasses import dataclass
from enum import StrEnum


class Evidence(StrEnum):
    """What the cited finding can inform about the listed target, irrespective of effect size."""

    GENETIC = "Human genetic association"
    GENETIC_NULL = "No human genetic association detected"
    MARKER = "Human biomarker association"
    MODEL = "Target-specific mammalian survival"
    MODEL_VARIABLE = "Mammalian survival varies by subgroup or setting"
    MODEL_NULL = "No additional survival benefit in the target comparison"
    ORTHOLOG = "Invertebrate ortholog and survival"
    INDIRECT = "Indirect survival evidence"
    COMBINATION = "Combined factors and survival"
    CONTEXT = "Related outcome"
    COMPARISON = "Jellyfish model context"


@dataclass(frozen=True)
class StudyCommentary:
    """A publication discussing a study without adding another experiment."""

    citation: str
    pmid: int
    doi: str


@dataclass(frozen=True)
class LongevityStudy:
    """One paper can cover several panel proteins, or only the jellyfish model."""

    symbols: tuple[str, ...]
    citation: str
    pmid: int
    doi: str
    finding: str
    evidence: Evidence
    review_note: str = ""
    commentary: StudyCommentary | None = None


LONGEVITY_STUDIES = (
    # SIRT1
    LongevityStudy(
        ("SIRT1",),
        "Flachsbart et al., Experimental Gerontology (2006)",
        16257164,
        "10.1016/j.exger.2005.09.008",
        "In a German cohort, the SIRT1 variants tested showed no association with exceptional longevity.",
        evidence=Evidence.GENETIC_NULL,
        review_note="The German cohort tested specific variants.",
    ),
    LongevityStudy(
        ("SIRT1",),
        "Herranz et al., Nature Communications (2010)",
        20975665,
        "10.1038/ncomms1001",
        "Moderate Sirt1 overexpression reduced liver DNA damage and some "
        "age-related tumors in mice without extending lifespan.",
        evidence=Evidence.MODEL_NULL,
        review_note="Moderate overexpression improved some outcomes without extending life.",
    ),
    LongevityStudy(
        ("SIRT1",),
        "Satoh et al., Cell Metabolism (2013)",
        24011076,
        "10.1016/j.cmet.2013.07.013",
        "Brain-specific Sirt1 overexpression extended lifespan and delayed signs of aging in mice.",
        evidence=Evidence.MODEL,
        review_note="The mice that lived longer had brain-specific overexpression.",
    ),
    LongevityStudy(
        ("SIRT1",),
        "Mercken et al., Aging Cell (2014)",
        23941528,
        "10.1111/acel.12151",
        "Calorie restriction increased median lifespan equally in mice with one or two functional copies of Sirt1.",
        evidence=Evidence.MODEL_NULL,
        review_note="Calorie restriction worked similarly with one or two functional copies.",
    ),
    LongevityStudy(
        ("SIRT1",),
        "Mitchell et al., Cell Reports (2014)",
        24582957,
        "10.1016/j.celrep.2014.01.031",
        "Mice on a standard diet lived longer and developed metabolic disease "
        "later when given the SIRT1 activator SRT1720.",
        evidence=Evidence.INDIRECT,
    ),
    # MTOR
    LongevityStudy(
        ("MTOR",),
        "Harrison et al., Nature (2009)",
        19587680,
        "10.1038/nature08221",
        "Late-life treatment with the mTOR inhibitor rapamycin extended lifespan in genetically heterogeneous mice.",
        evidence=Evidence.INDIRECT,
    ),
    LongevityStudy(
        ("MTOR",),
        "Wu et al., Cell Reports (2013)",
        23994476,
        "10.1016/j.celrep.2013.07.030",
        "Genetically reducing mTOR expression increased median mouse lifespan by about 20%. "
        "The effects on aging varied across organs.",
        evidence=Evidence.MODEL,
        review_note="The mouse study measured genetic reduction of mTOR.",
    ),
    LongevityStudy(
        ("MTOR",),
        "Miller et al., Aging Cell (2014)",
        24341993,
        "10.1111/acel.12194",
        "Rapamycin extended lifespan in genetically heterogeneous mice. "
        "The size of the benefit varied with dose and sex.",
        evidence=Evidence.INDIRECT,
        review_note="The rapamycin effect varied with dose and sex.",
    ),
    LongevityStudy(
        ("MTOR",),
        "Mannick et al., The Lancet Healthy Longevity (2021)",
        33977284,
        "10.1016/S2666-7568(21)00062-3",
        "In older adults, the mTOR inhibitor RTB101 increased antiviral gene expression. "
        "The phase 3 trial found no reduction in symptomatic respiratory illness.",
        evidence=Evidence.CONTEXT,
        review_note="Phase 3 found no reduction in symptomatic respiratory illness.",
    ),
    LongevityStudy(
        ("MTOR",),
        "Ortega-Molina et al., Nature Aging (2024)",
        38849535,
        "10.1038/s43587-024-00635-x",
        "Mice with mildly increased nutrient signaling through mTORC1 developed "
        "inflammation and organ damage and had shorter lives.",
        evidence=Evidence.INDIRECT,
    ),
    # PRKAA2
    LongevityStudy(
        ("PRKAA2",),
        "Apfeld et al., Genes & Development (2004)",
        15574588,
        "10.1101/gad.1255404",
        "In C. elegans, the AMPK subunit AAK-2 linked cellular energy levels and insulin-like signaling to lifespan.",
        evidence=Evidence.ORTHOLOG,
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Greer et al., Current Biology (2007)",
        17900900,
        "10.1016/j.cub.2007.08.047",
        "In C. elegans, one form of dietary restriction required both AMPK and "
        "the FOXO protein DAF-16 to extend lifespan.",
        evidence=Evidence.INDIRECT,
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Mair et al., Nature (2011)",
        21331044,
        "10.1038/nature09706",
        "AMPK activation extended worm lifespan through changes in the activity "
        "of CRTC-1 and the transcription factor CREB.",
        evidence=Evidence.INDIRECT,
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Stenesen et al., Cell Metabolism (2013)",
        23312286,
        "10.1016/j.cmet.2012.12.006",
        "Adenosine nucleotide synthesis and AMPK signaling regulated adult lifespan and the response to calorie "
        "restriction in Drosophila.",
        evidence=Evidence.INDIRECT,
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Ulgherait et al., Cell Reports (2014)",
        25199830,
        "10.1016/j.celrep.2014.08.006",
        "Activating AMPK in specific fly tissues increased autophagy in other tissues and slowed aging.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Rallis et al., Scientific Reports (2017)",
        28281664,
        "10.1038/srep44257",
        "In S. pombe, deleting the AMPK β subunit gene amk2 alone left chronological lifespan unchanged. "
        "Deleting both amk2 and gsk3 shortened it.",
        evidence=Evidence.INDIRECT,
        review_note="Deleting a different AMPK subunit in yeast left chronological lifespan unchanged.",
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Weir et al., Cell Metabolism (2017)",
        29107506,
        "10.1016/j.cmet.2017.09.024",
        "In C. elegans, blocking mitochondrial fusion or fission prevented lifespan "
        "extension by AMPK activation or dietary restriction.",
        evidence=Evidence.INDIRECT,
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Dos Santos et al., Aging Cell (2026)",
        42810392,
        "10.1111/acel.70721",
        "Direct pharmacological activation of AMPK extended lifespan in fission yeast, worms and flies.",
        evidence=Evidence.INDIRECT,
        review_note="The AMPK results span yeast, worms and flies. They do not isolate human PRKAA2.",
    ),
    LongevityStudy(
        ("PRKAA2",),
        "Qiao et al., Proteomics (2026)",
        42445996,
        "10.1002/pmic.70162",
        "Older mice lacking the AMPK alpha-2 subunit showed more liver inflammation, metabolic dysfunction "
        "and cellular senescence.",
        evidence=Evidence.CONTEXT,
    ),
    # NAMPT
    LongevityStudy(
        ("NAMPT",),
        "van der Veer et al., Journal of Biological Chemistry (2007)",
        17307730,
        "10.1074/jbc.C700018200",
        "Increasing NAMPT allowed cultured human vascular smooth muscle cells to divide more times before senescence.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("NAMPT",),
        "Stein & Imai, The EMBO Journal (2014)",
        24811750,
        "10.1002/embj.201386917",
        "Loss of Nampt disrupted NAD⁺ metabolism in adult mouse neural stem cells and reproduced age-related declines "
        "in their function.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("NAMPT",),
        "Frederick et al., Cell Metabolism (2016)",
        27508874,
        "10.1016/j.cmet.2016.07.005",
        "Loss of muscle Nampt caused progressive weakness in mice. "
        "Lifelong overexpression preserved muscle NAD⁺ and exercise capacity in old age.",
        evidence=Evidence.CONTEXT,
        review_note="Loss of Nampt in muscle caused progressive weakness in this model.",
    ),
    LongevityStudy(
        ("NAMPT",),
        "Yoshida et al., Cell Metabolism (2019)",
        31204283,
        "10.1016/j.cmet.2019.05.015",
        "Extracellular vesicles carrying NAMPT from young mice increased activity and extended survival in aged mice.",
        evidence=Evidence.INDIRECT,
        review_note="The survival study used vesicles carrying NAMPT.",
    ),
    LongevityStudy(
        ("NAMPT",),
        "Chubanava et al., Cell Metabolism (2025)",
        40311622,
        "10.1016/j.cmet.2025.04.002",
        "Disrupting Nampt in adult mouse muscle reduced NAD⁺ by 85% while preserving strength, "
        "exercise tolerance and muscle structure during aging.",
        evidence=Evidence.CONTEXT,
        review_note="Muscle strength was preserved after disruption in adulthood.",
    ),
    # FOXO3
    LongevityStudy(
        ("FOXO3",),
        "Willcox et al., PNAS (2008)",
        18765803,
        "10.1073/pnas.0801030105",
        "FOXO3A variants were associated with longevity in men of Japanese ancestry.",
        evidence=Evidence.GENETIC,
        review_note="The initial cohort included men of Japanese ancestry.",
    ),
    LongevityStudy(
        ("FOXO3",),
        "Flachsbart et al., PNAS (2009)",
        19196970,
        "10.1073/pnas.0809594106",
        "A study of German centenarians replicated the association between FOXO3A variants and extreme longevity.",
        evidence=Evidence.GENETIC,
        review_note="The German study examined extreme longevity.",
    ),
    LongevityStudy(
        ("FOXO3",),
        "Viviani Anselmi et al., Rejuvenation Research (2009)",
        19415983,
        "10.1089/rej.2008.0827",
        "In southern Italy, the FOXO3A variant rs2802288 was associated with extreme longevity in men.",
        evidence=Evidence.GENETIC,
    ),
    LongevityStudy(
        ("FOXO3",),
        "Li et al., Human Molecular Genetics (2009)",
        19793722,
        "10.1093/hmg/ddp459",
        "Three FOXO3A variants were associated with longevity in both men and women in a Han Chinese population.",
        evidence=Evidence.GENETIC,
    ),
    LongevityStudy(
        ("FOXO3",),
        "Willcox et al., Aging Cell (2016)",
        27071935,
        "10.1111/acel.12452",
        "Lower mortality from coronary heart disease accounted for much of the survival "
        "advantage associated with the FOXO3 rs2802292 G allele.",
        evidence=Evidence.GENETIC,
        review_note="Coronary deaths accounted for much of the observed survival difference.",
    ),
    LongevityStudy(
        ("FOXO3",),
        "Flachsbart et al., Nature Communications (2017)",
        29234056,
        "10.1038/s41467-017-02183-y",
        "Two intronic variants associated with human longevity altered FOXO3 enhancer activity.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("FOXO3",),
        "Grossi et al., Nucleic Acids Research (2018)",
        29733381,
        "10.1093/nar/gky331",
        "In human cells, the longevity-associated G allele of rs2802292 enabled "
        "HSF1 to increase FOXO3 expression under stress.",
        evidence=Evidence.CONTEXT,
    ),
    # TERT
    LongevityStudy(
        ("TERT",),
        "Tomás-Loba et al., Cell (2008)",
        19013273,
        "10.1016/j.cell.2008.09.034",
        "In mice engineered for increased cancer resistance, Tert overexpression "
        "delayed tissue aging and extended median lifespan.",
        evidence=Evidence.MODEL,
        review_note="The mice were engineered for increased cancer resistance.",
    ),
    LongevityStudy(
        ("TERT",),
        "Atzmon et al., PNAS (2010)",
        19915151,
        "10.1073/pnas.0906191106",
        "A common TERT haplotype was associated with longer telomeres and "
        "exceptional longevity in an Ashkenazi Jewish cohort.",
        evidence=Evidence.GENETIC,
        review_note="The association involved a haplotype in an Ashkenazi Jewish cohort.",
    ),
    LongevityStudy(
        ("TERT",),
        "Jaskelioff et al., Nature (2011)",
        21113150,
        "10.1038/nature09603",
        "Reactivating telomerase reversed tissue degeneration in several organs of aged, telomerase-deficient mice.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("TERT",),
        "Soerensen et al., Aging Cell (2012)",
        22136229,
        "10.1111/j.1474-9726.2011.00775.x",
        "A Danish study found no association between the TERT variants tested and "
        "either leukocyte telomere length or longevity.",
        evidence=Evidence.GENETIC_NULL,
        review_note="The variants tested in Denmark showed no association.",
    ),
    LongevityStudy(
        ("TERT",),
        "Bernardes de Jesus et al., EMBO Molecular Medicine (2012)",
        22585399,
        "10.1002/emmm.201200245",
        "Increasing telomerase expression in normally aging mice at one or two years of age "
        "increased median lifespan by 24% and 13%, respectively.",
        evidence=Evidence.MODEL,
    ),
    # SIRT6
    LongevityStudy(
        ("SIRT6",),
        "Mostoslavsky et al., Cell (2006)",
        16439206,
        "10.1016/j.cell.2005.11.044",
        "Mice lacking Sirt6 developed severe metabolic abnormalities and died at about four weeks of age.",
        evidence=Evidence.MODEL,
        review_note="Early death in deficient mice limits conclusions about normal aging.",
    ),
    LongevityStudy(
        ("SIRT6",),
        "Kanfi et al., Nature (2012)",
        22367546,
        "10.1038/nature10815",
        "Sirt6 overexpression extended lifespan in male mice. The effect in females was not significant.",
        evidence=Evidence.MODEL_VARIABLE,
        review_note="The lifespan difference in females was not significant.",
    ),
    LongevityStudy(
        ("SIRT6",),
        "Tian et al., Cell (2019)",
        31002797,
        "10.1016/j.cell.2019.03.043",
        "Across 18 rodent species, longer lifespan correlated with more efficient repair of DNA double-strand breaks. "
        "SIRT6 activity contributed to the difference.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("SIRT6",),
        "Roichman et al., Nature Communications (2021)",
        34050173,
        "10.1038/s41467-021-23545-7",
        "Sirt6 overexpression preserved metabolic function and increased median lifespan by 27% in male mice and 15% "
        "in females.",
        evidence=Evidence.MODEL,
        review_note="This mouse study reported a gain in both sexes.",
    ),
    LongevityStudy(
        ("SIRT6",),
        "Taylor et al., PNAS (2022)",
        35091469,
        "10.1073/pnas.2111176119",
        "Higher Sirt6 expression extended lifespan in both male and female fruit flies. "
        "Reducing expression shortened lifespan.",
        evidence=Evidence.ORTHOLOG,
    ),
    LongevityStudy(
        ("SIRT6",),
        "Simon et al., The EMBO Journal (2022)",
        36215696,
        "10.15252/embj.2021110393",
        "A rare SIRT6 variant found in centenarians improved DNA repair and genome stability in cell experiments.",
        evidence=Evidence.CONTEXT,
    ),
    # KL
    LongevityStudy(
        ("KL",),
        "Kuro-o et al., Nature (1997)",
        9363890,
        "10.1038/36285",
        "Disrupted Klotho expression shortened mouse lifespan and caused early "
        "bone loss, vascular damage and skin atrophy.",
        evidence=Evidence.MODEL,
    ),
    LongevityStudy(
        ("KL",),
        "Arking et al., PNAS (2002)",
        11792841,
        "10.1073/pnas.022484299",
        "Across three populations, older adults were less likely than younger controls to carry two copies of KL-VS.",
        evidence=Evidence.GENETIC,
        review_note="The human genotype comparison used age groups.",
    ),
    LongevityStudy(
        ("KL",),
        "Kurosu et al., Science (2005)",
        16123266,
        "10.1126/science.1112766",
        "Klotho overexpression reduced insulin and IGF-1 signaling and extended mouse lifespan by up to 31%.",
        evidence=Evidence.MODEL,
    ),
    LongevityStudy(
        ("KL",),
        "Semba et al., Journals of Gerontology, Series A (2011)",
        21474560,
        "10.1093/gerona/glr058",
        "Lower plasma Klotho was associated with higher mortality over six years in older Italian adults.",
        evidence=Evidence.MARKER,
        review_note="Plasma concentrations are observational measurements.",
    ),
    LongevityStudy(
        ("KL",),
        "Dubal et al., Cell Reports (2014)",
        24813892,
        "10.1016/j.celrep.2014.03.076",
        "People with one copy of KL-VS scored higher on cognitive tests. "
        "Raising Klotho levels improved cognition in mice.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("KL",),
        "Roig-Soriano et al., Molecular Therapy (2025)",
        39988871,
        "10.1016/j.ymthe.2025.02.030",
        "Raising levels of secreted Klotho increased median lifespan in male mice and improved physical performance.",
        evidence=Evidence.MODEL,
        review_note="The mouse survival result concerned secreted Klotho in males.",
    ),
    # IGF1R
    LongevityStudy(
        ("IGF1R",),
        "Holzenberger et al., Nature (2003)",
        12483226,
        "10.1038/nature01298",
        "Female mice with one functional copy of Igf1r lived 33% longer on average than controls.",
        evidence=Evidence.MODEL,
        review_note="The reported gain in females was 33%.",
    ),
    LongevityStudy(
        ("IGF1R",),
        "Suh et al., PNAS (2008)",
        18316725,
        "10.1073/pnas.0705467105",
        "Rare IGF1R variants that reduced receptor function were more common in centenarians than in controls.",
        evidence=Evidence.GENETIC,
    ),
    LongevityStudy(
        ("IGF1R",),
        "Kappeler et al., PLOS Biology (2008)",
        18959478,
        "10.1371/journal.pbio.0060254",
        "Partially reducing Igf1r function in the developing mouse brain slowed growth and extended mean lifespan.",
        evidence=Evidence.MODEL,
    ),
    LongevityStudy(
        ("IGF1R",),
        "Bokov et al., PLOS ONE (2011)",
        22132081,
        "10.1371/journal.pone.0026891",
        "In C57BL/6 mice, losing one Igf1r copy raised mean lifespan by less than 5% in females. "
        "Males showed no significant benefit.",
        evidence=Evidence.MODEL_VARIABLE,
        review_note="The gain in C57BL/6 females was under 5% and males had no significant benefit.",
    ),
    LongevityStudy(
        ("IGF1R",),
        "Xu et al., Aging Cell (2014)",
        23898955,
        "10.1111/acel.12145",
        "The effect of losing one Igf1r copy on mouse lifespan varied with "
        "genetic background and baseline IGF signaling.",
        evidence=Evidence.MODEL_VARIABLE,
        review_note="Effects varied by genetic background.",
    ),
    LongevityStudy(
        ("IGF1R",),
        "Mao et al., Nature Communications (2018)",
        29921922,
        "10.1038/s41467-018-04805-5",
        "Blocking IGF1R with an antibody in later life increased median lifespan by 9% in female mice.",
        evidence=Evidence.INDIRECT,
    ),
    # APOE
    LongevityStudy(
        ("APOE",),
        "Schächter et al., Nature Genetics (1994)",
        8136829,
        "10.1038/ng0194-29",
        "Centenarians carried the APOE ε2 allele more often and the ε4 allele less often than younger controls.",
        evidence=Evidence.GENETIC,
    ),
    LongevityStudy(
        ("APOE",),
        "Jacobsen et al., Aging Cell (2010)",
        20849521,
        "10.1111/j.1474-9726.2010.00626.x",
        "In a Danish cohort, the excess mortality associated with APOE ε4 increased between ages 92 and 103.",
        evidence=Evidence.GENETIC,
    ),
    LongevityStudy(
        ("APOE",),
        "Joshi et al., Nature Communications (2016)",
        27029810,
        "10.1038/ncomms11174",
        "In a UK Biobank analysis of parental lifespan, the association between APOE ε4 and "
        "shorter life was stronger for mothers than fathers.",
        evidence=Evidence.GENETIC,
        review_note="Parental lifespan is a proxy outcome.",
    ),
    LongevityStudy(
        ("APOE",),
        "Sebastiani et al., Journals of Gerontology, Series A (2019)",
        30060062,
        "10.1093/gerona/gly174",
        "People with APOE ε2/ε2 or ε2/ε3 had higher odds of extreme longevity than those with ε3/ε3. Carriers of ε4 "
        "had lower odds.",
        evidence=Evidence.GENETIC,
        review_note="The ε2/ε2 and ε2/ε3 associations differed in direction from those for ε4 carriers.",
    ),
    LongevityStudy(
        ("APOE",),
        "Wolters et al., PLOS ONE (2019)",
        31356640,
        "10.1371/journal.pone.0219668",
        "Across six cohorts, mortality was lower in APOE ε2 carriers and higher in "
        "ε4 carriers than in people with two ε3 copies.",
        evidence=Evidence.GENETIC,
    ),
    # KL APOE
    LongevityStudy(
        ("KL", "APOE"),
        "Belloy et al., JAMA Neurology (2020)",
        32282020,
        "10.1001/jamaneurol.2020.0414",
        "Among APOE ε4 carriers, having one copy of the Klotho variant KL-VS was associated with "
        "lower risk of Alzheimer's disease.",
        evidence=Evidence.CONTEXT,
    ),
    # CDKN2A
    LongevityStudy(
        ("CDKN2A",),
        "Matheu et al., Aging Cell (2009)",
        19239418,
        "10.1111/j.1474-9726.2009.00458.x",
        "Extra copies of the Ink4/Arf locus increased median mouse lifespan. "
        "The experiment changed several genes together.",
        evidence=Evidence.INDIRECT,
        review_note="The locus includes multiple genes.",
    ),
    LongevityStudy(
        ("CDKN2A",),
        "Baker et al., Nature (2011)",
        22048312,
        "10.1038/nature10600",
        "Clearing p16INK4a-positive senescent cells delayed tissue dysfunction in mice with premature aging.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("CDKN2A",),
        "Boquoi et al., Aging Cell (2015)",
        25481981,
        "10.1111/acel.12279",
        "Inducing p16 expression in young mice caused hair loss and other signs of premature aging. "
        "Many changes reversed when induction stopped.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("CDKN2A",),
        "Baker et al., Nature (2016)",
        26840489,
        "10.1038/nature16932",
        "Clearing p16INK4a-positive cells extended median lifespan in normally aging mice of both sexes.",
        evidence=Evidence.INDIRECT,
        review_note="The study selected cells using p16 as a marker.",
    ),
    LongevityStudy(
        ("CDKN2A",),
        "Grosse et al., Cell Metabolism (2020)",
        32485135,
        "10.1016/j.cmet.2020.05.002",
        "Removing cells with high p16 expression in this mouse model damaged vascular barriers and caused fibrosis.",
        evidence=Evidence.CONTEXT,
        review_note="A separate clearance model showed vascular injury and fibrosis.",
    ),
    LongevityStudy(
        ("CDKN2A",),
        "Valdivieso et al., Aging Cell (2026)",
        42649478,
        "10.1111/acel.70693",
        "In mice exposed to radiation, delayed clearance of p16-positive cells improved median survival. "
        "Early clearance had no detectable benefit.",
        evidence=Evidence.INDIRECT,
        review_note="Only delayed clearance showed a detectable survival benefit after radiation.",
    ),
    # POU5F1 SOX2 KLF4 MYC
    LongevityStudy(
        ("POU5F1", "SOX2", "KLF4", "MYC"),
        "Ocampo et al., Cell (2016)",
        27984723,
        "10.1016/j.cell.2016.11.052",
        "Cyclic induction of the Yamanaka factors Oct4, Sox2, Klf4 and c-Myc (OSKM) "
        "extended lifespan in mice with progeria.",
        evidence=Evidence.COMBINATION,
        review_note="OSKM was studied as a combination in progeroid mice.",
    ),
    LongevityStudy(
        ("POU5F1", "SOX2", "KLF4", "MYC"),
        "Browder et al., Nature Aging (2022)",
        37118377,
        "10.1038/s43587-022-00183-2",
        "Partial reprogramming with OSKM shifted DNA methylation in the skin and "
        "kidneys of naturally aged mice toward younger patterns.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("POU5F1", "SOX2", "KLF4", "MYC"),
        "Gill et al., eLife (2022)",
        35390271,
        "10.7554/eLife.71624",
        "After transient OSKM expression, human skin fibroblasts recovered their cell identity, "
        "produced more collagen and showed younger molecular age estimates.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("POU5F1", "SOX2", "KLF4", "MYC"),
        "Alle et al., Aging Cell (2022)",
        36251933,
        "10.1111/acel.13714",
        "Brief early OSKM expression preserved physical function and improved late survival in "
        "a progeria mouse model. Median lifespan was unchanged.",
        evidence=Evidence.COMBINATION,
        review_note="Late survival improved with OSKM while median lifespan was unchanged.",
    ),
    # POU5F1 SOX2 KLF4
    LongevityStudy(
        ("POU5F1", "SOX2", "KLF4"),
        "Lu et al., Nature (2020)",
        33268865,
        "10.1038/s41586-020-2975-4",
        "Expressing Oct4, Sox2 and Klf4 (OSK) restored youthful DNA methylation patterns in retinal cells and improved "
        "vision in aged mice.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("POU5F1", "SOX2", "KLF4"),
        "Cano Macip et al., Cellular Reprogramming (2024)",
        38381405,
        "10.1089/cell.2023.0072",
        "In 124-week-old male mice, OSK expression reduced frailty and more than "
        "doubled median remaining lifespan relative to controls.",
        evidence=Evidence.COMBINATION,
        review_note="The OSK study measured remaining life in old male mice.",
    ),
    LongevityStudy(
        ("POU5F1", "SOX2", "KLF4"),
        "Sahu et al., Science Translational Medicine (2024)",
        39259812,
        "10.1126/scitranslmed.adg1777",
        "Targeting OSK expression to cells expressing Cdkn2a extended lifespan in progeroid and "
        "naturally aged mice and improved wound healing in aged mice.",
        evidence=Evidence.COMBINATION,
    ),
    # SRSF1
    LongevityStudy(
        ("SRSF1",),
        "Blanco & Bernabeu, Aging Cell (2011)",
        21668763,
        "10.1111/j.1474-9726.2011.00727.x",
        "During senescence in human endothelial cells, SRSF1 favored production of the "
        "short form of endoglin through alternative splicing.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("SRSF1",),
        "Lopez-Mejia et al., Human Molecular Genetics (2011)",
        21875900,
        "10.1093/hmg/ddr385",
        "In fibroblasts from a mouse model of progeria, reducing SRSF1 decreased "
        "production of progerin, an abnormal form of lamin A.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("SRSF1",),
        "Fregoso et al., Molecular Cell (2013)",
        23478443,
        "10.1016/j.molcel.2013.02.001",
        "Elevated SRSF1 stabilized p53 and triggered senescence in primary human "
        "fibroblasts in a model of oncogene-induced stress.",
        evidence=Evidence.CONTEXT,
        review_note="Human fibroblasts showed senescence under oncogenic stress.",
    ),
    LongevityStudy(
        ("SRSF1",),
        "Wang et al., Journal of Cachexia, Sarcopenia and Muscle (2024)",
        39381961,
        "10.1002/jcsm.13607",
        "Loss of Srsf1 in mouse muscle progenitor cells caused premature senescence and impaired muscle regeneration.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("SRSF1",),
        "Plesa et al., Nature Aging (2026)",
        42875585,
        "10.1038/s43587-026-01234-8",
        "SRSF1 restored youthful gene expression in human fibroblasts while preserving cell identity. In aged mice, "
        "induction was associated with 14% longer median survival (9 to 10 mice per group).",
        evidence=Evidence.MODEL,
        review_note="The mouse survival groups contained only nine to ten animals each.",
    ),
    # CISD2
    LongevityStudy(
        ("CISD2",),
        "Chen et al., Genes & Development (2009)",
        19451219,
        "10.1101/gad.1779509",
        "Cisd2 deficiency in mice caused mitochondrial damage before nerve and "
        "muscle degeneration and shortened survival.",
        evidence=Evidence.MODEL,
        review_note="The deficiency model showed degeneration and shortened survival.",
    ),
    LongevityStudy(
        ("CISD2",),
        "Wu et al., Human Molecular Genetics (2012)",
        22661501,
        "10.1093/hmg/dds210",
        "Sustained Cisd2 expression preserved mitochondria and increased median and maximum lifespan in mice.",
        evidence=Evidence.MODEL,
        review_note="Sustained expression increased median and maximum mouse lifespan.",
    ),
    LongevityStudy(
        ("CISD2",),
        "Yeh et al., PLOS Biology (2019)",
        31593566,
        "10.1371/journal.pbio.3000508",
        "Maintaining Cisd2 expression delayed cardiac aging and preserved heart function in mice.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("CISD2",),
        "Yeh et al., International Journal of Molecular Sciences (2021)",
        34768917,
        "10.3390/ijms222111487",
        "Increasing Cisd2 expression late in life reduced cardiac fibrosis and improved "
        "electrical and mechanical function in aging mouse hearts.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("CISD2",),
        "Yeh et al., Journal of Biomedical Science (2022)",
        35871686,
        "10.1186/s12929-022-00838-7",
        "Hesperetin increased Cisd2 expression and median mouse lifespan. Several metabolic effects depended on Cisd2.",
        evidence=Evidence.INDIRECT,
        review_note="The compound study linked some metabolic effects to CISD2. Survival attribution is uncertain.",
    ),
    LongevityStudy(
        ("CISD2",),
        "Shen et al., Journal of Biomedical Science (2024)",
        38263133,
        "10.1186/s12929-024-01005-w",
        "Hesperetin improved resistance to stress in cultured human skin cells "
        "through CISD2 and reduced signs of skin aging in mice.",
        evidence=Evidence.CONTEXT,
    ),
    # TFEB
    LongevityStudy(
        ("TFEB",),
        "Lapierre et al., Nature Communications (2013)",
        23925298,
        "10.1038/ncomms3267",
        "Overexpressing the TFEB ortholog HLH-30 extended lifespan in C. elegans. "
        "Several longevity pathways required HLH-30.",
        evidence=Evidence.ORTHOLOG,
        review_note="The survival result concerns the worm ortholog HLH-30.",
    ),
    LongevityStudy(
        ("TFEB",),
        "Lin et al., Nature Communications (2018)",
        30353013,
        "10.1038/s41467-018-06624-0",
        "In C. elegans, the TFEB ortholog HLH-30 worked with DAF-16 to promote "
        "longevity and resistance to oxidative stress.",
        evidence=Evidence.ORTHOLOG,
    ),
    LongevityStudy(
        ("TFEB",),
        "Wang et al., Neurobiology of Aging (2021)",
        34229273,
        "10.1016/j.neurobiolaging.2021.06.003",
        "Increasing neuronal TFEB reduced markers of cellular senescence and improved memory in aged mice.",
        evidence=Evidence.CONTEXT,
    ),
    LongevityStudy(
        ("TFEB",),
        "Wong et al., Aging Cell (2023)",
        36419219,
        "10.1111/acel.13741",
        "Restoring HLH-30 in neurons improved heat resistance in mutant worms but did not restore normal lifespan.",
        evidence=Evidence.ORTHOLOG,
        review_note="Neuronal rescue improved heat resistance without restoring normal lifespan.",
    ),
    LongevityStudy(
        ("TFEB",),
        "Matthews et al., Cell Reports (2023)",
        37952157,
        "10.1016/j.celrep.2023.113436",
        "Increasing TFEB activity in skeletal muscle preserved cognitive function "
        "and reduced brain inflammation in aging mice.",
        evidence=Evidence.CONTEXT,
    ),
    # FGF21
    LongevityStudy(
        ("FGF21",),
        "Zhang et al., eLife (2012)",
        23066506,
        "10.7554/eLife.00065",
        "Fgf21 overexpression extended mouse lifespan. Liver gene expression suggested reduced growth hormone and "
        "IGF-1 signaling.",
        evidence=Evidence.MODEL,
    ),
    LongevityStudy(
        ("FGF21",),
        "Conte et al., Journals of Gerontology, Series A (2019)",
        29955888,
        "10.1093/gerona/gly153",
        "Circulating FGF21 was highest in centenarians. "
        "Within the oldest group, higher concentrations were associated with shorter survival.",
        evidence=Evidence.MARKER,
        review_note="Within the oldest group, higher concentrations tracked shorter survival.",
    ),
    LongevityStudy(
        ("FGF21",),
        "Hill et al., Nature Communications (2022)",
        35393401,
        "10.1038/s41467-022-29499-8",
        "Dietary protein restriction extended lifespan in male mice with intact "
        "Fgf21 but shortened it in males lacking Fgf21.",
        evidence=Evidence.MODEL_VARIABLE,
        review_note="The effect of dietary protein restriction differed according to Fgf21 status.",
    ),
    LongevityStudy(
        ("FGF21",),
        "Handzlik et al., Aging (2024)",
        39302236,
        "10.18632/aging.206114",
        "Higher serum FGF21 was associated with greater all-cause mortality "
        "in a Polish cohort aged 60 years and older.",
        evidence=Evidence.MARKER,
        review_note="Higher serum levels tracked higher human mortality.",
    ),
    LongevityStudy(
        ("FGF21",),
        "Gliniak et al., Cell Metabolism (2025)",
        40527315,
        "10.1016/j.cmet.2025.05.011",
        "Increasing FGF21 production in fat cells during adulthood improved metabolic health "
        "and extended lifespan in mice eating a high-fat diet.",
        evidence=Evidence.MODEL,
        review_note="The mouse survival result was observed on a high-fat diet.",
    ),
    # Turritopsis dohrnii
    LongevityStudy(
        (),
        "Matsumoto et al., G3 (2019)",
        31619459,
        "10.1534/g3.119.400487",
        "Compared with medusae and polyps, cysts showed enrichment of transcripts "
        "related to DNA repair and telomere maintenance.",
        evidence=Evidence.COMPARISON,
    ),
    LongevityStudy(
        (),
        "Matsumoto & Miglietta, Genome Biology and Evolution (2021)",
        34132809,
        "10.1093/gbe/evab136",
        "Polyps that formed through reversal differed from colony polyps in gene "
        "expression, including genes involved in chromatin remodeling.",
        evidence=Evidence.COMPARISON,
    ),
    LongevityStudy(
        (),
        "Pascual-Torner et al., PNAS (2022)",
        36037356,
        "10.1073/pnas.2118763119",
        "Comparing T. dohrnii (BioProject PRJNA734867) with T. rubra revealed gene expansions and variants "
        "involving DNA repair, telomere maintenance (POT1) and redox control. Pluripotency genes changed "
        "expression during life cycle reversal.",
        evidence=Evidence.COMPARISON,
    ),
    LongevityStudy(
        (),
        "Hasegawa et al., DNA Research (2023)",
        36519838,
        "10.1093/dnares/dsac047",
        "The team combined long and short reads from medusa DNA to assemble TUR_r2.0.1 (GCA_027922465.2). "
        "RNA-seq tracked nine stages of regeneration in polyp tissue.",
        evidence=Evidence.COMPARISON,
    ),
    LongevityStudy(
        (),
        "Grigorenko et al., Cell (December 2026)",
        43166466,
        "10.1016/j.cell.2026.10.048",
        "Grigorenko, Rogaev and colleagues profiled gene expression in 62,566 nuclei and examined chromatin "
        "changes. FoxO activity rose during reversal. Inhibiting RAS/PI3K-AKT signaling or treating jellyfish "
        "with the histone deacetylase (HDAC) inhibitor SAHA triggered reverse development.",
        evidence=Evidence.COMPARISON,
        commentary=StudyCommentary(
            "Rechsteiner et al., Cell (December 2026)", 43166464, "10.1016/j.cell.2026.11.015"
        ),
    ),
    LongevityStudy(
        (),
        "Ai et al., Marine Biotechnology (2026)",
        42635858,
        "10.1007/s10126-026-10697-0",
        "Across 82 RNA-seq samples, long noncoding RNA expression correlated with changes in DNA "
        "repair, cell division and cell death during reversal.",
        evidence=Evidence.COMPARISON,
    ),
)
