# Longevity and age-reversal research protocol

On the first page of `human`, click **Life Extensions/Longevity Search**. You can leave the disease name and API keys blank. The search uses 19 human UniProt accessions and requests up to six experimental polymer entities per protein, each at least 60 residues long. [RCSB PDB Search API](https://search.rcsb.org/)

On **Choose structures**, expand **Longevity research recommendations**. Choose a research question, then expand a target to see the evidence, caveats and sensitivity to individual papers. Click a PMID to jump to its finding and source links. The recommendations leave every structure selection unchanged.

Each structure shows its PDB entry, entity number, gene symbol and UniProt accession. The index under **Longevity studies for these targets** links to the complete findings, PubMed records and DOI links. Each paper appears once in the bibliography, including papers shared by multiple targets. For six targets, **Turritopsis dohrnii comparison** links to the corresponding jellyfish study.

The live search shows progress by protein. When an individual lookup fails, the picker keeps verified experimental matches and identifies partial results. A failed lookup and a successful search with no matches appear separately. If no entries can be verified, the panel offers a retry.

Select the structures you want and click **Download Structures** to continue to inference confirmation, generation and screening.

From the terminal, `human --longevity-search` lists the same studies and live matches. Adding `--structures-json` opens a local list without the live search's study annotations.

## How the recommendations work

The default question asks where people can compare human genetic findings with target-specific mammalian survival data. These are questions for a literature review. The method does not estimate intervention benefit, establish causality in humans or recommend a structure. All proteins follow the same rules. Groups list proteins alphabetically.

| Question | Evidence the method uses |
| --- | --- |
| `human` | Human genetic comparisons of longevity, survival or mortality. These include age-group comparisons and family lifespan proxies. Circulating biomarker levels, cell assays and disease risk provide context. |
| `mammal` | Mammalian survival results attributed to a specific gene, including shorter survival, null comparisons and effects that vary by subgroup or setting. A drug alone, an ortholog in an invertebrate, a group of factors or removal of cells identified by a marker cannot establish a single gene's role. |
| `both` | Requires both comparisons above. A result in one cannot fill a gap in the other. |

Each primary paper has an explicit evidence label in [the study catalog](../src/rfproteina/disease/longevity_studies.py). The [review rules](../src/rfproteina/disease/longevity_recommendations.py) use each PMID once per relevant target. Commentary and jellyfish comparisons do not enter the decision. The same OSKM result can inform the four factors together, but cannot justify assigning the effect to any one of them.

The method reports each comparison separately. For the requested question it applies the following rules in order.

1. **Missing evidence** means the collection lacks a required comparison.
2. **Only null results** means a required comparison found no difference and the collection has no other result for that comparison.
3. **Mixed or context-dependent findings** means the comparison includes both a difference and a null result, or a report of variation across subgroups or settings. Differences in study design can explain apparent disagreement.
4. **Matches the question** means each required comparison reports a difference in either direction without the qualifications above. Read the study notes before drawing conclusions.

For each target the program drops one distinct paper at a time and repeats the decision. It identifies any omission that changes the overall category. For example, [one TERT cohort](https://pubmed.ncbi.nlm.nih.gov/19915151/) reported a longevity association and [a Danish analysis](https://pubmed.ncbi.nlm.nih.gov/22136229/) found none for the variants it tested. Removing either paper changes the human comparison. The two populations and variants warrant closer inspection.

The catalog is curated and incomplete. A gap applies to this collection only. Different papers can share cohorts or methods. The omission check cannot establish independent replication, quantify effect size or correct for bias. Publication volume, PDB availability, database coverage and optional model ratings carry no weight in the recommendation.

## Offline review

Use `human longevity-studies` to review all 19 targets without PDB access, API keys or a run directory. Pass symbols or UniProt accessions to narrow the selection. Omit `--recommendations` to include the full bibliography.

```sh
human longevity-studies --recommendations
human longevity-studies --question human --recommendations TERT APOE
human longevity-studies --question mammal --recommendations SIRT6 P08069
human longevity-studies --question both --recommendations-json
```

The JSON output identifies the method (`longevity-review-v1`), question, protein, overall result, individual comparisons, missing evidence, PMID groups, study notes and any changed result when a paper is omitted. When a live search also writes `target_research.json`, its `longevity_recommendations` field holds the default comparison for matched targets.

For a literature review alone, use `human longevity-studies`. The separate `--research` option on a live search asks a model to rate structures. It can download structures when no explicit selection is provided.

## Longevity studies for these targets

This guide lists 100 primary studies and one accompanying commentary. It covers all 19 proteins, including those without a current PDB match. The UniProt accessions identify human proteins. Some papers study related proteins or pathways in other species. For example, PRKAA2 identifies the human AMPK α2 subunit, while the fission yeast studies examine AMPK signaling more broadly.

| Human target | UniProt | Research and studies |
| --- | --- | --- |
| SIRT1 | Q96EB6 | Human genetic variation, mouse lifespan and calorie restriction.<br>[Flachsbart et al. (2006)](https://doi.org/10.1016/j.exger.2005.09.008) · [Herranz et al. (2010)](https://doi.org/10.1038/ncomms1001) · [Satoh et al. (2013)](https://doi.org/10.1016/j.cmet.2013.07.013) · [Mercken et al. (2014)](https://doi.org/10.1111/acel.12151) · [Mitchell et al. (2014)](https://doi.org/10.1016/j.celrep.2014.01.031)<br>[Jellyfish comparison](#turritopsis-dohrnii-immortal-jellyfish) · Histone deacetylase inhibition and chromatin remodeling during reversal. |
| MTOR | P42345 | Nutrient signaling, mouse survival and immune responses in older adults.<br>[Harrison et al. (2009)](https://doi.org/10.1038/nature08221) · [Wu et al. (2013)](https://doi.org/10.1016/j.celrep.2013.07.030) · [Miller et al. (2014)](https://doi.org/10.1111/acel.12194) · [Mannick et al. (2021)](https://doi.org/10.1016/S2666-7568(21)00062-3) · [Ortega-Molina et al. (2024)](https://doi.org/10.1038/s43587-024-00635-x)<br>[Jellyfish comparison](#turritopsis-dohrnii-immortal-jellyfish) · PI3K-AKT suppression during reversal and the connection to nutrient sensing upstream of mTOR. |
| PRKAA2 (AMPKα2) | P54646 | AMPK and longevity in worms, flies and fission yeast, plus liver aging in mice.<br>[Apfeld et al. (2004)](https://doi.org/10.1101/gad.1255404) · [Greer et al. (2007)](https://doi.org/10.1016/j.cub.2007.08.047) · [Mair et al. (2011)](https://doi.org/10.1038/nature09706) · [Stenesen et al. (2013)](https://doi.org/10.1016/j.cmet.2012.12.006) · [Ulgherait et al. (2014)](https://doi.org/10.1016/j.celrep.2014.08.006) · [Rallis et al. (2017)](https://doi.org/10.1038/srep44257) · [Weir et al. (2017)](https://doi.org/10.1016/j.cmet.2017.09.024) · [Dos Santos et al. (2026)](https://doi.org/10.1111/acel.70721) · [Qiao et al. (2026)](https://doi.org/10.1002/pmic.70162)<br>[Jellyfish comparison](#turritopsis-dohrnii-immortal-jellyfish) · Metabolic stress and changes in redox gene expression across cyst formation. |
| NAMPT | P43490 | NAD⁺ metabolism, cell senescence, aging muscle and survival in mice.<br>[van der Veer et al. (2007)](https://doi.org/10.1074/jbc.C700018200) · [Stein & Imai (2014)](https://doi.org/10.1002/embj.201386917) · [Frederick et al. (2016)](https://doi.org/10.1016/j.cmet.2016.07.005) · [Yoshida et al. (2019)](https://doi.org/10.1016/j.cmet.2019.05.015) · [Chubanava et al. (2025)](https://doi.org/10.1016/j.cmet.2025.04.002)<br>[Jellyfish comparison](#turritopsis-dohrnii-immortal-jellyfish) · Redox regulation and DNA repair during reprogramming. A role for NAD⁺ salvage in the jellyfish remains unproven. |
| FOXO3 (FOXO3A) | O43524 | Human longevity, cause-specific mortality and the response to cellular stress.<br>[Willcox et al. (2008)](https://doi.org/10.1073/pnas.0801030105) · [Flachsbart et al. (2009)](https://doi.org/10.1073/pnas.0809594106) · [Viviani Anselmi et al. (2009)](https://doi.org/10.1089/rej.2008.0827) · [Li et al. (2009)](https://doi.org/10.1093/hmg/ddp459) · [Willcox et al. (2016)](https://doi.org/10.1111/acel.12452) · [Flachsbart et al. (2017)](https://doi.org/10.1038/s41467-017-02183-y) · [Grossi et al. (2018)](https://doi.org/10.1093/nar/gky331)<br>[Jellyfish comparison](#turritopsis-dohrnii-immortal-jellyfish) · FoxO activation during reverse development when RAS/PI3K signaling was inhibited. |
| TERT | O14746 | Telomeres in human longevity studies and telomerase in mouse aging.<br>[Tomás-Loba et al. (2008)](https://doi.org/10.1016/j.cell.2008.09.034) · [Atzmon et al. (2010)](https://doi.org/10.1073/pnas.0906191106) · [Jaskelioff et al. (2011)](https://doi.org/10.1038/nature09603) · [Soerensen et al. (2012)](https://doi.org/10.1111/j.1474-9726.2011.00775.x) · [Bernardes de Jesus et al. (2012)](https://doi.org/10.1002/emmm.201200245)<br>[Jellyfish comparison](#turritopsis-dohrnii-immortal-jellyfish) · POT1 variants, chromosome end protection and telomere maintenance. |
| SIRT6 | Q8N6T7 | DNA repair, metabolic health and lifespan in mammals and flies.<br>[Mostoslavsky et al. (2006)](https://doi.org/10.1016/j.cell.2005.11.044) · [Kanfi et al. (2012)](https://doi.org/10.1038/nature10815) · [Tian et al. (2019)](https://doi.org/10.1016/j.cell.2019.03.043) · [Roichman et al. (2021)](https://doi.org/10.1038/s41467-021-23545-7) · [Taylor et al. (2022)](https://doi.org/10.1073/pnas.2111176119) · [Simon et al. (2022)](https://doi.org/10.15252/embj.2021110393) |
| KL (Klotho) | Q9UEF7 | Klotho, mouse lifespan, human mortality and cognition.<br>[Kuro-o et al. (1997)](https://doi.org/10.1038/36285) · [Arking et al. (2002)](https://doi.org/10.1073/pnas.022484299) · [Kurosu et al. (2005)](https://doi.org/10.1126/science.1112766) · [Semba et al. (2011)](https://doi.org/10.1093/gerona/glr058) · [Dubal et al. (2014)](https://doi.org/10.1016/j.celrep.2014.03.076) · [Roig-Soriano et al. (2025)](https://doi.org/10.1016/j.ymthe.2025.02.030) |
| IGF1R | P08069 | IGF-1 signaling, mouse survival and human centenarian variants.<br>[Holzenberger et al. (2003)](https://doi.org/10.1038/nature01298) · [Suh et al. (2008)](https://doi.org/10.1073/pnas.0705467105) · [Kappeler et al. (2008)](https://doi.org/10.1371/journal.pbio.0060254) · [Bokov et al. (2011)](https://doi.org/10.1371/journal.pone.0026891) · [Xu et al. (2014)](https://doi.org/10.1111/acel.12145) · [Mao et al. (2018)](https://doi.org/10.1038/s41467-018-04805-5) |
| APOE | P02649 | Survival across human populations.<br>[Schächter et al. (1994)](https://doi.org/10.1038/ng0194-29) · [Jacobsen et al. (2010)](https://doi.org/10.1111/j.1474-9726.2010.00626.x) · [Joshi et al. (2016)](https://doi.org/10.1038/ncomms11174) · [Sebastiani et al. (2019)](https://doi.org/10.1093/gerona/gly174) · [Wolters et al. (2019)](https://doi.org/10.1371/journal.pone.0219668) |
| KL, APOE | Q9UEF7, P02649 | Alzheimer’s risk in APOE ε4 carriers with KL-VS.<br>[Belloy et al. (2020)](https://doi.org/10.1001/jamaneurol.2020.0414) |
| CDKN2A (p16INK4a) | P42771 | p16 expression, clearance of senescent cells and tissue health in mice.<br>[Matheu et al. (2009)](https://doi.org/10.1111/j.1474-9726.2009.00458.x) · [Baker et al. (2011)](https://doi.org/10.1038/nature10600) · [Boquoi et al. (2015)](https://doi.org/10.1111/acel.12279) · [Baker et al. (2016)](https://doi.org/10.1038/nature16932) · [Grosse et al. (2020)](https://doi.org/10.1016/j.cmet.2020.05.002) · [Valdivieso et al. (2026)](https://doi.org/10.1111/acel.70693) |
| POU5F1 (Oct4), SOX2, KLF4 | Q01860, P48431, O43474 | OSK expression, vision, frailty and mouse survival.<br>[Lu et al. (2020)](https://doi.org/10.1038/s41586-020-2975-4) · [Cano Macip et al. (2024)](https://doi.org/10.1089/cell.2023.0072) · [Sahu et al. (2024)](https://doi.org/10.1126/scitranslmed.adg1777) |
| POU5F1, SOX2, KLF4, MYC (c-Myc) | Q01860, P48431, O43474, P01106 | The four OSKM factors (Oct4, Sox2, Klf4 and c-Myc) in mice and cultured human cells.<br>[Ocampo et al. (2016)](https://doi.org/10.1016/j.cell.2016.11.052) · [Browder et al. (2022)](https://doi.org/10.1038/s43587-022-00183-2) · [Gill et al. (2022)](https://doi.org/10.7554/eLife.71624) · [Alle et al. (2022)](https://doi.org/10.1111/acel.13714) |
| SRSF1 | Q07955 | RNA splicing, cellular senescence, muscle regeneration and survival in mice.<br>[Blanco & Bernabeu (2011)](https://doi.org/10.1111/j.1474-9726.2011.00727.x) · [Lopez-Mejia et al. (2011)](https://doi.org/10.1093/hmg/ddr385) · [Fregoso et al. (2013)](https://doi.org/10.1016/j.molcel.2013.02.001) · [Wang et al. (2024)](https://doi.org/10.1002/jcsm.13607) · [Plesa et al. (2026)](https://doi.org/10.1038/s43587-026-01234-8) |
| CISD2 | Q8N5K1 | Mitochondrial integrity, heart and skin aging, and mouse lifespan.<br>[Chen et al. (2009)](https://doi.org/10.1101/gad.1779509) · [Wu et al. (2012)](https://doi.org/10.1093/hmg/dds210) · [Yeh et al. (2019)](https://doi.org/10.1371/journal.pbio.3000508) · [Yeh et al. (2021)](https://doi.org/10.3390/ijms222111487) · [Yeh et al. (2022)](https://doi.org/10.1186/s12929-022-00838-7) · [Shen et al. (2024)](https://doi.org/10.1186/s12929-024-01005-w) |
| TFEB | P19484 | Autophagy and stress resistance in worms, and cognition in aged mice.<br>[Lapierre et al. (2013)](https://doi.org/10.1038/ncomms3267) · [Lin et al. (2018)](https://doi.org/10.1038/s41467-018-06624-0) · [Wang et al. (2021)](https://doi.org/10.1016/j.neurobiolaging.2021.06.003) · [Wong et al. (2023)](https://doi.org/10.1111/acel.13741) · [Matthews et al. (2023)](https://doi.org/10.1016/j.celrep.2023.113436) |
| FGF21 | Q9NSA1 | Mouse lifespan under different diets and circulating FGF21 in human aging.<br>[Zhang et al. (2012)](https://doi.org/10.7554/eLife.00065) · [Conte et al. (2019)](https://doi.org/10.1093/gerona/gly153) · [Hill et al. (2022)](https://doi.org/10.1038/s41467-022-29499-8) · [Handzlik et al. (2024)](https://doi.org/10.18632/aging.206114) · [Gliniak et al. (2025)](https://doi.org/10.1016/j.cmet.2025.05.011) |

### Turritopsis dohrnii (immortal jellyfish)

These comparisons connect pathways across species. The studies do not establish that the six human proteins drive life cycle reversal.

- [Matsumoto et al., G3 (2019)](https://doi.org/10.1534/g3.119.400487) found more transcripts associated with DNA repair and telomere maintenance in cysts than in polyps or medusae.
- [Matsumoto & Miglietta, Genome Biology and Evolution (2021)](https://doi.org/10.1093/gbe/evab136) found that polyps formed through reversal differed from colony polyps in the expression of genes involved in chromatin remodeling.
- [Pascual-Torner et al., PNAS (2022)](https://doi.org/10.1073/pnas.2118763119) compared *T. dohrnii* with *T. rubra* ([BioProject PRJNA734867](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA734867)). They identified gene expansions and variants associated with DNA repair, telomere maintenance (POT1) and redox control. Pluripotency genes changed expression during reversal.
- [Hasegawa et al., DNA Research (2023)](https://doi.org/10.1093/dnares/dsac047) combined long and short reads from medusa DNA to assemble TUR_r2.0.1 ([GCA_027922465.2](https://trace.ncbi.nlm.nih.gov/bioproject/916122)). RNA-seq followed nine stages of polyp tissue regeneration, including stolon formation.
- [Grigorenko et al., Cell (December 2026)](https://doi.org/10.1016/j.cell.2026.10.048) analyzed gene expression in [62,566 nuclei](https://m.dongascience.com/en/news/81365) and profiled chromatin. FoxO activity increased during reversal. Inhibiting RAS/PI3K-AKT signaling or using the histone deacetylase inhibitor SAHA triggered reverse development. [Rechsteiner et al., Cell (December 2026)](https://doi.org/10.1016/j.cell.2026.11.015) wrote the accompanying commentary.
- [Ai et al., Marine Biotechnology (2026)](https://doi.org/10.1007/s10126-026-10697-0) linked long noncoding RNA expression to changes in gene activity associated with DNA repair, cell division and cell death during reversal.

## Example structures

[SIRT1 · 4I5I](https://www.rcsb.org/structure/4I5I) · [MTOR · 5H64](https://www.rcsb.org/structure/5H64) · [PRKAA2 · 5ISO](https://www.rcsb.org/structure/5ISO) · [NAMPT · 2GVG](https://www.rcsb.org/structure/2GVG) · [FOXO3 · 2UZK](https://www.rcsb.org/structure/2UZK) · [TERT · 7BG9](https://www.rcsb.org/structure/7BG9)

Live PDB results can include different domains and complexes of a protein. A protein entity appears once even when its complex contains DNA or RNA. Hit counts measure record availability. Effects on human aging and lifespan require separate experimental evidence.
