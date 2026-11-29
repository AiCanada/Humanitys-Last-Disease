# Longevity and age-reversal research protocol

On the first page of `human`, click **Life Extensions/Longevity Search**. You can leave the disease name and API keys blank. The search looks up experimental structures for the six human proteins below by their UniProt accessions. It requests up to six matching polymer entities per protein, each at least 60 residues long. [RCSB PDB Search API](https://search.rcsb.org/)

On **Choose structures**, each match shows its PDB entry, entity number, gene symbol, and UniProt accession. Expand **Longevity studies for these targets** to read the research behind the matches. A matched protein appears once even when its complex also contains DNA or RNA. Select the structures you want and click **Download Structures** to continue to the usual inference confirmation, generation, and screening steps.

From the terminal, `human --longevity-search` lists the live matches. Adding `--structures-json` opens an explicitly labeled local list.

## Starter panel

| Human target | UniProt | Research area and example structure |
| --- | --- | --- |
| SIRT1 | Q96EB6 | NAD-dependent regulation. [Brain-specific mouse study](https://pubmed.ncbi.nlm.nih.gov/24011076/) · [PDB 4I5I](https://www.rcsb.org/structure/4I5I) |
| MTOR | P42345 | Nutrient sensing and growth signaling. [Mouse survival study](https://pubmed.ncbi.nlm.nih.gov/19587680/) · [PDB 5H64](https://www.rcsb.org/structure/5H64) |
| PRKAA2 (AMPKα2) | P54646 | Cellular energy sensing. [Preclinical study](https://onlinelibrary.wiley.com/doi/10.1111/acel.70721) · [PDB 5ISO](https://www.rcsb.org/structure/5ISO) |
| NAMPT | P43490 | NAD salvage. [Mouse neural stem-cell study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4194122/) · [PDB 2GVG](https://www.rcsb.org/structure/2GVG) |
| FOXO3 | O43524 | Human genetic association with longevity. [Human association study](https://pubmed.ncbi.nlm.nih.gov/18765803/) · [PDB 2UZK](https://www.rcsb.org/structure/2UZK) |
| TERT | O14746 | Telomere maintenance. [Tissue recovery in telomerase-deficient mice](https://pubmed.ncbi.nlm.nih.gov/21113150/) · [PDB 7BG9](https://www.rcsb.org/structure/7BG9) |

The studies explain why each protein is included. Live PDB results can include different domains and complexes of that protein. The database hit count measures record availability. Effects on human aging and lifespan require separate experimental evidence.
