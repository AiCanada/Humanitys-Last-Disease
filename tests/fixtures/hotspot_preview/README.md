# Hotspot preview fixtures

`1YCR.cif.gz` contains the unmodified 1YCR mmCIF downloaded from the [RCSB archive](https://files.rcsb.org/download/1YCR.cif), accession version 1.5. PDB archive data are [CC0](https://www.wwpdb.org/about/usage-policies). Tests add and remove atom-table annotations in temporary copies.

`entry.json` and `pubmed.xml` are minimal projections of the public [1YCR entry](https://www.rcsb.org/structure/1YCR) and [PubMed primary citation](https://pubmed.ncbi.nlm.nih.gov/8875929/). The XML includes only short phrases needed to exercise passage matching. Tests use these files without network requests. Archive-site, conflicting-evidence, and timeout cases vary the fixtures in memory and do not assert new biological facts.
