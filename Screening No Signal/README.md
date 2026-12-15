# Screening No Signal

These seven screens were removed from new screening runs after the comparisons in the [eight-batch screening report](../reports/screening-signals-batches-01-08.md) showed no useful signal for their tested use. The report describes the original scope and limitations. The three inconclusive screens were not retired.

| Retired screen | Use that showed no useful signal |
| --- | --- |
| [AbLang2](ablang2/) | Antibody likelihood as a proxy for measured hydrophobicity or polyspecificity |
| [Therapeutic Nanobody Profiler](tnp_profile/) | Hydrophobicity flags for distinguishing poor-retention samples |
| [AGGRESCAN](aggrescan/) | Whole-chain score as a low-solubility screen |
| [Instability index](instability/) | Dipeptide score as a protein-lifetime screen |
| [MetFrag](metfrag/) | Fragment and candidate-exclusive peak scores as isomer identity evidence |
| [Boltz-2 affinity reader](boltz_affinity/) | Close affinity ranking from the supplied scores |
| [OpenMM potential difference](openmm/) | Single-structure complex-minus-partners energies as an affinity ranking |

The source and test snapshots in this archive document the retired screens. They are outside the active Python package and test collection. Existing screening records remain readable. New GRAVY sequence checks report their GRAVY-only basis and do not apply the historical instability cutoff.

This retirement does not remove shared components used by other methods. OASis, Aggrescan3D, reference datasets, Boltz-2 structural refolding, and other OpenMM applications remain separate. Installed packages, model weights and old run directories were left in place.
