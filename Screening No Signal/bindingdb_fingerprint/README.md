# BindingDB fingerprint lookup

The standalone `bindingdb_fingerprint` screen was retired by request after review of the [archived comparison](../../reports/screening-signals-batches-01-08.md). The original report classified the evidence as inconclusive. The benchmark had lower median absolute error and higher mean absolute error than the reference baseline. No candidate verdict follows from those aggregate results.

The [retirement registry](../../src/rfproteina/disease/screen_retirement.py) excludes this screen from recommendations, all-installed runs and explicit selection. Both saved observations and historical lookup results remain readable. The [regression tests](../../tests/test_disease_screen_retirement.py) check these paths.

The exact-match reader, the ExtraTrees and Chemprop screens, and their shared reference data remain separate. This decision does not affect other methods that use fingerprints.
