# Installation verification: 0.3.3

5 December 2026. A fresh Python 3.11 environment was installed without inherited packages. The installed distribution passed 95 regression tests; six tests requiring external manuscript archives were skipped. The existing Conda environment had a PyTorch crash, so it was not used as release validation.

After publication, sigma-omics==0.3.3 was installed again from PyPI. Both public artifact hashes matched the tested release files. A synthetic paired-RNA/MSI smoke run exercised training, continuous coordinates, original Ward grouping, eight disjoint within-side near/far comparisons and report generation from saved membership tables. Saved assignments were preserved. This checks installation and API operation, not biological accuracy or full original-dataset reproduction.
