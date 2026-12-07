# sigma-omics 0.3.4

This patch corrects input validation and metabolomics feature selection. It keeps
the original model architecture, losses, coordinate defaults and Ward programme
grouping from 0.3.3.

## Changes

- Both fitting entry points require observed anchor values to be 0 or 1, with
  both classes present. Missing values remain unlabelled. Nullable Boolean
  anchors are accepted without modifying the caller's input.
- Joint SM/ST objects use the same annotated SM columns during fitting and
  downstream analysis. ST-only matrices and conflicting feature annotations
  raise an error. Explicit MSI matrices retain their own feature axis.
- Configuration scripts are included in the source archive so the accompanying
  tests can run after extraction. Installation checks use the current version
  and commit rather than a previous release.

Regression tests cover dense and sparse inputs, matrix precedence, malformed
anchors, conflicting annotations and input preservation. A joint SM/ST fit is
also compared with the corresponding SM-only fit using the same RNA target and
random seed.

## Update

```bash
python -m pip install --upgrade --prefer-binary "sigma-omics==0.3.4"
python -m pip check
```

Restart an active Python or notebook session after upgrading. Existing fitted
fields and saved programme assignments are not recomputed by installing the
patch. Preserve their original provenance. If a previous fit used an unfiltered
joint SM/ST matrix, refit from the intended SM input before interpreting the
updated output.
