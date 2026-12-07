# Changelog

## 0.3.4 — 7 December 2026

- Require both binary anchor classes and reject other non-missing values in paired and weak-anchor workflows; preserve missing values and support nullable Boolean inputs.
- Apply the same annotated SM column selection to fitting and downstream analysis for joint SM/ST objects. Reject conflicting annotations and ST-only matrices; preserve the independent feature axis of explicit MSI matrices.
- Include configuration scripts in the source distribution so its regression tests can run after extraction.
- Refresh release installation checks to use the requested version and commit.
- Keep model architecture, losses, distance defaults and Ward programme grouping unchanged.

## 0.3.3 — 5 December 2026

- Fix spatial-continuity neighbour queries, retaining the nearest other position and supporting small sections.
- Retain the original model and distance-profile Ward grouping; the experimental consensus module is not shipped.
- Document frozen programme assignments separately from new discovery and label the manuscript-v1 figure helper as historical.
- Preserve continuous distance and explicit tissue-side near/far behavior from 0.3.2.


## 0.3.2 — 26 November 2026

This patch adds continuous interface coordinates and corrects side-specific near/far comparisons. The original SIGMA training architecture and loss remain unchanged.

- Add `continuous_signed_distance` and `update_interface_coordinate`. Distances are measured to an interpolated contour, with long triangulation edges masked to avoid bridging unsampled gaps.
- Add `distance_mode="continuous"` to paired and weak-anchor workflows. The default remains `"legacy"` for reproducibility.
- Store tissue side separately from distance. Zero-distance observations use an explicit inside mask; without one they are excluded from side-specific comparisons with a warning.
- Preserve original coordinate columns when upgrading a saved field and synchronize existing `d_signed` and `d_abs` aliases. Downstream ranking and programmes must be recomputed explicitly.
- Mark near/far statistics as unavailable when tied distance thresholds put observations in both groups. Programme statistics include `n_overlap`.
- Apply the overlap guard to ion ranking and reject overlapping fixed-width near/far windows.
- Update installation, coordinate migration and output documentation; add regression and installation tests.

This patch does not introduce experimental raw-MSI/logistic model branches or change reference-dataset quantile presets.
