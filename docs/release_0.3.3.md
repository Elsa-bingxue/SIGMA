# SIGMA 0.3.3

This release retains the original trainable SIGMA model and deterministic Ward
grouping of normalized distance profiles. It is based on the verified PyPI 0.3.2
source distribution, not on the broader experimental 0.3.3.dev0 checkout.

The numerical change corrects the spatial-continuity neighbour query in
`rank_interface_metabolites`. The previous query excluded self internally and
then discarded another neighbour. The corrected query includes self explicitly
before excluding it. This can change continuity scores and rankings newly
computed with that helper. Saved rankings and programme members are unchanged.

Continuous contour distance and explicit-side, disjoint near/far statistics
remain available. Distance units follow the input coordinates. The default
distance mode remains `legacy`; select `continuous` for new distance analyses.

Experimental consensus grouping and its G-labelled groups are not included.
The source archive retains historical reference helpers for compatibility;
`reproduce-manuscript` warns that its numbering belongs to manuscript-v1.

Install with `python -m pip install --prefer-binary sigma-omics==0.3.3`.
Historical figures remain associated with their original fitting versions and
saved memberships; this release does not claim that all figures were refitted.
