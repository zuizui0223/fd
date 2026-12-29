# Global bidirectional joint phenotype exchange — independent floral architecture source

This supplements PR #180's NHM tube/hue analysis because initial verified
source replay found 0 strict NHM tube/hue/symmetry complete carriers. It
does not replace the primary endpoint, select by effect size, or loosen
any support thresholds. Registered while the corrected primary run was
still computing, without inspecting its ecological effects.

## Source and comparability

Keasar & Bodner (2025), *American Journal of Botany*, DOI
10.1002/ajb2.70125, published Appendix S1 plant morphology CSV
`AJB2-112-e70125-s001.csv` from Europe PMC PMC12640470. Exact member
SHA256 `e42b1d0a8a0b6f332e6843c4a16bd5af9c3afa6f0270cd9b9a867df7ad7c3bd3`
was confirmed in AG's original source replay; that receipt reported
1,872 complete tube/shape/symmetry species. Reproduce its explicit
species/genus/family fields, nonnegative tube lengths (log1p of species
mean before source-wide ranks), unique categorical shape/symmetry, and
radial/bilateral source labels; no imputation or rank fitting by outcome.
No reward values or previously fitted AG results are used. The only
cached raw input is the verified CC-BY public GloBI original CSV, not
private data or credentials, and it is not uploaded as an artifact.

Three-axis plant phenotype (tube, floral shape class, symmetry) is now
matched to the same three-axis bee phenotype (ITD, hair length, hair
density) and exact direct GloBI graph filters from the parent. Run
identical focal-identity exchange, cross-cell exclusive rosters, shared
geographic pair restriction, weighting, support gates, genus and
genus-incidence conditional permutations, delete-group/space diagnostics.
Exact same 500/1,000 km pooled or same-source panels. Repeat on common
exact tree coverage and report adjustment and support failures. Separate
same-carrier comparison on the intersection of the NHM and author plant
sources: NHM tube/hue versus author tube/shape/symmetry, using identical
plant/bee species and edges, identical support and each source's fixed
source-wide ranks. The matched panel asserts that the graph support is
identical, regardless of effect difference. Cross-panel comparisons
remain encoding-dependent; this does not prove an intrinsic difference
in constraint between sides.

No new manuscript claim, source independence, actual local availability,
functional pollen transfer or broad all-pollinator generalization.
Author source may be unavailable or fail pinned replay; report incomplete
rather than replacing with unverified records or dropping missing axes.

Script: `scripts/external_global_bidirectional_flower_architecture.py`.
Workflow: `external-global-bidirectional-flower-architecture.yml`.
Output: progressive aggregate `global_flower_architecture.json`, no raw
plant, bee, coordinate or interaction rows.
