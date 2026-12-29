# Global joint plant × bee phenotype pairing across taxonomic turnover

## Verified PR181 results

Run 52553058606, job 162600172906 succeeded; artifact 18158352567
was uploaded. The new aggregate JSON archive is reconstructed directly from
the successful job log rather than independently downloaded artifact bytes.
Four context panels and eight source-removal panels were emitted.
Ownership boundary verification on run 52553058500 succeeded.

Exact two-tree cohort replay: 389 plants, 205 bees, 8,128 provenance
rows (same 459/231/9,408 pre-tree source cohort). For pooled 500/1,000 km
there are 350/93 common geographic pairs, respectively. Endpoint-block
holdout completed all 10/11 spatial folds. A distance+lineage model reduced
held-out MSE over an intercept by 42.58% / 42.02% (bee/plant partner traits)
at 500 km and 19.36% / 36.42% at 1,000 km. The recorded partner-pool
composition model reduced MSE by 0.81% / -7.31%, and -14.69% / -11.12%;
full model reductions 40.60% / 40.44%, and 14.41% / 40.26%. This is
predictive correspondence between relative trait and partner-lineage
contrasts, not causal variance partitioning or evidence that communities
are ecologically irrelevant.

At 500 km observed relative gains 2.365% / 4.389%; whole-tuple
genus+incidence randomization expectation 2.381% / 4.583%;
axis-wise expectation 2.497% / 4.586%. No clear trait-tuple-specific
preservation; neither 1,000 km nor the source-disjoint subset establishes
extra conservation. Cross-label non-overlapping known DOI panels retained
57/11 source-cell comparison rows (55/9 unique geographic pairs, only
three source weight groups at each scale). Both fail prespecified support.
Almost all eight source-removal sensitivities fail the unchanged support
gate; only 1,000 km without Lanuza et al. 2025 passes. The 500 km
asymmetry reverses when iNaturalist is removed, on below-gate support.
Do not promote pooled directional asymmetry or source-independent evidence.

## New estimand, frozen before data replay

PR180/181 only compare partner phenotypes while focal species identities
are shared between geographic regions. Complement that with direct
plant × bee phenotype pairing transfer even when both taxa change.
Keep the identical pinned data, complete traits, taxonomic and both-tree
carriers. No modifications to parent panels or support thresholds.

- Within the pooled or literal-source-by-cell binary web at both existing
  equal-area scales, select two observed edges with distinct plants and
  distinct bees such that neither cross-edge is recorded in that web.
  Compare the selected matching with its crossed matching. Both matchings
  use the very same individuals at species level (one plant and one bee
  degree per involved taxon); hence changing the two edges leaves all local
  binary species degrees, species pools and marginal traits unchanged.
  Unrecorded combinations are NOT verified biological absences.
- Enumerate or uniformly sample at most 20,000 unordered observed-edge
  pairs per graph, then uniformly cap eligible switches at 1,500, all
  deterministic by source and cell. Equal graph weights; switches within
  a graph are not independent replicates. No trait-based selection.
- Conditional choice logit without intercept: feature difference for the
  two matchings is a vector outer product of plant feature differences
  and bee feature differences. Swapping the choice reverses the sign.
  Species main effects and degrees cancel; no absolute occurrence
  probability or biological non-interaction probability estimated.
- Nested representations: chance; lineage-only (genus-pair indicators
  and interactions of up to 12 fixed positive tree-distance embedding
  axes per side); individual plant-axis × bee-axis products;
  lineage + individual-axis products; lineage + individual-axis +
  within-side combination features. Plant combinations are shape ×
  symmetry and tube × categories including shape × symmetry; bee
  combinations are pairwise products of three numeric ranked traits.
  Additional joint basis tests prediction beyond the single-axis cross
  products; not a claim of physiological synergism. Embed tree distance
  without network outcomes; fixed publisher-rank scales, all model
  feature-block norm scaling fitted only on training switches. One
  fixed ridge penalty 0.01, no outcome-selected tuning.
- Hold out entire 2,000 km endpoint geographic blocks (one local graph
  has one block). Report all held-out switches and subsets with all four
  edge combinations unobserved in training graphs, all four species
  naturally absent, all four genera naturally absent, and same-genus
  switches on both sides (exact genus-pair counts do not change).
- Stronger turnover stress test: deterministic two-bin genus partition
  independently on each side, four crossed holdouts per geographic
  block. Test only switches whose two plants and two bees belong to the
  respective held-out bins; train only outside both held-out genus bins
  and the geographic block. All fitted training genera are disjoint on
  both sides, even if the full training graphs contain unused identities.
  Report coverage and unsupported folds. No reallocation of test genera.
- Source-cell sensitivity: leave source label out, remove all training
  graphs in a test source geographic block or sharing any known DOI
  with that source. Missing DOI and common institutional ancestry remain.
- Fixed minimum 100 training switches in >=3 graphs, 10 test switches
  per fitted fold; evaluate all models on same successful folds. Average
  switches per graph, graphs per fold, crossed genus folds within region,
  then equal geographic blocks (source labels for source holdout).
  Require at least eight completed evaluation units for descriptive
  replication; small endpoint subsets may fail this. Log loss against
  chance ln(2), choice accuracy, lineage-to-axis and axis-to-joint
  incremental log-loss reductions, fold support. No independent-switch
  p-values, no causal claims, no inference of visitation effectiveness,
  no extrapolation to flower visitors outside the verified bees.

Synthetic sign reversal, fixed-degree invariance, tree embedding,
ridge optimization and full geographic/source holdout tests were run
locally. Numerical public-data evidence remains pending. This is a stacked
draft PR; no manuscript changes or merges. Full per-fold aggregates go to
the Actions artifact; compact summaries are printed in logs.
