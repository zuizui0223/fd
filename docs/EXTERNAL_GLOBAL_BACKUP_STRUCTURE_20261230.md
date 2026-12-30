# Structural versus trait-specific backup in global recorded plant–bee networks

## Verified PR185 result

Run 52722243298, job 163170644673, artifact 18228203522 completed.
Boundary run 52722243301 and regression run 52722243294 also succeeded.
Europe PMC continued returning HTTP 500; the same byte-pinned original
member was recovered from the official NCBI PMC OA S3 object
PMC12640470.1/AJB2-112-e70125-s001.csv. Its SHA-256 and all 1,872
complete plant trait carriers were verified; the exact 389 plants,
205 bees, and 8,128 provenance-deduplicated rows were replayed.
The companion receipt captures exact aggregate panels and source
retrieval log records, not the independently downloaded artifact ZIP.

All-network backup coverage (existence of a recorded other-genus
candidate sharing the focal edge's opposite partner; graph means
within region, equal region weights):

|Scale / graph|Graphs|Edge instances|Regions|Plant|Bee|Plant minus bee|Regions plant > bee|
|---|---:|---:|---:|---:|---:|---:|---:|
|500 pooled|39|5761|10|.87945|.51008|.36938|10/10|
|500 source-cell|60|5979|10|.85310|.51931|.33379|10/10|
|1000 pooled|22|5147|11|.88944|.56204|.32741|10/11|
|1000 source-cell|36|5538|11|.85173|.54200|.30973|11/11|

These are four correlated sensitivities, not four independent studies.
The coverage is not conditional on having equal pool richness or
partner degree across sides. Plant categorical and bee continuous trait
metrics have unequal geometries; raw RMS cutoff .10 favored plant
(.462–.603 vs .028–.041), not equivalent physical tolerance.

At PR185's primary exact-degree and .10 local patristic-rank strata,
plant-side matched trait rank enrichment is +.01990 to +.04139
(9–10 regions); bee-side +.01434 to +.04605 (only 4 regions).
Same-focal-edge bee-minus-plant enrichment is +.01426 to +.04990,
all only 4 regions, below eight-region gate; genus-conditioned bee
estimates have mixed signs. Do not interpret backup coverage and
conditional trait enrichment as the same estimand, or infer a universal
intrinsic functional asymmetry.

## New macroecological decomposition

Use the **same fixed source-pinned cohort and same four graph panels**.
Replay PR185 exact edge-instance counts, geographic counts, backup
fractions and RMS .10 coverage within 1e-10, for each side. No expanded
species roster or changed grouping. Edge presence is a recorded link,
not contemporaneous opportunity, absence, interaction strength, or pollen
transfer.

*Observed.* For each edge, find other-genus candidate species sharing
its recorded opposite partner. Compute coverage (any backup), closest
joint trait RMS distance's midrank among all other-genus species in
that focal species' local recorded graph, similarly patristic rank,
and the closest candidate jointly across trait and phylo ranks
(min over candidates of max of both ranks). Same three-axis metric,
ties and fixed carrier ranks as PR185. Rank quality = 1 minus the
closest rank if backup exists, 0 if no backup; equivalent to area under
the local rank-threshold coverage curve. This denominator is every
recorded edge. Thus preservation of measured trait combinations is
not conflated with the conditional mean among surviving backups.
Report rank thresholds .10/.25/.50, raw RMS .10 sensitivity, and
number of alternate species. No cross-side physical distance claim.

*Degree null.* Bipartite Curveball trades on plant rows, preserving
exact species membership, degree of **every species on both sides**,
and total graph links. Species identities, traits, genera and trees
are never shuffled. All recorded species and degree profiles remain
fixed, only partner assignments vary. Compare observed versus null
expected coverage and rank quality; define gap = plant minus bee;
gap = expected structural gap + residual gap. Both null outcomes
use the same graph and regional weights.

*Genus-degree null.* Partition trades by both plant and bee genus.
Keep fixed each species' degree to each opposite-side genus
on both sides (check every draw). This also fixes overall degrees
and exact other-genus backup coverage and backup counts, which are
asserted invariant. It allows only within-genus pairings to vary:
any residual trait-rank quality is beyond this measured genus-level
partner composition, not proof of phylogenetic independence or
a mechanism. Report phylogeny-rank quality jointly and separately;
a null trait residual can reflect unmeasured shared ecology or
within-genus phylogenetic structure.

*Monte Carlo.* Two independent deterministic chains per graph,
48 draws each, burn-in 20 attempted trades per active row and spacing
3 attempts per active row. Uniform random row pairs inside fixed
blocks, uniform redistribution of exclusive neighbors. Fixed
block weights proportional to active row counts. Omit provably
nested/nontradeable blocks, leave them unmodified; distinguish
immutable, sampled movement, and no realized movement. Report
fraction of edges in potentially mutable blocks, actual sampled edge
turnover, chain differences, null means/SD, all-graph and moving-only
residual. Finite-chain expectations are approximate; no mixing or
statistical significance claim from only two chains. No p-values
treating edges, grids, or repeated random graphs as independent.
Equal weight graphs within 2,000 km regions, equal regions; 8 regions
is a descriptive coverage gate. Preserve region-specific observed,
expected and residual directional coverage and trait-quality gaps.

### Interpretation of next result

* Does the degree null already reproduce most of the 31–37
  percentage-point directional gap? If so, observed functional
  backup asymmetry is largely a property of who occurs and how broadly
  each species is recorded interacting, rather than additional partner
  organization.
* Does observed trait-rank quality exceed the degree null and the
  genus-degree null? This measures local recorded resemblance beyond
  their constraints, with coverage support and actual randomization
  movement explicitly checked.
* Distinguish structural backup availability from trait-selective
  partner sharing and earlier regional held-out pairing transfer.
  No claim of actual extinction, loss of function, true absence,
  temporal replacement, or causal asymmetric sensitivity.

External-only data, no island-derived inputs, no raw source committed.
Full graph/region summaries and compact job logs, synthetic invariance
and replay tests. Stacked draft on PR185; main/manuscript unchanged.
