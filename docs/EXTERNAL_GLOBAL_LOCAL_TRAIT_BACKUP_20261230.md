# Local observed other-genus alternatives on the same global carrier

## Verified preceding result (PR184)

Run 52652285403, job 162940211576 and external-source boundary run
52652285280 succeeded. Artifact 18199993706 was emitted; the repository
receipt preserves parsed compact job-log records and artifact metadata,
not the separately downloaded ZIP. Both exact PR183 baseline replays
passed in all four panels. The exact-tree carrier remains 389 plant
species, 205 bee species, and 8,128 provenance-deduplicated records.

Joint model strict exact-realized subsets, two partitions × two grains
× two spatial scales: the directional loss penalty difference is positive
(bee > plant) in all eight unadjusted conditions. The eight-unit gate is
descriptive, not a significance test.

| Adjustment | Positive conditions | Conditions passing >=8 region gate | Penalty contrast range |
|---|---:|---:|---:|
| Unadjusted | 8/8 | 8/8 | .01617 to .10502 |
| Same-switch rank gap <=.20 | 8/8 | 8/8 | .01617 to .10502 |
| Same-switch rank gap <=.10 | 8/8 | 6/8 | .01556 to .10414 |
| Same-switch rank gap <=.10 plus raw trait gap <=.05 | 6/8 | 0/8 | -.01948 to .07597 |
| Within-graph rank CEM, .10 bins | 8/8 | 7/8 | .00506 to .10598 |
| Within-graph rank + raw-trait CEM, .10 bins | 8/8 | 6/8 | .01608 to .09231 |

The raw-trait caliper supports only 5–7 regions per condition.
Most relative ranks are close to zero, and coarsened matching retains
substantial residual continuous imbalance. E.g. the 500 km pooled
parent .10 CEM rank design has trait distance .01408 versus .09967
and max-scaled patristic distance .25208 versus .65363, plant versus
bee. Metric geometry differs by side; neither rank nor normalized
patristic distance means identical physical or evolutionary severity.
No intrinsic visitor-side sensitivity claim is licensed. The eight
conditions reuse data and are not independent replications.

## New direct local-network estimand

Rather than another threshold search on fitted transfer models, quantify
observed local partner backup. Use the identical pinned source and exact
tree carrier, and existing graph construction and geographic region IDs.
Four panels: 500 and 1000 km pooled grids and source-by-grid sensitivity;
minimum five recorded species per side as in the parent (39, 22, 60,
36 graphs respectively). Deduplicate edges within graph; do not equate
an edge instance or a grid with an independent study or contemporaneous
survey.

For each observed plant–bee edge, fix the opposite species and graph.
For the plant side, candidates are all other-genus plant species in the
local recorded carrier; for the bee side, all other-genus bee species.
An observed backup is a candidate with a recorded link to that fixed
partner. The reference candidates are local carriers with no recorded
link to that partner, NOT verified absences or truly available species.
No new biological claim about successful pollination, actual extinction,
temporal turnover, or causal ecological replacement.

1. Report other-genus candidate pool availability, fraction of focal edge
   instances with any observed other-genus backup, mean backup species
   and genera, closest observed backup joint trait RMS (conditional on
   having backup), local-pool minimum and relative rank, phylogenetic
   distance, raw trait coverage at .05/.10/.20. Coverage denominators
   retain edges with no backup. Raw distances across sides are not
   equivalent physical units; counts are influenced by degree, sampling
   and species richness. Source-by-grid is not study-level simultaneity.
2. For each focal edge, calculate three-axis RMS distance and its local
   midrank among equally weighted available other-genus species. Also
   calculate each axis distance and maximum component distance. Fixed
   equal axis weights: plant tube-length rank, shape, symmetry; bee ITD
   rank, hair length and hair density ranks. Joint RMS summarizes the
   complete measured trait combination, not proof of a nonadditive
   interaction between its components. Patristic distance is scaled by
   the full carrier maximum; the candidate local empirical midrank is
   separately calculated from the corresponding local pool.
3. Match observed vs unrecorded candidates within the same focal edge,
   exact local candidate degree and local patristic midrank bins. Primary
   bins .10; .20 and degree-only sensitivities. Stricter sensitivity
   additionally conditions on candidate genus. Common strata only,
   each arm receives equal mass proportional to minimum arm count.
   Compare average unrecorded minus observed trait distance/rank
   (positive = observed alternate partners more similar). Include
   degree and both signed and absolute residual phylogeny gaps; bin
   matching is not exact continuous balance. No outcome-chosen cutoffs.
4. Report each side's support separately and repeat on the **same focal
   edge** intersection; the latter allows a matched directional contrast
   of local rank enrichment, not a cross-side physical distance claim.
   All candidate species within matched strata are used, equal weight
   per eligible focal edge per graph, then equal graphs per 2,000 km
   region and equal regions. Require >=10 supported focal edges in
   a graph and >=8 regions for descriptive support. Unsupported cases
   remain explicit; zero support never yields zero effect. Report
   positive/negative region counts, range, and mean. No independent-edge
   p-values. Coverage estimates use every graph and explicit eligible
   denominators for conditional minima.
5. Interpretation: evidence of smaller joint trait distances among
   observed other-genus alternatives, relative to matched local
   candidates, supports *recorded partner-specific functional
   redundancy* beyond measured degree and coarse phylogeny. It does
   not establish intrinsic asymmetric turnover or causal replacement.
   If overlap is small or effects absent, document the result rather
   than widen thresholds after seeing outcomes. Prior cross-region
   transfer and this within-graph estimand are complementary, not
   independent samples. Measured plant architecture and bee size/hair
   are limited proxies; no proboscis, phenology, abundance or efficacy.

The new workflow reuses source verification and parent self-tests.
Synthetic tests cover ties, common strata, exact degree, candidate genus,
no overlap, same-edge directional matching, region gate and no backup.
Full anonymous aggregate graph diagnostics and source receipts are
uploaded; compact summaries appear in job logs. This branch is stacked
on PR184 and leaves main and the manuscript unchanged.


## Source-recovery checkpoint (2026-12-30)

The first PR185 macro run 52709999058/job 163129597902 failed before
the analysis: three HTTP 500 responses from the Europe PMC supplement
archive endpoint. The synthetic analyses, source boundary (run
52709998907), and GloBI byte check passed. Artifact 18224048694 is an
incomplete error checkpoint, not biological results. No parameter,
carrier, trait, or region threshold was changed.

The shared floral-architecture loader now tries independent official
distribution routes for PMC12640470 / DOI 10.1002/ajb2.70125:
the original Europe PMC archive, the NCBI/NLM PMC OA public AWS S3
article-version objects (documented at https://pmc.ncbi.nlm.nih.gov/tools/pmcaws/),
the publisher's named Appendix S1, and author-deposited Zenodo record
17157828 cited in the article. The S3 list enumerates only exact named
members for this article. Other candidate CSVs must match the same original
byte SHA-256 and maximum member bound: no relaxed hash, reconstruction,
alternative encoding, or new cohort is accepted. Each attempted route is
logged and all-source failure stops the analysis. The accepted data must
also reproduce 1,872 complete plant species.

The retry verifies the original supplemental member before large source
downloads, saves only verified source bytes in the SHA-keyed Actions
cache, and verifies the same hash again before parsing in the macro.
The macro still asserts 389 plants, 205 bees, 8,128 rows and all four
parent graph counts. Corrupt restored cache fails closed. The original
raw supplement is not committed to the repository. Synthetic tests
cover archive hash, simulated failed archive, rejected wrong direct
file, discovery of a valid article-version file, cache replay,
corrupted cache, complete route failure, and Zenodo fallback; these
tests are not evidence that any live fallback has worked yet.
