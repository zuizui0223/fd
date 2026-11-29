# Is the large-bodied end less well covered during spatial visitor turnover?

## Fixed post-discovery analysis, registered before tail outcomes

The main European result shows smaller cross-site ITD differences than fixed-degree, shared-partner-conditioned network nulls. The Bombus-specific comparisons show larger nearest-counterpart distances where Bombus was not recorded on the focal plant. Neither establishes that the large-bodied end of the changing bee assemblage is unusually difficult to cover in general. This test asks that narrower question, not whether a species was lost or replaced in time.

Reuse the exact corrected EuPollTrait F/worker species-level log2 ITD, original EuPPollNet v1.3.0 data, exact family/name matches, discovery and study-ID-disjoint validation metadata scopes, same local network eligibility, same seed, 399 fixed-degree curveball draws, and acceptance conditional on exact observed shared-species count. Replay the parent cross-distance gains and exact focal-name-qualified counts (validation 19,618; discovery 1,261). Primary validation subset requires >=2 exclusive visitor species on EACH side (6,220 parent records); this is fixed before outcomes to avoid singleton tails being identical by construction. Retain the other comparisons descriptively. No new plant selection or use of project biological data.

For mutually exclusive visitor sets U and V, let L(U) and H(U) be the minimum and maximum log2 ITD, respectively. For each endpoint e=L,H define d_e as half the sum of the nearest absolute trait distance from e(U) to any species in V and from e(V) to any species in U. Species are not required to differ in size; tied labels are retained. The same metric is recomputed for every accepted null pair. d_H and d_L concern the extremal species of the changing portion of each roster, not total-community trait ranges or fixed biological thresholds.

The single directional primary estimand is A = (observed d_H - null mean d_H) - (observed d_L - null mean d_L), equal to the lower-tail conservation gain minus the upper-tail conservation gain. Positive A means that the large-size end has higher relative mismatch than the small-size end after accounting for the local degrees, sample sizes and observed taxonomic overlap. A positive A does not alone establish positive absolute excess mismatch at the upper end or a loss of ecosystem function; report both endpoint components, nulls, and cross-distance gain on identical support. All other tests, including discovery (333 strict comparisons), all-size subset, and validation excluding discovery-linked DOI/ORCID components, are descriptive and cannot rescue the primary.

Use the original pair/plant/year/study hierarchical equal weights and 9,999 crossed DOI/ORCID-component x focal-plant-genus bootstrap, with positive lower bound and positive leave-component and leave-genus minima. Require >=10 components, >=50 focal plants, >=20 focal plant genera and >=30 distinct study-year site pairs. Keep failures; do not change tail definition, cutoff, null or threshold after outcomes. Synthetic checks cover reversal, translation, ties, singleton behavior, exact shared-count conditioning and arithmetic. Report aggregate estimates and source hashes only. Same-source exploratory analysis, not a new external replication. No direct pollination, evolutionary, island-specific or causal claim.

## Execution

New workflow registered on the stacked branch; empirical outcomes have not been inspected. Interpret only after successful parent replay and verification of output.

## Completed empirical result

Run [46274169143](https://github.com/zuizui0223/fd/actions/runs/46274169143), job 141381543333, head 484ca77971f72062f2bebecd31e52025decd7fdb: success. Boundary run 46274169050 and synthetic tests passed. Exact parent cross-distance and focal-name replays passed. Aggregate JSON recovered from completed job log; artifact 15315147941 reported digest sha256:4813fc5860d62b0892c1112d675a5636ddb2d58e5ab837fb8083d53a6e6cfe08, archive bytes not independently checked. [Ledger](../results/20261128_external_euppollnet/eupolltrait_size_tail_from_verified_job_log.json).

| Cohort | Comparisons | Cross gain | Lower-end gain | Upper-end gain | Lower minus upper gain [crossed 95% interval] |
|---|---:|---:|---:|---:|---:|
| Validation, strict primary | 6220 | .096933 | .059614 | .004253 | .055361 [-.010802,.140118] |
| Validation, strict, excluding discovery-linked groups | 5194 | .076398 | .049270 | -.006475 | .055745 [-.024476,.163796] |
| Discovery, strict | 333 | .076043 | .026363 | .065716 | -.039353 [-.161018,.078152] |
| Validation, all sizes | 19618 | .109531 | .092626 | .067499 | .025127 [-.003969,.055428] |
| Discovery, all sizes | 1261 | .110649 | .128035 | .085797 | .042238 [-.042251,.171455] |

Primary 245 plant species, 13 linked survey groups. Support gate passed, effect gate failed. Both deletion ranges positive for the primary contrast, but interval spans zero; strict discovery point estimate is negative. On identical primary support cross-distance gain remains supported [.024309,.160632]; lower and upper endpoint gains individually uncertain. Do not present general large-body tail vulnerability as supported, infer functional compensation, or claim upper absolute mismatch exceeds expectation. No threshold changes. The previous Bombus-specific comparison is a different estimand. A separate non-Bombus robustness test may address the generality of the established average similarity result, not rescue this failed tail contrast. Preserve all rows and original design.
