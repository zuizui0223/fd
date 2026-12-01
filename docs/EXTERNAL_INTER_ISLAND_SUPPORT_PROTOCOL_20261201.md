# Inter-island same-plant feasibility audit — frozen before counts

Decision requested: test whether the existing FD question could be posed between different islands using same-study, same-year, same-plant records. This is not a new island–mainland test. No observed trait distances, null draws, effects, regression, p-values or response inference will be calculated. Only counts. The current general manuscript, five figures and island Ch1 S12.3 remain unchanged.

## Sources and nested census

Reuse publisher-pinned EuPPollNet corrected v1.3.0 and EuPollTrait version 1.0. Use the exact protocol-defined discovery and validation metadata scopes and corrected female/worker ITD eligibility from the existing manuscript; discard all trait magnitudes before census. Reuse exact visitor species and family matching. Check global linked network identities against the published parent: discovery 45,164 rows, 484 visitor species, 126 coordinate networks; validation 438,950, 501, 633. Geography uses the pinned GSHHG 2.3.7 L1 classification algorithm from PR #85 (unique positive polygon membership, area 20–7,000,000 km²; continent >7,000,000 km²; unmatched/ambiguous unresolved), independent of any project flora. Fixed geographic controls must pass. Distinct island units require different source polygon IDs. No inferred nearest land assignments. Same study ID and recorded year, distinct exact coordinate networks, exact same plant label with the established binomial/collision audit. Count all qualified visitor observations, then bee ITD-linked webs (>=5 plant labels and >=5 trait-linked bees), then same-plant pairs with >=1 exclusive visitor species on BOTH sides. Strict >=2 on both sides and historical coast-clear (>0.005 degrees from landmass boundary) are descriptive sensitivities. These are candidates before shared-count conditional-null acceptance and therefore upper bounds, not final analysis N. Duplicate visits or pairs do not create new studies or island units.

Report number of plant species, genera, study IDs, DOI/valid-ORCID connected study components, study-years, unique study-year coordinate pairs, unique island pairs, distinct islands, fixed 10-degree blocks and geographic clusters. A geographic cluster connects island polygons sharing an occupied 10-degree block or an observed comparison pair. This deliberately conservative proxy measures geographical breadth; it is not a named archipelago census or proof of independence. Do not label blocks or connected components as independent archipelagos. No raw coordinates, species rosters, author identifiers or study names are exported.

## Frozen feasibility decision

Primary: validation cohort, two-sided exclusive candidate pairs. Carry over the existing cross-site provenance support thresholds: >=10 source components, >=50 focal plants, >=20 focal genera and >=30 distinct study-year coordinate pairs. Add >=3 distinct connected geographic clusters as a conservative breadth check, not proof of independence; this is an analyst-chosen threshold frozen before this census. No minimum of ten islands, no island–mainland contrast. Report discovery and validation excluding discovery-connected components separately, combined only descriptively; none may rescue a failed primary. If ANY criterion fails, stop this extension and keep option 1, the general paper. If all pass, feasibility only; any actual island-pair effect analysis needs a separate frozen design, full conditional-null eligibility and dependence check. No automatic expansion or claim promotion.

## Ownership and overlap

External data only, no island-derived flora, labels, traits, or outcomes. island Ch1 S12.3 also uses published EuPPollNet island webs; source overlap is possible and should be disclosed if this extension is pursued. Different questions/response variables do not establish independent observations; exact overlapping network records have not been audited. Neither manuscript changes in this PR.

The older #85 island–mainland numbers motivated this alternative question but are not outcomes for this census. The original five-figure FD paper remains general.

## Completed count-only result

Run [46646737488](https://github.com/zuizui0223/fd/actions/runs/46646737488), job 142639886829, head 5802c5c35c02842118312674cde48b73f51a854a, completed successfully. Ownership guard 46646737299 passed. All four geographic controls, synthetic count tests and exact parent carrier censuses passed. The [aggregate ledger](../results/20261201_external_inter_island_support/counts_from_verified_job_log.json) is recovered from the completed job log; artifact 15488705173 reported SHA256 54db4d3afdff3d3507577a063e992f7898d22b4429aa8eaa5c3f2cab8a15ea01. Artifact ZIP bytes have not been independently verified. No trait distance, permutation, fitted effect or inferential test was calculated.

| Count | Discovery | Validation | Validation excluding discovery-linked components | Combined descriptive only |
|---|---:|---:|---:|---:|
| All-visitor island study-year-coordinate networks | 43 | 157 | 128 | 200 |
| Eligible measured-bee island networks | 42 | 75 | 53 | 117 |
| All-visitor exact same-plant cross-island pairs | 48 | 0 | 0 | 48 |
| All-visitor exact focal species | 26 | 0 | 0 | 26 |
| Measured-bee same-plant pairs | 43 | 0 | 0 | 43 |
| Measured-bee same-plant focal species | 23 | 0 | 0 | 23 |
| Two-sided exclusive pre-null pairs | 35 | 0 | 0 | 35 |
| Two-sided exclusive focal species / genera | 19 / 19 | 0 / 0 | 0 / 0 | 19 / 19 |
| Contributing study IDs / linked components | 1 / 1 | 0 / 0 | 0 / 0 | 1 / 1 |
| Study-year coordinate pairs | 4 | 0 | 0 | 4 |
| Contributing islands / distinct island pairs | 5 / 4 | 0 / 0 | 0 / 0 | 5 / 4 |
| Geographic clusters | 1 | 0 | 0 | 1 |
| Strict >=2 exclusive species each side | 18 records, 11 plants | 0 | 0 | 18 records, 11 plants |
| Coast-clear two-sided exclusive pairs | 11 records, 11 plants | 0 | 0 | 11 records, 11 plants |

The primary validation cohort fails every frozen feasibility threshold. Importantly the all-visitor exact same-plant census is already empty in validation: the failure precedes trait availability, minimum measured-bee subweb size and null acceptance. Discovery contains a single study and one geographic cluster across two study-years; it cannot rescue validation. Neither combined descriptive nor the two registered sensitivities changes the decision. No claim about island ecology, reduced trait matching, geographic turnover, functional redundancy or effect equivalence follows from this lack of support.

**Stop: keep option 1, the general FD paper.** See [decision record](FD_ISLAND_EXTENSION_DECISION_20261201.md). This closes the registered inter-island feasibility question with these sources and eligibility rules. The existing primary manuscript and island chapter are unchanged in this PR. No relaxation, new dataset search, further island effect estimation or repeated testing is authorized by these results.
