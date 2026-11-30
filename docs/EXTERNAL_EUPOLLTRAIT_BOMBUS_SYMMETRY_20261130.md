# Does floral symmetry distinguish plant-specific Bombus representation?

## Frozen post-result analysis, before outcomes

PR #90 found a positive annual reciprocal plant-identity Bombus gain .102360 [.069558,.135684] using 23633 original plant quartets. Same-genus and different-genus strata differ descriptively, without a matched difference test. The older ITD symmetry comparison found a larger plant-identity gain for opposite-symmetry alternatives (difference .146) but the same-month matched comparison did not support that moderation. The existing directional symmetry-size and visitor-genus findings are distinct estimands; no rescue or reversal of earlier failures.

Reuse pinned EuPPollNet, corrected EuPollTrait carriers, original reciprocal quartet eligibility and turnover filter; replay all 23633 validation and 1210 discovery quartets, and 1613 strict matched symmetry contexts with the published ITD gain difference near .146. Use pinned Wang strict unannotated binary symmetry excluding four disputed families, original exact binomial match and known family mapping. Replace ITD with binary Bombus status for the cross-set distance matrix; no plant, site or visitor changes. For quartet shares a,b at site A and c,d at site B, the same-versus-swapped binary gain equals (a-b)(c-d). Use only different-genus alternatives as in original symmetry analysis. Within the SAME focal plant, site pair, study and year, require at least one alternative of the same symmetry and one of opposite symmetry. Average all eligible alternatives within each category before calculating opposite-minus-same gain. All ties and zero outcomes included; not an abundance or loss estimate.

Primary: annual validation mean paired contrast >0 using existing hierarchical weights (site pair within focal plant, plants within year, years within study, equal study weights) and crossed DOI/ORCID-linked survey component x focal plant genus 9999 bootstrap, positive lower interval and both deletion minima, >=10 components/50 focal plants/20 focal genera/30 site pairs. Report support and exact parent replay; the bootstrap conditions on alternative memberships and cannot control all lineage, source, phenology or shared interactions. Descriptive only: original group-only intervals, exclusion of discovery-linked groups, broader Wang labels, both alternatives outside focal family, alternative family fixed exactly, full leave-family rematching, discovery, same calendar month and shared annual-month contexts. An additional directly matched congeneric versus heterogeneric plant contrast is descriptive and cannot rescue the symmetry endpoint. No multiple endpoint promotion. The symmetry contrast compares different alternative plants and can reflect other traits or taxa; no causal effect of symmetry, actual pollination, independent source replication, or island-specific claim. No own biological inputs. Aggregate-only outputs and all failures preserved.

## Execution

Stacked workflow registered before empirical outcome inspection.

## Pre-outcome execution repair

Run [46442723835](https://github.com/zuizui0223/fd/actions/runs/46442723835), job 141931796614, head 58df50959ae6546f6847b53bfdc2e50d2ba179ef, stopped at the synthetic test before data acquisition or effect estimation. The inherited cluster_infer calls assign_genus, whose exact-name parser expects a capitalized genus; focal_visits had already emitted verified lowercase binomials. The mismatch removed every synthetic focal name and caused KeyError 'estimate'. Fix by restoring only the first-letter capitalization at the adapter boundary, with an exact round-trip identity assertion and full row-count assertion. Do not loosen the parser or accept new names. No alteration to cohort, estimand, weights, bootstrap, support gates or source pins. The original failed run remains recorded; no empirical outcomes from it.

## Completed result

Corrected run [46443060019](https://github.com/zuizui0223/fd/actions/runs/46443060019), job 141932990025, head 71620597bb1404fcdf03df2b13bbcb252a430493: success. Source guard run 46443059970 passed, synthetic tests and exact parent quartet/context checks passed. [Aggregate](../results/20261128_external_euppollnet/eupolltrait_bombus_symmetry_from_verified_job_log.json) recovered from completed job log. Artifact 15391475530 reported SHA256 b8093fb07d22838fba339992c0c4e91166413b7330d8a9f83c8f2c5655d93331; ZIP bytes not independently checked.

| Panel | Contexts | Linked groups | Opposite-minus-same symmetry binary gain | 95% interval |
|---|---:|---:|---:|---:|
| Validation strict primary (crossed) | 1613 | 12 | .046335 | [-.032048,.146429] |
| Validation without discovery-linked groups (crossed) | 1245 | 10 | .040208 | [-.026190,.130057] |
| Both alternatives outside focal family (crossed) | 1275 | 12 | .052262 | [-.006436,.124857] |
| All publisher labels (crossed) | 5709 | 13 | .057568 | [-.036452,.212501] |
| Discovery strict (crossed) | 77 | 7 | .063035 | [-.049286,.254105] |
| Same month (group only) | 256 | 8 | .016550 | [-.015983,.063145] |

Primary support counts pass (154 focal plants, 90 genera, 590 site pairs, 20 studies); effect gate fails. Same-symmetry gain .062231, opposite .108566. Group-only descriptive interval positive [.005947,.079540], but cannot override crossed primary. Exact alternative family: only 7 contexts, estimate -.119048, broad interval spanning zero. On 204 identical annual-month contexts, annual difference -.001827 and month difference -.015143, with annual-minus-month .013316 [-.000081,.039213] (group only). No robust evidence for symmetry moderation; not evidence of no effect. Separate matched-genus alternative diagnostic: 909 contexts, 54 focal species, 21 genera, 12 groups; heterogeneric .067120 vs congeneric .005106, difference .062014 [.011742,.107627], group-only interval and descriptive status. Discovery analogous .034226 [-.002728,.101049], below support. No causal lineage or symmetry inference. Do not promote auxiliary result or revise original thresholds. Earlier positive directional symmetry-size association remains a separate estimand. Preserve #87/#88 failures and #89/#90 supported associations. Prioritize a bounded evidence synthesis and independent data-source validation over further same-data subgroup exploration.
