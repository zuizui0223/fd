# Were closer-sized visitors recorded on other flowers at the same site?

On sites where a focal plant had no recorded bumblebee visitor, other bee species closer in size to its bumblebee visitors elsewhere were often recorded on a different flower. How often this happened depended strongly on the number of species recorded on the focal plant. After giving the focal plant and surrounding flowers equal numbers of candidate species, the nearest-size difference between paired sites widened more on the focal plant in the annual, monthly and separate-survey comparisons. [Manuscript](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md#were-closer-sized-visitors-recorded-elsewhere-at-the-same-site)

## Species sets and weights

We used georeferenced EuPPollNet plant–bee visitation and EuPollTrait species-level female or worker intertegular distance (ITD). We inherited the study cohorts, exact plant identities, bee family/name agreement and size measurements from the previous analysis. We matched two distinct sites where the same plant species had bee visitors in the same survey and year. Site P had a bumblebee record on the plant. Site N had records of other bees only on that plant. Each qualifying network had at least five plant species and five trait-linked bee species. For this analysis the focal plant needed at least two non-Bombus visitor species at each site. At each site at least three other plant species, collectively visited by at least five distinct non-Bombus species, supplied the surrounding comparison. The annual primary sample retained 1,982 of the previous 2,072 comparisons with two or more focal candidates per site. A species visiting several other flowers occurred only once in their combined list. A species could occur on the focal plant and on other flowers. [Previous sample definition](EXTERNAL_EUPOLLTRAIT_BOMBUS_REPLACEMENT_20261129.md)

For every Bombus species recorded on the focal plant at P, we used its size as the common target at both sites. Distances are absolute differences in log₂ ITD. We averaged target species within comparisons, site pairs within plant and year, plants within survey-year, years within survey and finally surveys with equal weight. In the monthly analysis, both sites had records in the same calendar month, with eligible visits on at least two distinct days per site-month. Months were averaged within plant and year. This is a subset of the annual validation data. Discovery survey IDs are disjoint from validation IDs in the same database. We report 95% percentile intervals from 9,999 bootstrap resamples of whole groups linked by publication DOI or contributor ORCID, keeping all records of a survey together. Intervals condition on the plants, sites and trait values measured. Counts below are matched plant and site-pair comparisons. Percentages are hierarchical means over targets and surveys.

## Species counts held equal across all four lists

We compared the focal visitors at P and N and the visitors to other flowers at P and N. In each comparison we took the smallest of the four list sizes, k. For each list we calculated the exact expected nearest distance when drawing k different species uniformly without replacement. For n candidates ranked by distance, the probability that the first selected candidate occupies zero-based rank j is C(n−j−1,k−1)/C(n,k). This removes the advantage of having more chances to produce a close match. We subtracted the change on other flowers (N minus P) from the focal change for every paired comparison before estimating its interval.

| Cohort | Comparisons | Plants | Surveys / linked groups | Focal distance change | Change on other flowers | Focal minus other change [95% interval] |
|---|---:|---:|---:|---:|---:|---:|
| Annual validation | 1,982 | 114 | 16 / 10 | +0.062 | +0.010 | +0.052 [0.008, 0.111] |
| Same-month validation | 525 | 35 | 6 / 5 | +0.120 | −0.036 | +0.156 [0.107, 0.217] |
| Separate discovery surveys | 146 | 27 | 8 / 7 | +0.030 | −0.025 | +0.056 [0.002, 0.118] |

Annual focal distances at P and N were 0.794 and 0.856. Distances on other flowers were 0.830 and 0.840. Eleven of the 16 survey estimates for the paired contrast were positive. Annual estimates leaving out one linked group at a time ran from 0.036 to 0.067. The contrast concerns a change between two sites. At N alone the focal and background annual distances were similar.

| Sensitivity, focal minus other change | Annual [95% interval] | Same month [95% interval] | Discovery [95% interval] |
|---|---:|---:|---:|
| Background on identical other plant species at both sites | +0.074 [0.008, 0.126], n=1,066 | +0.239 [0.042, 0.655], n=215 | +0.121 [0.080, 0.159], n=60 |
| Exclude focal visitors from the background at each site | +0.058 [0.014, 0.110], n=1,789 | +0.181 [0.124, 0.231], n=469 | +0.065 [−0.004, 0.144], n=107 |
| Bombus recorded on other flowers at both sites | +0.042 [0.011, 0.092], n=1,517 | +0.160 [0.102, 0.240], n=315 | +0.058 [−0.002, 0.114], n=52 |

The shared-flora analysis requires at least three common other plant species and at least five non-Bombus visitors pooled across those flowers at each site. In the separate discovery surveys, the focal change on this subset was +0.003 and the background change was −0.118. The positive paired contrast there arose primarily because visitors on other flowers were closer to the target at N. The species-exclusion analysis reapplies the five-species minimum after removing focal visitors from the background.

## What was actually recorded elsewhere?

For each target we retained all species recorded at each site and compared the closest focal candidate with the closest candidate anywhere in the recorded local network. A strictly closer candidate elsewhere means that the species had no focal visit recorded at that site. Tied minimum distances count as equally good matches. The following breakdown uses an illustrative size window of target ITD divided by 1.20 through target ITD multiplied by 1.20. The three states are mutually exclusive. Percentages in each column sum to 100% before rounding.

| Annual, 1,982 comparisons | Site P, focal Bombus recorded | Site N, no focal Bombus recorded |
|---|---:|---:|
| At least one other bee in the window on the focal plant | 11.8% | 8.4% |
| A bee in the window only on other flowers | 27.6% | 26.5% |
| No bee in the window anywhere in the recorded local network | 60.6% | 65.1% |

A closer bee elsewhere can still be substantially smaller or larger than its target. Without any size-window requirement, 77.5% [70.4%, 83.9%] of the weighted records at N had a strictly closer candidate elsewhere. At P the fraction was 71.9% [60.4%, 83.5%]. The paired difference was +5.7 percentage points [−2.7, 13.4]. The proportion within a size factor of 1.20 only on other flowers differed by −1.1 points [−4.9, 2.6]. The database provides no direct calibration of this window to pollen transfer.

## How often would a focal list miss the closest bee by chance?

For each target and site, we took the union of distinct non-Bombus species on the focal and other flowers. We retained the actual number of focal visitor species for that site. Under uniform sampling of f species from the observed union of u species, the chance of missing all t species tied for nearest size is C(u−t,f)/C(u,f). We also calculated the expected minimum distance at that same focal richness. The site-specific census comparison uses the observed species count on each focal plant. The four-list comparison above uses a common count across all four lists.

| Cohort | Observed closer candidate elsewhere, P / N | Uniform expectation, P / N | Paired change in observed minus expected frequency, percentage points [95% interval] | Paired change in observed minus expected nearest distance [95% interval] |
|---|---:|---:|---:|---:|
| Annual validation | 71.9% / 77.5% | 74.6% / 79.5% | +0.8 [−9.3, 9.7] | +0.034 [−0.007, 0.098] |
| Same-month validation | 57.7% / 81.7% | 73.3% / 80.0% | +17.3 [0.6, 37.2] | +0.111 [0.079, 0.139] |
| Separate discovery surveys | 75.2% / 84.1% | 71.8% / 77.2% | +3.5 [−9.0, 12.9] | +0.051 [−0.020, 0.113] |

An equal-richness comparison localizes the larger change to visitors of the focal plant relative to other flowers. In annual validation the actual frequency of missing the closest site-wide species was also compatible with randomly drawing the observed number of focal visitors from the local union. Only the monthly subset had a clear excess across sites under this latter baseline. Location, activity period, abundance, flower density, observer effort and bee behaviour can all affect which visits appear in the recorded lists. These geographic matches permit inference about recorded morphological coverage. Effects on pollen transfer or seed production require independent measurements.

[EuPPollNet v1.3.0](https://doi.org/10.5281/zenodo.15183272) · [EuPollTrait](https://doi.org/10.5281/zenodo.18032357) · [Analysis code](../scripts/external_eupolltrait_bombus_pool.py) · [Verified results](../results/20261128_external_euppollnet/eupolltrait_bombus_pool_verified.json)
