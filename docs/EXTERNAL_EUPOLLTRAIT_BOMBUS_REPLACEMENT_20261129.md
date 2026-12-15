# Do other bees cover the body sizes of bumblebees on the same plant?

We compared sites at which the same plant had a recorded bumblebee visitor with sites at which its recorded visitors belonged entirely to other bee genera. In annual validation, geometric mean visitor intertegular distance (ITD) was 35.7% smaller at the latter sites. The difference includes the size of Bombus itself. A more direct question is whether the other bees on the plant were larger where Bombus went unrecorded. They were 5.1% smaller on average in annual validation. The corresponding estimates were imprecise in the same-month and separate discovery surveys. Size matching to individual Bombus species gave a complementary result when at least two candidate species occurred on each side. [Manuscript and supplementary figure](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md#did-other-bees-cover-the-sizes-of-bumblebees-on-the-same-plant)

## Matched plants and sampling

A pair comprised two distinct sites in one survey and year at which the same plant species had a recorded bee visitor. One site had a Bombus species recorded on the focal plant (P). Its partner had visits from other bees and no Bombus recorded on that plant (N). The terms P and N refer to the focal visitation record. Bumblebees could be present elsewhere at either site. Every local network had at least five plant species and five trait-linked bee species. Each candidate plant had an exact accepted binomial. We retained same-species visitors shared between sites and weighted each visiting bee species equally within its set. Mean size refers to species-level female or worker log₂ ITD, the distance between the wing bases. A difference in mean log size can be transformed to a ratio of geometric means.

We averaged site pairs within focal plant and year, plants within survey-year, years within survey and surveys across the cohort. Monthly comparisons used the same recorded year and month, at least two distinct observation days per site-month, and an additional equal-weight average over months within plant and year. Percentile intervals resampled survey groups connected by publication DOI or contributor ORCID 9,999 times, keeping the plant and site records fixed within studies. The monthly sample is a subset of the validation records. The discovery cohort uses distinct survey IDs in the same visitation database.

| Cohort | Plant–site-pair comparisons | Plants | Surveys / linked groups | Mean visitor ITD at N relative to P, % [95% interval] | Pairs with only Bombus recorded on the focal plant at P |
|---|---:|---:|---:|---:|---:|
| Annual validation | 6,986 | 242 | 27 / 14 | −35.7 [−40.0, −29.9] | 1,703 |
| Same-month validation | 1,269 | 86 | 10 / 6 | −34.4 [−41.6, −24.4] | 237 |
| Separate discovery surveys | 343 | 55 | 12 / 9 | −22.2 [−30.5, −11.3] | 42 |

The last column contributes to the all-visitor contrast. A comparison of other visitors across sites requires at least one non-Bombus species on the focal plant at P as well as at N. This excludes 24.4% of the original annual comparisons and selects a subset of plants and sites.

## How much of the size difference did other visitors offset?

On this subset we calculated three contrasts within each comparison, retaining identical weights for all three. The **within-P change** is mean ITD for all visitors at P minus the mean for its non-Bombus visitors, on the log₂ scale. The **shift in other bees** is their mean at N minus their mean at P. Positive values indicate larger other bees where no Bombus was recorded on the plant. The **observed gap** is the mean of all visitors at P minus the mean of all visitors at N. By construction, the observed gap equals the within-P change minus the shift in other bees.

| Cohort | Evaluable comparisons | Plants | Surveys / groups | Within-P change, log₂ ITD | Shift in other bees, log₂ ITD [95% interval] | Observed gap, log₂ ITD |
|---|---:|---:|---:|---:|---:|---:|
| Annual validation | 5,283 | 200 | 24 / 14 | 0.379 | −0.076 [−0.155, −0.012] | 0.455 |
| Same-month validation | 1,032 | 75 | 10 / 6 | 0.419 | −0.055 [−0.143, 0.060] | 0.474 |
| Separate discovery surveys | 301 | 44 | 12 / 9 | 0.277 | +0.018 [−0.065, 0.092] | 0.259 |

In annual validation, the shift in other bees corresponded to −5.1% [−10.2%, −0.9%] in geometric mean ITD. Fifteen of 24 survey estimates were negative. Within the same 5,283 comparisons, the original all-visitor difference was −27.0% at N relative to P. The shift divided by the within-P change was −20.0% [−42.6%, −3.4%] on the additive log scale. Numerator and denominator were resampled jointly. A negative fraction indicates that the observed non-Bombus shift widened the gap. This is a descriptive size accounting on a selected sample. The same-month fraction was −13.1% [−28.8%, 18.5%] and the discovery fraction was +6.3% [−22.0%, 39.0%].

Requiring two non-Bombus species per side reduced the annual shift in their mean to −0.019 [−0.066, 0.063] across 2,072 comparisons. Requiring exactly equal non-Bombus species richness at P and N gave −0.052 [−0.146, 0.075] across 1,344 comparisons. Strict species-level floral symmetry was available for part of the cohort. The annual non-Bombus shift was −0.008 [−0.059, 0.074] on bilateral flowers and −0.141 [−0.251, −0.018] on radial flowers. These subsets differ in plants and studies. The difference between these estimates was not tested as a floral-symmetry interaction.

## Did the nearest-sized species become a closer match?

A change in the mean can conceal the presence of a few large visitors. For each observed Bombus species at P, we therefore measured the smallest absolute log₂ ITD difference to a non-Bombus visitor of the same plant at each site. We used the same target Bombus species at both sites and averaged equally across target species. To balance the number of chances to find a close-sized visitor, we used the smaller of the two non-Bombus species counts at both sites. We computed the exact expected minimum over all equally likely subsets of that size, sampled without replacement. With n candidates and a draw of k, the probability that the j-th nearest species is the first drawn (zero-based j) is the number of ways to choose k−1 species from the n−j−1 more distant species divided by the number of ways to choose k from n. We did not rarefy the mean-size comparison above.

In all 5,283 annual comparisons, the expected nearest distance to the focal Bombus species was 0.856 at P and 0.944 at N. It was farther at N by 0.088 [0.031, 0.163] absolute log₂ ITD units. In 3,211 comparisons only one candidate could be drawn at each site. The table gives the more informative subset with at least two candidates per site. Positive differences in the table indicate that the nearest non-Bombus visitor at N was farther from the target size. The stored metric `distance_gain` uses the reverse sign, so a positive gain denotes improved matching at N.

| At least two candidates on each side | Comparisons | Surveys / groups | Nearest distance at P | Nearest distance at N | Distance at N minus P [95% interval] |
|---|---:|---:|---:|---:|---:|
| Annual validation | 2,072 | 20 / 12 | 0.808 | 0.873 | +0.065 [0.033, 0.107] |
| Same-month validation | 536 | 6 / 5 | 0.778 | 0.915 | +0.137 [0.046, 0.216] |
| Separate discovery surveys | 152 | 8 / 7 | 0.632 | 0.690 | +0.058 [0.021, 0.121] |

This continuous comparison measures average proximity. As a separate descriptive check, we counted a match if a candidate ITD was between 1/1.20 and 1.20 times the target ITD, using the same exact subsampling. In the full annual evaluable sample, the probabilities were 5.0% at P and 8.4% at N, a difference of +3.4 percentage points [−1.2, 10.0]. With at least two candidates per site, the difference was −1.9 points [−4.4, 0.8]. The data do not establish that the fraction of close matches generally decreased. This illustrative threshold has no calibrated implication for pollen transfer. [Supplementary figure](../results/20261128_external_euppollnet/bee_size_bombus_replacement.svg)

## Was the change specific to the focal plant?

For the same site pair we calculated the N-minus-P shift in mean log₂ ITD of non-Bombus bees recorded on other plants. At least three other plant species and five distinct non-Bombus visitors pooled across those plants were required at both sites. All bees were counted once per background, regardless of how many background plants they visited. A bee could occur in both the focal and background records. We subtracted the shift on other plants from the shift on the focal plant. The shared-flora sensitivity restricted the two backgrounds to the intersection of other plant species recorded at both sites.

| Annual background comparison | Comparisons | Surveys / groups | Focal non-Bombus shift | Background shift | Focal minus background [95% interval] |
|---|---:|---:|---:|---:|---:|
| All eligible other plants | 4,641 | 16 / 10 | −0.066 | −0.012 | −0.055 [−0.106, 0.010] |
| Identical other plant species at both sites | 2,179 | 16 / 10 | −0.061 | −0.022 | −0.039 [−0.075, 0.005] |
| Bombus recorded on other plants at both sites | 3,933 | 16 / 10 | −0.101 | −0.026 | −0.075 [−0.123, −0.016] |
| Bombus recorded on other plants only at P | 407 | 7 / 6 | −0.010 | −0.077 | +0.066 [−0.096, 0.329] |

The adjusted focal contrast using all eligible other plants was uncertain in annual validation, same-month validation and discovery. At both background-positive sites the focal discordance occurred even though bumblebees were recorded elsewhere locally. The geographic subset with background detection only at P was smaller and allowed either direction. These contrasts characterize the morphology of visitors recorded on the same plant species. They do not measure an extinction event, behavioural replacement following a loss, pollen deposition or plant reproduction.

[EuPPollNet v1.3.0](https://doi.org/10.5281/zenodo.15183272) · [EuPollTrait](https://doi.org/10.5281/zenodo.18032357) · [Wang floral symmetry data](https://doi.org/10.5061/dryad.ghx3ffbrh) · [Analysis code](../scripts/external_eupolltrait_bombus_replacement.py) · [Verified aggregate output](../results/20261128_external_euppollnet/eupolltrait_bombus_replacement_verified.json) · [Plot code](../scripts/plot_eupolltrait_bombus_replacement.py)
