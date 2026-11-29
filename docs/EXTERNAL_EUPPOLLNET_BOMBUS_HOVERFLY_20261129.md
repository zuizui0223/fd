# Did hoverflies replace bumblebees as recorded visitors of the same plant?

In a comparison of the same plant across sites, the share of hoverflies among its remaining visitors was similar after excluding bumblebees. Both sites had been surveyed for bees and hoverflies, and only one had a bumblebee record on the plant. The absolute number of recorded hoverfly species was smaller at the site lacking a focal bumblebee record. The annual validation difference in richness fell from 0.73 species to 0.02 when we drew equal numbers of visit records at the two sites. On separate observation days, the focal plant still had fewer hoverfly species per day in each annual cohort. [Manuscript](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md#did-hoverflies-become-more-frequent-visitors-when-bumblebees-went-unrecorded)

## Study scope and paired observations

We used the EuPPollNet v1.3.0 published interaction records and study metadata. The source contained 623,476 rows, each with a published interaction count of one. We kept surveys documenting both bees and either hoverflies or flies generally. Validation study-years passed the existing study/DOI separation rules and required an explicit syrphid or Diptera scope on each metadata row. The separate discovery cohort comprised study-years documenting all four major insect orders. Before filtering interaction records and pairing sites, validation had 31 surveys and 42 study-years, and discovery had 18 surveys and 26 study-years. Published survey scopes differ in other taxa, so both cohorts use the same denominator of non-Bombus bees and Syrphidae. Species-level names, positive counts, network identifiers and accepted plant binomials followed the existing EuPPollNet filters. Bee records required a bee family and Hymenoptera, with Bombus identified by the accepted genus and Apidae. Hoverflies required Syrphidae and Diptera. No trait measurement was required. The resulting sample differs from the preceding body-size analyses. [EuPPollNet v1.3.0](https://doi.org/10.5281/zenodo.15183272)

Each network had at least five plant species and five bee and hoverfly species combined. In the same survey and year we paired two distinct coordinates with the same focal plant species. Bumblebees were recorded on the plant at P and went unrecorded on it at N. The primary comparisons required at least one other bee or hoverfly on the focal plant at both sites. Of 7,914 annual validation comparisons meeting the focal bumblebee contrast, 1,603 had only bumblebees at P and were excluded from analyses of the remaining visitors. The monthly analyses required both sites to have at least two distinct dates of eligible recording in the same calendar month. This date threshold applies across the site. The held-out-day analysis adds a focal-plant date requirement.

All changes below are N minus P. We calculated them at the plant and site-pair level, averaged pairs within plant and year, plants within survey-year, years within survey and surveys across the cohort. In monthly analyses we also averaged months within plant-year. The 95% intervals are percentiles of 9,999 resamples of linked survey groups formed using publication DOIs and contributor ORCIDs. They condition on the measured plant, survey and site sets. Each monthly cohort is a subset of its annual cohort. The two annual cohorts have separate survey IDs in the same visitation database.

## Visitor composition and richness

For each focal plant we counted hoverfly species H and non-bumblebee bee species O. The fraction H/(H+O) excludes the bumblebees used to define the two sites. We also counted the fraction of H and O visit records attributable to H and the presence of any hoverfly. Each species counted once per focal plant and site-period for the richness analysis.

| Cohort | Comparisons | Plant spp. | Surveys / linked groups | Hoverfly species share change, pp [95% interval] | Hoverfly richness change, species [95% interval] | Other bee richness change, species [95% interval] |
|---|---|---|---|---|---|---|
| Annual validation | 6,311 | 232 | 26 / 12 | 1.46 [−4.06, 7.14] | −0.73 [−1.06, −0.45] | −0.58 [−0.90, −0.33] |
| Same-month validation | 1,265 | 89 | 11 / 8 | 2.07 [−1.75, 6.48] | −0.67 [−1.25, −0.29] | −0.75 [−1.21, −0.38] |
| Separate surveys, annual | 398 | 60 | 12 / 9 | −0.06 [−4.32, 4.69] | −0.50 [−0.89, −0.22] | −2.70 [−6.74, −0.54] |
| Separate surveys, same month | 153 | 46 | 9 / 7 | −3.75 [−14.63, 3.04] | −0.64 [−1.08, −0.33] | −1.04 [−1.70, −0.62] |

In annual validation, H/(H+O) was 49.0% at P and 50.4% at N. The corresponding difference in the proportion of visit records assigned to hoverflies was +2.27 percentage points [−3.28, 8.11]. Focal hoverflies were detected only at N in 11.4% of weighted comparisons and only at P in 19.5%. The resulting change in hoverfly occurrence was −8.11 points [−16.62, −0.15]. Individual one-sided records can therefore occur in either direction. Restricting the annual sample to 1,318 pairs with identical observed H+O species richness gave a share change of −0.18 points [−5.15, 5.34]. With at least two H+O species on each side, annual validation gave a lower hoverfly share at N (−8.85 points [−15.39, −2.41], 2,922 comparisons). The direction of this richer-sample contrast varied among cohorts.

## Equal numbers of focal interaction records

Recording more visits can both increase the chance of a Bombus record and increase the number of recorded hoverfly species. For each pair we subsampled the non-bumblebee records at each site to the smaller of the two focal H+O record counts. For a species with m among n records, the chance it appears in k records drawn uniformly without replacement is 1 − C(n−m,k)/C(n,k). Summing this probability over each guild gives its expected number of species. Means below retain the original plant and survey weights. The mean paired minimum can be smaller than either of the two site means.

| Cohort | Mean non-Bombus records at P / N | Mean paired draw size | Equal-draw hoverfly richness change [95% interval] | Equal-draw other bee richness change [95% interval] |
|---|---|---|---|---|
| Annual validation | 44.1 / 7.7 | 4.76 | −0.020 [−0.071, 0.035] | 0.006 [−0.045, 0.081] |
| Same-month validation | 13.5 / 6.9 | 4.66 | 0.047 [−0.041, 0.161] | −0.067 [−0.100, −0.035] |
| Separate surveys, annual | 38.9 / 16.7 | 12.89 | −0.141 [−0.305, −0.032] | −0.485 [−1.206, −0.001] |
| Separate surveys, same month | 24.1 / 10.2 | 7.64 | −0.153 [−0.436, −0.011] | −0.015 [−0.149, 0.179] |

The annual validation result is compatible with equal hoverfly richness at the observed common record depth. In the separate survey cohort there were fewer recorded hoverfly species at N even at equal depth. Restricting the annual validation calculation to pairs with at least two non-bumblebee records per side gave a residual hoverfly difference of −0.11 species [−0.19, −0.01]. Each sensitivity selects a different collection of comparisons. Record counts reflect both visitor activity and observation. Equalizing counts does not equalize hours or the number of flowers available.

## Change on the same other plant species

For each focal pair we selected other plant species recorded at both sites, retaining plants with at least one H or O visitor per site. Where at least three such plants were available we calculated the changes in hoverfly fraction, richness and occurrence on each of these plants. We subtracted their equally weighted mean change from the focal change before resampling.

| Cohort | Comparisons | Focal minus other-plant change in hoverfly share, pp [95% interval] | Focal minus other-plant change in hoverfly richness, species [95% interval] |
|---|---|---|---|
| Annual validation | 3,837 | −0.95 [−6.64, 6.86] | −0.65 [−0.94, −0.38] |
| Same-month validation | 778 | −1.54 [−6.97, 3.53] | −0.32 [−0.72, −0.00] |
| Separate surveys, annual | 253 | −7.15 [−16.30, 3.25] | −0.51 [−0.88, −0.18] |
| Separate surveys, same month | 78 | −11.76 [−18.93, −1.83] | −0.77 [−1.20, −0.49] |

In the 2,136 annual validation comparisons where both hoverflies and bumblebees were recorded elsewhere on the shared flora at both sites, the adjusted focal hoverfly richness difference was −0.63 species [−1.03, −0.24]. The adjusted change in hoverfly species fraction was still uncertain. The background controls for the other plant identities and local setting. The number of records on each focal plant can still differ.

## Classifying and counting on different observation days

At a plant and site with at least two exact focal observation dates, we sorted dates and allocated alternating dates to two sets. At each pair of sites, one set assigned the P and N orientation from focal bumblebee records. Both sites needed at least one other bee or hoverfly record in the assignment set. We used the other dates to count distinct hoverfly species per observed day, including zero on days when only bees were recorded. We exchanged the roles of the two sets and averaged the usable contrasts within the plant and unordered site pair before applying the same survey weights. Bumblebees could be recorded in the held-out data at either site. These pairs are selected using only the assignment dates for focal status and are not a subset conditioned on the full-period P/N designation.

| Cohort | Held-out comparisons | Plants | Surveys / linked groups | Hoverfly species per held-out day, P / N | Held-out daily richness change [95% interval] | Held-out Bombus detection, P / N |
|---|---|---|---|---|---|---|
| Annual validation | 1,824 | 106 | 19 / 11 | 0.93 / 0.70 | −0.233 [−0.407, −0.112] | 50.0% / 47.6% |
| Same-month validation | 503 | 43 | 7 / 6 | 1.47 / 1.31 | −0.154 [−0.547, 0.180] | 38.8% / 27.2% |
| Separate surveys, annual | 227 | 44 | 9 / 7 | 0.87 / 0.69 | −0.179 [−0.482, −0.004] | 41.4% / 35.1% |
| Separate surveys, same month | 70 | 32 | 8 / 6 | 0.86 / 0.55 | −0.304 [−0.765, −0.025] | 58.8% / 34.7% |

In annual validation, 5,886 plant and site pairs had at least two recorded focal dates at each site. Of these, 1,824 had a usable contrast. Both date splits were usable for 422 pairs and the site classifications reversed for 87 of them. In the 1,824 pairs the average daily hoverfly richness difference was −0.48 species on assignment dates and −0.23 on held-out dates. The paired difference in the chance of any held-out bumblebee detection was −2.37 percentage points [−16.18, 7.54]. In monthly validation, despite an uncertain daily richness contrast, the fraction of held-out days with a hoverfly was 14.3 points higher at N [2.8, 31.4]. Separating dates helps assess the consequences of using a visit to define site status. Flowers with more observations or higher activity can still yield more species on other days. Observation time per focal flower and pollen delivery were unavailable in this analysis.

[Analysis code](../scripts/external_euppollnet_bombus_hoverfly.py) · [Observation-day comparison](../scripts/euppollnet_hoverfly_holdout.py) · [Verified aggregate and reproduction receipt](../results/20261128_external_euppollnet/euppollnet_bombus_hoverfly_verified.json)
