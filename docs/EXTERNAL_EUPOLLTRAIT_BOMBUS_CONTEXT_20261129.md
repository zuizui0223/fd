# Does the local bumblebee community change the visitor-size contrast between floral symmetry classes?

Across European sites, the proportion of bumblebee species recorded on other plants was positively associated with their representation among visitors to the same bilaterally symmetric plant species. The annual analysis gave a 4.93 percentage-point increase in bumblebee representation on the bilateral plant per 10-point increase in surrounding bumblebee representation. The corresponding change in the visitor-size difference between the bilateral and radial plants depended on the sites and background plants available for comparison. [Manuscript](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md#the-local-bumblebee-community-and-the-same-pair-of-flowering-plants)

## Matched geographic comparison

We used the existing exact-name EuPPollNet, EuPollTrait and Wang et al. linkage and the strict floral symmetry classifications. Each observation comprised two distinct sites within the same survey and year, each with records from the same bilaterally symmetric plant and radially symmetric plant of different genera. Both local networks had at least five plant species and five bee species with usable female or worker intertegular distance (ITD), the distance between the wing bases. We retained all recorded focal visitors, including bee species shared across sites. This allows the composition on the same plants to respond to a local community that can include the same bee species at both sites. The previous plant-identity and genus analyses selected visitors turning over between sites and addressed a different question. [Plant matching](EXTERNAL_EUPOLLTRAIT_PLANT_IDENTITY_20261129.md) · [Bee genus decomposition](EXTERNAL_EUPOLLTRAIT_BEE_GENUS_COMPOSITION_20261129.md)

For each site we excluded both focal plants from the background, took the union of bee species recorded on the remaining plants, and calculated the fraction belonging to Bombus. Each site needed at least three other plants carrying trait-linked visitors and at least five distinct bee species on those other plants. A species recorded on several background plants counted once. Species visiting a focal plant could also contribute to the background through a visit to another plant. The predictor measures observed bee species composition. Records of numbers of visitors, plant abundance and site-wide bumblebee abundance do not enter the calculation. A zero is a non-detection in these records.

The primary response was the signed difference between the mean species-level log₂ ITD on the bilateral flower and the corresponding mean on the radial flower. At each site we also recorded the two means and the Bombus fraction among each plant's visitor species. We oriented site differences from lower to higher background Bombus fraction. Focal plants were identical within each comparison, so a change in their species identities cannot produce the site difference. Sampling, phenology, habitat and the identity of other plants can still vary between sites.

For each outcome we formed the paired changes Δx (background fraction) and Δy (outcome) and fitted the through-origin slope to differences. We averaged ΔxΔy and Δx² over site pairs within plant pair and year, then plant pairs within year, years within survey, and surveys with equal weight. The pooled slope is the ratio of these two averages. Within each survey, pairs with larger predictor differences supply more information. Surveys with a larger weighted Δx² also have greater influence on the pooled slope. We therefore report the equal-weight average of the separate survey slopes as a sensitivity. We omitted exactly tied fractions before computing comparative weights. For the monthly analysis we first averaged site pairs within matched recording month, then months within plant pair and year. A site-month required at least two recorded days. Inference resampled whole groups of surveys linked by DOI or collaborator ORCID 9,999 times and recomputed the appropriate ratio or mean. The intervals condition on recorded plants and sites.

## Changes per ten percentage points of background Bombus representation

| Cohort | Comparisons | Surveys / linked groups | Change in Bombus fraction on bilateral plants, percentage points [95% interval] | Change in bilateral plant visitors' mean log₂ ITD | Change in bilateral minus radial mean log₂ ITD |
|---|---:|---:|---:|---:|---:|
| Annual validation | 7,482 | 24 / 13 | +4.93 [2.88, 7.51] | +0.037 [0.016, 0.067] | +0.075 [−0.014, 0.182] |
| Same-month validation | 1,465 | 11 / 7 | +4.01 [1.61, 11.26] | +0.031 [−0.015, 0.163] | −0.035 [−0.080, 0.093] |
| Separate discovery surveys | 531 | 11 / 8 | +5.77 [−0.41, 16.56] | +0.058 [−0.086, 0.258] | +0.152 [−0.058, 0.386] |

Annual validation included 8,127 two-site comparisons with the required focal pair. Of these, 8,029 met the background requirements and 547 had tied background fractions. The 7,482 informative comparisons covered 1,140 plant species pairs and 2,260 distinct survey–year–site pairs. The largest linked group contributed 20.4% of the denominator. Giving each survey's own slope equal weight yielded +4.96 [2.74, 8.79] percentage points for bumblebee representation on bilateral plants. Individual survey slopes for the size gap were positive in 14 of 24 surveys. Their equal-weight mean was 0.013 [−0.026, 0.080] per 10-point increase. The discovery cohort uses distinct study IDs from the same database. The monthly sample reuses annual records and one linked group supplied 59.5% of its slope denominator.

In the annual data, the 0.037 increase on bilateral flowers corresponds to a 2.6% [1.1%, 4.8%] increase in geometric mean ITD. The radial-plant estimate was −0.038 [−0.138, 0.039] log₂ ITD. A positive estimate for one class alone does not establish that its response exceeds the other class's response. The primary paired difference of 0.075 corresponds to a 5.4% change [−0.9%, 13.4%] in the ratio of bilateral to radial geometric mean ITD.

## How much does the background definition matter?

| Annual comparison | Quartets | Surveys / groups | Change in bilateral minus radial log₂ ITD per 10-point increase |
|---|---:|---:|---:|
| All other recorded plant species, ≥5 background bee species per site | 7,482 | 24 / 13 | +0.075 [−0.014, 0.182] |
| Exactly the same other plant species at both sites, ≥3 shared plants and ≥5 background bee species per site | 5,433 | 20 / 12 | +0.059 [0.004, 0.140] |
| All other plants, each site with ≥10 background bee species | 6,347 | 19 / 12 | +0.016 [−0.031, 0.086] |
| All other plants, site background bee richness within a factor of 1.5 | 4,821 | 24 / 13 | +0.106 [0.001, 0.206] |

For the identical-plant comparison the background was the union of bee species visiting the intersection of the other-plant lists. This holds the taxonomic composition of the background plant list constant within a comparison. In same-month validation the estimate on this definition was +0.028 [−0.020, 0.087] across six groups. In discovery it was +0.272 [0.068, 0.538] across eight groups and 206 comparisons. These are sensitivity results on restricted samples.

We next restricted both annual background definitions to the exact same 5,292 quartets with nonzero contrasts under both. The slope was +0.070 using all other plants and +0.057 using only shared other plants. Their paired difference (shared minus all) was −0.013 [−0.060, 0.017]. The site with the higher background fraction switched in 1,037 comparisons. The shared-background sample therefore changes both the plant frame and the comparisons available. Its narrower positive interval cannot be attributed solely to fixing the background flora.

With ≥10 background bee species, the geometric mean ITD increased on both plants. The bilateral estimate was +0.049 [0.011, 0.110] and the radial estimate +0.034 [0.010, 0.060] log₂ ITD. In the 4,276 annual quartets where non-Bombus bees remained on all four focal rosters, the original size-gap slope was +0.043 [−0.015, 0.104]. Recalculating focal ITD with non-Bombus bees alone, at the same sites and with the original background, gave +0.015 [−0.016, 0.063].

## Binary background non-detection check

In this comparison, one site had zero recorded Bombus species on the background plants and its partner had at least one. We measured the mean site difference directly. These estimates are on the scale of the full detection switch, and the mean predictor difference varied across cohorts.

| Cohort | Comparisons | Surveys / linked groups | Mean background contrast, percentage points | Difference in bilateral minus radial log₂ ITD [95% interval] |
|---|---:|---:|---:|---:|
| Annual validation | 917 | 9 / 8 | 25.4 | +0.329 [0.110, 0.604] |
| Same-month validation | 322 | 4 / 3 | 31.6 | +0.024 [−0.069, 0.277] |
| Discovery | 245 | 7 / 5 | 7.6 | −0.024 [−0.095, 0.078] |

The annual binary contrast uses substantially fewer survey groups than the primary gradient. The monthly and discovery results do not show a clear replication of the annual binary contrast. Actual local loss of a pollinator, subsequent behavioural change and consequences for pollen transfer would require separate evidence.

[EuPPollNet v1.3.0](https://doi.org/10.5281/zenodo.15183272) · [EuPollTrait](https://doi.org/10.5281/zenodo.18032357) · [Wang et al. symmetry data](https://doi.org/10.5061/dryad.ghx3ffbrh) · [Analysis code](../scripts/external_eupolltrait_bombus_context.py) · [Verified aggregate output](../results/20261128_external_euppollnet/eupolltrait_bombus_context_verified.json)
