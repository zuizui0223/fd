# Floral symmetry and the body size of bees recorded on co-occurring plants

In the annual European validation data, the bees recorded on bilaterally symmetric flowers had a 36.9% larger geometric mean intertegular distance (ITD) than those on radially symmetric flowers at the same two sites. An additional comparison asked whether knowing a plant's identity helped to match visitor size distributions across the sites. The improvement was larger when the comparison plant had the other symmetry type. Only the directional body-size difference persisted clearly in the smaller same-month sample. Both comparisons are exploratory follow-ups to the earlier plant-genus result. [Plant-identity analysis](EXTERNAL_EUPOLLTRAIT_PLANT_IDENTITY_20261129.md) · [Manuscript and figure](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md#floral-symmetry-and-the-size-of-visiting-bees)

## Which plants and bees were comparable?

We linked EuPPollNet v1.3.0 records to EuPollTrait female or worker bee ITD and Wang et al.'s species-level floral symmetry labels. Wang et al. compiled information from floras and trait databases and flagged the handling of four families. We used the updated 279,877-row table, matching scientific binomials under the existing exact-name rules. The strict analysis omitted species with a Note1 annotation, conflicting states or families, missing family, and members of Asteraceae, Apiaceae, Brassicaceae and Poaceae. A blank Note1 indicates the field was empty. The source does not authenticate a direct field observation of symmetry for each matched species. We also examined the broader publisher labels. [EuPPollNet](https://doi.org/10.5281/zenodo.15183272) · [EuPollTrait](https://doi.org/10.5281/zenodo.18032357) · [Wang et al.](https://doi.org/10.1126/sciadv.adg2555) · [Floral symmetry data](https://doi.org/10.5061/dryad.ghx3ffbrh)

A comparison comprises two different-genus plants recorded at both of two sites within the same survey and year. If a bee species visited either of those plants at both sites, we removed it from all four visitor sets. Each set had to retain at least one observed bee species. Each retained species had equal weight within its set, regardless of the number of records. Each local network had at least five plants and five trait-linked bee species. For the monthly comparison each site had to contribute visits on at least two recorded days that month. Plant and bee names refer to the identities available in the respective sources.

Of the 397 plants in the earlier 23,633 annual validation comparisons, 219 had a strict symmetry label. Both plants had labels in 5,976 comparisons. After requiring different genera, 5,585 comparisons remained across 209 plant species, including 107 radial and 102 bilateral species in 109 genera and 45 families. There were 2,964 opposite-symmetry comparisons and 2,621 same-symmetry comparisons. The sampled carriers included two genera and eight families that contained both symmetry states. The sites with adequate overlap were much fewer for a comparison holding family constant.

## Two estimates

**Improvement in the cross-site match.** We measured mean absolute differences in species-level log₂ ITD between visitor sets across sites. The matching gain equals the mean distance after switching the two plant labels at one site minus the mean distance under the observed plant matches. We fixed the focal plant, both sites, survey and year. Among other-genus alternatives, we averaged the gain separately for alternatives with the focal plant's symmetry and alternatives with the opposite symmetry. Only contexts with both types contributed. We averaged site pairs within focal plant and year, then focal plants within year, years within survey and surveys overall with equal weights at each step. The monthly version additionally fixed the recorded calendar month and averaged months within focal plant and year. The different alternatives can leave different bee sets after the turnover filter.

| Strict comparison | Matched focal contexts | Surveys / linked groups | Gain, same symmetry | Gain, opposite symmetry | Paired increase [95% interval] |
|---|---:|---:|---:|---:|---:|
| Annual validation | 1,613 | 20 / 12 | 0.054 | 0.200 | 0.146 [0.037, 0.239] |
| Same-month validation | 256 | 9 / 8 | 0.138 | 0.143 | 0.005 [−0.174, 0.158] |
| Annual discovery | 77 | 9 / 7 | 0.044 | 0.117 | 0.073 [−0.097, 0.271] |

The annual validation comparison covered 154 focal species in 90 genera and 590 survey–year–site pairs. Fifteen of 20 surveys had a positive contrast, four a negative contrast and one a tie. Dropping each linked survey group in turn yielded 0.109 to 0.163. Dropping every occurrence of one plant family at a time and rematching the contexts gave 0.115 to 0.187 over 45 deletions. The broader publisher labels gave 0.103 [0.018, 0.221] over 5,709 contexts in 23 surveys and 13 linked groups.

**Direction of the body-size difference.** In each opposite-symmetry quartet, we separately averaged species-level log₂ ITD for each plant at each site, then took bilateral minus radial at each site and averaged the two differences. We equally weighted site pairs within plant pair and year, plant pairs within year, years within survey, and surveys overall. The monthly analysis first averaged site pairs within month, then months within plant pair and year. For the percent difference in geometric mean ITD we transformed the aggregate signed difference and both interval limits by `100 × (2^Δ − 1)`, where Δ is the signed log₂ contrast. This percent describes the linear ITD measure and each recorded species counts equally within its visitor set.

| Strict opposite-symmetry pairs | Quartets | Plant species pairs | Surveys / linked groups | Bilateral minus radial, log₂ ITD | Difference in geometric mean ITD [95% interval] |
|---|---:|---:|---:|---:|---:|
| Annual validation | 2,964 | 646 | 21 / 13 | 0.454 | 36.9% [20.4%, 51.8%] |
| Same-month validation | 510 | 142 | 10 / 8 | 0.459 | 37.5% [17.9%, 60.6%] |
| Annual discovery | 218 | 67 | 12 / 9 | 0.207 | 15.5% [−7.6%, 43.1%] |

Eighteen of the 21 annual validation surveys and nine of the ten same-month surveys had a positive directional contrast. The annual estimate after deleting each linked survey group in turn ranged from 0.371 to 0.486 log₂ ITD. The annual discovery interval allows either direction. Discovery and validation use disjoint survey IDs drawn from the same interaction database. Monthly validation reuses records in the annual cohort.

## Calendar and plant-family checks

The matching gain depends on the plants and sites available for comparison. We fixed the comparison plants, two sites, survey, year and monthly weights to the 204 focal contexts eligible under both annual and monthly definitions. The between-symmetry difference in matching gain was −0.010 using annual visitor sets and −0.006 using monthly visitor sets. Annual minus monthly was −0.004 [−0.052, 0.039] across nine surveys in eight groups. Annual differences were already small in this subset. The broader annual estimate and the same-month estimate therefore cannot identify a seasonal mechanism.

Requiring every alternative to belong to a different family from its focal plant gave a paired increase of 0.145 [0.046, 0.245] in 1,275 contexts across 12 linked groups. Fixing the family of the alternatives themselves left only seven contexts in three groups. Their estimate of 0.133 had an interval from −0.435 to 0.680. For the directional comparison, only four of the 2,964 annual opposite-symmetry quartets paired two plants from the same family, representing three plant species pairs and two surveys. The available data associate floral symmetry classes with the size of observed visitors. Effects of symmetry, shared lineage, flower depth, rewards and other correlated differences remain unresolved. The records also lack individual visitor measurements and a direct measure of pollen transfer.

## Uncertainty and reproduction

All intervals are 2.5th and 97.5th percentiles from 9,999 bootstrap draws of whole survey groups linked via DOI or validated contributor ORCID, retaining all their surveys and fixed plant and site records. They characterize variation across sampled survey groups conditional on the plants. The same-month and discovery comparisons each use fewer than ten such groups. Code, source checksums and aggregate outputs are available with the analysis. The plot accepts the raw analysis JSON or its verification receipt.

[Analysis code](../scripts/external_eupolltrait_floral_symmetry.py) · [Plot code](../scripts/plot_eupolltrait_floral_symmetry.py) · [Verified output](../results/20261128_external_euppollnet/eupolltrait_floral_symmetry_verified.json) · [Figure](../results/20261128_external_euppollnet/bee_size_floral_symmetry.svg)
