# Which bees account for the visitor-size difference between floral symmetry classes?

Among the European validation surveys, bees recorded on bilateral flowers had a 36.9% larger geometric mean intertegular distance (ITD) than bees on radial flowers at the same sites. This follow-up asked how much of the signed difference could be recovered from the identities of the visiting bee genera. Replacing every species' log₂ ITD with its bee genus mean reproduced the annual contrast. Bumblebees accounted for part of this pattern. It also persisted among other bee genera, especially through greater representation of small-bodied Lasioglossum on radial flowers. [Previous floral comparison](EXTERNAL_EUPOLLTRAIT_FLORAL_SYMMETRY_20261129.md) · [Manuscript](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md#visitor-genus-composition-accounted-for-the-size-difference-between-floral-symmetry-classes)

## Species and comparisons

We retained the previous analysis's exact set of strictly classified opposite-symmetry plant pairs from different genera. Both plants were observed at both sites in a survey and year. We removed bees occurring on either plant at both sites, then required all four visitor sets to contain at least one species. A bee could visit both plants at one site. The result describes the composition of the recorded visitor species after this turnover filter. Binary presence gives every species equal weight within a plant and site, even if visit counts differ. We used a species' published adult female or worker ITD as in the earlier analysis.

For each quartet we calculated bilateral minus radial mean log₂ ITD within each site, then averaged the two differences. We equally weighted site pairs within each plant pair and year, plant pairs within year, years within survey and surveys overall. Monthly analysis additionally required the same recorded month and at least two recording days per site-month, and equally weighted months within plant pair and year. We resampled whole groups of surveys linked by DOI or contributor ORCID 9,999 times, carrying all surveys in a sampled group into a draw. The percentile intervals condition on the observed plants, bee rosters and reference means. The same-month cohort is a subset of the annual validation observations, and the discovery cohort has separate study IDs in the same database. [EuPPollNet](https://doi.org/10.5281/zenodo.15183272) · [EuPollTrait](https://doi.org/10.5281/zenodo.18032357) · [Floral symmetry archive](https://doi.org/10.5061/dryad.ghx3ffbrh)

## Partition on the full set of quartets

For the genus composition component, each bee species retained its observed plant and site membership, and its size was set to the mean log₂ ITD of all observed species in its genus across the entire annual source cohort before restricting to the classified plants. The difference between the original contrast and this genus-only contrast equals the contrast of species' deviations from their reference genus mean. This is an additive partition of a mean difference on the log₂ scale. Its components can have either sign and can exceed the original contrast. It does not estimate variance explained. Monthly validation uses the same genus means as annual validation.

| Cohort | Quartets | Surveys / linked groups | Observed size difference [95% interval] | Genus composition [95% interval] | Within-genus remainder [95% interval] |
|---|---:|---:|---:|---:|---:|
| Annual validation | 2,964 | 21 / 13 | 0.454 [0.268, 0.602] | 0.459 [0.286, 0.594] | −0.005 [−0.046, 0.029] |
| Same-month validation | 510 | 10 / 8 | 0.459 [0.237, 0.684] | 0.476 [0.280, 0.673] | −0.017 [−0.105, 0.045] |
| Annual discovery | 218 | 12 / 9 | 0.207 [−0.114, 0.517] | 0.231 [−0.036, 0.531] | −0.024 [−0.117, 0.048] |

Annual validation reference means used 501 bee species in 52 genera, including 39 Bombus species. Replacing these references with genus means calculated from all 1,754 bee species with usable source ITD gave an annual genus composition contrast of 0.467 [0.293, 0.602] and a within-genus remainder of −0.013 [−0.055, 0.023]. The discovery and same-month intervals are based on fewer than ten survey groups.

## Bombus and the contribution of other genera

Bombus represented 52.5% of species per bilateral roster and 28.5% per radial roster after hierarchical averaging. The paired difference was 24.0 percentage points [10.3, 34.6]. The cohort mean log₂ ITD was 2.130 for Bombus and 1.003 for other species. Replacing the individual size of every species by its Bombus or non-Bombus mean recovers 0.270 [0.116, 0.390] of the signed contrast. Differences among the remaining genus means add 0.189 [0.144, 0.232]. The ratio of the binary component to the full genus component was 58.9% [38.7%, 67.8%], with paired group resampling for numerator and denominator. The denominator was positive in all 9,999 draws. This fraction uses the specified two-category reference sizes and the observed plant–bee memberships.

We next removed Bombus from all four visitor sets of each original quartet and kept only quartets that still contained a bee in each set. We compared the original and recalculated contrasts on those exact quartets using the same weights. The plant and site identities are held fixed, and the remaining species' shares sum to one in each roster. This exercise describes the composition of the retained records. A field loss of bumblebees could alter visits by the remaining species.

| Cohort after requiring four nonempty rosters | Quartets | Surveys / linked groups | Original contrast | After removing Bombus [95% interval] | Paired decrease [95% interval] |
|---|---:|---:|---:|---:|---:|
| Annual validation | 1,628 | 16 / 10 | 0.465 | 0.350 [0.275, 0.421] | 0.115 [0.076, 0.158] |
| Same-month validation | 299 | 8 / 7 | 0.348 | 0.256 [0.120, 0.367] | 0.093 [0.040, 0.158] |
| Annual discovery | 146 | 8 / 6 | 0.236 | 0.174 [−0.263, 0.479] | 0.062 [0.004, 0.160] |

Removing Bombus left at least one roster empty in 1,336 of 2,964 annual validation quartets. Of the 1,628 retained quartets, 1,083 originally contained Bombus and 545 had no Bombus record after the initial turnover filter. The original difference on this subset was 38.0% in geometric mean ITD. After removing Bombus it was 27.5% [21.0%, 33.9%], positive in all 16 surveys. The 58.9% fraction describes the size-reference partition across all 2,964 quartets. The decrease from 38.0% to 27.5% describes removal and renormalization of visitor sets in the 1,628 quartets that survived it. On this subset the other genera reproduced 0.320 [0.256, 0.378] of the remaining 0.350 difference, leaving 0.030 [−0.046, 0.090] in species deviations within genera.

To locate the non-Bombus contributions we multiplied each genus' bilateral-minus-radial species fraction by its reference log₂ ITD relative to the mean across all non-Bombus species in the validation cohort. Absent genera contributed zero. With this common centre, all genus contributions sum to the 0.320 component. The rankings below are descriptive and depend on the centre. All contributing genera are included in the verified output.

| Largest positive contributions after Bombus exclusion | Bilateral roster share | Radial roster share | Contribution (log₂ ITD) |
|---|---:|---:|---:|
| Lasioglossum | 23.8% | 46.5% | +0.114 |
| Apis | 13.7% | 4.8% | +0.053 |
| Chelostoma | 0.3% | 7.3% | +0.045 |
| Megachile | 7.3% | 1.1% | +0.042 |
| Eucera | 3.5% | 0.5% | +0.023 |

## What happened when the same bee genus visited both flowers?

A direct same-genus comparison is possible when both plants at a site have at least one bee genus in common. We averaged the bilateral-minus-radial species mean within each such genus and gave all shared genera equal weight at that site. Both sites needed at least one shared genus, which could differ between sites. We then applied the same hierarchical weights as above. This comparison uses observed local species and requires no genus-size reference.

In the 611 eligible annual quartets (206 plant pairs, 18 surveys and 12 linked groups), the original ITD difference was 8.9% [2.8%, 14.8%]. With bee genera matched locally, it was 0.4% [−2.5%, 3.4%]. Some common genera had identical species on both plants at a site, producing an exact zero. Restricting each site to shared genera with different species memberships retained 297 quartets, 17 surveys and 11 groups, and yielded 0.9% [−3.0%, 6.1%]. These estimates characterize the plants and sites that permitted a direct within-genus comparison.

Across the sampled European surveys, the classes of flowers differed mainly in which bee genera were represented. Relatively more Bombus species on bilateral flowers and relatively more small-bodied Lasioglossum on radial flowers both contributed. Plant lineage, floral depth, reward, habitat and observation protocol can covary with symmetry. Only three opposite-symmetry plant pairs in the original strict annual analysis had both plants in the same family. The data record visitation. Testing effects on pollen transfer requires an independent outcome. [Plant-family comparison](EXTERNAL_EUPOLLTRAIT_FLORAL_SYMMETRY_20261129.md#calendar-and-plant-family-checks)

[Analysis](../scripts/external_eupolltrait_bee_genus_composition.py) · [Verified output](../results/20261128_external_euppollnet/eupolltrait_bee_genus_composition_verified.json) · [Figure](../results/20261128_external_euppollnet/bee_size_genus_composition.svg) · [Plotting code](../scripts/plot_eupolltrait_bee_genus_composition.py)
