# Covariation of bee size similarity across European surveys

## Survey-level question

Do surveys with stronger clustering of bee body sizes on a plant species at a single site also show greater similarity in the sizes of visitors replacing one another between sites? This exploratory comparison follows inspection of the published survey sign counts and scatter plot. The two inputs are previously estimated annual gains in mean absolute log₂ intertegular-distance difference, each defined as the fixed-margin randomized expectation minus the observed distance. Positive values correspond to closer visitor sizes. [Survey-level estimates](../results/20261128_external_euppollnet/eupolltrait_study_recurrence_verified.json)

## Paired analysis

Retain the 29 validation study IDs with both estimates. Give each study equal weight and compute Spearman’s rank correlation with midranks for ties. To account for linked studies, draw whole DOI/ORCID groups with replacement 4,999 times, retain all studies in each sampled group with its multiplicity, and recompute the ranks. Report a percentile 95% interval, the range after deleting one group at a time, and a descriptive rank correlation of the 14 paired group means. The intervals describe variation across the observed survey groups, conditional on the estimated gains.

## Sensitivity to shared sites

Reconstruct both endpoints from the pinned publisher files. Verify each of the 62 previously estimated survey gains to absolute tolerance 1e-12, its number of retained records and the full survey roster. Group records at the same published coordinates within a study together across years. In each of 100 seeded partitions, distribute the coordinates of each study between two halves whose sizes differ by at most one. For one orientation, calculate the between-site gain using only site pairs wholly in the first half and the within-site gain using only plant records in the second. Reverse the assignments for the other orientation. Check that the two calculations have no common coordinate within the study. Retain the original local network randomizations. Each estimate averages records within plant and year, plants within year and years within study.

Compute one correlation per orientation using the studies with both estimates in that orientation. Report their equally weighted mean. The 10th to 90th percentiles summarize variability with site assignment. For the 95% interval, resample whole study groups using the same group draws across all 200 orientations, rerank within each orientation, average and take percentiles. Record the study counts, group counts and valid resamples. Recalculate the unrestricted correlation for each orientation’s eligible study IDs to describe changes in coverage. Dividing the sites reduces sample sizes and can change which plants, years and surveys contribute. The split retains common trait measurements, species pools, survey protocols and potentially nearby sites.

## Sensitivity to the size-distance scale

Surveys with different bee assemblages can have different expected pairwise distances. As an additional exploratory diagnostic, divide each survey’s gain by its own corresponding null mean. Repeat the rank comparisons for these proportional gains, recomputing both numerator and denominator from the same records and with the same weights in each split. This is the ratio of weighted means. A zero denominator gives a missing proportional value. Also report the association between the two unscaled null means. The two scales address absolute and proportional clustering respectively.
