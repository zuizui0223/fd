# Recurrence of bee size similarity among European surveys

## Question and scope

In how many of the validation surveys were (i) different bee species visiting the same plant species at different sites and (ii) bee species visiting it locally more similar in size than expected from the randomized networks? This is a descriptive follow-up to two previously estimated mean effects. It uses the same EuPPollNet v1.3.0 interactions and EuPollTrait species-level female or worker intertegular distances (ITD).

## Units and weighting

Retain all 34 validation candidate study IDs in the accounting. Apply each published endpoint to the full validation cohort with its original species matching, random seed, 399 fixed-margin draws and plant-name filter. For the comparison between sites, require the observed number of shared visitor species and compare opposite sites' exclusive visitors. For the within-site comparison, take distinct species pairs visiting the same plant. Average observations within each plant species, study and year, then weight plants equally within years and years equally within studies.

Check each endpoint's pooled observed distance, null distance and difference against its archived values to an absolute tolerance of 1e-10. Check counts of observations, sites or site pairs, focal species and contributing studies. Record a missing endpoint explicitly. Count values within 1e-12 of zero as ties to accommodate floating-point arithmetic.

## Reporting

Show the marginal direction counts and range for each endpoint, then cross-tabulate the signs for study IDs where both are estimable. A positive estimate means the null mean distance exceeded the observed mean distance. The contributing plants, sites and years may differ between the two endpoints even within one survey. Also compute the two means among the same matched study IDs within each DOI/ORCID-linked group, giving each study equal weight within its group. Count each group once. Release the per-study estimates and support counts along with the totals. Signs describe the point estimates of these sampled surveys. Individual-study significance, an independent-trials probability and extrapolation to the frequency of this pattern across Europe require additional assumptions.

[Between-site validation](EXTERNAL_EUPOLLTRAIT_DISJOINT_VALIDATION_20261128.md) · [Within-site validation](EXTERNAL_EUPOLLTRAIT_LOCAL_DISPERSION_20261129.md)

## Observed directions in validation

| Direction of the within-site estimate | Between-site positive | Between-site negative | Total |
|---|---:|---:|---:|
| Positive | 21 | 4 | 25 |
| Negative | 3 | 1 | 4 |
| Total | 24 | 5 | 29 |

Within-site estimates were positive in 29 of 33 contributing study IDs. The four extra studies with only a within-site estimate were all positive. One of the 34 candidate studies contributed to neither endpoint. The median gains over each endpoint's full support were 0.104460 within sites and 0.091316 between sites. There were no ties. With each linked group counted once and the same studies entering both group means, 11 of 14 groups were positive for both, two were positive only within sites and one was negative for both. Estimates close to zero retain their numerical sign. These counts describe direction and give no survey-specific confidence level.

The estimator recovered the 19,618 between-site records and 4,390 within-site records and the original cohort gains to numerical precision. A separate calculation from the original plant, year and study records reproduced the per-study gains. The published leave-one-study extrema also recover the observed study ranges by the identity `g_i = n × mean − (n − 1) × mean_without_i`. The archived aggregate contains only survey-level summaries and source checksums. [Full estimates and verification information](../results/20261128_external_euppollnet/eupolltrait_study_recurrence_verified.json) · [Paired plot](../results/20261128_external_euppollnet/bee_size_study_recurrence.svg) · [Manuscript](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md)

The downloaded result archive matched the published SHA-256, and its JSON member matched the full job log. [Verified empirical run](https://github.com/zuizui0223/fd/actions/runs/46232096238/job/141249941073)
