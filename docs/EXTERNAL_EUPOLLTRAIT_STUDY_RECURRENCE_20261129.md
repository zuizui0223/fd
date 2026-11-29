# Recurrence of bee size similarity among European surveys

## Question and scope

In how many of the validation surveys were (i) different bee species visiting the same plant species at different sites and (ii) bee species visiting it locally more similar in size than expected from the randomized networks? This is a descriptive follow-up to two previously estimated mean effects. It uses the same EuPPollNet v1.3.0 interactions and EuPollTrait species-level female or worker intertegular distances (ITD).

## Units and weighting

Retain all 34 validation candidate study IDs in the accounting. Apply each published endpoint to the full validation cohort with its original species matching, random seed, 399 fixed-margin draws and plant-name filter. For the comparison between sites, require the observed number of shared visitor species and compare opposite sites' exclusive visitors. For the within-site comparison, take distinct species pairs visiting the same plant. Average observations within each plant species, study and year, then weight plants equally within years and years equally within studies.

Check each endpoint's pooled observed distance, null distance and difference against its archived values to an absolute tolerance of 1e-10. Check counts of observations, sites or site pairs, focal species and contributing studies. Record a missing endpoint explicitly. Count values within 1e-12 of zero as ties to accommodate floating-point arithmetic.

## Reporting

Show the marginal direction counts and range for each endpoint, then cross-tabulate the signs for study IDs where both are estimable. A positive estimate means the null mean distance exceeded the observed mean distance. The contributing plants, sites and years may differ between the two endpoints even within one survey. Also compute the two means among the same matched study IDs within each DOI/ORCID-linked group, giving each study equal weight within its group. Count each group once. Release the per-study estimates and support counts along with the totals. Signs describe the point estimates of these sampled surveys. Individual-study significance, an independent-trials probability and extrapolation to the frequency of this pattern across Europe require additional assumptions.

[Between-site validation](EXTERNAL_EUPOLLTRAIT_DISJOINT_VALIDATION_20261128.md) · [Within-site validation](EXTERNAL_EUPOLLTRAIT_LOCAL_DISPERSION_20261129.md)
