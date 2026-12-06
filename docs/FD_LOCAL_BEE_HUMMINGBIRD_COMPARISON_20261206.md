# Local bee and hummingbird morphology: comparison of archived endpoints

6 December 2026. Manuscript-ready supporting material prepared from previously archived aggregate results. No successful biological analysis was rerun, no raw source was reconstructed, and no new hummingbird genus-conditioned estimate was calculated.

## Integrated placement in the current paper

This comparison is now incorporated into the v0.18 manuscript in [PR143](https://github.com/zuizui0223/fd/pull/143), at commit [823920a93854bc563d8090fadd96fbe2436ac9f1](https://github.com/zuizui0223/fd/commit/823920a93854bc563d8090fadd96fbe2436ac9f1). The integrated paper retains resource-link coverage as its main question; the local morphology comparison supplies supporting context.

The final placement is **Supporting Information S14 and Table S10A–C**. The earlier provisional “Table S14” label referred to the supplementary section count and has been corrected to the separate table numbering. The canonical and package manuscript copies, editable Word, 18-page review PDF, supporting-material builder input and generated SI were synchronized.

- Methods: “Retained geographic and network diagnostics”.
- Results: “Earlier local diagnostics constrain the functional interpretation”.
- Discussion: “Recorded alternatives remain distinct from functional compensation”.
- Supporting information: “S14. Local morphological concentration and visitor-genus expectations”.

[Integrated supporting information](https://github.com/zuizui0223/fd/blob/823920a93854bc563d8090fadd96fbe2436ac9f1/docs/manuscript_v0_18_20261206/FD_AG_supporting_information_v0_18.md) and [integration record](https://github.com/zuizui0223/fd/blob/823920a93854bc563d8090fadd96fbe2436ac9f1/docs/manuscript_v0_18_20261206/audit/local_morphology_integration.json) retain the distinct uncertainty structures and source identities. No successful analysis or original-source acquisition was rerun. Hummingbird genus-conditioned quantities remain unestimated.

## Supplementary Table S10, integrated in S14

**Local morphological concentration and its visitor-genus expectation.** Positive raw gain is the degree-reference mean distance minus the observed mean distance among distinct visitor species recorded on a focal plant. Distances are mean absolute differences in log2 morphology: bee intertegular distance (ITD) or hummingbird bill length. Full-precision estimates and source paths are supplied in the [machine-readable table](../results/20261206_external_hummingbird_visitor_genus/local_bee_hummingbird_saved_aggregate_comparison.csv).

### A. Contributing sample

| Panel | Plant–site records | Contributing site/network units | Studies/reference labels | Source components | Plant species | Plant genera |
|---|---:|---:|---:|---:|---:|---:|
| Bee, full validation | 4,390 | 630 | 33 | 15 | 571 | 285 |
| Bee, discovery-linked source components excluded | 3,405 | 461 | 26 | 13 | 525 | 270 |
| Hummingbird, original local benchmark | 946 | 70 | 36 | 36 | 639 | 259 |

### B. Recorded distances and raw gain

| Panel | Observed distance | Degree-reference distance | Raw gain | 95% source-component × plant-genus bootstrap interval |
|---|---:|---:|---:|---|
| Bee, full validation | 0.48665 | 0.61898 | 0.13234 | [0.06192, 0.20374] |
| Bee, source exclusion | 0.48048 | 0.59202 | 0.11153 | [0.04392, 0.19312] |
| Hummingbird | 0.49997 | 0.56305 | 0.06308 | [0.02362, 0.10653] |

### C. Visitor-genus expectation and descriptive remainder

| Panel | Genus-expected gain | Genus expectation / raw gain | Residual gain | 95% study × plant-genus bootstrap interval for residual |
|---|---:|---:|---:|---|
| Bee, full validation | 0.11410 | 86.2% | 0.01824 | [0.00127, 0.03507] |
| Bee, source exclusion | 0.09446 | 84.7% | 0.01707 | [−0.00268, 0.03537] |
| Hummingbird | Not estimated | Not estimated | Not estimated | Not estimated |

**Table notes**

1. The ratio in panel C is arithmetic accounting of a signed distance contrast. It is not explained variance, a causal phylogenetic contribution, or the percentage of pollination function attributable to a genus. The previously reported 93.4% belongs to the distinct bee cross-site reciprocal endpoint and is not a value for this local comparison.
2. Raw-gain intervals in panel B use source-component × plant-genus bootstrap resampling. The archived bee residual intervals in panel C instead use study × plant-genus resampling and are descriptive. Each reported interval uses 9,999 valid bootstrap draws. Source-component residual intervals and intervals for the genus-expected gain are not available in these archived results.
3. Source-component definitions are source-specific: bee studies are linked through shared DOI or valid ORCID provenance; the hummingbird frame uses original source-reference labels and exact recorded coordinates. These counts do not establish identical definitions of independent biological replication across the two animal groups.
4. The archived bee local analysis uses an exact trait-label expectation within visitor genera nested in families. The strict sensitivity subsets the original validation rows and retains their original genus-reference expectations; it does not refit the reference distribution. It did **not** run the coherent global species-label permutation test proposed for the new hummingbird diagnostic. No comparable permutation P values are supplied or inferred from bootstrap intervals.
5. The strict bee row is a subset sensitivity analysis, not independent replication. Its residual point estimate is close to the full-sample value, but its interval spans zero. That change in interval support is not evidence that the residual itself disappeared or that the two estimates differ.
6. Hummingbird genus-conditioned quantities remain unestimated because the original pinned files could not be reacquired. These missing entries are not zero effects, nonsignificant findings or failed biological-support gates. The planned conditional test must retain its original support requirements.
7. Visitor species counts are deliberately omitted: the archived trait-frame counts (501 bees and 180 hummingbird carriers) are not documented as the final unique visitor counts in the contributing rows, and the strict bee count is not saved.
8. Differences in traits, source frames and residual inference prevent treating this table as a matched statistical test of a bird–bee difference. Neither endpoint directly measures bill–corolla matching, adaptive partner choice, effective pollen transfer or compensation.

## Manuscript-ready Results

Species recorded on the same plant within a network had smaller morphological distances than expected under the original degree-preserving references. In the European bee validation sample (630 webs; 4,390 plant–site records), the reference-minus-observed gain in mean absolute log2 intertegular-distance difference was 0.13234. The within-visitor-genus label expectation reproduced 0.11410, or 86.2% of that signed gain, leaving a descriptive residual of 0.01824 (95% study × plant-genus bootstrap interval 0.00127–0.03507). Excluding discovery-linked source components retained a residual of 0.01707, but its interval included zero (−0.00268 to 0.03537). In 70 hummingbird networks (946 plant–network records), observed and reference mean log2 bill-length distances were 0.49997 and 0.56305: gain 0.06308 (95% component × plant-genus interval 0.02362–0.10653), an 11.2% reduction. The bird-genus expectation and residual remain unestimated because the original pinned source files could not be reacquired; the conditional analysis did not run.

## Manuscript-ready Discussion

These results distinguish local morphological concentration from evidence beyond a specified taxonomic reference. For bees, genus-conditioned labels reproduce most of the signed gain arithmetically. The residual point estimate changes little under discovery-linked source exclusion, while its descriptive interval becomes compatible with zero. This accounting does not quantify variance explained or identify a causal phylogenetic contribution. Hummingbirds currently provide an unconditioned local benchmark; whether their morphology contains additional information beyond genus remains unresolved. Different traits, source frames and uncertainty structures also prevent treating these estimates as a matched comparison of animal groups. Neither endpoint directly measures bill–corolla matching, adaptive partner choice, effective pollination or compensation after species loss. Morphological concentration and its genus-conditioned remainder therefore require separate interpretation.

## Exact data lineage

All biological values in this table come from commit **9df4a26a475a5e4be833bc6633346dd6242a894c**:

- [Bee local-dispersion receipt](https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261128_external_euppollnet/eupolltrait_local_dispersion_verified.json): full panel at `$.result.primary_validation`; strict panel at `$.result.descriptive_discovery_component_disjoint`.
- [Hummingbird local-bill receipt](https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261201_external_hummingbird/local_bill_from_verified_job_log.json): `$.result.primary`.
- [Fixed bee local-analysis code](https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/scripts/external_eupolltrait_local_dispersion.py): `local_network()` evaluates actual and exact genus-expected distances on the same fixed-degree references; `panel()` passes `genus_residual` to study-based `infer()`. No global coherent genus-label permutation is called for this endpoint.

For each bee panel, point estimates are the `.study_equal` fields `size_obs`, `size_null`, `size_gain`, `genus_obs`, `genus_null`, `genus_gain` and `genus_residual`. Raw intervals are `.component_plant_genus_inference.crossed_component_plant_genus_ci`; residual intervals are `.descriptive_genus_label_residual.crossed_study_genus_bootstrap_ci`.

For hummingbirds, observed/reference/gain are `observed`, `null` and `estimate`; the raw interval is `crossed_component_plant_genus_ci`. Only the two genus/observed percentage ratios were newly calculated for display; they are direct arithmetic from saved estimates, not new biological fits. The raw-gain and residual identities were checked against saved values before export.

The latest [source-acquisition receipt](../results/20261206_external_hummingbird_visitor_genus/source_recovery_content_api_from_verified_job_log.json) records four read timeouts and a skipped analysis step. The [conditional protocol](EXTERNAL_HUMMINGBIRD_VISITOR_GENUS_20261206.md) retains the frozen new test. As of the 6 December 2026 continuation, targeted filename and title searches of available saved files did not locate the original source files, and the checked subsequent repository activity supplied no new recovery evidence. No further source request or biological rerun was made to prepare this comparison.
