# Continuous non-focal Bombus gradient and same-plant visitor composition (2026-11-29)

## Frozen exploratory design before output inspection

The previous binary high versus zero background test failed its support gate (74 comparisons, five linked groups). Do not relax or reclassify that test. This is a distinct, continuous estimand with no absence interpretation. Reuse publisher-pinned EuPPollNet v1.3.0 and EuPollTrait, joint bee/hoverfly metadata scope, discovery/validation study-ID separation and all parent common-flora support rules: same plant within study/year, >=3 other shared plant species with bee records at both sites, >=30 bee records and >=5 distinct bee species on those shared other plants per site, >=5 focal bee or hoverfly records per site, species/date and family filters. Retain every exposure difference, including zeros. Focal visits never define exposure. The predictor is the difference between sites in the fraction of other-plant bee records belonging to Bombus. A ten-percentage-point increase is the unit. As descriptive sensitivities, use >=50 background records, both backgrounds recording Bombus, and other-plant bee species fraction in place of record fraction.

Primary endpoint: focal expected Bombus detection among five uniformly drawn interaction records. Positive direction predicted. Secondary: focal hoverfly detection and record fraction, equal-five expected species richness of each mutually exclusive guild and total, and conditional non-Bombus hoverfly record fraction/detection/richness (>=5 remaining focal records per side). On the common subset with >=10 non-Bombus bee or hoverfly background records at both sites, additionally adjust conditional hoverfly endpoints for the change in the same non-focal hoverfly fraction. This avoids counting the focal plant in either explanatory variable and allows broad local guild variation, not causal control. A change in focal hoverfly fraction with Bombus included could follow mechanically from changing denominators; the conditional endpoint is not an absolute abundance estimate.

Size sensitivity: same parent >=80% exact trait coverage and presence of non-Bombus bees in both focal rosters; equal species mean log2 ITD. On identical support, all-bee slope is the sum of non-Bombus slope and the slope of the all-minus-non-Bombus mean. On subset with >=80% trait coverage of other-plant non-Bombus bee rosters at both sites, adjust for difference in their mean log2 ITD. This is arithmetic accounting, not mediation or trait equivalence.

Fit through-origin signed within-pair differences. Hierarchically average cross-products within plant/year (month nested for monthly), across plants within years and years within surveys. Each study has equal total base weight, but different exposure variance can influence the pooled slope; report maximum linked-group share of sum of squared differences. Resample 9999 DOI/ORCID-linked groups and plant genera independently with fixed cell weights; report group-only and crossed 95% intervals and leave-one-group/genus ranges. Reject near-collinear or zero regression denominators; if any bootstrap denominator is invalid, do not report that interval. Primary gate >=10 groups, >=50 plants, >=20 genera, >=30 site pairs, crossed interval and both deletion ranges wholly positive. Discovery and monthly analyses descriptive; no pooling to rescue support. Secondary endpoints exploratory regardless of nominal intervals. The comparisons condition on recorded links and records are not effort. No actual population absence, pollination effectiveness, evolutionary or island-specific claim. No own biological inputs.

## Verified results

Run [46249068823](https://github.com/zuizui0223/fd/actions/runs/46249068823), job 141302862284, head cd2293fe5b1a87e4ea6ff819163b6bb022538230, completed successfully. Ownership boundary run 46249068733 passed. The downloaded artifact ZIP 15305390950 matched the reported SHA-256 `129803e26ff8d72b857e59b0f6297191314ba9fe2aeef15d814a3282dad63647`; its JSON member SHA-256 was `698f82499a2c3310063675f09d573d4b2e5a2a537f8e20615b7f0d2da735f618`. All four panels and source pins were parsed from completed logs and matched the archive in a canonical structural fingerprint (FNV-1a 32-bit e68dba3e, UTF-16 length 71555; numeric leaves encoded as IEEE binary64). This checks output concordance, not independent empirical replication. [Aggregate](../results/20261128_external_euppollnet/euppollnet_bombus_gradient_verified.json).

| Cohort | Candidate pairs | Background eligible | Focal eligible | Plant species | Study IDs | Linked groups |
|---|---:|---:|---:|---:|---:|---:|
| Annual validation | 21028 | 11456 | 4839 | 220 | 17 | 10 |
| Same-month validation | 4227 | 2688 | 1201 | 99 | 7 | 5 |
| Annual discovery | 1562 | 747 | 368 | 80 | 10 | 8 |
| Same-month discovery | 288 | 92 | 64 | 26 | 4 | 4 |

Annual validation covers 1439 study-year site pairs and 142 plant genera, including 4284 informative nonzero exposure differences. The primary sample gate passes, but effect gate fails: expected focal Bombus detection in five visits changes by +.011584 [−.017032,.041571] per .10 increase in the background Bombus record fraction (crossed intervals throughout this section). Group-only interval [−.008273,.031905]; deletion ranges positive. Max linked-group share of predictor squared differences .241. Background depth >=50, both background sites recording Bombus and species-fraction exposure estimates +.016175, +.009225, +.019186, all crossed intervals span zero. Annual discovery +.027144 [−.064183,.102363] with eight groups. Monthly validation +.076901, but five groups and some invalid bootstrap denominators so no interval under the frozen rule. No promotion of sensitivity estimates.

| Annual validation endpoint | Comparisons | Per .10 background Bombus | Crossed 95% interval |
|---|---:|---:|---|
| Focal Bombus detection in 5 records | 4839 | .011584 | [−.017032,.041571] |
| Focal hoverfly detection in 5 records | 4839 | .001797 | [−.036994,.036588] |
| Focal hoverfly record fraction | 4839 | .004621 | [−.016395,.025255] |
| Focal hoverfly fraction conditional on non-Bombus | 4100 | .004655 | [−.020147,.028518] |
| Same adjusted subset, unadjusted | 4057 | .007865 | [−.015683,.030861] |
| Same subset, controlling background non-Bombus hoverfly fraction | 4057 | −.006859 | [−.032879,.018275] |
| Total expected focal species in 5 records | 4839 | −.016699 | [−.102520,.065825] |
| All-bee mean log2 ITD | 4062 | .008823 | [−.028708,.046828] |
| Non-Bombus mean log2 ITD | 4062 | .002923 | [−.032550,.034903] |
| All-minus-non-Bombus ITD component | 4062 | .005900 | [−.013851,.027429] |
| All-bee ITD, adjusted for background non-Bombus ITD | 4051 | −.000280 | [−.033627,.037162] |
| Non-Bombus ITD, adjusted | 4051 | −.003530 | [−.037660,.028224] |

No annual validation endpoint passed the crossed effect gate. The positive primary point estimate is small and imprecise; the weaker exposure contrast is not a reliable basis for causal replacement. The null contrast cannot establish absence of an effect or equivalence. Earlier opposite-symmetry pair analysis estimated a different population and predictor (bee species fraction rather than record fraction; trait-linked plant quartets, different minimum background requirements), so its positive bilateral estimate should not be interpreted as directly contradicted or confirmed by this comparison. A matched-plant contrast of guild-specific response and direct independently measured source pools is needed to distinguish ecological heterogeneity from eligibility and measurement effects. Do not infer true absence or reproductive function from visit records.
