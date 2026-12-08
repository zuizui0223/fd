# S17 candidate — Wider recorded resource breadth is not evidence of reduced candidate overlap

**Post-result author-review diagnostic, 8 December 2026.** This is an algebraic extension of S16, not a new empirical result from independent observations, a prespecified test, or a revision to the rendered v0.20 manuscript. No biological sources, model fits, permutations, empirical workflows or source recovery attempts were run. It uses only the [successful PR127 run 47606118016](https://github.com/zuizui0223/fd/actions/runs/47606118016), [pinned receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json) at Git blob `0ccec16a089bfa781f9a0ecef722a9a47239cf17` and the original [metric definition and weighted averaging](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/scripts/external_resource_niche_remote_link_transfer.py#L65-L163). All eight overlapping sensitivity configurations and all four selectors are retained.

## Question

Does the wider donor resource union under joint-repertoire selection reflect lower recorded overlap between the two selected candidates, or simply more individual target-resource links? These are distinct from the S16 question (whether the union contrast consists of plants linked to exactly one or both candidates).

## Identity and population

For a fixed eligible donor comparison let U be the shared recorded anchor-resource set, A and B the selected candidates' recorded plant sets intersected with U, a=|A|/|U| and b=|B|/|U|. Define R=|A∪B|/|U|, D=|A∩B|/|U|, S=R−D, and T=a+b. Then

- T=R+D=S+2D, and R=T−D.
- The mean of the two individual target coverages is T/2, not the coverage of a selected best singleton. T counts a shared resource twice; it is an incidence sum and can reach 2, not a fraction of distinct resources.
- These linear identities survive the original normalized hierarchical weighting and tie averaging. Below, R, D, S and T denote those saved weighted means.
- Q=D/R is the pooled fraction of covered target resource mass represented by both candidates (ratio of weighted means, equivalently the R-weighted mean of per-comparison overlap fractions on the positive-R support). It is NOT the equal-weight mean of pair Jaccard indices, a species-pair estimate across full host repertoires, or a test conditional on individual target coverage. E=R/T=1/(1+Q) is the distinct-target union per recorded candidate-target incidence; it is an algebraically equivalent expression, not a second independent endpoint or an ecological efficiency measurement.

Eligibility, donor anchor nonrecording, focal/donor provenance exclusion, nonadjacent blocks, F versus U, the 79.24% candidate-anchor-row opportunity restriction, focal-degree strata and family/recurrence sensitivities are unchanged. A zero record does not imply true absence.

## Primary values

| Selection | Union R (%) | Both D (%) | Sum T (percentage units) | Mean individual T/2 (%) | Pooled D/R (%) | R/T (%) |
|---|---:|---:|---:|---:|---:|---:|
| uniform | 16.5840 | 0.9759 | 17.5599 | 8.7800 | 5.8847 | 94.4424 |
| morphology | 17.9517 | 1.2989 | 19.2507 | 9.6253 | 7.2355 | 93.2527 |
| individual_niche | 21.7307 | 2.0522 | 23.7828 | 11.8914 | 9.4437 | 91.3712 |
| joint_niche | 23.9881 | 2.3605 | 26.3486 | 13.1743 | 9.8403 | 91.0413 |

The primary joint-minus-morphology contrast is **ΔR=+6.0364 pp = ΔT +7.0980 percentage units − ΔD 1.0616 pp**. Thus the larger union is arithmetically accompanied by a larger sum of individual target coverages and a larger, not smaller, duplicated component. Mean individual target coverage increases by 3.5490 pp. Q increases by 2.6047 pp and E decreases by 2.2114 pp. Similarly, the primary joint-minus-individual contrast is ΔR=+2.2575 pp = +2.5658 − 0.3083. This is not a causal allocation or a decomposition of changes in niche preference at fixed exposure. The incidence sum can rise because of candidate recording extent, encounter opportunities, generalism, effort or host associations.

## All eight specifications

| Comparison | Scope | Family match | Weight | ΔR (pp) | ΔT (percentage units) | ΔD (pp) | Δ(D/R) (pp) | Δ(R/T) (pp) | ΔT group envelope | ΔT block envelope |
|---|---|---|---|---:|---:|---:|---:|---:|---|---|
| joint_minus_morphology | validation | off | equal_anchor | 6.0364 | 7.0980 | 1.0616 | 2.6047 | -2.2114 | [6.2548, 7.7917] | [5.5025, 7.7585] |
| joint_minus_individual | validation | off | equal_anchor | 2.2575 | 2.5658 | 0.3083 | 0.3966 | -0.3299 | [2.0770, 2.9880] | [0.7685, 2.9812] |
| joint_minus_morphology | validation | off | inverse_anchor_recurrence | 6.3572 | 7.5677 | 1.2105 | 3.0575 | -2.5869 | [6.6826, 8.1816] | [5.6314, 8.3116] |
| joint_minus_individual | validation | off | inverse_anchor_recurrence | 3.5275 | 4.0416 | 0.5140 | 0.7217 | -0.5976 | [3.2786, 4.5485] | [2.0367, 4.5389] |
| joint_minus_morphology | validation | on | equal_anchor | 5.1638 | 5.9849 | 0.8211 | 2.6999 | -2.3744 | [5.1818, 6.6434] | [5.0225, 7.1621] |
| joint_minus_individual | validation | on | equal_anchor | 1.8281 | 2.0762 | 0.2480 | 0.5521 | -0.4758 | [1.5380, 2.6852] | [0.6665, 2.8290] |
| joint_minus_morphology | validation | on | inverse_anchor_recurrence | 5.4297 | 6.3842 | 0.9545 | 3.2138 | -2.8248 | [5.5405, 7.0343] | [5.1153, 7.6994] |
| joint_minus_individual | validation | on | inverse_anchor_recurrence | 2.8556 | 3.2610 | 0.4055 | 0.9244 | -0.7952 | [2.5479, 4.0237] | [1.6786, 3.9614] |
| joint_minus_morphology | strict | off | equal_anchor | 5.8957 | 7.1896 | 1.2939 | 3.5213 | -2.9785 | [5.9439, 7.8821] | [5.4711, 8.3941] |
| joint_minus_individual | strict | off | equal_anchor | 1.4712 | 1.7785 | 0.3073 | 0.6479 | -0.5337 | [1.2874, 2.2962] | [0.5627, 2.3238] |
| joint_minus_morphology | strict | off | inverse_anchor_recurrence | 5.9312 | 7.3506 | 1.4194 | 3.9728 | -3.3524 | [6.0178, 8.0793] | [5.3797, 8.5922] |
| joint_minus_individual | strict | off | inverse_anchor_recurrence | 2.3840 | 2.8863 | 0.5023 | 1.0553 | -0.8669 | [2.2885, 3.4977] | [1.5431, 3.4466] |
| joint_minus_morphology | strict | on | equal_anchor | 6.1873 | 7.1507 | 0.9634 | 2.8838 | -2.5358 | [5.9497, 7.8531] | [6.2016, 8.5538] |
| joint_minus_individual | strict | on | equal_anchor | 1.7791 | 2.0676 | 0.2885 | 0.7066 | -0.6087 | [1.5850, 2.3832] | [1.4559, 2.3127] |
| joint_minus_morphology | strict | on | inverse_anchor_recurrence | 6.2273 | 7.2976 | 1.0703 | 3.3506 | -2.9494 | [6.0302, 7.9298] | [6.1691, 8.7858] |
| joint_minus_individual | strict | on | inverse_anchor_recurrence | 2.5250 | 2.9508 | 0.4258 | 1.0701 | -0.9219 | [2.4231, 3.3588] | [2.1922, 3.2367] |

For both joint-minus-morphology and joint-minus-individual, ΔT is positive in 8/8 point estimates, Q increases in 8/8 and E decreases in 8/8. The joint-minus-morphology Q change spans [2.6047, 3.9728] pp and the joint-minus-individual Q change spans [0.3966, 1.0701] pp across specifications. These are overlapping configurations, not confidence intervals or replication. For ΔT, stored marginal extrema allow conservative enclosing deletion bounds [min ΔR + min ΔD, max ΔR + max ΔD]; these are not aligned extrema. Every joint-minus-morphology group and block lower bound is positive. Exact deletion sensitivities for Q/E are **not estimable from the saved marginal contrast extrema** because rule-specific aligned deletion means were not archived. Do not infer robustness of their ratios under deletion from the point signs.

## Interpretation: separate coverage, relative overlap, and mechanism

The S16 +4.9748-point exactly-one component is consistent with additional collective breadth but is not evidence that candidate-candidate overlap declined. The same +6.0364-point union is larger because T and D are both larger as recorded. In the pooled ratio sense, the selected joint portfolios actually have more duplicated representation per covered resource than the morphology or individual selector. This does not establish increased intrinsic niche similarity either: the ratios depend on donor occurrence, target opportunities and individual coverage. A comparison of complementarity in the sense of less overlap **at the same individual coverage** requires a different conditional reference. The original local ranking and recorded remote ranking remain valid; the interpretation that improved union coverage was caused by less overlap is unsupported.

The separate PR131 all-bee diagnostic matched local degrees, donor record vectors and individual **training** hits (+0.0824/+0.0981 pp remote), then total donor degrees (−0.0075/−0.0081 pp, deletion ranges cross zero), with unstable same-U focal–remote differences and unestimated strict fixed-hit panels. Total donor degree is not the target-specific realized individual hit count on U. These different-cohort controls restrict the mechanism claim but neither prove zero complementarity nor condition the original morphology comparison.

## One discriminating future test, conditional on exact source recovery

Do not rerun completed PR125–127 or repeatedly retry the unchanged blocked archive route. If and only if the original SHA-pinned EuPollTrait and EuPPollNet inputs can be verified, register a separate retrospective diagnostic before inspecting new outcomes. Reuse the original PR127 admitted focal/donor web pairs, fixed candidate budget, score definitions, train exclusions and donor opportunities, with U as a shared target in both contexts. For a candidate pair in each donor, retain its two separate target-specific hit counts and the overlap count. Within comparable strata fix sorted individual realized U-hit counts, candidate record pattern and total donor degree, then contrast recorded overlap D among selectors (equivalently the union R at fixed T). Report attrition, unchanged original support gates, provenance/block deletion sensitivity, exact tied/no-contrast strata and all null or unestimated outcomes. This is outcome-conditioned descriptive accounting, not a prospective prediction or causal test; matching on realized outcomes can induce selection effects. A separate degree- and resource-frequency-preserving reference would be needed to distinguish nonrandom resource arrangement from encounter and recording structure. Do not tune to a positive result or rebrand different support as the same estimand. Without the exact source and pair-level values, do not claim this test has run.

## Suggested editorial insertion, pending author approval and synchronized rendering

*Results:* “The wider donor union under joint selection was accompanied by a larger sum of individual target coverages (+7.10 percentage units) and a larger intersection (+1.06 percentage points), rather than reduced duplicated coverage. The pooled proportion of covered target-resource mass linked to both candidates was 9.84% for joint selection and 7.24% for morphology selection (Table S17 candidate).”

*Discussion:* “Collective resource coverage is not a measure of the efficiency with which species divide resources. The observed joint-selection advantage did not demonstrate less overlap at equal individual resource breadth; broader candidate recording and shared resource use remained intertwined. Complementarity is a possible route to anchor-relative resource-use redundancy, not a mechanism established by the between-rule union contrast.”

Keep the present title and abstract's observational claim. The v0.20 source and previously rendered bundle are untouched, including S15/S16, PR131, adverse results, the four main and five supplementary figures. Do not interpret S17 as a tenth figure or a submitted table until a synchronized author revision.

**Audit material:** [32 selector means](data/s17_resource_breadth_overlap_means_32.csv); [all 24 archived pairwise contrasts](data/s17_resource_breadth_overlap_contrasts_24.csv) with conservative sum envelopes. CSV numerical precision reflects stored binary floats; printed manuscript values are rounded separately. R and D are from the source receipt; all other measures are exact arithmetic expressions. Original R/D contrasts were independently checked against differences of rule means to 1e-12 in fraction units. No new regression, null model or sampling computation.
