# FD × Adaptive-gain editorial and figure audit

Date: 6 December 2026. Read-only audit of the pinned FD snapshot at commit `a0748e666fa0f554491307b54b5eee85b03e5abf`. No analyses, workflows, model fits, randomizations, or source acquisitions were rerun. Existing SVG text, archived JSON receipts, and manuscript v0.16 were inspected. All recommendations below refer to recorded outcomes, not measured ecological compensation.

## Editorial conclusion

The new central result is a **conditional reversal in the ranking of two-candidate selection rules**: joint resource-repertoire selection covers fewer of an anchor's recorded local resources than morphology selection, but covers more of the overlapping resource identities recorded in geographically separated donor webs. The remote comparison uses a source-excluded training bank and observed donor link records. It advances the manuscript beyond geographic presence as a proxy, while leaving effective pollination, temporal compensation, extinction replacement, dispersal and causal rewiring untested.

Suggested title: **Local resource overlap and cross-region link coverage favour different pollinator portfolios**.

The phrase “resource-use redundancy is scale dependent” is an ecological interpretation, not an identified causal scale effect. The direct evidence concerns conditional recorded coverage under fixed selection rules. “Joint niche” means optimizing the union of two candidates' recorded resource repertoires; it is not a new composite score of morphological traits or proof of multi-trait functional matching.

## Existing manuscript and four figures: exact mismatches

| Existing item | Observed content at the pinned commit | Required editorial change |
|---|---|---|
| Title and Abstract 1–2 | Morphological redundancy, geographic candidate coverage, and local recorded complementarity; no PR125–127 methods or endpoints | Introduce local resource overlap versus cross-region recorded-link coverage and the four unchanged selection rules. |
| Abstract 3–4 | Regional genus allocation, repeated-window coefficients, conditional reference and reciprocal common-web sensitivity dominate | Lead with the PR127 local/remote ranking reversal; retain the older FD and AG geographic portfolio results as context and conditional-record reference as an explicit limit. |
| Abstract 5 | Geographic complementarity does not establish complementary recorded interactions | Qualify by estimand: presence-only and repeated-window results remain insufficient, but PR127 now directly evaluates donor recorded links. It still does not establish functional compensation. |
| Methods replication table | Does not enumerate any of the PR125–127 cohorts | Add three distinct cohorts, with their different eligibility, denominators, and matching dimensions. Do not stack their row counts as independent replication. |
| Results | Ends with common-web overlap and climate diagnostics; no portfolio transfer paragraphs | Add local resource transfer, geographic masking and observed donor links as the main outcome sequence. |
| Discussion opening | Geographic candidate covariance is the leading contribution | Lead with candidate-rule ranking across local and remote recorded resource contexts. Explain that a locally similar portfolio need not maximize documented cross-region link coverage. |
| Discussion ending | “Prospective transfer remains unestablished” following failed geographic masked-region test | Keep the claim scoped to its old geographic masking estimand. PR127 is a supported source-excluded recorded-link comparison, conditioned on observed rosters/degrees and donor resource overlap; it is not fully prospective colonization or function prediction. |
| Existing Fig. 1 | Synthetic fixed congeneric versus mixed-genus allocation, 2/4 versus 4/4 donors | Retain in supporting material or fold into a redesigned design figure. It is not the joint resource-niche versus morphology selection used by PR125–127. |
| Existing Fig. 2 | One-candidate rates, two-candidate genus coverage, exact pair-product/covariance components | Retain as the FD–AG geographic context, clearly separate from resource-niche selection. Main-figure priority belongs to the new local/remote endpoints. |
| Existing Fig. 3 | Equal realized marginals, near/far specificity control, failed five-fold region masking | Preserve in supporting material. Unsupported estimates must remain absent rather than plotted at zero; failed support is not a null effect. |
| Existing Fig. 4 | Repeated-window local versus geographic coefficients, analytic reference, row-margin reference | Preserve in supporting material or a compact boundary figure. It is a different response and cohort from PR127, so neither its positive local coefficient nor its zero-crossing residual invalidates the new remote-link estimate. |
| Figure-data files | Schema contains `single`, `portfolios`, `equalRate`, `specificity`, `maskedRegion`, `host`, `hostRowMargin` only | Add new receipt-derived plotting tables rather than overwriting historical numbers. Existing figure package contains no PR125–127 numerical panels. |
| Manuscript status notes | “No changes to primary geographic figures,” “main/manuscript unchanged,” and “Draft figures ... v0.15” | These describe historical workflow status. Replace in the revised author document with accurate revision provenance; they must not read as current claims about the revised package. |

## Recommended four-main-figure structure

### Figure 1 — Design and endpoints

Use three explicitly distinct quantities: (A) local coverage of the anchor's recorded resource set **F** by two selected candidates; (B) the geographic-mask proxy, holding local candidate links fixed and multiplying by external candidate records; (C) observed donor links to **U = F ∩ resource identities recorded in that donor web**. Show the source-excluded host bank feeding the unchanged uniform, morphology, individual-resource, and joint-resource selection rules. Note that PR127 excludes both focal and donor provenance components from training, while conditioning on the focal roster and degree. Mark recorded anchor nonoccurrence rather than loss or extinction. If a schematic uses a fictive portfolio, label it synthetic.

### Figure 2 — Geographic complementarity provides context, not functional validation

Retain the FD and former AG empirical fixed-portfolio results, preferably existing Fig. 2B–C: bee +8.55 pp and native plant +4.09 pp, decomposed into pair-product and covariance terms. The genus-allocation contrast is distinct from the new niche-selection contrast. Specify the separate geographic source frames; do not pool effect sizes or imply independent biological replication. Move one-candidate supports and historical specificity controls to SI if space is needed.

### Figure 3 — Local versus remote recorded resource coverage

Make PR127 the visual centre. Panel A: local F-based coverage for all four strategies on the remote-eligible subset. Panel B: donor U-based recorded-link coverage for those same rules. Panel C: joint-minus-morphology contrasts for the eight fixed sensitivities, with local and remote endpoints visually separated and clearly labelled. The main numerical contrast is local 41.23% → 39.27% (−1.95 pp) versus remote 17.95% → 23.99% (+6.04 pp). Avoid arrows connecting absolute local and remote rates: they have different denominators. All four rules should be visible in a main panel or a linked complete table, even if the contrast is highlighted.

### Figure 4 — Presence, mask coverage, and newly recorded links differ

Panel A: PR126 primary any-candidate geographic presence +5.46 pp and masked resource coverage −0.47 pp, with deletion ranges that show the latter crosses zero. Show exact geographic-margin matching as a separate diagnostic (masked −0.65/−0.71 pp). Panel B: PR127 accounting on its own cohort: remote-link advantage +6.0364 = local-link-mask advantage +3.4840 + new-to-focal-link contrast +4.3558 − mask-only contrast +1.8035 pp. Panel C may show remote candidate-any +15.48 pp and the descriptive pooled factorization (4.9211 pp record-occurrence term +1.1153 pp conditional-link term), labelled arithmetic rather than causal. If this is too dense, put the pooled factorization in SI and keep only the exact set-accounting identity in main text.

This architecture preserves the original FD–AG geographic bridge, makes the new ecological finding central, and keeps adverse and non-identifiable results visible without forcing unrelated regression endpoints into one figure.

## Supporting material that must be complete

1. All eight PR125 panels: validation/strict × family-count match absent/present × equal/inverse-anchor-recurrence weights. Preserve all four selection-rule means, contrasts and component-deletion ranges; joint-minus-morphology is negative in every panel and deletion range.
2. All eight PR126 panels: **validation/strict × exact geographic-margin match absent/present × equal/inverse-anchor-recurrence weights**. This is not the family-count axis used in PR125 and PR127. Preserve the unweighted primary mask range crossing zero. All four geographic-margin-matched panels have negative component and block deletion ranges.
3. All eight PR127 panels: validation/strict × family-count match absent/present × equal/inverse-anchor-recurrence weights. Include local union, remote candidate-any, remote mask, remote recorded links, new links, mask-only and double coverage; focal provenance-group and focal-block deletion ranges. They are eight sensitivities of overlapping records, not eight independent datasets or successful replications.
4. The existing Figure 3 diagnostic and failure panels, and existing Figure 4 conditional-record reference panels, unchanged in numerical substance. Keep reciprocal, measured-functional and temporal support failures explicit. Preserve the adverse Erica transfer result.
5. Support-flow and provenance tables. PR127 primary support: 464 focal webs, 448 donor webs, 93 anchor species, 23 genera, 14 provenance groups, 16 focal/donor blocks, 1,473 web-anchor units and 2,811 anchor-donor-component units. Of 7,169 candidate anchor rows, 5,681 had no eligible remote opportunity; do not imply the retained subset represents all original bees or webs.

## Eight PR127 sensitivities checked against archived JSON

Values are joint minus morphology in percentage points. V = validation; S = strict exclusion; FM = exact family-count matching; E = equal-anchor weight; I = inverse recurrence. Deletion ranges below are for **remote recorded links**, not confidence intervals.

| Scope | FM | Weight | Focal/donor webs | Anchors | Local | Remote links | New links | Provenance deletion range | Block deletion range |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| V | No | E | 464/448 | 93 | −1.9531 | +6.0364 | +4.3558 | +5.4468 to +6.6429 | +4.5037 to +6.5617 |
| V | No | I | 464/448 | 93 | −1.5876 | +6.3572 | +4.4369 | +5.7684 to +6.8686 | +4.5048 to +6.9307 |
| V | Yes | E | 457/447 | 93 | −1.0374 | +5.1638 | +4.2283 | +4.4649 to +5.7587 | +4.2598 to +6.2209 |
| V | Yes | I | 457/447 | 93 | −0.7574 | +5.4297 | +4.3680 | +4.7105 to +6.0028 | +4.2525 to +6.5969 |
| S | No | E | 343/347 | 80 | −1.8191 | +5.8957 | +4.7447 | +4.9984 to +6.4732 | +4.2905 to +6.9041 |
| S | No | I | 343/347 | 80 | −1.4882 | +5.9312 | +4.7723 | +4.9597 to +6.5017 | +4.0828 to +6.9330 |
| S | Yes | E | 336/346 | 80 | −1.1299 | +6.1873 | +5.1843 | +5.1499 to +6.8088 | +5.3122 to +7.4295 |
| S | Yes | I | 336/346 | 80 | −0.7481 | +6.2273 | +5.2263 | +5.1722 to +6.7478 | +5.2035 to +7.5215 |

Minor transcription discrepancy: the PR127 narrative rounds the primary block upper limit to +6.5618 pp; the committed JSON rounds to +6.5617 pp. Use JSON source values for plotting and preferably two decimals in manuscript prose.

## Caption and terminology requirements

- Use “percentage points,” not relative percent changes, for differences of coverage proportions.
- Use “recorded donor links” or “observed visitation links,” not “actual function.”
- Define “new links” as links recorded in donor webs that were not represented by the focal local-link mask. They are new relative to the focal record, not temporal gains, evolutionary innovations or established behavioral rewiring.
- Do not add +4.36 pp to +6.04 pp: the former is part of the latter's mask-accounting identity.
- Use “focal group/block deletion sensitivity range”; these are not confidence intervals, not null-distribution tests, and not refits of the training bank under source removal.
- Avoid “significant in all eight panels.” The supported statement is that the descriptive signs and specified deletion ranges are retained.
- Specify that local coverage uses all focal anchor resources F; remote coverage uses U, the subset also recorded in the donor. Same portfolio support does not remove this denominator distinction.
- Keep “strict” as a provenance/discovery exclusion label, not as an independently replicated dataset.
- Do not claim remote advantage is caused by niche identity beyond range or record intensity. The pooled arithmetic decomposition is not the equal-roster comparison needed for such attribution.

## Pinned sources

- Existing manuscript v0.16: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/FD_ADAPTIVE_GAIN_GEOGRAPHIC_COMPLEMENTARITY_DRAFT_20261204.md
- Existing figure package and captions: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/integrated_figures/README.md
- Existing numerical figure source: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/integrated_figures/figure_data.json
- PR125 design/outcome: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_RESOURCE_NICHE_PORTFOLIO_TRANSFER_20261206.md
- PR126 design/outcome: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_RESOURCE_NICHE_GEOGRAPHIC_COVERAGE_20261206.md
- PR127 design/outcome: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_RESOURCE_NICHE_REMOTE_LINK_TRANSFER_20261206.md
- Authoritative new plotting receipts: `results/20261203_regional_lineage_shock/resource_niche_portfolio_transfer_verified_job_log.json` (Git blob `9998c7447f8cc1adcc8b01b3247811a6d9394416`); `resource_niche_geographic_coverage_verified_job_log.json` (blob `f5cdf8b1431a7a038224488e18a402a177269f70`); `resource_niche_remote_link_transfer_verified_job_log.json` (blob `0ccec16a089bfa781f9a0ecef722a9a47239cf17`).
- Successful runs: PR125 47605178035; PR126 47605578158; PR127 47606118016. The PR127 run code head is `e49dc3e08e869610ac06189e291c75bb7930a5c1`; its later receipt commit is the pinned `a0748e666fa0f554491307b54b5eee85b03e5abf`. Distinguish run SHA from receipt SHA.
