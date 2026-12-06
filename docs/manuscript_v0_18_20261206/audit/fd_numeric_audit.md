# Independent numerical audit: FD PR125–127 (2026-12-06)

Read-only connector audit of saved receipts, source scripts, and PR metadata. No model, workflow, self-test, source download or statistical analysis was rerun. Local parsing below only reformats committed aggregates.

## Pinned sources

- PR125 head: `c54e285604e022e61d92d5c17657b5fb4d3e3ef2`; run 47605178035; analysis head `6e4ab31e1987de4d5bec25a0ed2105229e4b2143`.
- PR126 head: `da9e89c25b61ac7231e334a5343eed965af017ef`; run 47605578158; analysis head `fad350a6687507d2c008881196dd6bfa06dd9f4e`.
- PR127 head: `a0748e666fa0f554491307b54b5eee85b03e5abf`; run 47606118016; analysis head `e49dc3e08e869610ac06189e291c75bb7930a5c1`.
- Live API confirms run47606118016 completed successfully, attempt1, 2026-12-06 04:01:18–04:03:43 UTC (=13:01:18–13:03:43 JST).
- Saved result root: `results/20261203_regional_lineage_shock/`.
- Receipts: `resource_niche_portfolio_transfer_verified_job_log.json`, `resource_niche_geographic_coverage_verified_job_log.json`, `resource_niche_remote_link_transfer_verified_job_log.json`.
- Design summaries: `docs/EXTERNAL_RESOURCE_NICHE_PORTFOLIO_TRANSFER_20261206.md`, `docs/EXTERNAL_RESOURCE_NICHE_GEOGRAPHIC_COVERAGE_20261206.md`, `docs/EXTERNAL_RESOURCE_NICHE_REMOTE_LINK_TRANSFER_20261206.md`.
- Scripts: `scripts/external_resource_niche_portfolio_transfer.py`, `scripts/external_resource_niche_geographic_coverage.py`, `scripts/external_resource_niche_remote_link_transfer.py`.
- No independently downloaded ZIP bytes: repository receipt explicitly says digest was reported, not independently verified through artifact download. Do not represent receipt review as archive byte validation.

## Central ecological conclusion supported

The ranking of two-candidate portfolios depends on the recorded resource context. Joint resource-repertoire selection covers fewer of an anchor's locally recorded plants than morphology-based selection, but covers more of the focal plant identities recorded in eligible distant donor webs. This is context-dependent transfer of recorded resource-use redundancy, not measured functional compensation, causal scale dependence, temporal rewiring, resilience, or pollination effectiveness.

The comparison is conditional on observed focal rosters/local degrees, available training profiles, externally recorded focal-block presence, donor anchor nonrecording, and shared recorded target plant identities. Local and remote denominators differ: local uses ALL focal anchor hosts F; remote uses U = F intersect all validated recorded donor plant identities. The remote comparison is not a controlled intervention that changes spatial scale alone.

## What 'joint niche' means

Every portfolio contains exactly TWO distinct candidate bee species. Joint niche maximizes training-only directional coverage |T_anchor intersect (T_a union T_b)| / |T_anchor|. It is a combination of two documented host repertoires, not an integrated multidimensional trait-distance model.

All four rules compare the same exact sorted focal-degree strata; at least two possible portfolios per stratum:
1. Uniform average over eligible portfolios.
2. Morphology: minimize mean RMS distance to anchor over source-scaled ITD, hair length, hair density.
3. Individual niche: maximize mean of the two training Sørensen similarities to anchor.
4. Joint niche: maximize union coverage of anchor training host set.

Ties are averaged with absolute tolerance1e-10. Training species require >=2 included provenance components and >=3 distinct host identities. Whole focal provenance is excluded; PR127 excludes BOTH focal and donor provenance. Strict removes discovery-linked groups from training and evaluation. Family matching fixes number of candidates sharing anchor family (0/1/2), not a fully phylogenetically matched design. Exact geographic-margin matching belongs to PR126, not PR127.

## PR125: preserve the failed local superiority prediction

Primary595 webs;142 anchors/30 genera;15 groups;7221 web-anchor units;70023 matched strata;1224621 portfolio rows (not independent replicates). Host bank8735 provenance–bee–plant records,244 bee species,784 plants,15 groups.

Coverage: uniform42.3543%, morphology46.2066%, individual45.6146%, joint43.9162%. Joint minus morphology -2.2904pp, component deletion [-2.5115,-1.9310]pp; only2/15 component-specific directions positive. Inverse recurrence -2.1302pp. All8 joint−morph contrasts and all corresponding deletion ranges negative.

Individual−morphology is weight-sensitive: -0.5921pp equal-anchor, +0.1220pp inverse recurrence; corresponding deletion ranges both cross zero. Joint−individual in strict family-matched inverse weighting has a deletion range crossing zero (-1.3454,+0.0859pp). Do not inflate all comparison directions into uniformly supported results.

Training union morphology58.442%, individual65.005%, joint70.820%, so training optimization does not establish local transfer. Scope: conditional local recorded-resource coverage under hypothetical anchor omission; no actual removal.

## PR126: geography alone does not establish resource retention

Primary571 webs/121 anchors/29 genera/15 groups/17 focal blocks/4132 web-anchor units. Pinned geographic source770 European bee species,35 eligible500-km blocks/5068 cells;597/598 parent webs matched. Eligible donor blocks nonadjacent, no anchor record, >=5 blocks per anchor, observed range5–24.

Joint−morphology on SAME PR126 support: local coverage -1.8958pp; any candidate recorded geographically +5.4615pp; masked resource coverage -0.4696pp. Masked contrast deletion ranges cross zero: component[-0.7038,+0.3413]pp, block[-1.9348,+0.2702]pp. Inverse recurrence -1.2473pp with both ranges negative in validation; strict unmatched inverse recurrence crosses zero.

Exact geographic-margin matching nearly removes any-candidate difference (+0.0169/+0.0110pp in validation), while masked coverage remains -0.6469/-0.7139pp; all FOUR matched panels retain negative component/block deletion ranges. All8 masked point estimates negative, but not all deletion ranges.

Identity R-R0=-h_ab Cov(X_a,X_b): shared resource use is necessary for geographic covariance to influence that same resource's two-candidate coverage. Average covariance terms negative for every rule/panel. The joint−morph covariance contrast can be tiny and positive or negative; never confuse the difference of covariance terms with the absolute covariance contribution. Neither identity nor geographic presence proves insurance or remote links.

## PR127: exact primary values

Primary464 focal webs/448 donor webs;93 anchors/23 genera;14 focal and donor provenance groups;16 focal and donor blocks;1473 web-anchor units;2811 anchor–donor-component units;31210 matched strata;513927 portfolio rows. These are repeated observational units, not independent replication counts.

5681/7169 candidate anchor rows had no eligible remote opportunity (79.24%). Strict/family-matched panels have smaller support, not eight independent validations.

Eligible donor webs are in a different provenance component and nonadjacent500-km blocks, anchor unrecorded among all validated bee records, and >=2 focal anchor plant identities recorded in donor. Max3 donor components and4 webs each selected deterministically without candidate outcomes. Primary U size2–8; strict2–7. Absence of a record is not true ecological absence.

| Recorded outcome | Morphology (%) | Joint niche (%) | Difference (pp) |
|---|---:|---:|---:|
| focal_union | 41.2279 | 39.2748 | -1.9531 |
| remote_candidate_any | 57.9988 | 73.4739 | 15.4750 |
| remote_mask | 20.0717 | 23.5557 | 3.4840 |
| remote_links | 17.9517 | 23.9881 | 6.0364 |
| mask_only | 12.4760 | 14.2795 | 1.8035 |
| new_links | 10.3561 | 14.7119 | 4.3558 |
| remote_double | 1.2989 | 2.3605 | 1.0616 |
| training_union | 55.8301 | 68.1946 | 12.3645 |

Primary remote-link deletion range: focal-component[+5.4468,+6.6429]pp; focal-block[+4.5037,+6.5618]pp. These are fixed-comparison deletion sensitivities, NOT95% confidence intervals, p-values, independent study replication, or refitted held-out-bank inference.

### Exact meanings of remote outcomes

- remote_candidate_any: at least one selected candidate has an admitted donor link to ANY plant, not necessarily U.
- remote_mask: candidate focal links projected to U only when that candidate has a donor record.
- remote_links: fraction of U having an actual recorded donor interaction with either selected candidate.
- mask_only: fraction of U in projected mask but missing from candidate donor links.
- new_links: fraction of U in candidate donor links but missing from projected mask.
- remote_double: fraction of U with recorded donor links to BOTH selected candidates.

A 'new' link is new relative to focal-link projection, not newly evolved, temporally formed after a loss, newly acquired behavior, or an independent novel plant resource. Nonrecorded links could reflect sampling.

Exact accounting: observed remote minus mask = new minus mask-only.
For the joint−morphology CONTRAST: +6.0364 = +3.4840 +4.3558 -1.8035pp.
Thus +4.36pp is PART OF +6.04pp and must not be added to it as a second benefit. Additional observed-vs-mask contrast is +2.5523pp.

Candidate-any advantage +15.4750pp is large. Saved pooled symmetric decomposition R=A*(R/A): 'availability' term+4.9211pp and conditional-coverage term+1.1153pp. A is probability of a candidate record, not true ecological availability. Terms are arithmetic, NOT causal mediation or controlled same-roster comparison; broad ranges/recording intensity and niche information are not separated.

## All eight PR127 panels

Differences are joint minus morphology, pp. E=equal-anchor; I=inverse anchor recurrence. Strict means discovery-linked components excluded. Family means count sharing anchor family fixed. Weights are hierarchical, with inverse recurrence normalized within each focal web.

| Scope | Family | Weight | Focal webs | Donor webs | Anchors | Local | Remote recorded | New relative to mask | Component deletion remote | Block deletion remote |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|
| validation | False | E | 464 | 448 | 93 | -1.9531 | 6.0364 | 4.3558 | 5.4468 to 6.6429 | 4.5037 to 6.5617 |
| validation | False | I | 464 | 448 | 93 | -1.5876 | 6.3572 | 4.4369 | 5.7684 to 6.8686 | 4.5048 to 6.9307 |
| validation | True | E | 457 | 447 | 93 | -1.0374 | 5.1638 | 4.2283 | 4.4649 to 5.7587 | 4.2598 to 6.2209 |
| validation | True | I | 457 | 447 | 93 | -0.7574 | 5.4297 | 4.3680 | 4.7105 to 6.0028 | 4.2525 to 6.5969 |
| strict | False | E | 343 | 347 | 80 | -1.8191 | 5.8957 | 4.7447 | 4.9984 to 6.4732 | 4.2905 to 6.9041 |
| strict | False | I | 343 | 347 | 80 | -1.4882 | 5.9312 | 4.7723 | 4.9597 to 6.5017 | 4.0828 to 6.9330 |
| strict | True | E | 336 | 346 | 80 | -1.1299 | 6.1873 | 5.1843 | 5.1499 to 6.8088 | 5.3122 to 7.4295 |
| strict | True | I | 336 | 346 | 80 | -0.7481 | 6.2273 | 5.2263 | 5.1722 to 6.7478 | 5.2035 to 7.5215 |

All8 local contrasts and both deletion ranges are negative. All8 remote-link and new-link contrasts and both deletion ranges positive. Do not use 'significant' or '95% CI'; receipt status is 'descriptive'.

## Figure/wording recommendations

- Primary figure: juxtapose local and recorded-remote differences on PR127 same candidate-selection support; clearly label local F vs remote U denominators and keep zero line.
- Show all8 analyses as sensitivities with provenance and block deletion marks; same signs are robustness, not eight replications.
- Resource masking from PR126 belongs as a distinct intermediate observation with its zero-crossing ranges retained.
- For flow/accounting panel distinguish projected mask, observed recorded links, mask-only, and new-relative-to-mask. Use +2.55pp as observed-minus-mask change in contrast.
- Functional effectiveness requires additional evidence (e.g. pollen transfer, reproduction or response to loss); none exists in these receipts.
- Avoid 'joint niche superior', 'morphology uninformative', 'compensation observed', 'species loss', 'rewiring detected', 'geographic insurance demonstrated', 'new interactions evolved', 'effective pollination', and 'independent external replication'.
- Suitable Results wording: 'Portfolio rankings differed between focal recorded resource coverage and conditional transfer to eligible distant webs.'
- Suitable Discussion wording: 'Recorded resource-use redundancy is context dependent: local overlap and cross-region recovery of documented plant identities need not identify the same candidate assemblages.'
- The observed ranking reversal is not a proof that one biological mechanism changes with spatial scale because the donor conditioning, denominators, source records and weights differ.

## Source links

- PR125: https://github.com/zuizui0223/fd/pull/125
- Design: https://github.com/zuizui0223/fd/blob/c54e285604e022e61d92d5c17657b5fb4d3e3ef2/docs/EXTERNAL_RESOURCE_NICHE_PORTFOLIO_TRANSFER_20261206.md
- Receipt: https://github.com/zuizui0223/fd/blob/c54e285604e022e61d92d5c17657b5fb4d3e3ef2/results/20261203_regional_lineage_shock/resource_niche_portfolio_transfer_verified_job_log.json
- Code: https://github.com/zuizui0223/fd/blob/c54e285604e022e61d92d5c17657b5fb4d3e3ef2/scripts/external_resource_niche_portfolio_transfer.py
- PR126: https://github.com/zuizui0223/fd/pull/126
- Design: https://github.com/zuizui0223/fd/blob/da9e89c25b61ac7231e334a5343eed965af017ef/docs/EXTERNAL_RESOURCE_NICHE_GEOGRAPHIC_COVERAGE_20261206.md
- Receipt: https://github.com/zuizui0223/fd/blob/da9e89c25b61ac7231e334a5343eed965af017ef/results/20261203_regional_lineage_shock/resource_niche_geographic_coverage_verified_job_log.json
- Code: https://github.com/zuizui0223/fd/blob/da9e89c25b61ac7231e334a5343eed965af017ef/scripts/external_resource_niche_geographic_coverage.py
- PR127: https://github.com/zuizui0223/fd/pull/127
- Design: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_RESOURCE_NICHE_REMOTE_LINK_TRANSFER_20261206.md
- Receipt: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json
- Code: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/scripts/external_resource_niche_remote_link_transfer.py

