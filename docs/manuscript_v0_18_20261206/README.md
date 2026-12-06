# FD × Adaptive-gain integrated manuscript v0.18

6 December 2026. Author-review revision of the single integrated empirical paper. The primary PR125–127 estimates and all 24 sensitivity configurations are preserved. Later completed diagnostics are included with their different cohorts and endpoints stated explicitly. No successful empirical analysis was rerun for this revision.

## Editorial revision in PR143

The reader-facing title now uses “pollinator pairs”. The Results lead states the −1.95/+6.04-point ranking contrast with its F/U targets. Discussion explicitly connects complementarity between candidates to redundancy relative to an anchor, and grounds the +2.55-point projection-versus-record difference within the same donor cohort. The all-bee diagnostic retains its different comparator and changed donor-degree-conditioned cohort.

The main manuscript now includes a nine-row observational replication statement (Table 1), the primary result table (Table 2), and four concise main figure legends. The Word export contains 7,413 visible whitespace-delimited words including tables, references and main legends; the full Markdown has 7,554 tokens by the same whitespace rule. The numbered abstract has 303 prose words, or 308 including its five number labels. Continuous line numbers, page numbers and double-spaced body text are present in the 31-page review PDF; table text uses 1.5 spacing. References and seven keywords are alphabetized.

Formatting was checked against the [current Functional Ecology initial-submission guidance](https://besjournals.onlinelibrary.wiley.com/hub/journal/13652435/author-guidelines), accessed 6 December 2026. The abstract is below 350 words and the main document is below the 7,500-word threshold, including its main legends. This remains an author-review package: the archive and SI contain identifiable source links, and author-specific title-page and submission declarations have not been supplied.

The eight numerical figures and 2,080-row primary table are unchanged. The later evidence, including the concurrent local-morphology addition in S14, is retained. The sole numerical-prose correction in SI S2 rounds the derived recorded-minus-projection contrast to +2.55 points, consistently with the unrounded saved values. The expanded captions retain source annotations; the Figure S2 weighting label is corrected to “equal-anchor”. Source and development ledgers formerly in the main text are preserved below and in SI S3.

## Read first

- [Editable manuscript](FD_AG_manuscript_v0_18.docx) and [review PDF](FD_AG_manuscript_v0_18.pdf).
- [Complete manuscript source](FD_AG_manuscript_v0_18.md).
- [Main Figures 1–4](FD_AG_main_figures_v0_18.pdf) and [supplementary Figures S1–S4](FD_AG_supplementary_figures_v0_18.pdf), with [expanded English captions and source annotations](FD_AG_figure_captions.md).
- [Supporting information](FD_AG_supporting_information_v0_18.md): original 24 configurations, all 12 fixed-marginal configurations including four unestimated cases, measured-resource cases, inherited limitations, and the local bee–hummingbird comparison in S14 and Table S10.
- [Japanese revision notes](FD_AG_revision_notes_ja.md).
- [Exact manuscript replacement diff](FD_AG_v0_16_to_v0_18.patch) against the original canonical FD draft. This is the manuscript diff, not the entire repository change.

The canonical draft at `../FD_ADAPTIVE_GAIN_GEOGRAPHIC_COMPLEMENTARITY_DRAFT_20261204.md` and the versioned manuscript source contain identical text. The revision is proposed on a distinct documentation branch based on the PR127 receipt head, with that analysis branch as the review base. It does not merge the unmerged analysis stack into main or alter the separate Adaptive-gain mathematical paper.

## Evidence and figure scope

Figures 1–4 retain the conceptual design, FD/AG geographic context and PR125–127 resource comparisons. Figures S1–S2 retain all local and geographic-mask sensitivities; S3–S4 retain the previous diagnostic figures with only their numbers changed. All eight individual vector figures are in `figures/` as PDF and SVG.

`figures/all_24_configurations_long.csv` contains 2,080 original result rows: 736 means, 456 contrasts and 888 deletion ranges. `data/fixed_marginal_panel_extract.csv` separately preserves all 12 PR131 specifications. PR130 is a re-expression of the PR127 records. PR131 uses a distinct all-bee cohort and directional individual score. Its added donor-degree condition changes the admitted comparison population and cannot be interpreted as causal attenuation of PR127.

The primary local denominator F differs from donor denominator U. PR131 uses U on both sides. Resource coverage counts plant identities, not visits or distinct bee–plant edges. Deletion ranges are sensitivities, not confidence intervals. Somerset's percentage is a relative prediction-error reduction; Villavicencio's endpoint is a similarity difference. Neither is a resource-coverage percentage-point contrast. None of these comparisons measures realized compensation after species loss.

The local morphology integration adds Supporting Information S14 and Table S10A–C, with the [full-precision archived comparison](data/local_bee_hummingbird_saved_aggregate_comparison.csv). Bee genus expectations account arithmetically for 86.2% of the full-sample signed gain and 84.7% after source exclusion. The bee residual intervals use study × plant-genus resampling; raw-gain intervals use source-component × plant-genus resampling. The hummingbird genus quantities remain unestimated, and the local bee endpoint has no coherent global genus-label permutation P value. The table is supporting context, not a matched bird–bee test or independent validation of the portfolio mechanism.

## Sources and verification

`source_fd/` preserves the exact earlier draft, protocols, aggregates and historical figures at PR127 head `a0748e666fa0f554491307b54b5eee85b03e5abf`. `source_ag/` preserves the native-plant covariance receipt at `f6442b1aefca3c18f9966f5565ccb92d82fdb371`. `source_followup/` contains 22 pinned documentation/aggregate/provenance files: the original 19 recorded in `audit/post127_source_manifest.json`, plus the three local-morphology and acquisition receipts under `source_followup/142/`. The additional source identities and the comparison CSV are recorded in `audit/local_morphology_integration.json`. Original source article and dataset citations are retained in the manuscript and SI.

The scripts inside `source_fd/scripts/` and `source_followup/131/pr131/scripts/` are archival provenance only. Their empirical dependencies are not supplied as a replay environment, and they are not imported by the publication tools. No raw occurrence records, protected project biological inputs, or credentials are included. Job-reported artifact ZIP digests are not independently revalidated by this manuscript revision.

`package_manifest.json` records packaged file sizes and hashes, excluding itself. Final export and cumulative package checks are in `audit/final_package_checks.json` and `FD_AG_manuscript_v0_18_export_QA.json`. Earlier reconstruction audits describe the preserved PR143 head `8215daa4783b7dfebba8ad0e826f50a62846f5dc`; `audit/local_morphology_integration.json` retains the historical export receipt for the subsequent focused integration at `823920a93854bc563d8090fadd96fbe2436ac9f1`. The cumulative final export is documented in `audit/final_package_checks.json`; the historical receipt is not overwritten. Internal document-render page images are excluded from the repository.

## Publication rendering only

Run from this package directory. Dependencies are Matplotlib and NumPy for figures, PyMuPDF and pypdf for figure assembly, and python-docx for Word export. LibreOffice is used separately for the review PDF.

```bash
python tools/render_context_figures.py
python tools/render_resource_niche_figures.py
python tools/assemble_figures.py
python tools/build_supporting_material.py
python tools/build_docx.py
```

These tools read saved aggregates and source text. They do not fetch ecological input data, fit models, sample reference distributions, or dispatch workflows. `FD_AG_post127_evidence.md` is the versioned supplementary addendum included by the SI builder, so rebuilding preserves the later controls. The existing source-ownership check remains intact; its path manifest is extended only with the concrete reviewed files added by this revision.

## Detailed provenance and manuscript scope

The numerical revision uses archived successful-job receipts from FD runs 47605178035, 47605578158 and 47606118016. The PR heads are c54e285604e022e61d92d5c17657b5fb4d3e3ef2, da9e89c25b61ac7231e334a5343eed965af017ef and a0748e666fa0f554491307b54b5eee85b03e5abf, respectively. The PR #127 successful analysis head was e49dc3e08e869610ac06189e291c75bb7930a5c1; its later PR head includes the saved receipt. The inherited plant covariance receipt was read at Adaptive-gain commit f6442b1aefca3c18f9966f5565ccb92d82fdb371. These identifiers distinguish execution from later documentation.

The later evidence was read at FD commits aa08e560b6034cf4949844956180a4cfaddec470 (PR #130), 45c1999b209fef681212ffe52355c92b0516e606 (PR #131), b4ff5805f28d85541d09159ff9dcf4261b7cccbe (PR #136), 148b5e8c5ec19a63b6368ff6577702c80ea1c735 (PR #139 synthesis) and b609a24f2493d0f83829e608d7cc5670010f8de5 (PR #141). Successful case runs were 47631551661, 47639323502 and 47643823148. Their receipt and specification pins are retained separately from execution heads. The exact-source recovery failure for the original-cohort controls remains recorded at d0a32ae2d6b4c65203e92ee4ff20eb96b588868f.

Only saved aggregate extraction, arithmetic checks and figure/document rendering were performed for this revision. No successful analysis, model fitting, permutation, source-data intake or workflow was rerun. Downloaded text sources were checked against their Git blob identities. Job-reported ZIP digests are retained as reported; this revision does not claim independent verification of artifact ZIP bytes. The package contains aggregate receipts and figure tables, not raw occurrence or taxon-location records.

FD remains the home of the integrated empirical manuscript. The native-plant geographic result is attributed to its Adaptive-gain origin and is allocated here once, without being presented as an independent repeat of the bee selector result. The separate mathematical routeability manuscript remains outside this ecological synthesis. Existing source-attribution, manuscript-overlap and author-approved submission declarations still apply. This author-review package contains explicit source links and is not an anonymized submission package.


## Archived evidence links

- [Existing integrated draft, v0.16][Eold]
- [PR #125 saved local-portfolio results][E125]
- [PR #126 saved geographic-mask results][E126]
- [PR #127 saved remote-link results and arithmetic accounting][E127]
- [Adaptive-gain native-plant exact covariance results][EAG]
- [Original integrated figure data and source pins][Efig]
- [Source citation and reuse audit][Esource]
- [PR #130 same-record joint-versus-individual contrasts][E130]
- [PR #131 fixed-marginal all-bee diagnostic][E131]
- [PR #136 Villavicencio measured-geometry comparison][E136]
- [PR #141 Somerset held-out-farm pollen comparison][E141]
- [PR #139 consolidated resource-source support status][E139]

[Eold]: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/FD_ADAPTIVE_GAIN_GEOGRAPHIC_COMPLEMENTARITY_DRAFT_20261204.md
[E125]: https://github.com/zuizui0223/fd/blob/c54e285604e022e61d92d5c17657b5fb4d3e3ef2/results/20261203_regional_lineage_shock/resource_niche_portfolio_transfer_verified_job_log.json
[E126]: https://github.com/zuizui0223/fd/blob/da9e89c25b61ac7231e334a5343eed965af017ef/results/20261203_regional_lineage_shock/resource_niche_geographic_coverage_verified_job_log.json
[E127]: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json
[E125run]: https://github.com/zuizui0223/fd/actions/runs/47605178035
[E126run]: https://github.com/zuizui0223/fd/actions/runs/47605578158
[E127run]: https://github.com/zuizui0223/fd/actions/runs/47606118016
[EAG]: https://github.com/zuizui0223/adaptive-gain/blob/f6442b1aefca3c18f9966f5565ccb92d82fdb371/results/20261203_regional_lineage_shock/pair_covariance_verified_job_log.json
[Efig]: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/integrated_figures/figure_data.json
[Esource]: https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/FD_ADAPTIVE_GAIN_SOURCE_AUDIT_20261204.md

[E130]: https://github.com/zuizui0223/fd/blob/aa08e560b6034cf4949844956180a4cfaddec470/results/20261203_regional_lineage_shock/resource_niche_verified_synthesis_20261206.json
[E131]: https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json
[E136]: https://github.com/zuizui0223/fd/blob/b4ff5805f28d85541d09159ff9dcf4261b7cccbe/results/20261203_regional_lineage_shock/measured_resource_villavicencio_temporal_verified_job_log.json
[E141]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/results/20261203_regional_lineage_shock/somerset_genus_supply_transfer_verified_job_log.json
[E139]: https://github.com/zuizui0223/fd/blob/148b5e8c5ec19a63b6368ff6577702c80ea1c735/docs/FD_RESOURCE_NICHE_VERIFIED_SYNTHESIS_20261206.md


### Concurrent local morphology evidence retained

- [Archived bee local morphology and genus expectation][EBeeLocal]
- [Archived hummingbird local bill-dispersion benchmark][EBirdLocal]
- [Original-file acquisition failure before bird-genus calculation][EBirdAcquisition]
[EBeeLocal]: https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261128_external_euppollnet/eupolltrait_local_dispersion_verified.json
[EBirdLocal]: https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261201_external_hummingbird/local_bill_from_verified_job_log.json
[EBirdAcquisition]: https://github.com/zuizui0223/fd/blob/2170e628efe2a5b0273b8bfa984931b986193920/results/20261206_external_hummingbird_visitor_genus/source_recovery_content_api_from_verified_job_log.json
