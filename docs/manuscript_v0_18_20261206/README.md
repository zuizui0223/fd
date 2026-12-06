# FD × Adaptive-gain integrated manuscript v0.18

6 December 2026. Author-review revision of the single integrated empirical paper. The primary PR125–127 estimates and all 24 sensitivity configurations are preserved. Later completed diagnostics are included with their different cohorts and endpoints stated explicitly. No successful empirical analysis was rerun for this revision.

## Read first

- [Editable manuscript](FD_AG_manuscript_v0_18.docx) and [review PDF](FD_AG_manuscript_v0_18.pdf).
- [Complete manuscript source](FD_AG_manuscript_v0_18.md).
- [Main Figures 1–4](FD_AG_main_figures_v0_18.pdf) and [supplementary Figures S1–S4](FD_AG_supplementary_figures_v0_18.pdf), with [complete English captions](FD_AG_figure_captions.md).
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

`package_manifest.json` records packaged file sizes and hashes, excluding itself. Final export and cumulative package checks are in `audit/final_package_checks.json` and `FD_AG_manuscript_v0_18_export_QA.json`. Earlier reconstruction audits describe the preserved PR143 head `8215daa4783b7dfebba8ad0e826f50a62846f5dc`; `audit/local_morphology_integration.json` records the subsequent focused integration. Internal document-render page images are excluded from the repository.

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
