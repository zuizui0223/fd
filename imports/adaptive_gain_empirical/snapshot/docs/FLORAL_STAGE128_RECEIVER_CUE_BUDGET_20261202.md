# Stage128 — conditional cue budget for recorded receiver class (2026-12-02)

Uses the original Stage125 derived artifact 15582427853, SHA256 7483332ca3ff20df86902ba4278f976a7a9633246bf7ade5f263f990c3903b32. Noori et al., Zenodo 18303036, CC BY 4.0. 399 plants, 239 genera, 60 families, 4 literal source labels, 577 plant-source rows. Source-balanced/class-balanced log loss; best fixed pair versus outcome-contingent second cue using the same two-feature budget and identical smoothed categorical estimators. Nested grouping. Recorded Apidae class, not a bee's reward, availability, preference, behavior or biological absence.

Actual local result, independently replayed on 2026-12-02 with byte-identical JSON (SHA256 2e91a299bd3a5abcd631592f317d4c42583ed67e7f3a4f036a2e7f34c0f6d364). Three fixture tests passed.

| Holdout | Fixed log loss | Conditional log loss | Fixed minus conditional | Positive folds |
|---|---:|---:|---:|---:|
| genus | 0.700788 | 0.704269 | -0.003481 | 2/5 |
| family | 0.723899 | 0.718961 | +0.004938 | 3/5 |
| source and genus | 0.725968 | 0.738744 | -0.012776 | 0/4 |

No cue baseline log(2)=0.693147. Neither policy improved on average over this reference. No transferable conditional advantage. Source labels are not verified independent publications. Preserve negative result; no threshold search.

Replay: python research/floral_macro_stage128/receiver_cue_budget.py stage125-global-receiver-portfolio.zip result.json
