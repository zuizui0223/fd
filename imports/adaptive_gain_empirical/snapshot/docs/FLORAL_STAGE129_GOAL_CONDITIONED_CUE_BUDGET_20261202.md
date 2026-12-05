# Stage129 — goal-conditioned information acquisition versus within-encounter routing

Stage128 failed to show transferable receiver-class adaptive gain. Do not rebrand it as evidence for animal cognition. Here the reward task is known **before** acquisition. A shared subset may use different decoders for nectar and pollen; the goal-aware policy may also select different subsets. Both have exactly the same candidate cues and loss scaling.

## Completed descriptive receipt, 2026-12-02

SHA-verified Stage120 artifact 15089720778, 82 matched species. Relative MSE to each goal's archived no-cue loss; equal mixture of tasks; illustrative price 0.1 per cue. Policy fixed retrospectively: tube for nectar, no cue for pollen. Compare with the best common policy in hindsight among the five archived models (including no cue). No fresh model fitting or independent confirmation.

| holdout | common | goal-aware | common minus aware | positive folds |
|---|---:|---:|---:|---:|
| genus | 0.9812364962 | 0.9186494264 | 0.0625870698 | 4/5 |
| family | 0.9983591891 | 0.9360328405 | 0.0623263487 | 4/5 |

Pooled open cost intervals (interior): genus (0, 0.2627011472), family (0, 0.2279343191). These use test outcomes and hypothetical prices, not estimated ecological thresholds. Receipt JSON SHA256 0050c9a66b75813451b8345edd63e54999933e4ad1529d87ca93870b1e32b649. Source artifact SHA256 d2699b1fded51adab805b3657bff5434bbde19565686f2421fd348ab7dcea381.

## Nested comparison — implemented, not yet source-executed at initial commit

Separate decoder per goal in both policies; fixed Ridge 5, training-only standardization/encoding, normalized squared loss by training variance. Outer five-fold genus/family, inner three-fold group CV. Primary diagnostic at exact budget 1; exact budget 2 separately; optional acquisition with cost 0,.05,.10,.20. Thus goal-specific identity switching can be distinguished from unequal acquisition quantity / stopping. Select all cue subsets in the inner folds only; outer observations never select policies. Same complete-case morphology for both tasks. Require >=60 species, 10 groups, 12 per symmetry class. Retain all grid values, nulls, baseline, fold choices. No outcome-directed revisions. Three local synthetic unit tests pass. Pollen source labels absent: no publication independence or source-disjoint claim. These are compiled reward traits, not learned bee cue choices, measured costs, realized preference, or evolutionary fitness.

Original study Keasar & Bodner, DOI 10.1002/ajb2.70125 already analyzed morphology and reward. The method-specific contrast is exploratory. Main unchanged. Original supplementary files not accessible in local runtime (DNS failure). Source execution requires a separate GitHub Actions run; no positive claim before actual results.
