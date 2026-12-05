# UK reward component decomposition — 2026-12-02

## Source overlap gate
Original source admission succeeded in Actions 46867585775. Both independently downloaded members agree. Old raw nectar and pollen tables have 942 and 1490 exact binomial names. Of 81 morphology/tube-matched taxa with positive measured pollen-grain count, zero are absent from the union of old reward names; same zero among 79 taxa with measured total or dicliny-corrected volume. This is a strict species-union exclusion, not a proof of duplicated measurements. **Do not call UK data an independent unseen-species replication.** The UK measured-source diagnostic remains useful as a sensitivity, but provenance overlap must remain unresolved.

## Fixed common cohort
Same 68 positive-nectar species with historical pollen observations and complete measured components (57 genera, 24 families). Pinned UK and Stage125 archives as in paired_uk.py. Five group folds, same species, folds and decoder for all outcomes. Fixed alpha=1 linear ridge on outcome-blind ordinal tube bins, not continuous length. Log10 component values. Tube bins represented: 0:24, 1:26, 2:18; fourth bin absent. No re-selection of the cue. Algebra: log grain count=log grains per stamen+log stamens; log total volume=log grain count+log mean grain volume; corrected total adds log dicliny factor. Maximum absolute log10 arithmetic discrepancy <5.1e-8.

| Target | Genus skill | Family skill |
|---|---:|---:|
| Nectar | .13050 | .05069 |
| Stamens | .12496 | .15386 |
| Grains/stamen | -.02013 | -.08117 |
| Mean grain volume | .00038 | -.00916 |
| Total grains | .01236 | -.01212 |
| Total volume | -.03858 | -.05091 |
| Corrected volume | -.03216 | -.04158 |

Skill=1-(mean standardized cue loss)/(mean standardized no-cue loss), fold-specific training variance. Same-mean-budget nectar allocation gains on the fixed cohort: count .034556/.017790; total volume .049289/.028630; corrected volume .047557/.025839 (genus/family). All fixed OOF group bootstrap 95% ranges for allocation include zero. The apparent positive count gain on this narrower complete-component cohort does not replace the original count-primary result on 70 species (family -0.0011).

## Exact decomposition of composite prediction gain
For additive log target, baseline and ridge residuals are sums of component residuals. Because same linear fit, features, alpha, folds, this is also the direct ridge on reconstructed total. Standardize all diagonal and cross terms by the composite training variance for each held-out row. For total volume:

| Terms | Genus | Family |
|---|---:|---:|
| Grains/stamen diagonal | -.019976 | -.072202 |
| Stamen count diagonal | +.029024 | +.040562 |
| Grain volume diagonal | -.000121 | -.005275 |
| Grains/stamen x stamens | +.004583 | +.009824 |
| Grains/stamen x grain volume | -.024212 | -.006856 |
| Stamens x grain volume | -.034250 | -.024004 |
| Sum | -.044952 | -.057950 |

The squared-loss cross terms are necessary: treating components' separate skills as additive gives wrong composite inference. Negative grain-volume cross-term sum is -.058462/-.030859. Across 68 species, Pearson correlation of log total grain number vs log grain volume=-.327623; median OOF training slopes per tube bin for log stamens -.2157/-.2015, log grains/stamen -.0776/-.0188, log grain volume +.0810/+.0892. Descriptive patterns compatible with component compensation; neither actual resource allocation trade-off nor causality proved. Selection, taxonomic dependence, floral reward measure and data overlap remain limitations.

Local execution succeeded; arithmetic and rowwise loss additivity assertions passed. JSON SHA256 6484e5daa7454b23240bc36d8d7fd22db4e4b1bbbddaf7d8744c270184d27480. Repro command: python research/floral_reward_uk/components.py <pinned UK artifact zip> <pinned Stage125 trait artifact zip> results.json. Import path adjusted for repository placement; original local script results preserved. No main edits.

Stop fine-grained pollen analyses here unless independently measured source or prespecified physiological hypothesis changes the evidence. Core result is target-dependent predictive information, not a robust adaptive gain in actual behavior. Next macro route: test composite resource/reward target definitions and receiver association with disjoint source/lineage support, without treating plant taxonomic occurrence as measured preference.
