# Directional genus turnover: compare at common novelty severity

## Verified PR183 results

Run 52560387047/job 162625781853 succeeded, artifact 18162477094,
ownership run 52560386865 succeeded. The new result archive preserves
the exact compact JSON records from the job log, with artifact receipt,
not the independently downloaded full artifact. All four panels
completed. No main or manuscript change.

Under matched training graph and per-graph sample budgets, the strict
exact-realized factorial subset gives the following joint-model
directional log-loss penalties. Positive bee-minus-plant indicates
greater dependence on fitted bee-genus information.

| Scale | Graph | Genus partition | Test switches | Units | Plant purge | Bee purge | Bee minus plant |
|---|---|---|---:|---:|---:|---:|---:|
| 500 | pooled | parent | 3911 | 9 | .03879 | .08538 | .04658 |
| 500 | pooled | replicate | 5465 | 9 | .02064 | .04378 | .02314 |
| 500 | source-cell | parent | 4774 | 9 | .04300 | .07048 | .02748 |
| 500 | source-cell | replicate | 6764 | 9 | .00011 | .04088 | .04077 |
| 1000 | pooled | parent | 2591 | 10 | .00292 | .10794 | .10502 |
| 1000 | pooled | replicate | 3691 | 10 | .01443 | .03761 | .02318 |
| 1000 | source-cell | parent | 4025 | 10 | .04500 | .06117 | .01617 |
| 1000 | source-cell | replicate | 5054 | 10 | .00973 | .05213 | .04240 |

All eight strict-panel point estimates have the same direction;
all are supported by at least eight geographic evaluation units,
but are correlated sensitivities of the same underlying data,
not independent studies. The axis-only model is less consistent.
Four-edge-novel strict subsets are below the prespecified unit gate.

Critical limitation: different novelty severity across sides. In the
500 km pooled parent strict subset the nearest fitted species distance
on the purged side averages .01408 for plant trait distance, .10131
for bee trait distance; normalized patristic distances .25406 and
.65431, respectively. Distances are side-specific metrics, not physical
equivalences. The asymmetry cannot establish intrinsic dependence on
bee side after a severity-matched turnover. PR183 supplies a descriptive
directional result, not a causal or temporal replacement event.

## Freeze new severity-matching analysis

Replay exact same sources, carriers (389 plants, 205 bees, 8128
provenance-deduplicated records), model feature bases, ridge penalty,
held regions, switches, genus bins, matched training draws and all four
fit viability checks. Assert exact PR183 strict test counts and unit
counts plus its unadjusted joint-model bee-minus-plant penalty within
1e-4. No refitting with outcome-selected thresholds.

1. For each test species, compute its actual minimum trait distance
   and patristic distance to fitted species on the purged side. For
   each focal species build an outcome-free reference from the complete
   fixed external carrier panel: one nearest distance to each other
   genus, equal genus weight. Midrank the actual nearest distance
   in this reference. Use the mean of the two involved species' ranks
   within a switch. Compare two calibrated dimensions (trait and
   patristic novelty); raw ranked-trait RMS and max-scaled patristic
   distance also retained. A rank is relative to each side's own
   empirical geometry, not equivalent physical or temporal distance.
2. Primary common test context: exact-realized factorial switches.
   Compute each single-purge loss relative to its own same-switch
   geography-only matched baseline. Same-switch comparison retains
   switches with both rank gaps <= .10; .20 sensitivity. Additional
   absolute trait-distance gap <= .05 sensitivity. No using the
   outcomes when determining membership.
3. Complementary coarsened exact matching (CEM) within each held
   test graph and fold: common trait and phylogeny rank bins of
   width .10 or .20, use only common strata and weight each arm
   to the minimum stratum count, equal-weight eligible test graphs.
   In a separate sensitivity also bin absolute trait distance at
   the same width. This may involve different switches per arm but
   each penalty still has its own same-row baseline. Report candidate
   common support, count retention, pre/post continuous imbalance,
   graph support and effective switch counts (full artifact).
4. Four-edge-novel strict subset is secondary, not a way to claim
   independent confirmation. The parent fixed minimum 10 evaluated
   switches per arm per fold and >=8 geographical units remains.
   Require sufficient common support; lack of overlap is a result.
   Average eligible bin folds within region and regions equally.
   Summarize penalties for lineage, axis-only, lineage+axes and joint
   models plus chance check. Unit direction/count/min/max, not
   independent switch p-values. Separate partitions and scales.
5. Interpretation: if the common-support penalty asymmetry survives,
   support for asymmetric predictive dependence at comparable
   measured novelty. If attenuated or unsupported, do not claim
   intrinsic visitor-side sensitivity. Matching is on measured traits
   and scaled phylogenetic ranks, not complete ecology or causal
   intervention. Observed links versus crossed unrecorded alternatives
   are not true absences, effective pollination, actual extirpation,
   or temporal replacement.

Synthetic tests cover midrank references, graph-stratum balance, no
overlap, matched training folds, loss arithmetic and rollup. Full
aggregate fold results in Actions artifact. New analysis in a stacked
draft PR only; existing parent analyses and manuscript untouched.
