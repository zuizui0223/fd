# Directional genus turnover and conditional phenotype-pairing transfer

## Verified PR182 evidence

Run 52556318642/job 162611592125 completed successfully, artifact
18158619286; ownership run 52556318415 succeeded. The accompanying new
archive is an extraction of exact compact aggregate JSON records from
the verified run, not the independently downloaded full per-fold artifact.
The exact two-tree carrier cohort remains 389 plants, 205 bees and 8,128
provenance-deduplicated rows. The pooled 500/1,000 km webs yielded 39/22
graphs and 31,568/21,064 switches (not independent observations).

Regional holdout, all pooled switches, log loss:
| Scale | Chance | Lineage | Individual axes | Lineage + axes | Lineage + joint |
|---|---:|---:|---:|---:|---:|
| 500 | .693147 | .646954 | .673533 | .635924 | .633934 |
| 1000 | .693147 | .653347 | .679675 | .643730 | .643007 |

Regional + both-genus holdout matched within each successful fold but
not across regimes, all pooled switches:
| Scale | Switches | Units | Chance | Lineage | Individual axes | Lineage + axes | Lineage + joint |
|---|---:|---:|---:|---:|---:|---:|---:|
| 500 | 9987 | 10 | .693147 | .716589 | .704800 | .705398 | .713004 |
| 1000 | 6809 | 11 | .693147 | .725540 | .746711 | .742390 | .746669 |

No model beats chance probability (log loss) in supported both-genus
holdout all-switch or four-edge-novel subsets. Plant/bee-side trait
information increment beyond lineage is positive in all four regional
holdout all-switch panels, but joint feature increment small/mixed.
Source-region-DOI purged tests have only 6/5 supported source units,
below the eight-unit descriptive replication gate. No naturally unseen
all-genera support in pooled geographic holdout. No universal pairing
rule, functional equivalence, absence, or temporal turnover inferred.

An important limitation is that the regional-only and fully genus-purged
predictions were evaluated on different test cohorts and very different
training sets. The drop motivated the directional follow-up; it does
not by itself fix a genus-turnover effect separate from reduced data.

## New pre-specified matched factorial comparison

Replay identical sources, traits, both trees, graph scales, switch samples
and count assertions (also 60/36 source-cell graphs; 39,303/28,888 switches).
No changes to parent analyses. Estimate predictive transfer loss when
plant genera, bee genera, or both are held out. These are training-label
information restrictions, not ecological removals or interventions.

1. For each 2,000 km geographic block and each of four crossed genus-bin
   combinations, freeze the exact same test switches as PR182. Apply
   both the original deterministic partition and one independently fixed
   hash partition; report separately, not pooled as new replicates.
2. Four training regimes: geography-only; geography + plant-side genus
   bin excluded; geography + bee-side excluded; geography + both excluded.
   Both excluded is nested in the other three. Within each training
   graph, sample all regimes to the same minimum eligible switch count;
   choose using a common outcome-blind random ranking. All four use the
   exact same graph set and equal per-graph switch counts. This controls
   the training budget and graph identity/weights, not every aspect of
   training composition; bin exclusions deliberately change composition.
3. Verify zero fitted genus overlap on each excluded side. Separately
   restrict evaluation to test switches with all four genera actually
   present in matched geography-only training and both allowed-side
   genera actually present in the relevant one-sided training. Evaluate
   all and this exact-realized factorial subset on identical rows for
   all regimes. Four-edge-novel subsets are relative to every observed
   outside-region graph, not only sampled training switches. Missing
   exact support is explicit, not imputed.
4. Same chance, lineage, individual-axis, lineage+axis and lineage+joint
   feature bases and fixed ridge penalty .01, train-only scaling and
   optimization from PR182; no retuning. Also audit nearest fitted
   species in standardized joint phenotype distance and scaled patristic
   distance separately on each side. Proximity is descriptive, not
   additional model input.
5. Paired log-loss contrasts: plant purge vs neither, bee purge vs
   neither, plant vs bee single purge, both vs neither, and difference
   in differences. Positive loss contrast = worse predictive transfer.
   Average switches within test graph, graphs within fold, successful
   bin folds within region, then equal regions. Unit direction/count
   and range, not independent-switch p-values. Fixed train viability
    >=100 switches, >=3 training graphs, >=10 test switches in each fit and each evaluated endpoint subset (candidate subset counts retained);
   >=8 evaluation blocks for descriptive replication. The same successful
   folds and exact test switches for every model/regime; retain failures.
   Literal-source-by-cell graph construction is a sensitivity at the
   same geographic holdouts, not independent-source validation.

Do not interpret conditional recorded-vs-unrecorded matched choice as
biological absence, visitation effectiveness, or actual temporal change.
A larger plant- or bee-purge penalty under a given model is a stronger
dependence on training information about that side under the matched
sampling design, not a causal asymmetry or proof of intrinsic biology.
If both/one-sided loss differences do not replicate across the fixed
partitions/scales, retain that negative result. No manuscript or main
changes. Actions uploads aggregate full fold metrics and compact logs.
