# FD bidirectional trait-space conservation: verified PR180 results and contextual follow-up

## Verified parent results

PR #180, NHM replay runs 52548139385 and 52549221384 succeeded with identical
ecological panel values; Keasar & Bodner / EuPollTrait three-axis run
52549221880 (job 162586855440) succeeded. The aggregate JSON in
`results/20261230_global_bidirectional/verified_parent_job_log.json` is
reconstructed from completed Actions job logs, not independently downloaded
artifact ZIP bytes. No raw species-level or specimen records or coordinates.

- NHM: 156 plants, 116 bees, 1,068 deduplicated record/source/region keys.
  The primary 500 km comparison has 16 common regional pairs, below the
  predeclared support gate. Joint gains 2.48% (plant focal) and 7.05%
  (bee focal), but paired-difference genus-conditional reference tail .95.
- Independent author floral architecture: 459 plants, 231 bees, 9,408
  deduplicated provenance rows; 393 common pairs at 500 km and 101 at
  1,000 km. Both pass the parent descriptive support gate. Gains at
  500 km 1.66% / 4.54%; 1,000 km 2.52% / 5.48%. The raw difference is
  negative at both scales. The 500 km genus+frequency permutation expected
  2.33% / 4.66% (observed-minus-expected -0.68 / -0.12 percentage points).
  Relative gains depend on the encoding and do not establish intrinsic
  biological asymmetry.
- Exact two-tree author cohort: 389 plants, 205 bees, 8,128 deduplicated
  rows; 350 and 93 common pairs at 500 and 1,000 km. Both pass the same gate.
  Relative joint gains 2.36% / 4.39% and 2.41% / 6.03%. The directional
  differences are compatible with genus+incidence reference at both
  scales (centered tails .76 and .76). Combined genus/patristic/pool
  composition/distance model held-group MSE reduction over intercept-only
  44.61% and 35.01%, respectively. This is predictive comparison, not
  attribution to a particular mechanism.
- Same literal-source comparisons have only 3 and 2 source weight groups
  at the two scales (below source support gate). At 1,000 km the raw
  direction of the difference reverses on this subset. The matched NHM
  versus author intersection is only 25 linked plants, 85 bees and
  434 rows; not evidence for interchangeable effects of trait definitions.

Interpretation: weak positive geographic conservation in both directions
on the full three-axis panel; raw relative-gain asymmetry is largely
compatible with the lineage/incidence reference. No beyond-lineage
asymmetry, actual pollination effectiveness, or independent publication
replication established.

## New follow-up, frozen before its outcomes

Replay identical publisher pins, 459/231/9408 pre-tree cohort,
389/205/8128 exact two-tree cohort and 350/93 pooled common pairs.
Do not change species, distance, quartet, weighting, or support gates.

1. **Separate lineage and recorded local community composition.** For
   each direction and the paired difference, compare five fixed models:
   intercept-only, log-distance only, distance + genus and patristic
   relative-gain contrasts, distance + recorded species/genus pool
   Jaccard, and full. Directional models use the partner side's recorded
   species/genus pool; paired model takes their differences. Train-only
   scaling, equal group weights, same rows and same successful folds.
   Compare held weight group and held endpoint spatial block; in block
   validation remove every training pair incident on the held block.
   Report incomplete folds, nested MSE gains, not unique causal fractions.
2. **Provenance-disjoint sensitivity.** Literal database-by-cell webs;
   compare different database labels with nonempty recorded DOI sets
   on both sides and no exact DOI intersection. Require the same spatial
   separation, shared focal identities, mutually exclusive partners and
   both-direction pair gate. Equal weight to literal source-pair group,
   then pairs within group. Different labels and absence of common known
   DOI do NOT guarantee study independence; missing DOI on some records
   may remain. Report the original gate unchanged and all failures.
3. **Trait combination linkage.** Same graphs, same 199 genus+incidence
   strata permutations: contrast coherent reassignment of whole phenotype
   tuples against independent reassignment of individual axes. The latter
   preserves stratum marginal trait distributions but breaks covariance.
   Report observed, expected, tails, coherent-minus-axis expected gap;
   no inference of physiological interaction or additivity solely from
   this comparison. No outcome-selected axis.
4. **Source leverage.** Rebuild full pooled webs after excluding each
   database with at least 10% of verified exact-tree deduplicated provenance
   rows (defined before new outcomes) and the parent-defined opportunistic
   label exclusion (iNaturalist/EuPPollNet/Lanuza). Fixed pointwise
   support/conditional diagnostics, same scales. Do not lower gates.

Original plant flower shape and symmetry data are the exact publisher
supplement from Keasar & Bodner (2025), 10.1002/ajb2.70125, plus original
EuPollTrait, GloBI, and two exact-tip trees listed in PR180. No project
flora or private traits. Cache only the original verified public GloBI
bytes, no raw data artifact. Report no-go as no-go; no existing manuscript
changes or merge decision.

Workflow: `external-global-bidirectional-source-context.yml`.
Artifact: `global-source-context`, progressive aggregate JSON.
