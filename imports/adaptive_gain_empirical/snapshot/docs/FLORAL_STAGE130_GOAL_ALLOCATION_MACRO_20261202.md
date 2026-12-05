# Stage130 — allocation, not merely stopping: regional diagnostic (2026-12-02)

## Completed actual archive replay
Stage129 CI 46852819661 succeeded on original 82 species (68 genera, 28 families). Artifact 15590391708 SHA256 1bee76215cdaf594162433bf53a7876f67fc1db0e17e78809930b8bfc302fa42. Stage121 archive 15172455309 SHA256 2c4f13aed29d331488c3225a742a97327ce2d39f4bdf42c19e39bf90186c3a6a. Local execution passed all three tests and reproduced fold gains exactly (tolerance 1e-10). Result JSON SHA256 1fe2f9f6f9e01c7e26ea299e31d843f6c54cb6b10d04d49fb8063953949d3f2e.

At optional cost .10, genus gain .021883849 = nectar .066485 + pollen -.044601 + cost 0. Family gain .126923790 = nectar .130360 + pollen .006320 - cost .009756. Hence saving cue count is NOT the general explanation. Genus mean count equal, family aware count higher. Exact-one switching negative in both; exact-two genus positive, family negative. At .05 genus improvement mostly cost saving. No universal positive switching effect.

## Two-goal one-cue identity
Let s_N,s_P be held-out normalized squared-error skills of tube prediction vs no cue. Both tasks equiprobable. Fixed goal-aware policy observes tube for nectar and nothing for pollen. Goal-blind random policy observes tube with probability 1/2 independently of target. Both use 1/2 cue on average, not the same realized count on each encounter. Their risk difference is (s_N-s_P)/4, independent of cue price c. Against hindsight best of always-tube and never-tube, difference is min((s_N-c)/2,(c-s_P)/2), strictly positive iff s_P<c<s_N. This elementary algebra is an interpretable diagnostic, not a novel general decision-theory theorem.

## Regional replay
Use only Stage121 matched 82-species panel, 19 supported genus-held-out TDWG regions in 6 coarse geographic blocks, 2 family-held-out regions in 2 blocks. No new observation or reserved 37-region outcome access. Equal-region average within blocks, equal-block average across blocks, leave-one-block descriptive sensitivity. Repeated plant species across regions mean these are NOT independent replicates. Policy chosen from previously seen Stage129, not a prospective external test.

| Genus-disjoint metric | positive regions (mean-budget) | positive blocks | equal-block mean gain | leave-one-block min/max |
|---|---:|---:|---:|---:|
| transfer skill vs training mean | 18/19 | 6/6 | .077763 | .064723,.087122 |
| within-assemblage contrast skill | 18/19 | 5/6 | .053186 | .039603,.065847 |

Against the hindsight best region-common tube/none at c=.05, both metrics positive in 16/19 regions; equal-block gains .052861/.031577. At c=.10 both positive in 13/19; equal-block gains .045279/.021300. At c=.20 pair contrast is negative (-.026338). Two family regions positive at .10, insufficient broad support. Pair contrast uses test-centering only for scoring, not deployable acquisition prediction. Hypothetical prices and equal goal frequencies, not observed biology. These results are deterministic transformations of earlier skill asymmetries; they show a consequence, not independent corroboration.

## Next actual independent data candidate
Baude et al. 2025 DOI 10.1002/2688-8319.70045 reports 157 taxa shared with Baude et al. 2016 nectar data (many collected same time/place). Pollen EIDC 10.5285/0b454d53-dfe7-48fd-9e18-b683d004b159; nectar EIDC 10.5285/69402002-1676-4de9-a04e-d17e827db93c. Stage124 verified pollen file schema. Need acquire both original files, verify identity, restrict actual measurements and audit original compilation overlaps (species and citations), match floral units and separate per-day vs lifetime outcomes, preserve pollen volume vs number as distinct targets. Not yet acquired or analysed here. Filipiak paired same-row Stage123 yielded zero; cannot serve as paired independent confirmation without new justified evidence. No animal cognition, wind, real cost or fitness claim. Main unchanged.
