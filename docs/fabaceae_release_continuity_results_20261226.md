# Fabaceae pollen-release / opening: executed results (2026-12-26)

Exploratory follow-up only; no change to the frozen manuscript.

- Run: https://github.com/zuizui0223/fd/actions/runs/51885606229 (success).
- Code/data commit: 9feb47213cf39e027defb7c15409221dfbbad357; artifact 17887921422.
- Source table: 42 species-level entries; 21 matched in the intake. Fixed size panel: 426 plant-web rows, 262 webs, 18 plants / 13 genera, 14 source groups. Measured-mouthpart panel: 248 rows, 169 webs, 14 plants / 11 genera, 10 source groups. These are panel totals, not independent replicates for each contrast.
- Galloni et al. (2007) primary observation reference is Table 1, not Table 2. Opening labels are derived in part from release-class definitions. Joint design rank equals release-only rank (5), so opening and release are not separately identifiable. Single opening occurs only in explosive records on these panels.

## Fixed-support single minus repeat contrast
The source-weighted within-web contrast has 44 webs (14 species, 10 genera) in size_all, 23 webs (12 species, 9 genera) in measured panels. Larger values of extra_uncovered indicate more uncovered original visitor morphologies under largest-first versus uniform random removal of the same number from the network. No rewiring. P values below are exploratory two-sided spectral-surrogate null P, 199 draws, unadjusted for multiple contrasts. Plant species GLS uses exponential patristic covariance; report lambda=.5 with richness adjustment when indicated.

| Panel / metric | Within-web contrast | Null P | Plant GLS + richness | Joint null P |
|---|---:|---:|---:|---:|
| Size all, redundancy | -0.184 | .785 | -0.052 | .705 |
| Size all, extra uncovered (50%) | -0.239 | .275 | -0.113 | .725 |
| Size measured, extra uncovered (50%) | -0.415 | .025 | -0.50 | .005 |
| Joint measured, log2 mouthpart length | -0.990 | .015 | -0.561 | .035 |
| Joint measured, redundancy | +0.056 | .440 | -0.01 | .840 |
| Joint measured, cross-genus redundancy | +0.149 | .050 | +0.14 | .030 |
| Joint measured, extra uncovered (50%) | -0.410 | .030 | -0.49 | .005 |
| Joint measured, exposure component (50%) | -0.438 | .020 | -0.49 | .005 |
| Joint measured, identity component (50%) | +0.029 | .210 | +0.01 | .665 |

The measured subset indicates lower *excess* vulnerability for explosive/single flowers, not greater resilience in an absolute sense; the exposure component dominates (the number of local visitors removed), rather than special morphological replacement. Size-only on the same measured roster reproduces the difference, so it is not attributable to mouthpart information itself. In the broader size panel the difference is not supported. After excluding Bombus, joint GLS+richness extra-uncovered is -0.13 (P=.38); after excluding Bombus, Lasioglossum, Apis and Megachile together it is -0.38 (P=.025), on fixed support. These are not monotonic effects; the latter does not rescue the failed robustness checks.

Mouthpart length remains negative after excluding Bombus (-0.589, P=.010) or all four genera (-0.551, P=.020, adjusted GLS). However, removing Medicago changes the unadjusted common-support mouthpart contrast from negative to +0.11, and the measured extra-uncovered contrast to +0.07 (also reverses in broad size panel to +0.15). Therefore no genus-general effect can be claimed. Direct-evidence-only joint contrast has only 8 common webs; extra-uncovered -0.389 descriptively.

## Continuity and finer release classes
Requiring at least two retained visitors in all visitor-exclusion modes leaves only 11 comparable webs in broad-size and five in measured panel for the opening contrast, insufficient independent taxa/source groups for GLS under the predeclared gate. Descriptive joint nearest distance -0.03 (P=.76), maximum MST gap -0.15 (P=.445); no continuity support. Piston vs brush has 13 broad-size common webs and four measured common webs, fails the independent taxa/source gate; piston vs valvular has no common web. Secondary vs primary also fails the gate. Do not turn nominal P values in these under-supported contrasts into affirmative findings.

## Interpretation / next priority
Mechanism differences are promising as hypotheses but not established as general determinants of continuity or functional redundancy. The vulnerability signal is roster- and Medicago-dependent; it is not evidence of true pollination loss, fitness loss, causal opening force, or adaptive rewiring. Morphological redundancy is defined as an observed visitor having another within 0.25 log2 units on each measured axis (sensitivity 0.5), not demonstrated replacement of pollination. Next collect additional independently replicated single- and repeat-opening lineages, directly measured mouthparts, and independent mechanical traits (opening force, entrance width, keel geometry, and flower-specific pollen deposition). Retain this as exploratory, not a manuscript headline.
