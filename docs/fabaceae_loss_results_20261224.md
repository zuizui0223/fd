# Executed loss results (centering-audit rerun verified successful)

First run https://github.com/zuizui0223/fd/actions/runs/51517543839, artifact 17740002345. Rerun for mechanism-null centering audit https://github.com/zuizui0223/fd/actions/runs/51517879072. Both runs successful. Simulation results verified identical; first-run source-centered null superseded by the corrected rerun (code commit 8e278c8e089740769099b9d6bf60e2c9b2199539).

Fixed support 297 annual networks, 528 Fabaceae plant-network records, 14 source groups (same rows in all/noBombus/no4). Paired other bilateral comparison 134 networks, 10 groups.

## Fifty percent nominal network species removal
Fraction of original visitor roster whose nearest survivor is farther than 0.25 log2 ITD (no survivor = uncovered):

| Mode | Random | Large-first | Small-first | Phylogenetically clustered | Whole-genus | Count-matched random to whole-genus |
|---|---:|---:|---:|---:|---:|---:|
| all | .3920 | .7406 | .2811 | .4317 | .4262 | .3877 |
| noBombus | .4303 | .7553 | .2146 | .3851 | .4166 | .4157 |
| no4 | .5003 | .7602 | .3073 | .4569 | .4672 | .4596 |

Largest-first minus exact-count random (source-group SE): +.3487 (.0264), +.3250 (.0399), +.2599 (.0270). All-mode 15 leave-one-plant-genus-out values +.3127 to +.3711; noBombus +.2779 to +.3547; no4 +.2284 to +.2843. All positive. All-mode original recorded visitors lost .5412 random vs .7677 large-first; complete loss .2401 vs .5154. Conditional nearest-gap .3594 vs .7186 log2 ITD. Nominal 50% rounding yields mean network-level loss .5346, identical across exact-count scenarios. Whole-genus vs matched random +.0385 (SE .0143), +.0009 (.0110), +.0076 (.0075); the excess is not robust to Bombus removal. Phylogenetically clustered vs random +.0397 (.0234), -.0452 (.0187), -.0433 (.0179); do not assert general phylogenetic collapse.
 
## Common-web family comparison
At nominal 50% all-mode, Fabaceae minus other bilateral complete visitor loss +.0792 (SE .0343) random and +.2140 (.0478) large-first. After no4 +.0329 (.0456) random and +.1082 (.0249) large-first. Uncovered roster difference +.0240 (.0238) random / +.0901 (.0574) large-first all-mode. This is descriptive family contrast, not an experimentally identified causal effect of flower architecture.

## Mechanism source coverage
17 annotated plant species occur in the exact-tip Fabaceae pairs (244 pair-network observations; previous 24). After within-web centering: 174 observations, 38 networks, seven source groups; mechanism contrast varies in five sources, same-genus indicator only three, so conservative predeclared primary joint model is still unsupported. In weaker within-source comparison 240 pairs, 104 networks, eight groups, different mechanism slope +.1211 (SE .0732) for mean size gap; leave-source MSE reduction +0.24%. Bombus and no4 modes do not improve size prediction. Explosive mismatch slope +.2046 (.1027), all-mode size MSE reduction +4.26%; gains reverse after removing Bombus or top four genera. Omit secondary clover annotations: independent same-genus variation only one source, so insufficient. Source-specific force audit four species, no force model. No independent effect established.
 
All outcomes are hypothetical observed-visitor roster deletion with no rewiring; not pollination service, visitation rates or reproductive success. Conditional morphology metric and complete roster loss should both be reported. Manuscript unchanged.

Corrected source-centered spectral-rank size-null two-sided p values (all/noBombus/no4): mechanism mismatch .230/.518/.200; explosive mismatch .124/.854/.872. Verified partial-slope equality with fitted coefficients; no robust mechanism effect.
