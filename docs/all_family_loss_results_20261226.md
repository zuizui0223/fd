# All-family size-selective visitor loss — executed results, 2026-12-26

Verified successful run https://github.com/zuizui0223/fd/actions/runs/51880385729; commit 919ce4aaea26d0e43d3e09b9fabef1bbb1e23487. Initial workflow syntax failure fixed before analysis. Fixed eligible support 496 networks, 55 families, 312 species, 15 source groups, 1669 plant-network records (787 radial, 882 bilateral); conservative 1542 records. Same plant/web roster support across three bee pre-removal scenarios.

## Primary 50% network species removal
Contrast: large-first minus exact-count random in uncovered original visitor fraction (nearest survivor >0.25 log2 ITD, all missing counted uncovered). Below are within-web bilateral minus radial differences in conservative 262 mixed webs and 14 independent source groups.

| Bee removal | Total excess | Local-count reference contribution | Identity excess after local count | SE total | SE identity |
|---|---:|---:|---:|---:|---:|
| all | .31631 | .30465 | .01165 | .06674 | .01960 |
| noBombus | .25547 | .25917 | -.00370 | .05500 | .00726 |
| no4 | .23940 | .23130 | .00809 | .05864 | .00338 |

Total contrast positive in 12/14, 13/14, 12/14 sources. All-mode ~96% of contrast accounted for by local-count reference; this includes baseline roster geometry, not only loss count. Identity component is small and inconsistent; 0.5 log2 ITD threshold yields .00849/-.00550/.00418. Complete recorded roster loss penalty difference .29287/.25003/.21625. Between-symmetry contrasts also positive at 25% and 75% loss (.1060/.2924 all; .2035/.1399 noBombus; .1869/.1023 no4).
 
Excluding Fabaceae: 158 mixed networks, 13 groups; symmetry contrasts .10771 (SE .11743), .03464 (.09835), .06350 (.10396). This is smaller but not a strictly paired before-after attenuation because the mixed-network support changes; cannot attribute the magnitude difference exclusively to Fabaceae. Within-family same-web comparison has only seven mixed networks, six groups, and unstable estimates. Neither independent symmetry effect nor independent corolla opening effect established.

## Family-specific size-selective excess (source-balanced raw family results; not mutually matched webs)

| Family | all | noBombus | no4 | groups |
|---|---:|---:|---:|---:|
| Fabaceae | .3595 | .3271 | .2700 | 14 |
| Lamiaceae | .3608 | .2703 | .2157 | 11 |
| Boraginaceae | .2040 | .1930 | .2121 | 9 |
| Campanulaceae | .0608 | .0970 | .0155 | 9 |
| Plantaginaceae | .0184 | .0015 | .0608 | 12 |
| Ranunculaceae | -.1098 | -.0673 | -.0206 | 13 |
| Caryophyllaceae | -.1285 | -.0937 | -.0817 | 8 |

Family-specific estimates differ in web support; they are not a controlled cross-family contrast. Cistaceae positive but two independent groups only.

## Model comparison exact plant-tree tips, source held out
Conservative 1274 records in within-web fit across 14 source groups. Symmetry coefficient in total excess (richness only / +10 plant PCoA / +community mean visitor genus size and within-genus size):
all .3386/.2619/.0752; noBombus .3064/.2458/.0452; no4 .2933/.2393/.0006. On fixed same support, held-source MSE gain of adding symmetry after full size composition model -0.22%, +0.23%, -0.36%; after plant PCoA but before size components +4.27%, +3.35%, +1.76%. Exact-tip PCoA is a sensitivity and not full covariance. Identity-excess symmetry coefficients near zero in these models. Conditional size composition is descriptive not causal mediation.
NHM direct shape overlap limited to 73 plant-network records (70 campanulate, two calyciform, one rotate); no stable adjusted opening/form comparison. Preserve this gap, no inferred force.

Interpretation: larger-visitor targeted shocks disproportionately remove the observed visitor roster of bilateral flowers, concentrated in taxonomic lineages such as Fabaceae and Lamiaceae. Additional lack of analogues beyond the local-count reference is much smaller. The data do not establish intrinsic symmetry/architecture causality, pollination effectiveness, rewiring, or plant reproductive outcomes. Frozen manuscript unchanged.
