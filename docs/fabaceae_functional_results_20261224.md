# Fabaceae functional case: 2026-12-24 executed result

Run: https://github.com/zuizui0223/fd/actions/runs/51491763630 (success).
Artifact: 17729431962; code commit 9b39cba61d14eac79d421f5d2c6eafe2768b651f.

## Fixed support / genus leverage
297 annual networks, 528 Fabaceae plant-network records across 15 plant genera. The same support is used for all, noBombus and no4. Fabaceae vs other known-family bilateral plants: 134 networks, 265 Fabaceae records, 10 connected source groups. Mean log2 ITD contrast (observed, genus-composition component, within-genus component):
* all: +0.12158, +0.18007, -0.05850
* noBombus: +0.14072, +0.20015, -0.05943
* no4: +0.11555, +0.17172, -0.05617

All 15 single-plant-genus omissions leave the paired-web contrast positive in all scenarios. All visitor mode: Trifolium additive +0.04768, Lotus +0.01502, Hippocrepis +0.01946, Medicago -0.05540. Spartium +0.05167 arises from only two records and one source group and is not a replication claim; removing it changes the paired-web contrast +0.0907 to +0.0680. Excluding Trifolium +0.0997 to +0.0804; excluding Medicago +0.1652 to +0.2020. After no4, excluding Spartium +0.0785 to +0.0558. Andrena +0.1002, Melitta +0.0815, Eucera +0.0650 in visitor genus share contrasts after no4; Hylaeus -0.0759. Composition shifts describe observed visitation, not pollination efficiency.

## Within-family plant phylogenetic distance
322 pairs, 55 webs, 8 connected source groups. Partial slope per 100 units of plant patristic distance for genus TV and absolute mean log2 ITD gap:
all +0.0128 / +0.1943; noBombus +0.0115 / +0.1286; no4 +0.0289 / +0.1649. Last-predictor leave-source size MSE gains -1.37%, -3.67%, -2.67%; spectral size-null upper p=.230/.404/.316. No reliable incremental phylogenetic signal. Omitting Lotus reverses the no4 size slope to -0.066; Ononis/Spartium omissions also attenuate it. Mechanism annotations for seven observed species, 24 exact-tip pairs across six source groups, but only three pairs within one informative network/group after within-web centering: mechanism effect not estimable. Do not equate pollen presentation with flower opening force.

## Hypothetical visitor loss
Independent extinction p=.5; observed, fixed margin, fixed margin plus genus counts, expected nearest analogue distance in log2 ITD, conditional on focal loss and at least one survivor:
all 0.39437 / 0.56537 / 0.40694 (416 records / 253 networks / 14 groups)
noBombus 0.33365 / 0.48891 / 0.33929 (325 / 209 / 13)
no4 0.25587 / 0.48711 / 0.27667 (206 / 145 / 11).
The genus-conditioned null reduces all-mode apparent buffering advantage from 0.17100 to 0.01257 (92.65% attenuation). For all mode, retention within 0.25 log2 ITD: observed .35078, margins .28490, genus-preserving .32916. Under correlated genus loss: .20276, .18321, .19025. Complete loss risks .11361 (independent species) and .15707 (correlated genera); these are hypothetical probabilities, not plants' extinction or actual pollination deficits. Buffer support differs by bee removal because at least two bee species are required; do not compare modes as matched treatment effects. All-mode margin-adjusted nearest analogue advantage +.1710, group-level SE .0424; genus-conditioned +.0126 (SE .0085). The latter is small and uncertain; 49 null draws exploratory. Hippocrepis, Medicago and Vicia show positive genus-conditioned advantages but genus-specific replication is limited. No selection of positive results into main manuscript yet.
