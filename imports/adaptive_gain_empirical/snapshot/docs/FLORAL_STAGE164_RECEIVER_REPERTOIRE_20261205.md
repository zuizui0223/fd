# Stage164 — distinguish joint floral states within plants, within bee species, and across bee species

## Verified Stage163
Science run 47470219090 and generic test completed success; result artifact 15911266709 reported SHA256 97df16432c9a3e7c5cbdd1dd72cc99af94dc1e360d53f1df25173a1c9bb0e815. 142 nonholdout regions, 19428 distinct links; stress-tested four species share .170373 all links/.102035 excluding iNaturalist. No robust complementary four-species allocation advantage. No cognition imputation.

## Actual local Stage164, exact source-based calculation
Verify original Stage129 artifact and prior split and coordinates hashes. Exclude all 37 old holdout IDs. Join 3798 exact joint hue/tube carriers; 1414 distinct nonholdout regional bee-plant links, 80 regions. Evaluate pooled regional networks and region-by-source graphs separately; exclude-iNaturalist sensitivity is not all opportunistic-provider removal. Source labels are not independent studies. Analyst-selected exploratory eligibility >=5 plants, >=5 bees, >=3 family-qualified plant genera, >=2 documented state combinations. No eligibility threshold rescue. Minimum 30 regions and eight 30x60 blocks for descriptive geographic support.

For each target observed hue/tube pair, A=bee species with at least one recorded host sharing hue, B=species with at least one sharing tube, J=species with at least one host sharing both. J subset A intersect B. Uniform m distinct bee species sampled without replacement, q(k)=C(N-k,m)/C(N,m). Both marginals represented = 1-q(|A|)-q(|B|)+q(|A union B|); both represented in at least one same bee species repertoire = 1-q(|A intersect B|); joint state represented =1-q(|J|). Partition into joint, same-bee split across plants, different-bee-only split, missing marginal. These are exact virtual draws from recorded species rosters, not individuals, access, loss, pollination, or floral sensory equivalence. m=1,5 fixed. Target species frequency and equal observed joint-state weights, equal graphs within region then equal regions. Exact m=1 conditional reference permutes intact hue/tube labels among plants within uniform, plant genus, and plant genus x exact observed plant degree groups; keep graph and label counts fixed. For each bee, no hit for event is product of hypergeometric absence probabilities across groups, joint label permutation preserves both traits. Expected reference only, not coherent global permutation or independent-region significance. Movable counts require >1 distinct joint state within group. Exhaustive tiny sample/permutation checks pass. No m5 conditional claim.

| scope/grain | eligible regions/blocks | m1 joint | m5 joint | m5 within bee split | m5 between bee split | m5 missing | m1 genus-degree joint residual |
|---|---:|---:|---:|---:|---:|---:|---:|
|all, region|30/5|.333053254|.785996043|.026690417|.030782586|.156530954|.000246914|
|all, region-source|26/5|.341534475|.803739671|.028484212|.024430394|.143345722|-.000284432|
|no iNat, region|5/4|.317852065|.759145887|.030485851|.016731327|.193636935|0|
|no iNat, region-source|5/4|.317217144|.757187426|.030485851|.016731327|.195595396|0|

All four fail geography gate. All region pooled 340 plant incidences, only 12 in 5 graphs movable under genus-degree, positive residual in 1 region, block deletion [0,.0002849003]. Source-specific 315 plant incidences, 14 movable in 6 graphs, positive residual in 1, deletion [-.0003081343,0]. Excluding iNaturalist zero movable plant incidences in both grains. Equal-state m5 joint .692937057 (all pooled) versus .785996043 species-weighted, not a new mechanism. Residual near zero does not establish absence of trait effects where null has almost no movable labels. All results descriptive, no independent inference.

## Single-panel support audit, same graph eligibility, not joint estimates
Actual local counts using each original trait panel separately, no joining imputed carriers:
| panel | pooled all regions/blocks | all movable plant incidence | pooled no-iNat regions/blocks | no-iNat movable incidence |
|---|---:|---:|---:|---:|
|hue|54/9|19|15/6|0|
|tube|69/11|223|21/6|13|
|shape|76/12|23|26/8|7|
|symmetry|72/10|10|24/7|4|
Source-stratified all region counts 50/68/73/71; no-iNat 15/21/26/24. Source-specific graph support retained in CSV. No-iNat every single panel fails 30-region gate; do not loosen joint controls to obtain a positive claim. The bottleneck is source-specific joint trait coverage and within-genus variation, not merely number of total links. Need independently documented multi-trait field networks before claiming floral cue-assembly mechanism. No new ecological claim from the already failed FD reciprocal receiver gate; preserve FD-owned manuscript. Local executed code /mnt/data/stage164/repertoires.py SHA256 fa0ba50aad24d86b92a64f8f2c9b98db29f31419e0252f36b24c9a001a96ee13, graph CSV fc8a563a073d5603be873fa1dc1f375bbf3896352889be58e75587d947959cc8, JSON 5e6d8f78cf7cc191a4a29f0d57aecbe185f906e3bd8f776c3928da68bee3e144, separate single-panel support CSV 3704be52af1de77732fbf9ecae7b8dee267d2fc841ea73db8dadf921d62c96da. Remote combines both local computations, factors flags helper, adds replay anchors. Remote replay pending; main, FD manuscript, routeability manuscript unchanged.
