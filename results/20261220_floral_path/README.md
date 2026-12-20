# Floral morphology and bee size differentiation

Exploratory extension of #171. No causal interpretation. Same annual survey × coordinate, exact plant and bee tree matches, no genus imputation. Distinct bee species get equal weight. Outcome is between-roster mean absolute log2 ITD difference minus half the two within-roster means (including diagonals). Distance is the plant path length divided by 100. Retain sites with at least five plants and five bees before matching and at least four eligible plants after matching.

For each panel, center within web, weight surveys equally, webs equally within surveys and pairs equally within webs. Condition on the sum of inverse bee richnesses and absolute log richness ratio. Fit M ~ X + controls and Y ~ X + M + controls. Rows of paths are a, b, ab, total c, conditional c′. Each row gives estimate and 95% t jackknife interval deleting one linked source group at a time. Verify c = c′ + ab. Bootstrap gives valid draw count and 95% percentile interval for ab resampling source groups 3,999 times. Gain is proportional out-of-group reduction in centered MSE from adding M. Precision is conditional on observed taxa. Neither resampling scheme makes plant pairs independent. Multiple exploratory checks are unadjusted. Observed visits, seasonal overlap, sampling intensity, correlated plant traits and spatially variable morphology limit interpretation.

Wang et al. (Zenodo 6547106) unannotated binary symmetry mismatch uses the repository name and Note1 filters. Labels can reflect taxonomic assignments. The omit4 check also removes Asteraceae, Poaceae, Apiaceae and Brassicaceae. Natural History Museum plant-traits (10.5519/p3dm31kc) supplies absolute log2 ratios of reported corolla tube range midpoints. Shape uses discordance of the audited categories. Both averages symmetry mismatch and log2 length distance. Joint fits separate parallel paths on identical pairs, appending length a, b and ab to the five rows and summing both products for the decomposition.

Between drops congeneric pairs. Rich requires two or more matched bees per plant. Overlap adjusts for bee Jaccard similarity. PlantFE removes additive plant identity within webs, including the collinear inverse richness sum. Matched keeps all bees on the exact pairs still usable after removing Bombus. Contrast is matched minus noBombus indirect coefficient with paired group jackknife. Removing Bombus also changes richness and relative weights. No manipulation or causal identification is implied. Panels below five groups are coverage only.

FloRes (Baden-Böhm et al., 10.5061/dryad.djh9w0w29, Zenodo 6963646 Data.zip) uses median nonnegative numerical raw corolla values reported in mm per exact species, log2(1 + mm) and raw mm. No genus extrapolation.

## Interpretation

[GitHub Actions run 50589134944](https://github.com/zuizui0223/fd/actions/runs/50589134944), commit 00bae16c197d1a962a04a553526bc2239af0aefa. Rerun scripts/floral_path.py with the workflow environment. Numbers below are from the MED lines of this run.

The symmetry product is positive across the primary, between-genus, overlap, richer-roster and plant identity analyses. It is close to half the total slope only in the primary symmetry panel. The four-family exclusion is borderline under the jackknife. Jointly estimating symmetry and length in a much smaller subset gives a positive symmetry product but a negative conditional slope and uncertain total. Do not generalize a mediated fraction. Dropping Bombus on the same pairs reduces the symmetry product, though both matched estimates have broad intervals. Neither tube length nor raw FloRes depth yields a clear positive indirect path. This supports a trait-specific statistical association. Pollination performance and causal mediation remain untested.

## Estimates

| Panel | Plants | Webs | Pair records | Groups | a | b | ab [95% CI] | Total | Conditional | MSE gain (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| symmetry_main | 420 | 486 | 16894 | 15 | 0.24983 | 0.11795 | 0.02947 [0.00495, 0.05399] | 0.05905 | 0.02959 | 1.313 |
| symmetry_matched | 345 | 327 | 9500 | 14 | 0.25903 | 0.07075 | 0.01833 [-0.00500, 0.04166] | 0.07068 | 0.05235 | 0.250 |
| symmetry_between | 419 | 484 | 16565 | 15 | 0.26622 | 0.11966 | 0.03186 [0.00787, 0.05584] | 0.05653 | 0.02467 | 1.359 |
| symmetry_overlap | 420 | 486 | 16894 | 15 | 0.24531 | 0.10021 | 0.02458 [0.00329, 0.04587] | 0.03442 | 0.00984 | 1.075 |
| symmetry_rich | 240 | 214 | 4480 | 13 | 0.27408 | 0.08888 | 0.02436 [0.01078, 0.03794] | 0.06429 | 0.03993 | 1.963 |
| symmetry_noBombus | 345 | 327 | 9500 | 14 | 0.25744 | 0.03501 | 0.00901 [-0.00969, 0.02772] | 0.06873 | 0.05972 | -0.202 |
| symmetry_plantFE | 420 | 486 | 16894 | 15 | 0.23628 | 0.10779 | 0.02547 [0.00241, 0.04853] | 0.04765 | 0.02218 | 1.450 |
| omit4_main | 372 | 468 | 15263 | 15 | 0.23887 | 0.12044 | 0.02877 [-0.00009, 0.05762] | 0.06259 | 0.03382 | 1.084 |
| length_main | 190 | 447 | 10410 | 14 | 0.00470 | 0.03603 | 0.00017 [-0.00320, 0.00354] | 0.01622 | 0.01605 | 0.832 |
| length_matched | 155 | 268 | 5659 | 12 | 0.02044 | 0.01603 | 0.00033 [-0.00140, 0.00205] | 0.02153 | 0.02120 | -0.038 |
| length_between | 190 | 446 | 10165 | 14 | 0.00227 | 0.03376 | 0.00008 [-0.00418, 0.00433] | 0.01424 | 0.01417 | 0.735 |
| length_overlap | 190 | 447 | 10410 | 14 | 0.00265 | 0.03149 | 0.00008 [-0.00286, 0.00303] | 0.00648 | 0.00640 | 0.690 |
| length_rich | 129 | 209 | 3507 | 12 | 0.00823 | 0.01982 | 0.00016 [-0.00466, 0.00498] | 0.03619 | 0.03602 | 0.301 |
| length_noBombus | 155 | 268 | 5659 | 12 | 0.02742 | 0.01463 | 0.00040 [-0.00146, 0.00226] | 0.03504 | 0.03464 | -0.003 |
| length_plantFE | 190 | 447 | 10410 | 14 | -0.00791 | 0.02879 | -0.00023 [-0.00127, 0.00081] | 0.04145 | 0.04168 | 0.115 |
| both_main | 129 | 301 | 4697 | 13 | 0.11879 | 0.07918 | 0.00941 [-0.00205, 0.02086] | 0.00689 | -0.00251 | 1.620 |
| both_noBombus | 101 | 153 | 2254 | 11 | 0.21910 | 0.01547 | 0.00339 [-0.02597, 0.03275] | 0.03791 | 0.03452 | -1.512 |
| shape_main | 4 | 1 | 6 | 1 | – | – | – | – | – | – |
| joint_main symmetry | 129 | 301 | 4697 | 13 | 0.20953 | 0.18913 | 0.03963 [0.00696, 0.07229] | 0.00689 | -0.03304 | 3.292 |
| joint_main length | 129 | 301 | 4697 | 13 | 0.02806 | 0.01090 | 0.00031 [-0.00306, 0.00367] | 0.00689 | -0.03304 | 3.292 |
| joint_noBombus symmetry | 101 | 153 | 2254 | 11 | 0.27527 | 0.02391 | 0.00658 [-0.02114, 0.03431] | 0.03791 | 0.03061 | -1.594 |
| joint_noBombus length | 101 | 153 | 2254 | 11 | 0.16294 | 0.00445 | 0.00073 [-0.00908, 0.01053] | 0.03791 | 0.03061 | -1.594 |
| flores_main | 31 | 162 | 1712 | 12 | 0.11650 | 0.00483 | 0.00056 [-0.00245, 0.00358] | 0.00475 | 0.00418 | -0.489 |
| flores_noBombus | 25 | 57 | 608 | 8 | 0.13478 | 0.00328 | 0.00044 [-0.00671, 0.00759] | 0.04270 | 0.04226 | -0.759 |
| flores_mm_main | 31 | 162 | 1712 | 12 | -0.25444 | 0.00121 | -0.00031 [-0.00339, 0.00277] | 0.00475 | 0.00506 | -0.437 |

symmetry_contrast matched difference and interval 0.00931, 0.00155, 0.01708.

length_contrast matched difference and interval -0.00007, -0.00044, 0.00029.

## Full panel output

```json
{
 "symmetry_main": {
  "plants": 420,
  "bees": 348,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 486,
  "surveys": 32,
  "groups": 15,
  "pairs": 16894,
  "paths": [
   [
    0.2498282,
    0.2240895,
    0.275567
   ],
   [
    0.1179453,
    0.0152879,
    0.2206028
   ],
   [
    0.0294661,
    0.0049453,
    0.0539868
   ],
   [
    0.0590521,
    0.0222948,
    0.0958094
   ],
   [
    0.029586,
    0.0071501,
    0.052022
   ]
  ],
  "range_ab": [
   0.01935301272887601,
   0.0347182322299047
  ],
  "gain": 0.013129400270154412,
  "bootstrap": [
   3999,
   0.012514597435045441,
   0.04609133754824595
  ]
 },
 "symmetry_matched": {
  "plants": 345,
  "bees": 332,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 327,
  "surveys": 26,
  "groups": 14,
  "pairs": 9500,
  "paths": [
   [
    0.2590336,
    0.1979499,
    0.3201173
   ],
   [
    0.0707513,
    -0.0286769,
    0.1701796
   ],
   [
    0.018327,
    -0.0050026,
    0.0416566
   ],
   [
    0.0706807,
    0.0053351,
    0.1360262
   ],
   [
    0.0523537,
    -0.0237662,
    0.1284735
   ]
  ],
  "range_ab": [
   0.010286773974723721,
   0.02414007394615322
  ],
  "gain": 0.0024982645442728213,
  "bootstrap": [
   3999,
   -0.004641495195696109,
   0.03277035859684279
  ]
 },
 "symmetry_between": {
  "plants": 419,
  "bees": 348,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 484,
  "surveys": 32,
  "groups": 15,
  "pairs": 16565,
  "paths": [
   [
    0.2662171,
    0.2250801,
    0.307354
   ],
   [
    0.1196622,
    0.0177405,
    0.221584
   ],
   [
    0.0318561,
    0.0078688,
    0.0558434
   ],
   [
    0.0565295,
    0.0164399,
    0.0966191
   ],
   [
    0.0246733,
    -0.0013705,
    0.0507172
   ]
  ],
  "range_ab": [
   0.021405498624356263,
   0.03552600705021436
  ],
  "gain": 0.013587959362079016,
  "bootstrap": [
   3999,
   0.014456804524182628,
   0.047114168074818365
  ]
 },
 "symmetry_overlap": {
  "plants": 420,
  "bees": 348,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 486,
  "surveys": 32,
  "groups": 15,
  "pairs": 16894,
  "paths": [
   [
    0.2453093,
    0.2178363,
    0.2727824
   ],
   [
    0.1002074,
    0.0090556,
    0.1913591
   ],
   [
    0.0245818,
    0.0032935,
    0.0458701
   ],
   [
    0.0344247,
    0.0065901,
    0.0622593
   ],
   [
    0.0098429,
    -0.0072356,
    0.0269214
   ]
  ],
  "range_ab": [
   0.015425473159656903,
   0.028572722418797405
  ],
  "gain": 0.010749298492978121,
  "bootstrap": [
   3999,
   0.010245474334617496,
   0.03879554427564631
  ]
 },
 "symmetry_rich": {
  "plants": 240,
  "bees": 293,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 214,
  "surveys": 27,
  "groups": 13,
  "pairs": 4480,
  "paths": [
   [
    0.2740826,
    0.1968528,
    0.3513124
   ],
   [
    0.0888782,
    0.0377172,
    0.1400391
   ],
   [
    0.02436,
    0.0107814,
    0.0379385
   ],
   [
    0.0642861,
    0.0431338,
    0.0854384
   ],
   [
    0.0399261,
    0.0217316,
    0.0581206
   ]
  ],
  "range_ab": [
   0.020231562502782727,
   0.026502778809200885
  ],
  "gain": 0.019632299832180622,
  "bootstrap": [
   3999,
   0.010893752691547633,
   0.0345556083016696
  ]
 },
 "symmetry_noBombus": {
  "plants": 345,
  "bees": 300,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 327,
  "surveys": 26,
  "groups": 14,
  "pairs": 9500,
  "paths": [
   [
    0.2574436,
    0.2015706,
    0.3133166
   ],
   [
    0.0350077,
    -0.0426243,
    0.1126396
   ],
   [
    0.0090125,
    -0.0096922,
    0.0277173
   ],
   [
    0.068729,
    -0.0075262,
    0.1449843
   ],
   [
    0.0597165,
    -0.0267922,
    0.1462253
   ]
  ],
  "range_ab": [
   0.004257670046086346,
   0.014179145372423006
  ],
  "gain": -0.0020249735175084105,
  "bootstrap": [
   3999,
   -0.010205291113247401,
   0.022190140438373133
  ]
 },
 "symmetry_plantFE": {
  "plants": 420,
  "bees": 348,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 486,
  "surveys": 32,
  "groups": 15,
  "pairs": 16894,
  "paths": [
   [
    0.2362845,
    0.1887423,
    0.2838266
   ],
   [
    0.1077907,
    0.0010053,
    0.214576
   ],
   [
    0.0254693,
    0.0024125,
    0.048526
   ],
   [
    0.0476486,
    0.0053157,
    0.0899814
   ],
   [
    0.0221793,
    -0.0014897,
    0.0458483
   ]
  ],
  "range_ab": [
   0.01688563795942945,
   0.03092966149147167
  ],
  "gain": 0.014495240631603012,
  "bootstrap": [
   3999,
   0.007731521922990855,
   0.04129454302601949
  ]
 },
 "symmetry_contrast": {
  "delta": [
   0.009314473228128702,
   0.0015464960960665242,
   0.01708245036019088
  ]
 },
 "omit4_main": {
  "plants": 372,
  "bees": 323,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 468,
  "surveys": 32,
  "groups": 15,
  "pairs": 15263,
  "paths": [
   [
    0.2388656,
    0.2205152,
    0.257216
   ],
   [
    0.1204352,
    -0.0036222,
    0.2444925
   ],
   [
    0.0287678,
    -0.0000892,
    0.0576248
   ],
   [
    0.0625873,
    0.0183256,
    0.106849
   ],
   [
    0.0338195,
    0.0104015,
    0.0572375
   ]
  ],
  "range_ab": [
   0.016637042813889693,
   0.034750284287271456
  ],
  "gain": 0.010836085104528048,
  "bootstrap": [
   3999,
   0.009661181091068081,
   0.04921003427051261
  ]
 },
 "length_main": {
  "plants": 190,
  "bees": 293,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 447,
  "surveys": 30,
  "groups": 14,
  "pairs": 10410,
  "paths": [
   [
    0.0047003,
    -0.0963989,
    0.1057995
   ],
   [
    0.0360349,
    0.0178041,
    0.0542657
   ],
   [
    0.0001694,
    -0.0032024,
    0.0035412
   ],
   [
    0.0162153,
    -0.0061893,
    0.0386198
   ],
   [
    0.0160459,
    -0.0085233,
    0.0406151
   ]
  ],
  "range_ab": [
   -0.0009446674682198213,
   0.0011458058031055703
  ],
  "gain": 0.008323578679992671,
  "bootstrap": [
   3999,
   -0.0033617504600152604,
   0.0024172401488092524
  ]
 },
 "length_matched": {
  "plants": 155,
  "bees": 281,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 268,
  "surveys": 21,
  "groups": 12,
  "pairs": 5659,
  "paths": [
   [
    0.020442,
    -0.0687169,
    0.1096009
   ],
   [
    0.0160268,
    -0.0101534,
    0.0422069
   ],
   [
    0.0003276,
    -0.0013972,
    0.0020524
   ],
   [
    0.0215297,
    -0.0054267,
    0.048486
   ],
   [
    0.0212021,
    -0.0061254,
    0.0485295
   ]
  ],
  "range_ab": [
   -0.00009095033583127668,
   0.0009078052423614305
  ],
  "gain": -0.0003768930789258551,
  "bootstrap": [
   3999,
   -0.00171326619297844,
   0.0017715426633981947
  ]
 },
 "length_between": {
  "plants": 190,
  "bees": 293,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 446,
  "surveys": 30,
  "groups": 14,
  "pairs": 10165,
  "paths": [
   [
    0.002269,
    -0.1325676,
    0.1371057
   ],
   [
    0.0337591,
    0.0172332,
    0.0502849
   ],
   [
    0.0000766,
    -0.0041805,
    0.0043337
   ],
   [
    0.0142427,
    -0.0044321,
    0.0329175
   ],
   [
    0.0141661,
    -0.0064136,
    0.0347458
   ]
  ],
  "range_ab": [
   -0.001222043672270858,
   0.0015197629101110534
  ],
  "gain": 0.007347403419464937,
  "bootstrap": [
   3999,
   -0.004192790962437342,
   0.0029960689721857
  ]
 },
 "length_overlap": {
  "plants": 190,
  "bees": 293,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 447,
  "surveys": 30,
  "groups": 14,
  "pairs": 10410,
  "paths": [
   [
    0.0026505,
    -0.0966449,
    0.1019458
   ],
   [
    0.0314921,
    0.010602,
    0.0523822
   ],
   [
    0.0000835,
    -0.0028592,
    0.0030261
   ],
   [
    0.0064804,
    -0.0152025,
    0.0281633
   ],
   [
    0.0063969,
    -0.017244,
    0.0300379
   ]
  ],
  "range_ab": [
   -0.0009305250067285571,
   0.0008839562072673277
  ],
  "gain": 0.006900771266416861,
  "bootstrap": [
   3999,
   -0.0032614212133650266,
   0.0017965558018160116
  ]
 },
 "length_rich": {
  "plants": 129,
  "bees": 266,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 209,
  "surveys": 21,
  "groups": 12,
  "pairs": 3507,
  "paths": [
   [
    0.0082294,
    -0.1978366,
    0.2142953
   ],
   [
    0.0198181,
    0.0001164,
    0.0395198
   ],
   [
    0.0001631,
    -0.0046559,
    0.004982
   ],
   [
    0.0361869,
    0.003813,
    0.0685608
   ],
   [
    0.0360238,
    0.0001177,
    0.0719299
   ]
  ],
  "range_ab": [
   -0.0015826700668412587,
   0.0014933127917996381
  ],
  "gain": 0.003009779149843572,
  "bootstrap": [
   3999,
   -0.004192653364045145,
   0.0030074897954873565
  ]
 },
 "length_noBombus": {
  "plants": 155,
  "bees": 249,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 268,
  "surveys": 21,
  "groups": 12,
  "pairs": 5659,
  "paths": [
   [
    0.0274163,
    -0.064992,
    0.1198246
   ],
   [
    0.0146259,
    -0.0081856,
    0.0374375
   ],
   [
    0.000401,
    -0.0014598,
    0.0022618
   ],
   [
    0.0350364,
    0.0105213,
    0.0595514
   ],
   [
    0.0346354,
    0.0094829,
    0.0597878
   ]
  ],
  "range_ab": [
   -0.000018514057690219016,
   0.0010210587102062623
  ],
  "gain": -0.000025808909604796426,
  "bootstrap": [
   3999,
   -0.0006708458396912361,
   0.0022708722707522125
  ]
 },
 "length_plantFE": {
  "plants": 190,
  "bees": 293,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 447,
  "surveys": 30,
  "groups": 14,
  "pairs": 10410,
  "paths": [
   [
    -0.0079067,
    -0.0364004,
    0.020587
   ],
   [
    0.0287907,
    -0.0058685,
    0.0634498
   ],
   [
    -0.0002276,
    -0.0012703,
    0.000815
   ],
   [
    0.0414503,
    0.0130213,
    0.0698793
   ],
   [
    0.0416779,
    0.0129431,
    0.0704127
   ]
  ],
  "range_ab": [
   -0.0005234498217172284,
   -0.000039956228667726845
  ],
  "gain": 0.001146854850319512,
  "bootstrap": [
   3999,
   -0.001732637050607979,
   0.0004036377951869629
  ]
 },
 "length_contrast": {
  "delta": [
   -0.00007336953919292414,
   -0.0004410487340354343,
   0.00029430965564958603
  ]
 },
 "both_main": {
  "plants": 129,
  "bees": 231,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 301,
  "surveys": 28,
  "groups": 13,
  "pairs": 4697,
  "paths": [
   [
    0.1187927,
    0.0085983,
    0.2289871
   ],
   [
    0.0791771,
    0.051069,
    0.1072852
   ],
   [
    0.0094057,
    -0.0020456,
    0.020857
   ],
   [
    0.0068914,
    -0.0096013,
    0.0233841
   ],
   [
    -0.0025142,
    -0.0230579,
    0.0180294
   ]
  ],
  "range_ab": [
   0.006415045426704164,
   0.013156657115116047
  ],
  "gain": 0.016204975521376674,
  "bootstrap": [
   3999,
   0.002310143097073255,
   0.020629101099435176
  ]
 },
 "both_noBombus": {
  "plants": 101,
  "bees": 180,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 153,
  "surveys": 19,
  "groups": 11,
  "pairs": 2254,
  "paths": [
   [
    0.2191045,
    0.1067351,
    0.3314739
   ],
   [
    0.0154689,
    -0.1101239,
    0.1410617
   ],
   [
    0.0033893,
    -0.0259692,
    0.0327478
   ],
   [
    0.0379128,
    -0.0076152,
    0.0834409
   ],
   [
    0.0345235,
    -0.0255547,
    0.0946017
   ]
  ],
  "range_ab": [
   -0.003243681035859956,
   0.013617816450605048
  ],
  "gain": -0.015115248065480813,
  "bootstrap": [
   3999,
   -0.010956435259287,
   0.03136451886151972
  ]
 },
 "shape_main": {
  "plants": 4,
  "bees": 17,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 1,
  "surveys": 1,
  "groups": 1,
  "pairs": 6
 },
 "joint_main": {
  "plants": 129,
  "bees": 231,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 301,
  "surveys": 28,
  "groups": 13,
  "pairs": 4697,
  "paths": [
   [
    0.2095288,
    0.0894559,
    0.3296017
   ],
   [
    0.189131,
    0.0357474,
    0.3425147
   ],
   [
    0.0396284,
    0.0069641,
    0.0722927
   ],
   [
    0.0068914,
    -0.0096013,
    0.0233841
   ],
   [
    -0.0330429,
    -0.0724819,
    0.0063962
   ],
   [
    0.0280567,
    -0.1069027,
    0.1630161
   ],
   [
    0.0109037,
    -0.023362,
    0.0451694
   ],
   [
    0.0003059,
    -0.0030599,
    0.0036717
   ]
  ],
  "range_ab": [
   0.027517647580271035,
   0.04725523720297269
  ],
  "gain": 0.032917055044668464
 },
 "joint_noBombus": {
  "plants": 101,
  "bees": 180,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 153,
  "surveys": 19,
  "groups": 11,
  "pairs": 2254,
  "paths": [
   [
    0.2752735,
    0.1752919,
    0.3752552
   ],
   [
    0.0239118,
    -0.0692711,
    0.1170948
   ],
   [
    0.0065823,
    -0.0211426,
    0.0343072
   ],
   [
    0.0379128,
    -0.0076152,
    0.0834409
   ],
   [
    0.0306051,
    -0.0357518,
    0.0969621
   ],
   [
    0.1629355,
    0.0043606,
    0.3215104
   ],
   [
    0.0044521,
    -0.0535433,
    0.0624474
   ],
   [
    0.0007254,
    -0.0090788,
    0.0105296
   ]
  ],
  "range_ab": [
   0.0025108390382075664,
   0.016443979373221916
  ],
  "gain": -0.015936458320597424
 },
 "flores_main": {
  "plants": 31,
  "bees": 166,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 162,
  "surveys": 25,
  "groups": 12,
  "pairs": 1712,
  "paths": [
   [
    0.1165016,
    -0.1313166,
    0.3643198
   ],
   [
    0.004833,
    -0.0276031,
    0.0372691
   ],
   [
    0.0005631,
    -0.0024539,
    0.00358
   ],
   [
    0.0047462,
    -0.0233149,
    0.0328073
   ],
   [
    0.0041831,
    -0.0220717,
    0.0304379
   ]
  ],
  "range_ab": [
   -0.00015023226379034968,
   0.0017003610129522637
  ],
  "gain": -0.004892170217645209,
  "bootstrap": [
   3999,
   -0.004139182489312125,
   0.005984711097628457
  ]
 },
 "flores_noBombus": {
  "plants": 25,
  "bees": 106,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 57,
  "surveys": 13,
  "groups": 8,
  "pairs": 608,
  "paths": [
   [
    0.1347768,
    -0.2884214,
    0.5579751
   ],
   [
    0.00328,
    -0.0410862,
    0.0476462
   ],
   [
    0.0004421,
    -0.0067058,
    0.0075899
   ],
   [
    0.0426971,
    -0.0314239,
    0.1168181
   ],
   [
    0.042255,
    -0.0290998,
    0.1136098
   ]
  ],
  "range_ab": [
   -0.0016795911315959716,
   0.0022870181248213677
  ],
  "gain": -0.007586478789855411,
  "bootstrap": [
   3999,
   -0.006905320973225288,
   0.010319671047507823
  ]
 },
 "flores_mm_main": {
  "plants": 31,
  "bees": 166,
  "initial_sites": 632,
  "initial_plants": 802,
  "plant_tips": 635,
  "webs": 162,
  "surveys": 25,
  "groups": 12,
  "pairs": 1712,
  "paths": [
   [
    -0.2544442,
    -0.7432158,
    0.2343274
   ],
   [
    0.0012141,
    -0.0084872,
    0.0109155
   ],
   [
    -0.0003089,
    -0.0033916,
    0.0027738
   ],
   [
    0.0047462,
    -0.0233149,
    0.0328073
   ],
   [
    0.0050551,
    -0.0246744,
    0.0347846
   ]
  ],
  "range_ab": [
   -0.0011624201737513607,
   0.0008012143956836686
  ],
  "gain": -0.004373186434718068,
  "bootstrap": [
   3999,
   -0.0023228540828348315,
   0.0038091082475156723
  ]
 }
}
```
