# Fixed-support comparison after removing three genera

This extension of #175 freezes Lasioglossum, Apis and Megachile as the genera selected in the preceding analysis. It uses the same pinned European interaction, ITD, floral symmetry and tree sources. The original 201 webs are eligible by the same criteria as #175 (both floral symmetry classes and both Bombus/non-Bombus visitor groups before exclusion). Exclude the three specified genera from non-Bombus visitor lists. Retain only plant-by-web rosters with at least one remaining species and retain only webs with both symmetry classes represented after exclusion. The expected number of retained webs is 125. Exactly the same plant-by-web rosters, webs and surveys contribute to the before and after estimates. Each distinct visitor species is equally weighted within a plant, plants equally within a symmetry class, webs equally within a survey, and surveys equally overall. All contrasts are bilateral minus radial.

For each web, the symmetric midpoint mixture decomposition of #174 splits size difference into genus-share and within-genus terms. Genus-exclusive observations contribute to composition. In addition, predict a composition-only contrast by assigning each species the same fixed mean size of its genus, taking the mean over distinct species in the corresponding entire fixed-support panel. These means are invariant across floral symmetry and webs, removing local within-genus sorting from this prediction. Its value need not equal the midpoint decomposition. Size is log2 ITD. A separate endpoint is the fraction of species above or at the original 75th percentile ITD threshold among tree-matched validation species. No cutoff is updated after deletion.

For both endpoints, fit the same contrast before and after and subtract the latter from the former with matched linked-source-group jackknife intervals. The percentile bootstrap (3,999 source-group draws) reweights paired source groups consistently, and gives ratios relative to the fixed-support before estimate. The upper-tail test of positive composition uses 9,999 spectral sign draws preserving centered trait variance and spectral loading magnitudes on the bee tree. A common-tip analysis uses the original fixed-support species set for both conditions, with the same simulated trait value per species. A separate remaining-tip analysis constructs the covariance on the residual species alone. For the large indicator, the spectral null preserves its spectral magnitudes but simulated values are continuous. The tests are conditional on the recorded rosters and do not identify causality. The three genera were selected using these data in #175, so this is post hoc and not independent confirmation.

Output rows (zero-based) 0–3 are before total, local composition, within-genus, fixed-mean composition; 4–7 are the same endpoints after exclusion; 8–11 are before minus after for each endpoint. All intervals are 95%. Remaining-tree p values refer to rows 4–7. Unit of replication is the linked source group. The after-only mean sizes are computed from the same retained species as the before comparison for remaining genera. The plant_rosters counts refer to retained plant-by-web rosters and the original non-Bombus rosters in the same 125 webs.

## Verified results

[Actions run 50593775282](https://github.com/zuizui0223/fd/actions/runs/50593775282), commit 60dbf38970f504912b360ec83ff02b16d5f084ed. The 125 webs retain 625 of the 1044 eligible non-Bombus plant rosters and 175 distinct plants, 19 surveys and 10 source groups. Non-Bombus visitors decrease from 238 species in 37 genera to 183 in 34 genera. The after contrast reproduces #175. On identical support, continuous ITD differentiation declines from 0.29424 to 0.26791, 8.95% (bootstrap 2.10–18.02%). The reduction is positive under source-group jackknife but not unusually positive under the common-tip spectral null (p=0.3535). After removal, local composition accounts for 90.2% of the observed size contrast. Assigning each species its remaining genus mean gives 0.22544 (84.1% of the observed contrast). The remaining-tip phylogenetic upper-tail p is 0.0293 (two-sided 0.0590). The local composition contrast has p=0.0229 (two-sided 0.0460). The fixed-threshold large species share contrast moves from +16.96 to +15.43 percentage points; its paired change interval includes zero. The remaining genus-mean large share contrast also exceeds the directional null (p=0.0020). These are directional, exploratory tests conditional on the observations, not independent replication.

|Endpoint|Contrast|Before|After|Before − after|Remaining-tip upper-tail p|
|---|---|---|---|---|---:|
|size|Total|0.29424 [0.20548, 0.38300]|0.26791 [0.16909, 0.36673]|0.02633 [0.00161, 0.05105]|0.01380|
|size|Local composition|0.27171 [0.19127, 0.35216]|0.24166 [0.15203, 0.33130]|0.03005 [0.00218, 0.05793]|0.02290|
|size|Within genus|0.02253 [0.00198, 0.04308]|0.02625 [-0.00308, 0.05557]|-0.00372 [-0.02819, 0.02075]|0.16530|
|size|Fixed genus mean|0.24224 [0.14836, 0.33611]|0.22544 [0.12078, 0.33010]|0.01680 [-0.01360, 0.04720]|0.02930|
|large_share|Total|0.16960 [0.06891, 0.27029]|0.15430 [0.02700, 0.28161]|0.01530 [-0.02444, 0.05503]|0.02470|
|large_share|Local composition|0.17744 [0.08709, 0.26779]|0.16357 [0.04656, 0.28058]|0.01387 [-0.02536, 0.05310]|0.01010|
|large_share|Within genus|-0.00784 [-0.02397, 0.00829]|-0.00927 [-0.02608, 0.00754]|0.00143 [-0.00093, 0.00379]|0.72470|
|large_share|Fixed genus mean|0.18301 [0.09445, 0.27157]|0.17158 [0.06236, 0.28080]|0.01143 [-0.02334, 0.04620]|0.00200|

## Full results

```json
{
  "webs": 125,
  "surveys": 19,
  "groups": 10,
  "plant_rosters": [
    625,
    1044
  ],
  "plants": 175,
  "bee_species": [
    238,
    183
  ],
  "genera": [
    37,
    34
  ],
  "cut": 1.563156065164352,
  "size": {
    "est": [
      [
        0.2942420397967879,
        0.2054801497617984,
        0.38300392983177745
      ],
      [
        0.2717144758447468,
        0.19127296448022205,
        0.35215598720927155
      ],
      [
        0.022527563952041224,
        0.00197951724143235,
        0.0430756106626501
      ],
      [
        0.24223516187841299,
        0.14836150493529496,
        0.336108818821531
      ],
      [
        0.26790995958108893,
        0.16908946822537288,
        0.366730450936805
      ],
      [
        0.241663874897764,
        0.15202599846683973,
        0.3313017513286883
      ],
      [
        0.026246084683324934,
        -0.00307933132635399,
        0.05557150069300386
      ],
      [
        0.2254394696575574,
        0.12077749953065532,
        0.3301014397844595
      ],
      [
        0.026332080215698987,
        0.001614127041539435,
        0.05105003338985854
      ],
      [
        0.030050600946982718,
        0.0021758446715697648,
        0.05792535722239567
      ],
      [
        -0.003718520731283717,
        -0.028190911051756508,
        0.020753869589189074
      ],
      [
        0.016795692220855578,
        -0.013604679771774385,
        0.047196064213485545
      ]
    ],
    "boot": [
      [
        0.21609517179769427,
        0.37314493600675014
      ],
      [
        0.1990911027196135,
        0.346013029091165
      ],
      [
        0.0068146131765314056,
        0.041350068833666646
      ],
      [
        0.15536286189009096,
        0.33231226110771106
      ],
      [
        0.18364592232195684,
        0.3558362101999182
      ],
      [
        0.16830617829114394,
        0.3281052871396561
      ],
      [
        0.008932671849553401,
        0.047162475223969554
      ],
      [
        0.13292216540245155,
        0.32110892341335623
      ],
      [
        0.007251664346405065,
        0.04775254395891823
      ],
      [
        0.0023453347984770134,
        0.04965576182763747
      ],
      [
        -0.020419493763146074,
        0.020522553998229116
      ],
      [
        -0.0074187358945002075,
        0.04035197755020225
      ]
    ],
    "fraction_reduced": 0.08949122373500634,
    "fraction_interval": [
      0.021014106838609242,
      0.18019619140519905
    ],
    "positive_baseline": 1,
    "tree_common": {
      "p_upper": [
        0.009,
        0.0132,
        0.1156,
        0.0206,
        0.0113,
        0.0223,
        0.1615,
        0.0253,
        0.3535,
        0.3307,
        0.6527,
        0.4006
      ],
      "p_two": [
        0.0173,
        0.0258,
        0.2265,
        0.0416,
        0.0222,
        0.0436,
        0.3233,
        0.0519,
        0.7176,
        0.6758,
        0.6911,
        0.812
      ],
      "null_interval": [
        [
          -0.2457989408762578,
          0.2434789608022287
        ],
        [
          -0.24063991036343857,
          0.23834464340369
        ],
        [
          -0.0316915981154589,
          0.03153088306477793
        ],
        [
          -0.23569192691216775,
          0.2330879394390304
        ],
        [
          -0.23866448509699914,
          0.23753116199123045
        ],
        [
          -0.23566201556837718,
          0.23630834277219018
        ],
        [
          -0.04169132059436901,
          0.042472299206069146
        ],
        [
          -0.22792756006132706,
          0.22580178900752185
        ],
        [
          -0.13066603668540308,
          0.12946573504811412
        ],
        [
          -0.12978694087318957,
          0.1287619685085975
        ],
        [
          -0.01710027097398555,
          0.017233722543537392
        ],
        [
          -0.12563814532831216,
          0.12450363165844695
        ]
      ]
    },
    "tree_remaining": {
      "p_upper": [
        0.0138,
        0.0229,
        0.1653,
        0.0293
      ],
      "p_two": [
        0.0275,
        0.046,
        0.3259,
        0.059
      ],
      "null_interval": [
        [
          -0.23978145136902068,
          0.24407354862120134
        ],
        [
          -0.2381588909300745,
          0.2370833799471106
        ],
        [
          -0.04192508492088058,
          0.04212352455791607
        ],
        [
          -0.23347721494803902,
          0.23290645909343768
        ]
      ]
    }
  },
  "large_share": {
    "est": [
      [
        0.16959791483217695,
        0.06890746743139045,
        0.2702883622329635
      ],
      [
        0.17743973848121602,
        0.08709330122781676,
        0.2677861757346153
      ],
      [
        -0.00784182364903909,
        -0.02397154821123567,
        0.00828790091315749
      ],
      [
        0.18301064005070394,
        0.09445449940400674,
        0.27156678069740114
      ],
      [
        0.15430222089517387,
        0.026997242129827376,
        0.2816071996605204
      ],
      [
        0.16357212503797816,
        0.0465602379298366,
        0.2805840121461197
      ],
      [
        -0.009269904142804276,
        -0.02607963466055581,
        0.007539826374947255
      ],
      [
        0.17157889521463587,
        0.06235786696575073,
        0.280799923463521
      ],
      [
        0.015295693937003092,
        -0.024439374513046973,
        0.05503076238705316
      ],
      [
        0.013867613443237899,
        -0.02536160630413989,
        0.053096833190615686
      ],
      [
        0.0014280804937651863,
        -0.0009293488047349345,
        0.003785509792265307
      ],
      [
        0.011431744836068097,
        -0.023336380040484037,
        0.04619986971262023
      ]
    ],
    "boot": [
      [
        0.09307562251746074,
        0.24613853237559657
      ],
      [
        0.10620849231472994,
        0.24692468837868387
      ],
      [
        -0.019408058444452755,
        0.0021385513850472565
      ],
      [
        0.1111353225996423,
        0.25058609545057453
      ],
      [
        0.060708205783099094,
        0.24962959064701243
      ],
      [
        0.07217149834333945,
        0.252287786452632
      ],
      [
        -0.02118942572490192,
        0.001564285177398832
      ],
      [
        0.08525040867751826,
        0.25552836590984285
      ],
      [
        -0.013901891041678193,
        0.05216825634231826
      ],
      [
        -0.015010643063588805,
        0.050847824849066615
      ],
      [
        -0.0005678640492877309,
        0.0039559624924847495
      ],
      [
        -0.014273409196194013,
        0.0438323553705784
      ]
    ],
    "fraction_reduced": 0.09018798345568525,
    "fraction_interval": [
      -0.06521507202487925,
      0.4193375403737797
    ],
    "positive_baseline": 1,
    "tree_common": {
      "p_upper": [
        0.0049,
        0.0015,
        0.7344,
        0.0004,
        0.0302,
        0.0148,
        0.7153,
        0.0055,
        0.3368,
        0.3511,
        0.3473,
        0.377
      ],
      "p_two": [
        0.0097,
        0.0034,
        0.5376,
        0.0012,
        0.0602,
        0.0296,
        0.5748,
        0.0119,
        0.6839,
        0.7101,
        0.7012,
        0.7606
      ],
      "null_interval": [
        [
          -0.13330078496053696,
          0.1348557369312105
        ],
        [
          -0.1286339751158046,
          0.1277412065715828
        ],
        [
          -0.021351928721279903,
          0.02162742182425026
        ],
        [
          -0.12574856725223796,
          0.12328990529920328
        ],
        [
          -0.15926677504745132,
          0.16007140088909155
        ],
        [
          -0.15072474216957563,
          0.15343868110981299
        ],
        [
          -0.027321332372618745,
          0.02736503711742977
        ],
        [
          -0.1479114576319683,
          0.14667763662943373
        ],
        [
          -0.0690966034495411,
          0.06897195656959579
        ],
        [
          -0.06821075976919974,
          0.06880676232499416
        ],
        [
          -0.006994580887943746,
          0.0069232380260136435
        ],
        [
          -0.06633306377518812,
          0.0666289544880141
        ]
      ]
    },
    "tree_remaining": {
      "p_upper": [
        0.0247,
        0.0101,
        0.7247,
        0.002
      ],
      "p_two": [
        0.0479,
        0.0206,
        0.5597,
        0.0048
      ],
      "null_interval": [
        [
          -0.1528371453775356,
          0.15341821055711696
        ],
        [
          -0.14617126043631234,
          0.14453604956448513
        ],
        [
          -0.027510192681245153,
          0.02719679485771039
        ],
        [
          -0.13963248278109278,
          0.14071416967207176
        ]
      ]
    }
  },
  "within_genus_permutation": {
    "p_upper": [
      0.0785,
      0.1705,
      0.0775,
      1,
      0.1505,
      0.336,
      0.09,
      1,
      0.348,
      0.255,
      0.617,
      1
    ]
  }
}
```
