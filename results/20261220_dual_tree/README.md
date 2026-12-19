# Two-tree sensitivity of reciprocal matching

Exploratory extension of the annual European quartets in PR 169. No manuscript change. Run scripts/dual_tree.py from the repository checkout with the environment in .github/workflows/dual-tree.yml. Only derived summaries are published.

## Inputs and support

Use the existing corrected annual panel, EuPPollNet v1.3.0 and EuPollTrait v1.0. Plant branch lengths come from [V.PhyloMaker2](https://github.com/jinyizju/V.PhyloMaker2), GBOTB.extended.TPL (tip lookup without adding taxa). Bee branch lengths come from [the bee tree](https://doi.org/10.5061/dryad.80gb5mkw1) via [Zenodo](https://zenodo.org/records/20525240), using the loader from PR 118. Both tree files are SHA256 checked. Exact names match 325/397 plant species and 435/501 bee species, with bee family checks. Backbone tips may have taxonomically constrained placements. Exact-name matching does not guarantee molecular sampling.

After removing bees shared across sites, complete requires both plants and every retained bee on the trees. Available restricts each roster to matched species and requires all four sets to remain nonempty. No_bombus further removes bumblebees from those sets. These are conditional roster sensitivities, with the original site eligibility held fixed. They do not rebuild the networks.

## Estimand

For each quartet compute exchanged minus same-plant mean distances using three separate distance matrices. G uses absolute log2 ITD differences, B uses the indicator of different bee genera, H uses bee patristic distance. Positive B indicates that same-plant pairings share bee genera more often than exchanged pairings. B uses no body size information. P is one for plants in different genera and zero for congeners. L denotes plant patristic distance.

Estimate the coefficient on P × B in G ~ P + B + L + H + P × B + L × B + P × H + L × H. This is the difference between the two slopes for genus matching conditional on distance. A 0.10 increase in B scales the coefficient by 0.10. Compare no distance terms, additive distance terms only, full linear terms and log(1+L) instead of L. All comparisons are exploratory. The additive sensitivity, common-support diagnostic, cross-validation and Brownian simulation were added after the first run.

The matched panel retains the same focal plant, survey, year and pair of sites with both types of alternative. Demean within that context, weighting alternative types equally, then contexts within focal plant, plants within year, years within survey and surveys equally. Each plant may serve as focal. Changing the alternative can change retained bees. All-panel sensitivity uses the original plant pair and survey hierarchy without context effects. q is the number of eligible quartets before restricting to matched contexts. counts covers analysis rows including focal roles. overlap gives the common observed plant-distance endpoints, rows in range and matched contexts with both alternatives in range.

## Uncertainty and limits

Use a delete-one-source-group jackknife with a t critical value (groups minus one degrees of freedom), conditional on the original survey network. Repeated taxa across groups may remain dependent. The VIF field is the weighted ratio of raw to residual product-term sum of squares after context centring. cv_gain equals one minus the group-held-out weighted squared error ratio with versus without the product term. Within-context prediction concerns centred contrasts and cannot predict absolute visitor size in a new survey.

For matched panels, simulate 999 Brownian bee traits on the observed branch lengths, centring the patristic matrix to form the covariance and scaling each draw to the observed matched-species SD. Keep plant identities, both trees and all recorded links fixed. Report central null quantiles and both tail fractions including the observed draw correction. This diagnostic is conditional on observed plant comparisons. It is not a joint evolutionary model of both guilds. Distance adjustment is not a complete phylogenetic mixed model. Collinearity and lack of common support restrict interpretation.

## Results of [run 50555899344](https://github.com/zuizui0223/fd/actions/runs/50555899344)

The interaction is not resolved. Complete matched data cover 213 contexts in 17 surveys and 12 groups. The coefficient changes from −0.681 unadjusted to −0.585 under additive adjustment and +1.126 [−1.003, 3.255] under full adjustment. Only 16 contexts have both comparison types inside the common plant-distance range. Held-out squared error increased by 0.48% with the product term. The exploratory Brownian upper tail is 0.049 (doubled smaller tail 0.098). Neither the 556-context available panel nor the no-bumblebee panel provides consistent support. Preserve the separate plant and bee results without inferring synergy.

## Machine-readable summaries from the run log

```json
{
  "complete_matched": {
    "q": 9201,
    "nstudy": 17,
    "groups": 12,
    "contexts": 213,
    "counts": {
      "0": 213,
      "1": 415
    },
    "bee_sd": [
      0.155526904554643,
      0.22196896869576702
    ],
    "plant_range": [
      [
        1.625913999999966,
        43.08897000000013
      ],
      [
        9.456896000000143,
        650.100056
      ]
    ],
    "overlap": [
      9.456896000000143,
      43.08897000000013,
      158,
      16
    ],
    "raw": {
      "interaction": -0.6809079499478027,
      "se": 0.5152992830846053,
      "ci": [
        -1.8150740250228794,
        0.4532581251272739
      ],
      "loo": [
        -0.7808694877881942,
        -0.15856872692047247
      ],
      "partial_r2": 0.05932030429900428,
      "vif": 4.4406870067403785,
      "cv_gain": 0.0031078210911252846
    },
    "additive": {
      "interaction": -0.5851683758039762,
      "se": 0.4893325544354023,
      "ci": [
        -1.6621820664660305,
        0.49184531485807825
      ],
      "loo": [
        -0.690834963112967,
        -0.09736244395895337
      ],
      "partial_r2": 0.04561504638302028,
      "vif": 4.5674547659963824,
      "cv_gain": -0.01188717720386756
    },
    "linear": {
      "interaction": 1.1258165855743414,
      "se": 0.9673652523265703,
      "ci": [
        -1.0033399791847435,
        3.2549731503334263
      ],
      "loo": [
        0.6476490187754025,
        1.7997224892862584
      ],
      "partial_r2": 0.019783301496052164,
      "vif": 42.37614974224822,
      "cv_gain": -0.004834599262945716
    },
    "brownian": {
      "q": [
        -1.2138627839432445,
        0.008529493882548754,
        1.2740306615630748
      ],
      "upper": 0.049,
      "lower": 0.952
    },
    "log": {
      "interaction": 2.4313802256807264,
      "se": 1.5774472747143347,
      "ci": [
        -1.0405578167925227,
        5.903318268153976
      ],
      "loo": [
        1.553975893589749,
        3.3542370264471923
      ],
      "partial_r2": 0.047297247085386136,
      "vif": 83.32785724107524,
      "cv_gain": 0.028627268853598897
    }
  },
  "complete_all": {
    "q": 9201,
    "nstudy": 28,
    "groups": 14,
    "contexts": null,
    "counts": {
      "0": 170,
      "1": 9031
    },
    "bee_sd": [
      0.19063782764565174,
      0.24682901945567953
    ],
    "plant_range": [
      [
        1.625913999999966,
        43.08897000000013
      ],
      [
        6.211457999999993,
        650.100056
      ]
    ],
    "overlap": [
      6.211457999999993,
      43.08897000000013,
      430,
      null
    ],
    "raw": {
      "interaction": -0.05164346382161966,
      "se": 0.5299297447235036,
      "ci": [
        -1.1964870744496052,
        1.093200146806366
      ],
      "loo": [
        -0.18152623067437273,
        0.4686067004586497
      ],
      "partial_r2": 0.0000037986706492403616,
      "vif": 621.4206276266142,
      "cv_gain": -0.0006575634900343186
    },
    "additive": {
      "interaction": -0.05571056707351684,
      "se": 0.42526104171490936,
      "ci": [
        -0.9744311924091227,
        0.863010058262089
      ],
      "loo": [
        -0.15661208701313856,
        0.36582824922307866
      ],
      "partial_r2": 0.000004708824979000533,
      "vif": 621.4419924978102,
      "cv_gain": -0.0004280535949983122
    },
    "linear": {
      "interaction": -0.014782509468873526,
      "se": 0.5506039442634998,
      "ci": [
        -1.2042900127805243,
        1.174724993842777
      ],
      "loo": [
        -0.3244061016462527,
        0.4138625184547617
      ],
      "partial_r2": 9.011004795436662e-8,
      "vif": 2291.9651957657948,
      "cv_gain": -0.00027447736070929096
    },
    "log": {
      "interaction": -0.11903834447742215,
      "se": 0.6786793242971065,
      "ci": [
        -1.5852358844782373,
        1.347159195523393
      ],
      "loo": [
        -0.36186867679832413,
        0.46218040202331356
      ],
      "partial_r2": 0.000005303386077404609,
      "vif": 2526.6197362400244,
      "cv_gain": -0.0003572540797074364
    }
  },
  "available_matched": {
    "q": 15889,
    "nstudy": 18,
    "groups": 12,
    "contexts": 556,
    "counts": {
      "0": 558,
      "1": 1491
    },
    "bee_sd": [
      0.18124985154478268,
      0.2186460870453801
    ],
    "plant_range": [
      [
        1.625913999999966,
        43.08897000000013
      ],
      [
        9.456896000000143,
        650.100056
      ]
    ],
    "overlap": [
      9.456896000000143,
      43.08897000000013,
      433,
      42
    ],
    "raw": {
      "interaction": -0.64261385954227,
      "se": 0.3529614792444572,
      "ci": [
        -1.4194768374433133,
        0.1342491183587733
      ],
      "loo": [
        -0.7229234696154446,
        -0.29346165179344214
      ],
      "partial_r2": 0.054364346815190145,
      "vif": 4.198277705755229,
      "cv_gain": 0.024714468414324675
    },
    "additive": {
      "interaction": -0.5273265248705499,
      "se": 0.3151431023696823,
      "ci": [
        -1.2209518164914608,
        0.16629876675036104
      ],
      "loo": [
        -0.6001206464355963,
        -0.21892082858850365
      ],
      "partial_r2": 0.04062589764503367,
      "vif": 4.308705381229101,
      "cv_gain": 0.015433203489775726
    },
    "linear": {
      "interaction": 0.6056190849674365,
      "se": 0.6758782586695995,
      "ci": [
        -0.8819789323929299,
        2.0932171023278032
      ],
      "loo": [
        0.2943930412986352,
        1.042793831157091
      ],
      "partial_r2": 0.006512253702362581,
      "vif": 37.95624736578099,
      "cv_gain": -0.010404592325040873
    },
    "brownian": {
      "q": [
        -1.187900531371232,
        -0.05471573670802034,
        1.1928473703827862
      ],
      "upper": 0.139,
      "lower": 0.862
    },
    "log": {
      "interaction": 1.6605384409609343,
      "se": 1.3039527162401383,
      "ci": [
        -1.2094421369447939,
        4.530519018866663
      ],
      "loo": [
        0.7841457449635886,
        2.498926139377534
      ],
      "partial_r2": 0.022471263987653787,
      "vif": 82.84965728864059,
      "cv_gain": 0.0028701839242458727
    }
  },
  "available_all": {
    "q": 15889,
    "nstudy": 28,
    "groups": 14,
    "contexts": null,
    "counts": {
      "0": 344,
      "1": 15545
    },
    "bee_sd": [
      0.1979145491016952,
      0.23879522903993466
    ],
    "plant_range": [
      [
        1.625913999999966,
        43.08897000000013
      ],
      [
        6.211457999999993,
        650.100056
      ]
    ],
    "overlap": [
      6.211457999999993,
      43.08897000000013,
      755,
      null
    ],
    "raw": {
      "interaction": 0.069212319220469,
      "se": 0.45148844206803773,
      "ci": [
        -0.9061691597785365,
        1.0445937982194744
      ],
      "loo": [
        -0.05057458288620274,
        0.5069120286801875
      ],
      "partial_r2": 0.00000681373857882059,
      "vif": 644.3377937800492,
      "cv_gain": -0.0004873627693429139
    },
    "additive": {
      "interaction": -0.017125104676473102,
      "se": 0.28911876738378517,
      "ci": [
        -0.6417282277275593,
        0.6074780183746131
      ],
      "loo": [
        -0.09190624780473879,
        0.26232319959632894
      ],
      "partial_r2": 4.477285945202938e-7,
      "vif": 644.4405228972732,
      "cv_gain": -0.0002094639995970926
    },
    "linear": {
      "interaction": 0.26994130991968623,
      "se": 0.419343500437427,
      "ci": [
        -0.6359952447167219,
        1.1758778645560943
      ],
      "loo": [
        0.08191459722958858,
        0.6172071357060893
      ],
      "partial_r2": 0.00003805979739364945,
      "vif": 1886.0103033904318,
      "cv_gain": -0.00015830409893169417
    },
    "log": {
      "interaction": 0.3049941751293092,
      "se": 0.6894570721145797,
      "ci": [
        -1.1844872734436351,
        1.7944756237022537
      ],
      "loo": [
        0.10814096564044531,
        0.9355020368652582
      ],
      "partial_r2": 0.000042080288965507356,
      "vif": 2177.1252411074015,
      "cv_gain": -0.0004284250924408983
    }
  },
  "no_bombus_matched": {
    "q": 8277,
    "nstudy": 12,
    "groups": 9,
    "contexts": 171,
    "counts": {
      "0": 171,
      "1": 481
    },
    "bee_sd": [
      0.15721177882459048,
      0.1786478498977312
    ],
    "plant_range": [
      [
        1.625913999999966,
        25.50360999999998
      ],
      [
        24.2601880000002,
        650.100056
      ]
    ],
    "overlap": [
      24.2601880000002,
      25.50360999999998,
      6,
      0
    ],
    "raw": {
      "interaction": 0.20192742485004148,
      "se": 0.19518305171281303,
      "ci": [
        -0.2481654995214739,
        0.6520203492215568
      ],
      "loo": [
        0.055413702133363434,
        0.3194230218833034
      ],
      "partial_r2": 0.005221594943656098,
      "vif": 2.9068259626960193,
      "cv_gain": -0.0015429953663463891
    },
    "additive": {
      "interaction": 0.14847649669898275,
      "se": 0.1832338616256869,
      "ci": [
        -0.2740615459192791,
        0.5710145393172447
      ],
      "loo": [
        0.010938197053617565,
        0.2455526440611983
      ],
      "partial_r2": 0.0028769265216452232,
      "vif": 2.968858367014874,
      "cv_gain": -0.003496284100047209
    },
    "linear": {
      "interaction": 1.0798593499442317,
      "se": 0.892880205699093,
      "ci": [
        -0.9791260966398228,
        3.138844796528286
      ],
      "loo": [
        0.34643105443129024,
        1.6029581804588409
      ],
      "partial_r2": 0.023312401379876804,
      "vif": 20.05505445979479,
      "cv_gain": 0.011177615701175925
    },
    "brownian": {
      "q": [
        -1.451260601789211,
        -0.007405080516472096,
        1.6456709769920959
      ],
      "upper": 0.086,
      "lower": 0.915
    },
    "log": {
      "interaction": 2.346228783360379,
      "se": 1.2320279533900504,
      "ci": [
        -0.4948327718442025,
        5.187290338564961
      ],
      "loo": [
        1.6311921427880234,
        3.064843333100726
      ],
      "partial_r2": 0.0508854636140969,
      "vif": 43.28428291220018,
      "cv_gain": 0.06213215780443282
    }
  },
  "no_bombus_all": {
    "q": 8277,
    "nstudy": 22,
    "groups": 13,
    "contexts": null,
    "counts": {
      "0": 113,
      "1": 8164
    },
    "bee_sd": [
      0.1529973114214976,
      0.21357838307445273
    ],
    "plant_range": [
      [
        1.625913999999966,
        26.588254000000006
      ],
      [
        6.211457999999993,
        650.100056
      ]
    ],
    "overlap": [
      6.211457999999993,
      26.588254000000006,
      198,
      null
    ],
    "raw": {
      "interaction": 0.5432890632043552,
      "se": 0.3120348895602828,
      "ci": [
        -0.1365765574733857,
        1.2231546838820961
      ],
      "loo": [
        0.2858631252218653,
        0.6494969582099966
      ],
      "partial_r2": 0.0006193581493270717,
      "vif": 300.0705329228929,
      "cv_gain": 0.00016666774975881982
    },
    "additive": {
      "interaction": 0.430628100914769,
      "se": 0.3717797861882467,
      "ci": [
        -0.379410467043122,
        1.24066666887266
      ],
      "loo": [
        0.10308701390176797,
        0.556142079128653
      ],
      "partial_r2": 0.0004114570264215634,
      "vif": 300.2418380901847,
      "cv_gain": -0.0003259231647954053
    },
    "linear": {
      "interaction": 0.7305213132534292,
      "se": 0.5397895960965763,
      "ci": [
        -0.4455791840426826,
        1.906621810549541
      ],
      "loo": [
        0.4270915571296571,
        1.0032307967078824
      ],
      "partial_r2": 0.0005370538697363974,
      "vif": 678.1240582377765,
      "cv_gain": 0.000527791752888862
    },
    "log": {
      "interaction": 1.0663423986881162,
      "se": 0.8962044192237859,
      "ci": [
        -0.8863192879211359,
        3.019004085297368
      ],
      "loo": [
        0.5390156254594257,
        1.6615732646966954
      ],
      "partial_r2": 0.0010070322982903483,
      "vif": 764.5399100967902,
      "cv_gain": 0.0003385276844901641
    }
  }
}
```
