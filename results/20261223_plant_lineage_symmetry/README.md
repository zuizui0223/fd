# Plant lineage sensitivity on the fixed non-Bombus support

Parent #176. Freeze the same 125 webs and 625 plant-by-web rosters after removal of Bombus, Lasioglossum, Apis and Megachile. Exact botanical family assignments are captured from the already pinned Wang symmetry table, using only its unannotated species with consistent family labels. Use tree-matched plant and visitor species.

For each web, compare bilateral and radial plant rosters with equal plant and species weights. Repeat within families and within genera where both symmetry states occur in the same web. Eligible strata are averaged equally within webs, webs within surveys and surveys overall. This changes the support, so differences between panels cannot identify the fraction explained by plant taxonomy. Fit the total mean log2 ITD contrast and the composition-only contrast replacing visitor size with the fixed pool-wide mean of its genus, as in #176. Include all leave-one-plant-family-out sensitivities on the original support. Intervals delete linked survey source groups.

For each eligible stratum the centered roster matrix is divided by the observed symmetry variance, such that the product of the plant symmetry vector, matrix and bee size vector reproduces the class mean contrast. Nulls use the same observed stratum selection and scaling, conditional on the original data. Independently randomize signs of centered plant symmetry and bee size tree spectral coefficients (9,999 draws), retaining the exact squared coefficients of each trait in its phylogenetic covariance basis. For both spectra together use independent draws and evaluate the bilinear score. The plant null produces continuous trait surrogates, so also rank them to the original binary prevalence over plant species as a sensitivity (approximate phylogenetic structure). In all cases reuse the same random trait value for a species across webs. The five upper-tail p values are bee spectral only, plant spectral only, both spectral, plant ranked binary only, plant ranked binary plus bee spectral. These test conditional score alignment, not a causal coefficient, and are exploratory. The stratified comparisons are additionally conditional on observed mixed-symmetry strata. No independent validation sample or adjustment for seasonal coexistence and detection.

## Results

[Successful final run 51228686049](https://github.com/zuizui0223/fd/actions/runs/51228686049) at a22b3c81c3ac0718a2f00d3829008439965b72f2. The 125-web residual composition contrast was 0.22544 [0.12078,0.33010]. Bee-only spectral p=0.0295, plant-only p=0.2994, joint p=0.0355. The joint test is a joint randomization null; it does not imply rejection of both separate nulls. Plant binary rank p=0.3067 and joint rank/spectral p=0.0260. Only two webs contain mixed symmetry within plant families and one within a genus; there is insufficient support for inference from these comparisons. All 175 plants had family assignments spanning 45 families. Excluding Fabaceae is the only family deletion for which the composition interval crosses zero. The full 125-web result depends strongly on which plant lineages are represented. On the same 68 webs retaining both symmetry classes without Fabaceae, the composition contrast changes from +0.10989 to +0.00131 (paired reduction +0.10858 [0.02322,0.19394]); total changes from +0.16579 to +0.08531 (paired reduction +0.08048 [0.03240,0.12855]). The plant rosters necessarily change when excluding a plant family. This is an exploratory family sensitivity rather than an independent test of Fabaceae biology. Generalization across plant lineages is unresolved.

## Full results

```json
{
  "all": {
    "webs": 125,
    "surveys": 19,
    "source_groups": 10,
    "plants": 175,
    "rosters": 625,
    "strata": 1,
    "total": {
      "est": [
        0.26790995958108904,
        0.16908946822537296,
        0.3667304509368051
      ],
      "p": [
        0.0129,
        0.0967,
        0.0206,
        0.1574,
        0.0133
      ]
    },
    "composition": {
      "est": [
        0.2254394696575575,
        0.12077749953065559,
        0.33010143978445944
      ],
      "p": [
        0.0295,
        0.2994,
        0.0355,
        0.3067,
        0.026
      ]
    }
  },
  "family": {
    "webs": 2,
    "surveys": 2,
    "source_groups": 2,
    "plants": 4,
    "rosters": 4,
    "strata": 2
  },
  "genus": {
    "webs": 1,
    "surveys": 1,
    "source_groups": 1,
    "plants": 2,
    "rosters": 2,
    "strata": 1
  },
  "family_deletion": {
    "adoxaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.26995539494414156,
          0.16766361061237856,
          0.37224717927590456
        ]
      },
      "composition": {
        "est": [
          0.22608435365543827,
          0.12031459428368267,
          0.33185411302719386
        ]
      }
    },
    "amaryllidaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 622,
      "strata": 1,
      "total": {
        "est": [
          0.26725498169960055,
          0.16697291312273602,
          0.3675370502764651
        ]
      },
      "composition": {
        "est": [
          0.22401888522680838,
          0.1180492458903162,
          0.3299885245633005
        ]
      }
    },
    "apiaceae": {
      "webs": 121,
      "surveys": 18,
      "source_groups": 10,
      "plants": 167,
      "rosters": 591,
      "strata": 1,
      "total": {
        "est": [
          0.2513308732239883,
          0.1384271480353934,
          0.36423459841258315
        ]
      },
      "composition": {
        "est": [
          0.2118387010743139,
          0.09864534909146941,
          0.32503205305715843
        ]
      }
    },
    "asparagaceae": {
      "webs": 124,
      "surveys": 19,
      "source_groups": 10,
      "plants": 172,
      "rosters": 620,
      "strata": 1,
      "total": {
        "est": [
          0.28276527727927936,
          0.19120893627847207,
          0.37432161828008664
        ]
      },
      "composition": {
        "est": [
          0.23504853776605564,
          0.12125313004744638,
          0.3488439454846649
        ]
      }
    },
    "boraginaceae": {
      "webs": 120,
      "surveys": 19,
      "source_groups": 10,
      "plants": 168,
      "rosters": 594,
      "strata": 1,
      "total": {
        "est": [
          0.27349800135856583,
          0.17264646497151298,
          0.3743495377456187
        ]
      },
      "composition": {
        "est": [
          0.22993027969919994,
          0.12712290623664602,
          0.33273765316175385
        ]
      }
    },
    "brassicaceae": {
      "webs": 123,
      "surveys": 19,
      "source_groups": 10,
      "plants": 164,
      "rosters": 598,
      "strata": 1,
      "total": {
        "est": [
          0.27068263719478114,
          0.16655143600357122,
          0.374813838385991
        ]
      },
      "composition": {
        "est": [
          0.22694461563654755,
          0.11523498353302977,
          0.33865424774006536
        ]
      }
    },
    "buxaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.268103417227105,
          0.16938065444466888,
          0.36682618000954115
        ]
      },
      "composition": {
        "est": [
          0.2255083817099917,
          0.12087410835377341,
          0.33014265506621
        ]
      }
    },
    "campanulaceae": {
      "webs": 119,
      "surveys": 18,
      "source_groups": 10,
      "plants": 162,
      "rosters": 575,
      "strata": 1,
      "total": {
        "est": [
          0.29697826227816204,
          0.19269537226754446,
          0.4012611522887796
        ]
      },
      "composition": {
        "est": [
          0.23309231801639935,
          0.06287469642861263,
          0.40330993960418604
        ]
      }
    },
    "caprifoliaceae": {
      "webs": 123,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 620,
      "strata": 1,
      "total": {
        "est": [
          0.2659246050408134,
          0.16597590648071173,
          0.3658733036009151
        ]
      },
      "composition": {
        "est": [
          0.21967377131260493,
          0.11193225686775574,
          0.32741528575745416
        ]
      }
    },
    "caryophyllaceae": {
      "webs": 124,
      "surveys": 18,
      "source_groups": 10,
      "plants": 167,
      "rosters": 613,
      "strata": 1,
      "total": {
        "est": [
          0.29799314718333025,
          0.20250203492696578,
          0.39348425943969473
        ]
      },
      "composition": {
        "est": [
          0.25836122084449575,
          0.120022635890533,
          0.39669980579845854
        ]
      }
    },
    "celastraceae": {
      "webs": 124,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 623,
      "strata": 1,
      "total": {
        "est": [
          0.2592324113676623,
          0.16166839344584877,
          0.3567964292894758
        ]
      },
      "composition": {
        "est": [
          0.22372434692833867,
          0.1204290048939902,
          0.3270196889626872
        ]
      }
    },
    "cistaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 622,
      "strata": 1,
      "total": {
        "est": [
          0.26899914982712797,
          0.17070259679971542,
          0.3672957028545405
        ]
      },
      "composition": {
        "est": [
          0.2258439846899713,
          0.12134109432295598,
          0.3303468750569866
        ]
      }
    },
    "convolvulaceae": {
      "webs": 120,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 597,
      "strata": 1,
      "total": {
        "est": [
          0.26070618484736025,
          0.16896693683156527,
          0.3524454328631552
        ]
      },
      "composition": {
        "est": [
          0.2292386842947419,
          0.12427245542080613,
          0.3342049131686777
        ]
      }
    },
    "cornaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 622,
      "strata": 1,
      "total": {
        "est": [
          0.2689353146278826,
          0.16863276729108523,
          0.36923786196468
        ]
      },
      "composition": {
        "est": [
          0.22735976907643904,
          0.12238536118413632,
          0.3323341769687418
        ]
      }
    },
    "crassulaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 172,
      "rosters": 619,
      "strata": 1,
      "total": {
        "est": [
          0.2548538859502508,
          0.14632789546496375,
          0.36337987643553793
        ]
      },
      "composition": {
        "est": [
          0.21650614032064683,
          0.10887152009183085,
          0.32414076054946284
        ]
      }
    },
    "cucurbitaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 623,
      "strata": 1,
      "total": {
        "est": [
          0.2698478431368854,
          0.16974686284649076,
          0.3699488234272801
        ]
      },
      "composition": {
        "est": [
          0.22658039439092878,
          0.12262054156917107,
          0.3305402472126865
        ]
      }
    },
    "cyperaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.26872076633486336,
          0.17029640085542355,
          0.3671451318143032
        ]
      },
      "composition": {
        "est": [
          0.22572577809785435,
          0.12117727520481084,
          0.33027428099089784
        ]
      }
    },
    "euphorbiaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 623,
      "strata": 1,
      "total": {
        "est": [
          0.2678367886831674,
          0.16897881117056737,
          0.36669476619576746
        ]
      },
      "composition": {
        "est": [
          0.22534481782560145,
          0.1206444072597774,
          0.33004522839142547
        ]
      }
    },
    "fabaceae": {
      "webs": 68,
      "surveys": 16,
      "source_groups": 9,
      "plants": 123,
      "rosters": 287,
      "strata": 1,
      "total": {
        "est": [
          0.08531473155038855,
          -0.07304493440533302,
          0.2436743975061101
        ]
      },
      "composition": {
        "est": [
          0.0013074022722217998,
          -0.16057539416746092,
          0.1631901987119045
        ]
      }
    },
    "gentianaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 621,
      "strata": 1,
      "total": {
        "est": [
          0.268211780357312,
          0.1674298131678937,
          0.3689937475467303
        ]
      },
      "composition": {
        "est": [
          0.225509718292319,
          0.12083728701722278,
          0.3301821495674152
        ]
      }
    },
    "geraniaceae": {
      "webs": 120,
      "surveys": 19,
      "source_groups": 10,
      "plants": 164,
      "rosters": 593,
      "strata": 1,
      "total": {
        "est": [
          0.2794772523642513,
          0.18110541119407958,
          0.37784909353442303
        ]
      },
      "composition": {
        "est": [
          0.23831353026365096,
          0.1277920761890936,
          0.3488349843382083
        ]
      }
    },
    "grossulariaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.26819948061709237,
          0.1695244996080431,
          0.3668744616261416
        ]
      },
      "composition": {
        "est": [
          0.22550838170999174,
          0.12087410835377344,
          0.33014265506621004
        ]
      }
    },
    "hydrangeaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.2674447489607739,
          0.16939811849026978,
          0.3654913794312781
        ]
      },
      "composition": {
        "est": [
          0.2254394696575575,
          0.12077749953065559,
          0.33010143978445944
        ]
      }
    },
    "hypericaceae": {
      "webs": 122,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 595,
      "strata": 1,
      "total": {
        "est": [
          0.2858926888318987,
          0.1858497342474481,
          0.38593564341634934
        ]
      },
      "composition": {
        "est": [
          0.23934384799848993,
          0.12044113308480173,
          0.35824656291217816
        ]
      }
    },
    "lamiaceae": {
      "webs": 119,
      "surveys": 19,
      "source_groups": 10,
      "plants": 148,
      "rosters": 560,
      "strata": 1,
      "total": {
        "est": [
          0.28870490241542085,
          0.15780075359547396,
          0.41960905123536774
        ]
      },
      "composition": {
        "est": [
          0.24087888573550986,
          0.13368350459996298,
          0.34807426687105675
        ]
      }
    },
    "linaceae": {
      "webs": 124,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 621,
      "strata": 1,
      "total": {
        "est": [
          0.2583805998632122,
          0.15041809270101808,
          0.36634310702540634
        ]
      },
      "composition": {
        "est": [
          0.21796356700355868,
          0.11417522947955172,
          0.32175190452756564
        ]
      }
    },
    "lythraceae": {
      "webs": 123,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 614,
      "strata": 1,
      "total": {
        "est": [
          0.27556975605507,
          0.18031148885336334,
          0.37082802325677666
        ]
      },
      "composition": {
        "est": [
          0.2301509472010317,
          0.12611042348255525,
          0.3341914709195082
        ]
      }
    },
    "malvaceae": {
      "webs": 123,
      "surveys": 19,
      "source_groups": 10,
      "plants": 171,
      "rosters": 615,
      "strata": 1,
      "total": {
        "est": [
          0.2662564806658901,
          0.16641682187017706,
          0.36609613946160313
        ]
      },
      "composition": {
        "est": [
          0.22128176394528437,
          0.12016390817718264,
          0.3223996197133861
        ]
      }
    },
    "oleaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 621,
      "strata": 1,
      "total": {
        "est": [
          0.2701553998614797,
          0.17116381112946027,
          0.3691469885934991
        ]
      },
      "composition": {
        "est": [
          0.2277951839751219,
          0.12344639017267017,
          0.33214397777757365
        ]
      }
    },
    "onagraceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 620,
      "strata": 1,
      "total": {
        "est": [
          0.26983409571974976,
          0.17246113453398837,
          0.36720705690551114
        ]
      },
      "composition": {
        "est": [
          0.22659307732942477,
          0.12279866187718946,
          0.3303874927816601
        ]
      }
    },
    "orchidaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 171,
      "rosters": 620,
      "strata": 1,
      "total": {
        "est": [
          0.2673005768485711,
          0.16899614362206933,
          0.3656050100750729
        ]
      },
      "composition": {
        "est": [
          0.22605514791479983,
          0.12175093324842573,
          0.33035936258117393
        ]
      }
    },
    "orobanchaceae": {
      "webs": 123,
      "surveys": 19,
      "source_groups": 10,
      "plants": 170,
      "rosters": 613,
      "strata": 1,
      "total": {
        "est": [
          0.2913762168060184,
          0.1711897788838275,
          0.4115626547282093
        ]
      },
      "composition": {
        "est": [
          0.25604564511075223,
          0.11141385849720842,
          0.40067743172429604
        ]
      }
    },
    "papaveraceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.26787431354568675,
          0.1690346760226767,
          0.3667139510686968
        ]
      },
      "composition": {
        "est": [
          0.22552962645171182,
          0.1208750823404155,
          0.33018417056300814
        ]
      }
    },
    "plantaginaceae": {
      "webs": 115,
      "surveys": 17,
      "source_groups": 8,
      "plants": 167,
      "rosters": 579,
      "strata": 1,
      "total": {
        "est": [
          0.28971282733152054,
          0.18125836746481105,
          0.39816728719823
        ]
      },
      "composition": {
        "est": [
          0.2742261595072524,
          0.14666093856274706,
          0.40179138045175766
        ]
      }
    },
    "polygalaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 621,
      "strata": 1,
      "total": {
        "est": [
          0.2672991708291949,
          0.16815700772160844,
          0.36644133393678135
        ]
      },
      "composition": {
        "est": [
          0.22542406742540472,
          0.12075587347938921,
          0.3300922613714202
        ]
      }
    },
    "polygonaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.26789905844932843,
          0.16907271887627395,
          0.3667253980223829
        ]
      },
      "composition": {
        "est": [
          0.22532420648631063,
          0.12065213131734316,
          0.3299962816552781
        ]
      }
    },
    "primulaceae": {
      "webs": 121,
      "surveys": 19,
      "source_groups": 10,
      "plants": 172,
      "rosters": 609,
      "strata": 1,
      "total": {
        "est": [
          0.2774821852015552,
          0.17416303483888884,
          0.3808013355642216
        ]
      },
      "composition": {
        "est": [
          0.23158332094563444,
          0.1295537158100025,
          0.33361292608126636
        ]
      }
    },
    "ranunculaceae": {
      "webs": 119,
      "surveys": 19,
      "source_groups": 10,
      "plants": 170,
      "rosters": 566,
      "strata": 1,
      "total": {
        "est": [
          0.24764354937611327,
          0.1048292241412151,
          0.39045787461101145
        ]
      },
      "composition": {
        "est": [
          0.1980664335935356,
          0.09622379669323947,
          0.29990907049383175
        ]
      }
    },
    "resedaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 615,
      "strata": 1,
      "total": {
        "est": [
          0.283239593478878,
          0.17551655832702712,
          0.3909626286307289
        ]
      },
      "composition": {
        "est": [
          0.2548730750013363,
          0.1508736126812164,
          0.35887253732145624
        ]
      }
    },
    "rubiaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 171,
      "rosters": 619,
      "strata": 1,
      "total": {
        "est": [
          0.26694969807885854,
          0.16931723189949716,
          0.36458216425821993
        ]
      },
      "composition": {
        "est": [
          0.22522745081938553,
          0.12085501225944573,
          0.32959988937932533
        ]
      }
    },
    "sapindaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.2682815413212491,
          0.1695060104123524,
          0.36705707223014583
        ]
      },
      "composition": {
        "est": [
          0.2249340838366616,
          0.12014465428205956,
          0.32972351339126366
        ]
      }
    },
    "saxifragaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.2675762556979454,
          0.16870879689510895,
          0.36644371450078184
        ]
      },
      "composition": {
        "est": [
          0.22542830392358792,
          0.1207636624361261,
          0.3300929454110497
        ]
      }
    },
    "scrophulariaceae": {
      "webs": 124,
      "surveys": 19,
      "source_groups": 10,
      "plants": 173,
      "rosters": 621,
      "strata": 1,
      "total": {
        "est": [
          0.2711849617032115,
          0.17427326131412713,
          0.36809666209229586
        ]
      },
      "composition": {
        "est": [
          0.22878827711969757,
          0.12521749832098744,
          0.3323590559184077
        ]
      }
    },
    "verbenaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 615,
      "strata": 1,
      "total": {
        "est": [
          0.26920833934582583,
          0.1711900421239373,
          0.36722663656771437
        ]
      },
      "composition": {
        "est": [
          0.2261530280020874,
          0.12158738808826011,
          0.33071866791591464
        ]
      }
    },
    "violaceae": {
      "webs": 125,
      "surveys": 19,
      "source_groups": 10,
      "plants": 174,
      "rosters": 624,
      "strata": 1,
      "total": {
        "est": [
          0.26887888447212394,
          0.17015939927619306,
          0.3675983696680548
        ]
      },
      "composition": {
        "est": [
          0.22484252938697583,
          0.12002857891690162,
          0.32965647985705004
        ]
      }
    }
  },
  "fabaceae_matched_before": {
    "webs": 68,
    "surveys": 16,
    "source_groups": 9,
    "plants": 147,
    "rosters": 405,
    "strata": 1,
    "total": {
      "est": [
        0.16579295750491563,
        0.009867843173995083,
        0.3217180718358362
      ],
      "p": [
        0.0543,
        0.2226,
        0.1061,
        0.2297,
        0.0809
      ]
    },
    "composition": {
      "est": [
        0.10988843668638702,
        -0.07643781694646275,
        0.2962146903192368
      ],
      "p": [
        0.1453,
        0.44,
        0.1875,
        0.4072,
        0.1613
      ]
    }
  },
  "fabaceae_matched_after": {
    "webs": 68,
    "surveys": 16,
    "source_groups": 9,
    "plants": 123,
    "rosters": 287,
    "strata": 1,
    "total": {
      "est": [
        0.08531473155038855,
        -0.07304493440533302,
        0.2436743975061101
      ],
      "p": [
        0.1847,
        0.1248,
        0.2284,
        0.1174,
        0.1983
      ]
    },
    "composition": {
      "est": [
        0.0013074022722217998,
        -0.16057539416746092,
        0.1631901987119045
      ],
      "p": [
        0.4995,
        0.4897,
        0.4929,
        0.5382,
        0.4913
      ]
    }
  },
  "fabaceae_paired_loss": {
    "total": [
      0.08047822595452693,
      0.032402238200919385,
      0.12855421370813447
    ],
    "composition": [
      0.10858103441416513,
      0.023219808290439944,
      0.19394226053789032
    ]
  },
  "coverage": {
    "plant_species": 175,
    "mapped_family": 175,
    "families": 45,
    "visitor_species": 183
  }
}
```
