# Keel architecture, symmetry and bee community structure

This exploratory analysis extends #177 to annual survey × coordinate networks (at least five initial plant and bee taxa, at least four classified plants with eligible bee records). Contrast three classes: non-Fabaceae radial, non-Fabaceae bilateral, and bilateral Fabaceae belonging to a conservative list of typical papilionaceous genera. The list is a botanical proxy based on the regional floras and Papilionoideae descriptions (https://www.legumedata.org/taxonomy/papilionoideae/ , https://flora.nhm-wien.ac.at/Seiten-Familien/Fabaceae.htm , https://botanik-bochum.de/peloponnes/FamFabaceae5.htm , https://accs.uaa.alaska.edu/wp-content/uploads/2015_Identification_of_Non-native_Plants_in_AK.pdf). Check actual genera/species in the output. Non-Fabaceae bilateral plants may also have enclosed structures. Neither class membership nor a genus assignment is a direct measure of operative strength. Some papilionaceous structures vary even within genera. Fabaceae genus-level trait dataset 10.17632/hh42swfh9w.3 was inaccessible via the tested Mendeley APIs (403). The Swiss flora supplement (10.1186/s12862-022-02061-2) was downloaded but does not yield usable architecture rows using the DOCX table reader. NHM exact species records use pinned OCR-extracted traits. Corolla length is midpoint of validated tube length range in cm, log2 transformed. Petal fusion is free vs fused. Six species with independently published opening-mechanism observations were taken from Córdoba & Cocucci 2011, https://pmc.ncbi.nlm.nih.gov/articles/PMC3177674/ . Exact species overlap is audited; no imputation of strength or mechanism class.

Pairwise contrasts weight distinct bee species within plants equally, plants within architecture classes equally, webs within surveys equally and surveys equally. Common contrasts require all three architecture classes in the same web. Source-group jackknife t intervals; the five p values are upper-tail bee spectral, plant spectral, joint spectral, ranked binary plant and ranked binary plant plus bee spectral. Plant trait nulls use pair-specific observed tip sets and fixed observed class scaling and eligibility as in #177; the binary rank variant is approximate. The genus share total variation is half the L1 distance between survey-averaged genus-share class contrasts. Its upper-tail null uses spectral plant labels and fixed support. Genus mean size estimated once in the eligible visitor pool of each panel. Modes: all bees, noBombus, no4 (also excludes Apis, Megachile and Lasioglossum). Samples can change between modes. No family-specific causal inference, no abundance weights or functional pollination data.

Held-source-group prediction uses within-web centered features (bilateral, then bilateral+keel proxy, then measured corolla trait where available). MSE sums link-group held-out weighted squared errors; columns are actual mean log2 ITD, genus-mean log2 ITD and the summed squared error of genus shares. Complete-case comparisons within each model family. Genus means are fixed independently of labels using measured species sizes. Tube partial model projects the centered length against symmetry and keel indicators with survey/web weights, tests the remaining size slope using a fixed observed residual denominator with 9,999 phylogenetic spectral draws (bee, plant, joint), and deletes linked source groups for t intervals. Exploratory tests without multiplicity correction. 

## Results

[Successful final run 51231553410](https://github.com/zuizui0223/fd/actions/runs/51231553410), e5beba02e174d6678e4b7acdee1e589bacf842db. Common-web architecture contrasts (radial, other bilateral, typical papilionaceous Fabaceae) reproduce the main qualitative pattern. With all bees, the other bilateral minus radial contrast is 0.2634 and keel minus other bilateral is 0.1769. Without Bombus these become 0.0675 and 0.3465. Without all four genera they become 0.1877 and 0.1140, with the second interval crossing zero. Full genus share profile differences are weaker than size-weighted contrasts in some panels. The keel class is nested in Fabaceae; these are differences in classes, not independent effects of opening mechanics and lineage. The measured corolla tube partial size slope is 0.0723 [0.0423,0.1023] with all bees (bee-only spectral p=0.0565, plant-only p=0.0012, joint p=0.0020). The genus-mean slope is 0.0794 [0.0520,0.1068], bee-only p=0.0267. Neither slope exceeds the separate or joint phylogenetic nulls without Bombus at 0.05. Petal fusion has insufficient coverage (3 plants overall); actual opening-mechanism observations overlap one species (Spartium junceum) in the focal study, so no force/trigger regression is possible. The additional 2025 five-species mechanical study (10.3390/plants14111568, Thermopsis lanceolata, Astragalus galactites, Vicia bungei, Oxytropis ochrantha var. longisepala and Sophora flavescens) has no exact species overlap with the focal proxy-class species listed below. Independent opening-strength measurements are required to determine a mechanical explanation.

## Full results

```json
{
 "all": {
  "tube_partial": {
   "plants": 134,
   "webs": 400,
   "groups": 14,
   "surveys": 31,
   "total": {
    "est": [
     0.0723186751895077,
     0.042309885641347425,
     0.10232746473766798
    ],
    "p": [
     0.0565,
     0.0012,
     0.002
    ]
   },
   "composition": {
    "est": [
     0.0793882991586805,
     0.0519623558092267,
     0.10681424250813429
    ],
    "p": [
     0.0267,
     0.0005,
     0.0001
    ]
   }
  },
  "contrasts": {
   "1-0": {
    "webs": 361,
    "surveys": 30,
    "groups": 15,
    "plants": 354,
    "total": {
     "est": [
      0.25431455181951224,
      0.03430793013954814,
      0.47432117349947633
     ],
     "p": [
      0.0426,
      0.0056,
      0.003,
      0.0135,
      0.0023
     ]
    },
    "composition": {
     "est": [
      0.2769625354631919,
      0.06269218720246927,
      0.4912328837239145
     ],
     "p": [
      0.0157,
      0.0078,
      0.0008,
      0.0113,
      0.0007
     ]
    },
    "genus_shift": {
     "Andrena": -0.007664002118700814,
     "Panurginus": -0.0027685185185185187,
     "Panurgus": -0.0008742782272194036,
     "Amegilla": 0.0005555555555555556,
     "Anthophora": 0.01210791972512911,
     "Apis": -0.07577120869089105,
     "Bombus": 0.19286898856406462,
     "Ceratina": 0.004291330231137193,
     "Epeoloides": 0,
     "Epeolus": -0.000015628094672212334,
     "Eucera": 0.003976543142509529,
     "Habropoda": 0.0011904761904761904,
     "Melecta": 0.00019841269841269836,
     "Nomada": -0.0009917412579637504,
     "Pasites": 0.00009057971014492754,
     "Tetralonia": -0.0002922650541698161,
     "Thyreus": 0.00022149600580973123,
     "Xylocopa": -0.001924114763750618,
     "Colletes": -0.0008253002554837871,
     "Hylaeus": -0.0045244153269570556,
     "Dufourea": -0.0007352941176470588,
     "Halictus": 0.00004676984935066304,
     "Lasioglossum": -0.10545098079078688,
     "Nomiapis": -0.00043794724741016305,
     "Nomioides": -0.00006038647342995168,
     "Rophites": 0.00013888888888888892,
     "Sphecodes": -0.020727924748404857,
     "Systropha": -0.0033333333333333335,
     "Anthidiellum": -0.0006457216767319068,
     "Anthidium": 0.002468808520974631,
     "Chelostoma": -0.018090069816479502,
     "Coelioxys": 0.0005987491333871733,
     "Heriades": 0.0017131924593142773,
     "Hoplitis": 0.006444613153049244,
     "Megachile": 0.0037798684320018558,
     "Osmia": -0.0014123292259418494,
     "Pseudoanthidium": 0.00023597452265930525,
     "Rhodanthidium": 0.0034567901234567903,
     "Stelis": 0.0006602155757633167,
     "Trachusa": 0.0002032315451433098,
     "Dasypoda": 0.0014502787226001515,
     "Macropis": -0.0019655257936507936,
     "Melitta": 0.011812302782314224
    },
    "genus_tv": 0.2485109855321433,
    "genus_tv_plant_p": 0.0136
   },
   "1-0_common": {
    "webs": 311,
    "surveys": 30,
    "groups": 15,
    "plants": 330,
    "total": {
     "est": [
      0.26343515166846343,
      0.043677858350784304,
      0.48319244498614256
     ],
     "p": [
      0.0427,
      0.0071,
      0.0023,
      0.019,
      0.0023
     ]
    },
    "composition": {
     "est": [
      0.2823047428532052,
      0.06733154309352143,
      0.49727794261288905
     ],
     "p": [
      0.016,
      0.0087,
      0.0008,
      0.0146,
      0.0007
     ]
    },
    "genus_shift": {
     "Andrena": -0.0045974394873397745,
     "Panurginus": -0.0024060846560846564,
     "Panurgus": -0.0005354020979020979,
     "Amegilla": 0.0005952380952380952,
     "Anthophora": 0.01415271476208976,
     "Apis": -0.0745341041738212,
     "Bombus": 0.19352168556474778,
     "Ceratina": 0.0069384412951025,
     "Epeoloides": 0,
     "Epeolus": -0.000018413299663299672,
     "Eucera": 0.003574585137085137,
     "Habropoda": 0.0011904761904761904,
     "Melecta": 0.00019841269841269836,
     "Nomada": -0.0012748563048436783,
     "Pasites": 0.00009057971014492754,
     "Tetralonia": -0.0002469135802469136,
     "Thyreus": 0,
     "Xylocopa": -0.0022846270242103577,
     "Colletes": -0.0010557445383834272,
     "Hylaeus": 0.0005302180923909985,
     "Dufourea": -0.00078125,
     "Halictus": -0.0006178793459116106,
     "Lasioglossum": -0.11772897287641215,
     "Nomiapis": -0.00044144864797038714,
     "Nomioides": -0.00006038647342995168,
     "Rophites": 0.00013888888888888892,
     "Sphecodes": -0.021083452203772248,
     "Systropha": 0,
     "Anthidiellum": -0.0006494924157967633,
     "Anthidium": 0.00317995502551662,
     "Chelostoma": -0.019166053456457492,
     "Coelioxys": 0.0006758251142309113,
     "Heriades": 0.002274652490749799,
     "Hoplitis": 0.0019612641283836925,
     "Megachile": 0.004180673040461399,
     "Osmia": -0.002626123766205416,
     "Pseudoanthidium": 0.00023597452265930525,
     "Rhodanthidium": 0.00037037037037037106,
     "Stelis": 0.0009891252735455636,
     "Trachusa": 0.00024867658796230225,
     "Dasypoda": 0.005123456790123457,
     "Macropis": -0.0020142886214314787,
     "Melitta": 0.011951719191302525
    },
    "genus_tv": 0.2521229329698829,
    "genus_tv_plant_p": 0.0161
   },
   "2-0": {
    "webs": 406,
    "surveys": 31,
    "groups": 15,
    "plants": 278,
    "total": {
     "est": [
      0.4399751587296924,
      0.19867368060639856,
      0.6812766368529862
     ],
     "p": [
      0.0127,
      0.048,
      0.0077,
      0.3451,
      0.0079
     ]
    },
    "composition": {
     "est": [
      0.45209614463330333,
      0.24297094052838344,
      0.6612213487382232
     ],
     "p": [
      0.0017,
      0.048,
      0.0009,
      0.3459,
      0.0013
     ]
    },
    "genus_shift": {
     "Andrena": -0.04767768195251024,
     "Panurginus": -0.0025366329327429892,
     "Panurgus": -0.0028222785279236893,
     "Amegilla": 0,
     "Anthophora": -0.0007304108653136169,
     "Apis": -0.00478473390018575,
     "Bombus": 0.2387902781903602,
     "Ceratina": 0.0058869860619436935,
     "Epeoloides": -0.0013440860215053765,
     "Epeolus": -0.000045821114369501466,
     "Eucera": 0.02004214517691427,
     "Habropoda": 0,
     "Melecta": 0,
     "Nomada": -0.0032775063634089994,
     "Pasites": 0.00005147563486616335,
     "Tetralonia": 0.0002378900230044806,
     "Thyreus": 0,
     "Xylocopa": 0.010877323599690776,
     "Colletes": -0.00965563346677477,
     "Hylaeus": -0.015887610734569093,
     "Dufourea": -0.0007560483870967742,
     "Halictus": -0.008156885347486174,
     "Lasioglossum": -0.1924609445189736,
     "Nomiapis": 0.00006991668311009,
     "Nomioides": -0.000028597574925646303,
     "Rophites": 0,
     "Sphecodes": -0.013291331951506427,
     "Systropha": 0,
     "Anthidiellum": 0.010447053795598701,
     "Anthidium": 0.005428229261588561,
     "Chelostoma": -0.029362899954224163,
     "Coelioxys": 0.0007159450854757992,
     "Heriades": -0.0002540013913542821,
     "Hoplitis": 0.00045815809142239663,
     "Megachile": 0.011002108368603821,
     "Osmia": 0.021658723625056407,
     "Pseudoanthidium": 0.000057195149851292606,
     "Rhodanthidium": -0.0019924098671726754,
     "Stelis": 0.00011859582542694497,
     "Trachusa": 0.01233348058399695,
     "Dasypoda": -0.0000020001280081925277,
     "Macropis": -0.001954723850761993,
     "Melitta": -0.0011532663060964978
    },
    "genus_tv": 0.33817550515691047,
    "genus_tv_plant_p": 0.0763
   },
   "2-0_common": {
    "webs": 311,
    "surveys": 30,
    "groups": 15,
    "plants": 263,
    "total": {
     "est": [
      0.44034084071390445,
      0.18732289540315739,
      0.6933587860246515
     ],
     "p": [
      0.0078,
      0.0489,
      0.0032,
      0.3612,
      0.0034
     ]
    },
    "composition": {
     "est": [
      0.449559705637592,
      0.240000645533635,
      0.659118765741549
     ],
     "p": [
      0.0007,
      0.053,
      0.0006,
      0.3627,
      0.0003
     ]
    },
    "genus_shift": {
     "Andrena": -0.04636081489672595,
     "Panurginus": -0.003146825396825397,
     "Panurgus": -0.0005354020979020979,
     "Amegilla": 0,
     "Anthophora": -0.0003832847322430656,
     "Apis": 0.0069187290056012115,
     "Bombus": 0.21375101482743605,
     "Ceratina": 0.0054761438384662705,
     "Epeoloides": 0,
     "Epeolus": -0.00004734848484848485,
     "Eucera": 0.021602612793585017,
     "Habropoda": 0,
     "Melecta": 0,
     "Nomada": -0.0011204222615207465,
     "Pasites": 0.00007246376811594203,
     "Tetralonia": 0.00034832451499118165,
     "Thyreus": 0,
     "Xylocopa": 0.016763392857142866,
     "Colletes": -0.00022497872497872503,
     "Hylaeus": -0.015387956517295,
     "Dufourea": -0.00078125,
     "Halictus": -0.006769765386570078,
     "Lasioglossum": -0.20324167669977694,
     "Nomiapis": 0.00024188899868247686,
     "Nomioides": -0.00006038647342995168,
     "Rophites": 0,
     "Sphecodes": -0.02131288682466219,
     "Systropha": 0,
     "Anthidiellum": 0.011309237729527586,
     "Anthidium": 0.0050189919758372135,
     "Chelostoma": -0.024963194843876664,
     "Coelioxys": 0.0009417343928213491,
     "Heriades": 0.0002711087221956787,
     "Hoplitis": 0.0009499930268240294,
     "Megachile": 0.010923862330148276,
     "Osmia": 0.020778516867694035,
     "Pseudoanthidium": 0.00012077294685990339,
     "Rhodanthidium": -0.0020238095238095236,
     "Stelis": 0.00014880952380952377,
     "Trachusa": 0.006860977261274881,
     "Dasypoda": -0.000024928774928774906,
     "Macropis": -0.0020142886214314787,
     "Melitta": 0.005900644879811547
    },
    "genus_tv": 0.3283992202608251,
    "genus_tv_plant_p": 0.1266
   },
   "2-1": {
    "webs": 334,
    "surveys": 32,
    "groups": 15,
    "plants": 164,
    "total": {
     "est": [
      0.15580223885263073,
      0.05496053520997313,
      0.2566439424952883
     ],
     "p": [
      0.0369,
      0.0604,
      0.017,
      0.1517,
      0.0081
     ]
    },
    "composition": {
     "est": [
      0.1503200124034946,
      0.06258336791626051,
      0.2380566568907287
     ],
     "p": [
      0.0372,
      0.0479,
      0.017,
      0.157,
      0.0077
     ]
    },
    "genus_shift": {
     "Andrena": -0.03989955378805976,
     "Panurginus": -0.0006944444444444444,
     "Panurgus": 0,
     "Amegilla": -0.0005040322580645161,
     "Anthophora": -0.013241896947494107,
     "Apis": 0.07477832943551843,
     "Bombus": 0.015792201697315704,
     "Ceratina": -0.0006723375761573553,
     "Epeoloides": 0,
     "Epeolus": -0.00002712673611111111,
     "Eucera": 0.017528021244347245,
     "Habropoda": -0.0010912698412698413,
     "Melecta": -0.00018601190476190475,
     "Nomada": -0.0001194923978508443,
     "Pasites": -0.000016983695652173873,
     "Tetralonia": 0.0005040322580645161,
     "Thyreus": 0,
     "Xylocopa": 0.011564804793971461,
     "Colletes": 0.0008190939291885021,
     "Hylaeus": -0.014346421027097971,
     "Dufourea": 0,
     "Halictus": -0.004472467009776536,
     "Lasioglossum": -0.08401922643826254,
     "Nomiapis": 0.0006316284677001936,
     "Nomioides": 0,
     "Rophites": -0.00013020833333333333,
     "Sphecodes": -0.00010454514685372422,
     "Systropha": 0,
     "Anthidiellum": 0.010392037334232503,
     "Anthidium": 0.00430010850459249,
     "Chelostoma": -0.0052943078100588185,
     "Coelioxys": 0.00020779498530857244,
     "Heriades": -0.0018877657445438825,
     "Hoplitis": -0.00023138216353092757,
     "Megachile": 0.006091459274841709,
     "Osmia": 0.025947862063520902,
     "Pseudoanthidium": -0.00010800147731193928,
     "Rhodanthidium": -0.0026097670250896056,
     "Stelis": -0.000759372657821115,
     "Trachusa": 0.0070895096593541285,
     "Dasypoda": -0.004837342923280422,
     "Macropis": 0,
     "Melitta": -0.00039292630112942764
    },
    "genus_tv": 0.17564688364795633,
    "genus_tv_plant_p": 0.0903
   },
   "2-1_common": {
    "webs": 311,
    "surveys": 30,
    "groups": 15,
    "plants": 161,
    "total": {
     "est": [
      0.17690568904544118,
      0.07070920221783777,
      0.2831021758730446
     ],
     "p": [
      0.0277,
      0.0351,
      0.0124,
      0.1589,
      0.0074
     ]
    },
    "composition": {
     "est": [
      0.1672549627843869,
      0.07630538833631428,
      0.2582045372324595
     ],
     "p": [
      0.0311,
      0.0276,
      0.0154,
      0.1645,
      0.0082
     ]
    },
    "genus_shift": {
     "Andrena": -0.04176337540938618,
     "Panurginus": -0.0007407407407407407,
     "Panurgus": 0,
     "Amegilla": -0.0005952380952380952,
     "Anthophora": -0.014535999494332826,
     "Apis": 0.08145283317942247,
     "Bombus": 0.020229329262688278,
     "Ceratina": -0.0014622974566362267,
     "Epeoloides": 0,
     "Epeolus": -0.000028935185185185186,
     "Eucera": 0.01802802765649988,
     "Habropoda": -0.0011904761904761904,
     "Melecta": -0.00019841269841269839,
     "Nomada": 0.00015443404332293232,
     "Pasites": -0.00001811594202898547,
     "Tetralonia": 0.0005952380952380952,
     "Thyreus": 0,
     "Xylocopa": 0.01904801988135322,
     "Colletes": 0.0008307658134047022,
     "Hylaeus": -0.015918174609685996,
     "Dufourea": 0,
     "Halictus": -0.006151886040658468,
     "Lasioglossum": -0.08551270382336477,
     "Nomiapis": 0.0006833376466528642,
     "Nomioides": 0,
     "Rophites": -0.0001388888888888889,
     "Sphecodes": -0.0002294346208899349,
     "Systropha": 0,
     "Anthidiellum": 0.011958730145324347,
     "Anthidium": 0.001839036950320594,
     "Chelostoma": -0.005797141387419164,
     "Coelioxys": 0.00026590927859043793,
     "Heriades": -0.0020035437685541205,
     "Hoplitis": -0.0010112711015596613,
     "Megachile": 0.006743189289686875,
     "Osmia": 0.02340464063389945,
     "Pseudoanthidium": -0.0001152015757994019,
     "Rhodanthidium": -0.0023941798941798944,
     "Stelis": -0.0008403157497360396,
     "Trachusa": 0.00661230067331258,
     "Dasypoda": -0.005148385565052231,
     "Macropis": 0,
     "Melitta": -0.006051074311490978
    },
    "genus_tv": 0.1918457925497167,
    "genus_tv_plant_p": 0.0451
   }
  },
  "predict": {
   "webs": 479,
   "surveys": 32,
   "groups": 15,
   "plants": 418,
   "mse": [
    [
     5.559493209260572,
     4.9387297262487415,
     9.291707197848107
    ],
    [
     5.55102589394882,
     4.92445030139923,
     9.301139137229836
    ]
   ],
   "coefficients": [
    [
     0.3131001281014752,
     0.3424263891465624
    ],
    [
     0.10627838110086234,
     0.09093096192241719
    ]
   ]
  },
  "tube": {
   "webs": 373,
   "surveys": 31,
   "groups": 14,
   "plants": 133,
   "mse": [
    [
     3.8811440775371437,
     3.6650454905891428,
     6.741334110422845
    ],
    [
     3.8929339341244775,
     3.6746828391950412,
     6.746831233610694
    ],
    [
     3.749986644996806,
     3.490877667476835,
     6.598733481939489
    ]
   ],
   "coefficients": [
    [
     0.3405819453053986,
     0.3524416495031448
    ],
    [
     -0.0015220744300849553,
     -0.002366327263845532
    ],
    [
     0.07268827796264252,
     0.0812069429781912
    ]
   ]
  },
  "fusion": {
   "webs": 0,
   "surveys": 0,
   "groups": 0,
   "plants": 0
  },
  "coverage": {
   "plants": 418,
   "bees": 348,
   "category_counts": {
    "0": 242,
    "1": 125,
    "2": 51
   },
   "keel_species": [
    "anthyllis vulneraria",
    "astragalus alpinus",
    "astragalus cicer",
    "astragalus glycyphyllos",
    "coronilla minima",
    "cytisus scoparius",
    "genista tinctoria",
    "hippocrepis comosa",
    "lathyrus latifolius",
    "lathyrus linifolius",
    "lathyrus pratensis",
    "lathyrus sylvestris",
    "lathyrus tuberosus",
    "lotus corniculatus",
    "lotus pedunculatus",
    "lupinus albus",
    "lupinus polyphyllus",
    "medicago falcata",
    "medicago lupulina",
    "medicago sativa",
    "melilotus albus",
    "melilotus officinalis",
    "onobrychis montana",
    "onobrychis viciifolia",
    "ononis natrix",
    "ononis pusilla",
    "ononis spinosa",
    "phaseolus vulgaris",
    "robinia pseudoacacia",
    "spartium junceum",
    "trifolium arvense",
    "trifolium badium",
    "trifolium campestre",
    "trifolium dubium",
    "trifolium fragiferum",
    "trifolium hybridum",
    "trifolium incarnatum",
    "trifolium medium",
    "trifolium montanum",
    "trifolium pratense",
    "trifolium repens",
    "trifolium rubens",
    "ulex europaeus",
    "vicia cracca",
    "vicia hirsuta",
    "vicia lutea",
    "vicia sativa",
    "vicia sepium",
    "vicia sylvatica",
    "vicia tetrasperma",
    "vicia villosa"
   ],
   "shape_matches": {
    "allium triquetrum": "campanulate",
    "asparagus officinalis": "campanulate",
    "bryonia alba": "campanulate",
    "buxus sempervirens": "calyciform",
    "campanula rotundifolia": "campanulate",
    "circaea lutetiana": "campanulate",
    "convolvulus arvensis": "campanulate",
    "muscari neglectum": "urceolate",
    "plantago major": "rotate",
    "ribes uva-crispa": "campanulate",
    "saxifraga granulata": "campanulate",
    "silene acaulis": "campanulate",
    "solanum dulcamara": "rotate"
   },
   "force_mechanism": {
    "spartium junceum": "explosive"
   },
   "tube_species": 137,
   "fusion_species": 3
  }
 },
 "noBombus": {
  "tube_partial": {
   "plants": 104,
   "webs": 219,
   "groups": 12,
   "surveys": 21,
   "total": {
    "est": [
     0.03145943764344933,
     0.0030896583139969624,
     0.059829216972901694
    ],
    "p": [
     0.224,
     0.1067,
     0.123
    ]
   },
   "composition": {
    "est": [
     0.02957876007374896,
     0.0021562083946244023,
     0.05700131175287352
    ],
    "p": [
     0.2208,
     0.1196,
     0.1163
    ]
   }
  },
  "contrasts": {
   "1-0": {
    "webs": 219,
    "surveys": 23,
    "groups": 14,
    "plants": 274,
    "total": {
     "est": [
      0.05102990920662764,
      -0.09103059348416384,
      0.19309041189741913
     ],
     "p": [
      0.211,
      0.2376,
      0.1572,
      0.2442,
      0.1838
     ]
    },
    "composition": {
     "est": [
      0.07060737435111931,
      -0.04039291038549321,
      0.18160765908773185
     ],
     "p": [
      0.0909,
      0.1569,
      0.0716,
      0.1629,
      0.0918
     ]
    },
    "genus_shift": {
     "Andrena": 0.020440721016719135,
     "Panurginus": -0.00249597423510467,
     "Panurgus": -0.0011923010564314912,
     "Anthophora": 0.019247685185185187,
     "Apis": -0.03780637980875291,
     "Ceratina": 0.011837458669604572,
     "Epeoloides": 0,
     "Epeolus": -0.0001365884518058431,
     "Eucera": 0.011104816859647777,
     "Habropoda": 0.0018115942028985505,
     "Melecta": 0.00036231884057971026,
     "Nomada": 0.00018144774378789667,
     "Pasites": 0.00012351778656126481,
     "Tetralonia": -0.00048309178743961346,
     "Thyreus": 0.00040760869565217384,
     "Xylocopa": -0.0017120284103979745,
     "Colletes": -0.0022127329192546587,
     "Hylaeus": 0.00786025912580611,
     "Dufourea": -0.001132246376811594,
     "Halictus": 0.000755627420898893,
     "Lasioglossum": -0.026116427100312242,
     "Nomiapis": -0.000616412572934312,
     "Nomioides": -0.0000823451910408432,
     "Rophites": 0.00036231884057971015,
     "Sphecodes": -0.00038319613864752703,
     "Systropha": -0.004347826086956522,
     "Anthidiellum": -0.0012568038753809506,
     "Anthidium": 0.00602917111069285,
     "Chelostoma": -0.052530167095384495,
     "Coelioxys": 0.0017493778363343584,
     "Heriades": 0.003282396950875212,
     "Hoplitis": 0.009588153717789273,
     "Megachile": 0.018780115670898496,
     "Osmia": 0.012230899572047628,
     "Pseudoanthidium": 0.00033983729635903546,
     "Rhodanthidium": 0.004550740903397909,
     "Stelis": 0.000741914025162107,
     "Trachusa": 0.0016105935127674255,
     "Dasypoda": 0.00216931216931217,
     "Macropis": -0.00018115942028985507,
     "Melitta": -0.0028822066266119975
    },
    "genus_tv": 0.13556788715355744,
    "genus_tv_plant_p": 0.3242
   },
   "1-0_common": {
    "webs": 172,
    "surveys": 23,
    "groups": 14,
    "plants": 244,
    "total": {
     "est": [
      0.06752330926377405,
      -0.07419778098807435,
      0.20924439951562246
     ],
     "p": [
      0.1834,
      0.1934,
      0.1266,
      0.2074,
      0.1502
     ]
    },
    "composition": {
     "est": [
      0.08705740083987615,
      -0.027257975572321125,
      0.20137277725207342
     ],
     "p": [
      0.0874,
      0.13,
      0.0569,
      0.1469,
      0.0816
     ]
    },
    "genus_shift": {
     "Andrena": 0.03066351141126846,
     "Panurginus": -0.00031055900621118014,
     "Panurgus": -0.0007564898869246695,
     "Anthophora": 0.026046842650103524,
     "Apis": -0.043716878310696955,
     "Ceratina": 0.016642808345706892,
     "Epeoloides": 0,
     "Epeolus": -0.0001495284103979756,
     "Eucera": 0.011130187020887508,
     "Habropoda": 0.0018115942028985505,
     "Melecta": 0.00036231884057971026,
     "Nomada": -0.00024851691518358284,
     "Pasites": 0.00012351778656126481,
     "Tetralonia": -0.0005367686527106817,
     "Thyreus": 0,
     "Xylocopa": -0.00211352657004831,
     "Colletes": -0.0031488539640713554,
     "Hylaeus": 0.0005197457630169953,
     "Dufourea": -0.0012939958592132505,
     "Halictus": 0.002023856361448119,
     "Lasioglossum": -0.03315230851071793,
     "Nomiapis": -0.0006215885563711649,
     "Nomioides": -0.0000823451910408432,
     "Rophites": 0.00036231884057971015,
     "Sphecodes": 0.0007686570527714884,
     "Systropha": 0,
     "Anthidiellum": -0.0002604270637867474,
     "Anthidium": 0.008396824089758876,
     "Chelostoma": -0.06288942237311802,
     "Coelioxys": 0.0022203923290879815,
     "Heriades": 0.005012801208453382,
     "Hoplitis": 0.0021485921485921555,
     "Megachile": 0.020593678517070044,
     "Osmia": 0.014339541244993283,
     "Pseudoanthidium": 0.00033983729635903546,
     "Rhodanthidium": 0.0005249760080677957,
     "Stelis": 0.0014011753142187926,
     "Trachusa": 0.002007750703402877,
     "Dasypoda": 0.0063446054750402586,
     "Macropis": -0.00024154589371980678,
     "Melitta": -0.004262777446654257
    },
    "genus_tv": 0.15378553261086672,
    "genus_tv_plant_p": 0.3285
   },
   "2-0": {
    "webs": 260,
    "surveys": 26,
    "groups": 14,
    "plants": 228,
    "total": {
     "est": [
      0.4222229288936574,
      0.27205035615114803,
      0.5723955016361668
     ],
     "p": [
      0.0123,
      0.0856,
      0.0058,
      0.3676,
      0.0059
     ]
    },
    "composition": {
     "est": [
      0.4096406823746059,
      0.29070333568778095,
      0.5285780290614308
     ],
     "p": [
      0.014,
      0.086,
      0.0066,
      0.3676,
      0.0066
     ]
    },
    "genus_shift": {
     "Andrena": -0.02593371578557102,
     "Panurginus": -0.00016025641025641026,
     "Panurgus": -0.019858146661031275,
     "Anthophora": -0.0029497827374429936,
     "Apis": 0.17647903210761962,
     "Ceratina": 0.00695643879972849,
     "Epeoloides": -0.009615384615384616,
     "Epeolus": -0.0001717032967032967,
     "Eucera": 0.04455888587628784,
     "Habropoda": 0,
     "Melecta": 0,
     "Nomada": -0.0020833706891399207,
     "Pasites": 0.00007891045125087677,
     "Tetralonia": 0.00042697157058859184,
     "Thyreus": 0,
     "Xylocopa": 0.01258680555555556,
     "Colletes": 0.001346778221778222,
     "Hylaeus": -0.01616817873226231,
     "Dufourea": -0.0011446886446886445,
     "Halictus": -0.012091508263628783,
     "Lasioglossum": -0.23159334930577535,
     "Nomiapis": 0.00016107907065353858,
     "Nomioides": -0.00003409710856519367,
     "Rophites": 0,
     "Sphecodes": -0.008134217706128509,
     "Systropha": 0,
     "Anthidiellum": 0.016309465452625176,
     "Anthidium": 0.020679512486177873,
     "Chelostoma": -0.06529926279030727,
     "Coelioxys": 0.0010074721377912868,
     "Heriades": -0.00044747657779572667,
     "Hoplitis": 0.006793878482512713,
     "Megachile": 0.07003886536350994,
     "Osmia": 0.04091573474200626,
     "Pseudoanthidium": 0.00006819421713038734,
     "Rhodanthidium": -0.0020299145299145296,
     "Stelis": 0.00020032051282051281,
     "Trachusa": 0.019803674674998203,
     "Dasypoda": -0.0002564102564102564,
     "Macropis": -0.001701137219754241,
     "Melitta": -0.018739418392274727
    },
    "genus_tv": 0.4184120197230351,
    "genus_tv_plant_p": 0.1832
   },
   "2-0_common": {
    "webs": 172,
    "surveys": 23,
    "groups": 14,
    "plants": 196,
    "total": {
     "est": [
      0.41405260549352535,
      0.27346028252718124,
      0.5546449284598695
     ],
     "p": [
      0.0119,
      0.0727,
      0.0045,
      0.3767,
      0.0049
     ]
    },
    "composition": {
     "est": [
      0.40883416512502024,
      0.29578957644588394,
      0.5218787538041566
     ],
     "p": [
      0.0099,
      0.0755,
      0.0041,
      0.3767,
      0.0045
     ]
    },
    "genus_shift": {
     "Andrena": -0.005829372318502755,
     "Panurginus": -0.00031055900621118014,
     "Panurgus": -0.0007564898869246694,
     "Anthophora": -0.004599052986734147,
     "Apis": 0.1122081810441965,
     "Ceratina": 0.006143108099629839,
     "Epeoloides": 0,
     "Epeolus": -0.0002070393374741201,
     "Eucera": 0.03824138556022613,
     "Habropoda": 0,
     "Melecta": 0,
     "Nomada": -0.001447619744721194,
     "Pasites": 0.0001411631846414455,
     "Tetralonia": -0.0005367686527106817,
     "Thyreus": 0,
     "Xylocopa": 0.020729813664596277,
     "Colletes": 0.0021533920990442733,
     "Hylaeus": -0.013327723863438149,
     "Dufourea": -0.0012939958592132505,
     "Halictus": -0.008240136665343699,
     "Lasioglossum": -0.25758419101140956,
     "Nomiapis": 0.0005212058472928039,
     "Nomioides": -0.0000823451910408432,
     "Rophites": 0,
     "Sphecodes": -0.01146321607337041,
     "Systropha": 0,
     "Anthidiellum": 0.020822265678985048,
     "Anthidium": 0.020880655524512574,
     "Chelostoma": -0.07684387371887373,
     "Coelioxys": 0.001825318401405358,
     "Heriades": 0.0003116046594307464,
     "Hoplitis": 0.00695217642846101,
     "Megachile": 0.05400225986317883,
     "Osmia": 0.05175504583303849,
     "Pseudoanthidium": 0.0001646903820816864,
     "Rhodanthidium": -0.002898550724637681,
     "Stelis": 0.00038819875776397513,
     "Trachusa": 0.015774937622763704,
     "Dasypoda": -0.0005797101449275362,
     "Macropis": -0.00024154589371980678,
     "Melitta": 0.03322678842800478
    },
    "genus_tv": 0.38624219107925345,
    "genus_tv_plant_p": 0.1868
   },
   "2-1": {
    "webs": 178,
    "surveys": 23,
    "groups": 14,
    "plants": 118,
    "total": {
     "est": [
      0.3407931930690011,
      0.1585437019143865,
      0.5230426842236157
     ],
     "p": [
      0.0186,
      0.085,
      0.0086,
      0.1528,
      0.004
     ]
    },
    "composition": {
     "est": [
      0.3165905789286584,
      0.19649514521531186,
      0.4366860126420049
     ],
     "p": [
      0.0292,
      0.0698,
      0.012,
      0.1406,
      0.0052
     ]
    },
    "genus_shift": {
     "Andrena": -0.033700989633529306,
     "Panurginus": 0,
     "Panurgus": 0,
     "Anthophora": -0.03234405184266651,
     "Apis": 0.16025410981565744,
     "Ceratina": -0.009365550934178388,
     "Epeoloides": 0,
     "Epeolus": -0.00005751092707614446,
     "Eucera": 0.02710358679899032,
     "Habropoda": -0.0018978605935127675,
     "Melecta": -0.00036231884057971015,
     "Nomada": -0.0010530189238629137,
     "Pasites": 0.000017645398080180633,
     "Tetralonia": 0,
     "Thyreus": 0,
     "Xylocopa": 0.01460489993098689,
     "Colletes": 0.005741420415333459,
     "Hylaeus": -0.011941243807185836,
     "Dufourea": 0,
     "Halictus": -0.00837666585174086,
     "Lasioglossum": -0.22957435890275893,
     "Nomiapis": 0.0010971239615740896,
     "Nomioides": 0,
     "Rophites": -0.0003623188405797102,
     "Sphecodes": -0.011947701486471538,
     "Systropha": 0,
     "Anthidiellum": 0.017927126607666016,
     "Anthidium": 0.02038389528110911,
     "Chelostoma": -0.013680428693216416,
     "Coelioxys": -0.00021940418679549094,
     "Heriades": -0.004728568059770105,
     "Hoplitis": 0.0016285197876688216,
     "Megachile": 0.033000791967731175,
     "Osmia": 0.038469384638088945,
     "Pseudoanthidium": -0.00017514691427734905,
     "Rhodanthidium": -0.00411365785761921,
     "Stelis": -0.0010448843569048172,
     "Trachusa": 0.01371275144293047,
     "Dasypoda": -0.006265554091641047,
     "Macropis": 0,
     "Melitta": 0.037269978698550116
    },
    "genus_tv": 0.371211234744367,
    "genus_tv_plant_p": 0.1283
   },
   "2-1_common": {
    "webs": 172,
    "surveys": 23,
    "groups": 14,
    "plants": 116,
    "total": {
     "est": [
      0.3465292962297513,
      0.1646326961146665,
      0.5284258963448362
     ],
     "p": [
      0.016,
      0.073,
      0.0071,
      0.1553,
      0.0041
     ]
    },
    "composition": {
     "est": [
      0.32177676428514396,
      0.20151125864281588,
      0.44204226992747203
     ],
     "p": [
      0.025,
      0.0599,
      0.0125,
      0.1428,
      0.0067
     ]
    },
    "genus_shift": {
     "Andrena": -0.03649288372977124,
     "Panurginus": 0,
     "Panurgus": 0,
     "Anthophora": -0.030645895636837665,
     "Apis": 0.15592505935489337,
     "Ceratina": -0.010499700246077057,
     "Epeoloides": 0,
     "Epeolus": -0.00005751092707614446,
     "Eucera": 0.027111198539338636,
     "Habropoda": -0.0018115942028985505,
     "Melecta": -0.00036231884057971015,
     "Nomada": -0.001199102829537612,
     "Pasites": 0.000017645398080180633,
     "Tetralonia": 0,
     "Thyreus": 0,
     "Xylocopa": 0.022843340234644585,
     "Colletes": 0.005302246063115629,
     "Hylaeus": -0.013847469626455132,
     "Dufourea": 0,
     "Halictus": -0.010263993026791821,
     "Lasioglossum": -0.2244318825006917,
     "Nomiapis": 0.001142794403663969,
     "Nomioides": 0,
     "Rophites": -0.0003623188405797102,
     "Sphecodes": -0.0122318731261419,
     "Systropha": 0,
     "Anthidiellum": 0.021082692742771796,
     "Anthidium": 0.012483831434753703,
     "Chelostoma": -0.013954451345755695,
     "Coelioxys": -0.000395073927682623,
     "Heriades": -0.004701196549022636,
     "Hoplitis": 0.004803584279868862,
     "Megachile": 0.0334085813461088,
     "Osmia": 0.03741550458804521,
     "Pseudoanthidium": -0.00017514691427734905,
     "Rhodanthidium": -0.0034235267327054767,
     "Stelis": -0.0010129765564548174,
     "Trachusa": 0.013767186919360833,
     "Dasypoda": -0.006924315619967793,
     "Macropis": 0,
     "Melitta": 0.03748956587465904
    },
    "genus_tv": 0.37279323117930463,
    "genus_tv_plant_p": 0.111
   }
  },
  "predict": {
   "webs": 313,
   "surveys": 26,
   "groups": 14,
   "plants": 340,
   "mse": [
    [
     4.092465791040426,
     2.9472247989900886,
     10.90629370999528
    ],
    [
     3.8374479011118923,
     2.7473015409690946,
     10.79081878700204
    ]
   ],
   "coefficients": [
    [
     0.03870020547053508,
     0.06909172447711767
    ],
    [
     0.35299386251367504,
     0.30473267152828043
    ]
   ]
  },
  "tube": {
   "webs": 206,
   "surveys": 21,
   "groups": 12,
   "plants": 102,
   "mse": [
    [
     2.672443532876378,
     2.064067260158139,
     7.907593046764325
    ],
    [
     2.675629420535397,
     2.0521776768258264,
     7.896080354052521
    ],
    [
     2.6627817808956005,
     2.0398012866508375,
     7.894468797475477
    ]
   ],
   "coefficients": [
    [
     0.1216508569644724,
     0.09420842161311385
    ],
    [
     0.10102777161615732,
     0.1131520482625397
    ],
    [
     0.029021801372370204,
     0.02897263793086437
    ]
   ]
  },
  "fusion": {
   "webs": 0,
   "surveys": 0,
   "groups": 0,
   "plants": 0
  },
  "coverage": {
   "plants": 340,
   "bees": 298,
   "category_counts": {
    "0": 207,
    "1": 91,
    "2": 42
   },
   "keel_species": [
    "anthyllis vulneraria",
    "astragalus cicer",
    "coronilla minima",
    "cytisus scoparius",
    "genista tinctoria",
    "hippocrepis comosa",
    "lathyrus latifolius",
    "lathyrus pratensis",
    "lathyrus sylvestris",
    "lotus corniculatus",
    "lotus pedunculatus",
    "lupinus polyphyllus",
    "medicago falcata",
    "medicago lupulina",
    "medicago sativa",
    "melilotus albus",
    "melilotus officinalis",
    "onobrychis montana",
    "onobrychis viciifolia",
    "ononis natrix",
    "ononis pusilla",
    "ononis spinosa",
    "phaseolus vulgaris",
    "robinia pseudoacacia",
    "spartium junceum",
    "trifolium arvense",
    "trifolium badium",
    "trifolium campestre",
    "trifolium fragiferum",
    "trifolium hybridum",
    "trifolium incarnatum",
    "trifolium medium",
    "trifolium montanum",
    "trifolium pratense",
    "trifolium repens",
    "vicia cracca",
    "vicia hirsuta",
    "vicia lutea",
    "vicia sativa",
    "vicia sepium",
    "vicia tetrasperma",
    "vicia villosa"
   ],
   "shape_matches": {
    "asparagus officinalis": "campanulate",
    "buxus sempervirens": "calyciform",
    "campanula rotundifolia": "campanulate",
    "circaea lutetiana": "campanulate",
    "convolvulus arvensis": "campanulate",
    "plantago major": "rotate",
    "ribes uva-crispa": "campanulate",
    "saxifraga granulata": "campanulate"
   },
   "force_mechanism": {
    "spartium junceum": "explosive"
   },
   "tube_species": 108,
   "fusion_species": 3
  }
 },
 "no4": {
  "tube_partial": {
   "plants": 61,
   "webs": 87,
   "groups": 9,
   "surveys": 14,
   "total": {
    "est": [
     0.082814127140803,
     0.04074090770733397,
     0.12488734657427203
    ],
    "p": [
     0.1051,
     0.0514,
     0.122
    ]
   },
   "composition": {
    "est": [
     0.0532898432383961,
     0.001801346393991661,
     0.10477834008280054
    ],
    "p": [
     0.2011,
     0.1154,
     0.1602
    ]
   }
  },
  "contrasts": {
   "1-0": {
    "webs": 91,
    "surveys": 20,
    "groups": 12,
    "plants": 148,
    "total": {
     "est": [
      0.1568324950500165,
      0.04635722557598075,
      0.26730776452405225
     ],
     "p": [
      0.0196,
      0.0166,
      0.0339,
      0.0296,
      0.0323
     ]
    },
    "composition": {
     "est": [
      0.1092452449043316,
      -0.004156164524430447,
      0.22264665433309366
     ],
     "p": [
      0.044,
      0.0809,
      0.0782,
      0.0687,
      0.0682
     ]
    },
    "genus_shift": {
     "Andrena": -0.18184907785715299,
     "Panurginus": -0.0125,
     "Panurgus": -0.0022786458333333335,
     "Anthophora": 0.025844381313131312,
     "Ceratina": -0.012215531835629869,
     "Epeolus": -0.0014362373737373739,
     "Eucera": 0.03761551527176528,
     "Habropoda": 0.003125,
     "Melecta": 0.008333333333333335,
     "Nomada": 0.0024725035216106635,
     "Pasites": 0.0005882352941176471,
     "Thyreus": 0.0010416666666666669,
     "Xylocopa": 0.0023821548821548804,
     "Colletes": -0.003541967291967292,
     "Hylaeus": -0.0008258243322581404,
     "Dufourea": -0.0010416666666666667,
     "Halictus": -0.020225919913419908,
     "Nomiapis": -0.001578548085901027,
     "Nomioides": -0.00021008403361344536,
     "Rophites": 0.0004629629629629628,
     "Sphecodes": -0.008236680088702139,
     "Systropha": -0.0125,
     "Anthidiellum": 0.005697362278244632,
     "Anthidium": 0.014370024946005337,
     "Chelostoma": -0.0170982035490964,
     "Coelioxys": 0.0026656356987239337,
     "Heriades": 0.003569673450188156,
     "Hoplitis": 0.07762864552386613,
     "Osmia": 0.05265739250245554,
     "Pseudoanthidium": 0.0011066547831253713,
     "Rhodanthidium": 0.00880441317941318,
     "Stelis": 0.01781045751633987,
     "Trachusa": 0.007891414141414142,
     "Dasypoda": -0.0011363636363636363,
     "Macropis": -0.000625,
     "Melitta": 0.0032323232323232345
    },
    "genus_tv": 0.2772997504978423,
    "genus_tv_plant_p": 0.1144
   },
   "1-0_common": {
    "webs": 76,
    "surveys": 17,
    "groups": 10,
    "plants": 128,
    "total": {
     "est": [
      0.18770470317416557,
      0.0861484860617069,
      0.28926092028662426
     ],
     "p": [
      0.0102,
      0.0221,
      0.0252,
      0.0194,
      0.0215
     ]
    },
    "composition": {
     "est": [
      0.12341488774879027,
      0.028451117224490702,
      0.21837865827308983
     ],
     "p": [
      0.0477,
      0.104,
      0.0792,
      0.0885,
      0.0728
     ]
    },
    "genus_shift": {
     "Andrena": -0.1820129773165951,
     "Panurginus": 0,
     "Panurgus": -0.00022977941176470588,
     "Anthophora": 0.047092245989304816,
     "Ceratina": -0.018316920994977507,
     "Epeolus": -0.001689691027926322,
     "Eucera": 0.039917911609088086,
     "Habropoda": 0.003676470588235294,
     "Melecta": 0.00980392156862745,
     "Nomada": 0.004245726068205059,
     "Pasites": 0.0006920415224913496,
     "Thyreus": 0,
     "Xylocopa": 0.002691126955832835,
     "Colletes": -0.0063951843363608055,
     "Hylaeus": -0.041536521397031775,
     "Dufourea": -0.0014705882352941176,
     "Halictus": -0.015393164841694243,
     "Nomiapis": -0.0018571153951776789,
     "Nomioides": -0.00024715768660405336,
     "Rophites": 0.0005446623093681917,
     "Sphecodes": 0.003857025207587495,
     "Systropha": 0,
     "Anthidiellum": 0.006702779150876038,
     "Anthidium": 0.017232709086803664,
     "Chelostoma": -0.017132269574496442,
     "Coelioxys": 0.004703184006817225,
     "Heriades": 0.005425106019829203,
     "Hoplitis": 0.07878820645905424,
     "Osmia": 0.06485143819857117,
     "Pseudoanthidium": 0.0013019468036769076,
     "Rhodanthidium": -0.028857553122259006,
     "Stelis": 0.02095347943098808,
     "Trachusa": 0.009284016636957812,
     "Dasypoda": -0.0024509803921568627,
     "Macropis": -0.0007352941176470588,
     "Melitta": -0.003438799762329173
    },
    "genus_tv": 0.3217639976123149,
    "genus_tv_plant_p": 0.1475
   },
   "2-0": {
    "webs": 117,
    "surveys": 18,
    "groups": 11,
    "plants": 133,
    "total": {
     "est": [
      0.31538248137628966,
      0.06910590622503979,
      0.5616590565275396
     ],
     "p": [
      0.0297,
      0.1859,
      0.0174,
      0.4302,
      0.0146
     ]
    },
    "composition": {
     "est": [
      0.324855229130789,
      0.10770118309152676,
      0.5420092751700513
     ],
     "p": [
      0.0209,
      0.1902,
      0.0107,
      0.4302,
      0.0106
     ]
    },
    "genus_shift": {
     "Andrena": -0.09137565545369776,
     "Panurginus": 0,
     "Panurgus": -0.0029513888888888884,
     "Anthophora": -0.0017361111111111127,
     "Ceratina": 0.024437830687830696,
     "Epeolus": -0.001388888888888889,
     "Eucera": 0.06301293356848911,
     "Habropoda": 0,
     "Melecta": 0,
     "Nomada": -0.008412987108423616,
     "Pasites": 0.00023809523809523815,
     "Thyreus": 0,
     "Xylocopa": 0.02788800705467372,
     "Colletes": 0.005403439153439152,
     "Hylaeus": -0.10648769765899395,
     "Dufourea": -0.0010683760683760685,
     "Halictus": -0.06391462554078296,
     "Nomiapis": 0.0008842715069566924,
     "Nomioides": -0.00013227513227513226,
     "Rophites": 0,
     "Sphecodes": -0.0311055935234176,
     "Systropha": 0,
     "Anthidiellum": 0.036830358556053,
     "Anthidium": 0.08086091326369105,
     "Chelostoma": -0.08466312371735653,
     "Coelioxys": 0.001983448650115317,
     "Heriades": -0.0003858024691358025,
     "Hoplitis": 0.010071600981323207,
     "Osmia": 0.05295732814730828,
     "Pseudoanthidium": 0.0004629629629629629,
     "Rhodanthidium": -0.02513227513227513,
     "Stelis": 0.000992063492063492,
     "Trachusa": 0.028484432234432224,
     "Dasypoda": -0.001388888888888889,
     "Macropis": -0.0062224426807760145,
     "Melitta": 0.09185844676585418
    },
    "genus_tv": 0.4263661322632883,
    "genus_tv_plant_p": 0.2986
   },
   "2-0_common": {
    "webs": 76,
    "surveys": 17,
    "groups": 10,
    "plants": 108,
    "total": {
     "est": [
      0.30170466446338495,
      0.03894906547699084,
      0.5644602634497791
     ],
     "p": [
      0.0266,
      0.2076,
      0.0167,
      0.4441,
      0.0138
     ]
    },
    "composition": {
     "est": [
      0.2934674037244541,
      0.06561290578534074,
      0.5213219016635675
     ],
     "p": [
      0.0202,
      0.1466,
      0.0119,
      0.4441,
      0.0111
     ]
    },
    "genus_shift": {
     "Andrena": -0.0939529508698904,
     "Panurginus": 0,
     "Panurgus": -0.00022977941176470588,
     "Anthophora": -0.006845238095238095,
     "Ceratina": 0.015452618956079162,
     "Epeolus": -0.001838235294117647,
     "Eucera": 0.060648148148148145,
     "Habropoda": 0,
     "Melecta": 0,
     "Nomada": -0.00958869658974701,
     "Pasites": 0.0003460207612456749,
     "Thyreus": 0,
     "Xylocopa": 0.02941176470588236,
     "Colletes": 0.0027310924369747906,
     "Hylaeus": -0.1086699540927482,
     "Dufourea": -0.0014705882352941176,
     "Halictus": -0.06201725870086595,
     "Nomiapis": 0.001861166035041468,
     "Nomioides": -0.00024715768660405336,
     "Rophites": 0,
     "Sphecodes": -0.032974485545852326,
     "Systropha": 0,
     "Anthidiellum": 0.029320505162849453,
     "Anthidium": 0.024326060489555296,
     "Chelostoma": -0.07358651794050952,
     "Coelioxys": 0.0034173669467787117,
     "Heriades": 0.0002703287197231834,
     "Hoplitis": 0.017203799820581827,
     "Osmia": 0.07761350700410881,
     "Pseudoanthidium": 0.0008650519031141869,
     "Rhodanthidium": -0.029411764705882353,
     "Stelis": 0.0024509803921568627,
     "Trachusa": 0.02403186274509803,
     "Dasypoda": -0.0024509803921568627,
     "Macropis": -0.0007352941176470588,
     "Melitta": 0.1340686274509804
    },
    "genus_tv": 0.4240189016783183,
    "genus_tv_plant_p": 0.2099
   },
   "2-1": {
    "webs": 80,
    "surveys": 17,
    "groups": 10,
    "plants": 75,
    "total": {
     "est": [
      0.13126491326584114,
      -0.1116406920620159,
      0.3741705185936982
     ],
     "p": [
      0.1437,
      0.0118,
      0.0826,
      0.1475,
      0.068
     ]
    },
    "composition": {
     "est": [
      0.17598981723375207,
      -0.01264715168931485,
      0.364626786156819
     ],
     "p": [
      0.0573,
      0.008,
      0.0209,
      0.1412,
      0.0181
     ]
    },
    "genus_shift": {
     "Andrena": 0.08282737783170309,
     "Panurginus": 0,
     "Panurgus": 0,
     "Anthophora": -0.05505793226381461,
     "Ceratina": 0.029567859278787773,
     "Epeolus": -0.00014854426619132502,
     "Eucera": 0.02238367569249923,
     "Habropoda": -0.003676470588235294,
     "Melecta": -0.00980392156862745,
     "Nomada": -0.013741051976346091,
     "Pasites": -0.0003460207612456747,
     "Thyreus": 0,
     "Xylocopa": 0.026253784342019634,
     "Colletes": 0.00961647285176697,
     "Hylaeus": -0.05952372214482941,
     "Dufourea": 0,
     "Halictus": -0.06851173780563918,
     "Nomiapis": 0.0037182814302191476,
     "Nomioides": 0,
     "Rophites": -0.0005446623093681917,
     "Sphecodes": -0.03683151075343981,
     "Systropha": 0,
     "Anthidiellum": 0.02177738987751964,
     "Anthidium": 0.004175517602564887,
     "Chelostoma": -0.056220821661998134,
     "Coelioxys": -0.0015192437640534542,
     "Heriades": -0.005061406618500045,
     "Hoplitis": -0.06053398647040515,
     "Osmia": 0.01740726021543496,
     "Pseudoanthidium": -0.0004368949005627207,
     "Rhodanthidium": -0.0005542115836233484,
     "Stelis": -0.018315757675619267,
     "Trachusa": 0.029500413801884385,
     "Dasypoda": 0.0014005602240896354,
     "Macropis": 0,
     "Melitta": 0.14219930396400984
    },
    "genus_tv": 0.39082789711249916,
    "genus_tv_plant_p": 0.0364
   },
   "2-1_common": {
    "webs": 76,
    "surveys": 17,
    "groups": 10,
    "plants": 74,
    "total": {
     "est": [
      0.1139999612892194,
      -0.12904298801266806,
      0.3570429105911069
     ],
     "p": [
      0.1688,
      0.0113,
      0.1037,
      0.1467,
      0.0944
     ]
    },
    "composition": {
     "est": [
      0.17005251597566384,
      -0.01597564117219244,
      0.3560806731235201
     ],
     "p": [
      0.0572,
      0.0086,
      0.021,
      0.14,
      0.0223
     ]
    },
    "genus_shift": {
     "Andrena": 0.08806002644670465,
     "Panurginus": 0,
     "Panurgus": 0,
     "Anthophora": -0.05393748408454291,
     "Ceratina": 0.033769539951056665,
     "Epeolus": -0.00014854426619132502,
     "Eucera": 0.02073023653906006,
     "Habropoda": -0.003676470588235294,
     "Melecta": -0.00980392156862745,
     "Nomada": -0.013834422657952069,
     "Pasites": -0.0003460207612456747,
     "Thyreus": 0,
     "Xylocopa": 0.026720637750049514,
     "Colletes": 0.009126276773335596,
     "Hylaeus": -0.06713343269571644,
     "Dufourea": 0,
     "Halictus": -0.04662409385917171,
     "Nomiapis": 0.0037182814302191476,
     "Nomioides": 0,
     "Rophites": -0.0005446623093681918,
     "Sphecodes": -0.03683151075343981,
     "Systropha": 0,
     "Anthidiellum": 0.02261772601197342,
     "Anthidium": 0.007093351402751628,
     "Chelostoma": -0.056454248366013066,
     "Coelioxys": -0.001285817060038514,
     "Heriades": -0.00515477730010602,
     "Hoplitis": -0.06158440663847237,
     "Osmia": 0.01276206880553767,
     "Pseudoanthidium": -0.0004368949005627207,
     "Rhodanthidium": -0.0005542115836233484,
     "Stelis": -0.018502499038831218,
     "Trachusa": 0.014747846108140221,
     "Dasypoda": 0,
     "Macropis": 0,
     "Melitta": 0.13750742721330955
    },
    "genus_tv": 0.37685341843213804,
    "genus_tv_plant_p": 0.0438
   }
  },
  "predict": {
   "webs": 136,
   "surveys": 20,
   "groups": 12,
   "plants": 197,
   "mse": [
    [
     2.6355413858343093,
     1.8944739853248427,
     8.618648481842673
    ],
    [
     2.4712279946204094,
     1.734846211790419,
     8.578479180639151
    ]
   ],
   "coefficients": [
    [
     0.09773855051450213,
     0.07939250744862206
    ],
    [
     0.29420998272346344,
     0.2857124638626575
    ]
   ]
  },
  "tube": {
   "webs": 79,
   "surveys": 14,
   "groups": 9,
   "plants": 61,
   "mse": [
    [
     1.4128045400867046,
     0.8917818938920204,
     6.119011549313014
    ],
    [
     1.4287644663126509,
     0.885026489399746,
     6.0786173000379655
    ],
    [
     1.414505544291666,
     0.8831129061072017,
     5.986401317947423
    ]
   ],
   "coefficients": [
    [
     0.39050720251705234,
     0.21138470147439523
    ],
    [
     0.005650456865382895,
     0.08505200656100438
    ],
    [
     0.0489462157241304,
     0.028089298844231985
    ]
   ]
  },
  "fusion": {
   "webs": 0,
   "surveys": 0,
   "groups": 0,
   "plants": 0
  },
  "coverage": {
   "plants": 197,
   "bees": 204,
   "category_counts": {
    "0": 111,
    "1": 55,
    "2": 31
   },
   "keel_species": [
    "anthyllis vulneraria",
    "coronilla minima",
    "genista tinctoria",
    "hippocrepis comosa",
    "lathyrus latifolius",
    "lathyrus pratensis",
    "lathyrus sylvestris",
    "lotus corniculatus",
    "lotus pedunculatus",
    "lupinus polyphyllus",
    "medicago falcata",
    "medicago lupulina",
    "medicago sativa",
    "melilotus albus",
    "melilotus officinalis",
    "onobrychis viciifolia",
    "ononis natrix",
    "ononis pusilla",
    "ononis spinosa",
    "spartium junceum",
    "trifolium campestre",
    "trifolium fragiferum",
    "trifolium incarnatum",
    "trifolium montanum",
    "trifolium pratense",
    "trifolium repens",
    "vicia cracca",
    "vicia lutea",
    "vicia sativa",
    "vicia sepium",
    "vicia tetrasperma"
   ],
   "shape_matches": {
    "buxus sempervirens": "calyciform",
    "campanula rotundifolia": "campanulate",
    "convolvulus arvensis": "campanulate",
    "plantago major": "rotate",
    "ribes uva-crispa": "campanulate",
    "saxifraga granulata": "campanulate"
   },
   "force_mechanism": {
    "spartium junceum": "explosive"
   },
   "tube_species": 68,
   "fusion_species": 2
  }
 },
 "source_info": {
  "swiss_members": [
   "word/media/image1.emf",
   "word/media/image2.emf"
  ],
  "swiss_sha": "1fc497f6785ae13b9ec9bed17c64c2129f3ad043fb5c8c60c94bd57d9cb63494"
 }
}
```
