# Supporting Information

## Morphological continuity and constraints in the spatial reassembly of plant–visitor interactions

This supplement accompanies the article of the same title. All analyses re-use externally published observations. The original discovery, protocol-defined validation and subsequent diagnostics are distinguished throughout. The units are repeated combinations of plants, visitors and networks, not independently sampled individuals or islands. Intervals are conditional on the source and analysis design. Analyses that failed support or an inferential criterion are retained. No ecological model is newly fitted for this supplement. The main article states the substantive supported and conditional findings; the appendices expand their definitions, numeric details, supporting comparisons, robustness and inference boundaries rather than serving as a separate discovery paper.

## Appendix S1. European network sources, trait selection and provenance

The corrected EuPPollNet version 1.3.0 (Lanuza et al., 2025; DOI 10.5281/zenodo.15183272; correction 10.1111/geb.70054) contains 623,476 interaction rows. EuPollTrait (Miličić et al., 2026; data DOI 10.5281/zenodo.18032357) supplies positive, unambiguous published female/worker intertegular distance (ITD) values in millimetres; 1,754 bee species have eligible measurements. A measurement-definition correction restored 86 species relative to an earlier parse. Species-mean traits are not the measured size or sex of each recorded visitor. Exact binomials, family agreement and exclusion of conflicting name keys were applied before network construction.

The broad discovery protocol selects surveys covering four insect orders. The validation cohort uses other documented bee-inclusive survey protocols, excluding original discovery study IDs, exact discovery-publication DOI overlaps and Bombus-only protocols. These are protocol-defined disjoint study IDs within the same database, not an independently acquired blind holdout. Discovery: 45,164 linked records, 484 bee species, 126 networks. Validation: 438,950 linked records, 501 bee species, 633 networks. Each network is a study–year–coordinate unit with positive binary links, at least five plant species and five trait-linked bees. Sampling protocols and effort differ across surveys.

To account for source dependence, connect all 54 metadata study IDs (including otherwise excluded IDs) sharing exact publication DOIs or checksum-valid contributor ORCIDs. Transitive connected components define 26 source groups; the largest contains nine study IDs. Two studies lack a valid ORCID, 16 lack a DOI and one lacks both. These are conservative provenance components, not certified independent field projects. No contributor identifiers or raw observations are exported. Discovery has 14 contributing study IDs. Validation has 29 contributing study IDs in 14 components for the cross-site endpoint; local and reciprocal analyses have their own support.

## Appendix S2. Conditional network references, local dispersion and recurrence

The local endpoint is the average absolute log2 ITD distance among distinct visitor species recorded on a plant. For a plant at two distinct coordinates in the same study-year, the cross-site endpoint averages absolute trait distance over all ordered pairs with one visitor exclusive to either site. Both exclusive rosters must be nonempty. Within each carrier web, 399 Curveball samples retain both binary degree sequences (Strona et al., 2014). The algorithm attempts ten times the number of plants in trades during burn-in and twice that number between samples. Cross-site comparisons retain simulated pairs only when the shared visitor count equals the observed count, with at least 30 accepted draws and at least ten in each half of the chain. Finite-chain mixing is not certified. The local endpoint requires at least two visitors, including plants observed at only one site.

Gains are null minus observed distance. Site records or pairs are averaged within plant/year/study, then plants within year, years within study and studies equally. Crossed product-weight bootstrap resamples source groups and plant genera independently (9,999 draws, fixed original cell weights). Positive crossed interval and positive leave-group/genus minima are required, with at least ten groups, 50 plants, 20 genera and 30 site pairs for the cross-site comparison; the local gate requires 30 contributing networks. Exact eligibility differs by endpoint.

| Comparison | Records | Gain (95% interval) |
|---|---:|---:|
| Discovery cross-site | 1,261 | 0.110649 [0.024189, 0.191188], study × genus |
| Validation cross-site | 19,618 | 0.109531 [0.041240, 0.174949] |
| Exclude discovery-linked components | 15,329 | 0.094601 [0.026666, 0.165620] |
| Validation, both exclusive sets ≥2 | 6,220 | 0.096933 [0.024309, 0.160632] |
| Validation, novel focal genera only | 4,936 | 0.092491 [−0.058961, 0.251585] |
| Validation local | 4,390 | 0.132339 [0.061921, 0.203740] |
| Local, exclude discovery-linked groups | 3,405 | 0.111533 [0.043915, 0.193118] |

Validation cross-site: 20,593 candidates, 19,621 conditional-supported pairs and 19,618 exact-name comparisons, 405 plants, 212 genera, 8,073 study-year site pairs. The local sample includes 571 plants, 285 genera, 630 sites and 33 study IDs in 15 groups. Cross-site and local gains are positive in 24/29 and 29/33 surveys respectively. Among 29 surveys contributing both, 21 have two positive gains; random pairing of signs with the marginal totals fixed would give 20.7, so recurrence counts alone do not establish coupling. The absolute Spearman association is 0.703 [0.458, 0.864], and separate complementary coordinate partitions (200 orientations) give 0.516 [0.325, 0.634]. Proportional gains yield 0.500 [0.149, 0.804] and 0.302 [0.018, 0.533] respectively. These descriptive correlations condition on source groups and do not imply that local clustering causes geographical continuity.

### Hypothetical species-loss morphology stress test

Replay all original local fixed-margin banks and pair distances. For k recorded partners, condition on losing one uniform focal species and independently deleting each other species with probability p. Probability of no remaining recorded partner is p^(k−1). Conditional on at least one other survivor, the j-th ordered distance (j=0,...,k−2, excluding self but retaining equal trait values) has weight (1−p)p^j/(1−p^(k−1)). Average the exact expected nearest gap across focal species. Compute observed and null distances with identical degrees and 399 original Curveball draws. Primary is 50% hypothetical loss and k>=3, original plant/year/study hierarchy, 9,999 component × genus resamples and original support/deletion gates. Other p and degree subsets descriptive.

| Loss probability | Observed | Null | Gain |
|---|---:|---:|---:|
| 25% | 0.298771 | 0.381835 | 0.083064 |
| 50% | 0.363891 | 0.466249 | 0.102358 |
| 75% | 0.431016 | 0.550928 | 0.119912 |

Primary 2,724 records/602 site-years/436 plants/235 genera/33 studies/15 components; crossed interval [0.054218,0.153359], leave-component [0.081932,0.115182], leave-genus [0.097980,0.105641]. All draws valid. At 50%, discovery 604 records +0.080498 [0.033115,0.122821]; exclusion of discovery-linked groups 2,163 +0.082589 [0.042909,0.130211]; degree>=4 1,772 +0.084269 [0.036959,0.135115]. Structural loss, including singletons: 7,856 exact-name records; hierarchical singleton fraction .534812; conditional no partner .593876/.674344/.794313 at p=.25/.50/.75, unconditional complete loss .148469/.337172/.595735. These probabilities are identical in observed and fixed-margin webs and are hypothetical expectations, not ecological extinction forecasts. Conditional gaps ignore no-survivor events, which are explicitly reported separately. No substitution/rewiring inferred. Original 21.4% local pair-distance reduction replayed. The registered scale-normalized spacing diagnostic divides each roster's own p=.50 nearest gap by its own distinct-pair distance before averaging null ratios. Require observed distance >10⁻¹² and at least 95% nonzero null distances. All original degree>=3 records retained, 2,724 validation and 604 discovery. Validation observed/reference 0.753186/0.749943, gain −0.003243 [−0.008365,0.002541]; leave-component and genus ranges negative. Degree>=4 −0.002920 [−0.011289,0.007089]; exclude linked discovery −0.001842 [−0.008050,0.004014]; discovery −0.003355 [−0.009096,0.002026]. No supported additional scale-free spacing advantage, no equivalence or causal decomposition. Absolute nearest-distance gain unchanged.

### Equal-marginal genus-synchronous loss

For each roster of k original species in g genera, independent Bernoulli species loss gives complete recorded-partner loss p^k. Synchronous genus shocks give p^g at the same marginal p for each species. With independently chosen within-genus common shock probability rho=.5, mixed risk is the product of [rho p+(1−rho)p^(k_g)] across genera, where k_g is the genus count of species. The original 399 fixed-margin draws and hierarchical weights are retained. The primary on degree>=2 at p=.50 is excess observed minus reference synchronous risk; independent risk is equal by fixed degree. Positive crossed component × focal genus interval and leave-group/genus minima, with original >=10 groups/50 plants/20 genera/30 sites. No estimated biological loss rates or synchrony.

| Panel | Records | Independent risk | Synchronous observed | Synchronous reference | Excess (percentage points; crossed range) |
|---|---:|---:|---:|---:|---:|
| Validation degree>=2 | 4,390 | .157565 | .292534 | .263949 | 2.8585 [1.3466,4.2811] |
| Matched degree>=3 | 2,724 | .075891 | .237121 | .204303 | 3.2818 [1.4282,5.0213] |
| Degree>=4 | 1,772 | .038154 | .198377 | .163287 | 3.5090 [1.4637,5.4411] |
| Exclude discovery-linked groups | 3,405 | .155660 | .292822 | .266940 | 2.5882 [1.0355,4.1860] |
| Discovery | 885 | .140539 | .218198 | .198500 | 1.9698 [.8884,3.3221] |

Primary 630 site-years, 571 plants, 285 genera, 33 studies, 15 components; all 9,999 crossed draws valid, leave-component [.025360,.030983], leave-genus [.026273,.029825] in probability units. Partial sync .224361/.210239 observed/reference; p=.25 synchronous .110746/.092283, p=.75 .573029/.547289. On all exact-name records (7,856), p=.50 independent .337172, partial .367702/.360996, synchronous .399006/.385408. All non-primary panels are descriptive.

Conditional on losing one uniform original visitor, let m be the number of other original visitor species within a 1.20-fold ITD window and g_close be their number of distinct genera excluding the focal genus. At p=.50 close-survivor probability is 1−p^m or 1−p^g_close under the respective loss models. No-candidate cases contribute zero. Degree>=2 independent .366393/.312192 observed/reference and synchronous .102028/.087713; degree>=3 .483366/.423518 and .135595/.118873. These are descriptive probabilities, not validated functional tolerance. No tested reversal, association of gains within plants, observed extinction or pollination response. All source pins and parent pair/nearest-gap and independent loss means replayed.

### Nested genus-count-conditioned reference

Use identical original full-margin draw banks and separately seed independent within-genus Curveball banks, restricting each genus block to nonempty plant rows. Combine samples by draw index. Preserve every plant's genus-specific species counts and all species degrees, assert margins at every draw, and retain fixed blocks. The exact risk p^g is invariant under the nested reference. The registered primary at degree>=3 is F−Q, the original full reference minus the nested nearest-gap expectation, with original crossed and deletion gates. Residual Q−O and arithmetic ratio F−Q/(F−O) descriptive; neither mediation nor variance explained.

| Panel | Records | O | F | Q | F−Q [crossed range] | Q−O [crossed range] |
|---|---:|---:|---:|---:|---:|---:|
| Validation | 2,724 | .363891 | .466249 | .367673 | .098576 [.052109,.146480] | .003782 [−.005588,.013372] |
| Degree>=4 | 1,772 | .325548 | .409817 | .328899 | .080919 [.038870,.126287] | .003350 [−.006059,.012324] |
| Exclude discovery-linked | 2,163 | .362235 | .444823 | .363388 | .081436 [.040983,.127699] | .001153 [−.008106,.011837] |
| Discovery | 604 | .431387 | .511885 | .440567 | .071317 [.027653,.111000] | .009181 [−.006329,.025421] |

Primary 602 site-years, 436 plants, 235 genera, 33 studies, 15 components; all 9,999 crossed draws valid, leave-component [.080192,.111642], leave-genus [.093113,.102424]. Validation 1,541 movable and 2,923 fixed genus blocks, 12 frozen sites among 603 with core rosters before exact focal-name screen. 2,559,075 changes, median nested split-half gap .003496, weighted changing-roster fraction .917588. Primary arithmetic allocation fraction .963051; Q−O uncertain, not equivalence. Risk O=Q=.237121, F=.204303. Both original positive gains occur together in 1,244/2,724 records, weighted .449440; no covariance inference. Source and parent replay exact. The loss scenario remains hypothetical and no observed function or response diversity is estimated.

### Direct site- and degree-matched loss coupling

Within each study/year/site/exact-degree stratum with at least two eligible plants (degree>=3), define the unordered pair score as sign(B_j−B_i) sign(R_i−R_j), where B is the independent-loss conditional nearest gap and R the genus-synchronous complete loss probability at p=.50. Ties within 10⁻¹² contribute zero, not excluded. The focal plant score averages all other plants of the stratum; compare observed score to mean scores of the same matched plants computed jointly within each of the original 399 full-margin draws. Hierarchical weights and original 9,999 crossed component × focal genus sensitivity; shared counterpart genera may remain a dependence limitation. The score is not a tau-b or an unweighted pair count. Primary positive observed-minus-reference with original support/deletion gates.

| Panel | Records | Observed | Reference | Difference [crossed range] |
|---|---:|---:|---:|---:|
| Validation | 1,597 | .254473 | .259078 | −.004605 [−.163346,.154012] |
| Degree>=4 | 858 | .315317 | .192267 | .123051 [−.023482,.289398] |
| Exclude discovery-linked groups | 1,301 | .229782 | .273985 | −.044203 [−.203515,.159884] |
| Discovery | 357 | .170921 | .116892 | .054029 [−.108353,.268629] |

Validation 599 strata, 1,710 unordered pairs, 157 all-risk-tied strata; 1,127 unmatched parent records; 366 site-years, 372 plants, 204 genera, 30 studies/15 linked groups. All crossed draws valid; leave-group [−.034289,.046765], leave-genus [−.012255,.015535], median split-half gap .040892. All source and parent replay checks passed. Matched absolute gap gain .112226 and synchronous risk excess .033129 are descriptive means. No stronger-than-reference coupling supported, no inference of equivalence. The positive observed score is descriptive, not a test versus zero.

### Observed temporal support boundary

A separate observed adjacent-month co-nonrecording diagnostic required the original annual carrier web, at least five recorded plants and bees in each of two consecutive months, at least two recorded days per month and a maximum twofold day-count ratio, plus multi-site study-year-month strata. Its baseline-masked reference would preserve each species' nonrecord count and each site's total nonrecord count. The primary validation cohort had 823 candidate adjacent-month pairs, 59 passing monthly carrier/day criteria, 50 contributing transitions, 159 baseline taxa, 13 focal visitor genera and three linked groups (one with movable strata). The registered minimum ten linked and movable groups and twenty focal genera failed. Discovery and common-recorded-plant sensitivities also failed. No score or reference draws were computed. Therefore the virtual genus-shock scenario is not validated by observed seasonal co-nonrecording in these data.

### Climate affinity of morphology-selected candidate partners

Use the pinned EuPollTrait STI and SCI occurrence-derived summaries, not fitted climatic response or niche overlap. Each exact documented index provides 2,080 unique bee species values; unit NA in the source, STI interpreted as annual mean temperature in Celsius according to the published definition, SCI retained in native index units. Retain original degree>=3 rosters with all species STI-complete and site species/link coverage >=80% (and >=5 plants/visitors). Of 2,724 validation records, 1,492 meet both gates (499/501 linked species with index values; 524/633 sites pass). For each uniformly selected original target conditional on loss and at least one other survivor at p=.50, compare absolute STI gap to the size-nearest surviving partner with that to a uniformly selected surviving partner. Rank probabilities (1−p)p^j/(1−p^(k−1)); tie groups share rank probability equally. Uniform survivor is marginally uniform across original candidates. These are within-roster comparisons, not the original fixed-margin reference. Use original study/year/plant/site weights and crossed component × focal genus gate.

| Panel | Records | Nearest-size STI gap | Uniform-survivor STI gap | Difference (uniform minus nearest) [crossed range] |
|---|---:|---:|---:|---:|
| Validation | 1,492 | 1.591549 | 1.605297 | .013748 [−.020373,.060621] |
| Exclude discovery-linked groups | 1,145 | 1.576075 | 1.587822 | .011747 [−.028046,.060076] |
| Discovery | 207 | 2.237011 | 2.230178 | −.006833 [−.112818,.107625] |

Primary 467 site-years, 320 plants, 195 genera, 30 studies, 14 groups; 9,999 valid crossed draws, sample gate passed but positive interval criterion failed. Nearest-size vs uniform ITD gaps .345937/.458005, same-genus probabilities .599383/.556019; descriptive. Other-genus-only candidate set with >=2 alternatives for every target: 782 records, STI difference −.012553 (descriptive). SCI joint-complete 1,492 records, native index difference .006989 (descriptive). Missingness concentrated in common rosters and coverage selection limits generalization. No supported extra STI affinity, no equivalence or actual environmental-response inference.

### Distribution-level climate affinity of morphology-selected candidates

Leclercq et al. (2023), Dryad v4 ID 229629, CC0, original published 25-km European grid. All fourteen selected archive members match publisher digests; combined matrix 8,809 unique layer IDs × 1,515 exact species columns, 2,974,081 counts, 363,054 positive species-cell pairs. All row sums agree with source abundance and all layers join uniquely to the climate table. Source Bio1_ME and Bi12_ME are grid-mean annual temperature (°C) and annual precipitation (mm). Species-by-year rows absent; use all-period matrix rather than manufacture a temporal filter. The source excludes island-endemic species from its mainland analysis; its Apis mellifera column is retained under original carrier definitions. No claim of geographic or observation independence from earlier data. Equal occupied-cell weights, not counts, minimum 30 valid cells, at least 90% of occupied cells with both credible climate variables; 803 species meet support. Median cell count 166, median central 90% temperature width 8.588 °C. Sampling is spatially heterogeneous; no background correction or fitted occurrence probability.

The primary exact empirical annual-temperature Wasserstein-1 (W1) distance replaces scalar STI distance in the original p=.50 independent deletion, uniform focal target, conditional size-nearest versus uniform surviving candidate contrast. Use complete original degree>=3 rosters and >=80% site species/link coverage with original minimum five plants/five visitors, exact names and original crossed support/deletion gates. The two inherited coverage helper fields labelled STI/SCI in the output are membership counts for the new joint distribution support, not the original published indices. W1 includes location and spread; it is not a measure of actual physiological similarity. Mean temperature, absolute 5–95% width difference, interval intersection/union and precipitation W1 are descriptive only.

| Panel | Records | Nearest thermal W1 | Uniform thermal W1 | Difference [crossed range] |
|---|---:|---:|---:|---:|
| Validation | 2,430 | 1.359452 | 1.388014 | .028562 [.002328,.070344] |
| Exclude discovery-linked groups | 1,986 | 1.348197 | 1.385493 | .037296 [.008005,.082237] |
| Discovery | 326 | 1.878302 | 1.855061 | −.023241 [−.081502,.041297] |

Validation 583 site-years, 416 plants, 228 genera, 33 studies, 15 groups; all 9,999 crossed draws valid, leave-component [.017583,.036671], leave-genus [.020200,.029835]. Original 2,724-record counts replayed; 444/501 linked species eligible, 615/633 sites pass coverage, 2,430 complete and covered records (89.2%). Primary passes with small relative effect 2.06%. Descriptive mean-temperature gap 1.273037/1.301709, width difference 1.792546/1.792817, central interval overlap .691870/.685525, precipitation W1 59.115383/59.743109 mm; nearest/uniform ITD .366052/.496414. Other-genus restriction 1,426 records, thermal W1 gain −.013202, descriptive only. The discovery estimate is uncertain and opposite. No evidence of added width/spread advantage, no statistical source-by-metric contrast, no climate-response, extinction or function claim. Previous scalar STI non-support remains unchanged.

### Whole-roster morphology and thermal concentration

Same 2,430 complete validation and 326 discovery rosters as the distribution-level backup analysis, replay source pins, distribution census and all five prior nearest/uniform means. Preserve every original plant's number of climate-supported and unsupported visitor species, and every visitor's original link degree, in two disjoint Curveball column blocks (399 draws, fixed seed 20261202). Retain singletons and incomplete rosters in randomization, use complete degree>=3 rosters for the endpoint. Normalize mean distinct-pair absolute log2 ITD distance M and empirical thermal W1 C by their separate equal-species mean distances in the site's original covered visitor pool. Positive scales required. Gain for each axis is reference minus observed; direct primary D=G_M−G_C, original hierarchy and crossed component × focal genus gates. This is a matched differential contrast rather than two significance decisions. Report marginal descriptive intervals, raw means, centered thermal W1 and precipitation distances. Discrete joint coverage is union of fixed origin-zero 1 °C × 100 mm bins of actual paired occupied-cell values divided by union for the original covered site pool. Scalar ITD range scaled by site pool range is descriptive; neither coverage is a continuous hypervolume.

| Panel | Records | ITD gain | Thermal gain | Difference [crossed range] |
|---|---:|---:|---:|---:|
| Validation | 2,430 | .175211 | .018387 | .156824 [.071515,.241842] |
| Degree>=4 | 1,522 | .167642 | .001281 | .166360 [.083408,.250467] |
| Exclude discovery-linked | 1,986 | .142260 | .018109 | .124151 [.050615,.207833] |
| Discovery | 326 | .123087 | .024592 | .098495 [−.009670,.216405] |

Primary 583 site-years, 416 plants, 228 genera, 33 surveys, 15 groups; all 9,999 crossed draws valid; leave-component [.125777,.183236], leave-genus [.149942,.162436]. No degenerate sites, 626 movable/64 fixed coverage blocks, 3,481,125 sampled changes, no frozen sites, weighted changed-roster share .994242; median split-half differential gap .034921. All previous source and outcome replays passed. Marginal normalized observed/reference ITD .771516/.946727, thermal .953359/.971746; descriptive gain intervals [.089901,.260412] and [−.022594,.063736]. Raw ITD .496414/.631674, thermal W1 1.388014/1.420425 °C, centered thermal .631677/.638816, mean-temperature distance 1.301709/1.331756, precipitation 59.743109/60.347173 mm. Climate bin union 353 source bins; local pool-relative coverage .884390/.897738, deficit .013348 [.000431,.031476] descriptive (degree>=4 and linked-discovery exclusion uncertain); size range .515901/.628393. Positive D does not imply no climatic concentration or equivalence. Coverage axes not commensurate and no response, actual loss, causal or physiology inference.

### Nested genus-by-coverage allocation of the whole-roster differential

Same two-axis pool scales and original coverage-fixed reference F; independent nested Curveball bank Q (399 draws, seed 20261202+2701) within blocks defined jointly by visitor genus and climate-support status. Preserve all original plant-by-block and species margins, keep frozen rosters, replay all parent means and support. For each axis F−O=(F−Q)+(Q−O); primary A=(F_M−Q_M)−(F_C−Q_C), residual R=(Q_M−O_M)−(Q_C−O_C), D=A+R. Same crossed 9,999 weights and original gates. A/D descriptive arithmetic ratio.

| Panel | Records | D | A [crossed range] | R [crossed range] |
|---|---:|---:|---:|---:|
| Validation | 2,430 | .156824 | .154217 [.075558,.230864] | .002608 [−.034790,.039232] |
| Degree>=4 | 1,522 | .166360 | .150064 [.072790,.220317] | .016296 [−.017370,.047687] |
| Exclude discovery-linked | 1,986 | .124151 | .123740 [.048904,.202181] | .000411 [−.037828,.045691] |
| Discovery | 326 | .098495 | .083558 [−.000736,.173212] | .014937 [−.053859,.090028] |

Primary A supported, 15 linked groups, all crossed draws valid, leave-component [.127662,.173495], leave-genus [.149267,.159845]. Nested blocks 1,483 movable/2,873 fixed, 2,450,321 sample changes, 12 frozen sites, weighted changed fraction .914336, split-half gap .013922. ITD O/F/Q .771516/.946727/.776486, thermal .953359/.971746/.955722. A/D=.983371, not causal mediation or explained variance; residual uncertainty not equivalence. Synchronous risk p^g invariant O=Q=.237970, F=.205314; descriptive. Climate-bin coverage .884390/.897738/.887491 and scalar range coverage .515901/.628393/.517901. All prior results retained, no actual response, climate resilience or physiological claim.

### Species-pool relative genus coherence

Use the exact intersection of the 803 grid-supported climatic distributions and the 1,754 corrected ITD species, with published family and exact binomial. No selection by network membership. Quarantine whole conflicting genus-family names (none found). Each contributing family requires at least two genera with at least two matched species; primary gate four families, twenty multi-species genera and 100 species in scored genera. All family species, including singleton genera, enter the equal-species distinct-pair ITD and thermal W1 normalization. Compute exact empirical thermal W1 by step-CDF integration on union of observed temperatures, verified against direct Wasserstein calculations. Average distinct pairs within genus, genera equally within family, families equally. D=normalized within-genus thermal mean minus normalized within-genus ITD mean. Joint species-bundle permutation within each family across fixed genus slots preserves all sizes, family composition and trait covariance; expected normalized means each 1 and D=0. Conditional one-sided P with 9,999 permutations, seed 20261202+3811; require D>0, P<=.05 and positive leave-family/genus minima (fixed original scales).

| Family | Matched species | Scored genera | Within-genus normalized ITD | Thermal W1 | D |
|---|---:|---:|---:|---:|---:|
| Andrenidae | 261 | 4 | .689016 | 1.329829 | .640813 |
| Apidae | 168 | 12 | .309665 | .632536 | .322870 |
| Colletidae | 71 | 2 | .394363 | .969894 | .575531 |
| Halictidae | 139 | 9 | .577635 | .723637 | .146002 |
| Megachilidae | 116 | 11 | .500752 | .864717 | .363965 |
| Melittidae | 15 | 3 | .575071 | .460989 | −.114081 |
| Equal-family mean | 770 | 41 | .507750 | .830267 | .322517 |

758 species in scored genera, 12 singleton-genus species retained in pool/slots. All support gates pass, null mean .000304, central null reference range [−.161802,.161965], P=.0001 (zero exceedances). Leave-family [.258857,.409836], leave-scored-genus [.289841,.358449]. This is a conditional permutation test, not a sampling confidence interval, independent field replication, phylogenetic signal or rate estimate. Equal genus weighting differs from pair weighting, particularly in Andrenidae (largest genus 247/261 species) and small Melittidae. Leave-family and genus checks retain positive aggregate D; individual family estimates and central-climate/width distances descriptive. The exact covered species pool and all-period occurrence distributions have sampling and taxonomic limitations. No measured environmental response, physiology, actual extinction, causal sorting or pollination equivalence.

### Geographic moderation support boundary

Exact original grid polygon containment using the published ETRS89 LAEA projection mapped all 2,430 validation records (531 distinct coordinates) to 126 grid cells and 326 discovery records to 35 cells. All original coverage-block reference means and simulation counts replayed. Require within-plant/study/year >=2 matched grid cells spanning >=2 °C or >=1.25-fold precipitation. Validation temperature support 207 records/74 site-years/39 plants/52 plant-year-study cells/2 linked groups/27 grids; precipitation 384/165/63/79/8/60. Both discovery panels have one linked group. All registered slope gates fail before effect estimation. No inference of absence or presence of moderation. Descriptive validation D by temperature band below 8, 8–<12, >=12 °C: .147668/.178408/.209387; discovery .107890/.201671/.032086. Validation precipitation bands below 600, 600–<1000, >=1000 mm: .139243/.194122/.112227; discovery .083650/.121490/.131715. These separately weighted strata differ in survey and plant composition and cannot establish a gradient. Exact source and support receipt preserved. No cutoff or gate relaxation, actual response, or climate causal effect.

### Spatially held-out regional species-pool geometry

Use the exact 770-species intersection and original 25-km grid. Fixed 500-km ETRS89 LAEA blocks, origin zero; exclude each focal block and eight neighbors from species temperature distributions, require at least 30 occupied cells outside. Focal cell must have >=20 matched species, >=80% and >=20 retained after holdout, >=3 families with two multi-species genera each. Require positive local family scales and >=10 eligible cells/block. Normalize distinct-pair size and empirical thermal W1 by local family means, equal multi-species genus then family weights; D=thermal minus size. Equal cells within block, blocks equal. Primary two-sided slope of block D per 5 °C, >=12 blocks, >=300 cells, >=5 °C span; 9,999 block resamples and stable leave-block sign. This is a conditional block sensitivity; overlapping species and source distributions preclude independent block assumption.

Of 8,809 source cells/44 blocks, 3,710 fail local richness, 465 held-out coverage, 3,499 local family support, 46 small-block support; retain 1,089/19. Mean coverage .942691, local richness 111.890, scored families 3.748. Equal-block normalized size .619670, thermal .911803, D .292132, descriptive only. Temperature slope −.036479 [−.089117,.004828] per 5 °C, leave-block [−.053955,−.020173]; precipitation slope −.089215 [−.187749,.003137] per doubling, descriptive. Both intervals include zero, primary unsupported despite all 9,999 draws valid. Temperature bands <8 / 8–<12 / >=12 °C D .312364/.284546/.219099, 464/537/88 cells and 16/14/6 blocks, descriptive. Family composition and geographic sampling vary. No inference of climate moderation of network D, actual response, evolutionary rate, or equivalence; prior supported results retained.

## Appendix S3. Reciprocal plant identities

Two plant species occurring at the same two sites within a study-year form a quartet of visitor rosters. Remove from all four the union of species shared between sites on either focal plant. Require all four residual rosters to be nonempty. Average absolute log2 ITD distances for A1–A2 and B1–B2 (same), then A1–B2 and B1–A2 (exchanged). Gain G is exchanged minus same; divide by exchanged distance for a relative reduction. Site pairs, plant pairs, years and surveys are averaged hierarchically. Component bootstrap intervals condition on sampled plants; the quartet records are not independent replicates.

| Panel | Quartets or contexts | Estimate |
|---|---:|---|
| Annual validation, all plants | 23,633 | 19.6% [13.8, 25.6] |
| Different plant genera | 23,063 | 20.1% [14.1, 26.5] |
| Congeneric plants | 570 | 0.2% [−5.0, 6.1] |
| Matched alternative contexts, different minus same genus | 909 | 0.098 [0.034, 0.160] log2 ITD units |
| Same calendar month | 4,172 | 24.1% [12.7, 31.5]; eight groups, descriptive |

Annual support: 397 plants, 211 genera, 4,949 plant pairs, 4,695 study-year site pairs, 28 surveys and 14 linked groups. The matched-alternative design compares different- and same-genus alternatives on the same focal plant/site pair/year. Same-month comparisons require at least two distinct dates of eligible records per site-month; this does not match actual flowering or visitor activity. The monthly subset lacks the ten-group primary threshold. Appendix S12 gives the signed CDF-product identity and distinguishes relative alignment from absolute distributional stability.

### Normalized alignment on the identical parent quartets

Integrate the empirical CDF contrasts exactly across the union of observed trait cutpoints. The row identity G = integral Delta1 × Delta2 is checked against every original reciprocal gain (tolerance 10⁻¹⁰). For H1 and H2 > 10⁻¹², C = G/sqrt(H1 H2); otherwise orientation is undefined. The primary weights site pairs within plant-pair/year, plant pairs within year, years within survey, and surveys equally, as in the parent. The primary conditional estimate drops zero-separation quartets; the full-parent descriptive panel assigns them zero without defining their angle. Group percentile intervals use 9,999 resamples; the crossed-weight sensitivity multiplies independent component and genus multinomial weights at fixed original cell weights, counting a shared genus once. This is not a calibrated multiway population confidence interval. A minimum 10 groups, 50 plants, 20 genera and 30 study-year site pairs, positive group and crossed lower ranges, and positive leave-group/genus minima are required.

| Panel | Quartets / groups | C | Group interval | Crossed sensitivity range |
|---|---:|---:|---:|---:|
| Annual informative (primary) | 22,523 / 13 | 0.195885 | [0.170424, 0.241001] | [0.093708, 0.308529] |
| Annual neutral convention | 23,633 / 14 | 0.158927 | [0.124287, 0.207010] | [0.078072, 0.259666] |
| Discovery-linked groups excluded | 16,833 / 11 | 0.208450 | [0.174659, 0.262949] | [0.079583, 0.341250] |
| Four rosters each ≥2 species | 2,357 / 11 | 0.233084 | [0.159532, 0.295104] | [−0.038127, 0.425613] |
| Same recorded month | 3,983 / 8 | 0.213142 | [0.091765, 0.298974] | [0.025695, 0.426451] |
| Discovery | 1,150 / 10 | 0.193064 | [0.130419, 0.267854] | [0.037484, 0.370707] |

Annual informative leave-group range [0.184416, 0.204125]; leave-genus range [0.172745, 0.214414]. Raw directions: 13,330 positive, 7,211 negative, 1,982 tied. Hierarchical shares: 55.99%, 31.62%, 12.39%, respectively. 1,110 parent quartets have undefined orientation. The 23,633 annual, 4,172 monthly and 1,210 discovery parent gains replay exactly within tolerance. This post-result diagnostic is not independent source validation; strict-roster crossed sensitivity and monthly support limitations remain.

## Appendix S4. Taxonomic accounting and nearest-size coverage

On the unchanged parent cross-site networks, split each cross-exclusive pair into neither Bombus, mixed or both Bombus. For class h, observed and accepted-null pair proportions are p_h and q_h; conditional within-class distances are ν_h and μ_h. The gain is exactly Σ(q_h−p_h)μ_h + Σp_h(μ_h−ν_h). Every observed positive-mass class must occur in at least ten accepted null draws. This is arithmetic accounting with common support, not the effect of deleting Bombus. Of 19,618 parent comparisons, 19,257 remain. Total gain 0.1091 consists of composition 0.066223 [0.024415, 0.108522] and within-class 0.042896 [−0.005249, 0.086868]. Mixed pair probability is 29.3% observed and 37.9% under the accepted null. Composition is 60.7% of the signed total. The reciprocal binary Bombus-status endpoint gives a mixed-pair distance reduction of 0.102360 [0.069558, 0.135684], or 28.36%, across the same 23,633 quartets. Congeneric binary alignment and discovery estimates were uncertain; the monthly panel has eight source groups.

### Coherent visitor-genus reference on reciprocal quartets

For each quartet, write u and v for the signed uniform-species plant contrasts at each site; signed G=−u'Dv/2, where D is the absolute log2 ITD distance matrix. Since the sites have disjoint species after exclusion, every cross-site pair contains distinct species. Permute each species' ITD once within its family–genus group, coherently across all occurrences. Exact expected distances are between-genus means or within-genus distinct-species means without replacement. The reference uses the full exact-name trait-linked annual cohort (501 validation species, 52 groups; separate discovery cohort with 484 species, 47 groups). The month subset uses the annual reference. Retain original rosters, hierarchy and signed G. Require positive residual group and crossed ranges, positive leave-group/genus minima, ≥10 linked groups, ≥50 plants, ≥20 plant genera and ≥30 site pairs, plus 999 coherent permutations (one-sided P<0.05; at least 10 movable visitor groups and 30 active movable species). Crossed ranges use the fixed-cell-weight multi-membership sensitivity, not a calibrated population interval. This registered post-result test does not estimate a residual normalized orientation.

| Panel | Quartets | Observed G | Exact reference | Residual | Crossed sensitivity |
|---|---:|---:|---:|---:|---:|
| Annual primary | 23,633 | 0.136224 | 0.127285 | 0.008939 | [−0.029378, 0.044471] |
| Exclude discovery-linked groups | 17,606 | 0.124614 | 0.119748 | 0.004866 | [−0.040894, 0.047781] |
| Four rosters ≥2 species | 2,373 | 0.114677 | 0.101867 | 0.012810 | [−0.012408, 0.049523] |
| Recorded month | 4,172 | 0.190105 | 0.169651 | 0.020454 | [−0.022622, 0.084664] |
| Discovery | 1,210 | 0.119710 | 0.094937 | 0.024773 | [−0.019810, 0.082230] |

Annual primary group interval [−0.010121, 0.028573], coherent permutation P=0.205; 38 movable groups, 462 active movable species. Month P=0.270 and discovery P=0.057 are descriptive; all sensitivities fail the crossed criterion, and month also fails group support. Parent flow and signed gains reproduced exactly within tolerance. The reference/observed ratio is 0.934378; it is arithmetic accounting, not a causal share or explained variance. Failure to detect an additional within-genus contribution is not equivalence. This is distinct from the earlier discovery-only family-standardized cross-exclusive-pair genus diagnostic and does not replace it.

### Nearest-size coverage

A separate comparison pairs sites P and N within the same plant/study-year: Bombus is recorded on the focal plant at P but not N. Neither label proves local presence/absence outside the focal records. For each target Bombus species at P, compute the expected nearest log2 ITD distance among non-Bombus focal visitors, drawing the same number k=min(n_P,n_N) of distinct species from each list. For n candidates, distance rank j (zero-based) is the minimum with probability C(n−j−1,k−1)/C(n,k). Target species are equally weighted. A further comparison balances the focal and other-flower lists at both sites using the smallest of four sizes; other-flower lists require at least three plants and five non-Bombus species.

| Nearest-size diagnostic | Comparisons | Widening or paired contrast (95% group interval) |
|---|---:|---:|
| Annual, ≥2 non-Bombus candidates per site | 2,072 | 0.065 [0.033, 0.107] |
| Same-month sensitivity | 536 | 0.137 [0.046, 0.216] |
| Discovery sensitivity | 152 | 0.058 [0.021, 0.121] |
| Focal minus other-flower change, annual | 1,982 | 0.052 [0.008, 0.111] |
| Same comparison, monthly | 525 | 0.156 [0.107, 0.217] |
| Same comparison, discovery | 146 | 0.056 [0.002, 0.118] |

At N, 65.1% of weighted target records have no other bee within a factor of 1.20 of target ITD in the recorded local web; 26.5% have a match only on other flowers and 8.4% on the focal plant. The size window is illustrative, not calibrated to pollination. A closer candidate is recorded elsewhere in 77.5% of weighted records at N, but the comparison with random focal lists does not establish an annual excess of such candidates. The nearest-distance results are conditional on observed species and do not show actual functional substitution.

## Appendix S5. Taxonomic and floral association diagnostics: methods, support and sensitivities

These follow-ups differ in support or estimand. No null result establishes equivalence. Where source groups are below their registered thresholds, estimates are descriptive even if a nominal interval excludes zero. We did not redefine endpoints, pool panels or lower support criteria to obtain positive results.

| Analysis | Support and result | Interpretation |
|---|---|---|
| Half-energy, full validation | 19,618; gain 0.074812 [0.012577, 0.134273], crossed component × genus | Full panel positive; not robust to stricter support |
| Half-energy, exclude discovery-linked groups | 15,329; 0.060319 [−0.000820, 0.123411] | Uncertain |
| Half-energy, both exclusive sets ≥2 | 6,220; 0.016497 [−0.036946, 0.054874] | Uncertain |
| ITD/hair length/hair density joint half-energy | 644; 0.098272 [−0.071285, 0.259573] | Unsupported; different carrier sample and hair-unit ambiguity |
| General upper-versus-lower size tail | 6,220; 0.055361 [−0.010802, 0.140118] | No general upper-tail asymmetry established |
| Rebuilt non-Bombus webs | 12,593; 0.025314 [−0.047939, 0.104960] | Primary unsupported, different network margins |
| Binary Bombus identity by floral symmetry | 1,613 contexts; 0.046335 [−0.032048, 0.146429] | Crossed primary unsupported |
| Six-category visitor-channel concordance | 2,537 pairs, 14 studies; observed 42.2% vs expected 37.8%; +0.044582 [−0.020605, 0.116912], crossed study × plant-genus | Initial study-only interval positive; stricter crossed criterion unsupported |
| Hoverfly relative share where focal Bombus unrecorded | 6,311; +1.46 pp [−4.06, 7.14] | Substitution not supported |
| Background Bombus record-fraction gradient | 4,839; +0.011584 [−0.017032, 0.041571] focal detection per +0.10 background fraction | Primary unsupported |

The earlier six-category channel endpoint uses bees, other Hymenoptera, Diptera, Lepidoptera, Coleoptera and other orders, not simply bees versus hoverflies. In the four-order-documented survey cohort, the original local-background gain was 0.039528 [0.003055, 0.073371] (3,043 pairs); the subsequent degree- and shared-count-preserving reference gave 0.044582 [0.012339, 0.074767] (study-only interval, 2,537 pairs). With at least two exclusive visitor species per side, the latter gain was 0.033850 [−0.001281, 0.074571] (1,109 pairs). Crossed study × plant-genus resampling of the 2,537 pairs did not retain support (table above); the residual slope per doubling of distance was −0.018022 [−0.075423, 0.022141] on 2,225 pairs in 158 plant-study-year cells. Separate floral moderation of the original channel endpoint failed both registered support gates (Holm-adjusted P=1 for each): bilateral-minus-radial coefficient 0.084194 [−0.056209, 0.245963] (145 plants, no exchangeable genus strata); tube-length coefficient per doubling −0.034461 [−0.105951, 0.021971] (49 plants, seven studies). These nested taxonomic-channel and external floral-annotation diagnostics are not the body-size endpoint or independent replication.

Half-energy removes half each within-set expected distance (with replacement) from cross distance. Its gain is the cross-distance gain minus the within-spread gain; singletons have zero within spread. Strict two-exclusive support and linked-group exclusion therefore matter. For the general tail test, the extremal species in each exclusive roster is matched to the nearest trait in the opposite roster and the two directions averaged; upper excess mismatch minus lower excess mismatch is the registered directional contrast. The non-Bombus analysis removes the entire genus and rebuilds the carrier webs, rather than keeping the original observed margins.

Bilateral floral symmetry is associated with 36.9% [20.4, 51.8] larger visitor ITD than radial symmetry on the annual opposite-symmetry sample (646 plant pairs, 2,964 quartets, 21 surveys). Replacing bee ITD by its genus mean recovers the contrast: 0.459 versus 0.454 log2 units, residual −0.005 [−0.046, 0.029]. Bombus represents 52.5% of the bilateral roster and 28.5% of the radial roster; after matched Bombus exclusion the difference remains 27.5%. Most opposite-symmetry pairs differ in plant family, so the pattern does not isolate floral symmetry. Monthly and matched same-family support is limited. In the separate context diagnostic (7,482 informative annual comparisons, 24 surveys/13 groups), a ten-point increment in the Bombus species fraction on other flowers corresponded to +4.93 [2.88, 7.51] percentage points on bilateral plants, but its bilateral-minus-radial size-gap slope was +0.075 [−0.014, 0.182] log2 ITD units. Matching locally shared bee genera reduced the observed size contrast to 0.4% [−2.5, 3.4] on 611 annual quartets. These diagnostics explain the main text's distinction between composition and floral effects. The subsequent crossed binary-status moderation test in the table fails. Different measures of visitor richness, focal detection, background species composition and trait means cannot be treated as repeated estimates of the same substitution effect.

## Appendix S6. Zurich measured morphology and cross-fitted allometry

Reji Chacko et al. (2025), DOI 10.1016/j.dib.2025.112013 and EnviDat 10.16904/envidat.676, provide 5,794 captured insects across 24 gardens and four phytometer plants in 2016. Of 3,825 bees, 3,615 were recorded adult legitimate visitors; 3,340 had positive finite joint ITD and proboscis measurements. A garden–plant cell requires at least five complete individuals, two measured taxa and 80% joint coverage. Preserve the publisher's taxon labels; weight taxa equally and individuals equally within taxa. Eligible garden counts before pairwise exclusion: carrot 23, radish 23, comfrey 20, sainfoin seven.

Remove the union of shared visitor taxa from each of four rosters for a fixed garden pair and plant pair. Compute the weighted joint half-energy distance on log2 ITD and proboscis length, and the swapped-minus-same contrast. Pair types need at least ten gardens and 20 garden pairs; three eligible pair types are equally weighted, garden pairs equally within type. A 9,999-draw conditional garden-product bootstrap retains the fixed plant set. Main support: 329 quartets, 209 garden pairs, 22 gardens. All 22 garden deletions are positive; stricter post-exclusion support requiring at least two taxa and five individuals in every roster has only 28 quartets and does not meet the main gate.

| Plant-pair type | Quartets | Joint half-energy gain | Cross-fitted residual gain |
|---|---:|---:|---:|
| Carrot–comfrey | 74 | 2.210706 | 0.061210 |
| Carrot–radish | 186 | 0.159294 | 0.059777 |
| Comfrey–radish | 69 | 1.437188 | −0.011204 |
| Equal pair-type mean | 329 | 1.269062 [1.125265, 1.410992] | 0.036594 [0.003404, 0.072295] |

Allometry fits taxon-mean log2 proboscis on taxon-mean log2 ITD with equal taxon weights in other eligible gardens, excluding both gardens in the test pair. Require ten training gardens and taxa and full rank. The 209 fits use 22 other gardens and 58–64 taxa (overall 3,177 training-pool individuals, 64 taxa); slopes range 1.444537–1.536188. Apply each held-pair fit to its individual rosters, and recompute all relevant fits under each garden deletion. Residual same/swapped distance is 0.205444/0.242038; all 22 deletion gains are positive. The conditional interval is not a full spatial population interval. A negative plant-pair effect and the small strict subset limit generalisation. No raw-to-residual ratio is a mediation fraction.

Source overlap audit: match registered source identifiers and author/project signals, and compare all EuPPollNet 2016 records with the 24 garden coordinates. All 8,877 dated-2016 records have recorded coordinates and days; zero occur within 20 km and no registered metadata source signal was found. This is no detected overlap under the stated checks, not universal statistical independence.

### Normalized measured joint alignment

On the identical three eligible plant-pair types and 329 quartets, use the half-energy separations H1=H(A1,B1), H2=H(A2,B2), and original reciprocal gain G. Euclidean negative-type geometry yields |G|≤sqrt(H1 H2); C=G/sqrt(H1 H2) for both separations >10⁻¹². Individual weighting, shared-taxon exclusion and equal plant-pair-type means remain unchanged. Require ≥10 gardens and ≥20 garden pairs per fixed pair type, ≥15 gardens, ≥3 plants, ≥30 garden pairs and ≥2 pair types overall. Garden-product percentile intervals use 9,999 draws, with ≥95% valid and all leave-garden estimates positive. Primary is joint ITD/proboscis; marginal axes are descriptive, not additional primaries.

| Axis | Mean C | Conditional interval | Leave-garden range |
|---|---:|---:|---:|
| Joint | 0.601574 | [0.534002, 0.682354] | [0.589793, 0.618534] |
| ITD | 0.574341 | [0.509776, 0.650865] | [0.562396, 0.588686] |
| Proboscis | 0.619460 | [0.543783, 0.709015] | [0.606264, 0.639403] |

No undefined orientations on any axis. All 22 deletions and 9,999 draws valid. Joint pair means: carrot–comfrey 0.880582 (74 quartets), carrot–radish 0.180648 (186), comfrey–radish 0.743493 (69). Joint raw sign counts 259 positive, 70 negative, zero tied; the primary mean weights pair types equally. The strict 28-quartet subset yields 0.663849 but fails support (26 garden pairs; 4,057 valid draws; 16/18 estimable deletions). Single-city conditional case; do not compare the effect magnitude to European C as a tested regional or trait-dimensional difference. All original parent estimates and row gains replayed, with no reproductive outcome rerun.

### Normalized cross-fitted proboscis residual alignment

Reuse the 209 held-pair allometric fits and the same 329 taxon-exclusive measured quartets. On the residual distributions, C=G/sqrt(H1 H2) for both separations >10⁻¹²; the original row distances and gain are checked within 10⁻¹⁰. Use the joint diagnostic's original fixed plant pairs, equal pair-type weighting, support gates and 9,999 conditional garden-product draws. The interval conditions on the original fitted allometry. In addition to fixed-fit garden deletions, recalculate residuals and C with models refitted after excluding the deleted garden and the focal test pair. Require every refitted deletion to be estimable and positive. No full refitted bootstrap or causal allometry interpretation.

Mean C = 0.152385 [0.040613, 0.276071]; 329 informative quartets, no undefined cases, 211 positive, 113 negative, five tied raw directions. All 9,999 draws valid; 22/22 positive fixed-fit deletions [0.127313, 0.187409] and 22/22 positive refitted deletions [0.107606, 0.181066]. Pair-type means: carrot–comfrey 0.234034 (74 quartets), carrot–radish 0.246896 (186), comfrey–radish −0.023773 (69). The strict subset mean 0.108584 on 28 quartets fails support (4,057 valid draws, 16/18 estimable fixed-fit deletions). No interval for that subset. Retain the negative plant-pair result, the limits of one city and fixed plants and the earlier failed reproductive prediction. Differences between normalized joint and residual orientation are not mediation estimates or independent validation.

### Measured-taxon natural-community cases

Grass et al. (2014), Dryad version 1 ID 15227, archive member hashes: nested Grass_data.zip d70593c18646eefbdf55b0aecc7b4329414980d09895f2a24bbb1b899c81c0dd; Pollinator_traits.csv f5af554a7bb60dcd9473574611eec773a78af541c427f4bc99b74fa266a9b0df; Plant_visitor_networks.xls e5143b14f34f850412798fdf601a0db9095d0215eee2036a1f18e34bc121118f. Exactly 70 plant species codes, 139 visitor codes, 131 measured trait rows and 129 complete positive body and mouthpart lengths. All 17 site matrices resolved by unique exact code header and visitor-code column; 1,470 visits, 572 positive binary links, 1,431 visits with complete two-axis traits (different from the source paper's reported 1,434-visit cohort). Sixteen carrier sites met five-plant/five-visitor support. Of 215 candidate same-plant exclusive comparisons, 207 passed exact shared-count null support. Reciprocal fixed pair gate: 198 candidate quartets, 55 pair types, zero pair types with ten sites and 20 site pairs; no reciprocal estimate.

The earlier EMLN26 Chacoff case (original dataset DOI 10.5061/dryad.8cz8w9gm1, spatial 2006 source, pinned public EMLN nodes/layers/interactions files) uses the same conditional estimand: site-specific 999 Curveball draws, fixed binary margins, exact shared count, at least 50 accepted and 20 per half. Taxon-equal distance on log2 mouthpart and body length, equal axes, equal site pairs per focal plant and equal plants. The single-campaign support gate is ten plants, three sites and three site pairs; no ecological population P value. Mouthpart measures do not establish homologous functional reach across orders.

| Case | Comparisons / plants / sites | Mouthpart gain | Body gain | Joint gain |
|---|---:|---:|---:|---:|
| South Africa | 207 / 18 / 15 | 0.199314 | 0.005251 | 0.102282 |
| South Africa, both exclusive ≥2 | 112 / 16 / 15 | 0.147437 | 0.015137 | 0.081287 |
| Argentina | 32 / 13 / 4 | −0.442324 | −0.161062 | −0.301693 |
| Argentina, both exclusive ≥2 | 9 / 4 / — | — | — | 0.058857 |

The South African observed/null distances are 1.512108/1.711422 for mouthpart and 0.589719/0.594970 for body length; all 15 site deletion gains are positive [0.052670,0.155103]. Argentine observed/null 1.989603/1.547279 and 1.608657/1.447596; all four joint deletions negative [−0.373685,−0.139499]. The Argentine strict subset fails plant support. Neither the contrast between axes nor between landscapes was tested, and the measured taxon means are not individual distributions.

## Appendix S7. Reproductive outcomes and feasibility

For Zurich, use the recorded native endpoints separately: carrot seeds per assessed umbel; radish and sainfoin fruit proportions; comfrey fraction of flowers with seeds. Exclude flagged measurements as specified by the source and average within individual, then equally across individuals within garden. The baseline includes log1p legitimate adult bee captures and recorded richness, log observer-minutes, and mean log2 ITD and proboscis length. The full model adds joint morphological half-energy mismatch from other gardens of the same plant. Require ≥18 gardens, full rank and ≥8 residual degrees of freedom. Held-garden-out prediction recomputes all training reference pools excluding that garden.

| Plant | Matched gardens | Partial R² | Relative held-out MSE gain |
|---|---:|---:|---:|
| Carrot | 23 | 0.007551 | −2.9558% |
| Radish | 23 | 0.042214 | −5.1824% |
| Comfrey | 20 | 0.030675 | −19.8972% |
| Sainfoin | 7 | Not estimated | Below support |

All three estimable predictions worsen with the mismatch covariate; this does not prove no biological relationship. The New Zealand source (Peralta et al., 2023; data DOI 10.5061/dryad.5qfttdz9q; acquired public Zenodo record 7618753 v1) contains 1,470 visitor ITD observations and 3,430 seed observations from 14 patches. The original joint support gate required at least 40 cells, five plants and eight patches. Exact linkage leaves 26 cells and two plants. Even treating two unresolved plant-label links as equivalent would yield at most 41 cells and four plants; no coefficient or predictive gain is estimated. No threshold relaxation.

## Appendix S8. Hummingbird sources and the analogous local endpoint

Vollstädt et al. (2025), version 2 DOI 10.5281/zenodo.16760450, adds the original network archive to the earlier data release. Four published files were verified by MD5 and SHA256. This compilation overlaps Dalsgaard et al. (2021) and is not a second independent study of bill–corolla matching. All 103 matrices parse unambiguously and join to unique network IDs in a 106-row metadata table; three metadata IDs have no matrix. The trait table has 181 species, 180 positive finite species-mean bill lengths. Exact normalised taxon names match the visitor columns. Retain 4,784 of 4,797 positive binary links before carrier size screening. No inferred traits or flower-trait predictor in the local endpoint.

The local distinct-pair absolute log2 bill-length distance uses the same 399-draw Curveball reference as the bee local test. Require five plants and five measured birds in a carrier network; exclude frozen chains, retain exact multi-visitor focal plants. Weight networks within plant/reference, plants within reference and references equally. Reference strings joined by identical coordinates define source components for crossed reference-component × genus resampling; no visit dates are supplied. Seventy networks contribute 946 records, 639 plants, 259 genera and 36 contributing reference components; gain 0.063076 [0.023624, 0.106529], observed 0.499973 versus null 0.563050. No eligible network was frozen. The component-deletion range is [0.054172, 0.065815], genus-deletion [0.060195, 0.068121]; all 9,999 crossed draws valid.

| Region | Available matrices | Eligible local networks | Gain, descriptive regional panel |
|---|---:|---:|---|
| Andes | 21 | 21 | 0.104579 [0.016423, 0.209334] |
| Lowland South America | 41 | 35 | 0.044747 [0.007458, 0.086119] |
| North and Central America | 22 | 14 | 0.050839 [−0.060788, 0.159371] |
| Caribbean | 19 | 0 | Not estimable |

Regional estimates are not an island–mainland contrast. All Caribbean webs fail the five-bird threshold; two reference groups cannot supply geographic replication. This failure motivated a different descriptive estimand rather than a lowered primary criterion.

## Appendix S9. Exact finite-web capacity and corolla orientation

Let Q be the binary observed carrier matrix, d_i its plant row sums, c_j its bird column sums, L the number of links, and D_jk absolute log2 bill-length distance. T = cᵀDc/L², W = Σ_i Σ_(j,k in roster i) D_jk/(Ld_i), B = T−W. These use independent draws with replacement; B/T is undefined for T=0. At fixed margins T is constant. Memoised dynamic programming enumerates labelled binary matrices for all webs with at most four measured bird species. At each row, consider all subsets of birds of its required degree; decrement remaining column counts, discard infeasible states, and retain counts, sum of within-distance contributions (or exact-count-weighted mean), minimum and maximum. Row order is fixed. The original observed allocation is within the attainable range. A limit of 500,000 states per web was registered; no state-cap failure occurred. Enumeration counts distinct labelled graphs, not biological transition probabilities. No regional significance test was computed.

| Region | Webs | Median T | Median B | Median B/T (T>0) |
|---|---:|---:|---:|---:|
| Caribbean | 19 | 0.529303 | 0.197787 | 0.466667 (17 defined) |
| Andes | 21 | 0.600750 | 0.201099 | 0.369955 |
| Lowland South America | 41 | 0.394380 | 0.131320 | 0.354004 |
| North and Central America | 22 | 0.309321 | 0.098711 | 0.321229 |

All 30 webs with ≤4 carriers were enumerated exactly. Nineteen have invariant B, 16 of these positive; 11 have variable B. All 19 Caribbean networks are within the exact bound; 15 invariant, 13 of these positive (two zero-T webs), and four variable with two positive and two negative observed-minus-reference gains (range −0.036029 to 0.052823). Median attainable-range position among those four is 0.502147. Distinguish nontrivial invariance from a singleton admissible set using the exact labelled matrix count already recorded in the finite-web ledger. Of the 30 exact webs, eight have a unique matrix, 11 have multiple matrices with invariant positive B, and 11 have multiple matrices with variable B. Among the 19 Caribbean webs these counts are five, ten and four, respectively. All ten nontrivial invariant cases are two-bird webs. Of all 17 two-bird webs, six have a unique matrix and 11 have multiple matrices (all invariant with positive B). These are deterministic classifications of the existing exact enumeration, not a new ecological effect or a regional hypothesis test. Region medians are separate network summaries; their ratios need not equal the median B/T.

For two carrier species with trait distance δ, let a and b count singleton plants of the two birds, h count plants shared by both. Then L=a+b+2h, T=2δ(a+h)(b+h)/L² and W=hδ/L. All are determined by fixed degrees. A magnitude statistic can thus be invariant despite different feasible plant identities. The supplementary corolla orientation uses exact unique positive corolla traits, requires at least two measured singleton plants per bird and nonconstant corolla length, and fixes the measured group counts under assignment. The rank statistic A is the probability that a plant associated with the longer-billed bird has a longer corolla than one associated with the shorter-billed bird, with half weight for ties. The 1,031 source rows yield 836 eligible exact unique corolla carriers. Of 17 candidate two-bird webs, 16 fail support; the sole eligible Caribbean web (publisher ID 17) has two longer-billed and six shorter-billed singleton plants, A=1, expectation 0.5, 28 admissible assignments, inclusive upper fraction 1/28, and invariant B=0.282295. Requiring singleton status in the original web gives the same result. This is a single illustration, not a population p-value or replicated regional matching effect.

## Appendix S10. Other source-readiness and excluded claims

Independent global bee local comparison candidates did not meet support and measurement-definition gates. The separately specified reported-mean sensitivity yielded 15 networks from seven source groups, gain 0.034397 [−0.032428, 0.092869]; original direct-method screen had no eligible species means under its strict text rules. Source-level primary-method review gives a limited alternative estimate, not independent global replication. A spatial network inventory of 42 EMLN candidates yielded only one study with strict qualifying two-sided turnover pairs; no macro-scale confirmation. Two distinct geographic feasibility checks must not be confused with the supported all-site morphology endpoint. An external-only EuPPollNet hypothetical all-bee removal analysis retained 47 island and 125 continental network-site-year units, but had zero exact same-plant within-study-year matches between land classes; no matched island effect was estimated. This link-removal analysis is archived, not an empirical result of the selected morphology manuscript. In a subsequent counts-only inter-island morphology census using the parent carrier definitions, validation retained 157 island study-year-coordinate networks before trait screening and 75 eligible measured-bee networks, but zero exact same-plant within-study-year cross-island pairs even before trait filtering. Discovery had 35 two-sided-exclusive candidate records, 19 plants and one linked source group, below support. No trait-distance estimates or null draws were computed for this island census. These eligibility failures establish neither an absence of island effects nor an island-specific replacement mechanism. The Izu 2024 Figshare source (10.6084/m9.figshare.25025000.v1) was acquired and verified, but its four tables contain derived metrics, not linked raw visitor rosters and individual mouthpart measurements. The earlier Izu Dryad data DOI 10.5061/dryad.pm29d was inaccessible (HTTP 403); no alternative unauthorised route was used. None contributes a newly fitted island effect or reproductive confirmation. Other guilds and floral symmetry results cannot be combined into a generic channel-loss conclusion.

## Appendix S11. Reproducibility, source pins and evidence scope

The exact analysis scripts and derived ledgers are retained for an appropriately anonymised reproducibility archive. Permanent review access and full author approval remain pending. Primary inputs use the published versions listed in the article. The Zurich EnviDat ZIP SHA256 is b1ea0dc54d0c6e33bfacb44d7285377ec3e113807cc945fc2dfbfcc3e534bcc9; hummingbird v2 network ZIP SHA256 is 18a7a5e42d0dfe0a32858bdd4569d7bb3b66b0567249f8ec51aa565584a55622; bill trait CSV SHA256 is f9137be677f9496ca68c27b625ad310eda02da1ccb43aadba7107e674378ebdc. Hummingbird metadata and plant trait files are also pinned. Six newer biological result sets (bird local, capacity, orientation; Zurich joint, allometry, reproduction) were rerun and matched their archived numerical results within a relative/absolute tolerance of 10⁻¹⁰ times max(1, absolute values). Six empirical output ZIPs and one editorial archive were independently downloaded and matched their recorded SHA256 digests. This does not certify all older European artifact bytes, independent data collection or source-level permissions. The five figure files map 41 aggregate values, including four normalized alignment estimates added from the verified annual analysis and sensitivities. The new figure and review package require fresh numerical and rendering checks. No confidential contributor data, unpublished flora or raw third-party biological observations are provided in this document. The registered empirical-source dataset licences include CC BY 4.0 and the CC0 Grass archive; final source-specific attribution and any underlying restrictions must be checked before release.

## Appendix S12. Trait partition, alignment and a constructed counterexample

The link-weighted additive partition builds on de Bello et al. (2009, 2010) and the energy distance identity (Székely & Rizzo, 2013). The following equations connect existing estimands, not new empirical estimates.

### Exact link between local dispersion and partition

Let Q be a binary plant-by-visitor carrier matrix, L its number of positive links, d_i plant degree, c_j visitor degree, and w_i=d_i/L. Let P_i be the uniform distribution on a plant's visitor roster; P=sum_i w_i P_i is the link-weighted visitor mixture, giving each visitor mass c_j/L. For D(P,Q)=E|X−Y| on scalar log-length traits, define T=D(P,P), W=sum_i w_i D(P_i,P_i), B=T−W. With half-energy H(P,Q)=D(P,Q)−D(P,P)/2−D(Q,Q)/2:

B = sum_i sum_j w_i w_j H(P_i,P_j)
  = 2 integral Var_w[F_i(t)] dt >= 0.

The first identity follows by expansion, and the second from H(P_i,P_j)=integral (F_i−F_j)^2 dt. These are ordinary additive Rao and energy identities, not proposed novel statistics. B/T is undefined when T=0 and is not the effective-number beta correction.

For d_i>=2 let U_i be the mean distance over distinct ordered visitors on plant i. Then D(P_i,P_i)=(d_i−1)U_i/d_i. Set the singleton contribution to zero. Consequently,

W = sum_i (d_i−1)U_i/L.

Under fixed binary row and column margins, all coefficients and T are constant. For ANY distribution on this fixed-margin ensemble (including its uniform law or a finite Monte Carlo approximation):

B_observed−E[B_reference] = sum_i (d_i−1)(E[U_i,reference]−U_i,observed)/L.

Local visitor similarity and greater differentiation across plants are therefore two views of the same quantity ONLY under this particular within-web weighting and complete carrier support. The published bee and hummingbird local endpoints average focal plant and study cells differently and exclude some focal names; no exact aggregate equality, pooled effect or causal mediation is claimed for them. The B partition was empirically calculated on hummingbirds, not newly estimated on the European data here.

### Exact link between differentiation and spatial alignment

For a fixed reciprocal quartet of two plant identities A,B at two sites after its documented taxon exclusion, Delta_s=F_As−F_Bs. H_s=integral Delta_s^2 is that plant pair's within-site half-energy separation. The already established reciprocal contrast is

G = integral Delta_1 Delta_2,

with |G| <= sqrt(H_1 H_2). It is a signed inner product of contrasts, not a normalized stability score. Positive G can reflect strong separation at each site and/or alignment of those contrasts. H_s is for the selected quartet, not the whole-web B. The whole-web B averages pairwise H with specific link weights. For informative quartets define C=G/sqrt(H1 H2), so G=sqrt(H1 H2)C. The normalized orientation diagnostic in Appendix S3 evaluates the equal-study mean C separately from G; the product of mean C and mean magnitude need not equal mean G. At zero separation C is undefined. This diagnostic was registered after the original reciprocal result, with its original source and rosters.

### Constructed example (not observed data)

Use two plant identities A and B, and two visitor taxa at each site (different taxonomic labels between sites). Assign scalar traits 0 and 2, with one link for every plant and visitor. The common pooled trait distribution has T=1. W=0 and B=1, regardless of which plant receives which trait. At site 1 let A receive trait 0 and B trait 2.

| Site 2 allocation | Site 2 T | Site 2 B | Reciprocal G | Interpretation |
|---|---:|---:|---:|---|
| A=0, B=2 | 1 | 1 | +2 | aligned contrasts |
| A=2, B=0 | 1 | 1 | −2 | reversed contrasts |
| A=1, B=3 | 1 | 1 | +1 | aligned over part of trait range despite absolute shifts |

All examples have the same degree sequence and identical differentiation magnitude. In the first two, the pooled trait values are also identical; only the assignments differ. In the third, the pool's location shifts while its distance magnitude remains the same. This is why an index of diversity or its partition does not by itself determine plant-specific continuity. Even complete scalar trait alignment would not establish unchanged reproductive function. With two birds in a fixed-margin observed network, the empirical invariant-B result is a generalization of this assignment ambiguity in the particular weighted statistic, not evidence of no ecological variation.

Synthetic checks used 1,000 reciprocal quartets and 250 fixed-margin ensembles, together with three explicit examples, to confirm the algebra. The recorded pool, amount of differentiation and cross-site alignment are distinct properties. A positive alignment statistic does not prove absolute morphological stability, temporal replacement, functional equivalence or a causal effect of island isolation.

### Absolute versus relative distribution continuity

Let h1 and h2 be the within-site plant-pair half-energy separations, S the mean same-plant cross-site half-energy distance, X its exchanged counterpart and L=(h1+h2)/2. In the Hilbert representation of half-energy, the exact common shift of the equal-plant mixture is M=(S+X−L)/2. The remaining plant-contrast change R=(h1+h2−2G)/4 satisfies S=M+R, with G=X−S. Further, R=A+O, where A=(sqrt(h1)−sqrt(h2))²/4 and O=(sqrt(h1 h2)−G)/2. All components are nonnegative. These identities do not require both separations to be positive. The mixtures are of the two selected plants, not whole-site pools. Arithmetic shares use ratios of hierarchical means, not average individual ratios or causal shares.

The registered European primary is positive mean L−S on all original annual quartets, including zero separation, with the same hierarchical weighting, 9,999 group and crossed-weight draws, support rules and deletion checks as S3. All parent row gains and aggregate estimates replayed. The Zurich joint case uses identical 329 measured quartets, source pins, fixed plant pairs and original weights; accounting only, no new inferential primary.

| Panel | Quartets / groups | L−S | Group interval | Crossed sensitivity |
|---|---:|---:|---:|---:|
| Annual primary | 23,633 / 14 | 0.055124 | [−0.024523, 0.128089] | [−0.105917, 0.185093] |
| Exclude discovery-linked components | 17,606 / 12 | 0.034147 | [−0.046357, 0.135966] | [−0.152012, 0.201644] |
| Four rosters each ≥2 species | 2,373 / 11 | 0.054531 | [0.004018, 0.098593] | [−0.031796, 0.144325] |
| Same recorded month | 4,172 / 8 | 0.088063 | [−0.042333, 0.187181] | [−0.169890, 0.312700] |
| Discovery | 1,210 / 10 | 0.017540 | [−0.098585, 0.113641] | [−0.181722, 0.183952] |

| Mean component | Europe annual ITD | Zurich joint measured |
|---|---:|---:|
| S | 0.423611 | 0.498816 |
| X | 0.559835 | 1.767879 |
| L | 0.478735 | 1.737697 |
| M | 0.252356 | 0.264499 |
| R | 0.171256 | 0.234317 |
| A | 0.053418 | 0.053118 |
| O | 0.117837 | 0.181199 |
| S/L | 0.884855 | 0.287056 |
| M/S | 0.595725 | 0.530253 |

The European primary fails both interval requirements. Strict roster sensitivity has a positive group-only interval but fails the crossed-weight range; monthly support is insufficient. Zurich pair margins are 2.202294, 0.084323 and 1.430025 (carrot–comfrey, carrot–radish, comfrey–radish). The strict 28-quartet Zurich subset lacks the original fixed-pair support. No equivalence, causal mechanism, independent geographic replication or tested difference of ratios. The signed and normalized relative alignment estimates remain unchanged.

Literature references and dataset citations for this supplement are supplied in the accompanying main manuscript.
