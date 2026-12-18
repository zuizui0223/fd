# Supporting Information

## Plant and bee genera reveal the structure of visitor size matching across sites

This supplement accompanies the single empirical article. Part M contains morphology, taxonomic structure, hypothetical loss scenarios and comparative cases; Part R contains recorded resource and geographic coverage analyses and their limitations. The source studies and comparison units differ, and overlapping analyses are not independent replications. No model or biological analysis is rerun in compiling this supplement. Internal evidence identifiers refer to records held in a separate author-side provenance map; anonymous code and receipt access must be established before submission.

# Part M. Morphology and taxonomic organization

## Appendix M1. European network sources, trait selection and provenance

The corrected EuPPollNet version 1.3.0 (Lanuza et al., 2025; DOI 10.5281/zenodo.15183272; correction 10.1111/geb.70054) contains 623,476 interaction rows. EuPollTrait (Miličić et al., 2026; data DOI 10.5281/zenodo.18032357) supplies positive, unambiguous published female/worker intertegular distance (ITD) values in millimetres; 1,754 bee species have eligible measurements. A measurement-definition correction restored 86 species relative to an earlier parse. Species-mean traits are not the measured size or sex of each recorded visitor. Exact binomials, family agreement and exclusion of conflicting name keys were applied before network construction.

The broad discovery protocol selects surveys covering four insect orders. The validation cohort uses other documented bee-inclusive survey protocols, excluding original discovery study IDs, exact discovery-publication DOI overlaps and Bombus-only protocols. These are protocol-defined disjoint study IDs within the same database, not an independently acquired blind holdout. Discovery: 45,164 linked records, 484 bee species, 126 networks. Validation: 438,950 linked records, 501 bee species, 633 networks. Each network is a study–year–coordinate unit with positive binary links, at least five plant species and five trait-linked bees. Sampling protocols and effort differ across surveys.

To account for source dependence, connect all 54 metadata study IDs (including otherwise excluded IDs) sharing exact publication DOIs or checksum-valid contributor ORCIDs. Transitive connected components define 26 source groups; the largest contains nine study IDs. Two studies lack a valid ORCID, 16 lack a DOI and one lacks both. These are conservative provenance components, not certified independent field projects. No contributor identifiers or raw observations are exported. Discovery has 14 contributing study IDs. Validation has 29 contributing study IDs in 14 components for the cross-site endpoint; local and reciprocal analyses have their own support.

## Appendix M2. Conditional network references, local dispersion and recurrence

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

## Appendix M3. Reciprocal plant identities

Two plant species occurring at the same two sites within a study-year form a quartet of visitor rosters. Remove from all four the union of species shared between sites on either focal plant. Require all four residual rosters to be nonempty. Average absolute log2 ITD distances for A1–A2 and B1–B2 (same), then A1–B2 and B1–A2 (exchanged). Gain G is exchanged minus same; divide by exchanged distance for a relative reduction. Site pairs, plant pairs, years and surveys are averaged hierarchically. Component bootstrap intervals condition on sampled plants; the quartet records are not independent replicates.

| Panel | Quartets or contexts | Estimate |
|---|---:|---|
| Annual validation, all plants | 23,633 | 19.6% [13.8, 25.6] |
| Different plant genera | 23,063 | 20.1% [14.1, 26.5] |
| Congeneric plants | 570 | 0.2% [−5.0, 6.1] |
| Matched alternative contexts, different minus same genus | 909 | 0.098 [0.034, 0.160] log2 ITD units |
| Same calendar month | 4,172 | 24.1% [12.7, 31.5]; eight groups, descriptive |

Annual support: 397 plants, 211 genera, 4,949 plant pairs, 4,695 study-year site pairs, 28 surveys and 14 linked groups. The matched-alternative design compares different- and same-genus alternatives on the same focal plant/site pair/year. The annual and congeneric panel intervals use source-group resampling. Same-month comparisons require at least two distinct dates of eligible records per site-month; this does not match actual flowering or visitor activity. The monthly subset lacks the ten-group primary threshold. Appendix M12 gives the signed CDF-product identity and distinguishes relative alignment from absolute distributional stability.

### Plant genus within matched focal contexts

When both types of alternative were present, we averaged the gains for each type within the focal species, survey, year and site pair. We averaged those values over site pairs within a focal species and year, focal species within a survey-year, years within a survey and finally surveys. Each plant in a quartet could take the focal role. The comparison retained 909 of 16,201 candidate contexts, spanning 54 plant species in 21 genera, 438 survey-year site pairs, 21 survey-years, 18 surveys and 12 source groups.

**Table M3a. Survey estimates for Figure 2B.** Gain is the exchanged distance minus the recorded distance in log₂ ITD units. The last column subtracts congeneric gain from other-genus gain before rounding. Survey numbers match the source identifiers.

| Survey ID | Contexts | Same genus | Other genus | Difference |
|---|---:|---:|---:|---:|
| 19\_Jauker | 22 | −0.1196 | 0.3821 | 0.5017 |
| 25\_Holzschuh | 8 | −0.0219 | 0.2861 | 0.3081 |
| 28\_Sutter | 9 | −0.1403 | 0.1624 | 0.3027 |
| 47\_Benadi | 2 | 0.0000 | 0.1842 | 0.1842 |
| 44\_Knight | 14 | −0.1247 | 0.0517 | 0.1764 |
| 4\_Marini | 24 | −0.0583 | 0.1127 | 0.1710 |
| 38\_Maurer | 71 | 0.0915 | 0.1812 | 0.0897 |
| 16\_Manincor | 27 | 0.0364 | 0.0948 | 0.0585 |
| 35\_Mullen | 8 | −0.0020 | 0.0502 | 0.0522 |
| 37\_White | 3 | −0.0287 | 0.0029 | 0.0317 |
| 29\_Magrach | 247 | 0.0266 | 0.0559 | 0.0293 |
| 39\_Schweiger | 25 | −0.0182 | 0.0086 | 0.0267 |
| 7\_Scheper | 6 | 0.0239 | 0.0427 | 0.0188 |
| 6\_Marini | 330 | 0.0305 | 0.0302 | −0.0002 |
| 5\_Marini | 24 | 0.0220 | 0.0070 | −0.0150 |
| 43\_Knight | 6 | 0.0000 | −0.0185 | −0.0185 |
| 21\_Hopfenmuller | 43 | 0.2020 | 0.1635 | −0.0385 |
| 3\_Michez | 40 | 0.2333 | 0.1271 | −0.1062 |

Source groups were resampled with replacement in 9,999 draws (seed 20261129). Survey differences received the multiplicity of their group. The paired contrast averaged 0.09847 [0.03373, 0.15977]. Leaving out each source group in turn yielded 0.06675–0.11051. The median survey estimate was 0.04193. As a post hoc sensitivity, we multiplied each survey estimate by its context count and divided their sum by 909. The resulting 0.03652 retains hierarchical averaging within surveys and is distinct from a simple average of context-level differences.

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

## Appendix M4. Taxonomic accounting and nearest-size coverage

In the distinct unchanged-network cross-site accounting, 19,257 of 19,618 comparisons retained common Bombus pair-class support. Composition contributed 0.066223 [0.024415, 0.108522] of the matched total gain 0.109119 (60.7%); the within-class component was 0.042896 [−0.005249, 0.086868]. Mixed Bombus/non-Bombus pairs represented 29.3% of observed pairs and 37.9% in the accepted null. Excluding discovery-linked groups retained a positive composition term 0.053501 [0.017421, 0.099273]. The separate reconstructed non-Bombus network primary met the sample-support gate but failed the registered effect criterion (12,593 comparisons; gain 0.025314 [−0.047939, 0.104960]); it changed sites, eligible comparisons, degrees and the conditional reference. A positive stricter descriptive subset does not rescue this primary failure. A general upper-versus-lower size-tail asymmetry was unsupported. These are not tests that Bombus causes the entire size pattern.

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

### Visitor genus sensitivity

We repeated the annual reciprocal analysis after omitting each of the 52 bee genera in turn. We also drew 52 genera with replacement from the annual pool, or 51 from the pool excluding Bombus (1,999 draws each, seed 20261218). Each species inherited its genus multiplicity at every occurrence. We counted distinct retained species for eligibility and normalised multiplicities within each exclusive roster for distance calculations. Repeated draws of a genus never created new species or independent sampling units.

Each site-year required at least five plant and five bee species after filtering. We removed bee species shared across sites and required four nonempty rosters. Deletion can only remove eligible quartets under these rules. We verified both the count and mean gain without Bombus by rebuilding quartets directly from the filtered interaction records. We averaged quartets within plant pairs per study-year, then averaged across plant pairs, years and studies in turn. We applied the same weights to the exact within-genus reference. Ranges below are the 2.5th and 97.5th percentiles of draws conditional on the observed studies and plants.

| Annual panel | Quartets / studies / plants | Gain (central 95% of draws) | Genus expectation | Residual (central 95% of draws) | Positive gains |
|---|---|---|---|---|---|
| All genera | 23,633 / 28 / 397 | 0.1362 [0.0274, 0.1956] | 0.1273 | 0.0089 [−0.0013, 0.0434] | 1,998 / 1,999 |
| Without Bombus | 13,530 / 19 / 307 | 0.0754 [0.0143, 0.1217] | 0.0504 | 0.0251 [−0.0059, 0.0552] | 1,979 / 1,999 |

Counts and point estimates refer to the respective unresampled panels. The median numbers of eligible quartets per draw were 9,086 and 6,180. With original rosters restricted to the quartets still eligible without Bombus, gain was 0.081093. The change in comparison set and weights accounted for 0.055131 of the total decrease of 0.060778 (90.7%). Removing Bombus within the retained quartets accounted for the remaining 0.005647. This sequential accounting depends on the order of restriction and deletion and has no causal interpretation. The separate registered fixed-margin analysis used 12,593 comparisons and remains inconclusive.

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

## Appendix M5. Taxonomic and floral association diagnostics: methods, support and sensitivities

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

## Appendix M6. Zurich measured morphology and cross-fitted allometry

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

## Appendix M7. Reproductive outcomes and feasibility

For Zurich, use the recorded native endpoints separately: carrot seeds per assessed umbel; radish and sainfoin fruit proportions; comfrey fraction of flowers with seeds. Exclude flagged measurements as specified by the source and average within individual, then equally across individuals within garden. The baseline includes log1p legitimate adult bee captures and recorded richness, log observer-minutes, and mean log2 ITD and proboscis length. The full model adds joint morphological half-energy mismatch from other gardens of the same plant. Require ≥18 gardens, full rank and ≥8 residual degrees of freedom. Held-garden-out prediction recomputes all training reference pools excluding that garden.

| Plant | Matched gardens | Partial R² | Relative held-out MSE gain |
|---|---:|---:|---:|
| Carrot | 23 | 0.007551 | −2.9558% |
| Radish | 23 | 0.042214 | −5.1824% |
| Comfrey | 20 | 0.030675 | −19.8972% |
| Sainfoin | 7 | Not estimated | Below support |

All three estimable predictions worsen with the mismatch covariate; this does not prove no biological relationship. The New Zealand source (Peralta et al., 2023; data DOI 10.5061/dryad.5qfttdz9q; acquired public Zenodo record 7618753 v1) contains 1,470 visitor ITD observations and 3,430 seed observations from 14 patches. The original joint support gate required at least 40 cells, five plants and eight patches. Exact linkage leaves 26 cells and two plants. Even treating two unresolved plant-label links as equivalent would yield at most 41 cells and four plants; no coefficient or predictive gain is estimated. No threshold relaxation.

## Appendix M8. Hummingbird sources and the analogous local endpoint

Vollstädt et al. (2025), version 2 DOI 10.5281/zenodo.16760450, adds the original network archive to the earlier data release. Four published files were verified by MD5 and SHA256. This compilation overlaps Dalsgaard et al. (2021) and is not a second independent study of bill–corolla matching. All 103 matrices parse unambiguously and join to unique network IDs in a 106-row metadata table; three metadata IDs have no matrix. The trait table has 181 species, 180 positive finite species-mean bill lengths. Exact normalised taxon names match the visitor columns. Retain 4,784 of 4,797 positive binary links before carrier size screening. No inferred traits or flower-trait predictor in the local endpoint.

The local distinct-pair absolute log2 bill-length distance uses the same 399-draw Curveball reference as the bee local test. Require five plants and five measured birds in a carrier network; exclude frozen chains, retain exact multi-visitor focal plants. Weight networks within plant/reference, plants within reference and references equally. Reference strings joined by identical coordinates define source components for crossed reference-component × genus resampling; no visit dates are supplied. Seventy networks contribute 946 records, 639 plants, 259 genera and 36 contributing reference components; gain 0.063076 [0.023624, 0.106529], observed 0.499973 versus null 0.563050. No eligible network was frozen. The component-deletion range is [0.054172, 0.065815], genus-deletion [0.060195, 0.068121]; all 9,999 crossed draws valid.

| Region | Available matrices | Eligible local networks | Gain, descriptive regional panel |
|---|---:|---:|---|
| Andes | 21 | 21 | 0.104579 [0.016423, 0.209334] |
| Lowland South America | 41 | 35 | 0.044747 [0.007458, 0.086119] |
| North and Central America | 22 | 14 | 0.050839 [−0.060788, 0.159371] |
| Caribbean | 19 | 0 | Not estimable |

Regional estimates are not an island–mainland contrast. All Caribbean webs fail the five-bird threshold; two reference groups cannot supply geographic replication. This failure motivated a different descriptive estimand rather than a lowered primary criterion.

## Appendix M9. Exact finite-web capacity and corolla orientation

Let Q be the binary observed carrier matrix, d_i its plant row sums, c_j its bird column sums, L the number of links, and D_jk absolute log2 bill-length distance. T = cᵀDc/L², W = Σ_i Σ_(j,k in roster i) D_jk/(Ld_i), B = T−W. These use independent draws with replacement; B/T is undefined for T=0. At fixed margins T is constant. Memoised dynamic programming enumerates labelled binary matrices for all webs with at most four measured bird species. At each row, consider all subsets of birds of its required degree; decrement remaining column counts, discard infeasible states, and retain counts, sum of within-distance contributions (or exact-count-weighted mean), minimum and maximum. Row order is fixed. The original observed allocation is within the attainable range. A limit of 500,000 states per web was registered; no state-cap failure occurred. Enumeration counts distinct labelled graphs, not biological transition probabilities. No regional significance test was computed.

| Region | Webs | Median T | Median B | Median B/T (T>0) |
|---|---:|---:|---:|---:|
| Caribbean | 19 | 0.529303 | 0.197787 | 0.466667 (17 defined) |
| Andes | 21 | 0.600750 | 0.201099 | 0.369955 |
| Lowland South America | 41 | 0.394380 | 0.131320 | 0.354004 |
| North and Central America | 22 | 0.309321 | 0.098711 | 0.321229 |

All 30 webs with ≤4 carriers were enumerated exactly. Nineteen have invariant B, 16 of these positive; 11 have variable B. All 19 Caribbean networks are within the exact bound; 15 invariant, 13 of these positive (two zero-T webs), and four variable with two positive and two negative observed-minus-reference gains (range −0.036029 to 0.052823). Median attainable-range position among those four is 0.502147. Distinguish nontrivial invariance from a singleton admissible set using the exact labelled matrix count already recorded in the finite-web ledger. Of the 30 exact webs, eight have a unique matrix, 11 have multiple matrices with invariant positive B, and 11 have multiple matrices with variable B. Among the 19 Caribbean webs these counts are five, ten and four, respectively. All ten nontrivial invariant cases are two-bird webs. Of all 17 two-bird webs, six have a unique matrix and 11 have multiple matrices (all invariant with positive B). These are deterministic classifications of the existing exact enumeration, not a new ecological effect or a regional hypothesis test. Region medians are separate network summaries; their ratios need not equal the median B/T.

For two carrier species with trait distance δ, let a and b count singleton plants of the two birds, h count plants shared by both. Then L=a+b+2h, T=2δ(a+h)(b+h)/L² and W=hδ/L. All are determined by fixed degrees. A magnitude statistic can thus be invariant despite different feasible plant identities. The supplementary corolla orientation uses exact unique positive corolla traits, requires at least two measured singleton plants per bird and nonconstant corolla length, and fixes the measured group counts under assignment. The rank statistic A is the probability that a plant associated with the longer-billed bird has a longer corolla than one associated with the shorter-billed bird, with half weight for ties. The 1,031 source rows yield 836 eligible exact unique corolla carriers. Of 17 candidate two-bird webs, 16 fail support; the sole eligible Caribbean web (publisher ID 17) has two longer-billed and six shorter-billed singleton plants, A=1, expectation 0.5, 28 admissible assignments, inclusive upper fraction 1/28, and invariant B=0.282295. Requiring singleton status in the original web gives the same result. This is a single illustration, not a population p-value or replicated regional matching effect.

## Appendix M10. Other source-readiness and excluded claims

Independent global bee local comparison candidates did not meet support and measurement-definition gates. The separately specified reported-mean sensitivity yielded 15 networks from seven source groups, gain 0.034397 [−0.032428, 0.092869]; original direct-method screen had no eligible species means under its strict text rules. Source-level primary-method review gives a limited alternative estimate, not independent global replication. A spatial network inventory of 42 EMLN candidates yielded only one study with strict qualifying two-sided turnover pairs; no macro-scale confirmation. Two distinct geographic feasibility checks must not be confused with the supported all-site morphology endpoint. An external-only EuPPollNet hypothetical all-bee removal analysis retained 47 island and 125 continental network-site-year units, but had zero exact same-plant within-study-year matches between land classes; no matched island effect was estimated. This link-removal analysis is archived, not an empirical result of the selected morphology manuscript. In a subsequent counts-only inter-island morphology census using the parent carrier definitions, validation retained 157 island study-year-coordinate networks before trait screening and 75 eligible measured-bee networks, but zero exact same-plant within-study-year cross-island pairs even before trait filtering. Discovery had 35 two-sided-exclusive candidate records, 19 plants and one linked source group, below support. No trait-distance estimates or null draws were computed for this island census. These eligibility failures establish neither an absence of island effects nor an island-specific replacement mechanism. The Izu 2024 Figshare source (10.6084/m9.figshare.25025000.v1) was acquired and verified, but its four tables contain derived metrics, not linked raw visitor rosters and individual mouthpart measurements. The earlier Izu Dryad data DOI 10.5061/dryad.pm29d was inaccessible (HTTP 403); no alternative unauthorised route was used. None contributes a newly fitted island effect or reproductive confirmation. Other guilds and floral symmetry results cannot be combined into a generic channel-loss conclusion.

## Appendix M11. Reproducibility, source pins and evidence scope

The exact analysis scripts and derived ledgers are retained for an appropriately anonymised reproducibility archive. Permanent review access and full author approval remain pending. Primary inputs use the published versions listed in the article. The Zurich EnviDat ZIP SHA256 is b1ea0dc54d0c6e33bfacb44d7285377ec3e113807cc945fc2dfbfcc3e534bcc9; hummingbird v2 network ZIP SHA256 is 18a7a5e42d0dfe0a32858bdd4569d7bb3b66b0567249f8ec51aa565584a55622; bill trait CSV SHA256 is f9137be677f9496ca68c27b625ad310eda02da1ccb43aadba7107e674378ebdc. Hummingbird metadata and plant trait files are also pinned. Six newer biological result sets (bird local, capacity, orientation; Zurich joint, allometry, reproduction) were rerun and matched their archived numerical results within a relative/absolute tolerance of 10⁻¹⁰ times max(1, absolute values). Six empirical output ZIPs and one editorial archive were independently downloaded and matched their recorded SHA256 digests. This does not certify all older European artifact bytes, independent data collection or source-level permissions. The main figures summarise the reciprocal analysis, matched contexts, genus sensitivity and loss calculations. Earlier comparisons appear in Figures M4–M6 and R9. No confidential contributor data, unpublished flora or raw third-party biological observations are provided in this document. The registered empirical-source dataset licences include CC BY 4.0 and the CC0 Grass archive; final source-specific attribution and any underlying restrictions must be checked before release.

## Appendix M12. Trait partition, alignment and a constructed counterexample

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

with |G| <= sqrt(H_1 H_2). It is a signed inner product of contrasts, not a normalized stability score. Positive G can reflect strong separation at each site and/or alignment of those contrasts. H_s is for the selected quartet, not the whole-web B. The whole-web B averages pairwise H with specific link weights. For informative quartets define C=G/sqrt(H1 H2), so G=sqrt(H1 H2)C. The normalized orientation diagnostic in Appendix M3 evaluates the equal-study mean C separately from G; the product of mean C and mean magnitude need not equal mean G. At zero separation C is undefined. This diagnostic was registered after the original reciprocal result, with its original source and rosters.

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

The registered European primary is positive mean L−S on all original annual quartets, including zero separation, with the same hierarchical weighting, 9,999 group and crossed-weight draws, support rules and deletion checks as M3. All parent row gains and aggregate estimates replayed. The Zurich joint case uses identical 329 measured quartets, source pins, fixed plant pairs and original weights; accounting only, no new inferential primary.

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

## Appendix M13. Additional sensitivity analyses

Transport and broader trait conservation were not established. Restricting validation to focal plant genera absent from the eligible discovery comparisons gave a gain of 0.092491 [−0.058961, 0.251585] on 4,936 comparisons; additionally excluding discovery-linked groups gave 0.060401 [−0.099869, 0.268701] on 4,342. A separate discovery-based held-study-out prediction of relative visitor ITD, using other studies' records of the same plant, reduced squared error by 0.031788 [−0.092287, 0.163409] (209 held-out plant–study–year cells); it met support but not the effect criterion. On 644 common-carrier discovery comparisons, joint standardized ITD, hair length and hair density half-energy gain was 0.098272 [−0.071285, 0.259573], failing the registered effect criterion. The discovery same-recorded-month ITD comparison also failed support (nine studies, below ten) and effect criteria (374 comparisons; gain 0.069004 [−0.092841, 0.210492]). These distinct endpoints do not invalidate the supported annual ITD result, but preclude claims of generalization to novel plant genera, portable prediction, multivariate distribution conservation or fully resolved phenology.

The separately published Zurich garden data (Reji Chacko et al., 2025) contain measured ITD and proboscis length. Joint morphology and cross-fitted mouthpart residuals are compared on 329 reciprocal quartets involving three fixed plant-pair types and 22 gardens; held-garden-out reproductive prediction is evaluated separately. The natural-community measured-trait cases use South African data (Grass et al., 2014) and the Argentine EMLN26 records with the Villavicencio trait source associated with Peralta et al. (2020). The 70-network hummingbird bill-length benchmark uses the Vollstädt et al. (2025) compilation, which overlaps Dalsgaard et al. (2021). These are distinct estimands and are not pooled as independent replications. A hummingbird genus-conditioned extension could not reacquire the pinned source files and is unestimated. Hummingbird morphology is not a formal bird–bee contrast or a manipulated positive control. Further methods, results and failed support gates are reported in Supporting Information, Parts M and R.

In the reciprocal quartet test of Bombus membership, mixed-status probability was 0.259 under same-plant and 0.361 under exchanged matching (gain 0.102360 [0.069558, 0.135684], 28.4% relative reduction; 12/14 groups positive, two tied). Discovery included zero, and discovery-linked exclusion retained 0.094 [0.066, 0.136]. Where a plant had a Bombus record at only one of two sites, rarefied nearest non-Bombus size coverage worsened by 0.065 [0.033, 0.107] at the site without its record (2,072 comparisons). Balancing the candidate richness of focal and other-flower lists gave a focal-minus-background widening of 0.052 [0.008, 0.111] (1,982 comparisons). These findings distinguish plant-associated representation from recorded candidate availability. They do not demonstrate extinction or actual replacement.

On a distinct climate-complete subset of 2,430 local records, the differential between normalized size concentration and occupied-temperature concentration was 0.157 [0.072, 0.242]. A nested genus-by-coverage allocation reference reproduced 98.3% arithmetically; the residual was uncertain. A broader occurrence/trait intersection of 770 bee species in six families gave stronger genus coherence of size than thermal distributions (normalized within-genus 0.508 versus 0.830, permutation P = .0001). These source-linked comparisons show that morphology and recorded climate space are different axes of taxonomic organization, not evidence for actual response independence or future resilience.

The Zurich case provided a distinct measured morphology extension: same-plant versus exchanged joint morphology gain 1.269062 [1.125265, 1.410992] across 329 quartets, and cross-fitted mouthpart residual alignment remained positive. The held-garden-out reproductive mismatch predictors did not improve the reference prediction for the three estimable plant outcomes. Under the same conditional cross-exclusive measured-taxon distance protocol, the South African natural-community case (207 comparisons, 18 plants, 15 sites) yielded gains of +0.199314 for log2 mouthpart length, +0.005251 for log2 body length and +0.102282 for their equal-axis mean. The descriptive positive joint gain thus mainly reflects mouthpart length, with body-length gain near zero; no formal between-axis contrast was tested. The Argentine case (32 comparisons, 13 plants, four sites) yielded −0.442324, −0.161062 and −0.301693, respectively. These heterogeneous, single-campaign comparisons delimit generality rather than establish independent universal replication or a tested geographic difference. The reproductive result, the nonestimable NZ case, the temporal geometry and resource-supply diagnostics, and the incomplete bird-genus extension are retained as boundaries. None demonstrates compensatory pollination.

The initial discovery ITD effect criterion failed (665 comparisons, gain 0.056387 [−0.054194, 0.149528]); the post-outcome correction of the published female/worker definition restored 86 eligible species (1,668 to 1,754). The corrected discovery result was 0.110649 [0.024189, 0.191188] on 1,261 comparisons. Validation scope was fixed before its outcomes, not an independent external holdout. Main intervals resample study/source components and focal plant genera, not visitor genera or species; the post hoc visitor genus bootstrap is reported separately under Visitor genus sensitivity. The non-Bombus reconstructed-network primary met sample support but failed its effect criterion (12,593 comparisons, 0.025314 [−0.047939, 0.104960]); changed margins preclude causal removal inference. Novel focal genera, held-study-out prediction, three-axis joint half-energy and discovery month matching are unsupported, as reported in the main article. The measured South African body length gain (+0.005251) is near zero, mouthpart length gain is +0.199314, and equal-axis joint gain is +0.102282. No formal between-axis or between-region test was performed. These are previously archived outcomes, not newly estimated values.

# Part R. Recorded resource identities and geographic context

### Overview of the resource comparisons

The external-source geographic comparisons use two-species portfolios matched on recorded geographic breadth and morphological distance. Bee occurrences (Leclercq et al., 2023) and the distinct native-plant occurrence/trait frame (Araujo et al., 2026; Govaerts, 2026) are analyzed separately. The mixed-minus-congeneric geographic coverage difference is partitioned exactly into marginal-record and covariance terms. Geographic coverage alone leaves resource identities unspecified.

In the European resource analysis four fixed rules select two distinct candidate bees within exact focal-degree strata: uniform, morphology, individual training repertoire similarity, and joint training union. Training excludes focal and, for donor evaluation, donor provenance components. Ties are averaged. Local coverage is the proportion of an anchor's focal plant set F covered by either candidate's focal recorded links. Eligible donor webs belong to another provenance component and a nonadjacent 500-km block, lack an anchor record and contain at least two shared plant identities. Donor coverage uses U, the subset of F also recorded in the donor. Candidate nonrecording is not verified absence. The geographic-mask analysis projects focal links onto recorded geographic occurrences and differs from actual recorded donor links. We retain the eight archived sensitivity configurations (validation/strict, family-count matching or geographic-margin matching as specified in each design, and equal-anchor/inverse recurrence weighting). Deletion ranges quantify leverage within fixed comparisons; they are not confidence intervals.

For the remote union R, we distinguish candidate-any recording A, conditional coverage R/A, projection-only and donor-only links, exactly-one and dual-candidate coverage, and summed individual target incidences T. With duplicate coverage D, R = T−D. These exact partitions do not identify causes. Separate all-bee controls fix candidate-record vectors, training hits, donor degrees or realized target hits; the latter have limited identifying variation. Their cohorts and individual scoring differ from the primary morphology comparison. Recurrent-pair differential resource-use persistence was assessed with a prespecified information gate. All these controls remain secondary rather than alternative primary results.

The separate geographic portfolio comparison found greater recorded regional coverage for mixed-genus than congeneric portfolios at matched morphological distance and recorded breadth: bees 64.69% versus 56.14% (+8.55 points across 34 focal blocks). The arithmetic difference comprised pair-marginal +5.39 and covariance +3.16 points. Native plants in a separate source frame showed +4.09 points across 31 regions (+2.89 marginal; +1.20 covariance). Geographic masking failed its prespecified transfer support gates. These comparisons concern records in regions, not shared resources.

When actual recorded resource identities were the target, a fixed two-candidate joint-repertoire selector did not improve held-out local coverage: 43.92% versus 46.21% under morphology selection across 595 webs and 142 anchors (−2.29 points). In the 571-web geographic-mask comparison the joint rule increased candidate-any recording by +5.46 points but masked resource coverage by −0.47 points, with deletion ranges spanning zero. On an eligible remote cohort (464 focal webs, 448 donor webs, 93 anchors), focal F coverage was 39.27% versus 41.23% (−1.95 points); recorded-donor U coverage was 23.99% versus 17.95% (+6.04 points). All eight overlapping sensitivity configurations retained both directions, but 5,681 of 7,169 screened anchor rows lacked eligible remote opportunities. Local and donor denominators differ. This is a conditional outcome-ranking contrast, not an isolated effect of spatial scale (Fig. R9).

The joint rule had +15.48 points more any-candidate donor recording; pooled arithmetic accounting assigned +4.92 points of the remote contrast to that record term and +1.12 to conditional coverage. The union gain also comprised +4.97 points linked to exactly one candidate and +1.06 linked to both; summed individual target coverage increased by +7.10 percentage units (R = T−D), and pooled D/R rose from 7.24% to 9.84%. Greater recorded breadth therefore accompanied greater duplicate coverage, not reduced overlap at equal breadth. Donor-only links contributed +4.36 points within the total, not temporal rewiring. On a different all-bee cohort, fixing training hits and donor-record vectors yielded a small joint increment (+0.0824/+0.0981 points); further donor-degree matching gave near-zero estimates with ranges spanning zero. Fixed realized target hits left one varying donor-overlap stratum among 23,138 validation strata; fixing both-context hits left none. Strict panels failed support, and recurrent-pair persistence failed its prespecified 10% weighted informative-mass gate (6.29–7.78%). These information limitations prevent attribution of the observed ranking to a combination-specific mechanism; they are not biological null results.

A distinct measured-multitrait comparison in 598 webs (241 bees, 11,830 pairs) found a 1.38–1.39% held-out relative MSE improvement from ITD but no mean improvement from adding hair traits and their interactions; about 10.5–11.6% of weighted far-phenotype pairs had recorded resource overlap ≥.5. Thus similarity in one or more recorded morphological axes does not fully predict recorded partners. Contextual host-overlap and regional-flora associations, including failed strict support, remain secondary in the companion ledger.

## R1. Reading the sensitivity tables

V = validation scope; S = strict exclusion of discovery-linked provenance components. E = equal-anchor weighting; I = inverse-anchor-recurrence weighting normalized within a focal web. All displayed differences are joint niche minus morphology, in percentage points (pp), unless stated otherwise. The source CSV preserves unrounded values and all three contrasts. Positive means higher recorded coverage for joint selection.

In Analysis-059 and Analysis-060, matching fixes the number of candidates sharing the anchor family (0, 1 or 2). In Analysis-061, matching instead fixes each candidate’s donor record count jointly with local degree. Eight configurations within an analysis are sensitivities of overlapping records, not independent replications. Deletion ranges are fixed-comparison sensitivities, not confidence intervals. Resource fractions count covered plant identities, not numbers of distinct bee–plant edges or visits.

The local resource denominator is F, the anchor’s complete recorded focal plant set. In Analysis-060, donor resource denominator U is the subset of F also recorded in the eligible donor web. Candidate-any recording has a donor-comparison denominator. These endpoints do not isolate the causal effect of scale.

## Table R1. Analysis-059: all eight local coverage configurations

| Scope | Family count match | Weight | Webs | Uniform % | Morphology % | Individual % | Joint % | Difference pp | Provenance deletion pp |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| validation | off | E | 595 | 42.3543 | 46.2066 | 45.6146 | 43.9162 | -2.2904 | -2.5115 to -1.9310 |
| validation | off | I | 595 | 43.6046 | 47.5300 | 47.6520 | 45.3997 | -2.1302 | -2.4002 to -1.7163 |
| validation | on | E | 592 | 41.0083 | 42.8733 | 42.0812 | 41.4444 | -1.4288 | -1.5925 to -1.0939 |
| validation | on | I | 592 | 42.2734 | 44.6765 | 44.4163 | 43.7073 | -0.9692 | -1.2568 to -0.5008 |
| strict | off | E | 432 | 42.1841 | 46.1538 | 45.3962 | 43.8018 | -2.3520 | -2.6220 to -1.8649 |
| strict | off | I | 432 | 43.0262 | 46.7049 | 46.8912 | 45.3191 | -1.3858 | -1.7707 to -0.8596 |
| strict | on | E | 430 | 40.9078 | 42.8501 | 41.6966 | 41.3929 | -1.4573 | -1.6403 to -1.0603 |
| strict | on | I | 430 | 41.7456 | 44.0100 | 43.5818 | 43.2713 | -0.7387 | -1.1597 to -0.1916 |

The primary local superiority prediction is unsupported. All eight joint-minus-morphology point estimates and deletion ranges are negative. Individual-minus-morphology changes sign with weighting; the complete contrasts and their ranges remain in the long-form CSV. Figure R4 displays all three saved contrasts.

## Table R2. Analysis-061: all eight geographic-mask configurations

| Scope | Geographic margin match | Weight | Webs | Local pp | Candidate any pp | Resource mask pp | Provenance deletion pp | Block deletion pp |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| validation | off | E | 571 | -1.8958 | +5.4615 | -0.4696 | -0.7038 to +0.3413 | -1.9348 to +0.2702 |
| validation | off | I | 571 | -2.4183 | +3.9550 | -1.2473 | -1.5322 to -0.3817 | -3.1488 to -0.3031 |
| validation | on | E | 519 | -0.5754 | +0.0169 | -0.6469 | -0.8474 to -0.2570 | -0.8310 to -0.2399 |
| validation | on | I | 519 | -0.6519 | +0.0110 | -0.7139 | -1.0240 to -0.3369 | -0.9487 to -0.3143 |
| strict | off | E | 412 | -1.4731 | +5.5399 | -0.3698 | -0.6265 to +0.7043 | -1.4573 to +0.7877 |
| strict | off | I | 412 | -1.4449 | +3.8329 | -0.8163 | -1.2317 to +0.2985 | -2.4193 to +0.5276 |
| strict | on | E | 374 | -0.7556 | +0.0047 | -0.8197 | -1.0680 to -0.2950 | -1.0797 to -0.2723 |
| strict | on | I | 374 | -0.4758 | +0.0085 | -0.6144 | -0.9988 to -0.2571 | -0.8964 to -0.2368 |

The unmatched equal-anchor primary mask contrast has both deletion ranges crossing zero. Every masked point estimate is negative, but not every deletion range is negative. The four exact-margin-matched configurations retain negative ranges. Figure R5 preserves this distinction.

## Table R3. Analysis-060: all eight remote-link configurations

| Scope | Family count match | Weight | Focal F pp | Donor links U pp | Absent from mask pp | Mask pp | Mask-only pp | Focal provenance deletion pp | Focal block deletion pp |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| validation | off | E | -1.9531 | +6.0364 | +4.3558 | +3.4840 | +1.8035 | +5.4468 to +6.6429 | +4.5037 to +6.5617 |
| validation | off | I | -1.5876 | +6.3572 | +4.4369 | +3.8997 | +1.9794 | +5.7684 to +6.8686 | +4.5048 to +6.9307 |
| validation | on | E | -1.0374 | +5.1638 | +4.2283 | +2.8567 | +1.9211 | +4.4649 to +5.7587 | +4.2598 to +6.2209 |
| validation | on | I | -0.7574 | +5.4297 | +4.3680 | +2.9552 | +1.8934 | +4.7105 to +6.0028 | +4.2525 to +6.5969 |
| strict | off | E | -1.8191 | +5.8957 | +4.7447 | +3.7056 | +2.5546 | +4.9984 to +6.4732 | +4.2905 to +6.9041 |
| strict | off | I | -1.4882 | +5.9312 | +4.7723 | +3.7084 | +2.5495 | +4.9597 to +6.5017 | +4.0828 to +6.9330 |
| strict | on | E | -1.1299 | +6.1873 | +5.1843 | +3.1505 | +2.1475 | +5.1499 to +6.8088 | +5.3122 to +7.4295 |
| strict | on | I | -0.7481 | +6.2273 | +5.2263 | +3.1482 | +2.1472 | +5.1722 to +6.7478 | +5.2035 to +7.5215 |

All eight local point estimates and both deletion ranges are negative. All eight recorded-donor and absent-from-mask estimates and both deletion ranges are positive. These sensitivity ranges are not p-values or confidence intervals. Figure R3 displays all eight configurations. The primary block upper bound rounds to +6.5617 pp in the archived JSON; the earlier narrative recorded +6.5618. All figures and tables in this revision use the JSON.

### Table R3b. Support for the remote configurations

| Scope | Family count match | Focal webs | Donor webs | Anchors | Genera | Focal groups | Donor groups | Focal blocks | Donor blocks | Web-anchor units | Anchor-donor-group units |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| validation | off | 464 | 448 | 93 | 23 | 14 | 14 | 16 | 16 | 1473 | 2811 |
| validation | on | 457 | 447 | 93 | 23 | 14 | 14 | 16 | 16 | 1452 | 2768 |
| strict | off | 343 | 347 | 80 | 21 | 13 | 13 | 16 | 16 | 1087 | 1979 |
| strict | on | 336 | 346 | 80 | 21 | 13 | 13 | 16 | 16 | 1070 | 1948 |

Support counts are shared by E and I within each scope/matching pair. Repeated anchors, portfolios and donor groups are not independent observational replicates. The primary eligibility flow reports 7,169 candidate anchor rows, of which 5,681 lacked eligible donor opportunities. The final supported comparisons include 1,473 web-anchor units after additional profile/stratum conditions. Do not present those 1,473 as all candidate anchor rows with donors.

## R2. Set accounting and pooled record-occurrence accounting

The unrounded identity is R = M + N − M_only. For the primary between-rule contrast, +6.0364 ≈ +3.4840 +4.3558 −1.8035 pp; each printed term is rounded independently. Therefore the +4.36-point absent-from-projection term is included in the +6.04-point total, and the additional donor-record contrast over the projection is +2.55 pp.

The following is the already archived pooled factorization R = A(R/A), with the symmetric contrast decomposition. A denotes at least one candidate record anywhere in a donor network, not ecological availability measured independently of observation. R/A is a ratio of pooled summaries, not an equal-roster causal or conditional experiment. The terms must not be described as causal mediation.

| Scope | Family count match | Weight | Morphology pooled R/A % | Joint pooled R/A % | Candidate-record term pp | Conditional-coverage term pp |
| --- | --- | --- | --- | --- | --- | --- |
| validation | off | E | 30.9519 | 32.6485 | +4.9211 | +1.1153 |
| validation | off | I | 30.7389 | 32.8267 | +4.9538 | +1.4034 |
| validation | on | E | 29.4489 | 30.5948 | +4.4897 | +0.6741 |
| validation | on | I | 29.5887 | 31.1556 | +4.4823 | +0.9474 |
| strict | off | E | 33.2087 | 35.2001 | +4.6127 | +1.2830 |
| strict | off | I | 32.7418 | 34.8328 | +4.5448 | +1.3864 |
| strict | on | E | 31.0752 | 33.8912 | +4.5371 | +1.6502 |
| strict | on | I | 30.9772 | 33.8003 | +4.5204 | +1.7069 |

## R3. File-level evidence ledger

The exact receipts, source SHA-256 values, Git blob identities, run/job IDs and execution heads are recorded in figures/source_manifest.json. The full 2,080-row plotting export includes 736 selection-rule means, 456 contrasts and 888 deletion-range records across 24 configurations. Trait-distance metrics retain their original RMS units; they are not converted to percentage points.

| Evidence | Saved successful run | Receipt head | Role |
| --- | --- | --- | --- |
| Analysis-059 | Execution-093 | Revision-075 | Local resource evaluation |
| Analysis-061 | Execution-094 | Revision-076 | Geographic masking |
| Analysis-060 | Execution-095 | Revision-077 | Recorded donor links |
| AG exact plant covariance | Execution-096 | Revision-078 | Regional native-plant context |

Analysis-060 execution head Revision-079 differs from its later receipt/documentation head. Text source bytes were verified against Git blobs. Artifact ZIP hashes are job-reported only; no independent ZIP-byte validation is asserted.

## R4. Detailed inherited methods

The following methods are carried from v0.16 and describe the separate geographic, repeated-window and common-web endpoints. Their numerical estimates were not rerun for v0.18. New resource-portfolio methods are in the main manuscript; the archived protocols are included in the source snapshot.


### Replication statement

This observational analysis has no imposed loss treatment. The comparisons are conditional candidate allocations in documented regional species pools, with equal weights at the focal-region level. The counts below describe supported observational units, not independent experiments. Taxa, donors and original source records recur among focal regions, and the two datasets do not constitute independent tests of a common cross-taxon effect size.

| Scale of inference | Scale of comparison (factor) | Number of supported units |
|---|---|---|
| Regional bee candidate coverage | Fixed morphology/range-matched target and candidate allocation across donor blocks | 35 focal blocks; 10,054 single-backup target-pair rows; 34 blocks and 447 focal-target rows for fixed pairs |
| Regional native plant candidate coverage | Same conditional contrast within the native-region frame | 173 focal regions; 22,437 single-backup target-pair rows; 31 regions and 324 focal-target rows for fixed pairs |
| Retrospective pair covariance at equal realized rates | Common anchor and exact conditional donor-record counts | 22 bee blocks, 214 focal-target rows; plant support fails (28/30 regions) |
| Morphology specificity | Same-target near/far four-way strata | 17 bee blocks, 1,509 target-pair rows; plant support fails (19/30 regions) |
| Masked-region transfer | Training-only matching within five fixed record folds | Neither frame passes unique-focal support (4/12 bee blocks, 17/30 plant regions); no effect estimated |
| Receiver-specific floral link coverage | Native focal-plant nonrecording and matched plants used by the same bee species in the focal region | 3,747 parent pairs; zero supported focal regions in both source-label panels; no effect estimated |
| Local other-flower complementarity and conditional accounting | Plant-study cells, all admitted unordered bee pairs | 218 cells, 109 plants, 176 bees, 13 provenance groups, 2,023 distinct pairs; 180 cells in 12 groups have changing pair overlaps under row-margin reference |
| Reciprocal local plant-carrier analysis | Bee-study cells, all admitted unordered plant pairs | 128 cells, 41/50 required focal bee species, 89 plants, 10 groups, 1,158 pairs; no estimate |


### Source frames and morphological proxies

For bees, join the original EuPollTrait trait archive (Zenodo record 18032357; SHA-256 and member digests in the receipt) to the published European 25-km occurrence matrix (Leclercq et al., Dryad DOI 10.5061/dryad.5tb2rbp8n, version 4, version ID 229629). The selected source intersection contains 770 species across six families, based on exact species names, corrected intertegular distance and the inherited geographic/climate-data support conditions. Use cells recording at least 20 covered species and 500-km projected blocks containing at least ten eligible cells. The admitted frame comprises 5,068 cells and 35 blocks. For geographic analyses pool the species recorded in the admitted cells of each block. This is a record-based union, not a complete local community or a detection-adjusted occupancy model.

For plants, use the previously frozen maximum corolla-tube-length extraction from the NHM botanical-description dataset (Araujo et al. 2026, https://doi.org/10.5519/p3dm31kc), which contains automatically extracted text descriptions rather than new individual-level measurements, and WCVP v16 native region lists (Govaerts 2026, 4 June 2026, DOI 10.34885/egs6-cp24). The official catalogue archive and SFTP archive are byte-identical to the used SHA-256. The original numeric tube source contains 11,252 species; the prior trait-state checkpoint replays 10,685 accepted matched species. There are 318 trait-documented native TDWG level-3 regional pools with at least 20 eligible taxa. A separate candidate sensitivity uses documented direct flower associations from the Noori et al. GloBI source (DOI 10.5281/zenodo.18303036), requiring associations outside the entire focal-and-donor set for the fixed-portfolio analysis. These are native-range candidates and source-documented associations, not measured local flower availability or successful pollination. The two study frames differ in coverage, geography, traits and recording process; do not pool effects or test a cross-side difference with the available design. Full source attribution/licence review remains a submission prerequisite.

Both morphological variables are transformed to global empirical percentile ranks within their original carrier universes, preserving ties. “Morphology-close” means an absolute percentile-rank difference no greater than 0.10, further stratified in fixed 0.025-width bands. A single-axis proxy cannot establish interchangeable ecological performance.

### Geographic comparison and single-candidate analysis

Retain directional geographic pairs with at least 20 documented taxa per pool, 25–75% focal-pool species overlap and at least five shared and five focal-exclusive taxa. Use nonadjacent bee blocks; retain the different native TDWG geometry for plants. At least five eligible donors per focal are required; use at most 12 by deterministic hash independently of trait values. Require at least five exclusive species on both sides for the inherited continuous-support cohort (415 bee pairs; 3,747 native plant pairs).

For a target documented in focal A but not in donor B, select up to 32 targets per pair by the fixed hash. Candidate species are drawn from A, excluding the target, within the morphological distance bands. Compare uniform congeneric and other-genus candidate record probabilities within strata matched exactly on number of documented regions outside A and B and on rank-distance band. Average strata within target, targets within pair, donors within focal, and focal units equally. Use fixed support gates of five matched targets per pair, five eligible donors per focal, and at least 12 bee or 30 plant focal units. These comparisons condition on geographic nonrecording, not experimentally imposed loss.

### Fixed two-candidate portfolios and exact decomposition

Retain the same geographic donor sets. Hash-select at most 32 focal targets documented as absent from the source record in at least five donor regions. Candidates are fixed across scored donors; match morphology and documented region counts **excluding all scored donors and the focal region**. Require at least two congeneric and one other-genus candidate per matched stratum. Compare a uniform unordered pair of distinct congeners against a uniform congeneric–other-genus pair, at equal candidate number. The endpoint is at least one candidate recorded in a target-nonrecorded donor. Average donors, strata, targets and focal units as implemented in the pinned code. Require at least five matched targets per focal and the same 12/30 focal gates.

For candidate i, let X_i(d)=1 when i is not recorded in donor d (conditional on target nonrecording), and q_i=E_d X_i(d). For a fixed pair, coverage is

    C_ij = 1 - q_i q_j - Cov_d(X_i, X_j).

Let S denote the congeneric candidate set and O the other-genus candidate set. Write E_ss for uniform distinct pairs from S, and E_so for uniform mixed pairs from S and O. The coverage contrast is exactly

    C_so - C_ss = (E_ss[q_i q_j] - E_so[q_i q_j])
                + (E_ss[Cov(X_i,X_j)] - E_so[Cov(X_i,X_j)]).

For n congeners, E_ss[q_i q_j] = ((sum q_i)^2 - sum q_i^2)/(n(n-1)). Replacing this by mean(q_i)^2 would inflate the marginal contribution by Var(q_i)/(n-1), and understate the covariance contrast by the same amount. Thus we report the exact pair-product baseline rather than the earlier aggregated marginal approximation. This is an arithmetic identity, not a new general probability theorem, and the covariance refers to the fixed recorded geographical donor set.

For a stricter retrospective diagnostic, fix the same congeneric anchor in both portfolios, and match the second candidates on the identical realized count of target-nonrecorded donors in which they are not recorded, inside the existing trait and outside-range strata. Exclude the anchor from the second congeneric candidates. The two portfolios then have identical pair marginals. Report the resulting coverage contrast on its own supported cohort; it is outcome-conditioned and is not a prospective candidate-selection algorithm.

### Falsification and inference limits

A post-result negative control contrasts the near band (rank gap ≤0.10) with a farther band (0.10–0.20), matching near/far relative sub-bands and outside-range count across all four genus-by-distance groups on the same target. Preserve failed support gates. Earlier coarse-class/continuous distribution and hypothetical independent/genus-correlated loss analyses supply context, not independent tests of portfolio coverage. All empirical contrasts are exploratory descriptive averages; leave-one-focal ranges assess leverage, not confidence intervals. Pairs and focal regions share taxa and geographic sources, so do not interpret repeated targets as independent observations or attach naive p-values. No parameter or support threshold is relaxed to obtain a positive effect.

### Region-record masking diagnostic

We partitioned the original eligible 35 bee blocks and 318 native plant regions into five balanced folds using a fixed hash of region identifiers. Candidate fitting used only training regions, including exact training documented breadth, morphology-distance bands and training conditional nonrecording counts. Unlike the retrospective main analysis, held-out records were not used for matching; original full-source eligibility and trait ranks nevertheless remained fixed. Candidates were scored on allowable held-out donors where the target was not recorded. We required at least five matched targets per focal-fold, 12 bee or 30 plant unique focal units, and at least three folds with five or more retained focal units. This is internal record masking, not geographically independent external validation. No support threshold was relaxed.

### Cross-scale visitor complementarity and conditional-reference accounting

We used the frozen EuPPollNet v1.3.0 accepted-name network scope and EuPollTrait corrected ITD, linked to the 770-species regional Leclercq frame. For plant-study cells, scored windows were eligible site-years with at least one ITD-covered bee visit to the plant, including windows without a geography-covered visitor. Require at least four windows, 80% geographic coverage of the original roster, and three variable carrier species recorded at least twice and fewer than all windows. Each distinct pair's standardized complementarity is negative binary Pearson correlation. The common-background frame additionally requires each carrier's nonconstant record status on any other plant in the same windows; focal links are excluded from this predictor. Regress focal complementarity on broad and other-plant complementarity, sorted individual margins with quadratic and product terms, global ITD-rank gap and midpoint with quadratic terms, genus and family, using within-cell centered weighted least squares (equal provenance components, studies within component, plants within study, pairs within cell). Repeat inverse pair recurrence weighting within cells and exclusion of discovery-linked components. Gates: at least ten components, 50 plants, 20 visitor genera, 60 cells, 100 unique pairs. Leave-component ranges are sensitivity ranges, not confidence intervals; centered held-out error uses held-out outcomes for cell centering and is not absolute prediction.

For the exact conditional reference, independently allocate each species' fixed focal-record counts uniformly within its own other-flower record-status strata. If p_i(w) is its within-stratum record probability, expected joint focal recording equals the average of p_i(w)p_j(w). Marginal record frequencies are invariant, allowing exact expected coverage and standardized complementarity. The richer sensitivity additionally conditions on the high/low median split of the number of other ITD-covered bees recorded on other flowers in that window, excluding the focal pair. Fit the identical design to observed, expected and observed-minus-expected complementarity; coefficient additivity follows from linear least squares. Record the fraction of pair rows with movable focal allocations. The references use observed outcome margins and same-window records; they are not independent prospective predictions or causal decompositions. Details and all failed source/support gates are in the analysis record (Evidence-013).

### Row-margin reference and reciprocal design

For the same focal-plant carrier matrices, a stronger reference randomly selects two rows, then uniformly reallocates discordant focal-link bits among columns having equal background status across the two rows, preserving row richness, column totals and species focal counts conditional on own other-flower status. Two chains starting from the observed matrix retain 128 draws each after max(128,32n) proposals and thinning max(8,2n) proposals for n windows. The symmetric transition has uniform stationary measure on its reachable class, not a certified globally uniform sample. Fixed gates require at least 60 cells, ten provenance groups with changing overlaps, at least 50% variable-pair weight, and chain differences no greater than 0.025 in the local coefficient and 0.005 in aggregate coverage. However, uniform pair mean coverage is exactly fixed by row richness: for k carriers and d_w recorded in window w it equals mean_w[1 − choose(k−d_w,2)/choose(k,2)]. Its equality is not a mixing diagnostic or ecological result; unequal pair weights need not preserve it. Report mobility and coefficient agreement with limitations.

The reciprocal AG analysis uses the same EuPPollNet source, metadata and continuous/reference framework with carriers and receivers transposed: focal bee-study cells, plant pairs with NHM tube data and the original 318-region native WCVP frame. Other-bee status excludes the focal bee. The fixed support gates are transposed, including at least 50 focal bee species. Different trait and geographic frames and comparison units preclude direct cross-side coefficient comparison or independent replication.

### Shared recorded partners on common induced local webs

After the repeated-window reciprocal support failures, we defined a distinct endpoint: local shared-partner overlap conditional on both carrier species being recorded in the same annual network. We reconstructed the pinned EuPollTrait/Leclercq bee frame and NHM/WCVP floral frame, restricted each original EuPPollNet site-year to species documented in both morphological and nonconstant geographic source frames, required at least five carriers per role and at least three unordered rank-close pairs (gap ≤0.10) per role. The same induced binary matrix is used in both directions. Sørensen overlap equals twice the shared recorded partners divided by the sum of recorded degrees; zero overlaps retained. Two deterministic fixed-degree Curveball chains per matrix, 64 retained draws each (20n burn, 2n thin proposals for n bee rows), preserve both margins, not globally certified mixing. Regress observed, reference and residual overlap on broad geographic complementarity, morphology rank gap/midpoint, genus/family, sorted geography margins and product, sorted recorded degree fractions and product, within-web centered and equally weighted over provenance groups, studies, years, sites, pairs. Recurrence downweight and discovery-linked exclusion are sensitivities. Require 30 sites, 10 groups, 50 carriers, 20 genera, 100 unique pairs in both roles, movable reference in 30 sites/10 groups, reference-chain geographic slope difference ≤0.025. Report descriptive deletion ranges, no preselected direction. This distinct co-recorded local-pair estimand does not estimate maintenance of focal visits across windows. The original geographic frames differ and local co-recording may induce selection. Full protocol: analysis record (Evidence-014).



## R5. Detailed inherited results, including unsupported tests

The following outcomes are preserved from v0.16. Positive, negative, sensitivity-dependent and unestimated results remain distinct. Earlier claims about lack of transfer refer to their own geography or repeated-window endpoints, not to the new Analysis-060 donor-link comparison.


### Geographic complementarity of single candidates

On the original matched single-candidate support, other-genus candidates had higher mean recorded occurrence than congeneric candidates: bees 46.71% versus 41.57% (+5.14 points; 35 focal blocks, 10,054 retained target-pair rows); native plants 35.09% versus 33.39% (+1.70 points; 173 regions, 22,437 rows); external host candidates 43.17% versus 38.00% (+5.17 points; 55 regions, 4,091 rows). The candidate and native supports differ, so the latter contrasts are not a direct test of association-mediated filtering.

### Two-candidate portfolio coverage

Table 1. Exact decomposition. Coverage columns are percentages; gain and components are percentage points. The underlying output values, not rounded table entries, satisfy the additive identity exactly.

| Source | Focal units | Retained focal-target rows | Same-genus coverage | Mixed coverage | Gain | Pair-marginal | Pair-covariance | Positive covariance focals |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Bee | 34 | 447 | 56.14 | 64.69 | 8.55 | 5.39 | 3.16 | 31/34 |
| Native plant | 31 | 324 | 27.73 | 31.82 | 4.09 | 2.89 | 1.20 | 25/31 |

Mixed portfolio coverage was higher in 33/34 bee and 27/31 plant focal units. The covariance contrast was positive in 31/34 and 25/31, respectively. Leave-one-focal ranges for that contrast were 2.90–3.30 and 0.85–1.31 points. The corresponding shares of total gain were 37.0% and 29.3%, arithmetic summaries rather than causal mediation estimates.

Exact realized-marginal matching retained 22 bee blocks and 214 focal-target rows. Mixed coverage was 54.67% versus 53.20% (+1.46 points), positive in 18/22 blocks; leave-focal range 1.25–1.88. Native plants retained only 28 regions (296 rows), below the registered 30-region gate. The fixed external host-candidate filter retained no eligible focal regions for the two-candidate endpoint. Neither is an estimated zero.

### Receiver-specific recorded-link bridge

To distinguish potential morphological backup from documented partner use, we retained the original 3,747 native plant pairs and selected focal plants with a direct record involving a named bee in A, outside the documented native list of B. The bee had to have a direct record in B. Candidates had recorded links to the same bee in A and matched morphology rank-distance band and outside-pair native geographic breadth. We recorded whether a candidate occurred in the native list of B and whether it had a direct link to the same bee there. A source-label exclusion removed donor labels already present for that bee in A; distinct labels are not necessarily independent studies. Both panels failed the pre-specified support gates; no contrast was estimated. Direct records would not by themselves demonstrate effective pollination. Full design and receipts are linked in the analysis record.

### Masked-region transfer lacked support

The masked bee analysis retained 4 unique focal blocks (5 focal-fold units; 26 target-fold rows), with no fold meeting the fold-level support requirement. Native plants retained 17 unique focal regions (59 focal-fold units; 564 target-fold rows), and all five folds met the fold-level requirement. Both failed the unique-focal gate (12 and 30, respectively), so no held-out effect was estimated (Figure R6C). This is insufficient support, not an estimate of zero. The plant host-candidate panel was not reopened. The retrospective positive coverage contrasts therefore remain conditional descriptions, not evidence of transfer to unobserved regions.

### Scope of the result

The morphology-specific four-way control in bees retained 17 blocks and 1,509 target-pair rows. The near and farther genus advantages were +0.26 and +5.89 points, respectively (difference −5.63 points); plant controls failed support. Thus the data do not establish special complementarity among close-morphology taxa beyond general taxonomic/geographic complementarity. Continuous trait geometry also did not establish universal convergence: the bee genus-only residual declined from 7.93% to 2.35% of the corresponding expected distance with geographic-breadth adjustment; native and candidate plant residuals were not consistently positive. The coarse-state overlap is therefore not evidence of realized ecological replacement.

### Geographic-to-host covariance transfer: unsupported positive prediction
A new exploratory macro test using the same EuPollTrait and regional Leclercq data and the EuPPollNet v1.3.0 interaction source linked standardized pair nonrecording complementarity across 35 geographic blocks to complementarity of actual focal-plant visit records across eligible site-years within a study. With morphology, genus/family, and both frames' marginal record probabilities adjusted in a weighted within-plant-study model, the primary validation cohort (13 provenance components, 296 plant-study cells, 129 plants, 209 bee species, 2,566 unique pairs/6,284 pair rows) had a geography coefficient of -0.02698, leave-component range -0.05546 to +0.02719. The geographic term reduced in-sample weighted squared error by only 0.0184%; mean held-out within-cell centered error increased from 0.131494 to 0.131887. Excluding discovery-linked components (11 groups) yielded -0.03274 with a range crossing zero and a similarly adverse held-out error difference. The discovery cohort failed support. Thus the positive transfer prediction was not supported; we do not infer zero association, nor a causal negative effect. Pair rows share species and surveys. These source frames overlap previous FD work, and centering held-out outcomes means the prediction concerns relative contrasts, not absolute prospective records. See design and verification (Evidence-013) and verified receipt (Evidence-015). The original geographic portfolio result remains a potential regional complementarity result, not realized interaction maintenance. The subsequent local-other-flower scale diagnostic and recurrence-weight sensitivity are reported below. Effective pollination remains unvalidated. 

### Same-window background complementarity relates to focal-plant visit complementarity
Within the common background support (13 provenance components, 218 plant-study cells, 109 plants, 176 bee taxa, 2,023 distinct pairs), we quantified each bee's documented visits to any other plant in the same site-year windows as focal plant visits. The full within-cell model included both broad geographic and local other-plant pair complementarity, marginal nonrecording probabilities of both species in each frame, morphology and taxonomy. The background coefficient was +0.25467 (leave-one-component range +0.16030 to +0.32037), while the broad coefficient was +0.01492 (range -0.12863 to +0.13873). On identical support, the background-only predictor set reduced held-out centered squared error from 0.158542 to 0.154115 (2.79%); the broad-only complementarity set increased it to 0.162065, and adding broad complementarity to the background set increased it to 0.157045. Downweighting recurrent pairs within cells yielded a background coefficient +0.29911 (all leave-component coefficients positive), while the broad coefficient remained deletion-sensitive. Excluding components linked to discovery yielded a background coefficient +0.25365 (range +0.15261 to +0.31654); the discovery panel failed support. The parent broad-only negative transfer result on 296 cells was not rescued by inverse recurrence weighting. This finding establishes a conditional cross-link association in the observed local interaction assemblage; it does not establish a causal spatial filter or actual availability. Both predictors and responses use contemporaneous surveys and focal-record-conditioned windows; shared recording intensity and environment could generate the association. Held-out centering is not absolute prospective prediction. The new local result uses the same source as earlier FD network work, so is not independent replication. Full verification and conditional-reference follow-up design (Evidence-013); aggregate receipt (Evidence-016). The exact conditional-reference accounting below separates the observed slope into a reference expectation and a signed residual. No claim about pollen deposition, temporal insurance or actual replacement.

### Conditional accounting distinguishes a local slope from overall coverage

The exact background-status reference reproduced +0.17187 of the observed +0.25467 local coefficient, leaving +0.08280 (leave-group range +0.01522 to +0.16354). Adding other-bee record richness reproduced +0.20057, leaving +0.05410 (range -0.01832 to +0.12489). The 67.5% and 78.8% fractions are arithmetic coefficient accounting, not causal mediation. Recurrence downweighting retained a +0.11510 residual in the richer reference (range +0.02571 to +0.16454); excluding discovery-linked components with original weights retained +0.05094 (range -0.02712 to +0.13114). The residual thus depends on the reference and weighting; it is not a robust general species-pair mechanism. Both vectors were movable for 88.8% of weighted pair rows in the status reference and 76.6% in the richer reference. On the same primary frame, observed pair visit coverage was 57.73%, below the status-only expectation (59.75%, difference -2.02 points) and the richer expectation (59.42%, difference -1.69 points). This average deficit can coexist with the positive association across pairs. See Figure R7 and the verified conditional receipt (Evidence-017). The discovery panel failed support. The following fixed-row-margin sensitivity has completed.

### Row-margin reference reproduces the local coefficient; reciprocal plant support fails

On the unchanged 218-cell common frame, 180 cells in 12 provenance groups had changing pair overlaps, representing 65.27% of weighted pair rows. The chain local-coefficient difference was 0.00561, within the fixed gate. The observed +0.25467 slope was reproduced by the row-margin reference (+0.28228), leaving -0.02761 (leave-group range -0.04955 to +0.04743). Recurrence downweighting yielded residual +0.01220 (-0.00426 to +0.05951). Excluding discovery-linked components yielded -0.03444 (-0.05640 to +0.04663), or +0.00641 (-0.01112 to +0.05676) with recurrence weighting. All four residual ranges cross zero. This weakens a claim of an extra pair-specific association beyond the specified record structure, not evidence of equivalence. Uniform pair mean coverage was unchanged by algebraic construction. Both finite chains start from the observations; global mixing and global uniformity remain unverified. See Figure R7 and verified row-margin receipt (Evidence-018).

The reciprocal floral test reproduced the original 11,252 numerical tube species, 10,685 trait-state joins and 318 native-region pools. The broad frame retained 139 cells, 42 focal bees, 93 plants, 1,233 unique pairs and ten provenance groups. The common frame retained 128 cells, 41 focal bees, 89 plants, 1,158 pairs and ten groups, below the fixed 50-receiver threshold. Discovery-linked exclusion also failed the group threshold (nine groups); discovery support failed. No reciprocal coefficient was estimated. These support failures do not establish an animal–plant biological asymmetry. See AG verified receipt (Evidence-019). The positive plant-side regional coverage estimates remain unchanged.

### Shared-partner overlap associations depend on carrier support and geographic definition

On 226 jointly admitted site-year webs (21 studies, 11 provenance components), 1,695 distinct bee pairs (281 carriers) and 631 plant pairs (151 carriers) were scored. Observed geographic complementarity slopes were -0.11943 for bee overlap and +0.20000 for plant overlap. The fixed-degree reference slopes were -0.00728 and +0.02440, leaving residual slopes -0.11215 (leave-component range -0.13838 to -0.08606) and +0.17560 (+0.12052 to +0.23720), respectively. Recurrence downweighting retained -0.10994 and +0.17416; discovery-linked exclusion (181 webs, ten groups) retained -0.10512 and +0.16556. All deletion ranges retained their respective directions. Both reference chains started from the observed web; aggregate coefficient agreement passed the fixed gate, not proof of global mixing. Discovery lacked support (14 webs, four groups). Verified aggregate receipt (Evidence-020). This is an exploratory same-web contrast, not the failed reciprocal repeated-window test. No direct coefficient-difference inference is justified: geographic sources, spatial grain, trait proxy and carrier cohorts differ. The common-grain other-provenance record diagnostic failed fixed support (30 webs, four provenance groups, 48 plant carriers; strict exclusion zero webs); no coefficient was estimated. This establishes neither persistence nor loss of the opposite directions. Alignment to 24 common TDWG regions retained 83 webs/10 provenance components (1,009 bee pairs, 258 plant pairs). On these same pair rows, the original-grain equal-pair residual slopes were -0.22675 (bee) and -0.02514 (plant); aligned-grain slopes were -0.07918 and +0.01080, respectively. Plant deletion ranges span zero under both grains, whereas bee deletion ranges remain negative. Recurrence-weighted plant estimates were negative under both grains (-0.11702, -0.06344). Excluding discovery-linked components retained only nine groups/62 webs, failing the unchanged gate. Thus the original opposite directions do not generalize to the common-support cohort; much of the discrepancy precedes geographic alignment. The bee association is directionally persistent on aligned support but attenuated. Different record processes remain and neither grain nor support selection is independently causal. Aligned-geography receipt (Evidence-021).

A separate bee-only buffered climate diagnostic on 224 webs/11 groups yielded equal-pair geographic residual slopes -0.10097 before and -0.06145 after adding temperature and precipitation distribution distances; the precipitation distance slope was negative in every supported deletion fit. Yet held-out component prediction worsened, and the strict recurrence-weighted chain gate failed. This is descriptive covariation, not transferable climatic explanation or causal mediation. Climate diagnostic (Evidence-022).



## R6. Retained temporal and measured-source diagnostics

These source-specific diagnostics are separate from the resource-portfolio estimand. Their support failures or adverse results are retained; none is counted as a successful functional-compensation validation.

### Measured visitor case: temporal transfer not estimable

An exploratory leave-one-year-out analysis of the independently published Cantwell-Jones et al. (2025) Arctic bumblebee visitation study (Dryad v3, https://doi.org/10.5061/dryad.t76hdr8cg) reproduced the reported aggregate sample (1,150 captured foraging records, ten plant labels, eight bee labels, five years) after formatting-only plant-name normalization and the published four-trait completeness and minimum-20-observation species rules. This does not certify original row-level identity. The test selected pairs with a shared anchor, identical training-window record counts for second candidates, and matched training-derived caste-adjusted ITD distances. Only measured ITD, not estimated prementum, entered the new predictor. The same-plant visit-record windows were conditional on at least one observed visit, not complete flowering or effort-adjusted availability. No plant met the predeclared training-stratum minimum in any of the five held-out-year folds; thus no temporal coverage contrast was estimated. Hiraiwa & Ushimaru's public 2017 and 2024 tables contain functional-group and species summaries and pollen receipt but do not establish the original species-pair interaction matrix and site crosswalk necessary for the intended joint analysis. These are source/support limitations, not zero biological effects. Neither measured case is used as confirmation of the macroecological coverage result. See source and case audit (Evidence-023) and verified temporal receipt (Evidence-024). Functional Ecology remains the first-choice journal by author preference, not an assertion that the present data establish its mechanistic functional endpoint. The original geographic primary results remain unchanged.

### Independent measured-source diagnostics: support boundaries
We also evaluated source readiness and two distinct exploratory measured-data diagnostics using Földesi et al. (2021; https://doi.org/10.1111/1365-2664.13798; Dryad v2, https://doi.org/10.5061/dryad.05qfttf1n) and Zhao et al. (2022; https://doi.org/10.1111/1365-2656.13614; Dryad v3, https://doi.org/10.5061/dryad.x3ffbg7kx). The released Földesi file contained 111 observations across 27 study labels, rather than the 127 observations from 28 studies reported in the article. We did not assume that study identifiers certified a common honeybee reference or covariance of sampling errors. Our new diagnostic compared the absolute differences of reported bias-corrected single-visit pollen-deposition log response ratios between an anchor and its nearest versus farthest other-genus candidate by body-length ratio, within exact study, location, plant, measurement approach and insect-order blocks. It retained 7 studies, 8 blocks and 25 anchors after exact species-name, valid-value and duplicate-key screens; the fixed study and block support minima were 10 each. No contrast was estimated. This is not a replay of the original meta-analysis, nor a test of actual equality of pollen deposition.

The Zhao study provided 4,461 recorded interactions over nine censuses in four elevational meadows, together with measured proboscis lengths, floral tube depths and census-level flower abundances. We compared congeneric and mixed-genus visitor pairs within plant, site and order in positive-flower-abundance censuses, matching the two individual record counts exactly, and matching fixed proboscis rank-distance and midpoint bands. Exact syntax and measured-carrier requirements retained 1,564 interaction rows. Only one plant-order unit contained matched pairs; no site met the minimum of five units. The fixed support requirements failed, so no visit-window coverage contrast was estimated. These are support failures, not observed zero effects. Neither analysis establishes realized pollination function or temporal compensation. Full designs, source hashes and support flows: measured source and case audit (Evidence-023); verified aggregate receipt (Evidence-025). No change to primary geographic figures or claims. Functional Ecology remains the chosen target but these data do not close the functional-performance validation gap.

### Independent functional-proxy case: Erica

In a separate source-specific diagnostic, the original Erica field-mark and floral trait tables yielded 21 admitted populations/10 literal sites/10 species under a fixed site-and-species exclusion design. Site-equal mean squared error for observed pollination/robbing marks was 0.02974 for the training mean, 0.03543 for corolla-length nearest species and 0.04009 after adding two receiver-specific visual contrasts. Both gains had negative leave-site ranges. These are adverse descriptive transfer results, not evidence of absent trait effects, measured pollen delivery or independent validation of the network portfolio estimand. See source protocol and verified outcome (Evidence-026). Preserve the fixed estimator without tuning.



## R7. Figure allocation in this manuscript

| Analysis or evidence | Figure placement | Interpretation |
| --- | --- | --- |
| Local and remote resource selection design | Figure R1 | Distinct F and U resource denominators |
| Geographic portfolio coverage | Figure R2 | Separate geographic comparison |
| Resource selection and geographic masking | Figure R9A–C | Four rules and matched sensitivity |
| Recorded donor links | Figure R9D and Figure R3 | Conditional ranking, not causal scale effect |
| Local sensitivity configurations | Figure R4 | All contrasts, including negative results |
| Geographic-mask configurations | Figure R5 | All contrasts and deletion ranges |
| Inherited geographic and local record controls | Figures R6–R7 | Adverse and nonestimable outcomes retained |
| Exactly-one and duplicate resource accounting | Figure R8 | Distinct coverage components |

Figure R9 summarises the resource comparisons across recording contexts.

## R8. Joint versus individual resource selection in the original remote-transfer comparisons

The joint-versus-individual contrast isolates a change in the selection objective within the original Analysis-060 comparisons. Both rules select two candidates from the same focal rosters and exact local-degree strata. The individual rule maximizes the mean training Sørensen similarity of the two candidates to the anchor; the joint rule maximizes coverage of the anchor's training plant repertoire by their union. Optional family matching fixes the number of candidates that share the anchor's family. The underlying source records, candidate budgets, training exclusions, donor selection and evaluation weights are unchanged.

Table R4 reports contrasts already contained in the successful Analysis-060 aggregate, reorganized in Analysis-062. These are additional contrasts from the same observations, rather than new experiments or independent validation. Across all eight specifications, joint selection had lower focal coverage and higher recorded remote coverage than individual selection. The primary remote difference was +2.25746 percentage points (pp), and all saved focal-provenance and focal-block deletion ranges for remote coverage remained positive. Focal coverage uses all locally recorded anchor plant identities, F, whereas remote coverage uses the subset U also recorded in the donor web. Consequently, their different signs describe a conditional ranking difference across recorded resource contexts; they do not estimate the effect of changing spatial scale on an otherwise identical outcome.

For descriptive accounting, let A denote the weighted fraction of donor comparisons in which at least one candidate is recorded, R the weighted remote resource coverage, and C=R/A. The pooled identity R=AC permits the symmetric difference decomposition ΔR=ΔA(C₁+C₀)/2+ΔC(A₁+A₀)/2. In the primary joint-versus-individual comparison, the occurrence-record term was +1.65496 pp and the conditional-coverage term +0.60251 pp. These arithmetic terms do not identify causal pathways or independent contributions; the conditional samples can differ. A measures documented candidate recording rather than true ecological availability.

**Table R4. Joint-minus-individual coverage contrasts and arithmetic accounting in all eight original Analysis-060 specifications.** E, equal-anchor weighting; I, inverse-anchor-recurrence weighting. All numeric entries are percentage points. The final two columns are fixed-comparison deletion sensitivity ranges, not confidence intervals. “Strict” excludes discovery-linked provenance components; family count refers to the number of candidates sharing the anchor family. Terms are rounded separately; the accounting identity is exact for the unrounded stored values.

| Scope | Family count fixed | Weight | Focal coverage | Remote coverage | Occurrence-record term | Conditional term | Focal-provenance deletion, remote | Focal-block deletion, remote |
|---|---|---|---:|---:|---:|---:|---|---|
| Validation | No | E | -1.57096 | +2.25746 | +1.65496 | +0.60251 | [+1.88989, +2.59137] | [+1.28276, +2.47603] |
| Validation | No | I | -1.92378 | +3.52752 | +2.29845 | +1.22906 | [+2.95008, +3.94621] | [+2.35595, +3.82730] |
| Validation | Yes | E | -0.52290 | +1.82814 | +1.33397 | +0.49416 | [+1.40236, +2.35338] | [+1.24098, +2.38379] |
| Validation | Yes | I | -0.76719 | +2.85555 | +1.91152 | +0.94404 | [+2.30954, +3.53146] | [+2.10638, +3.35721] |
| Strict | No | E | -1.14028 | +1.47120 | +1.31701 | +0.15419 | [+1.07084, +1.94102] | [+0.34673, +1.95837] |
| Strict | No | I | -1.36207 | +2.38401 | +1.84013 | +0.54388 | [+1.87087, +2.90618] | [+1.14203, +2.88271] |
| Strict | Yes | E | -0.51003 | +1.77911 | +1.31006 | +0.46905 | [+1.38809, +2.05758] | [+1.25777, +1.96457] |
| Strict | Yes | I | -0.62196 | +2.52498 | +1.77563 | +0.74935 | [+2.08557, +2.87635] | [+1.86380, +2.74682] |

**Source record.** Values are archived in the Analysis-062 synthesis receipt (Evidence-027) (Git blob `Revision-080`) and documented in its evidence synthesis (Evidence-028). The underlying Analysis-060 analysis is run Execution-095 (Evidence-029), with original receipt blob `Revision-081`. No new biological analysis was used to construct this table.

## R9. Resource-repertoire combinations at fixed individual overlap and donor-record patterns

### R9.1. Network-only cohort and common resource denominator

This post-result diagnostic (Analysis-063) uses all validated bee records in the original EuPPollNet compilation, rather than the complete measured-trait cohort used in Analysis-060. The source frame contains 439,009 validated linked rows, 512 bee species, 821 plant identities and 15 provenance groups. Site–year–study webs required at least five bee species and five plant labels, yielding 634 eligible webs in 17 spatial blocks. Blocks were constructed at 500 km in EPSG:6933, rather than from Analysis-060's external occurrence grid. This diagnostic uses neither the EuPollTrait morphology source nor the external Leclercq occurrence source. It therefore addresses a related, distinct conditional population and cannot provide an exact replay or an independent replication of Analysis-060.

A focal anchor required at least two recorded plant identities. Eligible donor webs belonged to a different provenance component and a nonadjacent spatial block, lacked an anchor record, and contained at least two plant identities recorded for the focal anchor. Up to three donor components and four webs per component were retained using deterministic SHA256 ordering before candidate-specific outcomes were inspected. Candidate species came from the eligible focal roster, excluding the anchor; at most 24 were retained by a deterministic hash unrelated to the candidate score or donor outcome, with at least three candidates required before pair enumeration. Pairs were eligible only if at least one member was recorded in at least one selected donor web. This last restriction conditions retrospectively on documented donor recording.

Host-repertoire training excluded both the focal and donor provenance components. The strict scope additionally excluded discovery-linked components from training and both evaluation roles. Each species required a training profile from at least two remaining components and at least three plant identities. For each focal–donor comparison, U was the intersection of the anchor's focal plant set with the recorded donor plant set. Focal and donor outcomes both measured the fraction of identities in this same U covered by the candidate union. Thus a plant identity covered by both candidates contributes once to union coverage, rather than being counted as two candidate–plant edges.

### R9.2. Selection rules and matching conditions

The three selection rules were uniform averaging over eligible candidate pairs, individual resource overlap and joint resource coverage. For anchor training set T and candidate training sets Tₐ and Tᵦ, the individual objective was (|T∩Tₐ|+|T∩Tᵦ|)/|T| and the joint objective was |T∩(Tₐ∪Tᵦ)|/|T|. This individual objective differs from the mean Sørensen score used in Analysis-060. Exact score ties were averaged.

Three nested matching conditions were specified. **Roster** fixed each candidate's focal local degree and complete binary record vector across the chosen donor webs. **Fixed hits** additionally fixed each candidate's number of training plant identities shared with the anchor. **Fixed hits + donor degree** further fixed each candidate's complete vector of donor-web degrees, defined as its total recorded plant identities in each donor web. Candidate signatures were matched jointly as sorted pairs of tuples, and each retained stratum required at least two distinct candidate portfolios. The donor-record-vector condition fixes the candidate-any-record outcome identically across rules. Within both fixed-hit conditions, the individual objective is tied by construction, so uniform and individual means coincide; they are not separate corroborating contrasts.

Weights were equal across strata within anchor–donor-component comparisons, donor components within anchors, and anchors within webs, with provenance/study/year/web weighting retained. The second weighting reduced repeated anchor-species influence using inverse recurrence normalized within webs. Support required at least 30 focal and donor webs, 10 focal and donor provenance groups, 12 focal and donor spatial blocks, 50 anchor species, 20 genera and 100 anchor–donor-component units. A training-information gate additionally required a weighted fraction of at least 0.10 of strata with differing individual and joint selections. Both-role provenance deletion removed a component from its focal and donor evaluation roles; focal-block deletion removed focal comparisons in one block. These procedures retained the training profiles and selected comparisons and produced descriptive sensitivity ranges, not refitted-model uncertainty intervals.

### R9.3. Results and comparison population

The primary fixed-hit condition retained 334 focal and 483 donor webs, 131 anchor species, 13 focal and 14 donor provenance groups, and 14 focal and 16 donor blocks. It contained 1,301 focal-web–anchor units, 2,260 anchor–donor-component units and 25,626 matched strata. The weighted informative-selection fractions were 0.5122 and 0.4435 for equal-anchor and inverse-recurrence weighting, respectively. Primary remote coverage was 23.3207% for individual/uniform selection and 23.4030% for joint selection, a difference of +0.08237 pp; the inverse-recurrence difference was +0.09815 pp. Both deletion schemes retained positive ranges for these remote differences. However, the paired context contrast—the difference between the remote and focal selection contrasts on the same U—had deletion ranges spanning zero under both weightings (Table R5b).

Adding exact donor-degree vectors retained 327 focal and 483 donor webs, 130 anchors, 1,276 focal-web–anchor units, 2,212 anchor–donor-component units and 23,353 strata. The equal-weight individual/uniform remote baseline changed to 21.1484%. Remote differences were −0.00748 and −0.00806 pp, with both deletion schemes spanning zero, although the training-union differences remained positive (Table R5). This additional matching changes the retained strata, units and their normalized weights. Its comparison with the primary condition is therefore not a causal attenuation estimate for a single fixed population. Recorded donor degree can reflect both ecological resource breadth and recording intensity.

Roster-only remote differences were near zero in the validation scope and negative in the strict scope. Strict fixed-hit and fixed-hit-plus-donor-degree comparisons had only 11 focal blocks and did not meet the unchanged minimum of 12; their archived outputs contain support information but no calculated effects. Overall, the small primary remote increment was not stable across the additional conditioning and did not provide a robust paired context increment. The diagnostic measures recorded resource coverage, not responses to removal, effective pollination or functional compensation.

**Table R5. Support and joint-minus-individual contrasts in all 12 fixed-marginal specifications.** E, equal-anchor; I, inverse-anchor recurrence. F/D indicates focal/donor. Effects are percentage points; context is the remote-minus-focal difference between selection rules, with the same U on both sides. Uniform and individual are identical only in the fixed-hit conditions. NE denotes not estimated because 11 focal blocks were available against a minimum of 12. Candidate portfolio rows and analytical specifications are not independent replicate counts.

| Scope | Condition | Weight | F/D webs | Anchors | F/D blocks | Status | Training union | Focal U | Remote U | Context |
|---|---|---|---|---:|---|---|---:|---:|---:|---:|
| Validation | Roster | E | 508/534 | 132 | 16/16 | Supported | +0.37638 | -0.24861 | +0.02359 | +0.27220 |
| Validation | Roster | I | 508/534 | 132 | 16/16 | Supported | +0.50185 | -0.20901 | +0.00471 | +0.21373 |
| Validation | Fixed hits | E | 334/483 | 131 | 14/16 | Supported | +0.63713 | -0.02447 | +0.08237 | +0.10684 |
| Validation | Fixed hits | I | 334/483 | 131 | 14/16 | Supported | +0.74583 | +0.03653 | +0.09815 | +0.06162 |
| Validation | Fixed hits + donor degree | E | 327/483 | 130 | 14/16 | Supported | +0.65869 | +0.21008 | -0.00748 | -0.21757 |
| Validation | Fixed hits + donor degree | I | 327/483 | 130 | 14/16 | Supported | +0.76607 | +0.27379 | -0.00806 | -0.28185 |
| Strict | Roster | E | 380/415 | 116 | 15/15 | Supported | +0.37792 | -0.34989 | -0.46091 | -0.11102 |
| Strict | Roster | I | 380/415 | 116 | 15/15 | Supported | +0.51190 | -0.26526 | -0.46636 | -0.20110 |
| Strict | Fixed hits | E | 254/385 | 112 | 11/15 | Insufficient support | NE | NE | NE | NE |
| Strict | Fixed hits | I | 254/385 | 112 | 11/15 | Insufficient support | NE | NE | NE | NE |
| Strict | Fixed hits + donor degree | E | 247/383 | 112 | 11/15 | Insufficient support | NE | NE | NE | NE |
| Strict | Fixed hits + donor degree | I | 247/383 | 112 | 11/15 | Insufficient support | NE | NE | NE | NE |

**Table R5b. Remote and paired-context deletion ranges for every supported fixed-marginal specification.** All values are percentage points for joint minus individual. Provenance ranges delete components from both focal and donor evaluation roles; block ranges delete focal spatial blocks. These are fixed-comparison sensitivities, not confidence intervals. Unsupported specifications in Table R5 have no effect or range to report. The degree-conditioned context contrast is negative with a wholly negative focal-block range, while its provenance range spans zero; the full pattern is retained below.

| Scope | Condition | Weight | Remote | Remote: provenance range | Remote: block range | Context | Context: provenance range | Context: block range |
|---|---|---|---:|---|---|---:|---|---|
| Validation | Roster | E | +0.02359 | [-0.14774, +0.10069] | [-0.03566, +0.11766] | +0.27220 | [+0.05517, +0.45704] | [+0.06926, +0.53299] |
| Validation | Roster | I | +0.00471 | [-0.17528, +0.08044] | [-0.05342, +0.09744] | +0.21373 | [-0.04612, +0.41341] | [-0.03898, +0.63716] |
| Validation | Fixed hits | E | +0.08237 | [+0.01252, +0.11818] | [+0.00198, +0.12297] | +0.10684 | [-0.18657, +0.28453] | [-0.00793, +0.24624] |
| Validation | Fixed hits | I | +0.09815 | [+0.02906, +0.13154] | [+0.01696, +0.13830] | +0.06162 | [-0.29723, +0.29635] | [-0.05129, +0.21681] |
| Validation | Fixed hits + donor degree | E | -0.00748 | [-0.01593, +0.00507] | [-0.01877, +0.00029] | -0.21757 | [-0.38602, +0.03305] | [-0.43175, -0.04113] |
| Validation | Fixed hits + donor degree | I | -0.00806 | [-0.01513, +0.00382] | [-0.01987, +0.00177] | -0.28185 | [-0.53688, +0.02212] | [-0.49302, -0.11377] |
| Strict | Roster | E | -0.46091 | [-0.66995, -0.28496] | [-0.51608, -0.28426] | -0.11102 | [-0.47768, +0.19657] | [-0.49427, +0.25475] |
| Strict | Roster | I | -0.46636 | [-0.69526, -0.29674] | [-0.53348, -0.30344] | -0.20110 | [-0.57756, +0.10348] | [-0.60213, +0.33986] |

**Source record.** The fixed-marginal design (Evidence-030), analysis implementation (Evidence-031) and complete aggregate receipt (Evidence-032) are pinned to Analysis-063 commit `Revision-082`. The receipt Git blob is `Revision-083`. Successful run Execution-097 (Evidence-033), job `Execution-098`, used analysis head `Revision-084`. Tables R5–R5b format these stored aggregates without rerunning the analysis.

## R10. Measured floral geometry across recorded annual host turnover

### Source and comparison

This supplementary comparison used the original Villavicencio plant–pollinator workbook deposited by Chacoff, Vázquez & Lomáscolo (2020), associated with Peralta et al. (2020). The analysis used Dryad version 5, version ID 87009, and the archived member hash for `plant_pollinator_data.xlsx`. The same field source had already been used in a related analysis. This comparison therefore adds a different endpoint on overlapping data, rather than an independent replication of that work or of the two-candidate portfolio analysis. The protocol and complete result receipt (Evidence-001) identify the source and the successful execution; the full aggregate receipt (Evidence-002) preserves all configurations, marginal-trait summaries and year-pair results.

The source contains six annual interaction matrices from 2006–2011, with 45 plant codes and 135 visitor codes. Forty-three plant codes had valid measured corolla length and aperture. Source codes, including morphotypes, were retained literally. Positive matrix entries defined recorded links; neither their magnitudes nor zeros were used to infer annual availability or true absence. Floral measurements were static source traits, standardized by equally weighted source-wide midranks. The source's separate pollen-tube measurements were not used in this temporal geometry endpoint.

For each unordered year pair and each pair of recurring visitor codes, all plant codes shared across the combined two-visitor host sets between years were removed. Each remaining visitor–year roster required at least two plants. The comparison therefore concerned nonoverlapping recorded host identities. Joint Gaussian-kernel similarity of corolla length and aperture was calculated for the same visitor identity across years and compared with similarity after exchanging visitor identities. The difference is a similarity contrast, not a coverage percentage or percentage-point effect. Marginal length and aperture comparisons, the product of marginal similarities and the joint-minus-product contrast were retained as descriptive diagnostics.

Visitor pairs were weighted equally within each year pair and year pairs equally in the primary comparison. A second weighting downweighted recurrent visitor pairs. The three scopes were all year pairs, adjacent years and the stricter 2008–2011 window. The latter excludes 2006–2007, when the source's site and observation-effort scope differed. All six configurations passed their predefined, single-region support requirements. These requirements were separate from the macroecological support gates used in the other resource-trait extensions.

### Results and sensitivity

Of 19,022 candidate visitor-pair/year-pair comparisons, 18,399 failed the exclusive-host requirement and 623 were retained. The primary configuration included six years, 15 year pairs, 42 visitor codes, 330 distinct visitor pairs and 43 plant codes. Mean joint similarity was 0.328006 for the same visitor identity and 0.326330 after identity exchange, giving a difference of +0.001677. The primary marginal contrasts were −0.004459 for corolla length and +0.001847 for aperture.

**Table R6. Joint floral-geometry alignment across all six temporal configurations.** Positive contrasts indicate greater cross-year similarity for the same visitor identity than for exchanged identities, conditional on the nonoverlapping host sets. Inverse recurrence weights repeated visitor pairs less heavily. Ranges are leave-one-year sensitivity ranges; they are not confidence intervals. Values are rounded from the archived receipt.

| Scope | Weighting | Quartets | Visitor codes | Distinct visitor pairs | Joint contrast | Leave-one-year range | Joint minus marginal product |
|---|---|---:|---:|---:|---:|---|---:|
| All year pairs | Equal pairs | 623 | 42 | 330 | +0.001677 | −0.009995 to +0.011900 | +0.002025 |
| All year pairs | Inverse recurrence | 623 | 42 | 330 | +0.005391 | −0.008745 to +0.015035 | −0.000133 |
| Adjacent years | Equal pairs | 253 | 33 | 207 | +0.001063 | −0.004781 to +0.004710 | +0.003011 |
| Adjacent years | Inverse recurrence | 253 | 33 | 207 | +0.001767 | −0.002847 to +0.004572 | +0.002098 |
| Strict 2008–2011 | Equal pairs | 380 | 37 | 267 | −0.009431 | −0.026600 to +0.007770 | +0.000030 |
| Strict 2008–2011 | Inverse recurrence | 380 | 37 | 267 | −0.009084 | −0.027620 to +0.009045 | −0.000914 |

All six joint contrasts had leave-year ranges spanning zero, and the strict-window point estimates were negative. The joint-minus-product contrast changed sign across scope and weighting, and all six of its deletion ranges also spanned zero. These results did not provide robust support for positive temporal alignment of joint floral geometry or for an additional combination-specific contribution in this comparison. They do not establish that the biological effect is exactly zero or that resource-use niches are intrinsically unstable.

The endpoint remains conditional on recorded host turnover in a single pooled region. Years and visitor pairs recur, and the retained subset is selective. Observation effort, detection and the source's changing spatial coverage can influence recorded links. Previously identified limitations of response-conditioned phenological overlap were retained by excluding that predictor. Static floral geometry and recorded binary links do not identify intrinsic preference, temporal rewiring, nutritional intake or effective pollination. This result therefore constrains the interpretation of resource-trait conservation without testing compensatory replacement after species loss.

## R11. Held-out-farm prediction of genus-resolved carried-pollen composition

### Source, fixed frame and prediction rules

This separate bounded case used the original Somerset source of Timberlake et al. (2024a,b), Dryad version 4, version ID 300285. The three original source members were verified in the archived analysis against their pinned hashes. The specification (Evidence-003) was frozen before the empirical prediction contrasts; the results document (Evidence-004) and full result receipt (Evidence-005) preserve all predictors, held-out farms, correspondence assignments and coverage sensitivities. The specification SHA256 in the receipt agrees with the archived specification. Author-processed seasonal files were inspected in a separate provenance audit (Evidence-006) and were not used as analysis inputs.

The metadata-defined July cohort contained 93 workers from three source bee identities, *Bombus lapidarius*, *B. pascuorum* and *B. terrestris*, at three farms in Somerset. There were nine farm-by-identity cells with 7–11 individuals each and seven capture dates during 26 June–14 July 2017. The common 29-genus frame was defined only from representation in independent floral survey tables at every farm. Pollen detections, positive supply values and prediction outcomes were not used to choose this frame. Read-assignment categories were aggregated upward to exact source genera; family, tribe and ambiguous assignments were not allocated downward. Twenty-three mapped assignment columns represented 21 genera, while eight further survey genera remained in the fixed frame without a resolved assignment column.

For each worker, retained genus-resolved relative read assignments (RRA) were normalized to a composition over the 29 genera. The primary supply reference was the source's daily GAM estimate of floral units at the specimen's capture date and farm. Nectar and pollen sensitivities multiplied each species' daily floral units by its own compiled source reward coefficient before aggregation to genus. The values are modeled supply references, rather than directly measured intake or specimen-level resource availability.

Each farm was held out in turn. Training residuals between pollen composition and the supply reference were averaged within farm-by-identity cells, then equally across the other two farms. The shared additive predictor used the mean correction across identities; the identity additive predictor used the correction for the same source bee identity. Euclidean projection onto the probability simplex produced nonnegative predictions summing to one. Three further fixed predictors were supply alone and the shared or identity-specific mean pollen composition without supply.

Loss was squared Euclidean composition error summed across the 29 genus coordinates. Individuals were averaged within cells, the three bee cells equally within each farm, and the three farms equally. The primary gain was shared-additive loss minus identity-additive loss. One predefined coverage sensitivity weighted individuals by their retained RRA fraction for both training and scoring within cells, retaining equal outer weights, the same 93 workers and the same genus frame. No coverage cutoff was used.

### Identity information and the competing no-supply result

Under the primary floral-unit reference, identity-specific correction reduced loss from 0.477028 to 0.399222: an absolute loss difference of +0.077806 and a 16.31% relative reduction. Gains were positive in all three held-out farms: +0.110451 in B (31 workers), +0.107368 in EM (33 workers) and +0.015599 in ET (29 workers). Magnitudes therefore differed substantially even though the signs agreed.

**Table R7a. All six prespecified supply and coverage configurations.** The reported relative reduction uses the shared-additive loss as its denominator. It is a relative prediction-error reduction, not a resource-coverage percentage-point effect. The correspondence rank refers to the true cross-farm identity alignment among 36 finite assignments, including the actual alignment.

| Weighting | Supply reference | Shared-additive loss | Identity-additive loss | Gain | Relative reduction | Positive farm gains | True alignment rank |
|---|---|---:|---:|---:|---:|---:|---:|
| Equal individuals | Floral units | 0.477028 | 0.399222 | +0.077806 | 16.31% | 3/3 | 2/36 |
| Equal individuals | Nectar | 0.474133 | 0.388189 | +0.085944 | 18.13% | 3/3 | 2/36 |
| Equal individuals | Pollen | 0.367633 | 0.293828 | +0.073805 | 20.08% | 3/3 | 2/36 |
| Retained-RRA fraction | Floral units | 0.469149 | 0.380056 | +0.089093 | 18.99% | 3/3 | 1/36 |
| Retained-RRA fraction | Nectar | 0.467500 | 0.377406 | +0.090094 | 19.27% | 3/3 | 1/36 |
| Retained-RRA fraction | Pollen | 0.361562 | 0.276687 | +0.084875 | 23.47% | 3/3 | 1/36 |

The identity-specific mean pollen composition without supply had the lowest aggregate error of all tested predictors. Under equal-individual weights, its loss was 0.269151, compared with 0.332929 for the shared no-supply mean. The corresponding coverage-weighted losses were 0.252918 and 0.325578. The identity information therefore improved prediction with or without the supplied covariate, while the tested additive use of modeled supply did not improve the best predictor.

**Table R7b. Five fixed predictors under the primary floral-unit reference.** The no-supply predictors use the same workers, held-out farms, genus coordinates and weighting as their additive counterparts. Their losses are unchanged across the alternative supply-reference labels because their predictions contain no supply term.

| Predictor | Equal-individual loss | Retained-RRA-weighted loss |
|---|---:|---:|
| Floral-unit supply alone | 0.659766 | 0.669012 |
| Floral-unit supply + shared correction | 0.477028 | 0.469149 |
| Floral-unit supply + identity correction | 0.399222 | 0.380056 |
| Shared mean pollen composition, without supply | 0.332929 | 0.325578 |
| Identity-specific mean pollen composition, without supply | 0.269151 | 0.252918 |

At corresponding shared or identity complexity, each no-supply predictor had lower aggregate error than its additive counterpart under every supply reference. The identity no-supply predictor also outperformed every tested additive predictor. This does not imply that the shared no-supply predictor outperformed all identity-additive predictors: for example, the pollen identity-additive loss was lower than the shared no-supply loss. The results do not show that floral supply is biologically irrelevant or that every alternative supply model would fail; they concern the fixed additive rules used here.

### Coverage, finite correspondence reference and interpretation

Mean retained RRA was 86.49%, median 99.09%, minimum 1.62% and fifth percentile 12.53%. All 93 workers had a positive retained total and none was discarded. Normalizing a small retained fraction can amplify a narrow observed fragment, which motivated the predefined coverage-weighted sensitivity. Its positive gains do not recover omitted reads or correct an unknown observation process. The eight frame genera without resolved assignment columns were *Angelica*, *Calystegia*, *Cirsium*, *Galium*, *Geranium*, *Heracleum*, *Lapsana* and *Torilis*. Zero resolved reads in those coordinates do not establish biological absence.

The finite reference preserved each complete local bee group, including dates, sample counts, pollen profiles and supply, while changing cross-farm identity correspondences. Farm B was fixed and the six label permutations in each of the other two farms yielded 36 alignments. The actual alignment ranked second under equal-individual weighting and first under retained-RRA weighting for every supply reference, with one assignment tied to the observed gain in each panel. These ranks are not population-calibrated p-values, and the 36 assignments do not increase the number of farms. Preserving local groups does not establish exchangeability of natural species labels.

RRA describes sequencing composition of pollen carried on bees, including possible incidental pollen, rather than pollen intake or transported pollen mass. Daily supply was modeled, reward coefficients were compiled source values, and gardens and cereal fields were outside the original floral surveys. Capture-date distributions, unknown colony identities, morphological pollen adherence, laboratory assays and unmeasured environment may contribute to the recorded associations. The supported July spatial design does not repair the incomplete September identity design or missing date/year fields in the separate woodland temporal case.

This bounded result supports cross-farm portability of source-identity information in recorded pollen associations within the specified genus frame. It does not test species redundancy, morphological similarity, joint nutritional conservation, temporal persistence, effective pollination or compensatory replacement. Its positive identity contrast and unfavorable supply comparison are retained together and are not pooled with the noncommensurate candidate-portfolio or temporal-geometry contrasts.

## R12. Status of the original-cohort controls requiring the exact trait archive

The execution history below refers to the original resource analyses. The later visitor genus analysis in M4 obtained the trait archive with the same MD5 checksum. It did not rerun these two resource controls.

Two further controls were specified for the original Analysis-060 measured-trait cohort: exact donor-record-pattern matching (Analysis-064) and paired focal/donor scoring on identical plant identities with a fixed-degree-label reference (Analysis-065). Their source, cohort, scores, support gates and parent-replay checks remained fixed. Both controls were blocked before any biological effect was estimated. A later bounded recovery check (Analysis-066) also failed before the original archive could be validated. These are source and execution outcomes; they provide neither positive effects nor biological null results. The network-only results in R9 use a different cohort and score and do not replace either missing original-cohort control.

**Table R8. Execution status of the original-cohort controls and exact-source recovery.** No effect estimate is available for any row.

| Analysis | Intended comparison or recovery | Recorded execution outcome | Availability of biological result |
|---|---|---|---|
| Analysis-064 | Original Analysis-060 cohort with exact donor-record vectors; separate training-breadth and combined strata | Initial run `Execution-099` failed at the original source file page. Repaired run `Execution-100` passed ownership and synthetic checks, then failed at the official record-metadata request with HTTP 504 before data or effects. | Not estimated: source blocked |
| Analysis-065 | Original Analysis-060 cohort, identical shared plant set U on both sides, with a fixed-degree-label reference | Initial run `Execution-101` stopped at a synthetic floating-point equality check. After the technical repair, run `Execution-102` passed synthetic checks, then failed at the official record-metadata request with HTTP 504 before effects. | Not estimated: source blocked after technical repair |
| Analysis-066 | One official direct-content request for the exact pinned trait archive, followed conditionally by the unchanged Analysis-064 and Analysis-065 controls | Run `Execution-103`, job `Execution-104`, passed the ownership and both frozen synthetic checks. The single request timed out before archive validation; both biological-analysis steps were skipped. Cleanup and aggregate upload completed, while the overall workflow failed. | No original archive or matched-cohort biological result obtained |

The expected original archive was `pollinator_traits_bees_hoverflies_repository.zip`, version 1.0 of Zenodo record `18032357`, with 3,863,918 bytes, MD5 `7a50cc03e2c5a287e663dc5d029f8026`, SHA256 `b6e6b2c0b9f4c348e11185382d3f604610d1aad4181b0088b18a146f6180f782`, and three pinned CSV-member hashes. Analysis-066's saved status is `verified_source_blockage_no_biological_effect`, with `source_transport_blocked` and `TimeoutError` in the underlying recovery result. No substituted source or relaxed scientific gate supplied an empirical estimate.

**Source record.** The original designs and technical failures are documented in Analysis-064 at revision Revision-108 (Evidence-034) and Analysis-065 at revision Revision-109 (Evidence-035). The repaired-run source blockages are preserved in the Analysis-062 evidence synthesis (Evidence-028). The subsequent Analysis-066 recovery record (Evidence-036) and source-failure receipt (Evidence-037) are pinned to commit `Revision-085`; the receipt Git blob is `Revision-086`.

## R13. Support and source status of additional resource-trait comparisons

The additional resource-trait sequence included both insufficient-support cases and tests that could not be executed because the pinned source was unavailable. Table R9 reports the statuses recorded in the Analysis-067 synthesis at its archived commit (Evidence-007). These source and support summaries were not recalculated for the manuscript revision. They remain distinct from the completed but nonrobust Villavicencio comparison in R10 and the bounded positive identity-prediction case in R11.

**Table R9. Archived support and source status for the resource-trait extensions.** Source taxa, overlap with the network and eligible analytical units describe different stages of support. A failure at the final support gate leaves the corresponding effect unestimated; it does not estimate a biological effect of zero.

| Source or diagnostic | Archived source and analytical support | Status |
|---|---|---|
| NHM corolla tube and petal traits | 89 species with both source traits; 111 links; no admitted webs | Insufficient network support; no effect estimated |
| Liu corolla tube and sugar composition | 83 joint source species; 74 overlapping network plants; 114 admitted webs and 446 species-disjoint quartets, but only 13 bee species, 5 genera, 8 provenance groups and 9 blocks | Final support gates failed; no effect estimated |
| KB corolla tube and nectar production | 287 joint source species; 45 overlapping network plants; 3 admitted webs and no quartets | Insufficient support; no effect estimated |
| KB corolla tube and pollen production | 134 joint source species; 47 overlapping network plants; 13 admitted webs and 8 quartets, with only 3 bees and 2 distinct pairs | Final support gates failed; no effect estimated |
| KB complete three-axis source coverage | 19 source taxa with complete traits; 9 overlapping network plants | Source completeness limit; no supported three-axis effect |
| Costa Rica deposited-subset case | 194 binary links, 58 plants, 22 bird codes and 5 eligible sites; 19 species-disjoint and 9 genus-disjoint quartets | Both fixed case gates failed; no effect estimated; original census discrepancy unresolved |
| Original EuPollTrait-dependent matched-roster and same-resource tests | Pinned-source recovery request timed out before integrity verification; empirical model steps were skipped | Source unavailable; tests unexecuted and effects unestimated |

For Costa Rica, the earlier schema and literal-label diagnostics were not biological observations of absent interactions. A later audited crosswalk admitted 211 rows and the distinct deposited-subset case retained 194 binary links. This did not reconcile the original census: deposited records contained 6,917 visits against the published target of 6,925. Both the unresolved census discrepancy and the failed fixed support gates remain documented.

For the EuPollTrait-dependent tests, the archived recovery attempt failed before the exact source could be verified. The completion of source-independent checks did not supply empirical results. Those tests remain missing tests, rather than negative biological findings. Likewise, limited trait overlap and insufficient quartet support in the resource-trait panels do not imply that conserved floral-resource trait niches are absent. None of these statuses establishes realized resource intake, an independent replication of the portfolio result or functional compensation.

### References for R10–R13

- Chacoff NP, Vázquez DP, Lomáscolo SB. 2020. Data from: Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant-pollinator interactions [Dataset]. Dryad, version 5. https://doi.org/10.5061/dryad.8cz8w9gm1
- Peralta G, Vázquez DP, Chacoff NP, Lomáscolo SB, Perry GLW, Tylianakis JM. 2020. Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant–pollinator interactions. Ecology Letters 23(7):1107–1116. https://doi.org/10.1111/ele.13510
- Timberlake TP, de Vere N, Jones LE, Vaughan IP, Baude M, Memmott J. 2024a. Ten-a-day: Bumblebee pollen loads reveal high consistency in foraging breadth among species, sites and seasons. Ecological Solutions and Evidence 5(3):e12360. https://doi.org/10.1002/2688-8319.12360
- Timberlake T, de Vere N, Jones L, Vaughan I, Baude M, Memmott J. 2024b. Ten-a-day: bumblebee pollen loads reveal high consistency in foraging breadth among species, sites, and seasons [Dataset]. Dryad, version 4. https://doi.org/10.5061/dryad.3ffbg79s7







## R14. Local morphological concentration and visitor-genus expectations

This supporting comparison uses archived local visitor-dispersion results from European bees and hummingbirds. It concerns morphological distances among distinct visitor species recorded on the same plant within a network. It supplies context for interpreting morphology, rather than independent validation of the resource-portfolio mechanism. The three panels retain the full bee validation sample, its discovery-linked source-exclusion sensitivity, and the original hummingbird benchmark. No empirical analysis, source acquisition or new uncertainty calculation was performed for this integration.

### Endpoint and taxonomic reference

For each eligible plant roster, distance is the mean absolute difference in log2 intertegular distance (ITD) for bees or log2 bill length for hummingbirds, over distinct visitor pairs. Positive raw gain is the degree-reference mean minus the observed mean. The original fixed-margin Curveball draws preserve both plant and visitor degrees. Eligible local carrier networks contain at least five plants and five visitors; focal plants require at least two distinct visitors. These local comparisons do not condition on cross-site species turnover.

The archived bee expectation is exact for trait-label allocation within **family × visitor-genus** groups in the linked validation carrier pool, established before local network-size screening. Between different groups, the expected distance averages all cross-group trait pairs. Within a group, it averages distinct species pairs, excluding self-pairs; the species-level diagonal remains zero. Applying these expected pair distances to the same observed rosters and fixed-degree draws yields the genus-expected gain. The residual is raw gain minus that expectation, with the same averaging and weights. The fixed implementation (Evidence-008) computes this expectation analytically; the local bee endpoint has no coherent global genus-label permutation test.

Site values are averaged within plant–year–study cells before weighting studies equally, years within studies equally and plants within years equally. The strict bee panel removes discovery-linked source-component rows from the original validation results and recomputes aggregate weights. It retains those rows' original observed distances, degree-reference values and genus expectations; it does not reconstruct the reference using a reduced trait-label pool.

### Table R10. Local morphological concentration and its taxonomic accounting

**A. Contributing sample.** Counts describe supported observations, not independent experiments.

| Panel | Plant–site records | Site/network units | Studies/reference labels | Source components | Plant species | Plant genera |
|---|---:|---:|---:|---:|---:|---:|
| Bee, full validation | 4,390 | 630 | 33 | 15 | 571 | 285 |
| Bee, discovery-linked components excluded | 3,405 | 461 | 26 | 13 | 525 | 270 |
| Hummingbird, original local benchmark | 946 | 70 | 36 | 36 | 639 | 259 |

**B. Observed distances and raw gain.** Distances and gains are in mean absolute log2 trait-difference units.

| Panel | Observed distance | Degree-reference distance | Raw gain | 95% source-component × plant-genus bootstrap interval |
|---|---:|---:|---:|---|
| Bee, full validation | 0.48665 | 0.61898 | 0.13234 | [0.06192, 0.20374] |
| Bee, source exclusion | 0.48048 | 0.59202 | 0.11153 | [0.04392, 0.19312] |
| Hummingbird | 0.49997 | 0.56305 | 0.06308 | [0.02362, 0.10653] |

**C. Visitor-genus expectation and descriptive residual.**

| Panel | Genus-expected gain | Genus expectation / raw gain | Residual gain | 95% study × plant-genus bootstrap interval for residual |
|---|---:|---:|---:|---|
| Bee, full validation | 0.11410 | 86.2% | 0.01824 | [0.00127, 0.03507] |
| Bee, source exclusion | 0.09446 | 84.7% | 0.01707 | [−0.00268, 0.03537] |
| Hummingbird | Not estimated | Not estimated | Not estimated | Not estimated |

**Table notes**

1. Panel B intervals resample source components and plant genera. Panel C instead reports the archived bee residual's descriptive **study × plant-genus** intervals. Each uses 9,999 valid bootstrap draws. Component-based residual intervals and intervals for genus-expected gain are unavailable in these archives; no such intervals or permutation P values are inferred.
2. The ratios in C are arithmetic shares of a signed contrast, not explained variance, causal phylogenetic contributions or fractions of pollination function. The 93.4% reported for the separate bee cross-site reciprocal endpoint is not a local-dispersion result.
3. Bee components connect studies through DOI or valid ORCID provenance; hummingbird components use original reference labels and exact recorded coordinates. Their counts do not certify equivalent independent replication. Final unique visitor counts are omitted because the saved trait-frame counts do not establish the unique visitors contributing to each panel.
4. The strict bee row is a subset sensitivity, not independent replication. Hummingbird missing entries denote unestimated quantities, not zero effects, nonsignificant findings or failed biological-support gates. Full-precision values and source JSON paths are in the comparison CSV (Evidence-038).

### Interpretation and unestimated extension

Both source frames show lower local morphological dispersion than their degree references. For bees, family × genus label expectations reproduce most of the signed gain. The residual point estimate changes little after source exclusion, while its descriptive interval becomes compatible with zero. This does not show that the residual disappeared or that the two estimates differ. The hummingbird raw gain corresponds to an 11.2% reduction from its degree-reference distance.

The planned hummingbird genus-conditioned extension remains unexecuted. The latest bounded recovery attempted the four original pinned files once each; all timed out, zero files were verified and the biological-analysis step was skipped. The genus-information census, conditional expectation, residual and permutation probability were not calculated (protocol (Evidence-011); acquisition receipt (Evidence-012)).

Consequently, the table establishes no bird–bee difference in information beyond genus. Traits, source frames and residual inference differ. Neither local concentration nor its taxonomic remainder directly measures bill–corolla matching, adaptive choice, effective pollen transfer or compensation after species loss. These observations remain separate from candidate-portfolio resource coverage.

### Sources and fixed evidence lineage

The biological values are copied from the bee receipt (Evidence-009) and hummingbird receipt (Evidence-010) at archived revision `Revision-087`. The three aggregate receipts are also preserved under `source_followup/142/results/`. Source datasets are [EuPPollNet v1.3.0](https://doi.org/10.5281/zenodo.15183272), [EuPollTrait v1.0](https://doi.org/10.5281/zenodo.18032357), and [the hummingbird interactions and traits, version 2](https://doi.org/10.5281/zenodo.16760450). These datasets support their original observational frames; the archived comparison introduces no additional biological sampling.





## R15. Recorded resource overlap beyond measured morphology: contextual evidence

These secondary analyses reuse admitted external EuPPollNet/EuPollTrait sources and, for the geographic comparisons, the external native-flora, European bee range/climate and dated chronogram sources. They were not run on the project-owned island flora. They address pairwise overlap rather than anchor-centred candidate-union coverage. They cannot establish a cause of the primary local–remote ranking, physiological compensation, realised replacement or independent replication. The numerical comparisons below are direct extractions from the saved source receipts; no model or reference draw was regenerated.

### R15.1. Measured multivariate phenotype and local resource identities

The fixed Analysis-068 test uses EuPPollNet v1.3.0 (doi:10.5281/zenodo.15183272) and EuPollTrait v1.0 (doi:10.5281/zenodo.18032357). Of 368 source bee species with measured corrected ITD, hair length and hair density, 241 contribute to 598 admitted local webs (33 studies, 15 provenance groups, 34 genera, 11,830 distinct pairs and 63,087 pair rows). Source ITD–hair-length correlation is 0.790; source hair-density units retain the original caveat. Use binary recorded-host Sørensen overlap and subtract the mean of two fixed-degree Curveball reference chains (64 retained draws each). The response is within-web centred; held-out provenance groups contain recurring species or pairs. All predictors are pair-order invariant; fixed ridge lambda=.01, training scaling only. M0 controls sorted degrees and genus/family; M1 adds nonlinear ITD gap/midpoint terms; M2 adds analogous hair-length/density terms; M3 adds six cross-axis products. The registered primary increment is M3 versus M2, not M1 versus M0. Strict excludes discovery-linked components; tree-matched analyses restrict regression pairs without changing the original graph/reference, with and without branch-distance adjustment. All 12 panel support, chain and CV gates pass.

**Table R11a. Relative held-out within-web MSE and incremental gains.** Positive gain = reduction in error, in percent relative to the preceding model, not coverage percentage points. Strict and tree panels are nested sensitivities.

| Scope / reference | Weight | Webs / species / pairs | M0 | M1 | M2 | M3 | ITD gain % | Hair gain % | Interaction gain % |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| validation / full_trait_frame | equal_pair | 598/241/11830 | 0.07241419 | 0.07141665 | 0.07150069 | 0.07150820 | +1.378 | -0.118 | -0.011 |
| validation / full_trait_frame | inverse_recurrence | 598/241/11830 | 0.07583504 | 0.07478089 | 0.07485770 | 0.07495507 | +1.390 | -0.103 | -0.130 |
| strict / full_trait_frame | equal_pair | 434/220/10973 | 0.07202783 | 0.07100665 | 0.07104348 | 0.07108335 | +1.418 | -0.052 | -0.056 |
| strict / full_trait_frame | inverse_recurrence | 434/220/10973 | 0.07553097 | 0.07451543 | 0.07459242 | 0.07474734 | +1.345 | -0.103 | -0.208 |
| validation / matched_taxonomy | equal_pair | 598/223/10974 | 0.07185780 | 0.07084536 | 0.07094475 | 0.07096016 | +1.409 | -0.140 | -0.022 |
| validation / patristic_added | equal_pair | 598/223/10974 | 0.07175938 | 0.07080260 | 0.07090103 | 0.07091612 | +1.333 | -0.139 | -0.021 |
| validation / matched_taxonomy | inverse_recurrence | 598/223/10974 | 0.07507633 | 0.07408018 | 0.07416376 | 0.07425832 | +1.327 | -0.113 | -0.127 |
| validation / patristic_added | inverse_recurrence | 598/223/10974 | 0.07487946 | 0.07398068 | 0.07407512 | 0.07417529 | +1.200 | -0.128 | -0.135 |
| strict / matched_taxonomy | equal_pair | 434/211/10291 | 0.07194834 | 0.07084146 | 0.07088109 | 0.07092445 | +1.538 | -0.056 | -0.061 |
| strict / patristic_added | equal_pair | 434/211/10291 | 0.07184588 | 0.07079700 | 0.07082931 | 0.07087450 | +1.460 | -0.046 | -0.064 |
| strict / matched_taxonomy | inverse_recurrence | 434/211/10291 | 0.07546528 | 0.07434897 | 0.07443231 | 0.07458851 | +1.479 | -0.112 | -0.210 |
| strict / patristic_added | inverse_recurrence | 434/211/10291 | 0.07527803 | 0.07426379 | 0.07435450 | 0.07451971 | +1.347 | -0.122 | -0.222 |

ITD improves mean error in every configuration, whereas all M2 and M3 increments worsen mean error. The negative M3 increments do not imply that all biologically relevant morphology combinations are uninformative. In the full validation panels, the upper-quartile phenotype-distance stratum accounts for 30.06%/30.54% of weighted pair mass (equal pair/inverse recurrence); the joint mass with observed Sørensen ≥.5 is 3.17%/3.54%. Thus the *conditional* high-overlap fraction among far-phenotype pairs is 10.53%/11.61%, not a fraction of all distinct species pairs. Thresholds are fixed source-wide RMS-distance quartiles (.720015, 1.640414), not selected from overlap outcomes. This is evidence of recorded host overlap despite phenotype distance under the observed sampling and reference, not interchangeability of pollination function. Full masses, positive-reference-excess masses, model group gains and fold results remain in the linked receipt and extraction CSV.

### R15.2. Donor resource identities and regional native flora on common pairs

Analysis-069 first restricts the host-repertoire panel to 117 exact tree-matched species, 676 pairs, 135 webs and ten groups. Host overlap coefficients on identical rows remain positive in both weights after adding patristic distance, but the equal-pair deletion range crosses zero. Analysis-070 uses a distinct larger regional-flora panel, 197 bees, 1,049 pairs, 141 webs and ten groups. Its excess flora-distance standardized coefficients remain negative after adding tree distance. Its full climate+flora+tree model performs worse than the core model in held-out centred MSE under both weights. A branch-distance covariate does not specify phylogenetic residual covariance; signs depend on whether genus/family indicators are retained.

Analysis-071 intersects the exact same focal web and bee pair in both tree-matched frames. Host repertoires exclude focal provenance; native flora compositions exclude the focal region, using external WCVP/NHM source frames. Excess flora distance is squared distance of mean square-root regional relative species lists minus its exact random flora-label assignment expectation. Neither is a measurement of local plant availability. The response is local binary Sørensen minus mean fixed-degree reference. All five model variants use identical common rows within weighting: core includes size, taxonomy, patristic distance, degree, geographic/region margins, climate, donor richness/native fractions; host adds both overlap predictors; flora adds excess flora distance; both adds them together; both_tree_replaces_taxonomy removes genus/family indicators. Deleting a provenance group rebuilds donor profiles and restricts to the original common-pair universe. Report standardized (within-web weighted predictor scale) point slopes separately from raw coefficient deletion ranges. No held-out predictive test was added in Analysis-071.

**Table R11b. Matched common-pair associations and original numerical-reference sensitivity.** All entries are coefficient estimates, not causal path coefficients; deletion ranges are on the raw coefficient scale, not intervals around standardized values. The 64-draw original is the primary recorded analysis. The registered 512-draw sensitivity is a complete structured calculation recovered from a failed workflow, not an independent replication or replacement primary.

| Reference / weight | Predictor | Separate addition, standardized | Both added, standardized | Raw deletion range |
|---|---|---:|---:|---|
| 64 draws / equal_pair | donor_host_overlap | +0.024918 | +0.026286 | [+0.074757, +0.409133] |
| 64 draws / equal_pair | flora_excess_distance | -0.029002 | -0.030347 | [-4.672477, -1.708034] |
| 64 draws / equal_pair | precip_w1_1000mm | — | -0.022928 | [-0.653760, -0.168902] |
| 64 draws / equal_pair | patristic_distance | — | +0.008068 | [-0.000094, +0.000438] |
| 512 draws audited / equal_pair | donor_host_overlap | +0.024115 | +0.025438 | [+0.069257, +0.407911] |
| 512 draws audited / equal_pair | flora_excess_distance | -0.028288 | -0.029348 | [-4.478337, -1.570171] |
| 512 draws audited / equal_pair | precip_w1_1000mm | — | -0.023515 | [-0.678355, -0.195978] |
| 512 draws audited / equal_pair | patristic_distance | — | +0.005702 | [-0.000126, +0.000394] |
| 512 draws audited / inverse_recurrence | donor_host_overlap | +0.020758 | +0.021649 | [+0.074205, +0.352451] |
| 512 draws audited / inverse_recurrence | flora_excess_distance | -0.020928 | -0.021555 | [-3.886451, -0.203696] |
| 512 draws audited / inverse_recurrence | precip_w1_1000mm | — | -0.021054 | [-0.538101, -0.260771] |
| 512 draws audited / inverse_recurrence | patristic_distance | — | -0.016086 | [-0.000567, +0.000645] |
| 64 draws / inverse recurrence | all | — | — | chain agreement failed; withheld |

The admitted common cohort contains 134 webs, 113 species, 25 genera, 639 distinct pairs, 2,151 pair rows, ten provenance groups and 15 studies. The original inverse-recurrence reference failed the .025 gate in two models (.026009 and .025331); no estimate from that weighting is substituted. Strict discovery exclusion retains 130 webs, 102 species, 545 pairs and nine groups, below the fixed ten-group gate in both runs. The original 512-draw workflow Execution-105 completed the calculation and emitted structured output before failing a whole climate receipt assertion (ZIP bytes 101473780 vs 101473610). All six verified decompressed climate member SHA256 hashes, all other non-outcome fields, common and deletion support agree. No artifact was uploaded. The audited output retains the original failure; the maximum chain differences are .004754/.006923 under equal-pair/inverse-recurrence weighting. Both raw host and flora deletion ranges retain their sign in the admitted longer-reference panels, as does precipitation distance. These conditional associations do not establish causal independence or additional prospective prediction. Native opportunity overlap is not a substitute for recorded host overlap.

**Table R11c. Distinct precursor cohorts and adverse outcomes.** Do not pool these or count them as independent replicates.

| Panel | Webs / species / pairs / groups | Matched result | Limitation |
|---|---|---|---|
| Analysis-069 host–tree | 135/117/676/10 | Raw donor overlap +0.068807 → +0.065979 (equal pair); +0.142300 → +0.132901 (inverse recurrence) | Equal-pair deletion crosses zero; strict nine groups; no prospective prediction |
| Analysis-070 flora–tree | 141/197/1049/10 | Standardized flora -0.027789 → -0.026794; -0.037323 → -0.038242 | Full tree model worse than core in held-out MSE; strict nine groups |
| Analysis-071 common pair | 134/113/639/10 | Host positive, flora negative in equal pair | 64-draw inverse recurrence withheld; strict nine groups |
| Analysis-072 numerical sensitivity | same common support | Same directional associations under both weights | Complete stdout audited after original workflow failure; no artifact or independent replication |

### R15.3. Sources and full panel extract

The exact original aggregate receipts are retained under `sources/`; the extraction CSVs under `data/` preserve all 12 morphology configurations and every admitted/withheld model/weight/scope slot in the four geographic diagnostic receipts. Their raw and standardized coefficients are intentionally separate. No full artifact ZIP was independently downloaded in this revision. Source biological data were not accessed or copied.

- Analysis-068: original receipt (Evidence-039), exact Git blob `Revision-088`.
- Analysis-069: original receipt (Evidence-040), exact Git blob `Revision-089`.
- Analysis-070: original receipt (Evidence-041), exact Git blob `Revision-090`.
- Analysis-071: original receipt (Evidence-042), exact Git blob `Revision-091`.
- Analysis-072: original receipt (Evidence-043), exact Git blob `Revision-092`.
- Dated bee tree source: [Dryad 10.5061/dryad.80gb5mkw1](https://doi.org/10.5061/dryad.80gb5mkw1), copied verified member provenance in original Analysis-069 (Zenodo 10.5281/zenodo.20525239). Patristic distance is a covariate, not an error covariance.
- Analysis-068 design and result (Evidence-044); Analysis-071 common-pair design and result (Evidence-045).

**Interpretation:** distinguish (i) measured phenotype resemblance, (ii) recorded resource-repertoire overlap, and (iii) regional distribution of recorded resources. These diagnostics support incomplete correspondence and plausible contextual structure, but they are not a test of why the main remote portfolio ranking reverses. Retain the primary local, geographic-mask and recorded-donor and all subsequent diagnostic and source-support outcomes and original claim ceilings.

## R16. Exclusive versus duplicate donor resource representation by a fixed pair

**Evidence boundary.** This post-result partition uses only the already successful Analysis-060 run Execution-095 (Evidence-029) with the pinned aggregate receipt (Evidence-046) (exact Git blob `Revision-081`). No empirical analysis, model fit, resampling, data download or existing workflow was rerun. The original Analysis-060 donor-resource eligibility, training exclusions, two-candidate budget, local-degree strata and F/U resource denominators are unchanged.

For each eligible donor comparison, let R denote the weighted fraction of the anchor's shared recorded resource set U linked to at least one selected candidate (`remote_links`), D the fraction with links recorded to **both** candidates (`remote_double`), S = R − D the fraction linked to **exactly one**, and Z = 1 − R the fraction with neither recorded. Then Z + S + D = 1 and ΔR = ΔS + ΔD. These exact arithmetic identities hold under the original hierarchical averaging and tie handling. Plant *identities*, not visits or distinct edges, are the denominator; a missing record is not confirmed ecological absence.

The primary validation/no-family/equal-anchor comparison had morphology-selection S=16.6528%, D=1.2989%, R=17.9517%; joint-selection S=21.6276%, D=2.3605%, R=23.9881%. Thus joint minus morphology was **+4.9748 percentage points in exactly-one recorded links** and **+1.0616 points in dual-candidate links**, summing to the original +6.0364-point remote union difference. The partition accounts arithmetically for 82.4% and 17.6% of the *between-rule difference*; these terms are not mechanism shares. The 2.3605% of U represented by both joint-selected candidates is small even in the positive comparison. Candidate-any donor recording differed by +15.4750 points in the same receipt, so recording extent and resource use cannot be independently attributed.

**Table R12. Joint-minus-morphology donor resource partition across the eight original Analysis-060 specifications (percentage points).** V and S denote validation and strict provenance scopes. “Family count” matches the number of candidates sharing the anchor family (not a phylogenetic reference). E and I denote equal-anchor and inverse-anchor-recurrence weighting. Both-candidate ranges are the original archived extrema of fixed-comparison focal-provenance or focal-block deletions. For exactly-one, the stored aggregate provides only marginal extrema of R and D; **each displayed envelope conservatively encloses** aligned deletion differences: [min ΔR − max ΔD, max ΔR − min ΔD]. An envelope's endpoints need not represent any single deletion. They are not confidence intervals, tests, or eight independent replications.

| Scope | Family count | Weight | Δ union | Δ exactly-one | Δ both | Exactly-one: group envelope | Exactly-one: block envelope | Both: group range | Both: block range |
|---|---|---|---:|---:|---:|---|---|---|---|
| validation | all | E | +6.0364 | +4.9748 | +1.0616 | [4.2979, 5.8348] | [3.3069, 5.5629] | [0.8081, 1.1488] | [0.9988, 1.1968] |
| validation | all | I | +6.3572 | +5.1468 | +1.2105 | [4.4554, 5.9545] | [3.1240, 5.8042] | [0.9141, 1.3130] | [1.1265, 1.3809] |
| validation | family | E | +5.1638 | +4.3428 | +0.8211 | [3.5802, 5.0418] | [3.3186, 5.4582] | [0.7169, 0.8847] | [0.7626, 0.9413] |
| validation | family | I | +5.4297 | +4.4753 | +0.9545 | [3.6789, 5.1727] | [3.1501, 5.7341] | [0.8300, 1.0315] | [0.8628, 1.1025] |
| strict | all | E | +5.8957 | +4.6018 | +1.2939 | [3.5895, 5.5277] | [2.8005, 5.7235] | [0.9455, 1.4089] | [1.1807, 1.4900] |
| strict | all | I | +5.9312 | +4.5118 | +1.4194 | [3.3821, 5.4436] | [2.4237, 5.6361] | [1.0581, 1.5776] | [1.2969, 1.6591] |
| strict | family | E | +6.1873 | +5.2239 | +0.9634 | [4.1056, 6.0090] | [4.1880, 6.5401] | [0.7998, 1.0443] | [0.8894, 1.1242] |
| strict | family | I | +6.2273 | +5.1570 | +1.0703 | [3.9902, 5.8898] | [3.9392, 6.5559] | [0.8580, 1.1820] | [0.9657, 1.2643] |

Both exactly-one and both-candidate joint-minus-morphology contrasts had positive point estimates and positive group/block deletion lower bounds in all eight specifications. The corresponding exactly-one point estimates ranged from +4.3428 to +5.2239 points; the dual-candidate increments ranged from +0.8211 to +1.4194. This is a within-source resource-record partition, not a demonstration of functional backup, causal niche complementarity or effective pollen delivery.

The primary original-cohort **joint-minus-individual** remote difference, a comparator from the same source, partitions +2.2575 points into +1.9491 points (exactly one) and +0.3083 points (both); its validation spatial-block deletion ranges for D cross zero. Analysis-063's fixed-hit/donor-record-vector comparisons use a separate all-bee population and changed individual training score; their small and nonrobust conditioned increments remain limiting results, not biological validation of dual-link coverage or evidence of causal attenuation.

**Optional structural identity, not compensation.** If one of two *frozen recorded* candidate link rosters is removed with probability 1/2 without any ecological adjustment, expected remaining coverage of U is D + S/2 = (R+D)/2: 9.6253% for morphology and 13.1743% for joint selection, a descriptive +3.5490-point difference. This is a re-expression of saved links, not observed removal, induced rewiring, ecological rescue, temporal insurance, species extinction or measured maintenance of function.

**Figure R8. Exactly-one and dual-candidate recorded coverage in eight Analysis-060 specifications.** Joint-minus-morphology differences for the same donor-resource plant identities U are partitioned into links recorded for exactly one selected candidate (blue) or both candidates (orange). Bars sum to the recorded donor-link union contrast. Validation/strict scope, anchor-family-count matching and equal-anchor/inverse-recurrence weighting define the eight overlapping sensitivity specifications, not independent replications. Whiskers display provenance-component deletion extrema (dual-candidate) or conservative envelopes from separately stored extrema (exactly-one); see Table R12 for the original block ranges. These records do not demonstrate functional compensation or effective pollination.

The full 32 archived rule means (Evidence-047) and 24 pairwise contrasts including conservative bounds (Evidence-048) permit all calculations to be audited. Figure R8 (Evidence-049) shows the eight joint-minus-morphology components. The original Analysis-060 +4.3558-point links-absent-from-projection term remains a *different partition* of the same remote outcome and must not be added to this +6.0364-point union total.

## R17. Collective recorded breadth and duplicated coverage

**Post-result arithmetic diagnostic; not an independent analysis or a prespecified test.** For fixed eligible donor U and candidate sets A and B intersected with U, define R = |A ∪ B|/|U|, D = |A ∩ B|/|U|, T = (|A| + |B|)/|U|. T = R + D; R = T − D; mean individual coverage = T/2. These linear identities hold after the original weights and tie averaging. T counts duplicate links twice. Pooled D/R is a ratio of weighted means, not a mean pair Jaccard or intrinsic niche-overlap estimate; R/T is its algebraic counterpart, not ecological efficiency. Eligibility, F/U, weights and all eight overlapping configurations are unchanged.

**Table R13a. Primary recorded donor means.**

| Selection | Union R (%) | Both D (%) | Sum T (percentage units) | Mean individual T/2 (%) | Pooled D/R (%) | R/T (%) |
|---|---:|---:|---:|---:|---:|---:|
| uniform | 16.5840 | 0.9759 | 17.5599 | 8.7800 | 5.8847 | 94.4424 |
| morphology | 17.9517 | 1.2989 | 19.2507 | 9.6253 | 7.2355 | 93.2527 |
| individual_niche | 21.7307 | 2.0522 | 23.7828 | 11.8914 | 9.4437 | 91.3712 |
| joint_niche | 23.9881 | 2.3605 | 26.3486 | 13.1743 | 9.8403 | 91.0413 |

The primary joint-minus-morphology +6.0364 pp equals +7.0980 summed individual percentage units minus +1.0616 pp duplicate coverage. Pooled D/R increases by 2.6047 pp; R/T decreases by 2.2114 pp. R16's exactly-one term does not establish reduced overlap.

**Table R13b. All eight joint-versus-morphology and joint-versus-individual configurations.** Sum envelopes conservatively combine separately archived deletion extrema, not aligned extrema or confidence intervals.

| Comparison | Scope | Family match | Weight | ΔR (pp) | ΔT (percentage units) | ΔD (pp) | Δ(D/R) (pp) | Δ(R/T) (pp) | ΔT group envelope | ΔT block envelope |
|---|---|---|---|---:|---:|---:|---:|---:|---|---|
| joint_minus_morphology | validation | off | equal_anchor | 6.0364 | 7.0980 | 1.0616 | 2.6047 | -2.2114 | [6.2548, 7.7917] | [5.5025, 7.7585] |
| joint_minus_individual | validation | off | equal_anchor | 2.2575 | 2.5658 | 0.3083 | 0.3966 | -0.3299 | [2.0770, 2.9880] | [0.7685, 2.9812] |
| joint_minus_morphology | validation | off | inverse_anchor_recurrence | 6.3572 | 7.5677 | 1.2105 | 3.0575 | -2.5869 | [6.6826, 8.1816] | [5.6314, 8.3116] |
| joint_minus_individual | validation | off | inverse_anchor_recurrence | 3.5275 | 4.0416 | 0.5140 | 0.7217 | -0.5976 | [3.2786, 4.5485] | [2.0367, 4.5389] |
| joint_minus_morphology | validation | on | equal_anchor | 5.1638 | 5.9849 | 0.8211 | 2.6999 | -2.3744 | [5.1818, 6.6434] | [5.0225, 7.1621] |
| joint_minus_individual | validation | on | equal_anchor | 1.8281 | 2.0762 | 0.2480 | 0.5521 | -0.4758 | [1.5380, 2.6852] | [0.6665, 2.8290] |
| joint_minus_morphology | validation | on | inverse_anchor_recurrence | 5.4297 | 6.3842 | 0.9545 | 3.2138 | -2.8248 | [5.5405, 7.0343] | [5.1153, 7.6994] |
| joint_minus_individual | validation | on | inverse_anchor_recurrence | 2.8556 | 3.2610 | 0.4055 | 0.9244 | -0.7952 | [2.5479, 4.0237] | [1.6786, 3.9614] |
| joint_minus_morphology | strict | off | equal_anchor | 5.8957 | 7.1896 | 1.2939 | 3.5213 | -2.9785 | [5.9439, 7.8821] | [5.4711, 8.3941] |
| joint_minus_individual | strict | off | equal_anchor | 1.4712 | 1.7785 | 0.3073 | 0.6479 | -0.5337 | [1.2874, 2.2962] | [0.5627, 2.3238] |
| joint_minus_morphology | strict | off | inverse_anchor_recurrence | 5.9312 | 7.3506 | 1.4194 | 3.9728 | -3.3524 | [6.0178, 8.0793] | [5.3797, 8.5922] |
| joint_minus_individual | strict | off | inverse_anchor_recurrence | 2.3840 | 2.8863 | 0.5023 | 1.0553 | -0.8669 | [2.2885, 3.4977] | [1.5431, 3.4466] |
| joint_minus_morphology | strict | on | equal_anchor | 6.1873 | 7.1507 | 0.9634 | 2.8838 | -2.5358 | [5.9497, 7.8531] | [6.2016, 8.5538] |
| joint_minus_individual | strict | on | equal_anchor | 1.7791 | 2.0676 | 0.2885 | 0.7066 | -0.6087 | [1.5850, 2.3832] | [1.4559, 2.3127] |
| joint_minus_morphology | strict | on | inverse_anchor_recurrence | 6.2273 | 7.2976 | 1.0703 | 3.3506 | -2.9494 | [6.0302, 7.9298] | [6.1691, 8.7858] |
| joint_minus_individual | strict | on | inverse_anchor_recurrence | 2.5250 | 2.9508 | 0.4258 | 1.0701 | -0.9219 | [2.4231, 3.3588] | [2.1922, 3.2367] |

For both contrasts ΔT and Δ(D/R) are positive in 8/8 overlapping point comparisons; all joint-minus-morphology ΔT group/block lower envelopes are positive. Aligned deletion means were unavailable for D/R and R/T; exact ratio deletion sensitivity is not estimated. Exposure, recording, generalism and resource use remain intertwined. Full 32 means (Evidence-050) and 24 pairwise contrasts (Evidence-051) are retained. Pinned R17 audit (Evidence-052); Analysis-060 receipt (Evidence-046).

## R18. Limits of conditional overlap and cross-region identity persistence

These two subsequent, separately registered diagnostics use the pinned Analysis-063 all-bee network-only source, not the unavailable original morphology cohort. Neither is independent biological replication nor directly retests Analysis-060.

### R18.1 Exact realized target-hit matching (Analysis-073)

Sorted pair signatures fix candidate focal degrees, donor occurrence and total-degree vectors, training target hits and each realized donor U-hit count. At fixed T the union difference equals the negative duplicate-coverage difference. The secondary condition also fixes realized focal U hits. Joint training-union selection is compared with tied individual/uniform selection. This is outcome-conditioned descriptive accounting, not prospective prediction or a causal test. Original support requirements and weights are unchanged.

**Table R14a. All eight exact-hit configurations.** NE = not estimated; ranges are not confidence intervals.

| Scope | Fixed realized hits | Weight | Focal/donor webs | Focal/donor blocks | Matched strata | Training and donor D vary (count) | Training and donor D vary (weighted %) | Training ΔR (pp) | Remote ΔR (pp) | Both-role group deletion range (pp) | Focal block deletion range (pp) | Status |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| validation | remote_target_hits | equal anchor | 326/482 | 14/16 | 23138 | 1 | 0.001335 | 0.657935 | 0.000334 | [0.000000, 0.000631] | [0.000000, 0.000668] | descriptive |
| validation | remote_target_hits | inverse recurrence | 326/482 | 14/16 | 23138 | 1 | 0.003633 | 0.765529 | 0.000908 | [0.000000, 0.001189] | [0.000000, 0.001768] | descriptive |
| validation | both_context_target_hits | equal anchor | 292/466 | 14/16 | 17428 | 0 | 0.000000 | 0.673367 | 0.000000 | [0.000000, 0.000000] | [0.000000, 0.000000] | descriptive |
| validation | both_context_target_hits | inverse recurrence | 292/466 | 14/16 | 17428 | 0 | 0.000000 | 0.756343 | 0.000000 | [0.000000, 0.000000] | [0.000000, 0.000000] | descriptive |
| strict | remote_target_hits | equal anchor | 247/382 | 11/15 | 20147 | 0 | 0.000000 | NE | NE | NE | NE | insufficient_support |
| strict | remote_target_hits | inverse recurrence | 247/382 | 11/15 | 20147 | 0 | 0.000000 | NE | NE | NE | NE | insufficient_support |
| strict | both_context_target_hits | equal anchor | 223/372 | 11/15 | 15070 | 0 | 0.000000 | NE | NE | NE | NE | insufficient_support |
| strict | both_context_target_hits | inverse recurrence | 223/372 | 11/15 | 15070 | 0 | 0.000000 | NE | NE | NE | NE | insufficient_support |

Only one of 23,138 primary validation strata varies in donor overlap and training score (12,106 vary in training score). Its weighted mass is 0.001335%/0.003633%; both deletion ranges include zero. Both-context matching leaves 17,428 strata with no donor-overlap variation, so exact zero is structural. The paired context contrast comes from the focal difference, not a remote gain. Four strict panels fail focal-block support (11/12). Changed cohorts preclude causal attenuation claims. The exact-matching ladder is closed without relaxation. An initial workflow failed a synthetic assertion before source intake; a technical-only correction preceded the successful run. Protocol and verified result (Evidence-053); run Execution-106 (Evidence-054); receipt (Evidence-055).

### R18.2 Recurrent bee-pair differential-use persistence (Analysis-074)

Same versus exchanged recurrent bee identities are compared on plants recorded by other bees in two separated webs. Background records are not measured floral supply. The primary alignment residual uses an exact within-joint-background-degree reference and a registered >=10% weighted informative-mass gate. No threshold relaxation or unstratified rescue is allowed.

**Table R14b. All four variation-support configurations.** Unstratified fractions are census only.

| Scope | Weight | Selected web-pair rows | Retained rows (shared U≥2) | Webs | Bee pairs | Informative rows | Informative bee pairs | Informative groups | Unweighted informative fraction | Weighted degree-stratified informative fraction | Weighted unstratified informative fraction (census only) | Effect |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| validation | pair | 98,556 | 49,440 | 569 | 5,407 | 4,901 | 1,738 | 14 | 9.913% | 7.777% | 22.490% | NE |
| validation | dyad | 98,556 | 49,440 | 569 | 5,407 | 4,901 | 1,738 | 14 | 9.913% | 6.548% | 25.122% | NE |
| strict | pair | 71,678 | 38,317 | 433 | 4,869 | 3,301 | 1,313 | 13 | 8.615% | 6.336% | 21.456% | NE |
| strict | dyad | 71,678 | 38,317 | 433 | 4,869 | 3,301 | 1,313 | 13 | 8.615% | 6.291% | 26.172% | NE |

Ordinary support and informative pair/group counts pass, but weighted primary variation fails in all four configurations (6.291–7.777%). Effect means, deletion ranges and environmental slopes were withheld; these are not zero or nonsignificant results. The 10% criterion is a registered design requirement, not a universal biological threshold. Protocol and verified result (Evidence-056); run Execution-107 (Evidence-057); receipt (Evidence-058).

Both empirical receipts derive from successful structured job logs; archive digests were reported by GitHub, not independently recomputed here. This revision does not rerun analyses, acquire sources, change support gates or modify the original figures.

## Supplementary figure legends

### Figure M1. Taxonomic composition and limits

A partitions matched full-web gain and separately shows the rebuilt non-Bombus result. B shows the rarefied nearest-size widening (group-only interval) and general tail contrast (crossed interval), distinct questions on different support.

### Figure M2. Measured morphology and reproductive prediction

Separate axes for joint and residual half-energy gains. Overall intervals are conditional garden bootstrap intervals; plant-pair means are descriptive. Negative held-garden-out MSE gains mean worse prediction. No pooled cross-source effect.

### Figure M3. Hummingbird morphology and finite-web boundary

A: the hummingbird distinct-pair bill-length gain with crossed reference-component × plant-genus interval. B: separate network medians of B/T, excluding T=0; descriptive only. C: exact capacity outcomes for all 19 Caribbean carrier webs; the 15 invariant cases include five with only one admissible matrix and ten with multiple matrices and positive B. A and B/C use different estimands and eligibility rules; the regional primary gate is not relaxed.

### Figure M4. Local and cross-site size continuity

Positive gains indicate lower mean absolute log2 ITD distances than fixed-margin references. Cross-site references also preserve shared-visitor counts. Within-plant and cross-site panels use different comparison units. Crossed source-component × plant-genus intervals for the gains and survey-group intervals for recurrence; separate-site analyses use complementary coordinate partitions. 

### Figure M5. Reciprocal plant identity and normalized morphological alignment

Same and exchanged plant identities use identical four exclusive visitor rosters. Relative size and binary Bombus contrasts have different units. Normalized CDF alignment uses nonzero local separations, with crossed sensitivity ranges rather than calibrated population intervals. Same-month and strict-roster limitations are retained. 

### Figure M6. Taxonomic reference and Bombus composition

(A) Observed signed reciprocal ITD gain (0.136224) and exact coherent within-family–genus label expectation (0.127285). The observed-minus-expectation residual is 0.008939 with crossed sensitivity [−0.029378, 0.044471]; P = .205. The 93.4% ratio is arithmetic. (B) Unchanged-network cross-site gain on common class support (0.109119), partitioned into Bombus status composition (0.066223) and within-class distance contrast (0.042896); their crossed intervals use the original resampling. Panels use different comparisons, not independent estimates of one fraction. No causal attribution or phylogenetic variance partition.

### Figure R1. Candidate selection and resource denominators

**(A)** Four unchanged rules compare portfolios containing two distinct bee species within exact local-degree strata: uniform averaging over eligible portfolios, morphological proximity using the retained intertegular-distance (ITD) and hair phenotype, the mean similarity of the two candidates' separate resource repertoires to the anchor, and coverage of the anchor's training repertoire by the union of the candidates' repertoires. For the donor-link comparison, the resource bank excludes the entire focal and donor provenance components. Candidate selection conditions on the focal roster and recorded degree, and tied optima are averaged. The secondary matching rule fixes the number of candidates sharing the anchor's family, rather than matching every candidate family identity. **(B)** Local coverage uses the set *F* of resource identities recorded for the anchor in its focal web. *L*₁ and *L*₂ denote the candidates' recorded local resource sets. **(C)** Donor recorded-link coverage uses *U*, the subset of *F* also recorded from admitted bee visits in the donor web; *D*₁ and *D*₂ denote the candidates' recorded donor resource sets. Donor webs belong to a different provenance component and a nonadjacent 500-km block, have no recorded anchor, and contain at least two shared resource identities. The primary supported comparison contains 464 focal webs, 448 donor webs, 93 anchor species and 14 focal/donor provenance components. **(D)** The two endpoints differ in their denominators and conditioning. Their selection-rule rankings can be compared descriptively, but the design does not isolate a causal effect of spatial scale. Recorded nonoccurrence is not confirmed absence, and recorded links do not measure pollen delivery, temporal replacement or compensatory function. This is a conceptual design diagram, not a simulated or observed network example.

### Figure R2. Geographic complementarity of fixed portfolios

This earlier geographic comparison supplies context for the resource-selection results in Figure R9 and Figure R3; it uses a distinct genus-allocation contrast.

**(A)** Descriptive mean coverage of donor geographic units in which the focal target was not recorded, comparing two distinct congeneric candidates with a congeneric–other-genus pair. Candidates were matched on the frozen morphological-distance and outside-scored-region recorded-breadth criteria; candidate number was fixed at two. European bees covered 56.14% versus 64.69% of eligible donors (34 focal 500-km blocks, 447 retained focal-target rows). Native plants covered 27.73% versus 31.82% (31 focal native regions, 324 retained focal-target rows). These are separate source frames with different geographic units and trait proxies, not independent replications of a common cross-taxon effect size. **(B)** Exact pair-product and pair-covariance contributions to mixed-minus-congeneric coverage: +5.39 and +3.16 percentage points for bees (total +8.55), and +2.89 and +1.20 points for native plants (total +4.09). For candidate *i*, *X*ᵢ = 1 when it is not recorded in a scored donor, and *q*ᵢ = E(*X*ᵢ); fixed-pair coverage is 1 − *q*ᵢ*q*ⱼ − Cov(*X*ᵢ,*X*ⱼ). The plotted pair-product component averages products over distinct candidate pairs rather than substituting a squared mean. Positive covariance-contrast counts (31/34 bee and 25/31 plant focal units) refer to the difference between candidate allocations, not the sign of each allocation's raw covariance. The corresponding leave-one-focal covariance ranges are 2.90–3.30 and 0.85–1.31 points. These ranges assess sensitivity to focal units and are not confidence intervals. The regional coverage result supplies geographic context for the resource-niche comparisons; it does not establish effective pollination or actual functional compensation.

### Figure R3. Recorded donor-link sensitivities

Joint-minus-morphology differences in (A) focal recorded resource coverage, (B) recorded donor links to U, and (C) donor links to U absent from the local-link projection. All portfolios contain exactly two candidates and are compared within exact focal-degree strata. The eight rows cross validation versus strict scope, optional matching of the number of candidates sharing the anchor family, and equal-anchor (E) versus inverse-anchor-recurrence (I) weighting. Strict scope excludes discovery-linked provenance components from both evaluation and host-repertoire training. These are eight sensitivity specifications, not eight independent replications. Points are saved contrasts; solid and dashed lines show deletion of focal provenance groups and focal spatial blocks, respectively. Training banks and selected comparisons are held fixed during these deletions, and ranges are not confidence intervals. Local coverage remains lower under joint selection, while recorded-remote and local-mask-absent coverage remain higher, across all eight specifications and their recorded deletion ranges. (D) Accounting of the primary remote contrast: +6.0364 pp ≈ +3.4840 pp in local-link mask coverage +4.3558 pp in links absent from that mask −1.8035 pp in mask-only links. Displayed terms are rounded separately; the identity is exact for unrounded stored values (R = M + N − M_only). The +4.3558 pp component is contained within, rather than additional to, the +6.0364 pp total. “Absent from the local mask” denotes a difference between spatial records, not a newly evolved or temporally acquired interaction. Donor eligibility conditions on anchor nonrecording and at least two shared recorded plant identities; 5,681 of 7,169 candidate anchor rows lacked an eligible donor. F and U have the meanings in Figure R9. Recorded interactions are not direct evidence of functional compensation.

### Figure R4. Local coverage sensitivities

Differences in held-out local resource coverage for (A) individual niche minus morphology, (B) joint niche minus morphology, and (C) joint niche minus individual niche. Rows cross validation or strict scope, optional same-family-count matching, and equal-anchor (E) or inverse-anchor-recurrence (I) weighting. Each point is an archived contrast; horizontal lines are fixed-comparison provenance-group deletion ranges, not confidence intervals. All configurations, including negative and zero-crossing outcomes, are retained. Individual-versus-morphology contrasts depend on weighting, whereas all joint-minus-morphology point estimates and deletion ranges are negative. The strict, family-matched, inverse-recurrence joint-minus-individual deletion range crosses zero. Neither the number of candidate portfolios nor the number of specifications represents independent replication. The outcomes condition on observed focal rosters and degrees and do not measure responses to actual removal.

### Figure R5. Geographic-mask sensitivities

Joint-minus-morphology differences in (A) local recorded resource union, (B) any candidate's geographic recording, and (C) geographically masked local-resource coverage. The matching factor is exact geographic margins—candidate donor-record counts jointly matched with focal local degrees—not family-count matching. Rows cross validation or strict scope, degree-only or degree-plus-geographic-margin strata, and equal-anchor (E) or inverse-anchor-recurrence (I) weighting. Solid and dashed lines denote provenance-group and focal-block deletion ranges. All are descriptive fixed-comparison sensitivities, not confidence intervals. All eight masked-coverage point contrasts are negative, but the equal-anchor primary contrast and additional unmatched strict contrasts have deletion ranges crossing zero. All four exact-geographic-margin configurations retain negative masked-coverage deletion ranges. More candidate records therefore do not by themselves establish retained resource identities, recorded remote links, or functional insurance.

### Figure R6. Inherited geographic diagnostics

(A) Retrospective common-anchor diagnostic with identical realized second-candidate nonrecording counts. (B) Four-way near/far specificity contrast on matched focal targets. Horizontal ranges are leave-one-focal sensitivity ranges, not confidence intervals. Unsupported plant and host-candidate panels are reported as missing, never as zero. The near-specific positive hypothesis is not supported.

(C) Five-fold region-record masking: training-only candidate matching, fixed unique-focal and fold gates. Bees 4/12 unique focals and 0/5 qualifying folds; plants 17/30 and 5/5. Both support gates failed; no held-out coverage effect is estimated. Repeated focal-fold rows do not increase the unique focal count.

This diagnostic uses the archived numerical content shown in Figure R6; no estimator or numerical value has been changed.

### Figure R7. Local complementarity and record accounting

(A) Broad geography versus same-window other-flower complementarity, primary and discovery-component exclusion; leave-group ranges are not confidence intervals. (B) Exact conditional-reference coefficient accounting. The residual under status plus background richness is sensitive to weighting and provenance deletion. Overall observed coverage is below the conditional reference, despite a positive cross-link slope. No actual function or causal mediation claim.

(C) The focal-row-richness-preserving finite-chain reference reproduces the observed local coefficient; all four residual deletion ranges span zero. Uniform pair mean coverage equality follows from fixed row sums, not ecological compensation. The values are retained from the pinned prior integrated figure, without rerunning its reference analysis.

Figure R7 retains the archived numerical results; these diagnostics concern a different response and cohort from the donor-link portfolios.

## Source and interpretation notes

The three local, geographic-mask and recorded-donor receipts and complete long-form table are retained in the author-side archive. Anonymous access to the underlying receipts and table remains to be established before submission. Statistical deletion ranges are sensitivities, not confidence intervals. Displayed terms are rounded independently; exact identities refer to unrounded stored values. All percentages involving resource links refer to fractions of plant identities covered, not counts of visits or distinct bee–plant edges.

The primary figure panels retain the local, geographic-mask and recorded-donor observation frames. The distinct all-bee fixed-marginal diagnostic, measured-resource cases, unestimated follow-up tests and local morphology comparison are reported separately in supporting Tables R4–R10; their different endpoints and units are not pooled into these figures. Table R10A–C, in Supporting Information R14, preserves the archived bee and hummingbird local distances, the bee genus expectation and descriptive residual, and the unestimated bird-genus quantities. The local morphology comparison is reported separately from the portfolio figures.

### Figure R8. Exclusive and duplicated donor resource representation

Joint-minus-morphology differences for the same donor-resource plant identities U are partitioned into links recorded for exactly one selected candidate (blue) or both candidates (orange). Bars sum to the recorded donor-link union contrast. Validation/strict scope, anchor-family-count matching and equal-anchor/inverse-recurrence weighting define the eight overlapping sensitivity specifications, not independent replications. Whiskers display provenance-component deletion extrema (dual-candidate) or conservative envelopes from separately stored extrema (exactly-one); see Table R12 for the original block ranges. These records do not demonstrate functional compensation or effective pollination.


### Figure R9. Portfolio rankings across recorded resource contexts

(A) Local plant-identity coverage under four rules: 595 webs and 142 anchor species. (B) Candidate-any geographic recording and geographically masked focal-resource coverage: 571 webs, 121 anchors and 17 focal blocks. Geographic recording and projected resource use are different endpoints. (C) Joint-minus-morphology masked-coverage contrasts in validation scope, with exact focal-degree strata or additional matching of candidate donor-record counts. E and I denote equal-anchor and inverse-anchor-recurrence weights. Solid and dashed ranges delete provenance groups and focal blocks, respectively. (D) Focal and recorded-donor coverage on the same conditional cohort of 464 focal webs, 448 donor webs and 93 anchors. Focal coverage uses all anchor resources F; donor coverage uses the shared recorded subset U. This denominator difference prevents interpreting the ranking change as an isolated effect of spatial scale. Raw means have no uncertainty intervals in the saved outputs. Deletion ranges are descriptive sensitivities. These endpoints count plant identities, not visits, bee–plant edges or measured pollination.
