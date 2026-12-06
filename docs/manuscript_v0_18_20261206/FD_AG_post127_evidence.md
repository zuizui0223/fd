## S8. Joint versus individual resource selection in the original remote-transfer comparisons

The joint-versus-individual contrast isolates a change in the selection objective within the original PR127 comparisons. Both rules select two candidates from the same focal rosters and exact local-degree strata. The individual rule maximizes the mean training Sørensen similarity of the two candidates to the anchor; the joint rule maximizes coverage of the anchor's training plant repertoire by their union. Optional family matching fixes the number of candidates that share the anchor's family. The underlying source records, candidate budgets, training exclusions, donor selection and evaluation weights are unchanged.

Table S4 reports contrasts already contained in the successful PR127 aggregate, reorganized in PR130. These are additional contrasts from the same observations, rather than new experiments or independent validation. Across all eight specifications, joint selection had lower focal coverage and higher recorded remote coverage than individual selection. The primary remote difference was +2.25746 percentage points (pp), and all saved focal-provenance and focal-block deletion ranges for remote coverage remained positive. Focal coverage uses all locally recorded anchor plant identities, F, whereas remote coverage uses the subset U also recorded in the donor web. Consequently, their different signs describe a conditional ranking difference across recorded resource contexts; they do not estimate the effect of changing spatial scale on an otherwise identical outcome.

For descriptive accounting, let A denote the weighted fraction of donor comparisons in which at least one candidate is recorded, R the weighted remote resource coverage, and C=R/A. The pooled identity R=AC permits the symmetric difference decomposition ΔR=ΔA(C₁+C₀)/2+ΔC(A₁+A₀)/2. In the primary joint-versus-individual comparison, the occurrence-record term was +1.65496 pp and the conditional-coverage term +0.60251 pp. These arithmetic terms do not identify causal pathways or independent contributions; the conditional samples can differ. A measures documented candidate recording rather than true ecological availability.

**Table S4. Joint-minus-individual coverage contrasts and arithmetic accounting in all eight original PR127 specifications.** E, equal-anchor weighting; I, inverse-anchor-recurrence weighting. All numeric entries are percentage points. The final two columns are fixed-comparison deletion sensitivity ranges, not confidence intervals. “Strict” excludes discovery-linked provenance components; family count refers to the number of candidates sharing the anchor family. Terms are rounded separately; the accounting identity is exact for the unrounded stored values.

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

**Source record.** Values are archived in the [PR130 synthesis receipt](https://github.com/zuizui0223/fd/blob/aa08e560b6034cf4949844956180a4cfaddec470/results/20261203_regional_lineage_shock/resource_niche_verified_synthesis_20261206.json) (Git blob `acef3589c9b9093c04d508d907ec31846ef1784a`) and documented in its [evidence synthesis](https://github.com/zuizui0223/fd/blob/aa08e560b6034cf4949844956180a4cfaddec470/docs/FD_RESOURCE_NICHE_VERIFIED_SYNTHESIS_20261206.md). The underlying PR127 analysis is run [47606118016](https://github.com/zuizui0223/fd/actions/runs/47606118016), with original receipt blob `0ccec16a089bfa781f9a0ecef722a9a47239cf17`. No new biological analysis was used to construct this table.

## S9. Resource-repertoire combinations at fixed individual overlap and donor-record patterns

### S9.1. Network-only cohort and common resource denominator

This post-result diagnostic (PR131) uses all validated bee records in the original EuPPollNet compilation, rather than the complete measured-trait cohort used in PR127. The source frame contains 439,009 validated linked rows, 512 bee species, 821 plant identities and 15 provenance groups. Site–year–study webs required at least five bee species and five plant labels, yielding 634 eligible webs in 17 spatial blocks. Blocks were constructed at 500 km in EPSG:6933, rather than from PR127's external occurrence grid. This diagnostic uses neither the EuPollTrait morphology source nor the external Leclercq occurrence source. It therefore addresses a related, distinct conditional population and cannot provide an exact replay or an independent replication of PR127.

A focal anchor required at least two recorded plant identities. Eligible donor webs belonged to a different provenance component and a nonadjacent spatial block, lacked an anchor record, and contained at least two plant identities recorded for the focal anchor. Up to three donor components and four webs per component were retained using deterministic SHA256 ordering before candidate-specific outcomes were inspected. Candidate species came from the eligible focal roster, excluding the anchor; at most 24 were retained by a deterministic hash unrelated to the candidate score or donor outcome, with at least three candidates required before pair enumeration. Pairs were eligible only if at least one member was recorded in at least one selected donor web. This last restriction conditions retrospectively on documented donor recording.

Host-repertoire training excluded both the focal and donor provenance components. The strict scope additionally excluded discovery-linked components from training and both evaluation roles. Each species required a training profile from at least two remaining components and at least three plant identities. For each focal–donor comparison, U was the intersection of the anchor's focal plant set with the recorded donor plant set. Focal and donor outcomes both measured the fraction of identities in this same U covered by the candidate union. Thus a plant identity covered by both candidates contributes once to union coverage, rather than being counted as two candidate–plant edges.

### S9.2. Selection rules and matching conditions

The three selection rules were uniform averaging over eligible candidate pairs, individual resource overlap and joint resource coverage. For anchor training set T and candidate training sets Tₐ and Tᵦ, the individual objective was (|T∩Tₐ|+|T∩Tᵦ|)/|T| and the joint objective was |T∩(Tₐ∪Tᵦ)|/|T|. This individual objective differs from the mean Sørensen score used in PR127. Exact score ties were averaged.

Three nested matching conditions were specified. **Roster** fixed each candidate's focal local degree and complete binary record vector across the chosen donor webs. **Fixed hits** additionally fixed each candidate's number of training plant identities shared with the anchor. **Fixed hits + donor degree** further fixed each candidate's complete vector of donor-web degrees, defined as its total recorded plant identities in each donor web. Candidate signatures were matched jointly as sorted pairs of tuples, and each retained stratum required at least two distinct candidate portfolios. The donor-record-vector condition fixes the candidate-any-record outcome identically across rules. Within both fixed-hit conditions, the individual objective is tied by construction, so uniform and individual means coincide; they are not separate corroborating contrasts.

Weights were equal across strata within anchor–donor-component comparisons, donor components within anchors, and anchors within webs, with provenance/study/year/web weighting retained. The second weighting reduced repeated anchor-species influence using inverse recurrence normalized within webs. Support required at least 30 focal and donor webs, 10 focal and donor provenance groups, 12 focal and donor spatial blocks, 50 anchor species, 20 genera and 100 anchor–donor-component units. A training-information gate additionally required a weighted fraction of at least 0.10 of strata with differing individual and joint selections. Both-role provenance deletion removed a component from its focal and donor evaluation roles; focal-block deletion removed focal comparisons in one block. These procedures retained the training profiles and selected comparisons and produced descriptive sensitivity ranges, not refitted-model uncertainty intervals.

### S9.3. Results and comparison population

The primary fixed-hit condition retained 334 focal and 483 donor webs, 131 anchor species, 13 focal and 14 donor provenance groups, and 14 focal and 16 donor blocks. It contained 1,301 focal-web–anchor units, 2,260 anchor–donor-component units and 25,626 matched strata. The weighted informative-selection fractions were 0.5122 and 0.4435 for equal-anchor and inverse-recurrence weighting, respectively. Primary remote coverage was 23.3207% for individual/uniform selection and 23.4030% for joint selection, a difference of +0.08237 pp; the inverse-recurrence difference was +0.09815 pp. Both deletion schemes retained positive ranges for these remote differences. However, the paired context contrast—the difference between the remote and focal selection contrasts on the same U—had deletion ranges spanning zero under both weightings (Table S5b).

Adding exact donor-degree vectors retained 327 focal and 483 donor webs, 130 anchors, 1,276 focal-web–anchor units, 2,212 anchor–donor-component units and 23,353 strata. The equal-weight individual/uniform remote baseline changed to 21.1484%. Remote differences were −0.00748 and −0.00806 pp, with both deletion schemes spanning zero, although the training-union differences remained positive (Table S5). This additional matching changes the retained strata, units and their normalized weights. Its comparison with the primary condition is therefore not a causal attenuation estimate for a single fixed population. Recorded donor degree can reflect both ecological resource breadth and recording intensity.

Roster-only remote differences were near zero in the validation scope and negative in the strict scope. Strict fixed-hit and fixed-hit-plus-donor-degree comparisons had only 11 focal blocks and did not meet the unchanged minimum of 12; their archived outputs contain support information but no calculated effects. Overall, the small primary remote increment was not stable across the additional conditioning and did not provide a robust paired context increment. The diagnostic measures recorded resource coverage, not responses to removal, effective pollination or functional compensation.

**Table S5. Support and joint-minus-individual contrasts in all 12 fixed-marginal specifications.** E, equal-anchor; I, inverse-anchor recurrence. F/D indicates focal/donor. Effects are percentage points; context is the remote-minus-focal difference between selection rules, with the same U on both sides. Uniform and individual are identical only in the fixed-hit conditions. NE denotes not estimated because 11 focal blocks were available against a minimum of 12. Candidate portfolio rows and analytical specifications are not independent replicate counts.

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

**Table S5b. Remote and paired-context deletion ranges for every supported fixed-marginal specification.** All values are percentage points for joint minus individual. Provenance ranges delete components from both focal and donor evaluation roles; block ranges delete focal spatial blocks. These are fixed-comparison sensitivities, not confidence intervals. Unsupported specifications in Table S5 have no effect or range to report. The degree-conditioned context contrast is negative with a wholly negative focal-block range, while its provenance range spans zero; the full pattern is retained below.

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

**Source record.** The [fixed-marginal design](https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/docs/EXTERNAL_HOST_PORTFOLIO_FIXED_MARGINALS_20261206.md), [analysis implementation](https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/scripts/external_host_portfolio_fixed_marginals.py) and [complete aggregate receipt](https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json) are pinned to PR131 commit `45c1999b209fef681212ffe52355c92b0516e606`. The receipt Git blob is `ea4c57e8bb820b76ecdf561ee6cb240861318a02`. Successful run [47631551661](https://github.com/zuizui0223/fd/actions/runs/47631551661), job `146025035592`, used analysis head `35928b88f5ed4937e80ecb4fcf9cbd7ac5e373c8`. Tables S5–S5b format these stored aggregates without rerunning the analysis.

## S10. Measured floral geometry across recorded annual host turnover

### Source and comparison

This supplementary comparison used the original Villavicencio plant–pollinator workbook deposited by Chacoff, Vázquez & Lomáscolo (2020), associated with Peralta et al. (2020). The analysis used Dryad version 5, version ID 87009, and the archived member hash for `plant_pollinator_data.xlsx`. The same field source had already been used in Adaptive-gain. This comparison therefore adds a different endpoint on overlapping data, rather than an independent replication of that work or of the two-candidate portfolio analysis. The [protocol and complete result receipt][S10-protocol] identify the source and the successful execution; the [full aggregate receipt][S10-receipt] preserves all configurations, marginal-trait summaries and year-pair results.

The source contains six annual interaction matrices from 2006–2011, with 45 plant codes and 135 visitor codes. Forty-three plant codes had valid measured corolla length and aperture. Source codes, including morphotypes, were retained literally. Positive matrix entries defined recorded links; neither their magnitudes nor zeros were used to infer annual availability or true absence. Floral measurements were static source traits, standardized by equally weighted source-wide midranks. The source's separate pollen-tube measurements were not used in this temporal geometry endpoint.

For each unordered year pair and each pair of recurring visitor codes, all plant codes shared across the combined two-visitor host sets between years were removed. Each remaining visitor–year roster required at least two plants. The comparison therefore concerned nonoverlapping recorded host identities. Joint Gaussian-kernel similarity of corolla length and aperture was calculated for the same visitor identity across years and compared with similarity after exchanging visitor identities. The difference is a similarity contrast, not a coverage percentage or percentage-point effect. Marginal length and aperture comparisons, the product of marginal similarities and the joint-minus-product contrast were retained as descriptive diagnostics.

Visitor pairs were weighted equally within each year pair and year pairs equally in the primary comparison. A second weighting downweighted recurrent visitor pairs. The three scopes were all year pairs, adjacent years and the stricter 2008–2011 window. The latter excludes 2006–2007, when the source's site and observation-effort scope differed. All six configurations passed their predefined, single-region support requirements. These requirements were separate from the macroecological support gates used in the other resource-trait extensions.

### Results and sensitivity

Of 19,022 candidate visitor-pair/year-pair comparisons, 18,399 failed the exclusive-host requirement and 623 were retained. The primary configuration included six years, 15 year pairs, 42 visitor codes, 330 distinct visitor pairs and 43 plant codes. Mean joint similarity was 0.328006 for the same visitor identity and 0.326330 after identity exchange, giving a difference of +0.001677. The primary marginal contrasts were −0.004459 for corolla length and +0.001847 for aperture.

**Table S6. Joint floral-geometry alignment across all six temporal configurations.** Positive contrasts indicate greater cross-year similarity for the same visitor identity than for exchanged identities, conditional on the nonoverlapping host sets. Inverse recurrence weights repeated visitor pairs less heavily. Ranges are leave-one-year sensitivity ranges; they are not confidence intervals. Values are rounded from the archived receipt.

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

## S11. Held-out-farm prediction of genus-resolved carried-pollen composition

### Source, fixed frame and prediction rules

This separate bounded case used the original Somerset source of Timberlake et al. (2024a,b), Dryad version 4, version ID 300285. The three original source members were verified in the archived analysis against their pinned hashes. The [specification][S11-plan] was frozen before the empirical prediction contrasts; the [results document][S11-results] and [full result receipt][S11-receipt] preserve all predictors, held-out farms, correspondence assignments and coverage sensitivities. The specification SHA256 in the receipt agrees with the archived specification. Author-processed seasonal files were inspected in a [separate provenance audit][S11-author-audit] and were not used as analysis inputs.

The metadata-defined July cohort contained 93 workers from three source bee identities, *Bombus lapidarius*, *B. pascuorum* and *B. terrestris*, at three farms in Somerset. There were nine farm-by-identity cells with 7–11 individuals each and seven capture dates during 26 June–14 July 2017. The common 29-genus frame was defined only from representation in independent floral survey tables at every farm. Pollen detections, positive supply values and prediction outcomes were not used to choose this frame. Read-assignment categories were aggregated upward to exact source genera; family, tribe and ambiguous assignments were not allocated downward. Twenty-three mapped assignment columns represented 21 genera, while eight further survey genera remained in the fixed frame without a resolved assignment column.

For each worker, retained genus-resolved relative read assignments (RRA) were normalized to a composition over the 29 genera. The primary supply reference was the source's daily GAM estimate of floral units at the specimen's capture date and farm. Nectar and pollen sensitivities multiplied each species' daily floral units by its own compiled source reward coefficient before aggregation to genus. The values are modeled supply references, rather than directly measured intake or specimen-level resource availability.

Each farm was held out in turn. Training residuals between pollen composition and the supply reference were averaged within farm-by-identity cells, then equally across the other two farms. The shared additive predictor used the mean correction across identities; the identity additive predictor used the correction for the same source bee identity. Euclidean projection onto the probability simplex produced nonnegative predictions summing to one. Three further fixed predictors were supply alone and the shared or identity-specific mean pollen composition without supply.

Loss was squared Euclidean composition error summed across the 29 genus coordinates. Individuals were averaged within cells, the three bee cells equally within each farm, and the three farms equally. The primary gain was shared-additive loss minus identity-additive loss. One predefined coverage sensitivity weighted individuals by their retained RRA fraction for both training and scoring within cells, retaining equal outer weights, the same 93 workers and the same genus frame. No coverage cutoff was used.

### Identity information and the competing no-supply result

Under the primary floral-unit reference, identity-specific correction reduced loss from 0.477028 to 0.399222: an absolute loss difference of +0.077806 and a 16.31% relative reduction. Gains were positive in all three held-out farms: +0.110451 in B (31 workers), +0.107368 in EM (33 workers) and +0.015599 in ET (29 workers). Magnitudes therefore differed substantially even though the signs agreed.

**Table S7a. All six prespecified supply and coverage configurations.** The reported relative reduction uses the shared-additive loss as its denominator. It is a relative prediction-error reduction, not a resource-coverage percentage-point effect. The correspondence rank refers to the true cross-farm identity alignment among 36 finite assignments, including the actual alignment.

| Weighting | Supply reference | Shared-additive loss | Identity-additive loss | Gain | Relative reduction | Positive farm gains | True alignment rank |
|---|---|---:|---:|---:|---:|---:|---:|
| Equal individuals | Floral units | 0.477028 | 0.399222 | +0.077806 | 16.31% | 3/3 | 2/36 |
| Equal individuals | Nectar | 0.474133 | 0.388189 | +0.085944 | 18.13% | 3/3 | 2/36 |
| Equal individuals | Pollen | 0.367633 | 0.293828 | +0.073805 | 20.08% | 3/3 | 2/36 |
| Retained-RRA fraction | Floral units | 0.469149 | 0.380056 | +0.089093 | 18.99% | 3/3 | 1/36 |
| Retained-RRA fraction | Nectar | 0.467500 | 0.377406 | +0.090094 | 19.27% | 3/3 | 1/36 |
| Retained-RRA fraction | Pollen | 0.361562 | 0.276687 | +0.084875 | 23.47% | 3/3 | 1/36 |

The identity-specific mean pollen composition without supply had the lowest aggregate error of all tested predictors. Under equal-individual weights, its loss was 0.269151, compared with 0.332929 for the shared no-supply mean. The corresponding coverage-weighted losses were 0.252918 and 0.325578. The identity information therefore improved prediction with or without the supplied covariate, while the tested additive use of modeled supply did not improve the best predictor.

**Table S7b. Five fixed predictors under the primary floral-unit reference.** The no-supply predictors use the same workers, held-out farms, genus coordinates and weighting as their additive counterparts. Their losses are unchanged across the alternative supply-reference labels because their predictions contain no supply term.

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

## S12. Status of the original-cohort controls requiring the exact trait archive

Two further controls were specified for the original PR127 measured-trait cohort: exact donor-record-pattern matching (PR128) and paired focal/donor scoring on identical plant identities with a fixed-degree-label reference (PR129). Their source, cohort, scores, support gates and parent-replay checks remained fixed. Both controls were blocked before any biological effect was estimated. A later bounded recovery check (PR138) also failed before the original archive could be validated. These are source and execution outcomes; they provide neither positive effects nor biological null results. The network-only results in S9 use a different cohort and score and do not replace either missing original-cohort control.

**Table S8. Execution status of the original-cohort controls and exact-source recovery.** No effect estimate is available for any row.

| PR | Intended comparison or recovery | Recorded execution outcome | Availability of biological result |
|---|---|---|---|
| 128 | Original PR127 cohort with exact donor-record vectors; separate training-breadth and combined strata | Initial run `47625943333` failed at the original source file page. Repaired run `47630034694` passed ownership and synthetic checks, then failed at the official record-metadata request with HTTP 504 before data or effects. | Not estimated: source blocked |
| 129 | Original PR127 cohort, identical shared plant set U on both sides, with a fixed-degree-label reference | Initial run `47626429167` stopped at a synthetic floating-point equality check. After the technical repair, run `47630048679` passed synthetic checks, then failed at the official record-metadata request with HTTP 504 before effects. | Not estimated: source blocked after technical repair |
| 138 | One official direct-content request for the exact pinned trait archive, followed conditionally by the unchanged PR128/129 controls | Run `47640436050`, job `146053345960`, passed the ownership and both frozen synthetic checks. The single request timed out before archive validation; both biological-analysis steps were skipped. Cleanup and aggregate upload completed, while the overall workflow failed. | No original archive or matched-cohort biological result obtained |

The expected original archive was `pollinator_traits_bees_hoverflies_repository.zip`, version 1.0 of Zenodo record `18032357`, with 3,863,918 bytes, MD5 `7a50cc03e2c5a287e663dc5d029f8026`, SHA256 `b6e6b2c0b9f4c348e11185382d3f604610d1aad4181b0088b18a146f6180f782`, and three pinned CSV-member hashes. PR138's saved status is `verified_source_blockage_no_biological_effect`, with `source_transport_blocked` and `TimeoutError` in the underlying recovery result. No substituted source or relaxed scientific gate supplied an empirical estimate.

**Source record.** The original designs and technical failures are documented in [PR128 at commit `4abc950`](https://github.com/zuizui0223/fd/blob/4abc950da04364e47f30d9c3edaaee75cb318c51/docs/EXTERNAL_RESOURCE_NICHE_REMOTE_MATCHED_20261206.md) and [PR129 at commit `bd67234`](https://github.com/zuizui0223/fd/blob/bd672343b1a473923c28797798c69943fc20909e/docs/EXTERNAL_RESOURCE_NICHE_SHARED_IDENTITY_20261206.md). The repaired-run source blockages are preserved in the [PR130 evidence synthesis](https://github.com/zuizui0223/fd/blob/aa08e560b6034cf4949844956180a4cfaddec470/docs/FD_RESOURCE_NICHE_VERIFIED_SYNTHESIS_20261206.md). The subsequent [PR138 recovery record](https://github.com/zuizui0223/fd/blob/d0a32ae2d6b4c65203e92ee4ff20eb96b588868f/docs/EXTERNAL_RESOURCE_NICHE_EXACT_SOURCE_RECOVERY_20261206.md) and [source-failure receipt](https://github.com/zuizui0223/fd/blob/d0a32ae2d6b4c65203e92ee4ff20eb96b588868f/results/20261203_regional_lineage_shock/eupolltrait_exact_source_recovery_verified_job_log.json) are pinned to commit `d0a32ae2d6b4c65203e92ee4ff20eb96b588868f`; the receipt Git blob is `441c9d70dccebcb764e45d114495b302d712d188`.

## S13. Support and source status of additional resource-trait comparisons

The additional resource-trait sequence included both insufficient-support cases and tests that could not be executed because the pinned source was unavailable. Table S9 reports the statuses recorded in the [PR139 synthesis at its archived commit][S13-synthesis]. These source and support summaries were not recalculated for the manuscript revision. They remain distinct from the completed but nonrobust Villavicencio comparison in S10 and the bounded positive identity-prediction case in S11.

**Table S9. Archived support and source status for the resource-trait extensions.** Source taxa, overlap with the network and eligible analytical units describe different stages of support. A failure at the final support gate leaves the corresponding effect unestimated; it does not estimate a biological effect of zero.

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

### References for S10–S13

- Chacoff NP, Vázquez DP, Lomáscolo SB. 2020. Data from: Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant-pollinator interactions [Dataset]. Dryad, version 5. https://doi.org/10.5061/dryad.8cz8w9gm1
- Peralta G, Vázquez DP, Chacoff NP, Lomáscolo SB, Perry GLW, Tylianakis JM. 2020. Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant–pollinator interactions. Ecology Letters 23(7):1107–1116. https://doi.org/10.1111/ele.13510
- Timberlake TP, de Vere N, Jones LE, Vaughan IP, Baude M, Memmott J. 2024a. Ten-a-day: Bumblebee pollen loads reveal high consistency in foraging breadth among species, sites and seasons. Ecological Solutions and Evidence 5(3):e12360. https://doi.org/10.1002/2688-8319.12360
- Timberlake T, de Vere N, Jones L, Vaughan I, Baude M, Memmott J. 2024b. Ten-a-day: bumblebee pollen loads reveal high consistency in foraging breadth among species, sites, and seasons [Dataset]. Dryad, version 4. https://doi.org/10.5061/dryad.3ffbg79s7

[S10-protocol]: https://github.com/zuizui0223/fd/blob/b4ff5805f28d85541d09159ff9dcf4261b7cccbe/docs/EXTERNAL_MEASURED_RESOURCE_TEMPORAL_ALIGNMENT_20261206.md
[S10-receipt]: https://github.com/zuizui0223/fd/blob/b4ff5805f28d85541d09159ff9dcf4261b7cccbe/results/20261203_regional_lineage_shock/measured_resource_villavicencio_temporal_verified_job_log.json
[S11-plan]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/docs/EXTERNAL_SOMERSET_GENUS_SUPPLY_TRANSFER_20261206.md
[S11-results]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/docs/EXTERNAL_SOMERSET_GENUS_SUPPLY_TRANSFER_RESULTS_20261206.md
[S11-receipt]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/results/20261203_regional_lineage_shock/somerset_genus_supply_transfer_verified_job_log.json
[S11-author-audit]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/results/20261203_regional_lineage_shock/somerset_author_panel_provenance_audit.json
[S13-synthesis]: https://github.com/zuizui0223/fd/blob/148b5e8c5ec19a63b6368ff6577702c80ea1c735/docs/FD_RESOURCE_NICHE_VERIFIED_SYNTHESIS_20261206.md

## S14. Local morphological concentration and visitor-genus expectations

This supporting comparison uses archived local visitor-dispersion results from European bees and hummingbirds. It concerns morphological distances among distinct visitor species recorded on the same plant within a network. It supplies context for interpreting morphology, rather than independent validation of the resource-portfolio mechanism. The three panels retain the full bee validation sample, its discovery-linked source-exclusion sensitivity, and the original hummingbird benchmark. No empirical analysis, source acquisition or new uncertainty calculation was performed for this integration.

### Endpoint and taxonomic reference

For each eligible plant roster, distance is the mean absolute difference in log2 intertegular distance (ITD) for bees or log2 bill length for hummingbirds, over distinct visitor pairs. Positive raw gain is the degree-reference mean minus the observed mean. The original fixed-margin Curveball draws preserve both plant and visitor degrees. Eligible local carrier networks contain at least five plants and five visitors; focal plants require at least two distinct visitors. These local comparisons do not condition on cross-site species turnover.

The archived bee expectation is exact for trait-label allocation within **family × visitor-genus** groups in the linked validation carrier pool, established before local network-size screening. Between different groups, the expected distance averages all cross-group trait pairs. Within a group, it averages distinct species pairs, excluding self-pairs; the species-level diagonal remains zero. Applying these expected pair distances to the same observed rosters and fixed-degree draws yields the genus-expected gain. The residual is raw gain minus that expectation, with the same averaging and weights. The [fixed implementation][S14-code] computes this expectation analytically; the local bee endpoint has no coherent global genus-label permutation test.

Site values are averaged within plant–year–study cells before weighting studies equally, years within studies equally and plants within years equally. The strict bee panel removes discovery-linked source-component rows from the original validation results and recomputes aggregate weights. It retains those rows' original observed distances, degree-reference values and genus expectations; it does not reconstruct the reference using a reduced trait-label pool.

### Table S10. Local morphological concentration and its taxonomic accounting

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
4. The strict bee row is a subset sensitivity, not independent replication. Hummingbird missing entries denote unestimated quantities, not zero effects, nonsignificant findings or failed biological-support gates. Full-precision values and source JSON paths are in the [comparison CSV](data/local_bee_hummingbird_saved_aggregate_comparison.csv).

### Interpretation and unestimated extension

Both source frames show lower local morphological dispersion than their degree references. For bees, family × genus label expectations reproduce most of the signed gain. The residual point estimate changes little after source exclusion, while its descriptive interval becomes compatible with zero. This does not show that the residual disappeared or that the two estimates differ. The hummingbird raw gain corresponds to an 11.2% reduction from its degree-reference distance.

The planned hummingbird genus-conditioned extension remains unexecuted. The latest bounded recovery attempted the four original pinned files once each; all timed out, zero files were verified and the biological-analysis step was skipped. The genus-information census, conditional expectation, residual and permutation probability were not calculated ([protocol][S14-protocol]; [acquisition receipt][S14-recovery]).

Consequently, the table establishes no bird–bee difference in information beyond genus. Traits, source frames and residual inference differ. Neither local concentration nor its taxonomic remainder directly measures bill–corolla matching, adaptive choice, effective pollen transfer or compensation after species loss. These observations remain separate from candidate-portfolio resource coverage.

### Sources and fixed evidence lineage

The biological values are copied from the [bee receipt][S14-bee] and [hummingbird receipt][S14-bird] at FD commit `9df4a26a475a5e4be833bc6633346dd6242a894c`. The three aggregate receipts are also preserved under `source_followup/142/results/`. Source datasets are [EuPPollNet v1.3.0](https://doi.org/10.5281/zenodo.15183272), [EuPollTrait v1.0](https://doi.org/10.5281/zenodo.18032357), and [the hummingbird interactions and traits, version 2](https://doi.org/10.5281/zenodo.16760450). These datasets support their original observational frames; the archived comparison introduces no additional biological sampling.

[S14-code]: https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/scripts/external_eupolltrait_local_dispersion.py
[S14-bee]: https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261128_external_euppollnet/eupolltrait_local_dispersion_verified.json
[S14-bird]: https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261201_external_hummingbird/local_bill_from_verified_job_log.json
[S14-protocol]: https://github.com/zuizui0223/fd/blob/2170e628efe2a5b0273b8bfa984931b986193920/docs/EXTERNAL_HUMMINGBIRD_VISITOR_GENUS_20261206.md
[S14-recovery]: https://github.com/zuizui0223/fd/blob/2170e628efe2a5b0273b8bfa984931b986193920/results/20261206_external_hummingbird_visitor_genus/source_recovery_content_api_from_verified_job_log.json

