# Supporting information for FD × Adaptive-gain v0.19 (source-only author review)

7 December 2026. Complete saved aggregate results and inherited evidence boundaries. Sections S1–S14 preserve the inherited evidence; S15–S16 are subsequent saved-aggregate-only contextual and record-partition extensions. The reviewed v0.18 Word/PDF do not include these extensions. Values are extracted from the successful receipts; no model, resampling procedure, network reconstruction or workflow is executed by this document builder.

## S1. Reading the sensitivity tables

V = validation scope; S = strict exclusion of discovery-linked provenance components. E = equal-anchor weighting; I = inverse-anchor-recurrence weighting normalized within a focal web. All displayed differences are joint niche minus morphology, in percentage points (pp), unless stated otherwise. The source CSV preserves unrounded values and all three contrasts. Positive means higher recorded coverage for joint selection.

In PR125 and PR127, matching fixes the number of candidates sharing the anchor family (0, 1 or 2). In PR126, matching instead fixes each candidate’s donor record count jointly with local degree. Eight configurations in a PR are sensitivities of overlapping records, not independent replications. Deletion ranges are fixed-comparison sensitivities, not confidence intervals. Resource fractions count covered plant identities, not numbers of distinct bee–plant edges or visits.

The local resource denominator is F, the anchor’s complete recorded focal plant set. In PR127, donor resource denominator U is the subset of F also recorded in the eligible donor web. Candidate-any recording has a donor-comparison denominator. These endpoints do not isolate the causal effect of scale.

## Table S1. PR125: all eight local coverage configurations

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

The primary local superiority prediction is unsupported. All eight joint-minus-morphology point estimates and deletion ranges are negative. Individual-minus-morphology changes sign with weighting; the complete contrasts and their ranges remain in the long-form CSV. Figure S1 displays all three saved contrasts.

## Table S2. PR126: all eight geographic-mask configurations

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

The unmatched equal-anchor primary mask contrast has both deletion ranges crossing zero. Every masked point estimate is negative, but not every deletion range is negative. The four exact-margin-matched configurations retain negative ranges. Figure S2 preserves this distinction.

## Table S3. PR127: all eight remote-link configurations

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

All eight local point estimates and both deletion ranges are negative. All eight recorded-donor and absent-from-mask estimates and both deletion ranges are positive. These sensitivity ranges are not p-values or confidence intervals. Figure 4 displays all eight configurations. The primary block upper bound rounds to +6.5617 pp in the archived JSON; the earlier narrative recorded +6.5618. All figures and tables in this revision use the JSON.

### Table S3b. Support for the remote configurations

| Scope | Family count match | Focal webs | Donor webs | Anchors | Genera | Focal groups | Donor groups | Focal blocks | Donor blocks | Web-anchor units | Anchor-donor-group units |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| validation | off | 464 | 448 | 93 | 23 | 14 | 14 | 16 | 16 | 1473 | 2811 |
| validation | on | 457 | 447 | 93 | 23 | 14 | 14 | 16 | 16 | 1452 | 2768 |
| strict | off | 343 | 347 | 80 | 21 | 13 | 13 | 16 | 16 | 1087 | 1979 |
| strict | on | 336 | 346 | 80 | 21 | 13 | 13 | 16 | 16 | 1070 | 1948 |

Support counts are shared by E and I within each scope/matching pair. Repeated anchors, portfolios and donor groups are not independent observational replicates. The primary eligibility flow reports 7,169 candidate anchor rows, of which 5,681 lacked eligible donor opportunities. The final supported comparisons include 1,473 web-anchor units after additional profile/stratum conditions. Do not present those 1,473 as all candidate anchor rows with donors.

## S2. Set accounting and pooled record-occurrence accounting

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

## S3. File-level evidence ledger

The exact receipts, source SHA-256 values, Git blob identities, run/job IDs and execution heads are recorded in figures/source_manifest.json. The full 2,080-row plotting export includes 736 selection-rule means, 456 contrasts and 888 deletion-range records across 24 configurations. Trait-distance metrics retain their original RMS units; they are not converted to percentage points.

| Evidence | Saved successful run | Receipt head | Role |
| --- | --- | --- | --- |
| PR125 | 47605178035 | c54e285604e022e61d92d5c17657b5fb4d3e3ef2 | Local resource evaluation |
| PR126 | 47605578158 | da9e89c25b61ac7231e334a5343eed965af017ef | Geographic masking |
| PR127 | 47606118016 | a0748e666fa0f554491307b54b5eee85b03e5abf | Recorded donor links |
| AG exact plant covariance | 47201351703 | f6442b1aefca3c18f9966f5565ccb92d82fdb371 | Regional native-plant context |

PR127 execution head e49dc3e08e869610ac06189e291c75bb7930a5c1 differs from its later receipt/documentation head. Text source bytes were verified against Git blobs. Artifact ZIP hashes are job-reported only; no independent ZIP-byte validation is asserted.

## S4. Detailed inherited methods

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

For the exact conditional reference, independently allocate each species' fixed focal-record counts uniformly within its own other-flower record-status strata. If p_i(w) is its within-stratum record probability, expected joint focal recording equals the average of p_i(w)p_j(w). Marginal record frequencies are invariant, allowing exact expected coverage and standardized complementarity. The richer sensitivity additionally conditions on the high/low median split of the number of other ITD-covered bees recorded on other flowers in that window, excluding the focal pair. Fit the identical design to observed, expected and observed-minus-expected complementarity; coefficient additivity follows from linear least squares. Record the fraction of pair rows with movable focal allocations. The references use observed outcome margins and same-window records; they are not independent prospective predictions or causal decompositions. Details and all failed source/support gates are in [the analysis record](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_MACRO_HOST_COVARIANCE_TRANSFER_20261204.md).

### Row-margin reference and reciprocal design

For the same focal-plant carrier matrices, a stronger reference randomly selects two rows, then uniformly reallocates discordant focal-link bits among columns having equal background status across the two rows, preserving row richness, column totals and species focal counts conditional on own other-flower status. Two chains starting from the observed matrix retain 128 draws each after max(128,32n) proposals and thinning max(8,2n) proposals for n windows. The symmetric transition has uniform stationary measure on its reachable class, not a certified globally uniform sample. Fixed gates require at least 60 cells, ten provenance groups with changing overlaps, at least 50% variable-pair weight, and chain differences no greater than 0.025 in the local coefficient and 0.005 in aggregate coverage. However, uniform pair mean coverage is exactly fixed by row richness: for k carriers and d_w recorded in window w it equals mean_w[1 − choose(k−d_w,2)/choose(k,2)]. Its equality is not a mixing diagnostic or ecological result; unequal pair weights need not preserve it. Report mobility and coefficient agreement with limitations.

The reciprocal AG analysis uses the same EuPPollNet source, metadata and continuous/reference framework with carriers and receivers transposed: focal bee-study cells, plant pairs with NHM tube data and the original 318-region native WCVP frame. Other-bee status excludes the focal bee. The fixed support gates are transposed, including at least 50 focal bee species. Different trait and geographic frames and comparison units preclude direct cross-side coefficient comparison or independent replication.

### Shared recorded partners on common induced local webs

After the repeated-window reciprocal support failures, we defined a distinct endpoint: local shared-partner overlap conditional on both carrier species being recorded in the same annual network. We reconstructed the pinned EuPollTrait/Leclercq bee frame and NHM/WCVP floral frame, restricted each original EuPPollNet site-year to species documented in both morphological and nonconstant geographic source frames, required at least five carriers per role and at least three unordered rank-close pairs (gap ≤0.10) per role. The same induced binary matrix is used in both directions. Sørensen overlap equals twice the shared recorded partners divided by the sum of recorded degrees; zero overlaps retained. Two deterministic fixed-degree Curveball chains per matrix, 64 retained draws each (20n burn, 2n thin proposals for n bee rows), preserve both margins, not globally certified mixing. Regress observed, reference and residual overlap on broad geographic complementarity, morphology rank gap/midpoint, genus/family, sorted geography margins and product, sorted recorded degree fractions and product, within-web centered and equally weighted over provenance groups, studies, years, sites, pairs. Recurrence downweight and discovery-linked exclusion are sensitivities. Require 30 sites, 10 groups, 50 carriers, 20 genera, 100 unique pairs in both roles, movable reference in 30 sites/10 groups, reference-chain geographic slope difference ≤0.025. Report descriptive deletion ranges, no preselected direction. This distinct co-recorded local-pair estimand does not estimate maintenance of focal visits across windows. The original geographic frames differ and local co-recording may induce selection. Full protocol: [analysis record](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_JOINT_LOCAL_PARTNER_OVERLAP_20261205.md).



## S5. Detailed inherited results, including unsupported tests

The following outcomes are preserved from v0.16. Positive, negative, sensitivity-dependent and unestimated results remain distinct. Earlier claims about lack of transfer refer to their own geography or repeated-window endpoints, not to the new PR127 donor-link comparison.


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

The masked bee analysis retained 4 unique focal blocks (5 focal-fold units; 26 target-fold rows), with no fold meeting the fold-level support requirement. Native plants retained 17 unique focal regions (59 focal-fold units; 564 target-fold rows), and all five folds met the fold-level requirement. Both failed the unique-focal gate (12 and 30, respectively), so no held-out effect was estimated (Figure S3C). This is insufficient support, not an estimate of zero. The plant host-candidate panel was not reopened. The retrospective positive coverage contrasts therefore remain conditional descriptions, not evidence of transfer to unobserved regions.

### Scope of the result

The morphology-specific four-way control in bees retained 17 blocks and 1,509 target-pair rows. The near and farther genus advantages were +0.26 and +5.89 points, respectively (difference −5.63 points); plant controls failed support. Thus the data do not establish special complementarity among close-morphology taxa beyond general taxonomic/geographic complementarity. Continuous trait geometry also did not establish universal convergence: the bee genus-only residual declined from 7.93% to 2.35% of the corresponding expected distance with geographic-breadth adjustment; native and candidate plant residuals were not consistently positive. The coarse-state overlap is therefore not evidence of realized ecological replacement.

### Geographic-to-host covariance transfer: unsupported positive prediction
A new exploratory macro test using the same EuPollTrait and regional Leclercq data and the EuPPollNet v1.3.0 interaction source linked standardized pair nonrecording complementarity across 35 geographic blocks to complementarity of actual focal-plant visit records across eligible site-years within a study. With morphology, genus/family, and both frames' marginal record probabilities adjusted in a weighted within-plant-study model, the primary validation cohort (13 provenance components, 296 plant-study cells, 129 plants, 209 bee species, 2,566 unique pairs/6,284 pair rows) had a geography coefficient of -0.02698, leave-component range -0.05546 to +0.02719. The geographic term reduced in-sample weighted squared error by only 0.0184%; mean held-out within-cell centered error increased from 0.131494 to 0.131887. Excluding discovery-linked components (11 groups) yielded -0.03274 with a range crossing zero and a similarly adverse held-out error difference. The discovery cohort failed support. Thus the positive transfer prediction was not supported; we do not infer zero association, nor a causal negative effect. Pair rows share species and surveys. These source frames overlap previous FD work, and centering held-out outcomes means the prediction concerns relative contrasts, not absolute prospective records. See [design and verification](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_MACRO_HOST_COVARIANCE_TRANSFER_20261204.md) and [verified receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/host_covariance_transfer_verified_job_log.json). The original geographic portfolio result remains a potential regional complementarity result, not realized interaction maintenance. The subsequent local-other-flower scale diagnostic and recurrence-weight sensitivity are reported below. Effective pollination remains unvalidated. 

### Same-window background complementarity relates to focal-plant visit complementarity
Within the common background support (13 provenance components, 218 plant-study cells, 109 plants, 176 bee taxa, 2,023 distinct pairs), we quantified each bee's documented visits to any other plant in the same site-year windows as focal plant visits. The full within-cell model included both broad geographic and local other-plant pair complementarity, marginal nonrecording probabilities of both species in each frame, morphology and taxonomy. The background coefficient was +0.25467 (leave-one-component range +0.16030 to +0.32037), while the broad coefficient was +0.01492 (range -0.12863 to +0.13873). On identical support, the background-only predictor set reduced held-out centered squared error from 0.158542 to 0.154115 (2.79%); the broad-only complementarity set increased it to 0.162065, and adding broad complementarity to the background set increased it to 0.157045. Downweighting recurrent pairs within cells yielded a background coefficient +0.29911 (all leave-component coefficients positive), while the broad coefficient remained deletion-sensitive. Excluding components linked to discovery yielded a background coefficient +0.25365 (range +0.15261 to +0.31654); the discovery panel failed support. The parent broad-only negative transfer result on 296 cells was not rescued by inverse recurrence weighting. This finding establishes a conditional cross-link association in the observed local interaction assemblage; it does not establish a causal spatial filter or actual availability. Both predictors and responses use contemporaneous surveys and focal-record-conditioned windows; shared recording intensity and environment could generate the association. Held-out centering is not absolute prospective prediction. The new local result uses the same source as earlier FD network work, so is not independent replication. [Full verification and conditional-reference follow-up design](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_MACRO_HOST_COVARIANCE_TRANSFER_20261204.md); [aggregate receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/local_host_covariance_verified_job_log.json). The exact conditional-reference accounting below separates the observed slope into a reference expectation and a signed residual. No claim about pollen deposition, temporal insurance or actual replacement.

### Conditional accounting distinguishes a local slope from overall coverage

The exact background-status reference reproduced +0.17187 of the observed +0.25467 local coefficient, leaving +0.08280 (leave-group range +0.01522 to +0.16354). Adding other-bee record richness reproduced +0.20057, leaving +0.05410 (range -0.01832 to +0.12489). The 67.5% and 78.8% fractions are arithmetic coefficient accounting, not causal mediation. Recurrence downweighting retained a +0.11510 residual in the richer reference (range +0.02571 to +0.16454); excluding discovery-linked components with original weights retained +0.05094 (range -0.02712 to +0.13114). The residual thus depends on the reference and weighting; it is not a robust general species-pair mechanism. Both vectors were movable for 88.8% of weighted pair rows in the status reference and 76.6% in the richer reference. On the same primary frame, observed pair visit coverage was 57.73%, below the status-only expectation (59.75%, difference -2.02 points) and the richer expectation (59.42%, difference -1.69 points). This average deficit can coexist with the positive association across pairs. See Figure S4 and the [verified conditional receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/host_conditional_covariance_verified_job_log.json). The discovery panel failed support. The following fixed-row-margin sensitivity has completed.

### Row-margin reference reproduces the local coefficient; reciprocal plant support fails

On the unchanged 218-cell common frame, 180 cells in 12 provenance groups had changing pair overlaps, representing 65.27% of weighted pair rows. The chain local-coefficient difference was 0.00561, within the fixed gate. The observed +0.25467 slope was reproduced by the row-margin reference (+0.28228), leaving -0.02761 (leave-group range -0.04955 to +0.04743). Recurrence downweighting yielded residual +0.01220 (-0.00426 to +0.05951). Excluding discovery-linked components yielded -0.03444 (-0.05640 to +0.04663), or +0.00641 (-0.01112 to +0.05676) with recurrence weighting. All four residual ranges cross zero. This weakens a claim of an extra pair-specific association beyond the specified record structure, not evidence of equivalence. Uniform pair mean coverage was unchanged by algebraic construction. Both finite chains start from the observations; global mixing and global uniformity remain unverified. See Figure S4 and [verified row-margin receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/host_rowmargin_reference_verified_job_log.json).

The reciprocal floral test reproduced the original 11,252 numerical tube species, 10,685 trait-state joins and 318 native-region pools. The broad frame retained 139 cells, 42 focal bees, 93 plants, 1,233 unique pairs and ten provenance groups. The common frame retained 128 cells, 41 focal bees, 89 plants, 1,158 pairs and ten groups, below the fixed 50-receiver threshold. Discovery-linked exclusion also failed the group threshold (nine groups); discovery support failed. No reciprocal coefficient was estimated. These support failures do not establish an animal–plant biological asymmetry. See [AG verified receipt](https://github.com/zuizui0223/adaptive-gain/blob/00bb8c512ab6226c7fc125ab6c0a024be090ea2b/results/20261203_regional_lineage_shock/floral_receiver_covariance_verified_job_log.json). The positive plant-side regional coverage estimates remain unchanged.

### Shared-partner overlap associations depend on carrier support and geographic definition

On 226 jointly admitted site-year webs (21 studies, 11 provenance components), 1,695 distinct bee pairs (281 carriers) and 631 plant pairs (151 carriers) were scored. Observed geographic complementarity slopes were -0.11943 for bee overlap and +0.20000 for plant overlap. The fixed-degree reference slopes were -0.00728 and +0.02440, leaving residual slopes -0.11215 (leave-component range -0.13838 to -0.08606) and +0.17560 (+0.12052 to +0.23720), respectively. Recurrence downweighting retained -0.10994 and +0.17416; discovery-linked exclusion (181 webs, ten groups) retained -0.10512 and +0.16556. All deletion ranges retained their respective directions. Both reference chains started from the observed web; aggregate coefficient agreement passed the fixed gate, not proof of global mixing. Discovery lacked support (14 webs, four groups). [Verified aggregate receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/joint_local_partner_overlap_verified_job_log.json). This is an exploratory same-web contrast, not the failed reciprocal repeated-window test. No direct coefficient-difference inference is justified: geographic sources, spatial grain, trait proxy and carrier cohorts differ. The common-grain other-provenance record diagnostic failed fixed support (30 webs, four provenance groups, 48 plant carriers; strict exclusion zero webs); no coefficient was estimated. This establishes neither persistence nor loss of the opposite directions. Alignment to 24 common TDWG regions retained 83 webs/10 provenance components (1,009 bee pairs, 258 plant pairs). On these same pair rows, the original-grain equal-pair residual slopes were -0.22675 (bee) and -0.02514 (plant); aligned-grain slopes were -0.07918 and +0.01080, respectively. Plant deletion ranges span zero under both grains, whereas bee deletion ranges remain negative. Recurrence-weighted plant estimates were negative under both grains (-0.11702, -0.06344). Excluding discovery-linked components retained only nine groups/62 webs, failing the unchanged gate. Thus the original opposite directions do not generalize to the common-support cohort; much of the discrepancy precedes geographic alignment. The bee association is directionally persistent on aligned support but attenuated. Different record processes remain and neither grain nor support selection is independently causal. [Aligned-geography receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/joint_common_tdwg_geography_verified_job_log.json).

A separate bee-only buffered climate diagnostic on 224 webs/11 groups yielded equal-pair geographic residual slopes -0.10097 before and -0.06145 after adding temperature and precipitation distribution distances; the precipitation distance slope was negative in every supported deletion fit. Yet held-out component prediction worsened, and the strict recurrence-weighted chain gate failed. This is descriptive covariation, not transferable climatic explanation or causal mediation. [Climate diagnostic](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_BEE_PARTNER_CLIMATE_20261206.md).



## S6. Retained temporal and measured-source diagnostics

These source-specific diagnostics are separate from the resource-portfolio estimand. Their support failures or adverse results are retained; none is counted as a successful functional-compensation validation.

### Measured visitor case: temporal transfer not estimable

An exploratory leave-one-year-out analysis of the independently published Cantwell-Jones et al. (2025) Arctic bumblebee visitation study (Dryad v3, https://doi.org/10.5061/dryad.t76hdr8cg) reproduced the reported aggregate sample (1,150 captured foraging records, ten plant labels, eight bee labels, five years) after formatting-only plant-name normalization and the published four-trait completeness and minimum-20-observation species rules. This does not certify original row-level identity. The test selected pairs with a shared anchor, identical training-window record counts for second candidates, and matched training-derived caste-adjusted ITD distances. Only measured ITD, not estimated prementum, entered the new predictor. The same-plant visit-record windows were conditional on at least one observed visit, not complete flowering or effort-adjusted availability. No plant met the predeclared training-stratum minimum in any of the five held-out-year folds; thus no temporal coverage contrast was estimated. Hiraiwa & Ushimaru's public 2017 and 2024 tables contain functional-group and species summaries and pollen receipt but do not establish the original species-pair interaction matrix and site crosswalk necessary for the intended joint analysis. These are source/support limitations, not zero biological effects. Neither measured case is used as confirmation of the macroecological coverage result. See [source and case audit](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_FUNCTIONAL_BACKUP_SOURCE_INTAKE_20261204.md) and [verified temporal receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/cantwell_temporal_backup_verified_job_log.json). Functional Ecology remains the first-choice journal by author preference, not an assertion that the present data establish its mechanistic functional endpoint. The original geographic primary results remain unchanged.

### Independent measured-source diagnostics: support boundaries
We also evaluated source readiness and two distinct exploratory measured-data diagnostics using Földesi et al. (2021; https://doi.org/10.1111/1365-2664.13798; Dryad v2, https://doi.org/10.5061/dryad.05qfttf1n) and Zhao et al. (2022; https://doi.org/10.1111/1365-2656.13614; Dryad v3, https://doi.org/10.5061/dryad.x3ffbg7kx). The released Földesi file contained 111 observations across 27 study labels, rather than the 127 observations from 28 studies reported in the article. We did not assume that study identifiers certified a common honeybee reference or covariance of sampling errors. Our new diagnostic compared the absolute differences of reported bias-corrected single-visit pollen-deposition log response ratios between an anchor and its nearest versus farthest other-genus candidate by body-length ratio, within exact study, location, plant, measurement approach and insect-order blocks. It retained 7 studies, 8 blocks and 25 anchors after exact species-name, valid-value and duplicate-key screens; the fixed study and block support minima were 10 each. No contrast was estimated. This is not a replay of the original meta-analysis, nor a test of actual equality of pollen deposition.

The Zhao study provided 4,461 recorded interactions over nine censuses in four elevational meadows, together with measured proboscis lengths, floral tube depths and census-level flower abundances. We compared congeneric and mixed-genus visitor pairs within plant, site and order in positive-flower-abundance censuses, matching the two individual record counts exactly, and matching fixed proboscis rank-distance and midpoint bands. Exact syntax and measured-carrier requirements retained 1,564 interaction rows. Only one plant-order unit contained matched pairs; no site met the minimum of five units. The fixed support requirements failed, so no visit-window coverage contrast was estimated. These are support failures, not observed zero effects. Neither analysis establishes realized pollination function or temporal compensation. Full designs, source hashes and support flows: [measured source and case audit](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_FUNCTIONAL_BACKUP_SOURCE_INTAKE_20261204.md); [verified aggregate receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/measured_functional_complementarity_verified_job_log.json). No change to primary geographic figures or claims. Functional Ecology remains the chosen target but these data do not close the functional-performance validation gap.

### Independent functional-proxy case: Erica

In a separate source-specific diagnostic, the original Erica field-mark and floral trait tables yielded 21 admitted populations/10 literal sites/10 species under a fixed site-and-species exclusion design. Site-equal mean squared error for observed pollination/robbing marks was 0.02974 for the training mean, 0.03543 for corolla-length nearest species and 0.04009 after adding two receiver-specific visual contrasts. Both gains had negative leave-site ranges. These are adverse descriptive transfer results, not evidence of absent trait effects, measured pollen delivery or independent validation of the network portfolio estimand. See [source protocol and verified outcome](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/EXTERNAL_ERICA_FUNCTIONAL_TRANSFER_20261205.md). Preserve the fixed estimator without tuning.



## S7. Figure allocation and original-to-revised crosswalk

| Prior figure | Revised placement | Reason |
| --- | --- | --- |
| Original Fig1, synthetic geographic candidate example | Historical source snapshot; new main Fig1 replaces its role | The new selector compares two resource repertoires and requires F/U denominators |
| Original Fig2, regional coverage | Main Fig2 retains fixed-pair result; one-candidate results retained in S5 | Separate regional context from niche-selection evaluation |
| Original Fig3, specificity and support failures | Figure S3 | Preserve adverse diagnostic and unestimated masking endpoints |
| Original Fig4, conditional-record references | Figure S4 | Retain the boundary between a recorded association and compensation |
| PR125 receipt | Main Fig3A and Figure S1 | Four means and all eight configurations |
| PR126 receipt | Main Fig3B,C and Figure S2 | Candidate recording differs from projected resource coverage |
| PR127 receipt | Main Fig3D and Figure4 | Conditional ranking contrast, all eight configurations and exact set accounting |

The earlier SVGs used for Figures S3 and S4 retain every numeric value; only the displayed figure number is changed. See FD_AG_figure_captions.md for complete captions. The complete v0.16 manuscript remains in the source snapshot for exact provenance.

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

## S15. Recorded resource overlap beyond measured morphology: contextual evidence

These secondary analyses reuse admitted external EuPPollNet/EuPollTrait sources and, for the geographic comparisons, the external native-flora, European bee range/climate and dated chronogram sources. They were not run on the project-owned island flora. They address pairwise overlap rather than anchor-centred candidate-union coverage. They cannot establish a cause of the primary local–remote ranking, physiological compensation, realised replacement or independent replication. The numerical comparisons below are direct extractions from the saved source receipts; no model or reference draw was regenerated.

### S15.1. Measured multivariate phenotype and local resource identities

The fixed PR123 test uses EuPPollNet v1.3.0 (doi:10.5281/zenodo.15183272) and EuPollTrait v1.0 (doi:10.5281/zenodo.18032357). Of 368 source bee species with measured corrected ITD, hair length and hair density, 241 contribute to 598 admitted local webs (33 studies, 15 provenance groups, 34 genera, 11,830 distinct pairs and 63,087 pair rows). Source ITD–hair-length correlation is 0.790; source hair-density units retain the original caveat. Use binary recorded-host Sørensen overlap and subtract the mean of two fixed-degree Curveball reference chains (64 retained draws each). The response is within-web centred; held-out provenance groups contain recurring species or pairs. All predictors are pair-order invariant; fixed ridge lambda=.01, training scaling only. M0 controls sorted degrees and genus/family; M1 adds nonlinear ITD gap/midpoint terms; M2 adds analogous hair-length/density terms; M3 adds six cross-axis products. The registered primary increment is M3 versus M2, not M1 versus M0. Strict excludes discovery-linked components; tree-matched analyses restrict regression pairs without changing the original graph/reference, with and without branch-distance adjustment. All 12 panel support, chain and CV gates pass.

**Table S11a. Relative held-out within-web MSE and incremental gains.** Positive gain = reduction in error, in percent relative to the preceding model, not coverage percentage points. Strict and tree panels are nested sensitivities.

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

### S15.2. Donor resource identities and regional native flora on common pairs

PR118 first restricts the host-repertoire panel to 117 exact tree-matched species, 676 pairs, 135 webs and ten groups. Host overlap coefficients on identical rows remain positive in both weights after adding patristic distance, but the equal-pair deletion range crosses zero. PR120 uses a distinct larger regional-flora panel, 197 bees, 1,049 pairs, 141 webs and ten groups. Its excess flora-distance standardized coefficients remain negative after adding tree distance. Its full climate+flora+tree model performs worse than the core model in held-out centred MSE under both weights. A branch-distance covariate does not specify phylogenetic residual covariance; signs depend on whether genus/family indicators are retained.

PR122 intersects the exact same focal web and bee pair in both tree-matched frames. Host repertoires exclude focal provenance; native flora compositions exclude the focal region, using external WCVP/NHM source frames. Excess flora distance is squared distance of mean square-root regional relative species lists minus its exact random flora-label assignment expectation. Neither is a measurement of local plant availability. The response is local binary Sørensen minus mean fixed-degree reference. All five model variants use identical common rows within weighting: core includes size, taxonomy, patristic distance, degree, geographic/region margins, climate, donor richness/native fractions; host adds both overlap predictors; flora adds excess flora distance; both adds them together; both_tree_replaces_taxonomy removes genus/family indicators. Deleting a provenance group rebuilds donor profiles and restricts to the original common-pair universe. Report standardized (within-web weighted predictor scale) point slopes separately from raw coefficient deletion ranges. No held-out predictive test was added in PR122.

**Table S11b. Matched common-pair associations and original numerical-reference sensitivity.** All entries are coefficient estimates, not causal path coefficients; deletion ranges are on the raw coefficient scale, not intervals around standardized values. The 64-draw original is the primary recorded analysis. The registered 512-draw sensitivity is a complete structured calculation recovered from a failed workflow, not an independent replication or replacement primary.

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

The admitted common cohort contains 134 webs, 113 species, 25 genera, 639 distinct pairs, 2,151 pair rows, ten provenance groups and 15 studies. The original inverse-recurrence reference failed the .025 gate in two models (.026009 and .025331); no estimate from that weighting is substituted. Strict discovery exclusion retains 130 webs, 102 species, 545 pairs and nine groups, below the fixed ten-group gate in both runs. The original 512-draw workflow 47604783799 completed the calculation and emitted structured output before failing a whole climate receipt assertion (ZIP bytes 101473780 vs 101473610). All six verified decompressed climate member SHA256 hashes, all other non-outcome fields, common and deletion support agree. No artifact was uploaded. The audited output retains the original failure; the maximum chain differences are .004754/.006923 under equal-pair/inverse-recurrence weighting. Both raw host and flora deletion ranges retain their sign in the admitted longer-reference panels, as does precipitation distance. These conditional associations do not establish causal independence or additional prospective prediction. Native opportunity overlap is not a substitute for recorded host overlap.

**Table S11c. Distinct precursor cohorts and adverse outcomes.** Do not pool these or count them as independent replicates.

| Panel | Webs / species / pairs / groups | Matched result | Limitation |
|---|---|---|---|
| PR118 host–tree | 135/117/676/10 | Raw donor overlap +0.068807 → +0.065979 (equal pair); +0.142300 → +0.132901 (inverse recurrence) | Equal-pair deletion crosses zero; strict nine groups; no prospective prediction |
| PR120 flora–tree | 141/197/1049/10 | Standardized flora -0.027789 → -0.026794; -0.037323 → -0.038242 | Full tree model worse than core in held-out MSE; strict nine groups |
| PR122 common pair | 134/113/639/10 | Host positive, flora negative in equal pair | 64-draw inverse recurrence withheld; strict nine groups |
| PR124 numerical sensitivity | same common support | Same directional associations under both weights | Complete stdout audited after original workflow failure; no artifact or independent replication |

### S15.3. Sources and full panel extract

The exact original aggregate receipts are retained under `sources/`; the extraction CSVs under `data/` preserve all 12 morphology configurations and every admitted/withheld model/weight/scope slot in the four geographic diagnostic receipts. Their raw and standardized coefficients are intentionally separate. No full artifact ZIP was independently downloaded in this revision. Source biological data were not accessed or copied.

- PR123: [original receipt](https://github.com/zuizui0223/fd/blob/dcc4eae478445ea8a31751eabd3d929e8b6a15e3/results/20261203_regional_lineage_shock/bee_multitrait_resource_niche_verified_job_log.json), exact Git blob `e970b7f10937c836698609dfda4f3dd5eee76be3`.
- PR118: [original receipt](https://github.com/zuizui0223/fd/blob/d55e44d1cadc67c79b0a1eef61fbce7d7f7114cd/results/20261203_regional_lineage_shock/bee_host_phylogeny_verified_job_log.json), exact Git blob `6776c4d39709b079da5c79d63625a8cc5fae2ba6`.
- PR120: [original receipt](https://github.com/zuizui0223/fd/blob/2b453a480d5b6e969de91fab956d369137ab3d63/results/20261203_regional_lineage_shock/bee_flora_phylogeny_verified_job_log.json), exact Git blob `f3eb89b3e276cab80c1e43b43ff8b3844c130ea1`.
- PR122: [original receipt](https://github.com/zuizui0223/fd/blob/12111e805fffb210af0f58197f72941f22cee712/results/20261203_regional_lineage_shock/bee_flora_host_bridge_verified_job_log.json), exact Git blob `c4974aa74a78c84863cddceb621ec3127d36f116`.
- PR124: [original receipt](https://github.com/zuizui0223/fd/blob/3810a0585b1c1fd97296de82af573c83a9f2a184/results/20261203_regional_lineage_shock/bee_bridge_reference_precision_audited_job_log.json), exact Git blob `79e8bbf2af9a3e64bbf4a990dd05be44c50cc659`.
- Dated bee tree source: [Dryad 10.5061/dryad.80gb5mkw1](https://doi.org/10.5061/dryad.80gb5mkw1), copied verified member provenance in original PR118 (Zenodo 10.5281/zenodo.20525239). Patristic distance is a covariate, not an error covariance.
- [PR123 design and result](https://github.com/zuizui0223/fd/blob/dcc4eae478445ea8a31751eabd3d929e8b6a15e3/docs/EXTERNAL_BEE_MULTITRAIT_RESOURCE_NICHE_20261206.md); [PR122 common-pair design and result](https://github.com/zuizui0223/fd/blob/12111e805fffb210af0f58197f72941f22cee712/docs/EXTERNAL_BEE_FLORA_HOST_BRIDGE_20261206.md).

**Interpretation:** distinguish (i) measured phenotype resemblance, (ii) recorded resource-repertoire overlap, and (iii) regional distribution of recorded resources. These diagnostics support incomplete correspondence and plausible contextual structure, but they are not a test of why the main remote portfolio ranking reverses. Retain the primary PR125–127 and all PR130–142 outcomes and original claim ceilings.

## S16. Exclusive versus duplicate donor resource representation by a fixed pair

**Evidence boundary.** This post-result partition uses only the already successful [FD PR127 run 47606118016](https://github.com/zuizui0223/fd/actions/runs/47606118016) with the [pinned aggregate receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json) (exact Git blob `0ccec16a089bfa781f9a0ecef722a9a47239cf17`). No empirical analysis, model fit, resampling, data download or existing workflow was rerun. The original PR127 donor-resource eligibility, training exclusions, two-candidate budget, local-degree strata and F/U resource denominators are unchanged.

For each eligible donor comparison, let R denote the weighted fraction of the anchor's shared recorded resource set U linked to at least one selected candidate (`remote_links`), D the fraction with links recorded to **both** candidates (`remote_double`), S = R − D the fraction linked to **exactly one**, and Z = 1 − R the fraction with neither recorded. Then Z + S + D = 1 and ΔR = ΔS + ΔD. These exact arithmetic identities hold under the original hierarchical averaging and tie handling. Plant *identities*, not visits or distinct edges, are the denominator; a missing record is not confirmed ecological absence.

The primary validation/no-family/equal-anchor comparison had morphology-selection S=16.6528%, D=1.2989%, R=17.9517%; joint-selection S=21.6276%, D=2.3605%, R=23.9881%. Thus joint minus morphology was **+4.9748 percentage points in exactly-one recorded links** and **+1.0616 points in dual-candidate links**, summing to the original +6.0364-point remote union difference. The partition accounts arithmetically for 82.4% and 17.6% of the *between-rule difference*; these terms are not mechanism shares. The 2.3605% of U represented by both joint-selected candidates is small even in the positive comparison. Candidate-any donor recording differed by +15.4750 points in the same receipt, so recording extent and resource use cannot be independently attributed.

**Table S12. Joint-minus-morphology donor resource partition across the eight original PR127 specifications (percentage points).** V and S denote validation and strict provenance scopes. “Family count” matches the number of candidates sharing the anchor family (not a phylogenetic reference). E and I denote equal-anchor and inverse-anchor-recurrence weighting. Both-candidate ranges are the original archived extrema of fixed-comparison focal-provenance or focal-block deletions. For exactly-one, the stored aggregate provides only marginal extrema of R and D; **each displayed envelope conservatively encloses** aligned deletion differences: [min ΔR − max ΔD, max ΔR − min ΔD]. An envelope's endpoints need not represent any single deletion. They are not confidence intervals, tests, or eight independent replications.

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

The primary original-cohort **joint-minus-individual** remote difference, a comparator from the same source, partitions +2.2575 points into +1.9491 points (exactly one) and +0.3083 points (both); its validation spatial-block deletion ranges for D cross zero. PR131's fixed-hit/donor-record-vector comparisons use a separate all-bee population and changed individual training score; their small and nonrobust conditioned increments remain limiting results, not biological validation of dual-link coverage or evidence of causal attenuation.

**Optional structural identity, not compensation.** If one of two *frozen recorded* candidate link rosters is removed with probability 1/2 without any ecological adjustment, expected remaining coverage of U is D + S/2 = (R+D)/2: 9.6253% for morphology and 13.1743% for joint selection, a descriptive +3.5490-point difference. This is a re-expression of saved links, not observed removal, induced rewiring, ecological rescue, temporal insurance, species extinction or measured maintenance of function.

**Figure S5. Exactly-one and dual-candidate recorded coverage in eight PR127 specifications.** Joint-minus-morphology differences for the same donor-resource plant identities U are partitioned into links recorded for exactly one selected candidate (blue) or both candidates (orange). Bars sum to the recorded donor-link union contrast. Validation/strict scope, anchor-family-count matching and equal-anchor/inverse-recurrence weighting define the eight overlapping sensitivity specifications, not independent replications. Whiskers display provenance-component deletion extrema (dual-candidate) or conservative envelopes from separately stored extrema (exactly-one); see Table S12 for the original block ranges. These records do not demonstrate functional compensation or effective pollination.

The [full 32 archived rule means](data/s16_remote_single_double_means_32.csv) and [24 pairwise contrasts including conservative bounds](data/s16_remote_single_double_contrasts_24.csv) permit all calculations to be audited. [Figure S5](figures/figS5_remote_single_double.svg) shows the eight joint-minus-morphology components. The original PR127 +4.3558-point links-absent-from-projection term remains a *different partition* of the same remote outcome and must not be added to this +6.0364-point union total.

## S17. Collective recorded breadth and duplicated coverage

**Post-result arithmetic diagnostic; not an independent analysis or a prespecified test.** For fixed eligible donor U and candidate sets A and B intersected with U, define R = |A ∪ B|/|U|, D = |A ∩ B|/|U|, T = (|A| + |B|)/|U|. T = R + D; R = T − D; mean individual coverage = T/2. These linear identities hold after the original weights and tie averaging. T counts duplicate links twice. Pooled D/R is a ratio of weighted means, not a mean pair Jaccard or intrinsic niche-overlap estimate; R/T is its algebraic counterpart, not ecological efficiency. Eligibility, F/U, weights and all eight overlapping configurations are unchanged.

**Table S13a. Primary recorded donor means.**

| Selection | Union R (%) | Both D (%) | Sum T (percentage units) | Mean individual T/2 (%) | Pooled D/R (%) | R/T (%) |
|---|---:|---:|---:|---:|---:|---:|
| uniform | 16.5840 | 0.9759 | 17.5599 | 8.7800 | 5.8847 | 94.4424 |
| morphology | 17.9517 | 1.2989 | 19.2507 | 9.6253 | 7.2355 | 93.2527 |
| individual_niche | 21.7307 | 2.0522 | 23.7828 | 11.8914 | 9.4437 | 91.3712 |
| joint_niche | 23.9881 | 2.3605 | 26.3486 | 13.1743 | 9.8403 | 91.0413 |

The primary joint-minus-morphology +6.0364 pp equals +7.0980 summed individual percentage units minus +1.0616 pp duplicate coverage. Pooled D/R increases by 2.6047 pp; R/T decreases by 2.2114 pp. S16's exactly-one term does not establish reduced overlap.

**Table S13b. All eight joint-versus-morphology and joint-versus-individual configurations.** Sum envelopes conservatively combine separately archived deletion extrema, not aligned extrema or confidence intervals.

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

For both contrasts ΔT and Δ(D/R) are positive in 8/8 overlapping point comparisons; all joint-minus-morphology ΔT group/block lower envelopes are positive. Aligned deletion means were unavailable for D/R and R/T; exact ratio deletion sensitivity is not estimated. Exposure, recording, generalism and resource use remain intertwined. Full [32 means](data/s17_resource_breadth_overlap_means_32.csv) and [24 pairwise contrasts](data/s17_resource_breadth_overlap_contrasts_24.csv) are retained. [Pinned S17 audit](https://github.com/zuizui0223/fd/blob/bf71b83c760739a652ac258ae71725b7d0f09619/docs/manuscript_v0_19_context_20261207/S17_resource_breadth_overlap_diagnostic.md); [PR127 receipt](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json).

## S18. Limits of conditional overlap and cross-region identity persistence

These two subsequent, separately registered diagnostics use the pinned PR131 all-bee network-only source, not the unavailable original morphology cohort. Neither is independent biological replication nor directly retests PR127.

### S18.1 Exact realized target-hit matching (PR145)

Sorted pair signatures fix candidate focal degrees, donor occurrence and total-degree vectors, training target hits and each realized donor U-hit count. At fixed T the union difference equals the negative duplicate-coverage difference. The secondary condition also fixes realized focal U hits. Joint training-union selection is compared with tied individual/uniform selection. This is outcome-conditioned descriptive accounting, not prospective prediction or a causal test. Original support requirements and weights are unchanged.

**Table S14a. All eight exact-hit configurations.** NE = not estimated; ranges are not confidence intervals.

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

Only one of 23,138 primary validation strata varies in donor overlap and training score (12,106 vary in training score). Its weighted mass is 0.001335%/0.003633%; both deletion ranges include zero. Both-context matching leaves 17,428 strata with no donor-overlap variation, so exact zero is structural. The paired context contrast comes from the focal difference, not a remote gain. Four strict panels fail focal-block support (11/12). Changed cohorts preclude causal attenuation claims. The exact-matching ladder is closed without relaxation. An initial workflow failed a synthetic assertion before source intake; a technical-only correction preceded the successful run. [Protocol and verified result](https://github.com/zuizui0223/fd/blob/765b4107b5e68fc85983c518a0fdc955c52a48cc/docs/EXTERNAL_HOST_TARGET_HIT_CONDITIONAL_20261208.md); [run 47968535955](https://github.com/zuizui0223/fd/actions/runs/47968535955); [receipt](https://github.com/zuizui0223/fd/blob/765b4107b5e68fc85983c518a0fdc955c52a48cc/results/20261203_regional_lineage_shock/host_target_hit_conditional_verified_job_log.json).

### S18.2 Recurrent bee-pair differential-use persistence (PR146)

Same versus exchanged recurrent bee identities are compared on plants recorded by other bees in two separated webs. Background records are not measured floral supply. The primary alignment residual uses an exact within-joint-background-degree reference and a registered >=10% weighted informative-mass gate. No threshold relaxation or unstratified rescue is allowed.

**Table S14b. All four variation-support configurations.** Unstratified fractions are census only.

| Scope | Weight | Selected web-pair rows | Retained rows (shared U≥2) | Webs | Bee pairs | Informative rows | Informative bee pairs | Informative groups | Unweighted informative fraction | Weighted degree-stratified informative fraction | Weighted unstratified informative fraction (census only) | Effect |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| validation | pair | 98,556 | 49,440 | 569 | 5,407 | 4,901 | 1,738 | 14 | 9.913% | 7.777% | 22.490% | NE |
| validation | dyad | 98,556 | 49,440 | 569 | 5,407 | 4,901 | 1,738 | 14 | 9.913% | 6.548% | 25.122% | NE |
| strict | pair | 71,678 | 38,317 | 433 | 4,869 | 3,301 | 1,313 | 13 | 8.615% | 6.336% | 21.456% | NE |
| strict | dyad | 71,678 | 38,317 | 433 | 4,869 | 3,301 | 1,313 | 13 | 8.615% | 6.291% | 26.172% | NE |

Ordinary support and informative pair/group counts pass, but weighted primary variation fails in all four configurations (6.291–7.777%). Effect means, deletion ranges and environmental slopes were withheld; these are not zero or nonsignificant results. The 10% criterion is a registered design requirement, not a universal biological threshold. [Protocol and verified result](https://github.com/zuizui0223/fd/blob/87f1bd055f9fc077701ccdbb59024ab05f773ce2/docs/EXTERNAL_HOST_PARTITION_PERSISTENCE_20261208.md); [run 47976718607](https://github.com/zuizui0223/fd/actions/runs/47976718607); [receipt](https://github.com/zuizui0223/fd/blob/87f1bd055f9fc077701ccdbb59024ab05f773ce2/results/20261203_regional_lineage_shock/host_partition_persistence_verified_job_log.json).

Both empirical receipts derive from successful structured job logs; archive digests were reported by GitHub, not independently recomputed here. This revision does not rerun analyses, acquire sources, change support gates or modify the original figures.
