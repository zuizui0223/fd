# Morphological redundancy and geographic complementarity are distinct properties of species portfolios

Running title: Redundancy and geographic complementarity

**Exploratory integrated research draft v0.7 — Functional Ecology Research Article working format, 4 December 2026 — for internal author review, not a submission.** FD owns this single integrated draft; adaptive-gain owns the floral source processing, computation and result receipts. This document does not supersede either existing manuscript, does not establish independent replication, and does not authorize duplicate publication. No project-owned flora is used.

## Abstract

1. Species that share ecological traits need not provide interchangeable alternatives across environments. A set of morphologically similar species may contain geographically complementary members or members that tend to be unrecorded together. We ask whether the taxonomic composition of such sets is associated with differences in their geographic coverage.
2. Using documented European bee and global native plant species pools, we compared equal-sized candidate pairs matched on morphological distance and geographic breadth outside scored regions. We quantified coverage in regions where a focal species was unrecorded and separated differences in individual record probabilities from differences in pair-specific geographic nonrecording covariance.
3. Pairs containing a congeneric and an other-genus candidate covered more regions than pairs of two congeners in both frames: by 8.55 percentage points across 34 bee blocks and by 4.09 points across 31 native plant regions. Pair covariance accounted for 3.16 and 1.20 points, respectively. In a retrospective comparison with a common anchor and identical realized candidate record probabilities, the bee contrast remained positive (+1.46 points across 22 blocks); the plant comparison lacked support.
4. A near-versus-far morphology control did not establish a near-specific advantage in bees and was unsupported in plants. Internal masked-region transfer lacked support in both frames, as did a receiver-specific recorded-link diagnostic.
5. Morphological similarity and geographic complementarity are distinct attributes of potential substitutes. The results identify how differences in marginal records and joint geographic records contribute to candidate coverage. They do not establish interchangeable ecological performance, effective pollination or temporal insurance.

**Keywords:** geographic complementarity; morphological traits; pollinators; response diversity; species turnover; taxonomic composition; trait redundancy

## Introduction

Biodiversity insurance theory concerns compensatory responses under environmental variability (Yachi & Loreau 1999), including spatial exchanges and complementarity among local systems (Loreau et al. 2003). Response diversity distinguishes the ways in which species contributing to a common function respond to changes in their environment (Elmqvist et al. 2003). In pollination, turnover can increase the number of species needed to deliver services across landscapes (Winfree et al. 2018). These studies motivate attention to the composition of a set of substitutes, rather than its richness alone.

Mouquet et al. (2025) have already proposed a spatial insurance framework that links functional sources and sinks across communities. They explicitly separate spatial trait redundancy from temporal asynchrony and identify effect–response trait relationships as a next question. Our contribution is narrower: an explicit focal-taxon, fixed-candidate comparison of taxonomic allocation within morphology-close sets, with exact separation of the pair-level marginal and joint-record terms. We do not propose the insurance hypothesis as new, nor equate a trait proxy with a measured ecological function. The central question is whether regional occurrence patterns furnish complementary candidate combinations under a specified morphological constraint.

The distinction is particularly relevant to mutualistic interactions. Cantwell-Jones et al. (2023) documented spatiotemporal differences between trait and species turnover using individually measured bumblebees and observed visitation networks. Hiraiwa and Ushimaru (2024) linked pollinator functional diversity and community-level trait matching to plant reproductive success. Cantwell-Jones et al. (2025) further showed the importance of seasonal changes in available trait space when predicting interactions. Those studies motivate a distinction between a morphological proxy, a candidate's geographic availability and realized performance. Here we quantify the first two and explicitly leave the third unestablished. The working hypothesis is that, at fixed morphological constraint and candidate number, taxonomically dispersed candidates cover different geographic opportunities partly because their records covary less; a general lineage-geographic pattern need not be specific to close morphology.

## Materials and methods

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

## Results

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

The masked bee analysis retained 4 unique focal blocks (5 focal-fold units; 26 target-fold rows), with no fold meeting the fold-level support requirement. Native plants retained 17 unique focal regions (59 focal-fold units; 564 target-fold rows), and all five folds met the fold-level requirement. Both failed the unique-focal gate (12 and 30, respectively), so no held-out effect was estimated (Fig. 3C). This is insufficient support, not an estimate of zero. The plant host-candidate panel was not reopened. The retrospective positive coverage contrasts therefore remain conditional descriptions, not evidence of transfer to unobserved regions.

### Scope of the result

The morphology-specific four-way control in bees retained 17 blocks and 1,509 target-pair rows. The near and farther genus advantages were +0.26 and +5.89 points, respectively (difference −5.63 points); plant controls failed support. Thus the data do not establish special complementarity among close-morphology taxa beyond general taxonomic/geographic complementarity. Continuous trait geometry also did not establish universal convergence: the bee genus-only residual declined from 7.93% to 2.35% of the corresponding expected distance with geographic-breadth adjustment; native and candidate plant residuals were not consistently positive. The coarse-state overlap is therefore not evidence of realized ecological replacement.

## Discussion

Two morphology-close species need not form an equally useful geographic candidate portfolio simply because they share a trait. The documented coverage of a portfolio depends on the marginal occurrence of each member and their joint occurrence pattern. The exact decomposition makes these distinct contributions visible. The two source frames both show a positive descriptive covariance contrast, and the stricter common-anchor, equal-realized-rate diagnostic retains a positive contrast for bees. For plants that final diagnostic remains unsupported by sample size. We do not infer that these contrasts differ biologically between animals and plants.

The finding is consistent with a potential spatial prerequisite of insurance: morphologically similar alternatives may have complementary recorded geographic distributions. It does not demonstrate temporal compensatory dynamics, colonization, effective pollination, or shared physiological sensitivity. The near/far result is particularly informative: geographic complementarity need not be specific to morphology to be useful when assembling a morphology-constrained portfolio. A mechanism of trait-mediated selection is not supported here.

Unlike existing spatial-insurance work emphasizing the location of functional sources and sinks, this analysis asks how two candidate allocations with fixed morphological constraints and equal candidate count differ in documented geographic coverage. Its exact pair-product/covariance decomposition is a useful diagnostic, not a new general mathematical theorem or a replacement for measuring functions. The positive contrasts apply to matched candidate sets, not every species in the original pools. In particular, only 31 of 316 plant focal regions met the fixed-portfolio gate; the strict host-candidate filter yielded no supported focal region. Taxonomic filtering and the different geographical sampling grains constrain extrapolation. The dependence on taxonomy, source coverage and geographic unit size is a substantive limitation; genus membership is a coarse taxonomic label, not a phylogenetic-distance model. An important next validation would use independent occurrence or repeat-survey data with explicit detection, candidate dispersal and measured functional performance. The internal masking diagnostic attempted that separation but lacked unique focal support in both frames. Prospective transfer remains unestablished and will require richer geographically independent observations, not weaker support thresholds.

## Figures and supporting material

- Fig. 1: focal-target and matched candidate portfolio design; precise estimand and pair covariance identity.
- Fig. 2: single-candidate record-rate contrasts; paired total coverage, exact pair-marginal and covariance components for each frame, with focal-level sign counts and deletion ranges clearly labelled as descriptive.
- Fig. 3: equal-realized-rate common-anchor bee diagnostic; plant support failure explicitly shown; near/far negative control.
- Supplement: all support flows, source identities, region definitions and frozen thresholds; complete coarse-state, continuous, genus×range, candidate subset and hypothetical-loss results; synthetic exact enumeration checks; no omitted failed gates. Figure source tables and draft SVGs are now linked below; final data licence, citation and visual review remain before submission.

## Reproducibility and boundaries

Bee exact run: https://github.com/zuizui0223/fd/actions/runs/47201361275 (job 144593590464). Floral exact run: https://github.com/zuizui0223/adaptive-gain/actions/runs/47201351703 (job 144593554259). The associated successful logs contain source pins, original cohort replays and exact numerical outputs. Floral receipt is pinned at https://github.com/zuizui0223/adaptive-gain/blob/9ee393aea85e6f1112d50fd9d7c12f6608929bb0/results/20261203_regional_lineage_shock/pair_covariance_verified_job_log.json; bee receipt is at [local receipt](../results/20261203_regional_lineage_shock/pair_covariance_verified_job_log.json). The archived aggregates were extracted from verified successful job logs; uploaded artifact ZIP digests are reported by the jobs, not independent ZIP-download verification. No raw source occurrences are republished. Do not merge this exploratory manuscript into a previously prepared submission without overlap review and explicit author decision.

## Selected conceptual references (not exhaustive)

- Cantwell-Jones A et al. 2023. Mapping trait versus species turnover reveals spatiotemporal variation in functional redundancy and network robustness in a plant-pollinator community. Functional Ecology 37:748–762. https://doi.org/10.1111/1365-2435.14253
- Hiraiwa MK, Ushimaru A. 2024. Loss of functional diversity rather than species diversity of pollinators decreases community-wide trait matching and pollination function. Functional Ecology 38:1296–1308. https://doi.org/10.1111/1365-2435.14527
- Cantwell-Jones A et al. 2025. Phenological turnover matters when making trait-based predictions of plant-pollinator interactions. Functional Ecology 39:2509–2525. https://doi.org/10.1111/1365-2435.70113

- Yachi S, Loreau M. 1999. Biodiversity and ecosystem productivity in a fluctuating environment: the insurance hypothesis. PNAS 96:1463–1468. https://doi.org/10.1073/pnas.96.4.1463
- Loreau M, Mouquet N, Gonzalez A. 2003. Biodiversity as spatial insurance in heterogeneous landscapes. PNAS 100:12765–12770. https://doi.org/10.1073/pnas.2235465100
- Elmqvist T et al. 2003. Response diversity, ecosystem change, and resilience. Frontiers in Ecology and the Environment 1:488–494. https://doi.org/10.1890/1540-9295(2003)001%5B0488:RDECAR%5D2.0.CO;2
- Winfree R et al. 2018. Species turnover promotes the importance of bee diversity for crop pollination at regional scales. Science 359:791–793. https://doi.org/10.1126/science.aao2117
- Mouquet N et al. 2025. Spatial Insurance of Distinct Ecological Functions. Ecology Letters 28:e70266. https://doi.org/10.1111/ele.70266

## Draft figures and audit (v0.7)

![Figure 1 — design, synthetic example](../results/20261203_regional_lineage_shock/integrated_figures/fig1_design.svg)

![Figure 2 — observed coverage and decomposition](../results/20261203_regional_lineage_shock/integrated_figures/fig2_coverage.svg)

![Figure 3 — diagnostic contrasts and failed gates](../results/20261203_regional_lineage_shock/integrated_figures/fig3_diagnostics.svg)

[Full figure captions and reproducibility](../results/20261203_regional_lineage_shock/integrated_figures/README.md) · [Numerical source table](../results/20261203_regional_lineage_shock/integrated_figures/figure_source.csv) · [Preliminary data citation/reuse audit](FD_ADAPTIVE_GAIN_SOURCE_AUDIT_20261204.md). All source summaries are from archived successful logs; no new empirical effect or raw redistribution. Journal-specific sizing and final visual review remain.

## Author-review boundary and pending validation

The existing FD plant-visitor manuscript uses overlapping bee source inputs and asks a different network-level question. The present paper's unique primary endpoints are matched regional candidate coverage and pair covariance; do not reuse earlier hypothetical-loss or species-pool genus-coherence results as independent evidence or duplicate primary findings. The adaptive-gain decision-routeability theorem paper remains separate. [Editorial and overlap audit](FD_ADAPTIVE_GAIN_EDITORIAL_OVERLAP_AUDIT_20261204.md). The region-record masking diagnostic completed successfully in both repositories, but the prespecified support gates failed (4/12 bee blocks, 17/30 plant regions). No effect was calculated, and no held-out transfer claim is made. See Fig. 3C and the archived verified-job receipts. This internal draft still contains identifiable repository links; a separate anonymized submission package and author-approved declarations are required.

## Data provenance and availability (working text)
The exact version identifiers for the four publisher-distributed inputs are EuPollTrait v1.0 (Miličić et al. 2025, https://doi.org/10.5281/zenodo.18032357, CC BY 4.0; data article Miličić et al. 2026, https://doi.org/10.1038/s41597-026-07513-8); European bee occurrence grid v4 (Leclercq et al. 2023, https://doi.org/10.5061/dryad.5tb2rbp8n, CC0-1.0); WCVP v16 (Govaerts 2026, https://doi.org/10.34885/egs6-cp24, catalogue CC BY 3.0); and curated global bee–plant interactions v3.1 (Noori et al. 2026, https://doi.org/10.5281/zenodo.18303036, CC BY 4.0). The publisher byte-identity and record-specific licence checks are available in the [verified audit](https://github.com/zuizui0223/adaptive-gain/blob/3ee6f73bcd774a5992db43dafca26fc14fdc7fb4/results/20261203_regional_lineage_shock/publisher_version_audit_verified_job_log.json). The NHM catalogue identifies the original resource as Araujo, Hartley and Brummit (2026), Angiosperm functional traits extracted from botanical descriptions (https://doi.org/10.5519/p3dm31kc), released under Creative Commons Attribution (precise licence version not specified in the catalogue). A fresh source replay reproduced all 59,369 compact rows byte-for-byte from the original Git-blob-pinned combined CSV, and reproduced 11,252 numeric-tube species and 10,685 accepted trait-state joins (AG run 47252970727). Full upstream source attribution remains open. The present repositories retain scripts, hash-pinned receipts and aggregate figures, not a new release of raw occurrence data. A final anonymized archive and full underlying-source attribution statement remain pending author approval. No claim of clearance of every upstream licence.

## Functional Ecology route — receiver-specific diagnostic and evidence boundary
At author request, Functional Ecology is the first-choice target and JBI the fallback. The previous JBI-formatted v0.5 remains available at commit df558a40999a284eba644ad85abd937e5aaa6fdc. The new AG receiver-specific diagnostic evaluates whether candidate plants known to share a named bee receiver in a focal region retain a documented link to that same receiver in the donor region, conditional on the focal plant being outside the donor's documented native list. Candidate native presence and same-receiver direct-record coverage are separate endpoints. The pre-outcome gates and exact matching design are recorded in AG PR #223 at a48ee6a528a2b5c5d388dd71e456dd76bd4f4e91. The diagnostic completed successfully (run 47252970727, job 144773103993; verified receipt at https://github.com/zuizui0223/adaptive-gain/blob/ec9d54a51dea1c72cb0f1818511a4198e4fe5f90/results/20261203_regional_lineage_shock/receiver_link_backup_verified_job_log.json). Both source-label panels failed their fixed sample support requirements: all labels, 13,838 eligible target–receiver links, 9,378 sampled, 126 matched, six pairs meeting the target-count minimum, zero supported focal regions; disjoint source labels, 2,734 eligible, 1,684 sampled, 25 matched, one pair meeting the minimum, zero supported focal regions. No native-presence or same-receiver link effect was calculated. This is a support failure, not an estimated null effect. No claim about realized pollination, mechanistic causation or acceptance by Functional Ecology; given the support failure, Functional Ecology remains the author-directed first-choice route but the current geographic evidence alone may be better suited to JBI. A richer independently measured functional or interaction validation would improve the Functional Ecology case. The existing FD plant-associated network draft already addresses observed visits; a joint manuscript would require an explicit overlap and claim-allocation decision, not duplication. The two existing manuscripts remain separate, and this is the only integrated working draft. Before submission, complete an anonymized manuscript with page/line numbers, separate title page and author-approved data availability and overlap declarations. No actual submission or licence clearance of every upstream source is claimed.
