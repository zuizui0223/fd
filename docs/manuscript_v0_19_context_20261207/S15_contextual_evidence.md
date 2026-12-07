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
