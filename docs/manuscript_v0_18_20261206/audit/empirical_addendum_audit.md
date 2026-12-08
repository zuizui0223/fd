# Empirical addendum audit: FD PR136, PR141 and remaining source-support limits

Audit date: 6 December 2026. Read-only audit of saved documentation and aggregate result receipts. No model, empirical analysis, source intake, workflow or permutation was rerun. No repository change was made.

## Editorial decision

Retain the two completed cases as separate supplementary evidence with a short Discussion status paragraph. They do not independently replicate PR127's two-candidate comparison and must not be added to its eight sensitivity configurations. Villavicencio tests annual continuity of **measured floral geometry among nonoverlapping recorded host sets** and does not retain a positive joint contrast under deletion sensitivity. Somerset tests **held-out-farm prediction of conditional genus-resolved carried-pollen composition** and does retain identity-associated prediction, while the tested supply-additive predictors perform worse than the no-supply identity mean. Neither tests pollination function or replacement after loss.

These additions refine the boundary of the integrated paper: recorded partner associations can contain transferable identity information in one bounded spatial case, without establishing temporal conservation of joint resource traits, the added value of modeled supply, or realized functional compensation.

## Source identity and checks

Every downloaded repository file was fetched at the exact commit below, decoded without text transformation, and checked against GitHub's returned Git blob SHA-1 using the Git blob header and exact bytes. Independent SHA256 values, byte counts, local paths and immutable URLs are recorded in `empirical_addendum_source_manifest.json`. All nine downloaded files passed. Publisher workbooks and artifact ZIP bytes were not downloaded in this audit; their hashes and prior verification are reported only as archived in the receipts.

| Evidence | Documentation pin | Successful execution in archived receipt |
|---|---|---|
| Villavicencio / Costa Rica schema diagnostic, PR136 | `b4ff5805f28d85541d09159ff9dcf4261b7cccbe` | run 47639323502; Villavicencio job 146049808326; execution head `7f2c748fc4bc7e003bd63d24ccd2d4fb7b184fe6` |
| Somerset, PR141 | `b609a24f2493d0f83829e608d7cc5670010f8de5` | run 47643823148; job 146064054413; execution head `b7228fb095a8387488d4fb124c4c54ebefeab305` |
| Source/support synthesis, PR139 | `148b5e8c5ec19a63b6368ff6577702c80ea1c735` | Synthesis of already archived results; not a new analysis |

The downloaded Somerset specification has SHA256 `5673ab28775c4399c24632068e0794906ad018b5dd8b77bcfca17ce29c4d2ed9`, exactly equal to the receipt's `result.plan_sha256`. Its pre-score specification and later result document remain separate. The receipt reports an earlier independent local reproduction of 2,106 numeric fields with maximum absolute difference zero; this audit did **not** repeat that reproduction.

## 1. Villavicencio: completed temporal geometry comparison, without robust positive alignment

Sources: [frozen protocol and results][vdoc]; [complete aggregate receipt][vreceipt]. Local copies are in `136/docs/` and `136/results/20261203_regional_lineage_shock/`.

The original six-year Villavicencio workbook is Dryad DOI `10.5061/dryad.8cz8w9gm1`, version 5 / ID 87009. The archived selected member is `plant_pollinator_data.xlsx`, 230,652 bytes, SHA256 `182366f6742f874144a76b44cb0b0e766c315352201e84acadeb9e49036ce459`. It is the **same original field source used in Adaptive-gain**, with a different endpoint.

Source support comprises 45 plant codes, 135 visitor codes and 43 plants with valid measured corolla length and aperture. Source codes include morphotypes and should not all be relabelled as species. Of 19,022 recurring visitor-pair/year-pair candidates, 18,399 failed the exclusive-host requirement and 623 were retained. The primary comparison has six years, 15 year pairs, 42 visitor codes, 330 distinct visitor pairs and 43 plant codes. The unusually selected turnover-only subset is part of the estimand.

Shared host identities were removed between years for the combined two-visitor host sets, and each remaining roster required at least two plants. The same-visitor minus exchanged-visitor contrast measures joint Gaussian-kernel similarity of source-standardized, static floral length and aperture. The units are **similarity differences, not percentages or percentage points**. Positive matrix cells identify recorded links; zeros were not interpreted as latent absence. All six predefined case configurations passed their own bounded support requirements.

| Scope | Inverse pair recurrence | Quartets | Visitors | Unique visitor pairs | Joint same − exchanged | Leave-one-year range |
|---|---|---:|---:|---:|---:|---|
| All year pairs | No | 623 | 42 | 330 | +0.0016766884 | −0.0099952081 to +0.0119000949 |
| All year pairs | Yes | 623 | 42 | 330 | +0.0053911932 | −0.0087448930 to +0.0150354323 |
| Adjacent years | No | 253 | 33 | 207 | +0.0010633389 | −0.0047812798 to +0.0047095188 |
| Adjacent years | Yes | 253 | 33 | 207 | +0.0017667506 | −0.0028474672 to +0.0045720592 |
| Strict 2008–2011 | No | 380 | 37 | 267 | −0.0094310266 | −0.0265996252 to +0.0077698094 |
| Strict 2008–2011 | Yes | 380 | 37 | 267 | −0.0090844142 | −0.0276195198 to +0.0090448890 |

The primary joint means are 0.3280062857 for the same visitor and 0.3263295973 for exchanged identities. Every joint deletion range includes zero, as does every joint-minus-product-of-marginals deletion range. The joint-minus-product point contrast also changes sign across weighting/scope. The warranted statement is **no robust positive joint floral-geometry alignment in this completed comparison**, rather than an estimated biological zero or evidence that niches are intrinsically unstable.

Material boundaries: one pooled region; repeated years and visitor pairs; different site/effort scope in 2006–2007 versus 2008–2011; detection/effort limitations already documented in AG; static geometry without resource-intake or reward measurement; no inference of true rewiring, intrinsic preference or pollination. The earlier response-conditioned phenology issue is retained by not reusing phenological overlap. Leave-year ranges are descriptive sensitivity ranges, not confidence intervals. This is neither a macroecological replication nor an independent AG replication.

## 2. Somerset: supported identity prediction with worse performance after the tested supply addition

Sources: [frozen specification][splan]; [results and interpretation][sdoc]; [full receipt][sreceipt]; [separate author-panel provenance audit][saudit]. Local copies are in `141/docs/` and `141/results/20261203_regional_lineage_shock/`.

The original source is Timberlake et al., Dryad DOI `10.5061/dryad.3ffbg79s7`, version 4 / ID 300285, published 19 June 2024. The frozen metadata-defined July cohort comprises **93 workers, three source bee identities, three farms, seven capture dates during 26 June–14 July 2017, and nine farm-by-identity cells with 7–11 individuals each**. The source labels are `Bombus.lapidarius`, `Bombus.pascuorum` and `Bombus.terrestris`. The common frame contains 29 genera represented in independent floral surveys at every farm. Pollen detections were not used to select the frame. Twenty-three admitted read-assignment columns map upward to 21 genera; eight survey genera have no resolved assignment column and stay in the frame.

The endpoint is squared Euclidean prediction error over the 29 normalized genus coordinates of **carried-pollen DNA relative read assignments (RRA)**. Training uses two farms and predicts the third. Individuals are averaged within bee/farm cells, bee cells equally within farm and farms equally. Primary floral-unit supply is source-modeled daily GAM output at the actual capture date; nectar/pollen sensitivities use compiled source coefficients. These are not directly measured specimen-level intake or nutritional supply. A fixed Euclidean simplex projection is used for additive predictions.

| Weighting | Supply | Shared-additive loss | Identity-additive loss | Relative error reduction | Positive farm gains | Actual correspondence rank |
|---|---|---:|---:|---:|---:|---:|
| Equal individuals | Floral units | 0.477028 | 0.399222 | 16.31% | 3/3 | 2/36 |
| Equal individuals | Nectar | 0.474133 | 0.388189 | 18.13% | 3/3 | 2/36 |
| Equal individuals | Pollen | 0.367633 | 0.293828 | 20.08% | 3/3 | 2/36 |
| Retained-RRA fraction | Floral units | 0.469149 | 0.380056 | 18.99% | 3/3 | 1/36 |
| Retained-RRA fraction | Nectar | 0.467500 | 0.377406 | 19.27% | 3/3 | 1/36 |
| Retained-RRA fraction | Pollen | 0.361562 | 0.276687 | 23.47% | 3/3 | 1/36 |

The exact primary gain is 0.07780592466960085, a **16.3105577481% relative error reduction**, not a coverage percentage-point effect. Primary farm gains are B +0.1104508470 (31 workers), EM +0.1073683480 (33 workers), and ET +0.0155985790 (29 workers). Sign agreement does not remove the substantial variation in magnitude.

The competing no-supply result is indispensable. The equal-weight identity mean without supply has loss **0.2691506222**, versus 0.3329294929 for the shared no-supply mean. Its coverage-weighted counterpart has loss **0.2529182733**, versus 0.3255781484. In both weightings the identity mean without supply beats **every** tested supply-additive predictor. At each matching shared/identity complexity, the no-supply version beats the corresponding additive version for every supply baseline. Do not state that the shared no-supply mean beats every identity-additive predictor: the pollen identity-additive predictor is better than that shared mean.

Thus source identity carries spatially transferable information about recorded pollen composition in this bounded frame, but the tested additive use of modeled supply adds no predictive advantage. This does not imply that resource supply is biologically irrelevant or that all alternative supply models would fail. All six cases must accompany the positive primary contrast.

Material boundaries: only three farms in one region/year; dates vary by source identity; colony identities are unknown; RRA can reflect incidental pollen, differential adherence and assay/assignment effects; gardens/cereal fields were excluded from the floral survey. Mean retained RRA is 86.4893%, median 99.0861%, minimum 1.6208%, fifth percentile 12.5259%. All 93 profiles have positive retained totals and are retained; coverage weighting cannot recover excluded assignments or correct the observation process. The eight unresolved genera have no resolved reads, not proven absence. The finite 36-correspondence reference preserves local groups and dates; ranks 2/36 or 1/36 are **not population-calibrated p-values** and do not add farms. July spatial support does not repair missing September identities or the woodland temporal alignment failure.

The inspected author-release processed workbook and its 188-versus-187 record difference were explicitly excluded as analysis inputs. This audit should not present that difference as an error in the current 93-worker analysis.

## 3. Remaining resource-trait and source failures: preserve distinct statuses

This section is transcribed from the [pinned PR139 synthesis][synthesis139], not independently recalculated or exhaustively reaudited.

| Diagnostic | Archived support/status | Editorial interpretation |
|---|---|---|
| NHM tube/petal | 89 joint source species, 111 links, zero admitted webs | Insufficient source/network support; no biological effect estimated |
| Liu tube/sugar | 83 joint source species, 74 network overlap; 114 webs, 446 species-disjoint quartets; only 13 bees/5 genera/8 provenance groups/9 blocks | Final fixed support gates fail; not a negative effect |
| KB tube/nectar production | 287 joint source species, 45 network overlap; three webs, zero quartets | No supported effect |
| KB tube/pollen | 134 joint source species, 47 network overlap; 13 webs, eight quartets, three bees/two pairs | No supported effect; complete three-axis source has only 19 taxa/nine network plants |
| Costa Rica deposited subset, PR139 | 194 binary links, 58 plants, 22 bird codes, five eligible sites; 19 species-disjoint and nine genus-disjoint quartets | Both case gates fail, no effect. Original 6,917-versus-6,925 census discrepancy remains unresolved |
| Original EuPollTrait-dependent matched-roster/same-resource comparisons, PR128/129; recovery PR138 | Official request timed out before source integrity verification; empirical steps skipped | Unexecuted/missing tests, not a biological null; do not reopen sources or rerun |

The PR136 Costa Rica schema diagnostic's zero exact combined-identity rows is an earlier integration failure. It was later followed by a documented crosswalk and the distinct PR139 deposited-subset case. A current SI status must show that progression without treating the early zero as absent visits or claiming the original published census was reconciled.

## 4. Verified source attribution

The following bibliographic details were checked against the original publisher and Dryad pages. The Villavicencio article and dataset have different first authors; retain both correctly. The original source includes a separate pollination-success measurement, but the new PR136 temporal comparison does not use it. Therefore say that **this endpoint** does not measure pollination function, rather than that the entire source contains no functional data.

- Peralta G, Vázquez DP, Chacoff NP, Lomáscolo SB, Perry GLW, Tylianakis JM. 2020. Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant–pollinator interactions. *Ecology Letters* 23(7):1107–1116. https://doi.org/10.1111/ele.13510
- Chacoff NP, Vázquez DP, Lomáscolo SB. 2020. Data from: Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant-pollinator interactions [Dataset]. Dryad. https://doi.org/10.5061/dryad.8cz8w9gm1 — analysis pin: version 5, ID 87009, 14 October 2020.
- Timberlake TP, de Vere N, Jones LE, Vaughan IP, Baude M, Memmott J. 2024. Ten-a-day: Bumblebee pollen loads reveal high consistency in foraging breadth among species, sites and seasons. *Ecological Solutions and Evidence* 5(3):e12360. https://doi.org/10.1002/2688-8319.12360
- Timberlake T, de Vere N, Jones L, Vaughan I, Baude M, Memmott J. 2024. Ten-a-day: bumblebee pollen loads reveal high consistency in foraging breadth among species, sites, and seasons [Dataset]. Dryad. https://doi.org/10.5061/dryad.3ffbg79s7 — analysis pin: version 4, ID 300285, 19 June 2024. Dryad displays first names without all middle initials; the article supplies the full initials above.

Publisher pages: https://onlinelibrary.wiley.com/doi/10.1111/ele.13510 and https://besjournals.onlinelibrary.wiley.com/doi/10.1002/2688-8319.12360 . These citations attribute the original sources; the new calculations must still be attributed to their FD saved receipts. Neither result is described as a replication of the original publication's analyses.

## Suggested concise manuscript text

### Results/SI status paragraph

“Two additional bounded cases tested distinct prerequisites for interpreting recorded resource associations. In the Villavicencio six-year source, already used in Adaptive-gain, 623 turnover-only quartets from 42 visitor codes and 330 distinct visitor pairs gave a primary same-code minus exchanged-code joint floral-geometry similarity of +0.001677. All six leave-year sensitivity ranges included zero, and both strict 2008–2011 estimates were negative. This completed comparison did not support robust temporal conservation of joint floral geometry. In a separate Somerset source, 93 workers from three bee identities and three farms were evaluated in a floral-survey-defined 29-genus frame. Identity-specific additive prediction reduced held-out-farm carried-pollen composition error by 16.31% relative to a shared correction, with positive gains in all three farms. However, the identity-specific mean without supply had lower error than every tested supply-additive predictor. Resource-trait panels and the Costa Rica deposited-subset case failed their fixed support requirements, while the original EuPollTrait-dependent tests remained unexecuted because source recovery failed before integrity verification.”

### Discussion status paragraph

“The additional cases separate portability of recorded identity associations from conservation of a resource-trait mechanism. Somerset provides a bounded example of cross-farm information in carried-pollen associations, while neither its tested supply addition nor the Villavicencio temporal geometry comparison establishes the proposed mechanism. Their endpoints, sampling units and source frames differ from the candidate-portfolio comparison; the Villavicencio data also overlap with Adaptive-gain. They therefore complement the evidence hierarchy without supplying independent replications of joint-niche selection or evidence of effective pollination and compensatory replacement. Missing source support and failed sampling gates remain unestimated questions rather than biological negative effects.”

## Placement and terminology checklist for the editor

- Keep the core PR125–127 eight-configuration results and their denominators unchanged. These are new evidence rows, not extra configurations or effect sizes for pooling.
- Prefer an SI status table with three explicit classes: completed but nonrobust temporal comparison; bounded positive identity prediction with negative supply diagnostic; unestimated support/source failures.
- A small SI figure is optional; there is no need to alter the four main figures for these noncommensurate endpoints. If plotted, use distinct axes/units and all six configurations per case.
- Avoid “independent AG replication”, “conserved joint nutritional niche”, “observed preference”, “new pollination-function validation”, “species-loss compensation”, or a calibrated-significance claim based on deletion ranges/correspondence ranks.
- The source documents' statements that the manuscript was unchanged describe their earlier publication status. They do not block the current user-authorized editorial integration.

[vdoc]: https://github.com/zuizui0223/fd/blob/b4ff5805f28d85541d09159ff9dcf4261b7cccbe/docs/EXTERNAL_MEASURED_RESOURCE_TEMPORAL_ALIGNMENT_20261206.md
[vreceipt]: https://github.com/zuizui0223/fd/blob/b4ff5805f28d85541d09159ff9dcf4261b7cccbe/results/20261203_regional_lineage_shock/measured_resource_villavicencio_temporal_verified_job_log.json
[splan]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/docs/EXTERNAL_SOMERSET_GENUS_SUPPLY_TRANSFER_20261206.md
[sdoc]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/docs/EXTERNAL_SOMERSET_GENUS_SUPPLY_TRANSFER_RESULTS_20261206.md
[sreceipt]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/results/20261203_regional_lineage_shock/somerset_genus_supply_transfer_verified_job_log.json
[saudit]: https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/results/20261203_regional_lineage_shock/somerset_author_panel_provenance_audit.json
[synthesis139]: https://github.com/zuizui0223/fd/blob/148b5e8c5ec19a63b6368ff6577702c80ea1c735/docs/FD_RESOURCE_NICHE_VERIFIED_SYNTHESIS_20261206.md
