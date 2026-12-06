# Adaptive-gain evidence audit for FD integration — 6 December 2026

## Scope and source freeze

Read-only inspection; no empirical code or workflows were run. The FD integrated manuscript inspected was `docs/FD_ADAPTIVE_GAIN_GEOGRAPHIC_COMPLEMENTARITY_DRAFT_20261204.md` at `a0748e666fa0f554491307b54b5eee85b03e5abf` (internal draft v0.16). The Adaptive-gain evidence is the Stage139 branch at `f6442b1aefca3c18f9966f5565ccb92d82fdb371`; result receipts below were read directly and their numbers compared with the current manuscript. Later AG cognition, conditional cue-order and floral-state analyses are different estimands and are not new confirmations of the FD regional resource-coverage result.

## Eligible AG contribution

The plant analysis supplies a parallel *recorded geographic candidate-coverage* result under a fixed morphological proxy. It does not test the new FD composite resource-niche selector, actual floral coavailability, functional equivalence, or a bee-versus-plant effect difference.

### Fixed two-candidate regional plant portfolio

- Original numerical tube source: 11,252 species; accepted trait-state replay: 10,685; native TDWG3 eligible frame: 318 regions. The geographic pair frame retained 3,747 pairs and 316 focal regions before fixed-portfolio support filtering.
- Fixed portfolio cohort: 31 focal regions, 324 focal-target rows. Two congeneric candidate coverage 0.2772974106477856; one congeneric plus one other-genus candidate 0.3182009310731113; difference **+0.04090352042532567 = +4.090352 percentage points**.
- Exact decomposition: pair-product contribution **+0.02891635966549243**; pair-specific geographic covariance contrast **+0.011987160759833242**. These sum to total coverage difference. The covariance is a property of documented geographic nonrecording, not temporal response covariance.
- Positive total contrast in 27/31 focal regions; leave-focal range 0.03615433782895325–0.043673496679362094. Positive covariance contrast in 25/31; leave-focal range 0.008526738340149737–0.013110250201386765. These are descriptive leverage ranges, **not confidence intervals**.
- The old aggregate decomposition assigned only 0.0005500256721878589 to “joint nonrecording.” The corrected pair-specific covariance adds the finite-roster correction 0.01143713508764539. Retain the corrected +1.20-point component, not the old +0.055-point component. This is exact arithmetic, not a new general theorem.

Receipt: https://github.com/zuizui0223/adaptive-gain/blob/f6442b1aefca3c18f9966f5565ccb92d82fdb371/results/20261203_regional_lineage_shock/pair_covariance_verified_job_log.json

Verified run: https://github.com/zuizui0223/adaptive-gain/actions/runs/47201351703 ; head `8a4664efc67b3ea74c5b66b8dbe710e7e88b0f16`, job `144593554259`. Artifact digest in the receipt is job-reported, not an independently downloaded ZIP verification.

## Boundaries that must remain visible

| Analysis | Retained support | Interpretation |
|---|---|---|
| Equal realized record-rate plant diagnostic | 28 focal regions/296 targets; gate 30 regions | No effect estimated. Cannot assert plant covariance effect persists after equal-rate matching. |
| Fixed external host-candidate portfolio | 0 supported focal regions | No host-candidate functional coverage estimate. |
| Training-only region-record masking | 17 unique focal regions, 59 focal-fold units; gate 30 regions | No transfer estimate; five folds do not make 17 regions sufficient. |
| Morphology-specific near/far plant contrast | 19 focal regions; gate 30 | No estimate. No trait-specific selection claim. |
| Receiver-specific plant link coverage | All-label 126 matched target-links, 6 eligible pairs, 0 focal regions; source-label-disjoint 25 matched links, 1 pair, 0 focal regions | No native-presence or same-receiver-link effect estimated. |
| Reciprocal repeated-window plant-carrier model | Common frame: 41 focal bee species, 128 cells, 89 plants, 1,158 unique pairs/2,938 rows, 10 provenance groups; receiver gate 50. Broad frame 42 focal bees/139 cells | All effects unestimated. These are support failures, not null effects or biological role asymmetry. |

Receipts:

- https://github.com/zuizui0223/adaptive-gain/blob/f6442b1aefca3c18f9966f5565ccb92d82fdb371/results/20261203_regional_lineage_shock/masked_region_portfolio_verified_job_log.json
- https://github.com/zuizui0223/adaptive-gain/blob/f6442b1aefca3c18f9966f5565ccb92d82fdb371/results/20261203_regional_lineage_shock/backup_trait_specificity_verified_job_log.json
- https://github.com/zuizui0223/adaptive-gain/blob/f6442b1aefca3c18f9966f5565ccb92d82fdb371/results/20261203_regional_lineage_shock/receiver_link_backup_verified_job_log.json
- https://github.com/zuizui0223/adaptive-gain/blob/f6442b1aefca3c18f9966f5565ccb92d82fdb371/results/20261203_regional_lineage_shock/floral_receiver_covariance_verified_job_log.json

## Recommended placement and revised narrative

The new FD PR125–127 resource-use endpoints should carry the main ecological contrast: preserving currently recorded local resource sets versus representing resource links recorded in other regions. The AG geographic plant result then explains why a morphologically close candidate set can gain geographic representation without demonstrating local partner interchangeability. These are connected questions with different units and outcomes; do not pool their effect sizes.

Suggested Results paragraph:

“The regional native-plant comparison provided a parallel result for candidate geography under a morphological constraint. Across 31 supported focal regions and 324 focal-target rows, one congeneric and one noncongeneric tube-length-matched candidate covered 31.82% of scored target-nonrecorded regions, compared with 27.73% for two congeners, a descriptive difference of 4.09 percentage points. Exact pair-level accounting separated 2.89 points associated with pair-product record probabilities and 1.20 points associated with geographic covariance. The equal-realized-rate, masked-region and receiver-specific plant-link diagnostics did not meet their fixed support requirements; no effects were estimated. Consequently, the plant result establishes complementary recorded geographic representation within the supported candidate sets, while the new bee resource-coverage analyses address a separate question about the resource links those candidates represent.”

Suggested Discussion bridge:

“A species can resemble another in a morphological proxy and contribute to geographic coverage while adding few of its locally recorded resources. Conversely, overlap measured in a single local network need not describe the links represented across other regions. The native-plant portfolio result supplies evidence for the geographic part of this distinction; it does not independently validate the composite bee resource-niche selector. Together, the analyses motivate defining redundancy with respect to an explicit resource set, spatial frame and candidate budget. They do not demonstrate that candidates arrive after a loss, increase their interaction rate, deliver equivalent pollen, or maintain plant reproduction.”

## Figure and wording checks for the parent editor

- Existing Fig. 2 may retain the plant +4.09 total and +1.20 covariance as a distinct regional geographic panel with the original 31-region denominator; do not place it on the same pooled biological-effect axis as FD local coverage or new remote links without clearly separating estimands.
- Existing Fig. 3 support-failure cells should remain visible or move intact to the supplement, with “not estimated” rather than zero bars.
- Existing Fig. 4 local conditional-reference result is a structural boundary on the central claim, not mechanistic confirmation of compensation.
- Current v0.16 Abstract and Discussion center morphology/geography and do not include the new composite-niche contrasts; they need substantive restructuring, not just one appended paragraph.
- Current draft says “no held-out transfer claim.” This refers to the failed Stage139 region-record masking design. If PR127 has supported excluded-group remote-link scoring, qualify this old blanket statement by endpoint; do not let a new FD supported transfer diagnostic retroactively rehabilitate failed AG masking.
- Preserve the negative measured-source Erica result and Cantwell/Zhao/Földesi support failures as distinct functional validation boundaries; none are temporal compensation findings.
- Do not import AG theoretical decision-routeability, hypothetical cue-error utilities, or cognitive-tail analyses into the empirical main claim. The mathematical manuscript stays separate and the AG regional plant result should not be published twice.

## Source interpretation cautions

NHM tube lengths are automated botanical-description extractions, not new individual-level measurements or species-specific local floral measurements. WCVP native region lists are not censused flowering assemblages. The bee and plant geographic frames differ in grain and source process; common direction does not imply a statistically tested cross-side generality or asymmetry. All unrecorded statuses should remain “not recorded in this source” rather than true absence.
