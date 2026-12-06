# v0.18 scientific and editorial review

6 December 2026. Read-only review of `fd_integration/docs/manuscript_v0_18_20261206/FD_AG_manuscript_v0_18.md`, emphasizing Abstract items 4–5, additional-diagnostic Methods, PR130/131/136/141 Results and their Discussion. Compared with the exact-source follow-up audits, pinned source protocols and receipts, and the new supporting-information sections. No empirical analysis or source recovery was rerun. No manuscript file was edited by this reviewer.

## Final verification status

The editor applied all three precision edits below. I re-read the changed Abstract, Methods and PR131 Results and verified the frozen Markdown SHA256 as `ecc0d8f9a3dcf1060d50531311ee2eb02012bd0071f8837d5bd76356626b9fdd`. The Abstract now names the all-bee cohort and primary paired context contrast; Methods now identifies modeled daily supply and compiled nectar/pollen coefficients; Results explicitly labels individual/uniform selection and states that deletion ranges span zero. No scientific value or main-figure content changed. **All findings in this review are resolved; no outstanding scientific correction remains.**

## Decision

The added evidence is integrated with the correct scientific hierarchy. I found no erroneous numerical estimate, percentage/percentage-point substitution, unsupported sign claim, promotion of source failure to a biological null, or causal attenuation claim. The text preserves the original PR125–127 context-dependent recorded-coverage result and does not reinterpret it as realized functional compensation. PR131 is a distinct conditional diagnostic; Villavicencio and Somerset remain separate endpoint-specific cases. Their addition does not change the meaning of the eight original sensitivity configurations.

Three short precision edits were recommended to make the main text stand on its own more clearly. These clarified the comparator, cohort and measurement status and did not require additional analysis. The recommendations and rationale are retained below as the review record; all were verified as implemented in the frozen source.

## Resolved small edits

### 1. Abstract item 4: name the different cohort and primary comparison

Current wording starts the new control with “A separate same-resource diagnostic” and later says “the paired context contrast was not robust.” Add **all-bee** and **primary**:

> A separate all-bee, same-resource diagnostic fixing individual overlap and remote records yielded a small joint-selection increment, which was not retained under additional donor-degree conditioning; the primary paired context contrast was not robust.

The all-bee source frame does not require the original measured-trait intersection, uses a different individual score and geographic construction, and is not the blocked original-cohort morphology control. “Primary” also makes clear that the statement concerns fixed-hit conditions. Some other PR131 context deletion ranges are wholly positive or negative; the manuscript correctly retains that full pattern in Table S5b. The existing Abstract wording is defensible in context, but these two words prevent a stronger interpretation when the Abstract is read alone.

Source: `followup_sources/fixed_marginal_audit.md`; [PR131 protocol at the audited head](https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/docs/EXTERNAL_HOST_PORTFOLIO_FIXED_MARGINALS_20261206.md).

### 2. Additional-diagnostic Methods: identify Somerset's modeled supply

The main text groups the new cases as measured-resource evidence but currently never states that Somerset's daily supply is modeled, or that nectar/pollen sensitivities use compiled coefficients. The SI describes this correctly. Add one concise sentence after the Somerset endpoint sentence, for example:

> Supply predictors used modeled daily floral abundance at each capture date, with compiled nectar or pollen coefficients in the corresponding sensitivities.

If combining with the existing sentence, use:

> Fixed predictors adding modeled daily floral supply, with compiled nectar or pollen coefficients in the corresponding sensitivities, were compared with no-supply means; all 93 admitted worker profiles and all six supply/weight configurations were retained.

This keeps the ecological distinction between an independently survey-defined resource frame, source-modeled daily abundance, and measured carried-pollen DNA composition explicit. The current text already avoids calling RRA pollen mass or intake; there is no need for additional generic caveats. Optionally specify “metadata-defined July worker cohort” in this Methods paragraph to keep the seasonal support bounded without moving the full SI protocol into the main paper.

Source: `followup_sources/empirical_addendum_audit.md`; [frozen Somerset specification](https://github.com/zuizui0223/fd/blob/b609a24f2493d0f83829e608d7cc5670010f8de5/docs/EXTERNAL_SOMERSET_GENUS_SUPPLY_TRANSFER_20261206.md).

### 3. PR131 Results: label the comparator and the object spanning zero

The first numerical sentence gives 23.3207% to 23.4030% without naming the first rule in that Results paragraph. Methods explain the tie, but the small result should not be mistaken for joint versus morphology. Suggested wording:

> Joint selection increased remote coverage from 23.3207% under the tied individual/uniform rule to 23.4030% (+0.0824 points) under equal-anchor weighting, or by +0.0981 points under inverse-recurrence weighting.

Then replace “the paired same-resource difference between remote and focal contrasts crossed zero under both deletion schemes and both weights” with:

> Deletion ranges for the paired same-resource difference between remote and focal contrasts spanned zero under both schemes and both weights.

The point estimate is positive in both primary weights; its deletion ranges span zero. No change to the quantitative interpretation is required.

Source: [PR131 saved receipt](https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json), and Table S5b of the revised SI.

## Verified claims requiring no change

| Added evidence | Main-text treatment checked | Assessment |
|---|---|---|
| PR130 | +2.2575 pp joint-minus-individual remote contrast; all eight remote contrasts/ranges positive; same PR127 records and F/U distinction | Correct. It adds a comparator, not a new experiment or an independent replication |
| PR131 primary fixed hits | +0.0824/+0.0981 pp remote increments; positive both-role provenance and focal-block deletion ranges; paired context ranges span zero | Correct. Individual and uniform tie by the changed directional-sum score and exact overlap matching |
| PR131 donor-degree conditioning | 334→327 focal webs and 131→130 anchors; −0.0075/−0.0081 pp remote effects; zero-spanning remote ranges | Correct. Discussion explicitly acknowledges changed populations, strata/weights, ecological breadth and recording intensity; no “percentage explained” or causal attenuation is claimed |
| PR131 strict conditions | Four fixed-hit/fixed-hit-plus-degree configurations fail 11-versus-12-block requirement | Correctly unestimated. Roster-only strict negative comparisons remain visible; the SI preserves all 12 conditions |
| PR136 Villavicencio | 623 quartets, 42 visitor codes, six years, 330 visitor pairs; +0.001677 similarity difference; all six year-deletion ranges span zero; strict point estimates negative | Correct units and bounded conclusion. Source reuse with Adaptive-gain and the unused separate functional endpoint are stated |
| PR141 Somerset | 93 workers, three bee identities, three farms, 29-genus frame; 16.31% relative prediction-error reduction; primary identity-additive loss 0.399222 versus no-supply identity loss 0.269151 | Correct. Percentage is a relative error reduction, not a coverage-point effect. All six configurations and the lower no-supply loss remain visible |
| Missing controls/support | Original trait archive retrieval failure; resource-trait support gates | Correctly unestimated, not null effects. The all-bee diagnostic is not substituted as a successful original-cohort replay |

The Somerset statement that the identity-specific mean without supply beats every tested supply-additive predictor is supported. The text does not make the incorrect stronger claim that the shared no-supply mean beats every identity-additive model. The finite correspondence ranks are not promoted to population p-values. The Villavicencio result is described as lack of robust positive temporal geometry alignment, rather than a proved ecological zero or intrinsic niche instability.

## Discussion and figure coherence

The revised Discussion makes the ecological implication clear: an observed resource-use alternative must be defined relative to its anchor, resource set and spatial frame. It retains the meaningful mismatch between locally similar portfolios and portfolios with broader cross-region recorded links, while the stronger combination-specific interpretation is limited by the later diagnostics. This is more informative than either suppressing the remote advantage or treating it as functional replacement.

The additional tests do not require changing the four main figures. Main Figures 1–4 continue to describe the PR125–127 selection rules, separate F/U denominators, geographic FD–Adaptive-gain context and all eight remote configurations. Tables S4–S9 carry the new comparisons with distinct units and cohorts. A PR127→PR131 connected attenuation plot would be misleading and is correctly absent. Keeping the original Adaptive-gain native-plant result as separate geographic context, rather than as a replication of the bee niche selector, remains scientifically appropriate.

No further scientific correction or empirical execution is indicated by this review.
