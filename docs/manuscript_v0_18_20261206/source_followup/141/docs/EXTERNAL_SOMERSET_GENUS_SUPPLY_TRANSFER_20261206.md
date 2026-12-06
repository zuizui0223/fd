# Somerset: survey-defined genus supply and held-out-farm pollen prediction

6 December 2026. **Analysis specification frozen before calculation of the new empirical prediction contrasts.** This is a separate bounded case following the verified PR140 source intake. It does not reopen or change any previous FD support gate, estimand, null result, or failed source acquisition.

## Question and scope

Does source bee identity improve prediction of carried-pollen composition on a held-out farm, beyond a correction shared across bee species to modeled floral supply at each specimen's capture date?

The endpoint is the relative composition of DNA read assignments that can be aggregated upward to a fixed set of source-literal genera represented in independent flower surveys. It is conditional on that genus frame. It is not consumed pollen mass, complete diet, nutrient selection, pollination effectiveness, functional compensation, or a causal preference coefficient. Three farms in one region and year do not establish macroecological replication.

This prediction question addresses a prerequisite for using recorded resource associations in transfer arguments. It is distinct from the original paper's analyses of individual richness, community diversity, preferences, and ordination. It is also distinct from the earlier FD joint-resource-trait conservation tests. No trait distance or joint nectar/pollen conservation effect is estimated here.

## Source and provenance decisions

Use only the three selected files from [Dryad 10.5061/dryad.3ffbg79s7](https://doi.org/10.5061/dryad.3ffbg79s7), version 4, version ID 300285, published 2024-06-19. Their exact byte counts and SHA256 values were verified in PR140 and are frozen in `available_resource_pollen_loads_intake_verified_job_log.json`. Reacquisition must match those member pins; dynamic ZIP metadata are not the biological identity criterion.

The [primary paper](https://besjournals.onlinelibrary.wiley.com/doi/full/10.1002/2688-8319.12360), sections 2.2–2.6, documents independent floral transect surveys, daily GAM predictions, literature-derived per-floral-unit nectar/pollen coefficients, whole-body pollen removal, and semi-quantitative RRA. Gardens and cereal fields were not surveyed. Source RRA may reflect carried or incidental pollen and assay/assignment effects. Its manual filtering cannot be undone by this analysis.

The official author release `tom-timberlake/bumblebee_foraging` v1.0, commit `8dffeb36e6ec3e5ae3e674bba959bff5d79d5748`, was inspected without executing its R code. It is not an input to this analysis. Its processed consumer workbook has 188 rows versus 187 original profiles, and its spring panel changes some positive Hyacinthoides entries to zero. The original paper explicitly trims observed and null panels to taxa detected in both floral surveys and pollen loads. Daily-to-period construction and taxonomic grouping are not fully recorded in the inspected processing code. These are reasons to use the original daily source and a survey-defined genus frame rather than inherit the processed seasonal panels.

No 1% read cutoff is introduced. The retrieved main methods do not establish such a rule. Source zero/positive assignments are retained, and source RRA totals are audited rather than assumed to equal one exactly.

## Fixed frame, cohort, and transformations

1. Require unique original plant–farm keys and unique source column labels. Parse unambiguous source labels with an anchored, explicit Latin-token rule. Upward aggregation to an explicitly named genus is permitted; family, tribe, compound, ambiguous and malformed categories are not allocated downward. No fuzzy matching, synonym lookup, inferred species expansion, or taxonomic rescue is allowed. Two explicit original genus annotations, `Salix.spp.` and `Arctium.agg.`, map only to their literal genera. Record every admitted and excluded source label.
2. Define G as the intersection of genera represented by at least one floral-table row in each of farms B, EM and ET. Use the floral table only. Do not select genera using pollen detections, positive date-specific supply, fit quality or prediction outcomes. Genera with no admissible RRA column remain in G with no genus-resolved assignment; that zero is not evidence of biological absence. G is a common represented-genus frame, not a complete floral opportunity census.
3. Join RRA profiles to specimen metadata by exact unique specimen code. Require farm and month agreement. Use the source July period (26 June–14 July 2017), worker caste, and source bee identities `Bombus.lapidarius`, `Bombus.pascuorum`, and `Bombus.terrestris`; require agreement with the specimen's provisional identity for admitted rows. This design was selected from metadata and support counts before prediction contrasts: all three identities recur in all three farms, and all 93 July profiles are workers. April includes queens and an identity discrepancy; September lacks a complete three-species design. This spatial case does not repair the failed seasonal-transfer design.
4. For individual i, sum only exact genus-only or accepted within-genus RRA assignment categories into G, then normalize their retained total to one to form p_i. Require finite nonnegative RRA. Exclude a zero-retained-total row only because its conditional composition is undefined. Report retained RRA fractions and excluded rows, including per farm/bee summaries. There is no coverage cutoff to tune.
5. Use the actual specimen capture date and farm to select the original daily floral abundance. For each genus, sum species-level daily floral units. For the two sensitivities, first multiply each species' floral units by its own source nectar or pollen coefficient, then sum within genus. Never multiply mean genus reward by summed abundance. Normalize within G to form q_i for each baseline.
6. Require finite nonnegative selected daily values and reward coefficients, positive supply totals and exact date columns. No negative clipping, pseudocount, floor, missing-date substitution or interpolation is allowed. The annual daily table contains negative model estimates, but the metadata-defined July dates were checked before model fitting and contain none. No genus is removed because a supply value is zero. Represented rows in every farm avoid inventing missing plant–farm values.
7. The bounded prediction support gate is exactly three farms and three bee labels, at least two admitted individuals in every farm–bee cell, and at least two genera. These are design-specific minimum replication requirements, not replacements for any earlier macro or quartet gate. Preserve a gate failure without estimating an effect.

## Fixed prediction rules

Primary baseline: modeled floral units (FU), which uses fewer compiled reward assumptions. Prespecified sensitivities: source-derived nectar sugar supply and pollen-volume supply. Use identical individuals, genus coordinates and scoring weights in all three panels. Report every panel.

For each individual, r_i = p_i − q_i. For source bee identity s in training farm g, r_gs is the mean of r_i over that cell. Hold out each farm f in turn. The identity correction r_s,−f is the equal mean of r_gs in the other two farms. The shared correction r_shared,−f is the equal mean of the three identity corrections.

For each held-out individual, compare:

| Model | Prediction |
| --- | --- |
| Supply only | q_i |
| Shared additive correction | Euclidean simplex projection of q_i + r_shared,−f |
| Bee identity additive correction | Euclidean simplex projection of q_i + r_s,−f |

Euclidean simplex projection enforces nonnegative entries summing to one; it is not clipping and renormalization. For example, the projection of (−0.2, 0.8, 0.4) is (0, 0.7, 0.3). There are no fitted tuning parameters. Corrections may represent behavior, imperfect source supply, incomplete surveys, taxonomic resolution, assay effects or unmeasured context. They must not be interpreted as selection coefficients. A positive predicted component at modeled zero supply is permitted for this prediction rule and is not asserted to be a biologically available resource.

Report two additional fixed diagnostics: shared and identity-specific mean training pollen profiles without the supply baseline, with the same equal farm/bee weights. These reveal whether the supply covariate itself improves prediction; they do not create an alternative primary endpoint.

## Loss, weighting, and finite correspondence reference

Use squared Euclidean composition error, summed across genera. Average individuals equally within each farm–bee cell, then the three bee identities equally within each farm, then the three held-out farms equally. Use exactly the same weighting for shared and identity models. Training corrections are likewise equal-weighted across farms and bee identities.

Primary contrast G = loss(shared additive) − loss(identity additive). Positive G means adding source bee identity improves held-out composition prediction under the specified rule. Report absolute loss, relative reduction against the shared model, every farm's contrast and the no-supply diagnostics. Do not select a metric or support subset after looking at these contrasts.

### One fixed coverage-weighted sensitivity

Before empirical prediction calculation, the source-only audit found 93 admitted profiles and 29 common survey genera. Retained RRA has mean 0.864893, median 0.990861, minimum 0.016208 and fifth percentile 0.125259. No profile has zero retained RRA, and none is removed. The very low retained fractions in some individuals are a material limitation: normalizing a small fragment can give it equal influence to a nearly complete profile.

Therefore predeclare one additional weighting sensitivity, on every one of the three supply baselines. Set each individual's weight to its retained RRA fraction. Apply it consistently to within-cell training residual/profile means and within-cell scoring. Keep equal weights across farms and bee identities; retain all 93 profiles and all 29 genera. The primary analysis remains equal-individual weighting. Report both regardless of direction. These are coverage weights, not inverse-variance weights, pollen mass or a correction for unobserved diet. Neither analysis reconstructs reads outside the fixed genus frame.

As a finite identity-correspondence reference, preserve each complete local bee-species group, its dates, sample count, profiles and supply. Fix farm B's group labels and enumerate all six label permutations in each of EM and ET: 36 total alignments, including the actual alignment. Refit and rescore every alignment. Report the actual alignment's rank, ties and fraction of alignments with an equal or greater G, using fixed absolute tie tolerance 1e-12. This is not a population-calibrated p-value, and the 36 assignments do not add farm replication. Do not add an individual permutation test after seeing the result.

Date-specific modeled supply improves alignment but does not remove all date-associated variation. Source species differ in their capture-date distribution; unknown colony identities and sampling/assay processes limit causal or population inference. The correspondence reference preserves local date composition but cannot prove exchangeability of natural species labels.

## Verification and reporting

Before empirical execution, verify true simplex projection, equal-cell weighting, synthetic identity transfer, all 36 correspondences, and independence of held-out predictions from held-out pollen observations. Verify source parsing and invalid-value rejection separately. Run the repository ownership boundary screen with every added file registered.

The analysis script reads exact publisher files, emits only source/mapping audits and aggregate predictions/losses, and records its code hashes, specification hash, source pins, runtime versions and execution commit. The GitHub plan/code commit must exist before the new empirical contrast is calculated. Record the completed job's structured result directly and independently reproduce the aggregate scores using the reverified source cache. A successful workflow is not itself a biological success criterion.

Existing integrated manuscript and main branch remain unchanged. Interpret the bounded result alongside the earlier positive, negative, blocked and support-limited analyses. Do not promote a local genus-assignment prediction result to conservation of joint nutritional niches or realized ecological replacement.
