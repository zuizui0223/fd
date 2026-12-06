# Verified Somerset genus supply transfer case

6 December 2026. Draft PR141. The frozen analysis completed on the original pinned source files.

## Scientific finding

**Source bee identity improved held-out-farm prediction of conditional genus-resolved carried-pollen composition. Modeled supply did not improve the best fixed predictor.** These two findings must be reported together.

Using floral-unit supply as the primary reference, the bee-specific additive correction reduced squared composition prediction error by **16.31%** relative to the correction shared across bees. The gain was positive in each of the three held-out farms. It persisted under the prespecified nectar/pollen panels and the retained-RRA-fraction weighting sensitivity. However, the identity-specific mean pollen profile without a supply covariate had the lowest aggregate error of all five fixed predictors. The case therefore supports spatial portability of recorded source-identity associations within this frame, without demonstrating added value of modeled supply or a nutritional mechanism.

## Design and source

- Original [Timberlake et al. Dryad dataset](https://doi.org/10.5061/dryad.3ffbg79s7), version 4 / version ID 300285, published 2024-06-19. All three selected members match the source hashes archived in PR140.
- 93 July workers, three source bee identities, three Somerset farms, seven exact capture dates in 2017; nine farm-by-bee cells with 7–11 individuals each.
- 29 genus coordinates defined exclusively by representation in the independent floral survey tables at every farm. No pollen detections were used to choose the frame.
- Original RRA categories were aggregated only upward to exact source genera. The 23 mapped read-assignment columns represent 21 genera; eight other survey genera remain in the fixed frame without a resolved RRA column.
- Original daily GAM flower estimates are matched to each individual’s capture date and farm. Nectar/pollen coefficients are compiled source values. No author-processed seasonal panel, negative clipping, genus-to-species expansion, pseudocount, or coverage exclusion threshold is used.
- The [frozen specification](EXTERNAL_SOMERSET_GENUS_SUPPLY_TRANSFER_20261206.md) and scripts were committed at [`b7228fb095a8387488d4fb124c4c54ebefeab305`](https://github.com/zuizui0223/fd/commit/b7228fb095a8387488d4fb124c4c54ebefeab305) before empirical scoring. Results are kept in this separate document so the specification hash remains unchanged.

## All prespecified supply and coverage panels

Loss is squared Euclidean error summed over the 29 conditional genus coordinates. Individuals are averaged within cells, the three bee cells equally within each farm, and the three farms equally. Coverage sensitivity uses retained RRA fractions within cells for both training and scoring, while preserving equal outer weights and all 93 individuals.

| Weighting | Supply reference | Shared loss | Identity loss | Gain (shared − identity) | Relative error reduction | Positive farm gains | True identity alignment rank |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Equal individuals | Floral units (primary) | 0.477028 | 0.399222 | 0.077806 | 16.31% | 3/3 | 2/36 |
| Equal individuals | Nectar | 0.474133 | 0.388189 | 0.085944 | 18.13% | 3/3 | 2/36 |
| Equal individuals | Pollen | 0.367633 | 0.293828 | 0.073805 | 20.08% | 3/3 | 2/36 |
| Retained-RRA fraction | Floral units (primary) | 0.469149 | 0.380056 | 0.089093 | 18.99% | 3/3 | 1/36 |
| Retained-RRA fraction | Nectar | 0.467500 | 0.377406 | 0.090094 | 19.27% | 3/3 | 1/36 |
| Retained-RRA fraction | Pollen | 0.361562 | 0.276687 | 0.084875 | 23.47% | 3/3 | 1/36 |

The finite correspondence reference preserves complete local bee groups, including their sample counts, dates, pollen profiles and supply, while changing cross-farm identity correspondences. All 36 alignments are archived, including the actual alignment. Primary-weight results rank second (two alignments at least as good); coverage-weighted results rank first (one alignment at least as good), with one tied-to-observed assignment in each panel. **These ranks are not population-calibrated p-values and do not increase the number of farms.**

### Primary floral-unit results by held-out farm

| Held-out farm | Individuals | Shared loss | Identity loss | Identity gain |
| --- | ---: | ---: | ---: | ---: |
| B | 31 | 0.402164 | 0.291713 | 0.110451 |
| EM | 33 | 0.524238 | 0.416870 | 0.107368 |
| ET | 29 | 0.504682 | 0.489083 | 0.015599 |

The signs agree but the magnitudes differ substantially. In particular, the gain in ET is smaller than in B and EM. No new subset is selected using this pattern.

## The competing no-supply predictors

| Fixed predictor | Equal-individual loss | Coverage-weighted loss |
| --- | ---: | ---: |
| Floral-unit supply alone | 0.659766 | 0.669012 |
| Floral-unit supply + shared correction | 0.477028 | 0.469149 |
| Floral-unit supply + identity correction | 0.399222 | 0.380056 |
| Shared mean pollen profile, without supply | 0.332929 | 0.325578 |
| Identity mean pollen profile, without supply | 0.269151 | 0.252918 |

Without supply, identity reduces error relative to the shared mean by 19.16% under equal-individual weights and 22.32% under coverage weights. At corresponding shared/identity complexity, each no-supply predictor beats all three additive supply versions. The identity mean without supply also beats every tested additive predictor. Do not claim that the shared no-supply mean beats every identity-additive model: it does not.

These comparisons do not support added predictive value from the supplied covariate through the fixed additive rule. They do not show that floral supply is biologically irrelevant, that all source GAMs are wrong, or that every other possible supply model would fail. No further model or score search was performed.

## Coverage and interpretation limits

Mean retained RRA is **86.49%**, median **99.09%**, minimum **1.62%**, and fifth percentile **12.53%**. All 93 primary profiles have positive retained totals; none was dropped. The coverage-weighted sensitivity maintains the sign of the result, but it cannot recover omitted reads or correct an unknown observation process.

The eight fixed-frame genera lacking a resolved assignment column are Angelica, Calystegia, Cirsium, Galium, Geranium, Heracleum, Lapsana, Torilis. Their zero resolved reads do not establish biological absence. Family/tribe assignments were not allocated to those genera. Some supply-only prediction error therefore reflects the taxonomic observation frame as well as ecological variation.

RRA describes sequencing composition of pollen carried on bees, not pollen intake or transported pollen mass. Independent flower counts support the source model, but the daily values used here are modeled, and reward coefficients come from published estimates. Gardens and cereal fields were outside the original floral surveys. Capture dates, unknown colonies, morphological pollen adherence, assay effects and unmeasured environment can contribute to the recorded patterns.

The spatial July design is supported. The broader temporal design is not: the three recurring identities are not all represented in the September farm panels. Woodland visitation lacks date/year fields needed to isolate the October 2016 floral-survey window. These failures remain distinct from the positive July prediction case.

## Integration into the FD evidence hierarchy

> Within a floral-survey-defined common-genus frame, source bee identity carried transferable information about genus-resolved pollen associations across three Somerset farms. This pattern persisted when profiles were weighted by their represented RRA fraction. A simple identity-specific mean profile nevertheless predicted better than the tested supply-additive rules. The case supports local spatial portability of recorded associations, while leaving their nutritional mechanism and functional consequences unresolved.

Treat this as one bounded case alongside earlier negative and support-limited analyses. It does not test species redundancy, phenotype similarity, joint nutritional conservation, temporal persistence, effective pollination or compensatory replacement. It does not rescue PR128/129 source blockage or PR132–139 support/temporal results, and it does not create an independent meta-analysis of their different endpoints. The existing manuscript and main branch are unchanged.

## Verification record

- [Completed workflow run 47643823148](https://github.com/zuizui0223/fd/actions/runs/47643823148), job 146064054413, exact execution head `b7228fb095a8387488d4fb124c4c54ebefeab305`.
- Ownership screen, source builder self-tests, true simplex projection, equal-cell weighting, weighted fitting/scoring, synthetic identity transfer, 36 correspondences and held-out prediction independence passed.
- Exact original member hashes, code hashes and specification hash verified. The structured result was extracted once from the completed job log.
- Independent local reproduction at the same code commit matched source/mapping/support audits exactly and all **2,106** compared numerical result fields with maximum absolute difference **0**; NumPy/pandas versions were identical across Python 3.11.18 and 3.12.16.
- [Full verified result receipt](../results/20261203_regional_lineage_shock/somerset_genus_supply_transfer_verified_job_log.json) preserves all models, folds, correspondences, coverage summaries and literal mappings.
- [Separate author-panel provenance audit](../results/20261203_regional_lineage_shock/somerset_author_panel_provenance_audit.json) records the inspected author-release hashes and the 188/187 record difference. Its files are not inputs to this analysis.

The original specification and analysis code remain fixed after these results.
