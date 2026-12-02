# Supporting information index — single cross-guild fd manuscript

Working author-review index. It points to complete methods and result ledgers already committed to fd. The separate `FD_ANONYMOUS_SUPPORTING_INFORMATION_20261201.md` is the standalone candidate; this index retains author-side provenance and is not included in the anonymous review package. No raw input files or private island-flora data are redistributed. Do not count the indexed follow-ups as independent biological replicates.

| Appendix | Contents and source | Evidence boundary |
|---|---|---|
| S1 | [European source and species-name audit](EXTERNAL_EUPOLLTRAIT_SIZE_QC_FAMILY_20261128.md), [study-ID selection](EXTERNAL_EUPOLLTRAIT_DISJOINT_VALIDATION_20261128.md), [provenance](EXTERNAL_EUPOLLTRAIT_PROVENANCE_20261128.md) | Corrected network version, species means, carrier definitions, linked sources. |
| S2 | [Fixed-margin and overlap null](EXTERNAL_EUPOLLTRAIT_SIZE_TURNOVER_20261128.md), [local dispersion](EXTERNAL_EUPOLLTRAIT_LOCAL_DISPERSION_20261129.md), [study recurrence](EXTERNAL_EUPOLLTRAIT_STUDY_RECURRENCE_20261129.md), [magnitude](EXTERNAL_EUPOLLTRAIT_MAGNITUDE_20261129.md) | Different focal units; no pooled p-value. |
| S3 | [Reciprocal plant identity](EXTERNAL_EUPOLLTRAIT_PLANT_IDENTITY_20261129.md), [CDF identity](EXTERNAL_BEE_RECIPROCAL_ALIGNMENT_IDENTITY_20261201.md), [normalized alignment](EXTERNAL_NORMALIZED_PLANT_ALIGNMENT_20261201.md), [same-month sensitivity](EXTERNAL_EUPOLLTRAIT_VALIDATION_MONTH_20261128.md) | Relative alignment, not absolute distribution equality; monthly support limited. |
| S4 | [Bombus composition](EXTERNAL_EUPOLLTRAIT_BOMBUS_COMPOSITION_20261130.md), [binary identity](EXTERNAL_EUPOLLTRAIT_BOMBUS_PLANT_IDENTITY_20261130.md), [nearest-size coverage](EXTERNAL_EUPOLLTRAIT_BOMBUS_REPLACEMENT_20261129.md), [other flowers](EXTERNAL_EUPOLLTRAIT_BOMBUS_POOL_20261129.md) | Arithmetic accounting, not actual loss or compensatory pollination. |
| S5 | [General tail test](EXTERNAL_EUPOLLTRAIT_SIZE_TAIL_20261129.md), [non-Bombus rebuilt webs](EXTERNAL_EUPOLLTRAIT_NON_BOMBUS_20261129.md), [symmetry](EXTERNAL_EUPOLLTRAIT_BOMBUS_SYMMETRY_20261130.md), [hoverfly substitution](EXTERNAL_EUPPOLLNET_BOMBUS_HOVERFLY_20261129.md), [background gradient](EXTERNAL_EUPPOLLNET_BOMBUS_GRADIENT_20261129.md), [energy](EXTERNAL_EUPOLLTRAIT_VALIDATION_ENERGY_20261128.md), [six-channel discovery](EXTERNAL_EUPPOLLNET_CHANNEL_RETENTION_20261128.md), [fixed-margin replay](EXTERNAL_EUPPOLLNET_CURVEBALL_20261128.md), [crossed and spatial audit](EXTERNAL_EUPPOLLNET_SPATIAL_SCALING_20261128.md), [floral moderation](EXTERNAL_EUPPOLLNET_ARCHITECTURE_20261128.md) | Unsupported, limited and exploratory outcomes retained. |
| S6 | [Zurich individual morphology](EXTERNAL_ZURICH_MEASURED_PLANT_IDENTITY_20261201.md), [allometry](EXTERNAL_ZURICH_PROBOSCIS_ALLOMETRY_20261201.md), [source overlap](EXTERNAL_ZURICH_EUROPEAN_PROVENANCE_20261201.md) | Fixed plant pairs, single city; conditional estimates. |
| S7 | [Zurich reproduction](EXTERNAL_ZURICH_REPRODUCTION_INTAKE_20261201.md), [NZ seed feasibility](EXTERNAL_NZ_SEED_CASE_20261130.md) | Three negative predictive gains; one Zurich species and NZ below support. |
| S8 | [Bird v2 acquisition](EXTERNAL_HUMMINGBIRD_V2_INTAKE_20261201.md), [local bill-length test](EXTERNAL_HUMMINGBIRD_LOCAL_BILL_DISPERSION_20261201.md) | 70 networks; Caribbean contributes no primary local comparison. |
| S9 | [Exact finite pool geometry](EXTERNAL_HUMMINGBIRD_FINITE_POOL_CAPACITY_20261201.md), [two-bird orientation](EXTERNAL_HUMMINGBIRD_TWO_BIRD_FLORAL_ORIENTATION_20261201.md) | 103 web summaries; 30 exact; 17 orientation candidates, one eligible. Distinct estimands. |
| S10 | [External global bee readiness](EXTERNAL_GLOBAL_BEE_LOCAL_DISPERSION_20261129.md), [EMLN readiness](EXTERNAL_EMLN_SPATIAL_AUDIT_20261128.md), [Izu source audit](EXTERNAL_IZU_MORPHOLOGY_BRIDGE_20261201.md), [external-only matched bee-removal feasibility](EXTERNAL_EUPPOLLNET_BEE_LOSS_20261128.md), [separate inter-island counts-only audit at pinned PR #94 head](https://github.com/zuizui0223/fd/blob/673286ffc95e00368923bfec525365f81c87a092/docs/FD_ISLAND_EXTENSION_DECISION_20261201.md) | Not independent confirmed macro results. No source-denial workaround or gate relaxation. |
| S11 | [Figure-source manifest](../results/20261201_external_bee_manuscript/figure_source_manifest.json), [six-analysis replay audit](../results/20261201_external_bee_manuscript/final_replay_audit.json), [claim hierarchy](FD_SINGLE_PAPER_CLAIM_FREEZE_20261201.md) | Numeric verification only, not visual proof or artifact-byte authentication. |

All existing linked records retain their source receipts. The standalone candidate condenses these methods and support tables into an anonymous coherent document; the code and data-derived summaries should be deposited separately, not uploaded as a supplementary dataset. No new biological analysis or inference in this index.

## Appendix S9 extension: identity-specific orientation in two-bird webs

In a subsequent finite-web diagnostic, we asked whether plant–visitor morphological correspondence could be detected even where the magnitude B was invariant. Within every two-carrier web, we matched degree-one plants to unambiguous exact-binomial records of positive finite corolla length in the publisher's species trait table. We required at least two measured singleton plants per bird and variable corolla length. The orientation statistic A is the probability that a randomly drawn plant recorded exclusively with the longer-billed bird has a longer corolla than one recorded exclusively with the shorter-billed bird, with half weight for ties. Conditional on the original margins and measured-singleton group sizes, we enumerated assignments using doubled midrank sums. The reference expectation is A=0.5, and its exact inclusive tail fractions describe the finite assignment space, not population-level p-values. We repeated the analysis requiring a singleton in the original, not only measured-carrier, matrix. This diagnostic concerns species-mean corolla traits, not measured local floral phenotypes, and was registered after the capacity result. [Orientation protocol](EXTERNAL_HUMMINGBIRD_TWO_BIRD_FLORAL_ORIENTATION_20261201.md).

Only one of 17 two-bird webs (one of 13 Caribbean webs) met the subsequent corolla-orientation support rule. In that network (publisher ID 17), two plants recorded only with the longer-billed bird had longer corollas than all six plants recorded only with the shorter-billed bird (A=1). One of the 28 admissible assignments attained this value; the strict original-singleton result was identical. This network had positive but invariant B=.282295 under the fixed margins. It illustrates that the scalar magnitude can be structurally fixed while identity-specific trait orientation varies. The other 16 webs failed support; no general orientation or regional effect was estimated. We do not lower the support threshold or treat this example as independent evidence of a new bird–flower matching rule.

The one eligible network is an illustration of a different estimand; 16/17 fail support and the full existing ledger remains unchanged. This material has been relocated from the main manuscript for readability, not removed from the evidence.

## Appendix S12. Connection between local dispersion, functional diversity partition and spatial alignment

[Mathematical framework and constructed counterexample](FD_TRAIT_PARTITION_ALIGNMENT_FRAMEWORK_20261201.md). This appendix distinguishes the recorded link-weighted pool, trait partition and plant-identity alignment. It explicitly connects fixed-margin local distinct-pair gains to the link-weighted additive Rao between-plant distance, and records why the published empirical study-weighted gains are not interchangeable with the partition. The synthetic examples and code check no biological measurements. No change to the earlier S1–S11 evidence or five main figures.

- Zurich measured normalized orientation extension: [protocol and result](EXTERNAL_ZURICH_NORMALIZED_ALIGNMENT_20261201.md). Main text reports the positive joint case and heterogeneity, Appendix S6 retains methods, fixed-pair support and marginal/strict diagnostics.

- Zurich cross-fitted normalized mouthpart residual diagnostic: [protocol and result](EXTERNAL_ZURICH_NORMALIZED_ALLOMETRY_20261201.md). Substantive result and heterogeneity in main text; support, conditional bootstrap and refit details in S6.

- Absolute versus relative alignment: [protocol and result](EXTERNAL_ABSOLUTE_ALIGNMENT_GEOMETRY_20261201.md). Primary absolute-distance contrast unsupported; exact mixture/contrast accounting and descriptive Zurich counterpart in main Results, details in S12.

- Reciprocal visitor-genus-conditioned reference: [protocol and executed result](EXTERNAL_RECIPROCAL_VISITOR_GENUS_20261202.md). Exact expected signed G reproduces most of the observed gain; residual fails registered intervals and permutation. Main Results and S4; not a causal taxonomic contribution or equivalence claim.

- Natural-community measured cases: [Grass protocol and result](EXTERNAL_GRASS_MEASURED_CASE_20261202.md), [Chacoff adverse result](EXTERNAL_EMLN_TRAIT_TURNOVER_20261128.md). Both in article Results; source and conditional support details in S6. [DoPI source readiness](EXTERNAL_GRASS_DOPI_READINESS_20261202.md), [verified counts](../results/20261202_external_grass_dopi_readiness/dopi_counts_from_verified_job_log.json): not an ecological effect, pending original-study and direct-method audit.

- Original macroanalysis: [hypothetical visitor loss and nearest morphology gap](EXTERNAL_MACRO_TRAIT_LOSS_BUFFERING_20261202.md). Supported absolute conditional gap, structural no-partner probability separate; result in main text and S2. Not a new field source or extinction forecast.

- [Scale-normalized virtual-loss spacing](EXTERNAL_MACRO_TRAIT_LOSS_SHAPE_20261202.md): registered positive diagnostic unsupported, absolute gain retained; main Results and S2.

- [Equal-marginal genus-synchronous loss](EXTERNAL_MACRO_GENUS_COLOSS_20261202.md): supported structural excess risk, same-support descriptive coexistence with absolute morphology benefit; main Results and S2.

- [Nested genus-count allocation reference](EXTERNAL_MACRO_GENUS_CONDITIONED_BUFFERING_20261202.md): supported F−Q, residual uncertain, same-support risk invariant; substantive result in main and S2.

- [Direct matched loss coupling](EXTERNAL_MACRO_WITHIN_SITE_TRADEOFF_20261202.md): registered excess coupling unsupported; original marginal and nested allocation results retained in main/S2.

- [Observed seasonal co-nonrecording](EXTERNAL_MACRO_SEASONAL_CONONRECORDING_20261202.md): all registered temporal support gates failed before effect calculation (validation 50 transitions, three linked groups, one movable group); no empirical synchrony claim. Full support ledger retained.

- [Climatic affinity of morphology-selected candidates](EXTERNAL_MACRO_CLIMATIC_BACKUP_20261202.md): executed STI primary unsupported; sample gate passed, original coverage and native SCI descriptive results retained. Main interpretation boundary and S2; occurrence summaries, not measured responses.

- [Recorded climate distributions of morphological backups](EXTERNAL_MACRO_CLIMATE_DISTRIBUTION_20261202.md): modest supported thermal W1 contrast (2.06%); source and support, unchanged width difference, discovery uncertainty and prior STI non-support retained. Main text and S2.

- [Whole-roster morphology versus climate concentration](EXTERNAL_MACRO_ROSTER_CLIMATE_SPACE_20261202.md): supported paired differential .156824, same coverage margins and both axes; descriptive joint-bin coverage, no climate equivalence. Main and S2.

- [Nested genus-by-coverage morphology-climate allocation](EXTERNAL_MACRO_ROSTER_GENUS_CLIMATE_20261202.md): supported direct A, residual uncertain; main/S2, no causal or equivalence claim.

- [Species-pool relative genus coherence](EXTERNAL_MACRO_SPECIES_POOL_GENUS_COHERENCE_20261202.md): supported family-conditioned D .322517, 770 species, five of six family means positive; main/S2, no evolutionary or measured-response claim.

- [Geographic climate-gradient support boundary](EXTERNAL_MACRO_CLIMATE_GRADIENT_20261202.md): complete spatial match, within-plant climate slope support fails before effect calculation; no regional trend claim. Main limitation/S2.

- [Spatially held-out regional species-pool geometry](EXTERNAL_MACRO_GRID_GENUS_CLIMATE_20261202.md): 1,089 cells, 19 blocks; descriptive D .292132, registered geographic slope unsupported. Main limitation/S2, no climate-response claim.
