# External-source research index

## Retained source families

| Family | Source basis | Active/archive assets |
|---|---|---|
| Bird/checklist/diet/flight | independent DARs, Baldwin/Myers, EltonTraits, AVONET | `scripts/global_bird_source_audit.py`, `scripts/tropical_bird_hwi_occupancy.py` |
| Native bees and butterflies | Marshall source, Yau occurrence archive, LepTraits | `scripts/tropical_bee_bird_crosswalk.py`, `scripts/tropical_butterfly_trait_filtering.py`, associated source reports |
| Independent empirical networks | EMLN60 and EMLN71, original pinned source | `src/fd/emln_island_visitor_turnover.py`, `scripts/run_emln_island_visitor_turnover.py`, tests; source workflow retained under docs |
| Bird nectar source | EltonTraits/AVONICHE and GloBI external taxon catalog without own plant inputs | `src/fd/eltontraits_bird_nectar.py`, `src/fd/avoniche_nectar_preflight.py`, `src/fd/elton_globi_guild_bridge.py`, original aggregate |
| Bat metadata and independent ranges | MDD and original EltonTraits | `scripts/audit_mdd_bat_diet_metadata.py`, `scripts/bat_mdd_synonym_audit.py`, `scripts/export_mdd_bat_ranges.R` |

External animal records that are used as predictors of our own plant-flora aggregates are **mixed**. Under the 28 November source-first policy, own-dependent functional-diversity and channel-response estimands are island-owned; FD retains independently sourced external-only research. External source acquisition or stand-alone animal analyses are retained here. Historical source artifact IDs and immutable original results remain traceable; no raw restricted records are copied. Original mixed source documents have not been rewritten as external-only evidence.

The external-only path list is intentionally conservative. Historical variants not source-audited are held in the source-pinned archive; do not treat them as proven external-independent. Current own/mixed archive checkpoint: [source-first island policy (PR #361)](https://github.com/zuizui0223/island/pull/361); the earlier contract is historical. No deletion of Git history.


## Source-first result ownership and official GIFT distinction (2026-11-28)

The controlling unit for **both source classification and scientific ownership**, is the actual biological input ancestry of a result, including selection of the analysis cohort, training data, labels, and derived aggregates. Neither island count nor the historical label "GIFT4505" identifies a data source.

- A project-built GBIF island-species roster or project-integrated floral/reproductive ledger is own data; any result dependent on either must be labelled shared-source and use protected execution in island. Scientific ownership belongs to island regardless of the estimand. Official GIFT mainland donor pools, animal data, and external experiments do not change that owner.
- A publisher GIFT island checklist and independently retrieved publisher trait values, with no own biological data used even for cohort selection, are external-only and are eligible for FD's functional-diversity research. Shared generic code and outcome-blind geography/climate alone are neutral.
- External-only is a statement about the provenance of the inputs, not proof of independent underlying species observations or source publications. Unknown dependencies must be audited before promotion.
- The previously archived EuPPollNet guild-removal simulation selected eleven islands from the own 928-island morphology-complete cohort, hence its selected result is shared-source, and therefore belongs to island despite the external network endpoint. A fresh external-only network cohort would be eligible here.
- Standalone GloPL experimental isolation evidence is external-source context in the existing frozen island H3, not a new independent fd result. The GloPL × own-trait H4 and FD bridge are mixed.
- [Official GIFT source pilot (fd #72)](https://github.com/zuizui0223/fd/pull/72) is coverage/readiness, not a fitted ecological effect. Source audit run 45560668861 retrieved official publisher values: strict colour × maximum flower length shared 404 work IDs globally, but in the bounded 24-island-list pilot only two lists had any joint coverage (maximum four carriers). Do not treat publisher self-fertilization as automatically equivalent to self-compatibility or syndrome categories as measured pollinators.

The [historical source-classification registry and validator in island PR #353](https://github.com/zuizui0223/island/pull/353) retain source references, support and claim limits. Its inventory is not an independent external replication and does not alter the frozen GEB submission.

## New external-only network research (2026-11-28)
[Same-plant conditional bee loss](EXTERNAL_EUPPOLLNET_BEE_LOSS_20261128.md): direct EuPPollNet publisher records and public geography only; corrected island–mainland primary nonestimable (zero same study/year/plant pairs).

- [Channel retention](EXTERNAL_EUPPOLLNET_CHANNEL_RETENTION_20261128.md): +.039528, initial frozen gate passed; two-exclusive sensitivity unresolved.
- [Floral moderation](EXTERNAL_EUPPOLLNET_ARCHITECTURE_20261128.md): both frozen morphology gates failed.
- [Fixed-margin conditional null](EXTERNAL_EUPPOLLNET_CURVEBALL_20261128.md): +.044582, original degree and overlap controlled, supported; two-exclusive sensitivity unresolved.
- [Geographic scaling and crossed dependence](EXTERNAL_EUPPOLLNET_SPATIAL_SCALING_20261128.md): crossed study/genus uncertainty and positive spatial slope unsupported.

- [Independent EMLN source readiness](EXTERNAL_EMLN_SPATIAL_AUDIT_20261128.md): 42 source directories, 16 audits, only one strict candidate study; no independent macro replication.

- [Measured EMLN morphology](EXTERNAL_EMLN_TRAIT_TURNOVER_20261128.md): primary single-study morphology case opposite direction; no global inference.
- [EuPollTrait bridge](EXTERNAL_EUPOLLTRAIT_INTAKE_20261128.md): new external trait intake for same-network common-carrier comparison.

- [EuPollTrait group-specific size turnover](EXTERNAL_EUPOLLTRAIT_SIZE_TURNOVER_20261128.md): original bee size and family positive directions but crossed gates failed; hoverfly invalid value audit required.

- [Size QC and exact family-pair accounting](EXTERNAL_EUPOLLTRAIT_SIZE_QC_FAMILY_20261128.md): corrected bee size gain +.110649 and family-standardized +.042194 passed crossed gates; hoverfly no eligible pairs after QC.

- [Visitor-genus coherent trait null](EXTERNAL_EUPOLLTRAIT_VISITOR_GENUS_20261128.md): genus-adjusted residual +.009047, p=.506; unsupported.

- [Size distribution versus dispersion](EXTERNAL_EUPOLLTRAIT_ENERGY_20261128.md): half-energy +.096993, crossed interval includes zero; dispersion unsupported.

- [Multidimensional morphology turnover](EXTERNAL_EUPOLLTRAIT_MULTIVARIATE_20261128.md): joint half-energy +.098272, crossed gate failed; >=2-exclusive sensitivity opposite direction.

- [Recorded-month matching](EXTERNAL_EUPOLLTRAIT_MONTH_MATCH_20261128.md): same recorded month +.069004, only 9 studies, crossed interval includes zero; annual-month difference unresolved.

- [Out-of-study plant size transport](EXTERNAL_EUPOLLTRAIT_TRANSPORT_20261128.md): species prediction MSE improved 13.1%, crossed interval includes zero; other-congeneric comparison descriptive, insufficient support.

- [Study-disjoint bee-inclusive validation](EXTERNAL_EUPOLLTRAIT_DISJOINT_VALIDATION_20261128.md): 29-study validation size gain +.109531 [.039549,.172565] supported; >=2-exclusive and family-standardized descriptives pass.

- [Provenance cluster and novel focal genus audit](EXTERNAL_EUPOLLTRAIT_PROVENANCE_20261128.md): component-crossed +.109531 [.041240,.174949]; discovery-linked component exclusion +.094601 [.026666,.165620], supported; novel focal genus unsupported.

- [Validation cohort calendar-month audit](EXTERNAL_EUPOLLTRAIT_VALIDATION_MONTH_20261128.md): same-month +.149014 [.045913,.285947], study-ID gate passed; 8 components, component support gate failed.
- [Bee size manuscript evidence freeze](EXTERNAL_BEE_SIZE_MANUSCRIPT_EVIDENCE_20261128.md): verified main estimates and completed provenance/temporal limits.

- [Validation cohort size distribution](EXTERNAL_EUPOLLTRAIT_VALIDATION_ENERGY_20261128.md): full validation half-energy +.074812 passes study/component gates; strict provenance and >=2-exclusive sensitivities fail.

- Direct local visitor size dispersion passed the primary validation criteria across 4,390 plant–site records. The gain was 0.132339 [0.061921, 0.203740] and the descriptive gain after excluding discovery-linked groups was 0.111533 [0.043915, 0.193118]. [Protocol and results](EXTERNAL_EUPOLLTRAIT_LOCAL_DISPERSION_20261129.md)
- The manuscript results and figure report the within-site and cross-site species comparisons with their respective null models and sampling units. [Manuscript draft](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md)
- Size similarity recurred within sites in 29 of 33 validation study IDs and across sites in 24 of 29. Of 29 matched study IDs, 21 had both estimates positive. [Study-level recurrence](EXTERNAL_EUPOLLTRAIT_STUDY_RECURRENCE_20261129.md)
- Survey-level clustering covaried across sites and within sites. Spearman’s ρ was 0.703 across 29 matched surveys, averaging 0.516 when site sets were disjoint and 0.302 when gains were also expressed relative to their null means. [Magnitude analysis](EXTERNAL_EUPOLLTRAIT_MAGNITUDE_20261129.md)
- Preserving the identities of two co-occurring plant species across two sites reduced the mean visitor size distance by 19.6% relative to exchanging identities. The advantage was larger with different-genus alternatives in the same focal plant/site contexts. [Reciprocal plant comparison](EXTERNAL_EUPOLLTRAIT_PLANT_IDENTITY_20261129.md)
- Among 646 different-genus, opposite-symmetry plant pairs at shared sites, bilateral-associated bee species had 36.9% larger geometric mean ITD. Only three pairs were within the same plant family. [Floral symmetry, visitor size and matched plant identity](EXTERNAL_EUPOLLTRAIT_FLORAL_SYMMETRY_20261129.md)
- Bee genus composition reproduced the size difference between visitors to bilateral and radial flowers. A 27.5% difference remained after removing Bombus on the same retained quartets. [Bee genus partition and direct within-genus comparisons](EXTERNAL_EUPOLLTRAIT_BEE_GENUS_COMPOSITION_20261129.md)
- A ten-point higher bumblebee species fraction on other plants was associated with a 4.93-point higher fraction on the same bilateral plants across sites. Amplification of the bilateral–radial visitor-size difference varied across samples. [Background bumblebee context](EXTERNAL_EUPOLLTRAIT_BOMBUS_CONTEXT_20261129.md)
- Where the same plant had no focal bumblebee record, other bee species showed no consistent upward shift in ITD. With at least two candidates on each side, size-matched nearest visitors were farther from the recorded bumblebee sizes in annual, same-month and discovery comparisons. [Size coverage across focal bumblebee records](EXTERNAL_EUPOLLTRAIT_BOMBUS_REPLACEMENT_20261129.md)
- With equal numbers of candidates, the change in nearest size match to the same bumblebee was larger on the focal plant than on other flowers at the two sites. Uniform draws from the observed local pool reproduced the annual frequency of missing the closest species on the focal plant. [Matched local species pools](EXTERNAL_EUPOLLTRAIT_BOMBUS_POOL_20261129.md)
- In joint surveys of bees and hoverflies, a site without a focal bumblebee record showed little change in the hoverfly fraction among the other visitor species on that plant. Matching the number of interaction records greatly reduced the annual richness difference. [Cross-guild visitation and held-out focal dates](EXTERNAL_EUPPOLLNET_BOMBUS_HOVERFLY_20261129.md)

- [Non-focal Bombus context](EXTERNAL_EUPPOLLNET_BACKGROUND_BOMBUS_20261129.md): binary matched other-flora exposure yielded 74 annual validation pairs/5 groups; frozen sample and effect gate failed, no geographic absence or substitution inference.

- [Continuous non-focal Bombus gradient](EXTERNAL_EUPPOLLNET_BOMBUS_GRADIENT_20261129.md): 4839 annual comparisons/10 linked groups, primary crossed interval spans zero; no supported general cross-guild or size response.

- [Matched floral symmetry moderation](EXTERNAL_EUPPOLLNET_SYMMETRY_GRADIENT_20261129.md): 980 annual quartets/8 linked groups; primary sample and effect gates not met; record fraction contrast exploratory, no demonstrated differential response.

- [Independent global bee network and measured trait intake](EXTERNAL_GLOBAL_BEE_REPLICATION_INTAKE_20261129.md): new Figshare/Zenodo publisher-source audit, empirical replication pending.

- [Geographic replication of local bee size dispersion](EXTERNAL_GLOBAL_BEE_LOCAL_DISPERSION_20261129.md): 46 non-European matrices; primary direct-method carrier gate zero, exploratory North American 15 networks/7 groups gain .034397 [−.032428,.092869], not supported.

- [Primary measurement source audit](EXTERNAL_GLOBAL_BEE_PRIMARY_SOURCE_AUDIT_20261129.md): Kendall 12 North American networks/4 groups, gain .050482 [−.015679,.123856], unsupported; four original references explicitly document direct ITD, row grain audit needed.
