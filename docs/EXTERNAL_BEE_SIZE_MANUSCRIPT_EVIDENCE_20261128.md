# Evidence freeze — spatial conservation of bee body size despite visitor turnover (2026-11-28)

Working title: **Bee body-size similarity persists across spatial turnover of flower visitors**.

Central observation: distinct bee species visiting the same plant at separate sites have smaller absolute log2 female/worker intertegular-distance differences than expected under a local binary fixed-margin null conditioned on observed partner overlap. This measures similarity of species-level morphology, not actual individual size, pollen transport, fitness or causal compensation.

## Main result (two nonoverlapping study-ID cohorts)
| Cohort | Contributing study IDs | Focal plant species | Exact comparisons | Observed | Null | Gain | Crossed 95% interval |
|---|---:|---:|---:|---:|---:|---:|---|
| Broad four-order discovery | 14 | 178 | 1261 | .628644 | .739293 | .110649 | [.024189,.191188] |
| Bee-inclusive validation | 29 | 405 | 19618 | .545831 | .655362 | .109531 | [.039549,.172565] |

Do not add unique species across groups. Validation metadata allowed 34 non-discovery study IDs; 29 contributed. 43 contributing study IDs are not certified independent projects. Both cohorts same EuPPollNet and EuPollTrait publisher data. The original female-worker correction was made after original outcome inspection; validation scope frozen before validation outcome but not a pristine external holdout. No population equivalence test; similar point estimates not proof of equality. Main citations to verified aggregate ledgers: [corrected discovery](../results/20261128_external_euppollnet/eupolltrait_size_qc_family_from_verified_job_log.json), [study-disjoint validation](../results/20261128_external_euppollnet/eupolltrait_disjoint_validation_from_verified_job_log.json).

## Secondary evidence and limits
- Exact common-support family accounting: discovery 1117 pairs, total .094756 = .052563 family composition + .042194 standardized residual; validation 17133 pairs, total .109945 = .078054 + .031891. Crossed intervals for standardized residual positive in both, discovery lower bound .000270; arithmetic partition, not causal mediation. Validation secondary >=2 exclusive species per side (6220 pairs) gain .096933 [.033572,.156077].
- Discovery visitor genus-coherent label audit: p=.506, residual .009047 [−.033523,.052011]. No claim of species-specific morphological sorting beyond visitor genus.
- Discovery half-energy and three-axis common-carrier morphology unsupported under crossed uncertainty. Validation half-energy passes full study and metadata-component gates, but fails discovery-component exclusion and both-exclusive >=2 sensitivity; no robust generalized maintenance of functional diversity. Chacoff single-study opposite-direction morphology result retained as limitation, not pooled.
- Calendar-month discovery and out-of-study plant prediction unresolved. Validation same recorded month 4005 pairs/177 plants/13 studies, gain .149014 [.045913,.285947], passes study-ID/plant-genus gate. Same spatial keys (3603): annual .142277, monthly .139100, difference −.003177 [−.051457,.046846]; not equivalence. Component-cluster gate fails (8 groups, required 10), both-exclusive sensitivity unsupported. Within-month phenology and sampling effort remain unresolved.
- Island vs mainland matched comparison nonestimable. No island-specific inference; island own-DB manuscript untouched.
- Hoverfly length file likely contains corrupted numeric/range representations; QC leaves zero eligible comparisons. No inferred repair.

## Figure and manuscript plan
Fig 1: same plant, sites, exclusive visitors, fixed degree and shared-partner null; show coverage and study-ID cohort split.
Fig 2: two cohort gains with crossed intervals; identical estimand and gates, report observed/null means and separate support.
Fig 3: family composition versus family-standardized residual on exact common support; visitor-genus null alongside as discovery-only limitation.
Fig 4: sensitivity summary with same endpoint (>=2 exclusives, provenance component, recorded month), explicitly distinguish unsupported and nonestimable. No figure or claim for unobserved functional equivalence.
Supplement: source pin receipts, original failed sex/caste mapping and correction, attrition, date/trait QC, full non-support ledger, fixed randomization and sample dependence, all exploratory analyses. Archive figure data from verified logs, not invented values; original artifact ZIP bytes not independently verified.

Potential target: Journal of Animal Ecology or Global Ecology and Biogeography depending on final geographic breadth and provenance audit; not yet a submission-ready manuscript. Prioritize robustness/independent source over adding trait endpoints. The previously defined half-energy estimand was applied to the larger validation cohort, without replacing the failed discovery gate. The completed within-site analysis includes plants observed at a single site and quantifies size dispersion among distinct visitor species. FD external-only, no own data or shared protected inputs.

## Verified robustness update
| Sensitivity | Pairs | Studies | DOI/ORCID components | Gain | Crossed 95% interval | Frozen gate |
|---|---:|---:|---:|---:|---|---|
| Full validation, component x plant genus | 19618 | 29 | 14 | .109531 | [.041240,.174949] | pass |
| Exclude all discovery-linked components | 15329 | 22 | 12 | .094601 | [.026666,.165620] | pass |
| Equal component weighting | 19618 | 29 | 14 | .108746 | [.032450,.184530] | pass, descriptive |
| Novel focal plant genera | 4936 | 28 | 14 | .092491 | [−.058961,.251585] | fail |
| Novel genera and exclude discovery-linked components | 4342 | 21 | 12 | .060401 | [−.099869,.268701] | fail |
| Recorded month, study x plant genus | 4005 | 13 | 8 | .149014 | [.045913,.285947] | pass at study-ID level |
| Recorded month, component x plant genus | 4005 | 13 | 8 | .149014 | [.035758,.273074] | fail: fewer than 10 components |
| Recorded month, discovery-linked exclusion | 3676 | 8 | 6 | .097219 | [.010409,.182045] | fail: insufficient components |

Sources: [provenance audit](../results/20261128_external_euppollnet/eupolltrait_provenance_from_verified_job_log.json), [validation recorded-month audit](../results/20261128_external_euppollnet/eupolltrait_validation_month_from_verified_job_log.json). Missing identifiers and repeated taxa remain, and component grouping is not certified field-project independence. Main claim now supported under study and metadata component dependence, with study-level recorded-month sensitivity. No claim of novel-genus transport or generalized FD maintenance. No independent publisher replication. 

## Validation distribution update (2026-11-29)
| Cohort | Comparisons | Cross gain | Within-set dispersion gain | Half-energy gain | Half-energy crossed interval |
|---|---:|---:|---:|---:|---|
| Full validation | 19618 | .109531 | .034719 | .074812 | [.012309,.131322] |
| Both exclusive sets >=2 | 6220 | .096933 | .080436 | .016497 | [−.030000,.055617] |
Full half-energy component-crossed [.012577,.134273]; after excluding discovery-linked components .060319 [−.000820,.123411] fails. Genus-compatible expected gain .073257, residual .001555 [−.024673,.024011] descriptive. Different sample composition and zero dispersion for singleton sets prohibit a causal turnover-size interpretation of the arithmetic shares. The separate direct local test below uses all eligible visitor sets with at least two distinct species. Main claim remains cross-site size similarity, not robust distribution equivalence. [Verified log ledger](../results/20261128_external_euppollnet/eupolltrait_validation_energy_from_verified_job_log.json).

## Size dispersion among visitors to the same plant species within sites

The direct test included 4,390 plant–site records for 571 plant species, covering 630 study–year–site units, 33 study IDs and 15 DOI/ORCID groups in validation. The mean absolute log₂ ITD difference between two distinct bee species visiting a plant was 0.486645, compared with 0.618984 after preserving local plant and visitor degrees. The gain of 0.132339 (21.4%) had a group × focal-plant-genus 95% interval of [0.061921, 0.203740] and met the prespecified criteria for this follow-up. After excluding discovery-linked groups, the descriptive gain was 0.111533 [0.043915, 0.193118]. This analysis includes plant records eligible at a single site. Its estimate and the cross-site estimate describe different sets of species pairs. The data leave the contributions of flower traits, sampling and phenology unresolved. [Protocol and sample accounting](EXTERNAL_EUPOLLTRAIT_LOCAL_DISPERSION_20261129.md) · [Verified result](../results/20261128_external_euppollnet/eupolltrait_local_dispersion_verified.json) · [Manuscript text and figure](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md)

## Recurrence in individual validation surveys

Using the same yearly estimators, the between-site gain was positive in 24 of 29 study IDs, and the within-site gain was positive in 29 of 33. On the matched 29, 21 showed positive values for both, seven had opposite signs and one had two negative estimates. DOI/ORCID groups averaged over the matched study IDs had both estimates positive in 11 of 14 groups. Treat recurrence as descriptive evidence about sampled surveys. The sign counts alone give little indication that the two patterns co-occur more frequently than their separate frequencies imply. [Analysis and full table](EXTERNAL_EUPOLLTRAIT_STUDY_RECURRENCE_20261129.md) · [Manuscript figure](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md)

## Covariation of study-level effect magnitudes

Across 29 matched validation study IDs the absolute gains had Spearman’s ρ = 0.703 [0.458, 0.864]. Repeated balanced site partitions kept opposite endpoints at disjoint coordinates within each study. Their mean correlation was 0.516 [0.325, 0.634]. Scaling by each survey and endpoint’s null mean gave 0.500 [0.149, 0.804] with all sites and 0.302 [0.018, 0.533] with split sites. All intervals use a DOI/ORCID group bootstrap. The two null means correlated at 0.975. Treat the magnitude association as exploratory and conditional on the surveys and size measure. Shared species, floral assemblages, phenology and collection protocols could influence both estimates. [Method and support](EXTERNAL_EUPOLLTRAIT_MAGNITUDE_20261129.md) · [Manuscript](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md)

## Reciprocal plant-identity comparison

The same two plant species were observed at each of two sites. The validation mean cross-site visitor size distance was 0.558 under matching plant identities and 0.694 for the same visitor sets after exchanging plant labels at one site (19.6% lower, 95% interval 13.8 to 25.6%). There were 23,633 eligible comparisons, 28 studies and 14 metadata groups. The reduction was 20.1% for different-genus plant pairs and 0.2% for congeneric pairs. The exploratory matched-alternative analysis used 909 focal plant/site-pair contexts with both alternative types. The different-genus minus congeneric advantage was 0.098 log₂ distance units [0.034, 0.160]. Intervals describe uncertainty across groups conditional on these plants. The result supports a taxonomic-scale pattern in observed visitation and does not identify the causal floral traits. [Design and full results](EXTERNAL_EUPOLLTRAIT_PLANT_IDENTITY_20261129.md)

## Flower symmetry and the direction of visitor size differences

Annual validation included 2,964 comparisons of opposite-symmetry plants from different genera within the same two sites. Geometric mean visitor ITD was 36.9% larger on bilaterally symmetric flowers (20.4 to 51.8%), and 37.5% larger when the two sites were compared in the same month (17.9 to 60.6%). In 1,613 focal contexts with both alternative types, opposite-symmetry alternatives increased the annual plant-identity matching gain by 0.146 log₂ distance units (0.037 to 0.239). The gain contrast approached zero on the smaller sample eligible under both monthly and annual rules. Only three opposite-symmetry plant pairs occurred within a single family, leaving plant lineage and other correlated flower characteristics unresolved. [Source-specific design and results](EXTERNAL_EUPOLLTRAIT_FLORAL_SYMMETRY_20261129.md)

## Bee genera associated with floral symmetry

Across all 2,964 annual validation quartets, the observed directional size difference (0.454 log₂ ITD) was reproduced by genus composition (0.459, 95% interval 0.286 to 0.594). Bombus accounted for 58.9% of the genus component under the two-category size reference. On the 1,628 quartets still comparable after removing Bombus, the original 38.0% excess in geometric mean ITD on bilateral flowers was reduced to 27.5% (21.0 to 33.9%). Lasioglossum was represented more strongly on radial flowers. In 611 quartets with local overlap of bee genera on both plants, the within-genus contrast was 0.4% (−2.5 to 3.4%). [Methods, genus shares and coverage](EXTERNAL_EUPOLLTRAIT_BEE_GENUS_COMPOSITION_20261129.md)

## Geographic context of the floral size difference

The same pair of flowering plants was compared at sites differing in bumblebee species representation on other plants. Across 7,482 annual validation comparisons, a ten-point increase in the other-plant fraction corresponded to +4.93 percentage points in the fraction of bumblebee species on the bilateral plant (2.88 to 7.51) and a 2.6% increase (1.1 to 4.8%) in geometric mean ITD on that plant. The change in the bilateral-to-radial size ratio was 5.4% (−0.9 to 13.4%) and depended on background sampling and eligibility. Local community composition is associated with which bees visit the bilateral plants. A geographic widening of the difference between flower types received limited, sample-dependent support. [Full analysis](EXTERNAL_EUPOLLTRAIT_BOMBUS_CONTEXT_20261129.md)

## Size coverage when Bombus went unrecorded on the same plant

All visitors had 35.7% smaller geometric mean ITD in 6,986 annual comparisons at the site without a focal Bombus record. Restricting to the 5,283 comparisons with non-Bombus visitors on both sides, these other bees were 5.1% smaller on average (0.9 to 10.2% smaller). The focal shift after accounting for other flowers at the two sites was uncertain. At equal candidate richness, the closest non-Bombus visitor was farther in size from the focal bumblebee species. In samples with at least two candidates at both sites, the widening of the nearest log₂ ITD distance occurred in annual, same-month and discovery data. [Design, estimates and sensitivity analyses](EXTERNAL_EUPOLLTRAIT_BOMBUS_REPLACEMENT_20261129.md)

## Local records of other bumblebee-sized bees

At equal candidate richness, the cross-site widening of the nearest size distance on the focal plant exceeded that on other flowers by 0.052 log₂ ITD (0.008 to 0.111) across 1,982 annual comparisons, with the same direction in monthly and separate-survey comparisons. A closer candidate occurred on other flowers in 77.5% of weighted annual comparisons at sites with no focal Bombus record. Uniform drawing from the observed local pool predicted 79.5% at observed focal richness. The paired annual excess over this expectation was uncertain. [Local-pool methods and results](EXTERNAL_EUPOLLTRAIT_BOMBUS_POOL_20261129.md)

## Hoverflies on the same plant across focal bumblebee records

In 6,311 annual comparisons from joint bee–hoverfly surveys, hoverflies contributed a similar fraction of visitor species after excluding bumblebees at each site (difference +1.5 percentage points, −4.1 to 7.1). The unstandardized hoverfly richness difference of −0.73 species became −0.02 (−0.07 to 0.04) at equal numbers of recorded interactions. Held-out focal observation days still yielded fewer hoverfly species per day in the two annual cohorts. Bumblebee detection on held-out days was common at the site originally classified by nondetection. [Source, design and sensitivity analyses](EXTERNAL_EUPPOLLNET_BOMBUS_HOVERFLY_20261129.md)

## Non-focal Bombus context: independent of focal detection, limited support

The same common-flora survey design defined high versus zero Bombus representation using only other plants, requiring >=30 bee records and five distinct bee species at each site, >=3 shared background plants, and >=5 focal bee/hoverfly records per side. Only 74 of 21,028 candidate annual validation comparisons survived (29 plants, 7 study IDs, 5 linked groups). The primary focal five-record Bombus detection difference was −.147 [−.432,.011]; hoverfly detection +.068 [−.001,.191]. The sample gate failed; stricter zero on all other recorded plants leaves only 16 pairs, and the same-month analysis only one metadata group. The conditional non-Bombus hoverfly fraction and ITD contrasts are unresolved. No inference of actual local absence, loss, replacement, or no effect. This negative readiness result prevents promoting focal Bombus non-recording to a geographic absence test. [Protocol and verified aggregate](EXTERNAL_EUPPOLLNET_BACKGROUND_BOMBUS_20261129.md)

## Continuous non-focal Bombus gradient: no supported response across all plants

The background-only continuous record-fraction contrast preserves the preceding binary gate as a failed test and estimates a different relationship across all eligible differences. Annual validation: 4,839 plant–site comparisons, 220 plants, 17 study IDs, 10 linked groups; primary sample gate passes. Per 10-point higher Bombus representation on matched other plants, focal five-record Bombus detection changes +1.16 points (crossed group × genus interval −1.70 to +4.16). Focal hoverfly record fraction conditional on non-Bombus +0.47 points (−2.01 to +2.85); controlling other-plant non-Bombus hoverfly fraction on common support gives −0.69 points (−3.29 to +1.83). Whole-bee and non-Bombus ITD slopes also uncertain. Monthly and discovery support gates fail. No strong evidence of a general local cross-guild substitution response, no equivalence claim. Earlier bilateral response is a distinct conditioned comparison. [Protocol and results](EXTERNAL_EUPPOLLNET_BOMBUS_GRADIENT_20261129.md)

## Matched symmetry moderation of continuous Bombus context

When both opposite-symmetry plants were observed at the same sites and excluded from the identical background, 980 annual validation quartets qualified (46 bilateral and 44 radial plants, 11 study IDs, eight linked groups). The five-record focal Bombus detection slope difference was +.016492 (group-only interval −.036672 to .093799) per ten-point rise in background record fraction. The primary sample gate failed and one crossed bootstrap draw was invalid under the frozen interval rule. Record fraction difference +.060200 (group-only interval .018564 to .136202) is exploratory; both-background-detection sensitivity crossed interval spans zero. Same-month and discovery primary point estimates were negative with limited support. Only three within-family quartets. The existing floral-symmetry association with visitor size does not identify a difference in sensitivity to geographic variation. [Protocol and results](EXTERNAL_EUPPOLLNET_SYMMETRY_GRADIENT_20261129.md)

## Geographically external local replication attempt

The Hachuy-Filho global matrices v3 and separate Zenodo morphology table were retrieved and pinned. After strict matrix parsing, 46 non-European networks (26 original-title/author-list groups) remained; 8,374 binary links. Direct-method ITD primary carrier screen yielded no species. The frozen reported-mean sensitivity retained 137 linked bee species in 46 networks, 1,630 links; 15 contributing networks all North American, 7 groups, 247 plant-network observations, 169 plant species. Gain .034397 [−.032428,.092869] crossed, 7.59% reduction. Both sample and effect gates fail. Date/DOI metadata absent, cross-site validation not attempted. Source-level method audit needed rather than relaxation of primary gate. [Protocol and results](EXTERNAL_GLOBAL_BEE_LOCAL_DISPERSION_20261129.md)

## Primary measurement source audit of external ITD

Kendall et al. 2019 pinned specimen data yields 174 species with >=2 eligible female specimens after strict names, tags and caste exclusions, and 57 linked species on the external matrices. 183 records across 12 North American networks/4 original source groups, gain .050482 [−.015679,.123856] crossed (10.58% reduction), fails frozen sample/effect gates. Original methods document direct ITD, but digitized historical data exclusion not certified by available fields. Independent trait-source sensitivity, not another independent network cohort. Ostwald review's 3805 screened rows derive from ten references, 3054 rows Kazenel 2024; original method verifies measured ITD, not estimated ITD, but row grain is ambiguous. Fortel, Hamblin and Figueroa also explicitly measure ITD. Source-aware audit required rather than retroactively relaxing regex. [Results](EXTERNAL_GLOBAL_BEE_PRIMARY_SOURCE_AUDIT_20261129.md)
