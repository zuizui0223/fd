# Local resource overlap and cross-region link coverage favour different pollinator pairs

Running title: Context-dependent resource-use niche redundancy

**Author-review manuscript, v0.21 source candidate, 8 December 2026.** Revised from the pinned v0.20 main and v0.19 SI. Original figure values and references are unchanged; the companion v0.21 SI preserves S1–S16 and adds S17–S18. This source candidate has not been rendered, proofed or approved for submission.

## Abstract

1. Morphological resemblance, geographic occurrence and recorded resource use provide different evidence for pollinator redundancy. We ask whether candidate pairs that cover an anchor species' resources locally also cover its resources in distant networks.
2. We compared four fixed two-bee selection rules (uniform, morphology, individual resource similarity and joint repertoire coverage), excluding evaluation provenance groups from training. We assessed local resources, geographically masked links and recorded links in eligible nonadjacent donor networks.
3. Joint selection covered fewer local resources than morphology selection in 595 networks (43.92% versus 46.21%); geographic masking did not establish an offsetting advantage. On the eligible remote cohort, joint-minus-morphology coverage was −1.95 percentage points locally and +6.04 points in donor records, with all eight configurations retaining both directions. Local and donor denominators differed.
4. The remote union gain comprised +4.97 points linked to exactly one candidate and +1.06 linked to both. Summed individual target coverage increased by 7.10 percentage units and pooled duplicate share increased from 7.24% to 9.84%. Wider collective coverage did not imply reduced overlap. Candidate recording differed, and most screened anchor rows lacked eligible donors. Separate all-bee controls yielded little identifying variation at fixed realized individual target hits; recurrent differential-use tests failed their prespecified variation gate.
5. Different portfolios favour local overlap and cross-region recorded resource breadth. Collective and duplicate coverage can increase together, but a combination-specific mechanism at equal individual breadth remains unsupported. Resource-use alternatives are distinct from interchangeable pollination services and functional compensation following species loss; neither was measured.

**Keywords:** functional redundancy; geographic complementarity; morphological similarity; pollination networks; recorded interactions; resource-use niche; spatial context

## Introduction

Functional redundancy is often inferred when species share morphological traits associated with an ecological role. For plant-visiting insects, similarity in body size and other morphological traits can identify plausible overlap in resource use, but a trait resemblance does not specify which plants are visited in a particular community. A second distinction arises when comparisons extend across regions. Two candidates may overlap strongly with a focal species locally yet be poorly represented elsewhere; another pair may overlap less locally while recovering more of the focal resource identities in other recorded assemblages. The ecological meaning of redundancy consequently depends on the target resource set and on the context in which candidate overlap is evaluated.

Insurance theory concerns the maintenance or stability of ecosystem functioning when species respond differently to environmental change (Yachi & Loreau 1999; Loreau et al. 2003). Response diversity distinguishes these responses among species contributing to a common function (Elmqvist et al. 2003). At landscape scales, bee turnover can increase the number of species needed to sustain measured crop pollination (Winfree et al. 2018). More recently, Mouquet et al. (2025) developed a framework for spatial insurance of distinct trait combinations, distinguishing communities that potentially supply or receive such insurance. These studies establish the broader motivation for examining alternatives across communities. They also make the evidence boundary consequential: geographic coverage, resource-use overlap and functional performance describe different observations.

Resource-use niches add biological information to morphological proxies by identifying the partners associated with each species. However, a repertoire pooled across sources is an observed association set, not a census of every resource a species can use. Local resource expression may depend on the plants present, phenology, local conditions and the recording process. Cantwell-Jones et al. (2023, 2025) showed why spatial and seasonal variation in traits and communities matters for plant–pollinator interactions. Hiraiwa and Ushimaru (2024) linked pollinator functional diversity and trait matching to measured pollination function. These studies motivate evaluating recorded resource use directly while retaining the distinction between visits and pollination performance.

Parallel geographic analyses identified morphology-constrained bee and native-plant pairs with complementary geographic records. They describe where candidate alternatives are documented while leaving their resource identities unresolved. Here we compare four rules for selecting two bee candidates across three resource endpoints. We ask whether choosing from documented repertoires improves local overlap, whether geographic candidate records offset a local disadvantage under projection, and whether recorded links in distant networks favour the same portfolios. Separate network diagnostics and measured-resource cases examine the limits of interpretation. The analyses were developed sequentially and are exploratory. We distinguish three notions throughout: collective coverage of an anchor's resources by either candidate, duplicate coverage by both candidates, and maintenance of a measured function if a species is lost. The first two can be evaluated from recorded interaction sets; the third requires a functional endpoint and a perturbation contrast. Geographic representation and resource coverage are therefore not treated as evidence of functional replacement.

## Materials and methods

### Sources, observational units and evidence roles

The bee resource analyses used the pinned EuPPollNet v1.3.0 accepted-name network scope (Lanuza et al. 2025; corrected dataset, https://doi.org/10.5281/zenodo.15183272) and the original EuPollTrait morphology sources. Complete source-scaled intertegular distance, hair length and hair density were available for 368 source carriers; the reconstructed parent interaction support contained 598 webs, 241 bees, 15 provenance groups and 11,830 distinct bee pairs. The inherited uncertainty about hair-density units remains; distances use the frozen common source scale, not a newly calibrated physical hair-density measurement. Here a web is the admitted local annual network defined by study, year and coordinates. Exact species names and family assignments linked the original observations to traits and resource records. Source provenance groups were used to exclude connected study components together, rather than treating every network as independent.

Geographic records came from the pinned European bee occurrence matrix (Leclercq et al. 2023, Dryad version 4), containing a 770-species source intersection across 5,068 admitted 25-km cells and 35 eligible 500-km blocks. These are documented records and record unions, not detection-adjusted occupancy estimates. The resource training bank contained 8,735 distinct provenance–bee–plant records, 244 bee species and 784 plant identities before evaluation-specific exclusions. Taxa and underlying sources recur among webs and donor comparisons.

For the geographic comparison, the native-plant analysis joined maximum corolla-tube length extracted from botanical descriptions (Araujo, Hartley & Brummit 2026) to WCVP v16 native regional lists (Govaerts 2026). The numeric-tube source contained 11,252 species and the previously verified accepted-name intersection contained 10,685 species. Native plant regions and bee blocks differ in geography, trait proxy and recording process. Their effect sizes are reported separately and are not pooled as replications of a common effect. The plant analysis does not test the bee resource-repertoire selector. Detailed geographic methods and source references are in Supporting Information S4.

### Replication statement

These are observational comparisons of fixed selection rules, not assigned ecological treatments. Table 1 identifies the inference scale, comparison level and primary observed support. Species recur across webs and donors; candidate pairs, anchor rows and sensitivity configurations are dependent comparisons. Deletion groups describe clustering and leverage, not independent experimental replicates. Full configuration-specific support, inherited diagnostics and the contextual bee-pair comparisons are in Supporting Information S1–S15.

**Table 1. Replication statement and observational support.** Counts describe the primary supported configuration for each analysis. Focal/donor counts are given in that order; they must not be added as independent replicates.

| Scale of inference | Level of factor or comparison | Observed support at the relevant scales |
|---|---|---|
| Local bee resource overlap | Four two-candidate rules within web–anchor degree strata | 595 webs; 142 anchors; 15 provenance groups; 7,221 web–anchor units |
| Projected resource coverage across bee blocks | Candidate rules within degree strata; distant recorded blocks mask local links | 571 webs; 121 anchors; 15 groups; 17 focal blocks; 4,132 web–anchor units |
| Recorded resources in eligible distant bee networks | Candidate rules within anchor–donor-component strata | 464/448 webs; 93 anchors; 14/14 groups; 16/16 blocks; 1,473 web–anchor and 2,811 anchor–donor-component units |
| Geographic candidate coverage | Genus allocation of fixed morphology-close pairs | Bees: 34 blocks, 447 target rows; native plants: 31 regions, 324 target rows |
| Same-resource all-bee diagnostic | Rules matched on local degree, donor records and individual overlap | 334/483 webs; 131 anchors; 13/14 groups; 14/16 blocks; 1,301 web–anchor and 2,260 anchor–donor units |
| Temporal floral geometry, Villavicencio | Same versus exchanged visitor identity across year pairs | Six years; 42 visitor codes; 330 distinct visitor pairs; 623 overlapping quartets |
| Cross-farm pollen composition, Somerset | Shared versus identity-specific prediction; one farm held out | Three farms; three source bee identities; nine farm-by-identity cells; 93 workers |
| Conditional local-network association | Recorded coefficients versus structure-preserving references | 218 plant-study cells; 109 plants; 176 bees; 13 provenance groups |
| Local visitor morphology | Observed versus degree-reference dispersion; bee genus expectation | Bees: 630 networks, 33 studies, 4,390 plant–site records; hummingbirds: 70 networks, 36 reference labels, 946 plant–network records |

### Four rules at a fixed candidate budget

The design separates candidate selection, focal coverage and donor coverage (Fig. 1). Within each focal web and anchor bee species, we enumerated unordered pairs of two distinct other eligible bee species. All four rules were compared within the same exact sorted multiset of focal candidate degrees, with at least two available portfolios in a stratum. Thus candidate number and observed local degree counts were held equal across rules. Local rosters and degrees were conditioned on, so evaluation was not a prediction of an unseen community from traits alone.

The uniform rule averaged eligible pairs. Morphological selection minimized the mean of the candidates' root-mean-square distances from the anchor in the three source-scaled morphological traits. Individual-niche selection maximized the mean Sørensen similarity between each candidate's training resource set and the anchor's training resource set. Joint-niche selection maximized the directional coverage of the anchor's training set by the union of the two candidates' training sets. If T denotes a training set and a and b the candidates, this last score was |T_anchor ∩ (T_a ∪ T_b)| / |T_anchor|. Joint niche therefore denotes a combination of two recorded resource repertoires; it is not a fitted composite of morphological traits. Exact ties were averaged at tolerance 10⁻¹⁰. Within each analysis, no score or support threshold was retuned after inspecting its outcome.

Each eligible training profile required records in at least two retained provenance components and at least three named plant resources. The entire focal evaluation component was removed from the training bank. For remote evaluation, both the focal and the donor component were removed. The strict sensitivity removed discovery-linked components from training and evaluation. Anchor-family-count matching additionally fixed how many of the two candidates shared the anchor's family; it did not match full phylogenetic distance or every candidate-family identity.

### Local recorded-resource coverage

Let F be the anchor's recorded plant set in the focal web, and L_a and L_b the candidates' focal plant sets. Local coverage was |F ∩ (L_a ∪ L_b)| / |F|. This describes overlap with recorded focal resources under hypothetical anchor omission. No species was removed and no post-removal response was observed. The local evaluation excluded the focal component from training scores and required at least 30 webs, ten provenance groups, 50 anchor species, 20 anchor genera and 100 web–anchor units.

### Geographic masking of local resource links

The geographic-mask analysis retained focal webs uniquely assigned to eligible geographic blocks and required the anchor and both candidates to be recorded in the focal block in the external occurrence source. Donor blocks were nonadjacent to the focal block and lacked an anchor record; at least five eligible donors were required per anchor. Local candidate links were counted in a donor only when the relevant candidate had an external geographic record there. No donor plant occurrence or donor interaction was asserted by this projection.

For local resource fractions h_a and h_b and the fraction h_ab shared by both candidates, projected resource coverage was h_a p_a + h_b p_b − h_ab E(Y_a Y_b), where Y denotes candidate recording in a donor block. Its departure from an independent-marginal record reference is exactly −h_ab Cov(Y_a, Y_b). This bookkeeping shows why geographic complementarity contributes to retention of a particular resource only through shared use of that resource in the specified projection. It is an identity for a record-based scenario, not a functional-insurance measurement. A secondary analysis matched the exact sorted candidate tuples of local degree and donor record count. This geographic-margin matching is distinct from the family-count matching in the local and remote-link analyses. Fixed geographic support also required at least 12 focal blocks.

### Recorded links in eligible distant networks

For the remote-link evaluation, donor webs belonged to a different provenance component and a nonadjacent 500-km block. The anchor had no record among all validated donor bee records, and at least two of its focal plant identities had donor records from admitted bee observations. This conditioning defines a shared recorded resource opportunity; it does not establish plant abundance, complete availability or true anchor absence. Donor components and webs were chosen by a deterministic hash without consulting candidate outcomes, retaining at most three components and four webs per component.

Let U be the intersection of F with plant identities recorded in a donor web. The local endpoint retained denominator |F|. All resource-specific donor endpoints used |U|, which ranged from two to eight in the primary remote cohort. The geographic projection within this analysis was the focal candidate-link union, restricted to U and masked by each candidate's recorded occurrence anywhere in the admitted donor network. Recorded remote coverage instead used the union of the candidates' donor links to U. Candidate-any recording asked whether at least one selected candidate was recorded on any admitted donor plant, including plants outside U.

For each focal anchor, donor component and exact stratum, each rule selected a fixed, tie-averaged portfolio for that component's donor webs. Portfolios could differ between donor components because the excluded training component differed. Neither scored donor candidate occurrences nor candidate links were used in the selection scores. However, the observed focal roster, focal degree counts and overlap defining donor eligibility were conditioned on. This design evaluates conditional transfer across excluded provenance components; it is not independent replication or an unconditional forecast for arbitrary regions.

We partitioned U according to whether a resource identity was covered by the focal projection, by the union of recorded donor links, by both, or by neither. M_only is the fraction covered only by the projection, and N the fraction covered by donor links but absent from the projection. Recorded remote coverage then satisfies R = M + N − M_only, where M is projected coverage. The same identity holds for contrasts between selection rules. These fractions count covered plant identities, not distinct bee–plant edges or visits. Links absent from the focal projection are spatial differences in records; temporal gain, loss and rewiring require observations of those processes. Fixed remote support required at least 30 focal and donor webs, ten focal and donor provenance components, 12 focal and donor blocks, 50 anchor species, 20 genera and 100 anchor–donor-component units. Source protocols and saved aggregate identifiers are retained in Supporting Information S3.

### Weighting, sensitivities and interpretation of ranges

Comparisons gave equal weight to provenance groups, studies within groups, years and webs as implemented in the source protocols, with equal strata within anchors and equal anchors within webs. The remote analysis additionally averaged donor webs within donor components and components within the anchor. An inverse-anchor-recurrence sensitivity downweighted repeatedly represented anchors and normalized those weights within each focal web.

Each analysis retained eight configurations. For the local and donor-link comparisons these were evaluation scope (validation or strict), anchor-family-count matching (off or on), and weighting (equal anchor or inverse recurrence). For geographic masking, the second factor was geographic-margin matching. They are sensitivities on overlapping records, not eight independent datasets. Leave-provenance and leave-focal-block ranges describe deletion sensitivity of fixed comparisons. They are not confidence intervals, significance tests or refits of the training bank. All estimated, adverse and unsupported results were retained. The figure source tables include all four selection rules and all archived pairwise contrasts, not only the joint-versus-morphology contrast emphasized in the text.

### Additional conditioning and measured-resource diagnostics

Later diagnostics were not pooled with the primary comparison. A joint-minus-individual contrast used the same donor records. A distinct all-bee diagnostic used U in both contexts, matched local degrees and donor-record vectors, and scored individual training overlap by summed directional fractions rather than mean Sørensen. Fixing training hits tied individual and uniform selection; additionally fixing donor degrees changed the admitted sample. Both-role source and focal-block deletions held comparisons fixed (Tables S4–S5b). A post-result arithmetic diagnostic separated the union R into summed individual target coverage T and duplicate coverage D (R = T − D), with pooled D/R calculated from weighted means (S17). Two separately registered network-only follow-ups fixed realized individual target hits, or tested persistence of differential recorded use by recurrent bee pairs against a background-degree reference, retaining their original support and variation requirements (S18).

Two bounded cases examined different properties of recorded resource associations. The Villavicencio source (Peralta et al. 2020; Chacoff et al. 2020) compared measured corolla length and aperture among nonoverlapping host sets for the same versus exchanged visitor identities across years. The endpoint was a similarity difference; the source's separate pollen-tube measurement was not analysed. The Somerset source (Timberlake et al. 2024) assessed held-out-farm prediction of genus-resolved carried-pollen relative read assignments in a floral-survey-defined frame. Daily supply was modeled at each capture date, with compiled nectar and pollen coefficients. The fixed supply-additive predictors were compared with no-supply means, and all profiles and six supply/weight configurations were retained. These cases do not evaluate the two-candidate morphology contrast. Full designs, sources, support limits and saved outcomes are in Tables S6–S9.

### Retained geographic and network diagnostics

Earlier geographic portfolios compared uniform pairs of distinct congeners with congeneric–other-genus pairs, holding morphological distance and documented range strata fixed and retaining candidates across the scored donor set. Their exact two-candidate coverage decomposition separates the pair-product of marginal nonrecording probabilities from pair covariance. Equal-realized-rate matching, near/far morphological controls and region-record masking are distinct diagnostics with their original support thresholds retained.

Earlier local-network and reciprocal analyses are retained in Supporting Information S4–S5. Separate bee-pair diagnostics compared held-out, degree-reference-centred overlap predictions using measured size, hair traits and their interactions, and conditional overlap associations with out-of-provenance host repertoires and focal-region-excluded native flora (S15). These share source ancestry, not independent portfolio tests.

We also retain a local morphology diagnostic based on mean absolute log2 differences in bee intertegular distance or hummingbird bill length among distinct visitors recorded on the same plant. Raw gain is the fixed-degree reference distance minus the observed distance. The archived bee genus expectation, source-exclusion sensitivity and differing bootstrap units are described in Supporting Information S14; this endpoint is separate from resource-link coverage.

## Results

The central resource result was a difference in the ranking of joint and morphology selection between focal coverage of F and donor coverage of U: −1.95 and +6.04 percentage points, respectively, on the supported remote-evaluation cohort. We first establish the geographic context, then distinguish local overlap, projected links and recorded donor links.

### Geographic portfolios provided a distinct spatial context

The inherited geographic comparison retained 34 bee focal blocks with 447 focal-target rows and 31 native-plant regions with 324 rows. Mixed-genus pairs had higher recorded regional coverage than congeneric pairs: 64.69% versus 56.14% for bees and 31.82% versus 27.73% for native plants. The respective differences of +8.55 and +4.09 percentage points comprised pair-marginal contributions of +5.39 and +2.89 points and pair-covariance contributions of +3.16 and +1.20 points (Fig. 2). The covariance contrast was positive in 31/34 bee blocks and 25/31 plant regions. These comparisons establish geographic record complementarity without evaluating the candidates' use of the same resources in donor communities.

The equal-realized-rate bee diagnostic retained a +1.46-point difference on its supported subset; the equivalent plant diagnostic retained only 28 of the required 30 regions and was not estimated. Region-record masking also failed its unique-focal gates in both frames (4/12 bee blocks and 17/30 plant regions). Both geographic diagnostics are shown in Figure S3. Those prospective-transfer endpoints remain unsupported; the remote-link analysis below is a different conditional comparison.

### Joint resource selection did not improve local resource coverage

The local analysis retained 595 webs, 142 anchor species in 30 genera and 15 provenance groups, representing 7,221 web–anchor units. Mean focal resource coverage was 42.35% for uniform portfolios, 46.21% for morphology selection, 45.61% for individual-niche selection and 43.92% for joint-niche selection (Fig. 3A). Joint selection therefore covered 2.29 percentage points fewer local resources than morphology selection, with a provenance-deletion range of −2.51 to −1.93 points. All eight configurations and their corresponding deletion ranges retained this negative joint-minus-morphology direction (Fig. S1; Table S1).

The adverse local result occurred despite higher training union coverage under joint selection: 70.82%, compared with 58.44% under morphology selection. Training optimization therefore did not establish superior local transfer. Individual-niche versus morphology contrasts changed sign with weighting in the primary scope, so the result does not support a general claim that all repertoire-based selectors are inferior to morphology. The fixed primary hypothesis of superior local coverage by joint selection was unsupported.

### Geographic recording did not by itself offset the local resource deficit

The geographic-mask cohort retained 571 webs, 121 anchors, 15 provenance groups and 17 focal blocks. On this cohort, joint selection again had lower local resource coverage than morphology selection (44.35% versus 46.24%; −1.90 points). At least one candidate was geographically recorded more often under joint selection (87.90% versus 82.44%; +5.46 points), but projected resource coverage was 32.99% versus 33.46%, a −0.47-point difference (Fig. 3B; Table S2). Its provenance-deletion range was −0.70 to +0.34 points and its focal-block range was −1.93 to +0.27 points. Thus the primary masked contrast did not retain a direction under both deletions.

Exact geographic-margin matching almost eliminated the candidate-any difference, while the projected resource contrast remained negative in the validation scope: −0.65 points with equal-anchor weights and −0.71 points with inverse recurrence (Fig. 3C). All four geographic-margin-matched configurations retained negative provenance- and block-deletion ranges. All eight masked point estimates were negative, but their deletion ranges were not uniformly negative (Fig. S2). Average covariance terms were negative for every selection rule and configuration. Greater geographic recording of a candidate pair consequently did not establish compensatory covariance or superior resource coverage under the local-link projection.

### Local and recorded remote links favoured different portfolios

The remote analysis retained 464 focal and 448 donor webs, 93 anchor species in 23 genera, 14 focal and donor provenance groups, and 16 focal and donor blocks. There were 1,473 web–anchor units and 2,811 anchor–donor-component units. The eligibility screen excluded 5,681 of 7,169 candidate anchor rows because they lacked an eligible remote opportunity. The estimand therefore applies to the supported subset with shared recorded resource identities and admissible excluded-component training profiles.

On this common remote-evaluation cohort, joint portfolios covered fewer of the anchor's focal resources than morphology portfolios (39.27% versus 41.23%; −1.95 points). For resource identities also recorded in eligible donor webs, the ranking reversed: recorded remote coverage was 23.99% for joint portfolios and 17.95% for morphology portfolios, a +6.04-point contrast (Fig. 3D; Table 2). The remote contrast remained positive when focal provenance components were deleted (+5.45 to +6.64 points) and when focal spatial blocks were deleted (+4.50 to +6.56 points). These are descriptive robustness ranges, not inferential confidence intervals. The local and remote percentages have different denominators, F and U respectively; their contrast demonstrates an outcome-dependent ranking, not the causal effect of changing spatial scale alone.

**Table 2. Primary comparison on the conditional remote cohort.** Means are percentages; differences are percentage points, joint selection minus morphology selection. F is the anchor's focal plant set and U is the subset with donor resource records. The last two resource rows partition disagreement between the projection and the donor records.

| Recorded endpoint | Denominator | Morphology | Joint niche | Difference |
|---|---|---:|---:|---:|
| Focal resource coverage | F | 41.23 | 39.27 | −1.95 |
| Candidate-any donor recording | Donor comparisons | 58.00 | 73.47 | +15.48 |
| Focal-link projection into donor | U | 20.07 | 23.56 | +3.48 |
| Recorded donor resource links | U | 17.95 | 23.99 | +6.04 |
| Donor links absent from projection | U | 10.36 | 14.71 | +4.36 |
| Projection-only resource identities | U | 12.48 | 14.28 | +1.80 |

### Cross-region records contained links missed by the local projection

The projected remote contrast was +3.4840 points. The contrast in recorded donor links absent from that projection was +4.3558 points, while the contrast in projection-only resource identities was +1.8035 points. Their exact accounting yielded the observed remote contrast:

**+6.0364 ≈ +3.4840 + 4.3558 − 1.8035 percentage points.**

The identity is exact for the unrounded stored values; the displayed terms are rounded separately.

Accordingly, recorded donor links added +2.55 points to the between-rule contrast relative to the projection (Fig. 4). The +4.36-point term is part of the +6.04-point difference, not a separate additive benefit. A link absent from a local projection may be recorded elsewhere because of context, sampling or partner expression. These cross-sectional records do not date link formation or identify a response to the anchor's loss.

Joint portfolios also had a +15.48-point advantage in the occurrence of any candidate record in the donor network (Table 2). The archived pooled arithmetic decomposition of R = A(R/A), where A is candidate-any recording, assigned +4.92 points of the remote contrast to the candidate-record term and +1.12 points to the conditional-coverage term. A is documented occurrence, not independently measured ecological availability. This decomposition does not hold donor rosters constant and cannot attribute the result causally to niche information beyond range breadth or recording intensity.

The +6.04-point remote union contrast comprised +4.97 points linked to exactly one candidate and +1.06 linked to both. Both terms retained positive deletion bounds across eight configurations; dual coverage remained low (2.36% joint versus 1.30% morphology; Fig. S5; Table S12). In the same records, summed individual target coverage increased by 7.10 percentage units and duplicated coverage increased by 1.06 points (R = T − D). Pooled D/R rose from 7.24% to 9.84% and increased in all eight point comparisons, but aligned deletion means for this ratio were unavailable. The gain accompanied greater individual breadth, not reduced recorded overlap (S17).

### All eight remote sensitivity configurations retained the ranking contrast

Across validation and strict scopes, with and without anchor-family-count matching, and under both weighting rules, joint-minus-morphology focal coverage ranged from −1.95 to −0.75 points. Recorded remote-link differences ranged from +5.16 to +6.36 points; links absent from the focal projection ranged from +4.23 to +5.23 points. All eight point estimates and both focal provenance- and block-deletion ranges retained their respective directions (Fig. 4; Table S3). The strict configurations retained 80 anchor species and 343/347 focal/donor webs without family-count matching, or 336/346 webs with matching. They narrow the source scope without constituting new independent data. The complete tables also retain the uniform and individual-niche selectors and every archived contrast.

### Additional conditioning limited the combination-specific interpretation

Within the original remote-link records, joint selection exceeded individual repertoire selection by +2.2575 percentage points under primary weighting; all eight remote differences and their saved deletion ranges were positive (Table S4). This contrast uses the same records and the same F-versus-U distinction as the morphology comparison. It is an additional comparator using the same observations.

In the separate all-bee diagnostic fixing local degree, donor-record vectors and individual training overlap, joint selection increased remote coverage by +0.0824/+0.0981 points under the two weights; both deletion ranges were positive, but the paired same-U context contrast had ranges spanning zero. Additionally fixing donor-degree vectors changed the admitted cohort (334 to 327 focal webs, 131 to 130 anchors) and yielded −0.0075/−0.0081 points with deletion ranges spanning zero. Roster-only contrasts were near zero in validation and negative under discovery exclusion; strict fixed-hit panels failed the 12-block gate (Tables S5–S5b).

Two subsequent network-only diagnostics further bounded interpretation (S18). Fixing realized donor target hits left only one of 23,138 validation strata with varying donor overlap, yielding remote union contrasts of +0.000334/+0.000908 points with deletion ranges including zero. Fixing both-context hits left no varying donor-overlap stratum; exact zero was structural. All four strict panels failed focal-block support. Recurrent-pair differential-use persistence was unestimated in all four panels: weighted informative mass was 6.29–7.78%, below the registered 10% gate. These are information limitations, not evidence of biologically absent complementarity or persistence.

### Measured-resource cases supported different levels of interpretation

The Villavicencio temporal geometry comparison retained 623 turnover-only quartets from 42 visitor codes, six years and 330 distinct visitor pairs. The primary same-identity minus exchanged-identity similarity was +0.001677, but every one of the six year-deletion ranges included zero, and both strict 2008–2011 estimates were negative. This completed case did not support robust temporal conservation of joint floral geometry (Table S6).

In Somerset, 93 workers from three source bee identities and three farms were compared in a survey-defined 29-genus frame. Identity-specific additive prediction reduced held-out-farm pollen-composition error by 16.31% relative to a shared correction, with positive gains in all three farms. Nevertheless, the identity-specific mean without supply had lower loss (0.269151) than every tested supply-additive predictor; the primary floral-unit identity-additive loss was 0.399222. All six configurations retained both findings (Tables S7a–S7b). This is a bounded spatial identity-association result, not evidence for a joint resource mechanism or compensatory function.

### Earlier local diagnostics constrain the functional interpretation

The inherited repeated-window analysis found a positive same-window other-flower complementarity coefficient (+0.25467) on 218 plant-study cells, 109 plants, 176 bees and 13 provenance groups. Broad geographic complementarity did not improve the corresponding relative held-out prediction. A reference preserving focal-window richness reproduced the local coefficient (+0.28228), leaving a residual of −0.02761 with a provenance-deletion range of −0.04955 to +0.04743. All four residual sensitivity ranges crossed zero. Positive association among recorded links therefore did not establish an additional pair-specific compensatory process beyond the specified record structure (Fig. S4; inherited results in the supporting information).

The reciprocal repeated-window test failed its focal-bee gate (41/50 species). On common geographic support, the positive plant overlap association was not retained and the negative bee association attenuated. Measured temporal and functional-proxy cases did not validate the portfolio estimand (S5–S6).

In 598 webs (241 bees, 11,830 pairs), body size reduced held-out centred error by 1.38–1.39%; hair traits and their interactions added no improvement in all 12 configurations. About 10.5–11.6% of weighted far-phenotype pairs shared at least half their recorded plant repertoires by Sørensen similarity. On a distinct 134-web common-pair cohort, donor host overlap and excess regional-flora distance retained opposing associations in the joint model (+0.02629 and −0.03035 per predictor SD); a longer-reference sensitivity retained directions under both weights. Strict source exclusion failed support (S15).

An inherited local comparison found lower within-plant visitor trait dispersion than degree-preserving references in 630 bee and 70 hummingbird networks (Table S10; Supporting Information S14). In bees, an exact label expectation within visitor genera nested in families reproduced 86.2% of the signed gain of 0.13234. The descriptive residual was 0.01824 (95% study × plant-genus bootstrap interval 0.00127–0.03507); excluding discovery-linked source components retained 0.01707, with an interval spanning zero (−0.00268 to 0.03537). Observed hummingbird dispersion was 11.2% below its degree reference (gain 0.06308). Its genus-conditioned expectation and residual remain unestimated because the pinned original files could not be reacquired; the conditional calculation did not run.

## Discussion

### Resource-use redundancy depends on which recorded context is being covered

Morphology selection favoured local overlap, whereas joint-repertoire selection favoured recorded distant-network coverage across all eight sensitivities. Because the endpoints use different resource sets, resource-use alternatives must be indexed to an anchor, target and observation context. A weaker local analogue can be part of a stronger recorded regional portfolio.

Anchor-relative coverage differs from mutual interchangeability: a pair can collectively recover recorded resources while its members cover different identities. Duplicate coverage instead identifies resources with two recorded candidates. Both can increase as individual recorded breadth increases; neither establishes compensation for the anchor's loss.

Training union optimization did not transfer to higher local overlap, and morphology-based portfolios represented fewer distant resource identities. Neither selector is universally superior.

This is not a controlled spatial-scale experiment: F contains all focal anchor resources, while U includes only identities also recorded in an eligible donor, conditioned on anchor nonrecording, nonadjacency and source separation. Separate same-U all-bee controls did not establish a stable context contrast or retest the morphology comparison. Original morphology-cohort extensions remain unestimated after exact source recovery failed (Table S8).

Exactly-one coverage accounted for 82.4% of the donor union difference, not 82.4% of a causal complementarity mechanism. Both duplicate coverage and the pooled duplicate share increased, while summed individual coverage increased by more than the union. The contrast demonstrates wider recorded repertoires rather than less overlap at fixed breadth. Collective and duplicate coverage are separate outcomes; their joint increase need not reflect a change in intrinsic niche similarity (Fig. S5; S16–S17).

### Cross-region records extend the local view of a resource repertoire

Replacing the focal-link projection with recorded donor links increased the joint-minus-morphology contrast by 2.55 points on fixed U. The geographic-mask comparison separately shows that more candidate records need not increase projected focal-resource coverage. Distinct cohorts and projections prevent interpreting these contrasts as sequential treatment effects.

Context-dependent resource expression, phenology, encounter opportunities and recording intensity may all contribute. A donor link absent from the focal projection is not necessarily newly acquired; a projection-only link need not have disappeared. The +4.36-point disagreement component is already included in the +6.04-point union contrast.

The largest term in the pooled occurrence decomposition concerns where candidates were recorded. This and the breadth/overlap partition describe different aspects of the same contrast and cannot be added as independent gains. Conditioning in separate all-bee cohorts limits attribution to combination-specific information: fixed training hits gave a small increment, further donor-degree matching gave near-zero estimates, and realized-target-hit matching left virtually no identifying variation. Changed cohorts prevent causal attenuation claims. The recurrent-pair persistence test also failed its frozen variation gate. Neither outcome establishes absence of ecological complementarity or persistent differentiation (S18).

### Geographic complementarity supplies context for resource redundancy

Regional bee and native-plant portfolios show where alternatives are recorded, not which target resources they cover. Geographic covariance contributes to coverage through shared target use. The plant result has a different trait proxy and source frame and neither tests the bee selector independently nor establishes an animal–plant asymmetry.

Our contribution complements spatial-insurance theory (Mouquet et al. 2025) and regional measured pollination turnover (Winfree et al. 2018) by separating equal-budget selection, local overlap, projected geographic coverage and recorded donor links. Their mismatch shows why a geographically complementary trait analogue cannot automatically be counted as a resource-use substitute.

### Recorded alternatives remain distinct from functional compensation

A recorded plant association indicates resource use, not effective pollen delivery or reproductive output. Functional compensation requires measured maintenance of a defined outcome following loss or decline, such as pollen deposition or seed production. Our data contain neither an imposed loss nor a before–after functional endpoint.

Local morphology (S14) and bee-pair diagnostics (S15) show why similarity is an incomplete proxy. Host-repertoire and regional-flora associations do not identify the remote mechanism. Genus accounting is arithmetic, not explained variance or phylogenetic causation; hummingbird genus residuals remain unestimated and no matched bird–bee comparison is available.

Anchor nonrecording is not extinction, and candidate records do not demonstrate colonization. The study establishes no dispersal rescue, temporal asynchrony, resistance or recovery. A prior positive local complementarity coefficient was reproduced by a record-structure reference; reciprocal and measured-data extensions often lacked support. The positive remote ranking does not bypass these limits.

Somerset retained cross-farm identity information in conditional pollen read composition without a predictive advantage from modeled supply. Villavicencio reused earlier field records and did not establish robust temporal geometry; its separate functional endpoint was not analysed. Neither validates the portfolio mechanism.

### Scope and implications

The remote subset is selective: about 79% of screened anchor rows lacked eligible donors, and taxa, groups and regions recur. Source exclusion reduces direct training leakage, not all dependence or sampling differences. Deletion ranges are descriptive leverage diagnostics; family-count matching is not a phylogenetic model. Conditioning on observed local rosters and degrees limits prospective use.

Use local target coverage for within-community questions and recorded partner identities for cross-region representation, rather than extrapolating from morphology or occurrence alone. Collective and duplicate coverage should be assessed separately, alongside individual breadth. Testing a combination-specific mechanism requires identifying variation at equal breadth and comparable opportunities; testing functional insurance additionally requires measured interaction redistribution and service outcomes after decline. The supported conclusion is the context-dependent ranking of recorded resource portfolios, not a general mechanism of compensation.

## Data and code availability

Original datasets are identified by version and DOI in the source references. Supporting Information S3 and S15–S18 and the author-review archive preserve protocols, saved receipts, exact source commits and figure tables. All results come from saved analyses; this editorial revision adds no fitting, resampling or empirical source acquisition.

## References

- Araujo AC, Hartley B, Brummit N. 2026. Angiosperm functional traits extracted from botanical descriptions. Natural History Museum dataset. https://doi.org/10.5519/p3dm31kc
- Cantwell-Jones A et al. 2023. Mapping trait versus species turnover reveals spatiotemporal variation in functional redundancy and network robustness in a plant-pollinator community. Functional Ecology 37:748–762. https://doi.org/10.1111/1365-2435.14253
- Cantwell-Jones A et al. 2025. Phenological turnover matters when making trait-based predictions of plant-pollinator interactions. Functional Ecology 39:2509–2525. https://doi.org/10.1111/1365-2435.70113
- Chacoff NP, Vázquez DP, Lomáscolo SB. 2020. Data from: Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant-pollinator interactions. Dryad, version 5. https://doi.org/10.5061/dryad.8cz8w9gm1
- Elmqvist T et al. 2003. Response diversity, ecosystem change, and resilience. Frontiers in Ecology and the Environment 1:488–494. https://doi.org/10.1890/1540-9295(2003)001%5B0488:RDECAR%5D2.0.CO;2
- Govaerts R. 2026. World Checklist of Vascular Plants, version 16, 4 June 2026. Royal Botanic Gardens, Kew. https://doi.org/10.34885/egs6-cp24
- Hiraiwa MK, Ushimaru A. 2024. Loss of functional diversity rather than species diversity of pollinators decreases community-wide trait matching and pollination function. Functional Ecology 38:1296–1308. https://doi.org/10.1111/1365-2435.14527
- Lanuza JB et al. 2025. EuPPollNet: A European Database of Plant-Pollinator Networks. Global Ecology and Biogeography 34:e70000. https://doi.org/10.1111/geb.70000. Corrected dataset version 1.3.0: https://doi.org/10.5281/zenodo.15183272; published correction: https://doi.org/10.1111/geb.70054
- Leclercq N et al. 2023. Data from: European bee diversity: Taxonomic and phylogenetic patterns. Dryad, version 4. https://doi.org/10.5061/dryad.5tb2rbp8n
- Loreau M, Mouquet N, Gonzalez A. 2003. Biodiversity as spatial insurance in heterogeneous landscapes. PNAS 100:12765–12770. https://doi.org/10.1073/pnas.2235465100
- Miličić M et al. 2025. EuPollTrait, version 1.0. Zenodo. https://doi.org/10.5281/zenodo.18032357
- Mouquet N et al. 2025. Spatial Insurance of Distinct Ecological Functions. Ecology Letters 28:e70266. https://doi.org/10.1111/ele.70266
- Peralta G, Vázquez DP, Chacoff NP, Lomáscolo SB, Perry GLW, Tylianakis JM. 2020. Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant–pollinator interactions. Ecology Letters 23:1107–1116. https://doi.org/10.1111/ele.13510
- Timberlake TP, de Vere N, Jones LE, Vaughan IP, Baude M, Memmott J. 2024. Ten-a-day: Bumblebee pollen loads reveal high consistency in foraging breadth among species, sites and seasons. Ecological Solutions and Evidence 5:e12360. https://doi.org/10.1002/2688-8319.12360. Dataset, Dryad version 4: https://doi.org/10.5061/dryad.3ffbg79s7
- Winfree R et al. 2018. Species turnover promotes the importance of bee diversity for crop pollination at regional scales. Science 359:791–793. https://doi.org/10.1126/science.aao2117
- Yachi S, Loreau M. 1999. Biodiversity and ecosystem productivity in a fluctuating environment: the insurance hypothesis. PNAS 96:1463–1468. https://doi.org/10.1073/pnas.96.4.1463

## Figure legends

### Figure 1. Selection rules, observation frames and resource denominators

(A) Four rules select two distinct candidate bees within exact focal-degree strata: uniform averaging, morphological similarity, individual resource-repertoire similarity and joint coverage of the anchor's training repertoire. Training for donor evaluation excludes the entire focal and donor provenance components; ties are averaged. (B) Local coverage is the fraction of the anchor's focal plant set F covered by either candidate's focal links. (C) Donor coverage uses U, the subset of F also recorded in an eligible donor web, and the candidates' recorded links there. Donors belong to another provenance component and a nonadjacent 500-km block, lack an anchor record and contain at least two shared resource identities. (D) These different denominators and conditions support a descriptive comparison of rankings. Candidate nonrecording does not establish absence, and link coverage does not measure pollination or compensation. The diagram illustrates the design, not an observed network.

### Figure 2. Geographic context from bee and native-plant portfolios

These geographic comparisons concern candidate records, separately from the resource-selection comparison in Figures 3–4. (A) Mean donor-region coverage by two congeneric candidates and by a congeneric–other-genus pair, matched on morphological distance and recorded breadth. Bee coverage was 56.14% versus 64.69% across 34 focal blocks; native-plant coverage was 27.73% versus 31.82% across 31 focal regions. The geographic units, trait proxies and source frames differ. (B) Exact mixed-minus-congeneric coverage decomposes into pair-marginal and pair-covariance contributions: +5.39 and +3.16 percentage points for bees; +2.89 and +1.20 for plants. Covariance-contrast counts refer to differences between allocations, not the sign of raw covariance. Leave-focal ranges assess sensitivity rather than confidence limits. Geographic complementarity leaves donor resource identities unspecified and does not demonstrate functional compensation.

### Figure 3. Portfolio rankings across recorded resource contexts

(A) Local plant-identity coverage under four rules: 595 webs and 142 anchor species. (B) Candidate-any geographic recording and geographically masked focal-resource coverage: 571 webs, 121 anchors and 17 focal blocks. Geographic recording and projected resource use are different endpoints. (C) Joint-minus-morphology masked-coverage contrasts in validation scope, with exact focal-degree strata or additional matching of candidate donor-record counts. E and I denote equal-anchor and inverse-anchor-recurrence weights. Solid and dashed ranges delete provenance groups and focal blocks, respectively. (D) Focal and recorded-donor coverage on the same conditional cohort of 464 focal webs, 448 donor webs and 93 anchors. Focal coverage uses all anchor resources F; donor coverage uses the shared recorded subset U. This denominator difference prevents interpreting the ranking change as an isolated effect of spatial scale. Raw means have no uncertainty intervals in the saved outputs. Deletion ranges are descriptive sensitivities. These endpoints count plant identities, not visits, bee–plant edges or measured pollination.

### Figure 4. Eight remote sensitivity configurations and exact record accounting

Joint-minus-morphology contrasts in (A) focal coverage, (B) recorded donor links and (C) donor links absent from the focal-link projection. Rows cross validation/strict scope, anchor-family-count matching off/on, and equal-anchor/inverse-recurrence weighting. Strict scope excludes discovery-linked components from training and evaluation. The eight configurations share observations and are not independent replications. Solid and dashed ranges delete focal provenance groups and spatial blocks while holding the selected comparisons fixed; they are not confidence intervals. All eight configurations retain the negative focal and positive donor contrasts. (D) The primary donor contrast satisfies +6.0364 ≈ +3.4840 + 4.3558 − 1.8035 percentage points: projection plus donor-only coverage minus projection-only coverage. The identity is exact before rounding. The +4.3558 term is included in the total and denotes a difference between spatial records, not temporal link gain. Donor eligibility excluded 5,681 of 7,169 screened anchor rows for lack of an eligible opportunity. F and U are defined in Figure 1.
