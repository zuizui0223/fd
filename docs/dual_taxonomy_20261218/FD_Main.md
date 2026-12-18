# Plant and bee genera reveal the structure of visitor size matching across sites

## Abstract

1. When different bees visit the same plant species in different places, does the plant retain a distinctive set of visitor sizes? The answer may depend on which other plant serves as the comparison and which bee genera supply the visitors.
2. We compared two plant species recorded at two sites in the same year across European plant–bee networks. After removing bees shared between sites, we paired the four sets of visitors by plant identity and then exchanged the plant identities at one site. We asked whether the advantage of the recorded pairing varied with plant genus and how much of it persisted when bee species exchanged size labels within genera.
3. Across 23,633 comparisons, pairing the same plants reduced mean visitor size distance by 19.6%. The reduction was 20.1% between plant genera and 0.2% within genera. In 909 contexts where a focal plant could be compared with both a congener and a plant from another genus, the latter comparison gave a larger matching advantage in 13 of 18 surveys. The mean difference was 0.098 log₂ intertegular distance units (95% bootstrap interval 0.034–0.160).
4. Exchanging sizes within bee genera retained 93.4% of the observed matching advantage in expectation. The residual was uncertain. The advantage remained positive after removing each bee genus in turn, with the smallest reduction after removing *Bombus* (11.9%).
5. The distinction between plants in the size of their visitors recurred most clearly across plant genera. Much of that distinction survived changes in the sizes assigned to individual bee species within genera. These two patterns locate a taxonomic scale at which visitor size recurs across sites, while leaving open whether different visitors provide equivalent pollination.

**Keywords:** bee body size, functional redundancy, interaction networks, intertegular distance, plant identity, pollination, species turnover, taxonomic structure

## Introduction

Imagine two plant species growing together at two sites. At the first site one attracts mostly small bees and the other attracts larger bees. At the second site both plants receive larger visitors, and none of the original bee species occurs on either plant. The difference between the plants could still recur. Conversely, if both sites harbour a narrow range of bee sizes, each plant might receive similar visitors across sites even when plant identity tells us little about which bees visit which flowers. Distinguishing these possibilities requires a comparison that holds the available sets of visitors fixed.

Interaction beta-diversity distinguishes species turnover from rewiring among shared taxa (Poisot et al., 2012; Carstensen et al., 2014). Geographic partner fidelity, pollination systems and modularity can organize changing interaction networks (Trøjelsgaard et al., 2015; Carstensen et al., 2016). Repeated pollination networks can retain relatively stable core groups despite turnover in composition (Fang & Huang, 2012). Functional diversity partitioning separates variation within and between assemblages (de Bello et al., 2010). Trait-based studies have further shown that species and trait turnover may diverge, and that accounting for phenology changes inferred plant–pollinator trait associations (Cantwell-Jones et al., 2023, 2025). Yet a small difference in visitor size between two communities is not necessarily plant-specific: the same local species pools and partner numbers might produce it. A complementary test must preserve those opportunities and compare how the same sets of visitors are assigned to plant identities.

A second choice matters just as much. Which plant should replace the focal species in that comparison? If a bee assemblage tracks floral features shared by congeners, exchanging two congeneric plants may preserve the match almost as well as retaining the species identities. An exchange across genera could disrupt it. Alternatively, if the relevant differences consistently distinguish species within genera, matching species should improve on either exchange. A direct test requires contexts in which both alternatives occur alongside the same focal plant. Otherwise a difference attributed to the comparison plant could arise because the two kinds of exchange involve different places or different focal species.

The visitor side poses a complementary question. A plant may receive different species of large bees at different sites because the visitors belong to the same large-bodied genus. A finer correspondence could also arise if plants consistently receive the largest or smallest species within each bee genus. We can distinguish the information carried by these two levels by retaining the observed links and allowing species within each bee genus to exchange their measured sizes. This comparison measures the contribution of the particular assignment of sizes to species, conditional on which species were recorded.

The same distinction has consequences for interpreting functional redundancy. Concentrating related visitors on a plant can place potential morphological alternatives nearby while also concentrating them within a group exposed to a shared perturbation. Insurance theory distinguishes the presence of functionally similar taxa from differential environmental responses (Yachi & Loreau, 1999; Elmqvist et al., 2003; Loreau et al., 2003). Spatial turnover may provide additional alternatives across communities (Winfree et al., 2018; Mouquet et al., 2025). However, the functional contribution of a visitor cannot be inferred from a geographic record or a similar body size alone. Studies linking floral–visitor matching to pollination function illustrate why functional diversity should be distinguished from species counts (Hiraiwa & Ushimaru, 2024).

We used European interaction records to ask three questions. First, do size differences between plants recur across sites after eliminating shared bee species? Second, how does the answer depend on the genus of the comparison plant and on the assignment of sizes within bee genera? Third, what do these patterns imply for the availability of a similarly sized visitor under hypothetical loss? The first two questions concern observed interactions. The third explores a consequence of their organisation under specified assumptions. We use additional resource and reproductive data to delimit how far this interpretation extends.

## Materials and methods

### Replication statement

We analysed published observations. A survey can contribute many comparisons that reuse sites, plants or visitors. We therefore distinguished the unit on which we made each comparison from the sets of surveys used to estimate uncertainty (Table 1). We linked surveys through shared publication identifiers or verified contributor identifiers, including transitive connections (Supporting Information, M1). We refer to each connected set as a source group.

**Table 1. Scales of inference, comparisons and replication.** Counts describe the observations entering each analysis. The comparisons overlap within and across rows.

| Scale of inference | Comparison | Units contributing to the estimate |
|---|---|---|
| Relative size matching across sites | Same or exchanged plants on four fixed visitor sets | 23,633 quartets, 397 plants, 28 surveys, 14 source groups |
| Plant genus within a shared context | Same focal plant with congeneric and other-genus alternatives | 909 contexts, 54 plants in 21 genera, 18 surveys, 12 source groups |
| Bee genus on the original quartets | Exchange species sizes within genera, holding links fixed | 501 species in 52 genera in the annual pool, 14 source groups |
| Sensitivity to bee composition | Remove or resample whole genera | 52 deletions. Without Bombus, 13,530 quartets, 307 plants, 19 surveys |
| Cross-site size similarity | Same plant across sites with degree and shared-count controls | 19,618 comparisons, 405 plants, 29 surveys, 14 groups |
| Local size similarity | Within-plant distances with degree controls | 4,390 records, 571 plants, 33 surveys, 15 groups |
| Composition by Bombus status | Pair-class frequencies in unchanged networks | 19,257 of 19,618 comparisons, 14 groups |
| Gap to nearest survivor | Independent loss on plants with at least three bee species | 2,724 records, 436 plants, 33 surveys, 15 groups |
| Complete loss | Independent versus genus-synchronous loss | 4,390 records, including 2,724 also used for size gaps |
| Geographic record coverage within each source frame | Matched two-species portfolios within focal geographic units, congeneric versus mixed-genus | Bees: 34 blocks, 447 focal-target rows; plants: 31 native regions, 324 rows; distinct frames, no pooled effect |
| Conditional recorded-resource coverage, local and eligible distant webs | Fixed candidate pairs within anchor and focal web, four selection rules; remote comparison additionally conditions on donor web and provenance exclusions | 595 local webs; remote comparison 464 focal and 448 donor webs; overlapping source, repeated anchors and donors |
| Source-specific comparative morphology, not a cross-guild population effect | Zurich reciprocal plant-pair × garden-pair quartets; natural-community cross-exclusive plant–site comparisons; hummingbird local plant rosters | Zurich: 329 quartets, 22 gardens, three fixed plant-pair types; South Africa: 207 comparisons, 18 plants, 15 sites; Argentina: 32, 13, four; hummingbirds: 946 local records, 70 webs |

### Networks and measurement of bee size

We used corrected EuPPollNet v1.3.0 (Lanuza et al., 2025; Correction to EuPPollNet, 2025; DOI 10.5281/zenodo.15183272) and EuPollTrait v1.0 (Miličić et al., 2026; DOI 10.5281/zenodo.18032357). Eligible intertegular distance (ITD) values use the publisher's female/worker F/ITD_F_mm definition and were log₂-transformed. After the initial discovery test failed its registered effect criterion, we corrected an overstrict exclusion of social bees using the published definition of female ITD as worker ITD for social species, restoring 86 species (1,668 to 1,754 eligible source species); the correction was post-outcome, and the subsequent validation scope was fixed before its outcomes but was not an independent external holdout. Trait joins required exact accepted binomial and family agreement, with collision quarantine. These are species-level measurements, not measured caste or body size for each visitor record. Binary links were defined within survey, year and coordinate; primary carrier webs retained at least five plant and five trait-linked bee species. The interaction source contained 623,476 rows. Broad four-order protocols formed discovery; separately selected bee-inclusive study IDs, excluding discovery study and overlapping DOI identifiers, formed validation. Source-component sensitivity also excludes groups connected by DOI or valid ORCID. This is a conservative provenance split, not independent field replication.

We treated species as equally weighted members of each plant's visitor set. Repeated visits therefore did not give a species greater weight. The difference between two log₂ ITD values measures a log size ratio. For any two visitor sets we averaged the absolute differences over the Cartesian product of their member species. This distance reflects both the separation and the dispersion of the sets. It can be positive even for two samples from the same distribution.

### Matching and exchanging plant identities

We selected pairs of plants A and B recorded at two sites in one survey and year. We removed from all four sets any bee species present on either focal plant at both sites, including species that switched plants. All four sets had to retain at least one species. Denote the distance between sets X and Y by d(X,Y), and identify sites by subscripts (Fig. 1).

The recorded pairing has distance S = [d(A₁,A₂) + d(B₁,B₂)] / 2. The exchanged pairing has distance E = [d(A₁,B₂) + d(B₁,A₂)] / 2. We call G = E − S the matching gain. Positive G indicates that plants matched by identity have more similar visitors than the same plants paired in reverse. A common shift in size between sites need not erase this contrast. Both pairings use each of the four sets once.

We averaged gains over site pairs for each plant pair in a survey-year, then across plant pairs, years and surveys, giving each unit equal weight at its level. Percentage reductions are 100 times the mean gain divided by the mean exchanged distance. We resampled source groups 9,999 times, retaining the surveys in each sampled group. Unless specified otherwise, intervals for the reciprocal comparisons give the 2.5th and 97.5th percentiles of these estimates, conditional on the plants sampled.

We also asked whether a few large local size differences dominated the result. Let x and y be the differences between the empirical cumulative size distributions of A and B at the first and second sites. For absolute distance, G equals the integral of x(t)y(t). Dividing by the product of the two functions' L² norms gives their normalised alignment C. We required both squared norms to exceed 10⁻¹². We also compared same-plant cross-site half-energy distance with within-site separation between plants (Székely & Rizzo, 2013). This tests a stronger claim about absolute similarity (M3, M12).

### Plant genera as alternative matches

We first separated all quartets by whether A and B belonged to the same genus. We then compared the two types of exchange directly. Each member of a plant pair could serve as the focal plant. We defined a context by focal species, survey, year and site pair and retained contexts with at least one alternative of each type. For each context we averaged G separately across congeners and across plants from other genera. We subtracted the first mean from the second. The site pair and focal species stayed fixed. The bees retained on the focal plant could change because exclusion of shared bees depends on both plants in the quartet.

We averaged paired values over site pairs for each focal plant, then over focal plants within years, years within surveys and finally surveys. Giving surveys equal weight targets the average survey contrast and limits the influence of densely sampled networks. We resampled source groups and omitted each group in turn. As a descriptive sensitivity we also weighted the resulting survey estimates by the numbers of matched contexts in each survey, leaving the earlier averaging steps unchanged (M3).

### Bee genera as a reference for size

On the annual validation quartets, a coherent visitor-genus reference permutes species-level ITD labels within family × genus strata, once per species across the entire carrier cohort. Recorded rosters, exact species identities, links and taxonomy are fixed. The reference includes all exact-name trait-linked annual cohort species (501 species, 52 family–genus groups), not just species represented in eligible quartets. Expected distance between genera averages across their species; within a genus the expectation uses distinct species without replacement. The exact signed expectation is computed using these pair distances in the same reciprocal statistic G. The observed-minus-expected residual uses 9,999 linked-component resamples, crossed sensitivity, deletions and 999 coherent whole-species permutations. The registered residual criterion requires positive uncertainty bounds and a one-sided permutation P below .05. The expectation-to-observed ratio describes signed gains. In a post hoc sensitivity analysis, we removed each visitor genus in turn and resampled entire genera with replacement across all sites, both with and without Bombus (1,999 draws per panel). We reapplied eligibility criteria and recalculated the reciprocal gain and its genus reference in each draw (Supporting Information, Visitor genus sensitivity).

For deletions and resampling we retained the original species identities. A genus drawn twice contributed double weight to its species in distance calculations. It did not increase the number of distinct species used to determine eligibility. These ranges describe sensitivity to changes in visitor composition. Separately, crossed analyses varied source groups and plant genera. We did not jointly resample all three factors. We also repeated comparisons for the same recorded month, for richer visitor sets and after removing groups linked to the discovery surveys.

### Network comparisons and the role of *Bombus*

The cross-site endpoint is mean absolute log₂ ITD distance across all pairings of species exclusive to opposite sites for a given plant. Local distance is the mean across distinct visitors to a plant within a site. A Curveball reference (Strona et al., 2014) preserves local plant and visitor degrees; accepted cross-site draws additionally preserve the focal plant's number of shared visitors. The gain is expected minus observed distance. Comparisons use the original plant/year/study hierarchy with equal study weights and crossed linked-survey-component and plant-genus resampling. Relative reductions are ratios of weighted mean gain to reference mean, not means of row-wise percentages.

A separate unchanged-network accounting partitions observed and accepted-null cross-exclusive visitor pairs into neither Bombus, one Bombus, and both Bombus. For observed and null class proportions p and q, and observed and null within-class distances nu and mu, the signed gain on common class support equals sum[(q−p)mu] + sum[p(mu−nu)]. The first term is pair-class composition; the second is the within-class difference. A class represented in observed pairs requires at least ten accepted null draws. This registered decomposition retains the original networks; rebuilding non-Bombus networks changes support and is not a causal removal experiment. In the reciprocal quartets a binary Bombus/non-Bombus distance separately tests whether plant-specific Bombus representation recurs. It is a probability of mixed-status pairs under equal species weighting, not a proportion of individual visits.

### Hypothetical loss of visitors

A hypothetical loss calculation conditions on one uniformly selected recorded visitor being deleted, then independently deletes each other species with marginal probability p = .50. Conditional on at least one remaining visitor, the expected nearest-survivor absolute log₂ ITD gap is computed exactly using ordered distances and truncated geometric weights. The primary sample retains plants with ≥3 visitor species. Full recorded partner loss is assessed separately, without conditioning on a surviving partner. A second stress scenario holds each species' marginal deletion probability fixed but synchronizes loss within visitor genus: complete loss is p^g^ under genus loss and p^k^ under independent loss, for g represented genera and k recorded species. These assumptions are deliberately hypothetical and do not estimate empirical response correlations.

The fixed-margin nearest-gap reference F is compared with a nested reference Q preserving every plant's exact visitor-genus counts and each visitor's degree. The observed quantity O remains unchanged. The arithmetic gain F−O = (F−Q) + (Q−O) partitions the two reference contrasts. The primary contrast is F−Q with crossed and deletion checks. For the synchronous scenario, observed and genus-count-conditioned complete-partner loss are identical by construction. Direct same-site, same-degree coupling between size buffering and synchronous risk was tested separately. Broader climate-affinity diagnostics distinguish size and occupied-climate distributions; they do not measure physiological response.

### Limits of functional interpretation

We examined recorded resource use in a separate set of comparisons. We compared pairs of bees selected by morphology or by their combined host records and measured the proportion of a focal bee's recorded host plants covered by the pair. The local comparison used all focal hosts. The distant comparison was restricted to hosts also recorded at the donor site. We report both to show the consequences of changing the question and the eligible records (Part R, Fig. R9). Additional geographic comparisons used bee occurrences (Leclercq et al., 2023) and plant records (Araujo et al., 2026, Govaerts, 2026).

We examined measured traits in Zurich gardens (Reji Chacko et al., 2025), South Africa (Grass et al., 2014) and Argentina (Peralta et al., 2020), along with hummingbird bill lengths (Vollstädt et al., 2025, overlapping Dalsgaard et al., 2021). These cases address different traits and endpoints. We analysed them separately (M6–M9, M13).

## Results

### Plant identity retained information about bee size across sites

In 23,633 quartets from 28 surveys the recorded pairing gave a mean distance of 0.558 log₂ ITD units, compared with 0.694 when plant identities were exchanged. The gain was 0.1362 [0.087, 0.189], a reduction of 19.6% [13.8, 25.6] relative to the exchanged pairing (Fig. 1). The result describes an average tendency. Among informative quartets, the survey-weighted shares of positive, negative and tied contrasts were 56.0%, 31.6% and 12.4%.

Normalising for local separation gave a positive alignment across 22,523 informative quartets (C = 0.196 [0.170, 0.241], crossed sensitivity range [0.094, 0.309]). Restricting all four sets to at least two species left 2,357 informative quartets and a wider crossed range (C = 0.233 [−0.038, 0.426]). Same-month matching reduced distances by 24.1% across 4,172 quartets, but only eight source groups contributed, below the ten-group threshold. Mean within-site separation exceeded same-plant cross-site half-energy distance by 0.055 [−0.025, 0.128]. Thus we could detect relative alignment while absolute stability remained uncertain (Fig. M5).

### Matching mattered more when plants belonged to different genera

Most quartets compared plants in different genera (23,063 of 23,633). In these comparisons, matching plant identities reduced distance by 20.1% [14.1, 26.5]. Among the 570 congeneric comparisons, the reduction was 0.2% [−5.0, 6.1] (Fig. 2A). These two estimates describe different samples.

Only 909 of 16,201 focal contexts (5.6%) allowed both exchanges. They included 54 focal species in 21 genera across 438 survey-year site pairs. Within this subset, mean gain was 0.0085 for a congeneric alternative and 0.1069 for an alternative from another genus. The paired difference was 0.0985 [0.0337, 0.1598] log₂ ITD units. Thirteen of 18 surveys showed a positive difference (Fig. 2B). Omitting each of the 12 source groups in turn gave differences from 0.0667 to 0.1105.

Two surveys contributed 577 of the 909 contexts. The median survey difference was 0.0419. Weighting survey estimates by context count reduced the mean difference to 0.0365. The direction therefore persisted under both weighting schemes, although the size of the difference depended on how much influence each survey received.

### Most of the matching gain persisted after exchanging sizes within bee genera

Reassigning bee sizes within genera gave an expected gain of 0.1273, or 93.4% of the observed 0.1362 (Fig. 3A). The residual was 0.0089 [−0.0101, 0.0286], with a crossed sensitivity range of −0.0294 to 0.0445 and a one-sided permutation P of 0.205. Excluding discovery-linked groups gave a similar ratio (96.1%). The residual ranges also included zero for the same-month and richer-set comparisons.

Reciprocal gain remained positive in all 52 single-genus deletions. It was smallest without Bombus (0.0754, an 11.9% reduction) and largest without Apis (0.1707). Restricting the original data to the 13,530 quartets that survived Bombus removal already reduced gain from 0.1362 to 0.0811. Removing Bombus from those same quartets reduced it by a further 0.0056. The central 95% of genus bootstrap gains ranged from 0.0274 to 0.1956 overall and from 0.0143 to 0.1217 without Bombus. The corresponding residual ranges both included zero (Fig. 3, M4).

### The network comparison without *Bombus* was inconclusive

Cross-site distances for the same plant averaged 0.546 against a degree-preserving expectation of 0.655 (16.7% reduction across 19,618 comparisons). Within plants at a single site, the corresponding means were 0.487 and 0.619 (21.4% reduction across 4,390 records). The respective gains were 0.110 [0.041, 0.175] and 0.132 [0.062, 0.204]. Both persisted after excluding discovery-linked source groups (Fig. M4). The discovery analysis met its effect criterion only after correcting the trait definition (M13).

On unchanged networks, differences in the frequencies of pairs with zero, one or two *Bombus* species contributed 0.0662 [0.0244, 0.1085] of the total gain of 0.1091 on common support (60.7%). The within-class component was 0.0429 [−0.0052, 0.0869]. Rebuilding the networks without *Bombus* left 12,593 comparisons and a gain of 0.0253 [−0.0479, 0.1050], which failed the original effect criterion (M4).

In the reciprocal test, pairing the same plants reduced the probability of pairing a *Bombus* species with a non-*Bombus* species from 0.361 to 0.259 (28.4% reduction, Fig. M5). The unchanged-network decomposition and the reciprocal test use different comparisons (Fig. M6). Neither estimates the effect of an actual disappearance.

### Size gaps and complete loss under different disturbance scenarios

Under the independent-loss stress scenario, nearest surviving ITD gaps on 2,724 degree≥3 records averaged 0.363891 versus 0.466249 in the fixed-margin reference (gain 0.102358, about 22%). The nested genus-count reference was 0.367673. The registered allocation contrast F−Q = 0.098576 [0.052109, 0.146480], 96.3% of the absolute gap gain arithmetically; Q−O = 0.003782 [−0.005588, 0.013372]. Scale-normalized spacing did not pass its primary gate. Thus the smaller absolute gaps are compatible with narrower taxonomically organized trait rosters, not demonstrated exceptional spacing relative to roster breadth.

Holding marginal deletion at .50 but synchronizing loss within genus increased the complete-partner-loss probability to 29.3% compared with 15.8% under independent loss (Fig. 4), with excess 2.86 percentage points [1.35, 4.28] over the full fixed-margin synchronous reference. On the same degree≥3 support as the gap analysis the excess was 3.28 points [1.43, 5.02]; the nested reference fixes that risk by construction. A study-weighted 44.9% of these records showed both positive gap buffering and excess synchronous risk. However, the direct matched coupling test was not supported (−0.0046 [−0.1633, 0.1540]); we do not infer a general trade-off or causal linkage from two marginal results.

### How far did the size correspondence extend?

The cross-site gain for plant genera absent from discovery was 0.0925 [−0.0590, 0.2516]. Prediction in held-out surveys and an analysis combining size with hair length and density also gave uncertain improvements. The discovery comparison within calendar months failed both its sample and effect criteria (M13).

An exploratory comparison found 36.9% greater geometric mean ITD on bilateral than radial flowers. Genus means reproduced this difference. Floral symmetry did not clearly modify the *Bombus* matching advantage. Hummingbird bill lengths showed local clustering, but the corresponding genus test remains unestimated (M5, M8).

Joint morphology in the Zurich gardens showed a positive matching gain across 329 quartets. Adding mismatch predictors did not improve held-out reproductive predictions for the three estimable plant outcomes. Joint gains in the South African and Argentine comparisons differed in sign (+0.102 and −0.302), with the South African result concentrated in mouthpart length (M6–M7, M13 and Part R). No geographic contrast was tested.

In the resource comparisons, pairs selected by joint host use covered 2.29 percentage points fewer focal hosts locally than pairs selected by morphology. Their advantage was 6.04 points for shared hosts in eligible donor records, where the selected species were more frequently recorded and individually used more hosts. These comparisons used different denominators. Of 7,169 screened cases, 5,681 had no eligible donor (Part R, Fig. R9).

## Discussion

### The comparison plant determines how much identity matters

Across sites, bees visiting the same plant were closer in size than bees paired across plants. The more revealing result was what happened when the alternative plant changed. Exchanging two plants from different genera disrupted the correspondence much more than exchanging two congeners. On the bee side, much of the correspondence persisted when we reassigned body sizes within genera. The two comparisons describe complementary aspects of the same pattern. The first identifies which plants were most readily distinguished by their visitors. The second asks how finely we needed to resolve visitor size within the observed bee assemblage to recover that distinction.

The pooled estimate alone obscures the plant comparison. Almost every eligible quartet involved different genera, so the overall matching advantage largely describes a comparison across genera. The paired analysis changes the interpretation because it holds the focal plant and the two localities constant while varying the alternative. It also restricts the scope of inference. Only a small fraction of focal contexts contained both alternatives, and this requirement favours sites where several congeners were recorded together. The weaker difference under weighting by context count shows that an average survey and a context-rich survey can give quite different impressions of the magnitude. The congeneric interval still allows modest effects in either direction.

One possible explanation is that related plants offer similar access to rewards. If two congeners have similar floral openings or present pollen in similar positions, they may attract bees drawn from similar parts of the local size distribution. Congeners could also flower at similar times and encounter the same seasonal pool. Both explanations predict a small cost of exchanging congeners. The exploratory association of flower symmetry with bee size makes floral architecture a candidate, but the uncertain symmetry result for *Bombus* leaves that mechanism unresolved. A useful discriminating comparison would hold actual flowering overlap constant and ask whether differences in floral dimensions predict gain among congeners and across genera at the same sites.

### What the bee genus reference preserves

The within-genus exchange keeps a large-bodied genus wherever it was recorded. It also keeps the same bee species linked to the same plants throughout the network. What changes is which species receives which size within each genus. Recovering most of the gain under this exchange means that the observed organisation of links already carries considerable information about size at the genus level. The expectation is a conditional benchmark. Its ratio to the observed gain is neither a fraction of variance explained nor a measure of evolutionary constraint.

This distinction matters when few species can exchange different values. Only 38 of the 52 bee groups contained exchangeable variation. A genus represented by one species necessarily retains its size. Closely similar sizes within a diverse genus can also leave little scope for a large residual. Our data therefore allow fine-scale sorting among species even though the permutation test provided little evidence for an additional size signal. Both taxonomic comparisons use the same underlying observations. They do not estimate an interaction between plant genus and bee genus, or measure how much of the plant-side contrast is mediated by bee composition.

### Why *Bombus* matters even though the pairing survives its removal

Removing *Bombus* reduced the matching advantage more than removing any other single genus. Yet most of the reduction appeared before removing bumblebees from the retained visitor sets. Restricting comparisons to those still possible without them changed which sites, plants and surveys contributed, as well as their relative weights. This order of comparison attributes 90.7% of the decrease to that restriction. It describes the dependence of the estimate on the sample and cannot predict what would happen after a real decline.

Two comparisons without *Bombus* lead to different conclusions for a straightforward reason. The reciprocal comparison asks whether the observed plant pairing is closer than the exchanged pairing among four retained sets. The network comparison asks whether the distance for one plant is smaller than expected when links are rearranged subject to degree and shared-visitor constraints. After removal, the remaining sets still distinguished plant identities on average. Evidence for the second comparison was inconclusive. The two analyses also retained different observations, so their numerical difference cannot be attributed solely to the choice of reference.

### Similarity, vulnerability and resource use

A plant with several closely sized visitors can retain a nearby size after losing one species. If those visitors belong to a single genus, the same plant could lose them together under a shared disturbance. Part of the increase in complete loss under genus synchrony follows directly from imposing a common fate. The comparison with networks that retain degrees under the same synchrony assumption isolates a smaller excess of 2.86 percentage points. The direct test did not establish that plants with especially close size alternatives were also those with especially high excess risk. These scenarios show how the question changes when losses are correlated. They provide no estimate of actual synchrony in bee declines.

The resource comparisons change the direction of inference. We first asked which bee sizes recur on a plant. Asking which plants a bee can visit requires information about the identities of its hosts. In the distant records, bees selected for joint host use were more often recorded and had broader individual host lists. Both properties can raise collective coverage without any special complementarity between the two bees. The unsuccessful reproductive predictions in Zurich provide a further reason to distinguish matching from pollen delivery. Measuring which visitors deposit compatible pollen after changes in the local fauna would connect the pattern to plant performance.

### Scope of inference

Pooling over a year can associate a plant with a seasonal bee assemblage even when floral accessibility plays little role (Cantwell-Jones et al., 2025). The same-month comparison retained the direction but covered few source groups. The wider range after requiring at least two exclusive species per set shows how much information depends on sparse records. Equal species weighting also gives a rarely recorded bee the same influence as a frequent visitor within its set. Variation in sampling effort, local abundance and detection could affect both membership and eligibility. An absent link is an absence from the record.

The European analyses reuse one compilation, and the sensitivity analyses address different sources of variation separately. They support recurrent differences within these observations more directly than prediction in new surveys or plant genera. Genus membership is an observable grouping whose evolutionary depth may vary among lineages. Establishing whether the correspondence changes continuously with phylogenetic distance, or follows specific floral traits after accounting for ancestry, requires additional evidence.

Our results place the strongest signal at a particular comparison scale. A plant's visitors were most distinctive when the alternative plant belonged to another genus, and the overall matching advantage largely survived reassignment of sizes within bee genera. Which taxa replace one another on both sides of an interaction therefore matters for interpreting how much morphology persists as visitor species turn over.

## Data and code availability

The Data sources section lists the primary repositories, versions and accession identifiers, including EuPPollNet v1.3.0 and EuPollTrait v1.0. Supporting Information identifies additional datasets and analysis procedures. Anonymous access to the compiled code and derived evidence remains pending.

## References

Araujo, A. C., Hartley, B., & Brummit, N. (2026). Angiosperm functional traits extracted from botanical descriptions [Data set]. Natural History Museum. https://doi.org/10.5519/p3dm31kc

Cantwell-Jones, A., Larson, K., Ward, A., Bates, O. K., Cox, T., Gibbons, C., Richardson, R., Al-Hayali, A. M. R., Svedin, J., Aronsson, M., Brannlund, F., Tylianakis, J. M., Johansson, J., & Gill, R. J. (2023). Mapping trait versus species turnover reveals spatiotemporal variation in functional redundancy and network robustness in a plant-pollinator community. *Functional Ecology, 37(3)*, 748–762. https://doi.org/10.1111/1365-2435.14253

Cantwell-Jones, A., Everson, J., Bates, O. K., Al-Hayali, A. M. R., Allen, G., Berard, L., Caliebe, F., Egleston, S., Hudson, L., James, J. A. S., Jung, L., Kattan, M., Lejeune, R., Svedin, J., van Brakel, S., van Unen, M., Tylianakis, J. M., Larson, K., & Gill, R. J. (2025). Phenological turnover matters when making trait-based predictions of plant–pollinator interactions. *Functional Ecology, 39(9)*, 2509–2525. https://doi.org/10.1111/1365-2435.70113

Carstensen, D. W., Sabatino, M., Trøjelsgaard, K., & Morellato, L. P. C. (2014). Beta Diversity of Plant-Pollinator Networks and the Spatial Turnover of Pairwise Interactions. *PLoS ONE, 9(11)*, e112903. https://doi.org/10.1371/journal.pone.0112903

Carstensen, D. W., Sabatino, M., & Morellato, L. P. C. (2016). Modularity, pollination systems, and interaction turnover in plant-pollinator networks across space. *Ecology, 97(5)*, 1298–1306. https://doi.org/10.1890/15-0830.1

Correction to EuPPollNet: A European Database of Plant–Pollinator Networks. (2025). *Global Ecology and Biogeography, 34(5)*, e70054. https://doi.org/10.1111/geb.70054

Dalsgaard, B., Maruyama, P. K., Sonne, J., Hansen, K., Zanata, T. B., Abrahamczyk, S., Alarcón, R., Araujo, A. C., Araújo, F. P., Buzato, S., Chávez-González, E., Coelho, A. G., Cotton, P. A., Díaz-Valenzuela, R., Dufke, M. F., Enríquez, P. L., Martins Dias Filho, M., Fischer, E., Kohler, G., … Martín González, A. M. (2021). The influence of biogeographical and evolutionary histories on morphological trait-matching and resource specialization in mutualistic hummingbird–plant networks. *Functional Ecology, 35(5)*, 1120–1133. https://doi.org/10.1111/1365-2435.13784

de Bello, F., Lavergne, S., Meynard, C. N., Lepš, J., & Thuiller, W. (2010). The partitioning of diversity: showing Theseus a way out of the labyrinth. *Journal of Vegetation Science, 21(5)*, 992–1000. https://doi.org/10.1111/j.1654-1103.2010.01195.x

Elmqvist, T., Folke, C., Nyström, M., Peterson, G., Bengtsson, J., Walker, B., & Norberg, J. (2003). Response diversity, ecosystem change, and resilience. *Frontiers in Ecology and the Environment, 1(9)*, 488–494. https://doi.org/10.1890/1540-9295(2003)001%5B0488:RDECAR%5D2.0.CO;2

Fang, Q., & Huang, S.-Q. (2012). Relative Stability of Core Groups in Pollination Networks in a Biodiversity Hotspot over Four Years. *PLoS ONE, 7(3)*, e32663. https://doi.org/10.1371/journal.pone.0032663

Govaerts, R. (2026). World Checklist of Vascular Plants (WCVP) – v16 4th June 2026 [Data set]. Board of Trustees of the Royal Botanic Gardens, Kew. https://doi.org/10.34885/egs6-cp24

Grass, I., Berens, D. G., & Farwig, N. (2014). Natural habitat loss and exotic plants reduce the functional diversity of flower visitors in a heterogeneous subtropical landscape. *Functional Ecology, 28(5)*, 1117–1126. https://doi.org/10.1111/1365-2435.12285

Hiraiwa, M. K., & Ushimaru, A. (2024). Loss of functional diversity rather than species diversity of pollinators decreases community-wide trait matching and pollination function. *Functional Ecology, 38(5)*, 1296–1308. https://doi.org/10.1111/1365-2435.14527

Lanuza, J. B., Knight, T. M., Montes-Perez, N., Glenny, W., Acuña, P., Albrecht, M., Artamendi, M., Badenhausser, I., Bennett, J. M., Biella, P., Bommarco, R., Cappellari, A., Castro, S., Clough, Y., Colom, P., Costa, J., Cyrille, N., de Manincor, N., Dominguez-Lapido, P., … Bartomeus, I. (2025). EuPPollNet: A European Database of Plant-Pollinator Networks. *Global Ecology and Biogeography, 34(2)*, e70000. https://doi.org/10.1111/geb.70000

Leclercq, N., Marshall, L., Caruso, G., Schiel, K., Weekers, T., Carvalheiro, L. G., Dathe, H. H., Kuhlmann, M., Michez, D., Potts, S. G., Rasmont, P., Roberts, S. P. M., Smagghe, G., Vandamme, P., & Vereecken, N. J. (2023). European bee diversity: Taxonomic and phylogenetic patterns. *Journal of Biogeography, 50(7)*, 1244–1256. https://doi.org/10.1111/jbi.14614

Loreau, M., Mouquet, N., & Gonzalez, A. (2003). Biodiversity as spatial insurance in heterogeneous landscapes. *Proceedings of the National Academy of Sciences, 100(22)*, 12765–12770. https://doi.org/10.1073/pnas.2235465100

Miličić, M., Sentil, A., Ačanski, J., Bartholomée, O., Benrezkallah, J., Bogusch, P., Brau, T., Breuer, L., Carion, F., de Manincor, N., De Tandt, B., Devorsine, R., Dorchin, A., Đorđević, A., Dorio, L., Dormal, A., Duez, T., Fiordaliso, W., Flaminio, S., … Andrić, A. (2026). Trait Dataset for 3,000 European Wild Bee and Hoverfly Species. *Scientific Data, 13(1)*, 1260. https://doi.org/10.1038/s41597-026-07513-8

Mouquet, N., Mahaut, L., Thuiller, W., Auber, A., Casajus, N., Enquist, B. J., Gaüzère, P., Loiseau, N., Mouillot, D., Munoz, F., Villéger, S., & Violle, C. (2025). Spatial Insurance of Distinct Ecological Functions. *Ecology Letters, 28(11)*, e70266. https://doi.org/10.1111/ele.70266

Peralta, G., Vázquez, D. P., Chacoff, N. P., Lomáscolo, S. B., Perry, G. L. W., & Tylianakis, J. M. (2020). Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant–pollinator interactions. *Ecology Letters, 23(7)*, 1107–1116. https://doi.org/10.1111/ele.13510

Poisot, T., Canard, E., Mouillot, D., Mouquet, N., & Gravel, D. (2012). The dissimilarity of species interaction networks. *Ecology Letters, 15(12)*, 1353–1361. https://doi.org/10.1111/ele.12002

Reji Chacko, M., Moretti, M., & Frey, D. J. (2025). A comprehensive dataset on pollinator diversity, visitation rates, individual-based traits, and pollination success across four plant species in an urban garden experiment in Zurich, Switzerland. *Data in Brief, 62*, 112013. https://doi.org/10.1016/j.dib.2025.112013

Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz, J. (2014). A fast and unbiased procedure to randomize ecological binary matrices with fixed row and column totals. *Nature Communications, 5(1)*, 4114. https://doi.org/10.1038/ncomms5114

Székely, G. J., & Rizzo, M. L. (2013). Energy statistics: A class of statistics based on distances. *Journal of Statistical Planning and Inference, 143(8)*, 1249–1272. https://doi.org/10.1016/j.jspi.2013.03.018

Trøjelsgaard, K., Jordano, P., Carstensen, D. W., & Olesen, J. M. (2015). Geographical variation in mutualistic networks: similarity, turnover and partner fidelity. *Proceedings of the Royal Society B: Biological Sciences, 282(1802)*, 20142925. https://doi.org/10.1098/rspb.2014.2925

Vollstädt, M. G. R., Jensen, R. D., Maruyama, P. K., Schleuning, M., Araújo-Hoffmann, F. P., Sazima, M., Sonne, J., Schrøder, T. S. O., Møller-Stranges, F., Abrahamczyk, S., Ramírez-Burbano, M. B., de Vasconcelos, M. F., Tinoco, B. A., Maglianesi, M. A., Partida-Lara, R., Vázquez-Pérez, J. R., Enríquez, P. L., Rech, A. R., Coelho, A. G., … Dalsgaard, B. (2025). The role of insularity: Plants have few ornithophilous traits but are visited by morphologically more distinct hummingbirds in the Caribbean islands. *Functional Ecology, 39(7)*, 1678–1692. https://doi.org/10.1111/1365-2435.70068

Winfree, R., Reilly, J. R., Bartomeus, I., Cariveau, D. P., Williams, N. M., & Gibbs, J. (2018). Species turnover promotes the importance of bee diversity for crop pollination at regional scales. *Science, 359(6377)*, 791–793. https://doi.org/10.1126/science.aao2117

Yachi, S., & Loreau, M. (1999). Biodiversity and ecosystem productivity in a fluctuating environment: the insurance hypothesis. *Proceedings of the National Academy of Sciences, 96(4)*, 1463–1468. https://doi.org/10.1073/pnas.96.4.1463

## Data sources

The version-specific records below complement the article references and the NHM and WCVP dataset citations in the preceding reference list. The additional diagnostic sources are identified in Supporting Information, Parts M and R.

Chacoff, N. P., Vázquez, D. P., & Lomáscolo, S. B. (2020). Data from: Trait matching and phenological overlap increase the spatio-temporal stability and functionality of plant-pollinator interactions [Data set, version 5]. Dryad. https://doi.org/10.5061/dryad.8cz8w9gm1

Grass, I., Berens, D. G., & Farwig, N. (2015). Data from: Natural habitat loss and exotic plants reduce the functional diversity of flower visitors in a heterogeneous subtropical landscape [Data set, version 1]. Dryad. https://doi.org/10.5061/dryad.fb96h

Lanuza, J. B., Knight, T., Montes-Perez, N., Glenny, W., & Bartomeus, I. (2025). JoseBSL/EuPPollNet: EuPPollNet: A European database of plant-pollinator networks [Data set, v1.3.0]. Zenodo. https://doi.org/10.5281/zenodo.15183272

Leclercq, N., Marshall, L., Caruso, G., Schiel, K., Weekers, T., Carvalheiro, L. G., Dathe, H. H., Kuhlmann, M., Michez, D., Potts, S. G., Rasmont, P., Roberts, S. P. M., Smagghe, G., Vandamme, P., & Vereecken, N. (2023). Data from: European bee diversity: Taxonomic and phylogenetic patterns [Data set, version 4]. Dryad. https://doi.org/10.5061/dryad.5tb2rbp8n

Miličić, M., Sentil, A., Ačanski, J., Bartholomée, O., Benrezkallah, J., Bogusch, P., Brau, T., Breuer, L., Carion, F., de Manincor, N., De Tandt, B., Devorsine, R., Dorchin, A., Đorđević, A., Dorio, L., Dormal, A., Duez, T., Fiordaliso, W., Flaminio, S., … Andrić, A. (2025). Dataset for EuPollTrait - Trait Data for 3,000 European Wild Bee and Hoverfly Species [Data set, version 1.0]. Zenodo. https://doi.org/10.5281/zenodo.18032357

Reji Chacko, M., Moretti, M., & Frey, D. J. (2025). Comprehensive dataset of pollinator diversity and visitation rates with individual-based traits and pollination success across four urban garden plant species [Data set]. EnviDat. https://doi.org/10.16904/envidat.676

Vollstaedt, M., Jensen, R. D., Maruyama Mendonça, P. K., Schleuning, M., Araújo-Hoffmann, F. P. de, Sazima, M., Sonne, J., Schrøder, T. S. O., Møller-Stranges, F., Abrahamczyk, S., Ramírez-Burbano, M. B., de Vasconcelos, M. F., Tinoco, B., Maglianesi, M. A., Partida-Lara, R., Vázquez-Pérez, J. R., Enriquéz, P. L., Rech, R., Coelho, A. G., … Dalsgard, B. (2025). The role of insularity: plants have few ornithophilous traits but are visited by morphologically more distinct hummingbirds in the Caribbean islands [Data set, v2]. Zenodo. https://doi.org/10.5281/zenodo.16760450

Webber, C. (2023). Data from: Scale-dependent effects of landscape structure on pollinator traits, species interactions and pollination success [Data set]. Dryad. https://doi.org/10.5061/dryad.5qfttdz9q

## Figure legends

### Figure 1. Measuring the advantage of matching plant identities

(A) We compared visitors on the same plant species across two sites. (B) Exchanging plants at the second site changes only the pairing. Each label denotes a set of bee species after removing species shared across sites. (C) The difference between exchanged and recorded means gives the matching gain across 23,633 quartets. ITD is intertegular distance. Distances use the absolute difference between log₂ values.

### Figure 2. The matching advantage depends on the genus of the alternative plant

(A) Percentage reduction relative to exchanged distance for all pairs, 23,063 different-genus pairs and 570 congeneric pairs. (B) Each survey point compares the two kinds of alternatives for the same focal species, survey, year and site pair. Positive values favour the different-genus contrast. Lines from zero to survey points indicate magnitude. Only the pooled point in B has an interval. Intervals in A and for the pooled estimate in B are 95% source-group bootstrap intervals. The 909 contexts span 18 surveys and 12 source groups. Source survey identifiers are listed in M3.

### Figure 3. Bee genus composition and sensitivity to deletion

(A) Observed matching gain, exact expectation after exchanging size labels within bee genera and their difference. The residual bar is a crossed sensitivity range for source groups and plant genera. (B) Each point gives the gain after excluding one genus and reassessing eligibility. Points are ranked by gain. The dashed line shows the all-genus estimate. Different deletions retain different subsets of quartets.

### Figure 4. Morphological alternatives under hypothetical visitor loss

(A) Mean gap from one deleted bee to its nearest surviving visitor in 2,724 plant–site records with at least three species. The two network references fix species degrees, and one also fixes the number of visitors per genus for each plant. (B) Risk of complete loss across 4,390 records with at least two species. Independent loss depends only on species richness. The two genus-loss bars apply identical synchrony assumptions to randomised and observed links. Their difference is 2.86 percentage points before rounding. These are scenarios for recorded partners.
