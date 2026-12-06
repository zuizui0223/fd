# Bird-genus-conditioned local bill dispersion
6 December 2026 — one bounded exploratory follow-up to the existing external hummingbird benchmark.

## Question and limits

Does the smaller-than-degree-reference bill-length dispersion among birds recorded on the same plant exceed the expectation obtained by exchanging bill lengths only among species in the same bird genus?

This is the local visitor-dispersion endpoint. It is not bill–corolla matching, the bee cross-site reciprocal four-set endpoint, a phylogenetic comparative model, effective pollination, compensatory replacement or a spatial insurance test. Its appropriate bee comparator is the already archived local ITD dispersion, whose descriptive genus residual is positive on the full validation sample but not robust to discovery-linked source exclusion. A significant bird result and a nonsignificant bee result do not establish a between-group difference.

The archived bee local residual uses study × plant-genus resampling and does not include the coherent global species-label permutation test planned here. Thus the same local endpoint does not imply identical archived inference. The [saved-result comparison](FD_LOCAL_BEE_HUMMINGBIRD_COMPARISON_20261206.md) makes this distinction explicit and supplies manuscript-ready supporting text.

This protocol is committed before the new bird-genus outcome is calculated. The original unconditioned result is already known, and the source and endpoint were selected in a sequential research program; no preregistration or independent replication claim is made.

## Frozen source and baseline

Base: FD commit 9df4a26a475a5e4be833bc6633346dd6242a894c.

Use only the four original Zenodo record 16760450 files through the existing source loader or the bounded same-record content-API recovery described below. Verify the publisher MD5 and the original SHA256 pins:

| File | SHA256 |
|---|---|
| 1_networks.zip | 18a7a5e42d0dfe0a32858bdd4569d7bb3b66b0567249f8ec51aa565584a55622 |
| hummingbirdTraits.csv | f9137be677f9496ca68c27b625ad310eda02da1ccb43aadba7107e674378ebdc |
| networkMetadata.csv | 80e4c572de8ddb6110dbb3789e956fe69d991f07d8d3142b9bef6dc4b3617359 |
| plantTraitsIntroduced.csv | 593c59de8e6a5bb365935fb3bb7fe0cf35fb8364e7a4b375fc91e4188d181991 |

Keep the original exact-name parser, original-source genus spelling, positive finite log2 bill-length carriers, network ordering, ≥5 plants and ≥5 carrier birds, ≥2 distinct bird partners per focal plant, source-reference/coordinate component map and exact plant-genus handling. No taxonomic synonym update or outcome-driven reassignment is permitted.

Reconstruct the same degree-reference draw bank once because the archived aggregate does not contain the pair coefficient vectors required for the new statistic. Use the existing Curveball routine, 399 draws, seed 20261128 and unchanged burn/thinning. Both network margins remain fixed. This is not a new source or rerun to select a better baseline. Verify the original 103 matrices, 70 contributing networks, 946 focal rows, 639 plants, 259 plant genera and 36 source components, with observed distance 0.49997333750918815, reference distance 0.5630496218091353 and gain 0.06307628429994723. A mismatch blocks interpretation.

## Single new conditional reference

The trait-permutation pool consists of all positive, exact measured bird carriers linked in the 103 original matrices before network-size exclusion. This matches the all-linked-species pool convention of the bee local analysis. The genus is the first token of the original normalized binomial; all birds belong to the same family stratum. Report pool and active sizes, genus sizes and within-genus log-length ranges as aggregate summaries.

For each focal row, represent its mean distinct-pair distance contrast as signed unordered-species-pair coefficients: the average coefficient in the fixed-degree draws minus its observed coefficient. Each row has zero diagonal and total signed mass zero. Retain the same equal-study, equal-year-within-study, equal-plant-within-year weights after averaging a plant across its sites.

Use the existing exact genus-label expectation:
- Between different genera: mean absolute log2 distance over all cross-genus species pairs.
- Within a genus: mean distance over distinct ordered species pairs, excluding self-pairs.
- Singletons cannot exchange labels.

Calculate the observed gain, the genus-label expected gain and their difference on exactly the same row and coefficient support. The ratio of expected to observed gain is descriptive arithmetic, not variance explained or causal contribution.

Use 999 coherent permutations, applying one mapping of bill-length labels within each genus to every appearance of a bird species throughout all networks. Report the plus-one two-sided permutation probability, exact expectation, Monte Carlo mean and permutation interval. No regional endpoint, trait bin, alternative score, threshold search or additional biological endpoint will be selected after the result.

## Support, uncertainty and decision

Preserve the original support requirements: ≥30 contributing networks, ≥10 source-reference/coordinate components, ≥50 plant species and ≥20 plant genera. Add the existing bee visitor-genus information requirements of ≥10 active movable bird genera and ≥30 active movable bird species. A movable genus contains at least two species and nonzero bill-length range. Record the fraction and analysis weight of focal rows sensitive to these permutations; potential membership in a movable genus is distinguished from empirically changing row contrasts.

For the residual, use the original component × plant-genus crossed bootstrap with 9,999 draws and its component/plant-genus deletion diagnostics. Archive all estimates, intervals and support failures. A positive conditional finding requires support, a positive residual, two-sided permutation P < .05, a positive crossed lower interval, and positive component and plant-genus deletion minima. Failure of any condition is reported; no relaxation follows. This decision concerns this source-specific local phenotype endpoint only.

The original finite-chain network reference is inherited. It is not a globally certified exact uniform sample of all fixed-margin networks. Bootstrap intervals condition on the trait and genus frame and are not a comparison between animals.

## Scientific interpretation

- Positive residual: local bird bill-length organization includes information beyond the original genus-label allocation under this reference.
- Residual not supported with adequate mobility: the additional local genus-conditioned signal is not established; neither absent trait function nor a purely phylogenetic mechanism follows.
- Inadequate support/mobility: the new conditional test is inconclusive.
- No result by itself licenses “birds are traits, bees are phylogeny,” an adaptation claim, or a measured replacement claim.

Dalsgaard et al. (2021, Functional Ecology, https://doi.org/10.1111/1365-2435.13784) already reported bill–corolla association after phylogenetic correction. That is a different endpoint and makes the present extension a conditional comparison rather than a first demonstration of phylogeny-independent hummingbird trait matching.

## Deliverables and stop rule

Commit only the new script, this protocol, workflow, ownership-manifest entries and the subsequent aggregate receipt/interpretation. Preserve the earlier biological results and manuscript. Source bytes and species-level rows are used transiently and are not added to the repository. Run the new endpoint once; technical repairs may not change its source, estimator, support or inference choices. If the original source is unavailable, preserve that fact without treating it as an ecological null.


## Verified execution status — 6 December 2026

[PR #142](https://github.com/zuizui0223/fd/pull/142) contains the reviewed implementation. The first [run 47644496802](https://github.com/zuizui0223/fd/actions/runs/47644496802), job 146066189817, passed source-ownership checks and the exact synthetic self-test, then failed with HTTP 504 in the original source `get(name)`. It failed before source preparation, the parent baseline replay, the genus-information census and any biological estimate. No result artifact was produced. The separate ownership run 47644496907 passed. The exact failing member was not logged, so it is not identified by inference. [Archived failure receipt](../results/20261206_external_hummingbird_visitor_genus/source_failure_verified_job_log.json).

The source loader and all integrity pins remain unchanged. Both the original record landing page and its official metadata API were also unavailable to the retrieval tool during this check. No new outcome has been estimated; the question of a bird-genus residual remains open. Reopen only with the original pinned files, without immediate repeated requests or a different biological source. These failures neither support nor refute taxonomic structuring.

## Corrected interpretation of the existing evidence

The motivation for this follow-up should distinguish three previous statistics:

| Previously verified statistic | Result | Interpretation |
|---|---|---|
| Bee cross-site reciprocal plant contrast | Raw gain 0.136224; visitor-genus expected 0.127285 (93.4% ratio); residual 0.008939, crossed interval -0.029378 to 0.044471, permutation P=.205 | Most of this signed contrast is reproduced by the visitor-genus reference; not variance explained, causal phylogenetic attribution or proof of zero residual. |
| Fixed-network bee Bombus composition decomposition | Total gain 0.109119; binary Bombus component 0.066223 (60.69% arithmetic share) | Bombus is a substantial component, not nearly the whole network's size structure. |
| Bee local partner-set dispersion | Raw gain 0.132339; genus expected 0.114098; residual 0.018241. Descriptive study × plant-genus interval 0.001270 to 0.035073, but -0.002681 to 0.035368 after discovery-linked component exclusion. | The local bee residual is not simply absent; its support is sensitive to the source exclusion. This is the appropriate endpoint comparison for the proposed bird check. |

The original hummingbird local result remains gain 0.063076 (component × plant-genus interval 0.023624 to 0.106529), an 11.20% lower bill-distance dispersion than its degree reference. It does not condition on bird genus and is not direct bill–corolla matching. The unexecuted new reference must not be presented as having confirmed or eliminated that effect.

Immutable existing sources: [bee reciprocal](https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261202_external_reciprocal_visitor_genus/reciprocal_visitor_genus_from_verified_job_log.json), [Bombus decomposition](https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261128_external_euppollnet/eupolltrait_bombus_composition_from_verified_job_log.json), [bee local](https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261128_external_euppollnet/eupolltrait_local_dispersion_verified.json), [bird local](https://github.com/zuizui0223/fd/blob/9df4a26a475a5e4be833bc6633346dd6242a894c/results/20261201_external_hummingbird/local_bill_from_verified_job_log.json).

### Automatic repeat and trigger correction

The receipt-only PR update automatically started run [47644854119](https://github.com/zuizui0223/fd/actions/runs/47644854119), job 146067316606, because GitHub evaluates the workflow path filter against the full PR difference, not only the latest commit. That attempt also passed the self-test and the 2,055-path ownership screen, then failed with the same HTTP 504 before source preparation or any biological estimate. It produced no artifact. Both attempts are preserved in the receipt; neither yielded a result to select between.

Commit [9489cea](https://github.com/zuizui0223/fd/commit/9489cea9d9c1ae59e61e7b1e3cc695b2c0d1a7d8) removed the automatic pull-request trigger and left manual dispatch only. The commit started only the ownership-boundary job. No further automatic source retry followed that correction. The statistical script, source pins, endpoint and support rules were unchanged.

## Bounded same-version source recovery — 6 December 2026

The author explicitly requested continuation after the source block. Before any new attempt, the original local-bill, v2-intake, migrated Stage165 and migrated joint-summary artifacts were checked against their fixed workflows and completed job logs. They contain aggregate JSON outputs only, and the repository tree contains none of the four original byte files. No recovery from those artifacts or a registered official mirror was available. Direct local requests to the same record's metadata API and the original bird-trait download URL also timed out before content was received. These were acquisition checks, not additional biological analyses.

The official [InvenioRDM published-record API documentation](https://github.com/inveniosoftware/docs-invenio-rdm/blob/1604859425db41092fe3163790c366dcf2b6c700/docs/reference/rest_api_drafts_records.md) specifies `GET /api/records/{id}/files/{filename}/content`. The new source-only helper uses that documented route on `https://zenodo.org`, with record **16760450** and the same four filenames fixed in code. It makes exactly one retrieval attempt per file, with a 45-second socket timeout and a 5 MB response bound. Standard HTTPS redirects are allowed and the final response URL is recorded; they do not change the pinned file identity. There is no retry, other record, manual URL fallback, alternative biological source, new taxonomy or source selection after inspecting outcomes.

Acceptance requires all three original identifiers: byte count, publisher MD5 and SHA256. The fixed byte counts are 101750 (`1_networks.zip`), 12974 (`hummingbirdTraits.csv`), 10314 (`networkMetadata.csv`) and 108910 (`plantTraitsIntroduced.csv`). A hash or size mismatch blocks the analysis. Downloaded bytes remain in a temporary directory only. The helper records each request and its outcome, including failures, in an aggregate acquisition receipt. No source rows are uploaded.

Only if all four original files pass does the unchanged conditional calculation run. The added `--source-dir` input option reads the recovered files through the same pinned verification again, checks the all-file recovery manifest, and otherwise leaves the calculation, random seeds, support gates, parent replay and inference untouched. The original loader remains the default for calls without that option. The receipt also records the actual acquisition URL so the alternate route is visible.

For this one attempt, the workflow permitted a push on the dedicated PR142 branch only when source-related paths changed **and** the head commit message was exactly `Run one pinned hummingbird source recovery [fd-hummingbird-source-recovery-20261206]`. It did not use a pull-request trigger. The workflow has now returned to manual-only; receipt and interpretation updates cannot launch it. Both acquisition failures and any biological result are retained. An acquisition failure leaves the genus-conditioned endpoint unestimated.

### Verified content-API acquisition outcome

The new [run 47648994488](https://github.com/zuizui0223/fd/actions/runs/47648994488), job **146080457341**, checked out commit **c226ad62711bc4875aff628ff25d6ffce1f8f3c1**. It passed the 2,056-path external-source boundary, the conditional-statistic self-test and the fail-closed recovery self-test. The content-API helper attempted the four fixed files once each from 12:23:52 to 12:26:54 UTC on 6 December 2026 (21:23:52–21:26:54 JST). **All four attempts ended in a read TimeoutError; zero files were verified.** No HTTP response status was received, so these errors are not relabelled as the earlier HTTP 504 failures.

The helper exited with code 2 and the analysis step was **skipped**. Source preparation, parent replay, the bird-genus information census, permutations and biological effect estimation did not run. Artifact **15987368079** contains the acquisition receipt only (1,103-byte ZIP; reported SHA256 `a15e00ed17d26cb0ed7e935122ede43c050c48d7169e0fcfaef3ab267c9f122c`). The complete receipt printed in the completed job log was reconciled with the job-step and artifact metadata APIs; the ZIP bytes were not independently downloaded.

The [content-API receipt](../results/20261206_external_hummingbird_visitor_genus/source_recovery_content_api_from_verified_job_log.json) preserves all four file-specific failures and the exact source pins. The earlier two failure records are unchanged. The new statistical result remains **unestimated**, rather than zero, nonsignificant or a failed biological-support gate. The verified input pathway is ready to resume when the original pinned bytes become available. No repeated automatic polling or alternative-source substitution is installed.

### Archived-result manuscript continuation

After the acquisition block, the original full and source-excluded bee local results and the unconditioned hummingbird benchmark were extracted from their saved aggregate receipts, without rerunning a successful analysis. The [comparison and Results/Discussion text](FD_LOCAL_BEE_HUMMINGBIRD_COMPARISON_20261206.md) and [full-precision table](../results/20261206_external_hummingbird_visitor_genus/local_bee_hummingbird_saved_aggregate_comparison.csv) retain all three panels, their distinct uncertainty levels, and the missing bird-genus quantities. They have now been integrated into the v0.18 manuscript in PR143 at commit 823920a93854bc563d8090fadd96fbe2436ac9f1, with Methods/Results/Discussion references and Supporting Information S14, Table S10A–C. The prior resource-portfolio results and figures are preserved. No new biological evidence is claimed for reformatting these values, and the hummingbird conditional endpoint remains unestimated.
