# Is mean body-size conservation retained outside Bombus?

## Post-tail-result robustness design (frozen before new outcomes)

PR #87's strict general upper-versus-lower tail asymmetry failed (gain difference .055361, crossed interval [-.010802,.140118]; strict discovery -.039353). Preserve this failure. A separate question is whether the established mean ITD conservation depends on the widespread large-bodied Bombus genus.

Remove every Bombus species from the trait carrier table before forming the local binary bee subwebs. Retain the identical source pins, exact species/family match, female/worker ITD QC, original metadata scopes and minimum five plants/five visitors per local subweb. Replay original pre-removal carrier visit/species counts (validation 438950/501; discovery 45164/484). Rebuild each site network, degrees, overlap and 399 fixed-degree draws with original code/seed; the accepted null draw criterion uses the observed shared count and original minimum acceptance. No reuse of full-web expected distances after changing the network. No taxonomic alias guessing.

The sole primary endpoint is the validation mean cross-distance gain (null minus observed mean absolute log2 ITD between the two exclusive visitor sets, each nonempty). Use original pair/plant/year/study equal weights; DOI/ORCID-linked survey component x plant genus 9999 bootstrap, minimum 10 components/50 plants/20 genera/30 site pairs, lower interval and deletion minima positive. Report carrier loss, support, raw observed/null/gain. Separate discovery, strict both sides >=2, exclusion of discovery-linked components, and comparisons with neither focal site having a recognized Bombus record (whether trait linked or not) are descriptive. Tail endpoints from #87 are descriptive only; no new primary test of tail asymmetry or rescue. A supported non-Bombus gain demonstrates conditional morphological matching beyond inclusion of this genus, not that deleting Bombus causally preserves function. Because network eligibility, shared species and margins change, the new effect is not a paired causal difference from the full-web effect. Recorded absence is not actual absence. No pollen-transfer, multivariate functional-equivalence, island-specific or independent-replication claim. Archive aggregate outputs and all failures, no raw rows or personal identifiers. No thresholds changed after seeing outcomes.

## Execution
Workflow registered; no empirical outcome inspected yet.

## Completed empirical result (2026-11-30 JST)

Run [46274919183](https://github.com/zuizui0223/fd/actions/runs/46274919183), job 141383892017, head 81c18a8a4444d1783d175fc14302b9c4d0fdd384: success. Boundary run 46274919137 and synthetic tests passed. Original pre-removal carrier counts replayed exactly. Full aggregate recovered from completed job log; artifact 15315946031 reported digest sha256:1650b30ea68409a3e50a672dce957f158c51b96bd565fde67b2ddd05e853a677; ZIP bytes not independently checked. [Ledger](../results/20261128_external_euppollnet/eupolltrait_non_bombus_from_verified_job_log.json).

| Cohort | Comparisons | Groups | Plants | Observed | Null | Mean cross gain [crossed 95% interval] |
|---|---:|---:|---:|---:|---:|---:|
| Validation, primary | 12593 | 12 | 316 | .584596 | .609910 | .025314 [-.047939,.104960] |
| Validation, both exclusive >=2 | 3940 | 10 | 165 | .557585 | .610329 | .052744 [.011319,.098413] |
| Validation, neither focal site has a Bombus record | 8159 | 11 | 253 | .586190 | .618997 | .032807 [-.047590,.093482] |
| Validation, excluding discovery-linked components | 10205 | 10 | 272 | .588311 | .614164 | .025853 [-.067192,.124855] |
| Discovery, all sizes | 1017 | 9 | 148 | .581792 | .644123 | .062331 [-.037728,.136952] |
| Discovery, both exclusive >=2 | 285 | 8 | 60 | .606902 | .662551 | .055649 [-.043271,.157224] |

Primary sample gate passed; effect gate failed despite positive point estimate and leave-group range. Validation removed 39 linked Bombus species and 29,007 linked visit records; retained 462 species and 447 eligible sites (parent 633). The stricter descriptive validation subset has a positive interval and deletion checks, but does not rescue the primary failure. All non-Bombus tail asymmetry intervals span zero. The reconstituted web is different in support, degree, overlap and null from the full-web parent. A difference of separately estimated gains is NOT a causal Bombus contribution, nor evidence that other bees cannot retain morphological similarity. Do not claim the broad conservation result generalizes to all bee genera; preserve full-web positive result and descriptive strict subset. Next: exact Bombus-pair composition versus within-pair-type accounting on the unchanged full network and original null, with common-support audit. No raw rows transferred.
