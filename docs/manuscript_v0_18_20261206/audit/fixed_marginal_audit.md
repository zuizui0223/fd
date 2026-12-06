# FD PR130–131 fixed-marginal evidence audit for v0.18

Read-only audit of original documents, committed aggregate receipts and static code at pinned commits. No biological code, analysis, synthetic test, refit, resampling, rendering or GitHub workflow was executed. No external mutation.

## Decision for the main claim

Keep PR125–127's context-dependent ranking of recorded resource coverage as a descriptive finding. Add the combination-specific PR130 contrast as a re-expression of the same PR127 records, then use PR131 as a restrictive, distinct-cohort diagnostic. PR131 supplies a very small positive remote increment under fixed individual overlap and record patterns, but does not establish a robust context interaction or general combination-specific superiority. The more restrictive donor-degree condition is compatible with no remote advantage, and the strict fixed-hit conditions cannot be estimated under the unchanged support gate.

The donor-degree comparison changes retained strata, units, anchors and their normalized weights. It therefore cannot be presented as numerical causal attenuation of a single fixed target population. It conditions on an element of recorded resource use, which can reflect ecological breadth and recording intensity. It neither identifies degree as the cause of the PR127 advantage nor demonstrates that biological complementarity is absent.

## Pinned sources and verification

- PR130 head: `aa08e560b6034cf4949844956180a4cfaddec470`.
- PR131 head: `45c1999b209fef681212ffe52355c92b0516e606`.
- PR131 successful run47631551661, job146025035592, analysis head `35928b88f5ed4937e80ecb4fcf9cbd7ac5e373c8`. Live API confirms completed/success/attempt1.
- PR130 aggregate blob: `acef3589c9b9093c04d508d907ec31846ef1784a`.
- PR131 aggregate blob: `ea4c57e8bb820b76ecdf561ee6cb240861318a02`.
- PR131 design blob: `87f921f007c46033df6d99d4461f53dc3b4a2486`.
- PR131 script blob: `c9218523f79bda155d70f8efc966bfb67abd8844`.
- Ten fetched files saved under `followup_sources/131/pr{number}/`, keeping repository-relative paths. `followup_sources/131/source_manifest.json` contains exact local SHA256, Git blob, commit and source URL.
- Exact byte verification passed for all ten. A connector-added terminal newline was removed only where removal produced the expected original Git blob; no substantive source text was edited.
- PR130 stored contrasts and focal-group/block deletion ranges match the original PR127 receipt exactly for all eight panels and both joint-versus-individual and joint-versus-morphology contrasts.
- `followup_sources/131/fixed_marginal_panel_extract.csv` preserves all12 PR131 configurations, including four support failures, and exact raw contrasts/ranges for supported configurations.
- Artifact ZIP digests are reported in receipts, not independently re-downloaded.

## PR130: combination-specific contrast in existing PR127 records

Joint-union selection versus individual repertoire selection (mean Sørensen in PR127), two candidates and original matching unchanged. Primary focal coverage contrast −1.57095948pp; remote coverage +2.25746476pp. Every one of the eight remote point contrasts and their recorded deletion ranges is positive, while every focal point contrast is negative. This is the same PR127 dataset and denominator mismatch (F vs U), not an additional experiment or matched scale test.

| Scope | Family count fixed | Weight | Focal pp | Remote pp | Focal-group deletion of remote pp | Focal-block deletion of remote pp |
|---|---|---|---:|---:|---|---|
| validation | false | E | -1.57096 | 2.25746 | 1.88989 to 2.59137 | 1.28276 to 2.47603 |
| validation | false | I | -1.92378 | 3.52752 | 2.95008 to 3.94621 | 2.35595 to 3.82730 |
| validation | true | E | -0.52290 | 1.82814 | 1.40236 to 2.35338 | 1.24098 to 2.38379 |
| validation | true | I | -0.76719 | 2.85555 | 2.30954 to 3.53146 | 2.10638 to 3.35721 |
| strict | false | E | -1.14028 | 1.47120 | 1.07084 to 1.94102 | 0.34673 to 1.95837 |
| strict | false | I | -1.36207 | 2.38401 | 1.87087 to 2.90618 | 1.14203 to 2.88271 |
| strict | true | E | -0.51003 | 1.77911 | 1.38809 to 2.05758 | 1.25777 to 1.96457 |
| strict | true | I | -0.62196 | 2.52498 | 2.08557 to 2.87635 | 1.86380 to 2.74682 |

Primary pooled occurrence term +1.65495787pp; pooled conditional-coverage term +0.60250689pp. Their sum is the +2.25746476pp remote contrast before rounding. These are arithmetic product-difference terms, not mediation or causal separation. The conditional ratio difference is +0.84972695pp and is not the weighted contribution +0.60250689pp. Keep the terms distinct.

## PR131: design is different from PR127

- Same original EuPPollNet compilation, but all validated bees rather than the measured-trait cohort. No EuPollTrait, Leclercq geographic source, or measured morphology enters this diagnostic.
- Source frame:439009 validated linked rows,512 bee species,821 plant identities,15 provenance groups,634 eligible webs,17 blocks.
- Spatial blocks are500km in EPSG:6933, a different construction from PR127's external occurrence grid.
- Three rules: uniform, individual, joint. The individual score is now the SUM of directional training hit fractions `(|T∩T_a|+|T∩T_b|)/|T|`, not PR127's mean Sørensen score. Joint score is `|T∩(T_a∪T_b)|/|T|`.
- Both focal and remote resource coverage use the SAME opportunity set U = focal anchor plants intersect donor recorded plants. This fixes the F-versus-U denominator mismatch within this diagnostic.
- Donors are different provenance components/nonadjacent blocks with the anchor unrecorded and >=2 shared plant identities. Up to3 donor groups and4 webs per group selected deterministically before candidate outcomes.
- At most24 candidates, deterministic hash selection from eligible focal roster; >=3 candidates before pairs. Two candidates per portfolio; candidate pairs must be recorded in at least one selected donor web. This is retrospective conditioning on donor records.
- Host-bank training excludes both focal and donor components; strict also removes discovery-linked components from all roles. Species need >=2 remaining training components and>=3 host labels.
- Every condition fixes each candidate's focal degree and complete binary donor-record vector, matched as sorted candidate tuples; the recorded-any contrast is exactly zero.
- `fixed_hits` additionally fixes each candidate's training overlap count with the anchor. Individual and uniform selections are then identical by construction, because the sum objective is exactly tied within strata. A joint-versus-uniform result is the same comparison here, not independent corroboration.
- `fixed_hits_remote_degree` further fixes each candidate's complete per-donor-web degree vector (total distinct donor host labels, not merely hits to U). It changes the admissible comparison population.
- Both-role provenance deletion removes a component's focal AND donor evaluation roles, unlike PR127's focal-only deletion. Training banks and scores are not refitted. These remain sensitivity ranges, not confidence intervals.

## All12 PR131 configurations

E=equal-anchor weighting; I=inverse anchor recurrence. Effects are joint minus individual (and equal to joint minus uniform only in the fixed-hit conditions). Context contrast = remote-minus-focal difference between rules, using shared U on both sides.

| Scope | Condition | Weight | Status | Focal / donor webs | Anchors | Focal blocks | Local pp | Remote pp | Paired context pp | Training union pp |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|
| validation | roster | E | descriptive | 508 / 534 | 132 | 16 | -0.24861 | 0.02359 | 0.27220 | 0.37638 |
| validation | roster | I | descriptive | 508 / 534 | 132 | 16 | -0.20901 | 0.00471 | 0.21373 | 0.50185 |
| validation | fixed_hits | E | descriptive | 334 / 483 | 131 | 14 | -0.02447 | 0.08237 | 0.10684 | 0.63713 |
| validation | fixed_hits | I | descriptive | 334 / 483 | 131 | 14 | 0.03653 | 0.09815 | 0.06162 | 0.74583 |
| validation | fixed_hits_remote_degree | E | descriptive | 327 / 483 | 130 | 14 | 0.21008 | -0.00748 | -0.21757 | 0.65869 |
| validation | fixed_hits_remote_degree | I | descriptive | 327 / 483 | 130 | 14 | 0.27379 | -0.00806 | -0.28185 | 0.76607 |
| strict | roster | E | descriptive | 380 / 415 | 116 | 15 | -0.34989 | -0.46091 | -0.11102 | 0.37792 |
| strict | roster | I | descriptive | 380 / 415 | 116 | 15 | -0.26526 | -0.46636 | -0.20110 | 0.51190 |
| strict | fixed_hits | E | insufficient_support | 254 / 385 | 112 | 11 | not estimated | not estimated | not estimated | not estimated |
| strict | fixed_hits | I | insufficient_support | 254 / 385 | 112 | 11 | not estimated | not estimated | not estimated | not estimated |
| strict | fixed_hits_remote_degree | E | insufficient_support | 247 / 383 | 112 | 11 | not estimated | not estimated | not estimated | not estimated |
| strict | fixed_hits_remote_degree | I | insufficient_support | 247 / 383 | 112 | 11 | not estimated | not estimated | not estimated | not estimated |

### Primary fixed-hit diagnostic: a small positive remote increment

Support334 focal/483 donor webs,131 anchors/26 genera,13/14 focal/donor groups,14/16 focal/donor blocks,1301 web-anchor units,2260 anchor-donor units,25626 strata and58964 candidate rows. These units are not independent replicates.

Primary remote coverage23.32066381% individual/uniform versus23.40303536% joint, difference+0.08237155pp. Recurrence-weighted23.52778157% versus23.62592816%, difference+0.09814659pp. Informative-selection weights .51223390/.44347870 exceed the fixed.10 gate.

| Weight | Remote pp | Both-role provenance range pp | Focal-block range pp | Paired context pp | Context provenance range pp | Context block range pp |
|---|---:|---|---|---:|---|---|
| E | 0.08237155 | 0.01252 to 0.11818 | 0.00198 to 0.12297 | 0.10684160 | -0.18657 to 0.28453 | -0.00793 to 0.24624 |
| I | 0.09814659 | 0.02906 to 0.13154 | 0.01696 to 0.13830 | 0.06161931 | -0.29723 to 0.29635 | -0.05129 to 0.21681 |

Although the remote increment retains positive deletion ranges, the paired common-resource context contrast crosses zero for both deletion schemes and both weights. Local point effects also change sign with weighting. Do not promote the tiny positive remote difference to a robust local-versus-remote interaction.

### Additional exact donor-degree conditioning

Support changes to327 focal/483 donor webs,130 anchors,1276 web-anchor units,2212 anchor-donor units,23353 strata and53529 candidate rows (13/14 groups;14/16 blocks). The remote individual/uniform baseline also changes (equal-weight21.1484% rather than23.3207%), so estimates are not a within-identical-population adjustment.

| Weight | Remote pp | Both-role provenance range pp | Focal-block range pp | Paired context pp | Context provenance range pp | Context block range pp |
|---|---:|---|---|---:|---|---|
| E | -0.00748294 | -0.01593 to 0.00507 | -0.01877 to 0.00029 | -0.21756762 | -0.38602 to 0.03305 | -0.43175 to -0.04113 |
| I | -0.00805722 | -0.01513 to 0.00382 | -0.01987 to 0.00177 | -0.28184780 | -0.53688 to 0.02212 | -0.49302 to -0.11377 |

Training-union increments remain positive (+0.65868802/+0.76606513pp), while remote point contrasts are near zero/slightly negative. Both remote deletion ranges cross zero for each weighting. The paired context contrast is negative; its provenance range crosses zero, while its focal-block range is wholly negative. Do not summarize EVERY context sensitivity as crossing zero; report the full mixed pattern.

### Roster-only and strict results must remain visible

- Roster-only validation: remote+0.02359446/+0.00471327pp; both deletion schemes cross zero. Equal-weight context+0.27220118pp has positive ranges, but inverse-recurrence context+0.21372750pp crosses zero under both schemes; this is not weighting-robust context support.
- Roster-only strict: remote−0.46090654/−0.46636203pp; both deletion schemes wholly negative. This negative control is necessary to avoid foregrounding only the small positive primary.
- Strict fixed-hit conditions:254/385 webs,112 anchors,11 focal blocks. Strict fixed-hit plus donor-degree conditions:247/383 webs,112 anchors,11 focal blocks. Both weighting variants fail the unchanged >=12-focal-block gate. Their JSON objects contain only status/support; no means, contrasts, or deletion estimates. Display as 'not estimated—11 focal blocks; minimum12', never zero or nonsignificant.
- In total PR131 has12 configurations:8 supported,4 support failures. Eight supported configurations are not eight independent replications.

## Required wording for v0.18

### Suggested Results paragraph

In a distinct all-bee diagnostic using the same resource set on the focal and donor sides, we matched focal degree, complete donor-record vectors and individual training overlap with the anchor. Joint portfolio selection increased recorded remote coverage by 0.0824 percentage points under equal-anchor weighting (23.3207% versus23.4030%) and by0.0981 points under inverse-recurrence weighting. Both-role provenance and focal-block deletion ranges remained positive. However, the paired difference between focal and remote contrasts was not stable to either deletion scheme. When complete donor-degree vectors were additionally matched, the comparison retained327 rather than334 focal webs and130 rather than131 anchors; remote differences were−0.0075 and−0.0081 points, with deletion ranges spanning zero. The stricter discovery-excluded fixed-hit configurations lacked the required spatial support (11 focal blocks; minimum12) and yielded no effect estimate. Roster-only comparisons were near zero in validation and negative after discovery-group exclusion.

### Suggested Discussion paragraph

The small fixed-hit increment shows that jointly chosen recorded repertoires can differ from equally individually overlapping candidates under a particular retrospective conditioning set. Its sensitivity to donor-degree conditioning and the lack of a stable paired context contrast limit a general interpretation of combination-specific transfer. The donor-degree restriction also changes the retained comparison population and can condition on real resource breadth as well as recording intensity; it therefore does not identify the cause of the earlier remote advantage. Because the all-bee frame, individual score and geographic construction differ from those of the measured-trait analysis, this diagnostic is neither an exact replay nor an independent replication of PR127. The evidence supports a descriptive context-dependent ranking of recorded resource-use redundancy while leaving effective pollination, loss responses and functional compensation unmeasured.

### Figure / SI decisions

- Keep existing PR125–127 main figures as the descriptive result; do not overwrite the original +6.04pp result with the PR131 numbers.
- Add PR130 joint-versus-individual contrast to existing comparator reporting and state 'same PR127 observations'.
- Include PR131 as a main-text limiting control and a separate SI table/figure with ALL12 configurations; use gaps/status labels for the4 support failures.
- Plot remote and paired-context outcomes separately; mark both-role component vs focal-block deletions explicitly and distinguish them from PR127's focal-only ranges.
- Never connect PR127→PR131 estimates as an attenuation trajectory or calculate a percentage explained; the cohort, score, spatial construction and selection frame differ.
- Do not combine donor-degree condition strata into the earlier three-by-two-by-two format; PR131 has2 scopes ×3 condition sets ×2 weights, not PR127's family-count factor.
- Use approximation signs where independently rounded arithmetic terms are presented. No inferential CI or p-value is supplied.

## Blocked original-cohort diagnostics: PR128,129,138

| PR | Intended result | Saved observed status | Manuscript status |
|---|---|---|---|
|128|Original PR127 cohort, exact remote candidate record patterns / breadth controls|Initial runs47625943333 failed at source retrieval; repaired47630034694/job146020214324 also failed HTTP504 before biological estimates|Not estimated; source blocked; not a biological null|
|129|Original PR127 cohort, identical resource U and fixed-degree-label reference|Initial47626429167 failed a synthetic floating-point equality; repaired47630048679/job146020260384 passed synthetic checks then failed HTTP504 before effects|Not estimated; source blocked; not a biological null|
|138|Bounded exact-source recovery for the unchanged128/129 scripts|47640436050/job146053345960: one official direct-content request timed out before archive validation; biological steps skipped; overall failure|Source-recovery failure only; no matched-cohort result|

PR128 and129 original docs describe initial failures/repairs; the later repaired-run blockage is explicitly recorded in the PR130 synthesis. PR138 design and source receipt agree on `verified_source_blockage_no_biological_effect` / `source_transport_blocked` / `TimeoutError`. Receipt blob `441c9d70dccebcb764e45d114495b302d712d188`; no original bytes retrieved. PR131 is not a replacement result for these original-cohort controls. No new source attempt or alternative source was made in this audit.

## Source links

- PR130 synthesis: https://github.com/zuizui0223/fd/blob/aa08e560b6034cf4949844956180a4cfaddec470/docs/FD_RESOURCE_NICHE_VERIFIED_SYNTHESIS_20261206.md
- PR130 receipt: https://github.com/zuizui0223/fd/blob/aa08e560b6034cf4949844956180a4cfaddec470/results/20261203_regional_lineage_shock/resource_niche_verified_synthesis_20261206.json
- PR131 design: https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/docs/EXTERNAL_HOST_PORTFOLIO_FIXED_MARGINALS_20261206.md
- PR131 receipt: https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json
- PR131 code definitions: https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/scripts/external_host_portfolio_fixed_marginals.py#L74-L122
- PR131 support/deletion definitions: https://github.com/zuizui0223/fd/blob/45c1999b209fef681212ffe52355c92b0516e606/scripts/external_host_portfolio_fixed_marginals.py#L165-L219
- PR138 recovery status: https://github.com/zuizui0223/fd/blob/d0a32ae2d6b4c65203e92ee4ff20eb96b588868f/docs/EXTERNAL_RESOURCE_NICHE_EXACT_SOURCE_RECOVERY_20261206.md

