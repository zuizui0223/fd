# Author-only reproducibility staging — v0.22.1

**Not for anonymous review or public redistribution.** The scientific baseline is `a4b25b15d6d106889c8f6cd89912d1a2efaea1cd`; the editorial baseline is `7505124896a48f3a7b2f2a699a84b48558f3b3e2` (PR #158). This staging pass preserves the single empirical manuscript and does not execute any biological analysis.

The plan covers all 109 neutral identifiers occurring in the combined SI. 47 point to historical same-repository files and 6 relative links were resolved uniquely against the retained ownership allowlist. The remaining identifiers are provenance-only references, including one cross-repository receipt and four execution links. The plan additionally includes 30 explicitly selected registered snapshot groups and ten core saved aggregate receipts with exact Git blob IDs and literal numeric field checks from a direct connector read. Total planned distinct (commit,path) pairs: 214. Of these, 190 are admitted by the editorial-baseline FD ownership allowlist; 24 historical pairs are withheld pending ownership/packaging review, including 24 file-backed identifier routes. Original references remain in the plan. Withholding is a packaging decision, not a rejection of a scientific finding. This is a bounded evidence staging set, not an exhaustive dependency closure.

## Build scope

The new workflow reads exact tracked text, code, YAML, vector and aggregate files using git show and verifies Git object hashes. It does not import or execute the original scripts. It records unavailable files without falling back to current paths, preserves original bytes and produces a checksum manifest and author-only ZIP. A file with an unavailable pin is not reproduced. The 12 numerical checks across ten receipts compare saved JSON fields, not recomputed biological estimates.

## Open release gates

- Establish actual execution-head versions, package/import dependencies and environment pins before claiming runnable reproducibility.
- Inspect every candidate derived file for identity, third-party source content, row-level information and redistribution rights. Resolve EuPollTrait, Zurich and all auxiliary source rights and precise licensing.
- Preserve the source DOI and attribution, and allow a reviewer to acquire permissible original data from the source repository; never put the author provenance map or this archive into double-anonymous review.
- Build a separately screened neutral release, provide anonymous access and test it with a reviewer-equivalent account. Do not invent an access URL. No author approval, journal submission or reviewer access is asserted.
