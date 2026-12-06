# FD manuscript v0.18: repository integration and packaging audit

6 December 2026. Read-only review of repository definitions and existing aggregate-only rendering tools. No empirical analysis, GitHub workflow, source acquisition, commit, branch creation, PR update or other remote mutation was executed during this audit.

## Recommended integration

Create a distinct documentation branch, for example `docs/fd-ag-manuscript-v018-20261206`, from the exact PR127 receipt head `a0748e666fa0f554491307b54b5eee85b03e5abf`. Open its draft PR **against `analysis/external-resource-niche-remote-link-transfer-20261206`**, the PR127 head branch. Both the branch starting point and the PR target matter: a PR from this stack to `main` would expose the unmerged empirical changes in its three-dot diff and could trigger path-filtered empirical workflows. Keep later controls as pinned evidence references or explicitly reviewed aggregate snapshots in the manuscript package; they do not require importing the PR128–141 execution code or workflows.

The planned change scope is the new package under `docs/manuscript_v0_18_20261206/**`, any deliberate update to `docs/FD_ADAPTIVE_GAIN_GEOGRAPHIC_COMPLEMENTARITY_DRAFT_20261204.md`, and append-only bookkeeping in `config/external_db_ownership.json`. Do not change workflow definitions, empirical source scripts, archived result files at their canonical locations, ownership policy fields or the source guard. With this scope and stacked PR target, no audited empirical workflow matches. The existing nonempirical ownership and synthetic-test check can run normally. **No `[skip ci]` instruction is needed.**

## Exact refs and instructions checked

Complete recursive trees were returned without truncation for all three requested refs. There is no `AGENTS.md` anywhere in any of these trees. Session-level user instructions still apply.

| Snapshot | Exact commit | Tracked files | Workflow files |
|---|---|---:|---:|
| FD main | `f3f9661dc1c38a0ca8ad8031263c50a2de287b1e` | 151 | 17 |
| PR127 receipt/documentation head | `a0748e666fa0f554491307b54b5eee85b03e5abf` | 2,078 | 136 |
| PR141 latest stacked evidence head | `b609a24f2493d0f83829e608d7cc5670010f8de5` | 2,129 | 146 |

The tree and PR metadata establish that PR127 and PR141 are still open and unmerged. PR127's base is the PR126 geographic-coverage branch at `da9e89c25b61ac7231e334a5343eed965af017ef`; its head is the remote-link-transfer branch named above. PR141's head is `analysis/external-somerset-genus-supply-transfer-20261206`, based on the preceding available-resource-use intake branch. The manuscript-only branch does not need the later execution stack.

Sources: [PR127](https://github.com/zuizui0223/fd/pull/127), [PR141](https://github.com/zuizui0223/fd/pull/141), and the exact commit trees specified in the table. The locally saved `workflow_inventory.json` records all inspected workflow paths, Git blob IDs, source refs and complete top-level trigger blocks.

## Workflow audit

All common workflow files have identical blobs across the three refs. The union contains 146 unique workflow definitions. Their event inventory comprises 108 `pull_request`, 40 `push` and 137 `workflow_dispatch` declarations. There are no `pull_request_target`, `workflow_run`, scheduled or repository-dispatch triggers. Every push trigger specifies named branches; none matches the proposed new `docs/` branch.

All PR path filters were checked against the planned package prefix, the existing canonical integrated draft path and the ownership manifest path. Only `.github/workflows/external-db-boundary.yml` matches. It has an unrestricted `pull_request` trigger and runs the source guard, project installation, compile checks and pytest. The five test files use synthetic fixtures. The archived depth-algebra self-test generates 100 synthetic pairs and reads no empirical input. Thus this check is not a replay of the successful ecological analyses.

The specific successful PR125–127 analyses have the following triggers:

| Workflow | Automatic event / branch | Changed paths required |
|---|---|---|
| `external-resource-niche-portfolio-transfer.yml` | push to `analysis/external-resource-niche-portfolio-transfer-20261206` | Its own top-level empirical Python script or workflow YAML |
| `external-resource-niche-geographic-coverage.yml` | push to `analysis/external-resource-niche-geographic-coverage-20261206` | Its own top-level empirical Python script or workflow YAML |
| `external-resource-niche-remote-link-transfer.yml` | push to `analysis/external-resource-niche-remote-link-transfer-20261206` | Its own top-level empirical Python script or workflow YAML |

All three additionally permit manual dispatch. Do not dispatch them. A frozen copy of a script under `docs/manuscript_v0_18_20261206/source_fd/scripts/` is a different path and does not match these canonical script paths. This placement preserves archival provenance; it must not be used to obscure a newly activated empirical analysis.

Other manuscript and figure workflows target different named documents or canonical result directories. In particular, `integrated-geographic-complementarity-figures.yml` watches its two original rendering scripts and `results/20261203_regional_lineage_shock/integrated_figures/**`; package copies under `docs/` do not trigger it. The older bee manuscript bundle/editorial/review-package workflows watch the separate `EXTERNAL_BEE_INTEGRATED_MANUSCRIPT_20261201.md` family of documents, not the integrated FD–Adaptive-gain draft being revised.

Sources: exact [boundary workflow](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/.github/workflows/external-db-boundary.yml), [PR125 workflow](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/.github/workflows/external-resource-niche-portfolio-transfer.yml), [PR126 workflow](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/.github/workflows/external-resource-niche-geographic-coverage.yml), [PR127 workflow](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/.github/workflows/external-resource-niche-remote-link-transfer.yml), and [original figure workflow](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/.github/workflows/integrated-geographic-complementarity-figures.yml).

### Exact skip-CI handling

GitHub documents that `[skip ci]` in a pushed commit message, or in the HEAD commit message for a pull request, suppresses workflows triggered by `push` and `pull_request`. Putting it only in a PR title/body is not equivalent. It does not suppress other event types, and skipped required checks can remain Pending and prevent merging. A later commit without the instruction can trigger checks again.

For this revision, retain ordinary commit messages and let the existing ownership/synthetic-test gate run. A skip instruction would provide no empirical-replay protection beyond the correct branch/path separation, and must not conceal an ownership-manifest mismatch. No workflow or branch-protection change is warranted. Source: [GitHub, Skipping workflow runs](https://docs.github.com/en/actions/how-tos/manage-workflow-runs/skip-workflow-runs).

## Ownership manifest: required append-only update

The source guard is byte-identical at all three refs (Git blob `27e055ceddf4683ef439cde93076ccbd9bfe6451`). It computes the set of `git ls-files` paths and requires it to equal `set(manifest['allowed_paths'])` exactly. `allowed_paths` is a list of **individual literal paths**, not glob patterns or directory permissions. The existing list exactly equals each audited tree: 151, 2,078 and 2,129 unique entries respectively, with no missing or unexpected paths.

For the new package, append each concrete newly tracked file once to the PR127 manifest's `allowed_paths`. This includes the manuscript, Markdown captions and notes, manually synthesized diagrams, SVG/PDF/PNG exports, aggregate CSV/JSON inputs, provenance snapshots, rendering/document scripts and any retained audit files. An entry for the containing directory or `/**` would not admit its files and would itself appear as a missing tracked path. Do not copy the whole PR141 manifest onto PR127: its later allowed paths are absent from the PR127 tree and would fail equality. Do not alter existing contract, policy, scope, source pin, historical review or marker fields.

The PR127 and PR141 contract is `fd_source_first_20261128`. Verified external-only biological ancestry belongs to FD; direct or transitive dependence on project GBIF flora or integrated project traits belongs to island, and unknown ancestry stays quarantined. Its scope limit explicitly states that archival scripts are not activated workflows, that protected raw rows or credentials are not copied, and that the path/marker guard is not a substitute for source-ancestry review. Append-only allowlist bookkeeping is compatible with these existing rules; broadening or weakening them is unnecessary.

The guard's marker scan covers top-level `scripts/`, `src/` and `.github/workflows/`, excluding the guard itself. I independently searched the package renderers, the three copied PR125–127 empirical scripts and the native-plant aggregate receipt with the same marker expression: no matches. The empirical copies import other analysis modules not included in the source snapshot and can download original records if executed in a full analysis environment. They should remain explicitly labelled **provenance only**, absent from runnable package instructions. None is imported by the package's figure or document builders.

The Figure 2 native-plant context uses the pinned NHM/WCVP aggregate, whose prior integrated source audit records original-source identity, catalogue versions and attribution. It is not an activation of the bulk quarantined Adaptive-gain archive, and it contains aggregate counts and estimates rather than raw taxon-location rows. The manuscript's retained source-credit and raw-redistribution limits should remain. Newly added follow-up receipts require their own source pins; merely appending a path is not a scientific ancestry certification.

Sources: exact [source guard](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/scripts/check_external_source_boundary.py), [PR127 ownership manifest](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/config/external_db_ownership.json), [prior integrated source audit](https://github.com/zuizui0223/fd/blob/a0748e666fa0f554491307b54b5eee85b03e5abf/docs/FD_ADAPTIVE_GAIN_SOURCE_AUDIT_20261204.md), and the package's `source_ag/pair_covariance_verified_job_log.json`.

## Packaging and relocation hazards

The rendering/document scripts consistently derive the package root with `Path(__file__).resolve().parents[1]`. They can therefore live under `docs/manuscript_v0_18_20261206/tools/` without introducing repository-root assumptions, provided the package inputs retain their relative layout. None needs an absolute `/workspace/` path. The relevant hazards are version labels, source completeness and generated manifests rather than relocation itself.

| Tool / material | Required input or behaviour | Action for the v0.18 package |
|---|---|---|
| `render_context_figures.py` | Reads `data/geographic_context_source.json`; writes `figures/` and context provenance | Preserve this exact aggregate source and its hash; no empirical source acquisition |
| `render_resource_niche_figures.py` | Default source root `source_fd/`; reads three saved receipts under `results/20261203_regional_lineage_shock/`; checks exact Git blob identities | Preserve those three receipt bytes and original PR125–127 pins; versioning the manuscript does not change analysis provenance |
| `assemble_figures.py` | Expects new individual PDFs plus historical `source_fd/.../integrated_figures/fig3_diagnostics.svg`, `fig4_host_covariance.svg`, and `README.md`; reads both caption files | Change its hardcoded `v0_17` PDF output names and `v0.17` caption title. Ensure `figures/` and `audit/` exist. It retains only original figures 3/4 as S3/S4; original numerical content must remain unchanged |
| `build_supporting_material.py` | Reads the original v0.16 draft and the three saved receipts; assembles inherited sections and tables | Update hardcoded v0.17 input/output names and intended current-version prose. Preserve the v0.16 baseline and PR127 source pin. Integrate later control text into the builder if rebuilding would otherwise overwrite the v0.18 additions |
| Patch generated by the supporting builder | Targets the existing canonical path `docs/FD_ADAPTIVE_GAIN_GEOGRAPHIC_COMPLEMENTARITY_DRAFT_20261204.md` | Decide whether that canonical file is deliberately replaced. Do not apply this old-target patch to the new package path or treat it as the complete repository diff. Generate a new exact diff for the intended change scope |
| `build_docx.py` | Default input is v0.17; Word core-properties subject also says v0.17 | Supply explicit v0.18 input/output and update the subject. Its title is also fixed; update if the manuscript title changes |
| Frozen analysis scripts under `source_fd/scripts/` | Incomplete empirical dependency snapshot; not used for rendering | Keep as source provenance or omit from runnable instructions. Do not claim they form a self-contained empirical replay pipeline |
| `package_manifest.json` and export/QA reports | Contain exact file hashes, names and validation state | Rebuild hashes after final edits/exports. Do not carry stale v0.17 QA success forward as proof of a changed v0.18 export |

Retain `source_fd`, `source_ag`, `data`, `figures`, `audit`, `context_figure_captions.md` and the relevant manuscript/caption files as a coherent package. The old source Markdown can retain its historical links because it is an untouched snapshot; the new manuscript, captions, README and evidence ledger should use working package-relative links or exact pinned upstream URLs.

The top-level project dependencies do not supply the full publication toolchain. List package rendering requirements explicitly: Matplotlib and NumPy for figures; PyMuPDF (`fitz`) and `pypdf` for SVG/PDF assembly; `python-docx` for editable Word export. A PDF export through LibreOffice is a separate environment-dependent document-rendering step. These tools regenerate presentation artifacts from saved aggregates, not empirical estimates. Install instructions should distinguish them from the research pipeline.

## Final review conditions

Before creating the draft PR, inspect the actual changed-path list against the approved scope, check exact allowlist equality after staging all intended files, and confirm the source guard/workflows are byte-unchanged. Verify the final base/head refs and that the PR diff contains the documentation package and the narrow ownership-manifest append only, plus any expressly intended canonical draft edit. Verify links, versioned filenames and package hashes after exports. The existing source guard and synthetic tests can then provide ordinary CI feedback; their successful status should be reported only after observed completion.

The audit establishes trigger exclusion for the specified refs and proposed change scope. Retargeting the PR to another base, editing a watched canonical path, or adding a later execution workflow changes that assessment and requires a fresh trigger check. No empirical rerun is required to make this documentation revision reviewable.
