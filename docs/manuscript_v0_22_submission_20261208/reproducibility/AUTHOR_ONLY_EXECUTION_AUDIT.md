# Author-only execution dependency audit — FD v0.22.1

This is a bounded static audit, not an executable replication or a reviewer release. The scientific manuscript remains frozen at the existing reviewed source. Original run receipts and entrypoint code were inspected at their exact execution heads and at the retained science pin. All ten entrypoint Git blobs match.

The 214-file evidence archive is a receipt and document archive. A preliminary AST walk over its science-pin Python files found at least 14 missing local modules, listed in the JSON plan. Missing modules may themselves import more modules. The audit below follows actual historical repository imports without importing or running those modules.

| Analysis | Original run | Python | pandas | Entrypoint equality |
|---|---:|---|---|---|
| cross-site validation | 46120805115 | 3.11.18 | 3.1.1 | exact |
| local size dispersion | 46214743873 | 3.11.18 | 3.1.1 | exact |
| reciprocal plant identity | 46234075342 | 3.11.18 | 3.1.1 | exact |
| normalized CDF alignment | 46665138453 | 3.11.18 | 3.1.2 | exact |
| visitor genus reference | 46789670620 | 3.11.18 | 3.1.2 | exact |
| Bombus composition | 46280507633 | 3.11.18 | 3.1.1 | exact |
| genus-count reference | 46843712411 | 3.11.18 | 3.1.2 | exact |
| genus-synchronous loss | 46837811620 | 3.11.18 | 3.1.2 | exact |
| resource comparison | 47606118016 | 3.11.18 | 3.1.2 | exact |
| South African measured trait case | 46811070470 | 3.11.18 | 3.1.2 | exact |

All ten logs reported Ubuntu 26.04 and NumPy 2.4.6. The original pip installation messages are recorded as reported, not represented as a fully locked environment. The resource analysis additionally reported SciPy, PyProj, PyShp, Shapely and Biopython; the South African case reported xlrd.

## Audit output

The opening-only workflow uses git show and AST parsing to enumerate local script imports at each original execution head, compare their Git blobs to the retained science snapshot, and record whether the corresponding file and exact bytes are present in the 214-file author evidence plan. It lists unresolved local-name imports, dynamic-import syntax, repository-relative path literals, module ownership admission and the original workflow route. It writes metadata only. Historical code is not imported, executed or copied into a release. No external data are fetched.

Review all unadmitted paths and dynamic/file dependencies before proposing a separately screened executable package. Do not interpret matching code hashes as a successful model reproduction. Genuine anonymous access, source/software permissions, exact runtime environment, detailed proofreading and author approval remain open. Do not submit this author-only material to reviewers.
