# Bidirectional joint-trait conservation under geographic partner turnover

**Status: exploratory protocol / execution, not a result or manuscript claim.**
One common original global flower–bee interaction source, one graph cohort,
both directions. This is a source-first FD extension of the earlier AG
global source replay and FD matched-visitor comparisons, not independent
replication of evidence using the same sources.

## Sources and carrier restriction

- Noori et al. curated GloBI original CSV, Zenodo 18303036:
  SHA256 `d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0`;
  expected 981,982 rows. Only direct flower visitation/pollination labels,
  valid geographic coordinates, binomial plant and bee names, concordant
  bee family, nonempty source label. Keep distinct grid/species/source/DOI
  records, then unique edges per graph. No native-only restriction.
- NHM plant-traits publisher commit
  `4843c22bb2fc91018d9828dcddebf067c83b1097`, combined.csv Git blob
  `e1cfd2d5c518c2061ec91d1a9e8b64fc7ca69389`. Maximum corolla tube length
  from positive ordered min/max in cm and one unique lexical flower hue;
  explicit radial/bilateral symmetry is a separate complete-case sensitivity.
  Reject conflicting complete records, no imputation. Hue is not spectral
  reflectance or a pollinator perception measurement.
- EuPollTrait: reuse FD's active pinned source readers
  external_eupolltrait_size_turnover, external_eupolltrait_size_qc_family,
  external_eupolltrait_multivariate. The pinned 368-species complete
  adult female/worker ITD, hair length and hair density panel must replay.
  EuPollTrait has European emphasis; its overlap is not globally representative.
- Plant V.PhyloMaker2 GBOTB.extended.TPL member SHA256
  `9ac19e04d6016c9e7ee8758524996f40a089271b2fd34371a5dbd607b5dbf2a3`;
  bee external chronogram Zenodo 20525240 (FD bee-host phylogeny reader),
  tree member SHA256
  `7bd21fe796209e9108baf989ff3bc9f05d127aa64e67bbf8255ade93b0c74525`.
  Match unique exact tips and bee family; no grafting or missing-tip imputation.
  Existing active source loaders can reuse external-source retrieval helpers,
  not imported historical analysis outputs. No project-specific biological data.
  A source/reader failure is an incomplete run, not biological evidence.

## Estimands and diagnostics fixed before seeing outcomes

1. Restrict every edge to complete phenotypes on **both** sides. For 500 km
   equal-area EPSG:6933 cells (1,000 km sensitivity), keep graphs with at
   least five species on each side. Cell centers must be at least two cell
   widths apart. Primary pooled grid; separate literal database-label x
   cell graphs compare cells within the same literal label. A label is not
   necessarily an independent survey or publication.
2. In each direction choose two focal species recorded in both cells.
   Exclude every partner shared between the union of their rosters in the two
   cells (including switched identities). Require nonempty exclusive roster
   for all four focal-cell combinations. Compare mean cross-roster distance for
   the two same-identity pairings with the two swapped-identity pairings.
   This holds the four recorded partner rosters and their sizes fixed.
   At most 2,000 candidate focal pairs per direction/cell pair via fixed
   trait-blind seeded sampling. Calculate on the intersection of geographic
   pairs supporting both directions; no different denominator per direction.
3. Joint distance is root mean square of component distances: absolute
   differences in midrank-scaled continuous traits (complete source-wide
   ranks), categorical mismatch for hue/symmetry. Equal quartets within
   pairs, equal pairs within each weight group, equal groups (coarse 2,000-km
   block pair for pooled, literal source label for stratified). Relative gain
   = (weighted exchanged distance minus weighted same-identity distance) /
   weighted exchanged distance. A positive value is smaller joint-trait
   distance for the same focal identity despite exclusive partner species.
   Report both gains and their paired difference, both absolute distances,
   individual-axis and partner-genus diagnostics. The two joint spaces have
   different axes, so a difference is encoding-dependent, not a universal
   measure of biological asymmetry.
4. Region composition: fixed rosters, recorded species/genus Jaccard for
   each side, 199 coherent whole-tuple reassignment draws within partner
   genus and within genus x incidence bins (1, 2–4, 5–9, 10+ eligible pooled
   cell incidences); no absent-pool species, no independent axis shuffling.
   Report null-relative residuals and descriptive permutation tails; mobility
   gate 20 species in >=5 nonconstant strata on both sides. Leave out each
   weight group and every pair touching a given coarse spatial block.
5. Rebuild the same design on the common exact two-tree complete graph.
   Report observed and exchanged patristic distances on each side.
   Descriptive weighted paired model uses within-pair joint relative-gain
   difference against genus- and patristic-relative-gain differences,
   species/genus recorded-pool Jaccard differences and geographic distance;
   leave-group-out validation with training-only standardization. No IID
   confidence interval or causal residual claimed. If rank/variance/support
   fails, report it; no data-dependent model rescue.

Support screen before interpretation: >=30 distinct geographical cell pairs,
>=8 geographic blocks, >=20 focal species and >=5 focal genera per
direction, >=10 source labels, >=8 weight groups. Below-gate endpoints remain
descriptive. Also run exclusion of iNaturalist/EuPPollNet/Lanuza-labeled
sources, two exclusive partners per roster, and complete plant three-axis
panel. Report exact cohort counts, direction-specific candidates, common
pair counts and reference DOI overlap. None of these gates establishes
sampling independence or regional representativeness.

## Execution and interpretation

The workflow runs the external ownership boundary, synthetic exchange,
null and tree-support tests, then the pinned source replay. It saves
`global-bidirectional-multitrait.json` progressively and uploads it even
after errors. Log tags expose aggregate receipts and panel results. Do
not commit raw records, coordinates or credentials. Source identity and
support failures are explicit, not substituted by unrelated analyses.

This is a spatial identity-exchange comparison of recorded flower–bee
partner phenotypes, not measured visitation abundance, actual local
availability, pollination effectiveness, ecological replacement over
time, or causal proof of a matching mechanism. A null or weak result,
including an asymmetric failure of coverage, is a valid outcome.

## Source replay correction (2026-12-30)

Run 52546625926 passed the boundary and synthetic exchange test; NHM yielded
4,012 complete tube/hue species (zero strict three-axis carriers), EuPollTrait
368 complete bee species, and all 611,932,610 GloBI source bytes matched the
pinned SHA256. The replay aborted on an incorrectly assumed header:
`scientificName` must be `bee_species` in this publisher CSV. The correction
uses exactly the verified source header and a synthetic full-header regression
test covering row count, direct labels, family agreement, coordinate validation,
complete trait carriers, and duplicate removal. No change to source pins,
biological filters, support gates or estimands.
