# Reciprocal receiver conservation and continuous corolla length — 2026-12-04

## Actual local execution, frozen data
Expanded source artifact 15585893260, SHA256 b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7 (126659 rows, 56143 direct; 30670 traits). Original NHM artifact 14313209081, SHA256 efa944763aa5971f7642f063295436119c9cafae204325922e9979f3214d1d85. Original source is botanical species descriptions, not site-specific measured tube lengths. 11252 valid positive min/max pairs, 10685 exact checkpoint carriers; all original bins replay, cutpoints 0.6, 1.2, 2.2 cm.

Fixed symmetric comparison of two bee species in two source-region units, same bee family, all four rosters supported; remove both units' shared plant species before calculating profiles. Minimum 20 documented pool species, 5 host species, 3 host genera. Equal source-pair, unit-pair and receiver-pair weights; equal plant species weights within roster. Raw, plant-family and plant-genus composition residuals on identical rosters. Delta = mean crossed squared distance minus mean same-receiver squared distance = (A-B) dot (C-D). All identities verified. Coherent 999 permutations across the entire eligible source plant universe within family or genus. All cross-source support gates fail, including required 10 source labels, 30 unit pairs, 50 receiver species, 20 receiver genera. No independent publication or actual local availability claim.

| trait | pair rows | source-region pairs | raw | family residual | genus residual | nonzero genus contrasts in both regions |
|---|---:|---:|---:|---:|---:|---:|
| hue |10|3|-.0107500|.0014931|0|0|
| tube |26|15|.0003269|-.0108778|.0002519|19|
| shape |148|54|.0266248|.0009138|~0|0|
| symmetry |149|55|.0243681|-.0000713|~0|0|

Both regions have nonzero genus-residual species coefficients in 9/10, 24/26, 137/148, 138/149 rows respectively; thus zero trait contrast is not simply an absence of host identity variation. Observed alignment bounded by weighted product of the contrast norms. Bound is conditional on observed trait representation, not universal possible effect. No raw alignment exceeds family-conditioned label null in primary scope. Genus-disjoint scope: hue 0, tube 5, shape 54, symmetry 54 rows. Same-source sensitivity is not independent evidence.

## Continuous tube length on same rows
Complete original-source percentile rank of maximum documented tube length, weighted empirical CDF embedded with square root of interval widths (exact integrated squared CDF difference). Mean rank and standardized log10 maximum length sensitivities; never compare numerical magnitudes across embeddings. Original four-bin results replay to 1e-12 on each cohort/mode.

| scope | rows | genus residual 4-bin informative rows | continuous CDF informative rows | continuous CDF raw | family residual | genus residual |
|---|---:|---:|---:|---:|---:|---:|
| species disjoint, distinct sources |26|19|24|.00553663|-.00247261|-.00063711|
| genus disjoint, distinct sources |5|0|3|.01266621|-.00600237|-.00001797|
| species disjoint, same source |372|268|359|.00723112|.00193110|.00000558|

Primary raw CDF family-null upper tail .099, genus-null .499. Genus residual genus-null upper tail .988, centered two-sided .023 (negative rather than predicted positive, exploratory, no multiplicity adjustment, support gate fails). Leave-one-source genus residual range [-.00101637,.00027643], crosses zero. Mean rank -.00053171, standardized log10 mean -.00351150, same primary genus residual. No robust positive conservation; continuous recovery of identifiable contrasts does not establish effect. Genus-disjoint five comparisons insufficient. Same-source 2 labels only. No threshold search or post-hoc positive promotion.

Local scripts executed successfully; local result SHA256 a9863da9209f49a95356fc14410bb34dcbf93469c4e05d5adc5245098e6072dc (reciprocal), 42939b082f5f882aca6915da79fb08267ab1ebf45c00c05bc16624554c74a112 (continuous). Floating-point order may differ across environments; use tolerances. Remote reproduction is a separate verification. Main untouched. Next evidence gate: independently measured receiver tongue/ITD and continuous floral dimensions, with source and lineage holdouts; no further searching for positive results on this sparse roster cohort.
