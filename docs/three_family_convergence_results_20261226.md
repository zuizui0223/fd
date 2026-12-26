# Three-family convergence: executed results (2026-12-26)

Run [51881480251](https://github.com/zuizui0223/fd/actions/runs/51881480251), successful, pinned commit 90c889a2f7910d7f0afa1afea53a2b48df83577f; artifact 17885796688 contains full JSON including leave-one-plant-genus-out analyses and null comparisons. Exploratory; submission draft unchanged.

Fixed tree-matched overlap: 477 networks, 230 plant species, 1,405 plant-network rows, 15 source groups. Target coverage Fabaceae 38 spp/297 webs, Lamiaceae 32/115, Boraginaceae 10/57. Radial-comparator shared webs respectively 188, 73, 28. All three plus radial: only 9 webs (6 groups).

## Within-network family minus non-target radial contrasts
Mean log2 ITD and excess uncovered fraction (largest-first 50% network deletion vs equal-count random deletion). One-sided, unadjusted empirical P from 199 approximate bee-tree spectral surrogates.

| Family | All size (P) | All excess uncovered (P) | no Bombus size (P) | no Bombus excess (P) | no four size (P) | no four excess (P) |
|---|---:|---:|---:|---:|---:|---:|
| Fabaceae | .435 (.005) | .407 (.005) | .397 (.010) | .368 (.010) | .331 (.020) | .365 (.005) |
| Lamiaceae | .231 (.100) | .294 (.035) | .114 (.220) | .097 (.235) | .050 (.395) | .085 (.285) |
| Boraginaceae | .332 (.180) | .287 (.135) | .206 (.235) | .158 (.205) | .212 (.300) | .196 (.245) |

No four excludes Bombus, Lasioglossum, Apis and Megachile on fixed rows. Positive genus-mean size components (.488/.356/.364) outweigh negative within-genus components (-.053/-.125/-.032). Most excess uncovered contrast decomposes into greater exposure to deletion, not excess identity-specific loss at matched local removal counts. No four: plant-genus omission preserves positive contrasts in 15/15 Fabaceae, 15/17 Lamiaceae, 6/7 Boraginaceae; both nominal P <= .05 in 13/15, 0/17, 0/7. All mode: 15/15, 1/17, 0/7 respectively. Removing Echium leaves only 4 comparable networks; before/after on those same webs, size -0.153/-0.005 and excess -0.044/+0.039 (all), so cannot infer a general Boraginaceae effect beyond Echium.

All-mode positive genus enrichment: Fabaceae Bombus/Osmia/Trachusa, Lamiaceae Bombus/Osmia/Anthophora, Boraginaceae Hoplitis/Bombus/Ceratina. No four: Fabaceae Osmia/Trachusa/Anthidium, Lamiaceae Anthophora/Halictus, Boraginaceae Hoplitis/Ceratina/Anthophora. On pairwise common webs, genus-enrichment cosine Fab-Lam .660 -> .177, Fab-Bor .707 -> .443, Lam-Bor .345 -> .358 following exclusion. On the nine all-family common webs, neither size nor excess shows a stable positive contrast in every family.

## Plant phylogenetic and architecture constraints
Same-web models adjusted for symmetry, richness and 10 plant-tree PCoA axes have all-mode extra-uncovered family coefficients .467/.214/.102, SE .215/.193/.275; held-source predictions do not improve. Adding descriptive mean-size composition yields near-zero family coefficients. This is approximate plant-phylogenetic adjustment, not a full joint covariance model or causal mediation. Geometry overlap includes only 16 species (7/7/2); 151 rows, 66 nets after joint complete-case filtering, rank deficiency in within-family web models. Direct recorded Boraginaceae architecture dominated by Echium (50 records); no mechanical force inferred. No evidence yet that architecture independently predicts shared vulnerability across all three families.

Conclusion: directionally convergent size bias is descriptive; robust phylogeny-null and genus-removal evidence primarily Fabaceae. Distinct genus composition may produce similar coarse functional patterns. Do not claim universal convergence or true pollination failure. Prioritize broader Boraginaceae and species-level mechanical/geometry measurement and fully joint plant/bee phylogenetic inference. 
