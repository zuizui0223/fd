# Targeted direct measurement bridge (2026-12-26)
Exploratory, not manuscript revision. Original force protocols remain separate; no assignment of force from size, no genus-level imputation.

## Intake
- Cariveau et al. 2016, doi:10.1371/journal.pone.0151482, original S1 XLSX: complete original source, hash pinned. Megachile sculpturalis 7.23 mm total proboscis, n=1. Four new exact network + bee tree species from this source.
- Reji Chacko et al. 2025, doi:10.16904/envidat.676: 5,794 captured individuals; exact binomial match to the bee-only European network roster and measured reported total proboscis. 61 species in this extraction. Sources retained separately; original measurements take precedence on overlap. No inferred mouthpart length.
- Vicia faba: approximate whole keel length 15 mm, width 5 mm, wing length 25 mm from PROTA (https://plantuse.plantnet.org/en/Vicia_faba_(PROTA)). This increases approximate geometry coverage, not a new direct force assay.
- Thimm 2008, doi:10.25358/openscience-2222, pp.27–28 quotes Barry's unpublished Lathyrus sylvestris mean 25±10 mN, max 40 mN; Kutzmann's unpublished Desmodium canadense range 26–55 mN. Retain explicitly as secondary evidence; only L. sylvestris mean used in secondary coverage sensitivity, never as primary. D. canadense range not a mean.

## First confirmed bridge results
Run 51923625439 (success). 23 newly filled exact bee-tree/network species relative to preceding mouthpart database, including three Bombus, and 20 non-Bombus. Four direct force-bearing species are still Apis mellifera, M. lagopoda, M. rotundata, M. sculpturalis. Two also have direct mouthpart length (Apis and M. sculpturalis). Approximate Vicia geometry raises complete plant trait support from one to two taxa (Spartium junceum and Vicia faba). The only Vicia faba web in this pinned eligible panel has one bee visitor and disappears on Bombus exclusion; two S. junceum rows lack measured-force visitors. No shared web has adequate joint trait coverage; secondary L. sylvestris increases force-plant count from three to four but does not increase complete trait support. No coefficient for joint force and morphology, no inference of null effect.


## Final source audit and fixed-roster partial morphology model
Run [51923997739](https://github.com/zuizui0223/fd/actions/runs/51923997739), success; head 6e53149fb2799e039891da502460f34ce8ede17f. The Ostwald et al. 2024 source (doi:10.5281/zenodo.13366989) parsed successfully: 11,967 records, including 1,608 tongue-length and 24 tongue-width records. The deliberately narrow automated screen for explicitly measured total proboscis returned two already represented Bombus species, not additional force-bearing taxa; broader manual source audit remains possible. Inferred lengths were not admitted.

Partial morphology panel (without force): 156 exact bee species; 221 fixed networks, 329 plant-network rows, 21 plant species, 11 genera, 13 source groups. Depth contrast uses 167 rows, 67 networks, 15 plant species, 8 genera, 10 sources. Keel length contrast has 20 networks and 9 plant species; other geometric ratios lack sufficient support. Within-network, richness-adjusted plant phylogenetic kernel lambda=0.5 and 199 phylogenetically structured bee trait null draws. Coefficients are differences in proportion per doubling of nectar depth. All tests exploratory, nominal p-values unadjusted for multiple outcomes/modes.

| Outcome | Mode | Coefficient | 95% CI (plant model) | Plant p | Bee null p |
|---|---|---:|---|---:|---:|
| Identity component, largest 50% removal, joint size + mouthparts | All | 0.03772 | 0.01188, 0.06357 | .00827 | .015 |
| Same | No Bombus | 0.01458 | -0.00051, 0.02967 | .05686 | .200 |
| Same | No Bombus/Lasioglossum/Apis/Megachile | 0.01264 | 0.00277, 0.02251 | .01673 | .035 |
| Morphological redundancy | All | -0.09599 | -0.18290, -0.00908 | .03336 | .080 |
| Same | No Bombus | -0.11515 | -0.21749, -0.01281 | .03077 | .015 |
| Same | No four genera | 0.00444 | -0.02777, 0.03665 | .76729 | .895 |
| Total extra uncovered, largest 50% removal | All | 0.00528 | -0.10637, 0.11693 | .91901 | .940 |
| Same | No Bombus | -0.09213 | -0.22207, 0.03781 | .14691 | .155 |
| Same | No four genera | -0.03585 | -0.19458, 0.12288 | .62892 | .625 |

Identity isolates additional loss of morphological coverage conditional on removing the same count of realized plant visitors as in random removal. Total loss also includes exposure and is not supported here. Without Bombus the identity coefficient is approximately 61% smaller; nominal redundancy signal survives Bombus exclusion but not removal of the other three common genera. On identical bee/network roster the size-only identity estimates are +0.06109 (plant p=.00385, bee null p=.010) and +0.00487 (p=.790, .845) respectively. Do not interpret morphology-based similarity as demonstrated pollen delivery or observed rewiring. No jointly eligible complete force+geometry+mouthpart network; the requested full dual-sided force model remains unidentifiable. Manuscript and main remain unchanged.
