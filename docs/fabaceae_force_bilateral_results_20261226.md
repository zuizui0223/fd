# Measured flower opening and visitor force: bilateral trait overlap audit (2026-12-26)

Exploratory extension only. Does not alter the manuscript or its registered estimands. Medicago is not introduced into the European plant trait panel.

## Data and provenance

- Córdoba & Cocucci (2011), doi:10.1093/aob/mcr196, Table 4 (eight bee taxa with measured maximum escape-door strength, six exact species and two local morphospecies; Xylocopa augusti n=1), Fig. 3 (six plant operative forces, approximate pixel digitization ±1 mN), Table 2 (six plants' keel and wing lamina measurements, not whole keel) and Table 4 body mass. The ninth bee, Anthidium morphospecies B, lacked force data; Galactia is consequently not represented among the five hosts with measured-force pollinators. Table 4 blank cells remain missing, not nonvisits. Correct DOI is mcr196, not the earlier candidate-list typo mcr155.
- Zhao et al. (2025), doi:10.3390/plants14111568, Table 1 and Fig. 5: five plant means, 17 insect taxa (15 named bee species, fly and ichneumonid control), digitized orange mean lines from the original publisher PNG recovered in Actions run 51887718383. Calibration: y=45 at 40 mN, y=741 at 5 mN; ±0.3 mN conservative reading sensitivity. The five panels repeat insect measurements, so each species occurs once in the source table. Blue boxes indicate recorded pollinators; green boxes nonpollinators.
- Reith et al. (2006) foraging push, values reported in the subsequent artificial Salvia study, retained as a separate protocol. No pooled numeric force estimate across apparatus. No inferred force from ITD, genus, or body mass; no local morphospecies assigned to European species.
- Geographic transfer of species-level estimates is an overlap sensitivity, not validation of force in European populations. Existing V.PhyloMaker2 and bee tree checksums and pinned data source intake are unchanged.

## Source-local descriptive comparisons

| Panel | Recorded pollinators above mean opening threshold | Recorded nonvisitors above threshold |
|---|---:|---:|
| Córdoba 2011 all measured-force taxa | 13/13 | 9 |
| Córdoba 2011 no Bombus | 8/8 | 8 |
| Zhao 2025 all bees | 15/15 | 43 |
| Zhao 2025 no Bombus | 9/9 | 24 |

2011 counts stable with ±1 mN; 2025 counts use a +0.3 mN safety margin. Zhao nonvisitor counts exclude fly and wasp controls. Threshold sufficiency does not imply actual pollen transfer, nor establish causality; many mechanically strong bees did not visit a particular host.

The observed-link removal simulation is a descriptive fixed-host comparison, with an exact random removal expectation conditional on number removed. In the 2011 measured-force subset, removing the two highest-force bees after Bombus exclusion loses 0/5 hosts, vs mean 26% under uniform random removal of two recorded pollinators. In the 2025 five-host panel, Bombus exclusion alone loses 1/5 hosts; subsequently removing two highest-force observed non-Bombus pollinators loses 2/5 hosts in total (40%, random 25.7%). Removing three yields 60%, random 30.4%. These opposite responses caution against assuming that large or strong bees always provide the same degree of irreplaceable function. In 2011 the mass-ranked removal is also reported; force ranks and body-mass ranks are not equal.

These are losses of recorded links, not reproductive failure, verified compensation, or forecasts of population extinction; binary observed P records are not pollen-transfer efficiencies. The local datasets are not independent replicate networks and cannot support a crossed phylogenetic inference on their own.

## European two-sided phylogenetic gate

Latest run [51887994565](https://github.com/zuizui0223/fd/actions/runs/51887994565) completed successfully; results JSON and eight CSV output files are in the workflow artifact. Source recovery [51887718383](https://github.com/zuizui0223/fd/actions/runs/51887718383) also completed.

| Coverage stage | Count |
|---|---:|
| Exact network + tree plants with keel length | 16 |
| Exact network + tree plants with keel aspect/wing-keel ratio | 14 each |
| Exact network + tree plants with nectar depth | 22 |
| Exact network + tree plants with opening force of heterogeneous protocols | 3 |
| All five plant dimensions jointly | 1 (Spartium junceum) |
| Exact network + bee tree with force (2011 and 2025 union, not pooled) | 4 |
| Also exact measured mouthpart length | 1 |
| Shared-web eligible plant rows with >=2 jointly measured bee taxa and >=50% coverage | 0 |

Non-Bombus exact bee force overlap: Apis mellifera, Megachile lagopoda, M. rotundata, M. sculpturalis. Only A. mellifera has a measured proboscis length in the integrated sources. Neither of the two Spartium junceum plant-web rows has a measured-force bee; the current fully measured trait model must therefore be withheld. The other force-covered plant taxa are Lathyrus latifolius and Vicia faba. L. odoratus occurred in networks but lacks an exact plant tree tip and is not grafted in this inference.

The joint model gate fails even before estimating any coefficient; insufficient independent data is not a null biological effect. Future collection should prioritize joint opening force and measured depth in European Fabaceae (particularly the plants already in the keel/depth roster), and direct proboscis measurements for the three matched Megachile species, together with new force measurements across other European genera. The target is one consistent protocol, at least eight independent plant taxa and eight bee taxa in multiple genera, with adequate common-site coverage. Actual pollen deposition and reproductive data are needed to validate functional replacement beyond observed-link redundancy.

No change to manuscript or main branch.
