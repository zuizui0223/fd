# Native taxonomic–trait turnover interaction diagnostic

Actual local replay of all 2910 matched-donor rows against verified remote artifact 15739169311 (SHA256 44e801d9363abf4c824710af19944a03cc1a8fb806650a61f2ce10c4ccf1b821). All 904 regional aggregate keys matched; max absolute score discrepancy 1.3401e-16. Reproduce the parent two-predictor within-block slopes to tolerance 1e-10 before interaction. All four trait panels, two native state-distance definitions, five outcomes; no post-outcome threshold search. Fixed weights within donor/block/target graph/source. Interaction uses original distances scaled by .1, centered on geographic-pair medians. Low/high TV = geographic-pair quartiles, not biological thresholds.

## Local actual results

Conditional slopes per 0.1 native genus turnover in the joint-minus-taxon skill:
| trait | all native low TV | all native high TV | exclusive low TV | exclusive high TV |
|---|---:|---:|---:|---:|
| hue | -.023417 | -.007847 | -.003862 | -.011852 |
| tube | .003851 | .005142 | .006766 | .004243 |
| shape | -.000114 | .000250 | .000778 | .001517 |
| symmetry | .001699 | -.000153 | -.000138 | .000407 |

For tube, full-pool trait-only skill slopes +.007275/+ .013364; joint absolute skill -.001751/-.000821; taxonomy -.005602/-.005963. Exclusive sensitivity trait-only +.007743/+.008541, joint absolute -.006060/-.001486, taxonomy -.012825/-.005729. Tube low-minus-high joint advantage -.001291 (full), +.002522 (exclusive); leave-one-target-source ranges [-.002479,+.000171] and [-.000339,+.004725]. Only 1/133 full-pool tube blocks span both TV quartiles (36/132 exclusive); limited within-block overlap. All independent source/receiver support gates fail. Hue has 6 blocks and unstable deletion fits. No robust evidence that state similarity magnifies incremental transfer benefit. Relative improvement does not mean absolute skill improves. No causal, actual availability, ecological function, sensory or cognition claim. Stop threshold searches on same cohort.

Reproducible repository script re-creates the same scored donor rows from pinned parent data rather than requiring local CSV. It replays the primary interaction and deletion diagnostics; local result JSON also contains directional-pair summaries (not controlled for magnitude, not central evidence). Remote execution not yet verified at commit time. Main untouched.
