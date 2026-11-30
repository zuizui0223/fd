# Do plants retain their relative Bombus representation across sites?

## Frozen post-result follow-up (before empirical outcome)

PR #89 passed its primary full-network binary Bombus composition gate (gain .066223, crossed 95% interval [.024415,.108522]). Fewer mixed-status pairs than fixed-degree and exact-shared-count expectation contributed positively to the observed size conservation. This is not causal evidence. Test whether relative representation of Bombus across two co-occurring plants is consistent at different sites, using a reciprocal plant-identity comparison rather than another degree-conditioned null.

Reuse the existing plant-swap code and cohort. Two plants at the same two sites in one study/year, exclude every bee species shared across the two sites on either plant from all four sets; require all four sets nonempty. Same species/family and trait carrier rules as the original ITD quartet; no new cohort selection and no use of own biological inputs. Replay 23,633 annual validation quartets and published ITD effect (gain approximately .136; 19.6% reduction, rounding tolerance only). The binary label B=1 for genus Bombus, 0 otherwise replaces log2 ITD solely for the distance matrix. For proportions a,b at site one and c,d at site two (plants A,B), mixed probability between sets with shares x,y is x+y-2xy. Averaged across two plant comparisons, swapped-minus-same mixed probability equals (a-b)(c-d). Positive gain means that relative Bombus representation of the two plants tends to be aligned between sites after excluding shared species. Zero gains, tied shares, and all-negative contrasts remain eligible. This is not a measure of population abundance or true absence.

Single directional primary: positive annual validation gain with original equal site-pair/plant-pair/year/study weights and original 9,999 survey-component bootstrap, positive interval/deletion minima and >=10 linked survey groups/50 plant species/20 plant genera/30 site pairs. Report actual same/swapped proportions, signed gain, group counts and deletions. Descriptive discovery, calendar-month, same/different focal genera and discovery-linked group exclusion panels on original support; no multiplicity promotion or rescue of failed earlier endpoints. Group interval conditions on observed plant pairs; overlapping quartets and repeated bees are nonindependent. The product is a measure of relative alignment, not a correlation, individual preference, trait-specific causal effect, network functional redundancy, or empirical time replacement. Neither symmetry nor geographic absence is inferred. No new source or independent replication. Preserve all nulls and source checks.

## Execution

Workflow registered before new outcome inspection.

## Completed result

Run [46441037334](https://github.com/zuizui0223/fd/actions/runs/46441037334), job 141925795603, head e7b7f4e0f02eaf4898381172699247a7b5fb6389: success. Boundary 46441036921 and synthetic checks passed. [Aggregate ledger](../results/20261128_external_euppollnet/eupolltrait_bombus_plant_identity_from_verified_job_log.json) recovered from completed job log; artifact 15389388081 reported SHA256 3e6c311e9a908bbc467494f4e15d834f89b2deee968dfb40e8ca0d44f410b7dd; ZIP bytes not independently checked. Exact original quartet count and ITD result replayed.

| Panel | Quartets | Groups | Same-plant mixed probability | Swapped | Gain [group 95% interval] |
|---|---:|---:|---:|---:|---:|
| Annual validation primary | 23633 | 14 | .258620 | .360980 | .102360 [.069558,.135684] |
| Different plant genera | 23063 | 14 | .257375 | .362595 | .105220 [.070596,.141487] |
| Same plant genus | 570 | 13 | .338280 | .341169 | .002889 [-.037642,.035778] |
| Excluding discovery-linked groups | 17606 | 12 | .260899 | .355153 | .094253 [.065944,.136207] |
| Same month | 4172 | 8 | .249299 | .343086 | .093787 [.036858,.135178] |
| Discovery annual | 1210 | 10 | .210351 | .238206 | .027855 [0,.068610] |

Primary 397 plant species, 211 genera, 4695 site pairs, 28 study IDs. All primary gates passed, leave-group range [.089969,.108655], leave-genus [.091028,.112193]. 12 of 14 linked groups positive and 2 tied. Mixed probability reduction 28.36% [22.12,34.19] relative to swapped probability, not a change in the abundance of Bombus. Same-month support below 10-group gate; discovery interval includes zero. Strata are different samples, so the congeneric/heterogeneric contrast itself is not tested. All follow-ups use the same European data and original trait-linked carriers, not independent replications. Relative representation aligns across sites; causal preference, actual replacement, pollen transfer and island-specific effects are not established. Preserve #87 and #88 negative outcomes. Next: directly contrast binary matching gains between opposite- and same-symmetry alternatives at fixed focal plant/site-pair contexts, using existing external Wang labels and original symmetry analysis support. Keep exploratory status.
