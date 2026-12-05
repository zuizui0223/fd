# Stage135 — fixed confidence and congeneric receiver transfer (2026-12-02)

Stage134 executed successfully in run 46867902635. Downloaded and verified original artifact 15595984518, SHA256 efc71c2558c014f25f521904ea0c021f1fb321d310c7cf1c6fb4db2926882a4c. Expanded source SHA b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7. Independent local execution on these original files replayed all 11 region-and-source-held-out Stage134 panels: identical graph/source/bee/swap/bee-pair counts and maximum absolute error **0** for taxon and taxon+trait accuracy and log loss. Original all-swap trait increments in raw log loss negative for hue (-.0610648), tube (-.0338520), shape (-.0297151); symmetry +.0011529. Every source support gate fails. Raw scores not calibrated probabilities.

New post-result diagnostic: for each predicted original orientation use fixed probability .55 when signed margin positive, .45 when negative, .5 if tied (tolerance 1e-12). No probability fitting, no claim of optimal or independently calibrated confidence. Fixed .55 chosen after observing Stage134 rank/log-loss disagreement, not prospective validation. Retain all original graph and swap weights. Local exact results (log-loss improvement vs ln2, equal source):
| Trait | Taxon skill | Taxon+trait skill | Difference |
|---|---:|---:|---:|
| hue | .015279 | .009302 | -.005977 |
| tube | .021124 | .018314 | -.002810 |
| shape | .008341 | .007816 | -.000525 |
| symmetry | .009262 | .009187 | -.000076 |

Same-plant-family different-state subsets: hue .5708103 -> .6287828 accuracy, capped increment +.008297; tube .5190741 -> .5594102, +.005149. Same-plant-genus tube 7 graphs/4 labels/41 bees/131 swaps: .5 -> .6280674, capped +.020674. Shape/symmetry within-family capped gains negative. This is a conditional recorded link orientation task, not preference, species-distribution prediction, or evidence that animals acquire cues sequentially. No extra source support.

New congeneric donor comparison: exclude focal receiver species completely from donor's training host roster; require at least two other recorded congeners of same bee family, combine their distinct training plants. Both approaches exclude focal source, region and all test plant species, require at least five training host species and three plant genera. Restrict to same-family bee pairs of DIFFERENT bee genera on identical swaps; both receivers must have species and donor scores. Exact same weighting, fixed 55% confidence. Donor rosters may contain more plant taxa than species roster, so this is an information-source comparison, not a matched sample-size estimate of species specificity. No unrecorded swapped link called a biological absence.

Actual local all-swap matched results (species taxon+trait accuracy vs pooled congeneric donor):
| Trait | Graphs | Labels | Bees | Same species | Other congeners | Species minus donor capped skill |
|---|---:|---:|---:|---:|---:|---:|
| hue | 7 | 4 | 36 | .5115 | .6146 | -.020539 |
| tube | 24 | 6 | 79 | .5912 | .5418 | +.009970 |
| shape | 38 | 6 | 107 | .5704 | .5669 | +.000860 |
| symmetry | 38 | 6 | 108 | .5814 | .5756 | +.001358 |

For same-plant-genus tube on the donor-common cohort, only 3 graphs/3 source labels/22 bees/37 swaps, same receiver .4101 vs donor .4182; no evidence of reliable species-specific tube transfer. All panels below frozen source support (10 labels); don't promote sign-selected subset. Code adds mandatory parent replay and remote verification of local analysis. No FD manuscript/main edits. Do not escalate arbitrary confidence/smoothing parameters to rescue the main effect. Priority for any future biological generalization is broader independent field source coverage, not further model tuning.
