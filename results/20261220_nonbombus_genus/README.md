# Non-Bombus visitor size and floral symmetry

Reuse the #173 four-cell site-year-survey panel. Each flower type must have plants with Bombus and plants with other bees. For the strict panel require both bee groups on each included plant. Mean log2 ITD weights distinct non-Bombus species equally per plant, plants equally within symmetry, webs equally per survey, and surveys equally. Contrasts are bilateral minus radial.

For each web and genus, multiply the difference in genus shares by the midpoint of its two conditional mean sizes. For a genus present on only one side, use its observed mean and attribute its contribution to composition. The within-genus term is the remainder, equivalently the average share times the conditional size difference for shared genera. Thus the total is exactly partitioned. Genus-exclusive observations supply no evidence of within-genus sorting. Confidence intervals delete linked survey source groups. Precision is conditional on observed taxa.

The one-sided tree null centers the patristic distance matrix to obtain the Brownian covariance on observed bees, projects log2 size onto its eigenvectors and randomizes the signs of the coefficients (9,999 draws). This preserves each phylogenetic spectral component's magnitude, the size variance and phylogenetic alignment by scale. Simulated tip sizes may differ in their marginal distribution. The secondary test shuffles sizes only among congeneric tips (1,999 draws), retaining genus size distributions. Both use a single coherent trait value per species across webs. These tests address trait assignment conditional on observed plant-visitor records and symmetry. The observational decomposition does not identify behavior or selection on individuals. Inference is restricted to webs with both flower types and both visitor groups.

## Findings

[Verified run 50591998785](https://github.com/zuizui0223/fd/actions/runs/50591998785). On 201 webs, 94.03% of the observed log2 ITD difference came from genus composition and 5.97% from within-genus differences. The genus-composition minus within-genus contrast was 0.2551 with a 95% interval of 0.1730 to 0.3372 and tree-null p = 0.0392. The within-genus term has a positive source-jackknife interval, tree-null p = 0.0589 and within-genus permutation p = 0.129. The strict panel retains the compositional pattern with weaker tree-null evidence. These percentages refer to the size contrast, not the plant-distance indirect effect. Rows in est and phylo_p correspond to total, composition, within-genus and composition minus within-genus.

```json
{
  "main": {
    "webs": 201,
    "surveys": 23,
    "blocks": 11,
    "species": 257,
    "genera": 38,
    "est": [
      [
        0.2896655895677107,
        0.22344153008630924,
        0.3558896490491122
      ],
      [
        0.272374784594103,
        0.1990219237567817,
        0.3457276454314243
      ],
      [
        0.01729080497360757,
        0.0037591979373443798,
        0.030822412009870757
      ],
      [
        0.25508397962049556,
        0.17297510610605543,
        0.3371928531349357
      ]
    ],
    "phylo_p": [
      0.0203,
      0.0288,
      0.0589,
      0.0392
    ],
    "within_genus_p": 0.129
  },
  "strict": {
    "webs": 137,
    "surveys": 23,
    "blocks": 11,
    "species": 175,
    "genera": 33,
    "est": [
      [
        0.1447642744785476,
        0.06538424277049609,
        0.22414430618659908
      ],
      [
        0.14947899207623142,
        0.06945191591697926,
        0.22950606823548358
      ],
      [
        -0.004714717597683823,
        -0.019822277220836307,
        0.010392842025468663
      ],
      [
        0.15419370967391524,
        0.07074340638650703,
        0.23764401296132345
      ]
    ],
    "phylo_p": [
      0.0997,
      0.0887,
      0.6977,
      0.0794
    ],
    "within_genus_p": 0.6475
  }
}
```
