# A common geometry for trait partition and plant-associated alignment

Author-review theoretical clarification, 1 December 2026. No empirical endpoint is added, no ecological data are loaded, and no numeric main-figure value is changed. The earlier registered effect estimates and their support gates remain controlling. The goal is to give the existing results a single ecological interpretation without claiming a new general partition of functional diversity.

## Three properties, not three causal processes

1. **Recorded pool:** what trait values occur in the carrier web and how heavily the recorded links weight them. This is not the full available visitor pool.
2. **Allocation within a web:** how much pooled morphological distance is expressed within and between plant-associated visitor distributions.
3. **Alignment across webs:** whether particular plant identities retain the same morphological contrasts across sites. This is not equality of absolute distributions or a test of functional equivalence.

The first two build on the established additive Rao-distance decomposition (de Bello et al. 2009, 2010). Our weights count binary recorded links, not individuals or encounter probabilities, and we do not apply the effective-number transformation. The finite-margin range and the reciprocal plant contrast address different questions; neither is a new definition of standard functional beta diversity. The contribution is their joint interpretation on interaction networks. This supplement only connects already fitted estimands mathematically.

## Exact link between local dispersion and partition

Let Q be a binary plant-by-visitor carrier matrix, L its number of positive links, d_i plant degree, c_j visitor degree, and w_i=d_i/L. Let P_i be the uniform distribution on a plant's visitor roster; P=sum_i w_i P_i is the link-weighted visitor mixture, giving each visitor mass c_j/L. For D(P,Q)=E|X−Y| on scalar log-length traits, define T=D(P,P), W=sum_i w_i D(P_i,P_i), B=T−W. With half-energy H(P,Q)=D(P,Q)−D(P,P)/2−D(Q,Q)/2:

B = sum_i sum_j w_i w_j H(P_i,P_j)
  = 2 integral Var_w[F_i(t)] dt >= 0.

The first identity follows by expansion, and the second from H(P_i,P_j)=integral (F_i−F_j)^2 dt. These are ordinary additive Rao and energy identities, not proposed novel statistics. B/T is undefined when T=0 and is not the effective-number beta correction.

For d_i>=2 let U_i be the mean distance over distinct ordered visitors on plant i. Then D(P_i,P_i)=(d_i−1)U_i/d_i. Set the singleton contribution to zero. Consequently,

W = sum_i (d_i−1)U_i/L.

Under fixed binary row and column margins, all coefficients and T are constant. For ANY distribution on this fixed-margin ensemble (including its uniform law or a finite Monte Carlo approximation):

B_observed−E[B_reference] = sum_i (d_i−1)(E[U_i,reference]−U_i,observed)/L.

Local visitor similarity and greater differentiation across plants are therefore two views of the same quantity ONLY under this particular within-web weighting and complete carrier support. The published bee and hummingbird local endpoints average focal plant and study cells differently and exclude some focal names; no exact aggregate equality, pooled effect or causal mediation is claimed for them. The B partition was empirically calculated on hummingbirds, not newly estimated on the European data here.

## Exact link between differentiation and spatial alignment

For a fixed reciprocal quartet of two plant identities A,B at two sites after its documented taxon exclusion, Delta_s=F_As−F_Bs. H_s=integral Delta_s^2 is that plant pair's within-site half-energy separation. The already established reciprocal contrast is

G = integral Delta_1 Delta_2,

with |G| <= sqrt(H_1 H_2). It is a signed inner product of contrasts, not a normalized stability score. Positive G can reflect strong separation at each site and/or alignment of those contrasts. H_s is for the selected quartet, not the whole-web B. The whole-web B averages pairwise H with specific link weights. The later [normalized diagnostic](EXTERNAL_NORMALIZED_PLANT_ALIGNMENT_20261201.md) estimates C=G/sqrt(H1 H2) on the identical informative quartets. This is an empirical check of alignment separately from magnitude weighting, not a replacement of G. Mean C is +0.195885; the strict four-roster sensitivity remains uncertain.

## Constructed example (not observed data)

Use two plant identities A and B, and two visitor taxa at each site (different taxonomic labels between sites). Assign scalar traits 0 and 2, with one link for every plant and visitor. The common pooled trait distribution has T=1. W=0 and B=1, regardless of which plant receives which trait. At site 1 let A receive trait 0 and B trait 2.

| Site 2 allocation | Site 2 T | Site 2 B | Reciprocal G | Interpretation |
|---|---:|---:|---:|---|
| A=0, B=2 | 1 | 1 | +2 | aligned contrasts |
| A=2, B=0 | 1 | 1 | −2 | reversed contrasts |
| A=1, B=3 | 1 | 1 | +1 | aligned over part of trait range despite absolute shifts |

All examples have the same degree sequence and identical differentiation magnitude. In the first two, the pooled trait values are also identical; only the assignments differ. In the third, the pool's location shifts while its distance magnitude remains the same. This is why an index of diversity or its partition does not by itself determine plant-specific continuity. Even complete scalar trait alignment would not establish unchanged reproductive function. With two birds in a fixed-margin observed network, the empirical invariant-B result is a generalization of this assignment ambiguity in the particular weighted statistic, not evidence of no ecological variation.

## Biological interpretation and island boundary

The supported local bee and bird results concern conditional similarity among recorded visitors. The geographic bee comparison adds plant identity; the Zurich case extends the measurements. Bombus composition is arithmetic accounting, not a manipulation of a guild or proof of irreplaceability. The Caribbean exact enumeration illustrates a diagnostic constraint in small recorded webs: no variation in B across permissible allocations means that statistic cannot discriminate among them, not that real pollinators cannot change partners. The four variable Caribbean webs and the sole eligible floral-orientation example retain their original descriptive status. There is no inferred island-versus-mainland effect. A future test would need independent spatial replication, plant traits, observation effort and actual visitor availability to distinguish biological constraints from the recorded-network reference. No project-flora data or numerical S12 results from island were used.

## Prior literature

de Bello et al. (2009), Partitioning of functional diversity reveals the scale and extent of trait convergence and divergence. *Journal of Vegetation Science* 20:475–486. https://doi.org/10.1111/j.1654-1103.2009.01042.x

de Bello et al. (2010), The partitioning of diversity: showing Theseus a way out of the labyrinth. *Journal of Vegetation Science* 21:992–1000. https://doi.org/10.1111/j.1654-1103.2010.01195.x

Publisher article pages were checked for both references and conceptual scope. The synthetic audit extends the existing reciprocal-identity check to the weighted partition, degree-preserving trade identity and three example rows; no source downloads or ecological measurements.
