# What the reciprocal plant contrast estimates

## Exact identity for scalar morphology

Let A and B denote the two focal plants, and indices 1 and 2 the two sites. Use probability measures P_A1, P_B1, P_A2, P_B2 on the weighted trait observations after the original shared-taxon exclusion. These are empirical probabilities, each summing to one. For independent draws X~P and Y~Q define D(P,Q)=E|X−Y|. Let F_P and F_Q be the respective cumulative distribution functions.

D(P,Q) = integral [F_P(t)+F_Q(t)−2F_P(t)F_Q(t)] dt.

The reciprocal contrast G = (D(A1,B2)+D(B1,A2)−D(A1,A2)−D(B1,B2))/2. Substitute the above and cancel all marginal terms:

G = integral [(F_A1(t)−F_B1(t)) (F_A2(t)−F_B2(t))] dt.

The formula also holds for weighted empirical distributions and point masses. Subtracting half the two within-distribution distances to use half-energy instead of D leaves G unchanged, because each of the four rosters enters once in each pairing. In particular, binary Bombus status gives G=(p_A1−p_B1)(p_A2−p_B2), where p is Bombus mass.

## Interpretation

Let Delta_s=F_As−F_Bs, and H_s=integral Delta_s squared = half-energy distance between the two plant rosters at site s. Then |G| <= sqrt(H_1 H_2) by Cauchy–Schwarz. If both H_s>0, G/sqrt(H_1 H_2) is a signed cosine between plant contrasts bounded by [-1,1]; otherwise G=0 and the cosine is undefined. Positive G indicates alignment, not necessarily equality of each plant's distribution between sites. Strong differentiation at each site increases the possible magnitude. A common directional shift in both plant distributions can coexist with a positive G. Thus a large mean G is not itself proof of absolute trait-distribution stability, general functional beta diversity, niche restriction, or causal plant preference. The existing primary effects are not redefined, normalized, or pooled; no empirical cosine is estimated here. A future test of contrast orientation versus separation would be a separate preregistered estimand, not a rescue of failed endpoints.

This algebraic interpretation links reciprocal matching to trait-distribution geometry. It uses the established absolute-distance/CDF and energy-distance identities (Székely & Rizzo, 2013, https://doi.org/10.1016/j.jspi.2013.03.018); no novelty claim about energy statistics. Synthetic finite-distribution checks exercise exact equality, sign reversal and the bound; no biological observations are read.
