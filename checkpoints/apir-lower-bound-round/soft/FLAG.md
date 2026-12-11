# Weighted two-endpoint thinning

All logs are binary. Keep the original conditional query laws; sample the target uniformly. Over the native binary field let an honest edge for target i have endpoint row spaces U,V with e_i in their sum. Write r=dim U, s=dim V, c=dim(U∩V), d=max(r,s)−c. Let ell≥1 bound endpoint ranks, not database or query lengths. Fix t≥3. For a finite set H of queries of either specified server b put

    S_H(t) = E[1_{Q_b in H} 2^{−(d−t)_+}].
    L_H = log₂(N S_H(t)/(64 ell)).

For every k≥1 and S_H(t)>0,

    L_H ≤ (log₂ |H|)/k + log₂ binom(t+k,k) + 7 log₂(t+k).       (1)

In particular when L_H≥c₀ log₂(t+2), log₂|H|≥Ω(L_H²/log₂(2+t/L_H)). This is an intrinsic tradeoff with the rank contributed beyond the bilateral intersection, which may vary with both queries. There is no assertion that every scheme has favorable S_H. Ordinary Ragavan also applies, so one can always take the better estimate.

## The thinning

Select a public random set J, placing each coordinate in it with probability 1/(4 ell). Pick ell independent random linear functionals with zero coefficients on J and independent fair coefficients outside. Denote their first j rows by Φ_j. At a local S of dimension r_S use S∩ker Φ_h with h=(r_S−t)_+, replacing it by the zero bank if its dimension exceeds t. This gives a well-defined function of each site's own query and the public objects, even at an address incident to many target edges.

Fix one honest edge and let W=U+V. Every information set of columns for W contains i, since otherwise its restriction kills the nonzero e_i. Fix one such set of size dim W≤2 ell. Conditional on i∈J, with probability at least 1/2 all its other columns lie outside J. Then the projection of W outside J has kernel precisely ⟨e_i⟩. Conditional on any such J, the rows of Φ restricted to W are therefore independent uniform functionals on W/⟨e_i⟩. Write h_U=(r−t)_+, h_V=(s−t)_+, and H₀=max(h_U,h_V). There is nothing to prove if H₀=0.

If e_i is in at least one endpoint, use the decomposition e_i+0 in the appropriate order. It survives whenever the two banks are not erased. In the quotient, each endpoint rank falls by at most one. For a side with h_S>0, the failure probability of full prefix rank is less than 2^{h_S−(r_S−1)}=2^{1−t}, by a union bound over nonzero combinations of rows. Both banks survive with probability at least 1−2^{2−t}.

Otherwise C=U∩V embeds in the quotient with its original dimension c. Choose u+v=e_i; the common image of u,v in the quotient is outside C. On that quotient the intersection of the two projected spaces is exactly C+⟨ū⟩: equality follows either by lifting or by the dimension formula. Put h*=min(H₀,c) and fix a basis of C. The first h* rows restricted to its first h* basis columns give an invertible square with probability at least 1/4. Indeed its probability is the product of 1−2^{-j} for 1≤j≤h*, which for h*≥2 is at least (1/2)(3/4)(1−Σ_{j≥3}2^{-j})>1/4. This event makes the C-rank for each relevant prefix h exactly min(h,c).

Require Φ_{H₀}(u)∈Φ_{H₀}(C). Given the square event this has probability 2^{−(H₀−c)_+}: ū is an independent basis direction. If it holds, one z∈C makes both u+z and v+z satisfy their own local prefixes. For h_S>c the remaining r_S−c−1 complementary basis columns of that endpoint still have independent uniform images, independent of the conditions on C and ū. Modulo the c-dimensional image they fill the remaining h_S−c rows except with probability less than 2^{h_S−c−(r_S−c−1)}=2^{1−t}. When h_S≤c the prefix already has full rank. Both endpoints thus escape erasure with probability at least 1−2^{2−t} conditional on alignment. Combining factors, for the original fixed edge the unconditional success probability is at least

    (1/(4 ell)) · (1/2) · (1/4) · (1/2) · 2^{−(d−t)_+}.

This also lower bounds the easier one-sided and H₀=0 cases. Averaging over true edges whose b-query lies in H fixes one deterministic public set and flag giving true successful mass at least S_H/(64 ell). There is no additional message and no requirement that on failure the auxiliary banks still form a PIR scheme.

## Transfer to upload

Use Ragavan v2, Lemmas 11.3–11.6, Corollary 11.7 and Lemma 11.8, on the same N positions and original query distribution, but give each site the above bank of width ≤t. For clarity on the partial-success modification: fix linear decompositions on each successful edge, choose arbitrary vectors elsewhere. The initial multilinear polynomial vanishes on every bank over H. Intersect *each* alternating derivative nonvanishing event with the SAME successful-edge event above H. The initial probability is zero, the last is the successful mass. A positive increment at stage r requires a target in the exceptional set of Lemma 11.6 at the stage's site, using only edges with a real decomposition. Drop the success event when upper-bounding the probability of membership: the original uniform target is independent of this physical query. The exceptional-set bound is unchanged, since it only counts targets witnessing a correct decomposition and a specified derivative transition. Summing the increments and choosing the interpolation degree as in Corollary 11.7 proves (1). This proof never conditions the original privacy guarantee on success.

For the hard cutoff d≤D on mass γ take t=max(3,D). With H the entire query support, S_H≥γ. For entropy, choose H by a self-information threshold 2 H(Q_b)/γ *before* thinning; the eligible mass above H is at least γ/2 and log₂|H|≤2 H(Q_b)/γ. A threshold on actual bit length gives the same conclusion up to the additive constant from counting all strings of bounded length, without a prefix hypothesis. Fixed lengths in native F₂ are counted directly. In particular if ell=N^{o(1)}, t=O(log N), and γ≥N^{-1+ε}, each worst upload is Ω_ε(log² N), also depending on the constant in t. Constant γ gives the same order for the entropy and mean length of each individual query. The companion fixed-size thinning proof improves N/ell to order N(D+1)/(ell+1) with output rank 3D+8 in this hard-cutoff version.

More generally, allow each site a finite menu of locally specified subbanks. If on mass γ some pair of choices succeeds with d≤D, independently pick one menu entry per named address once. For menu sizes at most m₁,m₂ the expected successful mass is ≥γ/(m₁m₂). Fix the local choices by averaging, then apply (1), reducing the logarithmic effective target count by at most log₂(m₁m₂). A menu can vary with its local query, and a proving pair of choices can originally depend on the full edge. This argument does not assume that the server is told which choice works. Applied with any public restriction of the database under which K selected target functionals remain independent, the same proof works with K in place of N and the restricted row spaces: first extend those independent functionals to a basis and if needed fix the remaining database coordinates to zero. Query laws for the retained targets are precisely the original ones.
