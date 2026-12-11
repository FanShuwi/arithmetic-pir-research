# A common translation action even obstructs repairing rare bad seeds

Here success on an edge means the binary unit belongs to the sum of the two reduced banks. The possibility of an odd *integer* multiple implies this binary success. Define p_i as its probability for uniform x on the true edge of target i. Suppose every address translation has a simultaneous linear implementation on both bank configurations over F₂ as in the [intrinsic symmetry theorem](RESULT.md). If w is the sum of the two width bounds, then

    min_i p_i ≤ floor((w+1)^2/4)/N.

The bound has content even without zero-error recovery. For a short family w=2^{O(a²)}, there is a target for which at most 2^{−n+O(a²)} of the honest seeds admit binary recovery, hence at most that many admit an odd integer scale. This conclusion concerns the least well-served target. No assertion that most targets are bad is needed or justified.

Take the Sylow 2-group S implementing all translations, with its action ρ on V=F₂^N and its surjection to G. Let J be its augmentation ideal. If some p_i=0 we are done. Otherwise in V/JV every unit class belongs to the image of L_0+R_0, since each target has some successful translate. Call its dimension c; it is the dimension of the whole quotient. For a lift t_i of v(i), let B_i=L_0+ρ(t_i)R_0 and M_i=span{ρ(s)e_i:s∈S}. The image of B_i has dimension c and that of M_i has dimension at most one. Therefore

    dim(B_i ∩ M_i) ≤ w−c+1.

For each successful s projecting to x, ρ(s)^{-1}e_i lies in this intersection. The following rank average also handles repeated representatives of one orbit vector. Choose group elements taking e_i to a basis of M_i, and apply one uniformly random common group element to this entire basis. It is still a basis. Each vector now has the law of a uniform orbit point; the fraction of that law in B_i is at least p_i. The number inside B_i cannot exceed the intersection dimension. Consequently p_i·dim M_i≤w−c+1. Finally select c units forming a basis of the quotient. Their full orbit modules generate V by nilpotence of J. Summing their dimensions yields N min_i p_i≤c(w−c+1), and optimizing c proves the claim. The same argument works with the dimensions of two fixed transported envelopes in place of w.

This bound also explains a restriction on common public offset lists: stacking any fixed list of translated banks preserves every preexisting simultaneous translation symmetry of the complete configurations (the address group is abelian). For full covariance, simply making an odd scale available on a 2^{−O(a²)} fraction for every i is already impossible at the requested width, before one pays for any list.

**Sharp calibration at width one.** When the singleton moments are available, take the parity of the n singleton registers to get π(x)∈F₂^n. The left role sends X_{π(x)} and the right has zero rows. The left bank is transported by the label permutations j↦j+π(h); the right bank is invariant. Each i has exactly p_i=1/N, with honest i-edges and arbitrary outer dyadic modulus. The formula is an integral partial protocol, giving scale 1 on its specified slice and 0 elsewhere. It attains the displayed probability bound at w=1. See the exact small check in [density.py](density.py).
