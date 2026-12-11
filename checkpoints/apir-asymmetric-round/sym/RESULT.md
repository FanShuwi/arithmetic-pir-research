# Cyclic-asymmetry test on honest initial lookups in the pinned compiler

**Result.** With adjacent paired blocks and the power basis, an invariant honest physical mask can already have a genuinely asymmetric row after the first unary lowering. For infinitely many initial sizes the defect occurs on at least (2/9−o(1))·3^m pair-deficit vectors. Here the number of initial blocks is 2m, all equal length ≥2. The density is with respect to pair-deficit vectors, which count distinct classes of physical target masks. This test does not provide a prime-power bin path, a factorized endpoint decoder or a lower bound on the final integer degree. Later row additions can change a row value. An equivariance proof at the end would have to account for those additions.

## Honest formula

Take n divisible by the initial block size with an even number 2m of blocks. Such scales grow without bound, e.g. n=2^s for large s. Write θ for the class of t in the pinned degree-m auxiliary field E over F_3, π for projection to the constant coordinate, and z for the all-zero record column. At the first unary lowering write φ=π∘P_1. The archived identity on a marked physical target with pair deficits a_j in {0,1,2} is, when α=Σ_j a_j θ^j ≠ 0,

    F(λ,y)=φ(y_empty−ζ/α),
    ζ = Σ_j θ^j (2y_empty − y_{B_{2j}} − y_{B_{2j+1}}).

Here λ records agreement with z. For each pair choose a_j blocks to disagree in, giving a genuine target realizing α. Every element of E is represented. In the application F is the intermediate design at its honest ternary entries; P_1 is evaluated at the indicated extension-field argument as a *formal* polynomial, without replacing its input by a ternary function. The equality uses λ_[n]=0 when α≠0 and uses the actual compiled expression.

Choose two distinct nonzero block strings A,B. For mask c=1 take a single represented index repeating the block pair (0,A). For mask c=0 take the three represented indices repeating (0,A),(0,B),(A,A). Both masks and z are invariant under cyclically permuting the *pairs*. At the column z the three lookup trits (y_empty,y_odd,y_even) are respectively (1,1,0) and (0,2,0). Both give ζ=w=1+θ+⋯+θ^{m−1}≠0, and y_empty=c. Thus every lookup appearing above is induced by the same genuine count seed for all comparisons with that mask. For each marked target, flipping its bit in that physical mask gives a legitimate query edge with this endpoint.

Rotating the pair deficits is the linear map G(α)=θα+(1−θ^m)L(α), where L takes the coefficient of θ^{m−1}. On L(α)=0 it simply multiplies by θ. Writing x=w/α, the defect is then

    D_c(x)=φ(c−x)−φ(c−x/θ),    L(w/x)=0.

At least one of D_0,D_1 is nonzero as a function on E. Otherwise φ is invariant under both homotheties v↦av and v↦av+1−a where a=1/θ. Their quotient gives the translation by 1−a; conjugating it by powers of the first map gives translations by (1−a)a^j. These span E over F_3, since a has degree m, so φ would be constant. But P_1(c)=c over F_3 and π(c)=c. Here m>1.

## Quantitative restriction to the no-wrap hyperplane

For h≥2 the degree-gap word equations for unary D=1 annihilate the weight of each one-letter nonblank 3^j, since its digit sum is 1<h. The blank has weight one, so P_1 is precisely the small-input code polynomial. The lexicographically first ternary generator of weight at least 2h−1 is the word of length 16h+4 with 2h−1 trailing ones, all other entries zero. (Writing its coordinates in the reverse order just interchanges the prefix and suffix.) On substituting constants zero in the other coordinates, distance to any codeword is distance to the length-(2h−1) repetition code. The polynomial reduced in the remaining 2h−1 letters has each individual degree at most 2. Substitution of the consecutive Frobenius inputs gives P_1(X)=U(X)^{3^s} with s=16h+4−(2h−1), deg U ≤ 3^{2h−1}−1. Since π equals Tr(κ·) for some κ, the outer Frobenius can be absorbed in κ. This reduces the pole-degree budget; it makes no Boolean or ternary reduction on the virtual input X.

Let c be as above and Q=3^m. We have D_c(x)=Tr(R(x)) with R polynomial of degree ≤J=3^{2h−1}−1 and R(0)=0. Modulo equality of traces replace each b x^{3j} by b^{3^{m-1}} x^j until every nonconstant exponent is prime to three. The resulting R has at least one nonconstant term, since D_c is not identically zero. Similarly L(w/x)=Tr(C/x) with C≠0. Expanding 1[Tr(C/x)=0] (1−1[Tr(R(x))=0]) by the three additive characters of F_3 gives

    #{x≠0 : L(w/x)=0, D_c(x)≠0}=(2/9)(Q−1)+O((J+2)√Q).

Indeed the constant term of the Fourier expansion is 2/9. For nonzero (u,v) the phases are uC/x + vR(x). If u is nonzero, the simple pole at 0 rules out an Artin–Schreier coboundary plus constant. If only v is nonzero, the reduced degree prime to three at infinity does the same. The rational-function Weil bound on the projective line gives absolute value O((J+2)√Q) in all cases. Dropping the possible extra point x=0 or infinity changes a sum by O(1). See the rational-function statement as Theorem 5 in [Tracing AG Codes: Toward Meeting the Gilbert–Varshamov Bound](https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.68/LIPIcs.ICALP.2026.68.html#S2.SS2).

The specified small fixed ε in h=⌊2εm⌋ can, as required for the original degree bound, be taken with 16h+4≤m for large m. Even 2h−1<m/2−ω(1) suffices here. Thus J=o(√Q). Inverting x↔w/α gives the asserted density of genuine defects at the first lowering, with both sides evaluated on the same unchanged physical query and z. Distinct α can have different numbers of actual binary marked targets; no assertion about density under a uniform binary marked target is needed or implied.

## No common rotational subgroup of order three or more at this stage

The two masks above are fixed independently of the shift size. For a shift by s pair positions (1≤s<m), restrict α to the span of 1,…,θ^{m−s−1}; on this codimension-s space the shift is multiplication by θ^s. Write a=θ^{−s}; a≠1 by the degree of θ. If both D_c(x)=φ(c−x)−φ(c−ax) vanish identically, the same homothety argument gives invariance under translations by (1−a)F₃[a]=F₃[a]. This group contains 1 whether or not a has full degree. For at least one c the discrepancy is nonzero. The no-wrap constraints on w/x have s independent trace duals. Expand their indicator by the average over 3^s additive characters. Every nontrivial combination has a nonzero simple-pole coefficient at zero; the normalized absolute coefficient sum in this expansion equals one. The previous proof now gives the uniform estimate

    # genuine no-wrap deficits changed by a shift of s
        = (2/3^{s+1})(Q−1) + O((J+2)√Q).

If h≤m/16 and s≤m/3, the main term is at least of order 3^{2m/3} while the error is O(3^{5m/8}), so the count is positive for all sufficiently large m. Any subgroup of the m-cycle of order d≥3 contains the shift by s=m/d≤m/3. Thus the intersection of the rotational stabilizers of the two evaluated first-stage functions has order at most two. For any fixed odd prime p dividing m, one of these two honest masks has no nontrivial subgroup of p-power order in its stabilizer; that mask can depend on p. Taking inverses also handles the opposite rotations. The argument uses literal rotation of paired physical blocks and its action on ordered deficits. It neither bounds the full stabilizer for arbitrary permutations nor the eventual integer menu degree.

## Exact calibration

Run `python -B first_row.py` (Python with SymPy). The calculation uses m=48 and h=2 as a local parameter check. The irreducible is generated by lexicographic search and checked with SymPy. Multiplication uses packed integer convolution followed by ternary reduction; every field inverse used is checked by multiplying back. The row is built directly as the reduced cardinal interpolator on the repetition code, composed with Frobenius in the 33rd, 34th and 35th slots, and then projected onto the pinned constant coordinate. In particular (c=0,α=1) changes from 0 to 2 under α↦θ, and c=1 also has explicit failures. See `exact.log`. The finite calculation is a one-layer calibration, not an executed full growing compiler.
