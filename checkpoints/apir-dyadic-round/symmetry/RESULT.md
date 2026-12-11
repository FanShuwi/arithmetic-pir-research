# A square-root obstruction to banks that share a translation action

Let G=(Z/m)^r with m a power of two. For every label i in an N-dimensional independent database and every site x, suppose unit e_i belongs to the sum of the two integer row lattices at x and x+v(i). In this section the unit is a row, and a common group action below acts on the ambient row space. The result permits every edge to choose its own coefficients with full knowledge of both addresses. It also applies directly to arbitrary binary **linear** row banks with this unit-span property.

Reduce the integer rows mod 2, giving spaces L_x,R_x in V=F₂^N. Fix *any* representation ρ of G on V. Let

    U = span_{x∈G} ρ(−x)L_x,    W = span_{x∈G} ρ(−x)R_x,
    s = dim U + dim W.

**Theorem.** Let c be the dimension of the coinvariants of V under ρ. Then

    N ≤ c(s−c+1) ≤ floor((s+1)^2/4).

In particular, if L_x=ρ(x)L_0 and R_x=ρ(x)R_0, the sum of the two actual widths is at least 2√N−1. Arbitrary local changes of row basis, column symmetries mixing the database coordinates, nonsemisimple actions in characteristic two, and separate client coefficients on every edge are allowed. The same conclusion with s in place of the actual width holds under respective inclusions in two fixed transported envelopes. A necessary design test for short, unrestricted replies is therefore that the two transported spans expand to total dimension at least 2√N−1 for *every* proposed common representation.

**Proof.** Let J be the augmentation ideal of the commutative F₂-group algebra of G. It is nilpotent: if g₁,…,gᵣ generate the cyclic factors, set t_j=g_j−1. The t_j generate J, each t_j^m=0, and every product of r(m−1)+1 generators contains some t_j^m. Thus the quotient V/JV has trivial G-action and dimension c. If a submodule K projects onto this quotient then V/K=J(V/K), and iteration of the nilpotence gives V/K=0.

Fix i. After applying ρ(−x) to the honest edge condition, the vector ρ(−x)e_i lies in B_i=U+ρ(v(i))W for every x. Its orbit span M_i is a submodule, even though B_i need not be one. Modulo JV, every B_i has the same image, the image of U+W. These images contain all the coordinate classes bar(e_i) and hence are the entire c-dimensional quotient. The image of M_i has dimension zero or one, since every translate of e_i has the same class. Therefore

    dim M_i ≤ dim(B_i∩JV)+1 = dim B_i−c+1 ≤ s−c+1.

Select c coordinate vectors whose classes are a basis of the quotient. Their orbit spans together generate all V by the nilpotence argument. Summing dimensions proves N≤c(s−c+1). Completing the square gives the integer floor bound. No division by the group order or sign convention on labels is needed. For a general finite abelian p-group the same proof works in characteristic p. A putative integer construction must survive reduction at 2 for the dyadic group.

**Even rational transport with 2-adic denominators is covered.** Suppose the actual rows and edge reconstructions are integral but the common action ρ is on Q^N, with no integrality restriction on its matrices. Define U,W by transporting the rational spans of the actual banks as above and put s=dim_Q U+dim_Q W. Let Λ=Σ_{g∈G}ρ(g)Z^N. As a finite sum of commensurate full lattices, Λ is a free abelian group of rank N and is stable under the action. In V'=Λ/2Λ all physical target vectors and all actual rows have images, and every unit edge identity is preserved. The translated-back left rows lie in Λ∩U, whose image in V' has dimension at most dim_Q U; similarly for W. By construction the orbits of e_i generate Λ, so the target classes span the coinvariants of V'. This suffices in the proof above: choose a coinvariant basis among the target classes, then use nilpotence to generate V' by their orbit modules. The same quadratic inequality holds for the rational transported-envelope dimensions, with c from this lattice. Thus a rational change of coordinate basis, even of even determinant, does not evade the theorem. Rational-only solutions on the edges are a separate issue: reducing such a purported identity need not preserve a unit.

More generally for a common representation over a number field K, use the local ring at any prime above 2, a discrete valuation ring O, and Λ=Σ_gρ(g)O^N. This is a finite free O-lattice of rank N. Reduce modulo its maximal ideal to a residue field of characteristic two; the rest of the proof is unchanged. Widths are those of the actual projected bank of database rows, or bounds on its common envelopes over K.

**Representations followed by projection.** Suppose a group action instead lives on a finite-dimensional binary feature space E, followed by a fixed surjective projection P:E→V. Let K=ker P. Projected banks need not transport under any action on V if K is non-invariant. The theorem does give

    dim(E / F₂[G]K) ≤ floor((s+1)^2/4),

where s is the sum of the two *unprojected* bank dimensions, for unprojected common-translate banks. Indeed the projection E→E/F₂[G]K factors through V. In the resulting quotient the action is defined and the images of e_i still span; in the proof one may use any spanning family of targets in place of the coordinate basis (pick a quotient basis from that spanning family). A highly non-invariant loss of information in P can make this bound vacuous. For example, if a full-label table is supplied as a deliberately expensive dictionary, write c_j(x) for its cell at j. On a binary lift with basis t,e_1,…,e_N take ρ(h)t=t+Σ_j (c_j(h) mod 2)e_j and fix every e_j. Killing t is a one-dimensional projection kernel but its group span is the entire lift, since the cell evaluations are independent. Its projected singleton bank has rows Σ_j(c_j(x) mod 2)e_j, whose signed differences recover the actual units even over Z by transmitting the literal bits. The full-label table is not in the given short growing dictionary. In particular, taking integer coordinates of cyclotomic numbers need not induce an action on the N database row coordinates. A bound for such an encoding requires checking this projection condition. Pure diagonal modulation by integer signs is simpler: all signs reduce to one, so s≤width and actually c=N, forcing total width ≥N.

The result concerns the row inclusion at every supported edge, and linear replies. It does not cover arbitrary nonlinear server data functions or two low-dimensional banks with incompatible independent transport laws. It uses no quotient restriction on the decoder, unlike the earlier averaging test.

## Intrinsic test without choosing a representation

Let H⊆G consist of all translations h for which there exists an invertible binary linear map P on database row vectors carrying **every** L_x to L_(x+h) and **every** R_x to R_(x+h). The implementations P for different shifts do not have to commute, have small order, or define any homomorphism. H is a subgroup by composition and inverse. Put l=dim bound for L_x, u=dim bound for R_x, w=l+u, and E_dir=|{v(i)+H : 1≤i≤N}|. Then

    N ≤ E_dir floor((w+1)^2/4).

To see this, take the finite group of all implementing (h,P), and choose a Sylow 2-subgroup S. Its image in H is all of H: the index divides the odd index of S and is a power of two. The ordinary action ρ of S on V implements its projected translations. For any finite 2-group S, including a noncommutative one, the augmentation ideal J of F₂[S] is nilpotent. Induct on |S|: choose a central involution z (a nontrivial finite 2-group has nontrivial center), use induction in the quotient by z, and use that the kernel of the group-algebra quotient is the principal central ideal (z−1) with square zero. Thus J^M lies in that ideal for some M and J^{2M}=0.

For each represented direction coset γ choose x_γ in γ. For v(i) in γ choose t_i∈S implementing translation by v(i)−x_γ. Take all left addresses corresponding to the shifts implemented by s∈S. Then ρ(s)^{-1}e_i belongs to B_i=L₀+ρ(t_i)R_{x_γ}. The orbit module M_i is contained in B_i. In V/JV this B_i has image of dimension c_γ=dim(image of L₀+R_{x_γ}), independently of i in γ, whereas M_i has image of dimension at most one. Hence dim M_i≤w−c_γ+1. Select a basis of V/JV among the target classes, and let b_γ be the number selected in each group. Then b_γ≤c_γ. These modules generate all of V, giving N≤Σ_γ b_γ(w−c_γ+1)≤Σ_γ c_γ(w−c_γ+1)≤E_dir floor((w+1)^2/4).

Taking H=G recovers the full bound without having to posit an action in advance. More generally the desired width exp(O(a²)) forces at least 2^{n−O(a²)} distinct **target direction** classes modulo H. This test places no restriction on the information available to the decoder. Having many direction classes is only a necessary condition; it does not construct integral row banks.

**A one-dimensional projection kernel can suffice to evade the bound.** As a scope check, choose the different, expensive moment dictionary that contains the full name [n]. An integer key-cell form ℓ_j then satisfies ℓ_j(v(i))=1[j=i]. At each site return the single row with jth coefficient ℓ_j(x) modulo two, represented by 0 or 1. Each honest edge changes only the target coefficient, by exactly +1 or −1, so a seed-dependent sign recovers the database element over every native field. In characteristic two this bank is obtained from a one-dimensional covariant bank of an (N+1)-dimensional space E with basis t,e_1,…,e_N: ρ(h) fixes each e_j and sends t to t+Σ_j (ℓ_j(h) mod 2)e_j. Project by killing t. The projection kernel is one-dimensional but its module closure is all E, because ℓ(v(i)) is the ith unit. Thus no estimate in terms of dim ker P alone is valid. The full-name dictionary already charges ≥N upload cells, so this example supplies no all-message improvement for the growing dictionary.

## A filter for cyclotomic coordinates that need not have a common action

Consider one concrete escape: a right response is collected as all integer coordinates of sums of database values times a fixed per-column cyclotomic weight times ζ^{λ_z·x}, where ζ has dyadic order dividing 2^b. Each row group may have its own λ_z, fixed weights, and chosen integral coordinate functionals, and may use a smaller conductor. Put e=2^{b−1} for b≥1 and let k be the largest moment name size. For these right banks and an unrestricted left bank the honest left address x=0 gives

    N ≤ w_L + w_R Σ_{j=0}^{min(n,k(e−1))} binom(n,j).

Indeed Z[ζ_{2^b}] reduces modulo two to F₂[t]/(t^e), with ζ=1+t. For every λ_z and every genuine target i, writing i_A=Π_{j∈A}i_j, the phase at v(i) is

    Π_{A∈Δ} (1 + i_A((1+t)^{λ_{z,A}}−1)).

Every nonconstant-in-i factor contains t. Consequently every surviving product uses at most e−1 such moments, and every fixed coordinate of the phase times its column weight is a binary polynomial of degree ≤k(e−1) in i. The native binary rank of the resulting matrix of one right response coordinate, rows i and columns z, is at most the displayed Boolean monomial sum. Multiplying by its edge-specific decoder coefficient scales each row, hence does not increase that rank. Add the contributions of the w_R coordinates and the at-most-w_L-dimensional left matrix to obtain the unit matrix rank N. Coordinates in a different integral basis are integral linear combinations of the power-basis coefficients. The same conclusion over the integer setup follows by reduction modulo two.

If w_L+w_R=exp(O((log n)^2)), binomial tails force k(e−1)≥(1/2−o(1))n. Even when this filter applies, a conductor degree comparable to n can meet it without exceeding the target communication budget. It gives no obstruction to high-conductor cyclotomic coordinates or arbitrary integer rows. Interchanging the roles gives the same filter on the other bank by choosing right address zero and replacing v(i) by −v(i), since negative exponents still give units congruent to one mod t.

## Integer calibration and sharpness of the exponent

The following construction lives directly on a Boolean-moment translation graph. Let n=2k, d=2^k. Assume one full physical name U consists of the first k bits, so all of its subsets belong to the moment dictionary. The dyadic modulus m, larger than the size of the dictionary, is divisible by d. Label the records by (u,v) in [d]². For each possible initial key u, let ℓ_u(x) be its cell count obtained by integer inclusion-exclusion from the moments of x. It is a group homomorphism to Z/d, and ℓ_u(v(i))=1 if i has first key u and zero otherwise. Thus the genuine edge increments exactly the u-th of these d modular counters.

Write e_{u,j} for unit rows, second subscript mod d. For each x set

    a_u(x)=e_{u,ℓ_u(x)},                 f_j(x)=sum_u e_{u,j+ℓ_u(x)}.

The left bank consists of all d anchors a_u and f_1,…,f_{d−2}. Its f_0 is the sum of its anchors. The right bank consists of f_0,…,f_{d−2}. All are translates under the same integral coordinate permutation action. On the edge for (u,v), exactly the u-th contribution moves in any f_j. Starting from the left anchor a_u, add the differences f_j(right)−f_j(left) for j from 0 to (v−ℓ_u(x) mod d)−1. The terms telescope to e_{u,v} as an exact vector over Z at every address, including wraps. Client coefficients generally depend on the actual edge. The two actual row widths are 2d−2 and d−1; equal-width interfaces can pad. Thus the square-root exponent cannot improve for abstract moment dictionaries; at d=2 even the exact total-width lower bound 3 is attained.

For a name of size k<n/2 in the growing compiler one can fix the other n−2k bits and replicate this construction per slice. Its aggregate width is (3d−3)N/d². With k=O((log log N)²) this gives no quadratic-log width. Its value here is a calibration of the theorem, not a new efficient implementation for that compiler.

Run `python3 -B check.py`. The check enumerates all counter states in the two minimal examples. All states lift to true moment addresses by the integral Boolean Möbius transform, explicitly checked, and every target produces the specified translation. The d=2 example checks 16 exact integer identities; d=4 gives 4096. The growing proof uses no enumeration.

The modular group-algebra input is classical; see [Margolis, §4](https://doi.org/10.1365/s13291-022-00249-5). Its use here is in the bound on two different endpoint banks with a freely chosen decoder on each edge.
