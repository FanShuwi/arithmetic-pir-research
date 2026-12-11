# Edge-specific integer histogram lifts

**Outcome.** On genuine unwrapped count queries, changing the lift separately on the two endpoints can strictly reduce the required integral polynomial degree. A native-characteristic-five target obstruction forces degree at least five for the best *common* polynomial on an explicit edge. Two different quadratic polynomials recover its target in every characteristic, on all 256 independent columns. A different edge disproves degree two even for separate polynomials, over native characteristic two. All edges at each of two audited centers admit degree at most three. This is a precise candidate criterion for the growing construction, with no proof that degree three covers its full support. The 256-label dictionary is the four-cycle local test below.

## 1. The proposed change of replies and its exact criterion

Start with the native F₃ branch on complete physical integer counts q(b)=∑bᵢδᵢ and q(b xor eᵢ). Modulo three it provides at each side w scalar rows with coefficients v_j(q,z)∈{0,1,2} on database column z. The client knows coefficients u_j on these rows (possibly different at the two roles), as well as i and the honest seed. Define r,s to count slots j where u_j v_j(q,z) mod 3 equals 1,2 respectively. Thus the native trit is r+2s modulo three. Off target the two native trits agree, whereas on the target they differ. This uses the design's coordinatewise delta identity on every seed.

Fix a public integer D. At each address the new rows are indexed by sets J of ≤D original slots and assignments t:J→{1,2}. The corresponding integer row at column z is the zero/one indicator that v_j(q,z)=t(j) for all j∈J. It uses the server's own complete count address alone. A server sends one native field sum of the database against each such row, including the empty set. For any nonnegative u,v with u+v≤D the client can read binom(r,u)binom(s,v) as an integer linear combination. Indeed, select u distinct slots contributing class one and v distinct slots contributing class two. Each assignment to their nonzero server values is determined by the client's trit coefficients; expand over these choices. This is the binomial basis for all polynomials on the nonnegative count grid that are integer-valued everywhere and have total degree ≤D: iterating the forward-difference formula in both coordinates gives integral coefficients.

For a fixed edge, form the N-by-(D+1)(D+2) integer matrix A with columns
$$
  \binom{r_L(z)}u\binom{s_L(z)}v,\quad
  \binom{r_R(z)}u\binom{s_R(z)}v,\qquad  u+v\le D.
$$
The ordering of coordinates in the script is total degree, exponent of r, then role L,R. The sharp criterion for *this histogram-polynomial readout* is eᵢ∈Aℤ^{(D+1)(D+2)}. Both endpoint polynomials can depend on the entire edge. Their values on off-target columns need only cancel in the sum, and may be large nonzero integers. More general choices within the same server row menu, or unrestricted integer row spaces, are outside this test. Restricting to a common polynomial means P_R=P, P_L=−P. A further restriction used for comparison is taking linear combinations of the two colour indicators' homogeneous Newton terms at degrees 1 through D and using the same such combinations on the left and right.

If all honest edges of the growing scheme satisfy this criterion for a bounded D, we obtain the desired all-field four messages. Let T be physical count cells and n=ceil(log₂N). Lengths are respectively T ceil(log₂(N+1)), the same, B_D, B_D, where B_D=∑_{j≤D} binom(w,j)2^j and j≤w is understood. This is O(a²) in the log of each length if log₂(T+w+2)=O(a²), a≈log log N. Both queries have the unchanged target-independent full law because the seed toggle is a bijection. The answer algorithm is identical for the two roles. It treats native data only by multiplication by bit-derived coefficients and addition. The client can compute both column signatures on its own known queries and all public labels, and solve the displayed integer system by ordinary polynomial-bit integer algorithms on known bits. For fixed D there are O(D²) columns and each entry has O(D log(w+1)) bits. The bit lengths of minors and of the needed Bézout coefficients are polynomial in N; e.g. general polynomial-time Hermite normal form with transformation recovers an explicit solution on every offered honest input and bounded-time default behavior on other inputs. All bit operations can be arithmetized. The answer and decoder use no native division or characteristic choice. For arbitrary fixed queries the answers remain linear in the native database. These are implications of the stated all-edge hypothesis, not a claim that it has been verified.

A direct obstruction for the new test: if for target i and another real column z the two counts of z at L agree separately with those of i modulo p^k, and the same holds at R, then every permitted polynomial of total degree <p^k has the same sum on z and i modulo p. This follows from (1+X)^{p^k}≡1+X^{p^k} mod p. The same argument applied to target counts at L and R lower bounds the common-polynomial degree even in the absence of another column. This is a test on actual histogram pairs, not independent random residue values. If all finite-field ranks pass, the integral check remains necessary.

## 2. Exact local lowering with overlapping physical comparison names

Take four quaternary positions. The 256 records z∈{0,1,2,3}⁴ are independent. The four masks compare adjacent **pairs** (0,1),(1,2),(2,3),(3,0), with each physical position read twice. The transmitted integer dictionary includes the empty table and all 16 keys per pair. It is a substitution into the archived four-mask local F₉ lowering polynomial, whose sample there used four binary singleton masks. Here the equality checks genuinely overlap. This example has 65 physical count cells. It does not claim the production large-parameter compiler selected these names or that this finite example saves communication (some pairs of masks already cover all four positions).

Explicitly, for equality bits λ_j and the read trits y₀,...,y₄, put η=(1,1,ι,ι), ι²=−1 in F₉, and α=∑η_j(1−λ_j), ζ=∑η_j(y₀−y_{j+1}), ξ=α y₀−ζ. The trit is the coefficient of 1 in
$$
  \mathbf1_{\lambda=1111}y₀ + 2α^{3}ξ^5+2α ξ^7.
$$
Boolean Möbius inversion gives h_A(y) with h_A=0 for |A|>2. Its native term for target i and column z is h_A(y_z) if their labels agree on all the pairs named by A; otherwise zero. These terms define the endpoint histograms. The script verifies the trit difference on every tested target/actual column. The physical counts are calculated from Boolean seeds, not set independently.

**First center.** For pair j prescribe visible-key residue c_j=(0,2,0,2)_j. For each key in {0,1}² of pair j choose the lexicographically first c_j records with that key and all unmentioned symbols ≥2. The selected lists are disjoint. Add the minimum number of lexicographically first all-spare records to make the total a multiple of three. There are 18 distinct selected records. These give physical address q(b), and all 256 toggles at this one center are tested on all 256 independent columns. Each matrix equality is over integers (by column-Hermite form). Table entries record minimum degrees for each of the three interfaces defined above.

| Homogeneous colour levels | Common arbitrary polynomial | Separate polynomials | Number of targets |
|---:|---:|---:|---:|
| 2 | 2 | 2 | 102 |
| 3 | 3 | 3 | 22 |
| 4 | 3 | 3 | 46 |
| 4 | 4 | 3 | 40 |
| 4 | 2 | 2 | 4 |
| 5 | 5 | 3 | 38 |
| 5 | 5 | 2 | 4 |

On 82 targets separate endpoint polynomials strictly beat using the same arbitrary polynomial. On the complete 16-column visible binary slice, every minimum in all three interfaces is 2. That restricted computation does not give 256 independent symbols.

**An edge with a characteristic-five common-polynomial obstruction.** For target i=(2,0,3,2) the two target histograms are (2,2),(2,7). Every common integer-valued polynomial of total degree below five has identical values there modulo five, hence cannot isolate the unit even on the target. In contrast, put
$$
 P_L(r,s)=s-2\binom{s}{2}-12rs-2\binom{r}{2},\qquad
 P_R(r,s)=-s+2\binom{s}{2}+rs+2\binom{r}{2}.
$$
The actual off-target histogram pairs (L,R) are
$$
 ((0,0),(0,0)), ((0,0),(1,1)), ((0,1),(0,1)), ((0,2),(0,2)), ((0,2),(1,0)), ((1,0),(1,0)), ((2,0),(1,2)), ((3,0),(2,2)).
$$
On each of these pairs P_L+P_R=0. On the target it equals 1. The tables in the script cover all 256 labels. The displayed weights were found by minimizing the sum of absolute coefficients and then checked exactly; minimality of the weight norm is not used. The HNF run gives a second independent set of weights. The comparison of degrees is genuinely common 5 against separate 2.

**A degree-two obstruction even for separate polynomials.** At i=0000 the four columns 0000,3000,3001,3331 have left histograms (1,4),(2,0),(2,0),(1,0) and right histograms (4,3),(1,2),(0,1),(1,0). At each endpoint separately the sums of 1,r,s,binom(r,2),rs,binom(s,2) across these columns are all even. The desired unit has odd sum. Hence no pair of separate degree-≤2 integer-valued polynomials works, even in native F₂. A degree-three integer solution on this edge appears in exact.log. HNF gives another dual modulo 60 whose reduction is exactly this four-column relation.

**Second center, both signs.** Use the two complementary 128-point checkerboards according to the parity of the sum of the four least significant bits. Both have the *same exact integer* address. Every named pair/key cell contains 8 records and the total is 128. Every target admits an actual insertion and an actual deletion from this center. All 512 signed toggles recover on the full 256-column database. The 256 insertions need degree one in every tested interface, the 256 deletions need degree two. The open, falsifiable growth question is whether the separate-degree criterion survives all genuine seeds and increasing macroblock depth. These two centers do not settle it.

## 3. What can always lift through powers of three

Let f_c(r,s)=1[r+2s=c mod 3]. With E the one-step shift on 3-periodic sequences and Δ=E−1,
$$
 Δ^3=-3EΔ,\quad  Δ^{2h+1}=(-3)^h E^h Δ,\quad
 Δ^{2h}=(-3)^{h-1}E^{h-1}Δ^2 .
$$
The second-coordinate forward difference is (E+1)Δ. Thus every bivariate Newton coefficient of f_c of total order ≥2h+1 is divisible by 3^h. Those at order 2h have 3-adic valuation exactly h−1: Δ²f_c takes only 1,−2, both one modulo three, and E+1 multiplies this residue by two. Truncation to total degree 2h agrees with f_c on the entire count lattice modulo 3^h, and degree 2h is necessary for an integer-valued polynomial doing this everywhere. Constrain a single variable and take its 2h-th forward difference for necessity. The proof uses integer binomial functions and division-free reply rows from Section 1.

For every honest edge including both signs, pick a colour for which the target changes membership and sign the difference. By the native trit identity the resulting integer vector is eᵢ modulo 3^h on *every column*. Its common row menu size is B_{2h}. For fixed h this costs only O(a²) in all four logarithms. It establishes an integral congruence, not equality in arbitrary finite characteristics or in ℤ. In a scalar bilinear black-box model the power in the width is genuine. On Boolean vectors indexed by subsets I,J of [w], the matrix f_c(|I∩J|,0) equals Z diag(Δ^{|S|}f_c(0,0)) Zᵀ with Z the unimodular subset-inclusion matrix. Over ℤ/3^h the binom(w,2h) diagonal entries at level 2h are nonzero. No factorization of width below this number exists. A submodule of an r-generated module over this finite principal ideal ring can be generated by ≤r elements (lift it to a submodule of the free rank-r module); the image of a diagonal matrix requires one generator for each nonzero entry by reducing its image modulo three times *its image*. This last black-box witness does not assert its entire Boolean product domain is used in a growing PIR instance.

There is also a modulus-tower bound directly on any honest XOR-convolution colour block already proved to have odd support. On a size M power-of-two block of this kind, the same honest address requires at least (1/8)min(M,3^{2h}) generators for its individual colour rows over ℤ/3^h. Choose the greatest power of two K≤min(M,3^{2h}/2); one coset of a K-element coordinate subgroup has odd support count. Its corresponding row and column cosets give a K-square convolution. Every unnormalised Walsh eigenvalue is an odd nonzero integer. Parseval gives sum of squares K|support|≤K². At most K²/3^{2h}≤K/2 of these integers can vanish modulo 3^h. Walsh diagonalization is invertible over the quotient ring since K is a unit. The lower bound follows from the diagonal-image argument above. This argument is conditional on a genuine odd-support convolution block (available for particular samplers/compilers identified in the previous indicator audit), not for every unwrapped count dictionary. At the first honest four-cycle center the visible rank of colour 1 for moduli 3,9,27 is 10,16,16; colour 0 gives 14,16,16. These concern individual endpoint functions. The exact two-endpoint degree-two example shows why this tower barrier need not bound the joint answer width.

## Replay and limits

Run `python -B check.py` (Python 3 with SymPy; exact run in `exact.log`). Each test avoids enumerating database values, since it checks all individual integer coefficients. The only finite support queried is the two stated centers and their neighbors, not all 2^256 seeds. The paper, repository and old artifacts have not been edited. The local proofs and exact computation here have no new Lean certification. No growth-rate claim about integer separation at bounded degree has been established.

## A multi-column obstruction in the actual residue graph

Fix any prime p and H=p^t, t≥1, and **one honest edge** with target i. Form a bipartite multigraph, with left/right bins equal to the two histogram counts modulo H at the respective endpoint. Insert one labeled edge per actual database column. If the target's two bins are connected by an off-target path, no pair of integer-valued histogram polynomials of total degree <H can give the unit. This includes long paths when the target is the only column in its paired bin. Every binomial basis value of degree <H is periodic modulo p with period H in each count, by comparing coefficients in (1+X)^{r+H}≡(1+X)^r(1+X^H). Thus the two polynomials reduce to two potentials on these bins. Along all off-target edges the left potential equals minus the right one. The entire path forces the target sum to vanish modulo p, a contradiction. An off-target path can be certified with its actual column labels; endpoint roles are essential.

For modulo-p tests with the **rectangular** basis 0≤u,v<H separately, the bridge condition is also sufficient: Pascal evaluation on 0,...,H−1 is unit lower triangular, and its tensor square spans every function on the pair of residue coordinates. Assign a component indicator with opposite signs on the two sides to realize the target. This rectangular statement concerns modulo-p membership; its monomials can have total degree 2H−2, and the indicator need not lift integrally. In characteristic three the original colour r+2s already separates the target components for H a multiple of three. Thus large prime-power obstructions of this graph type should be sought at p different from three. An unbounded sequence H on real edges would rule out the bounded-degree route without asserting a lower bound for arbitrary local row menus.

residue_paths.py constructs the graph from the 18-point seed's true integer counts used above and emits shortest path lengths rather than deduplicating target constraints. Its stored log contains the actual first path with more than one column if one exists. It tests the algebraic criterion, not a growth extrapolation.

At modulus two, 78 targets have a parallel off-target edge and a further 164 have an off-target path of length three with no parallel edge. At target 0000 one shortest path uses columns 0001, 0132, 0310 in that order. The other 14 are disconnected at this quotient. At moduli 3, 4 and 5 all 256 targets are disconnected. In particular the graph test detects many multi-column obstructions a paired-bin test misses; it does not certify integer solutions upon disconnection.
