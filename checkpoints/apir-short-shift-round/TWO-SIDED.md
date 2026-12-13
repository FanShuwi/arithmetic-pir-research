# Quadratic translations with both answers weighted by the client

The one-sided optimality in [FOREST](FOREST.md) does not extend to allowing both answer lists. Here is an exact finite example with **12** positions instead of six at quadratic directions and quadratic client coefficients. It uses nonhomogeneous polynomials. We give a protocol, an equivalence for the full-product problem with just pair shifts, a separate general bound, and finite rank checks. No result here gives a subquadratic logarithm of communication for growing $N$ at two sites.

## 1. A two-center polynomial criterion

Take $w$ signs $\lambda_i\in\{1,-1\}$, a prime $p>2$ and $K=\mathbb F_{p^e}$. Let $[w]=W$, $\chi_A=\prod_{i\in A}\lambda_i$, and take the shifts $\delta_{ij}=\lambda_i\lambda_j$ on unordered pairs $i<j$. For a multigraph $F$ on the fixed vertex set, $\partial F$ denotes the set of odd vertices and $Z^F$ the monomial with the edge multiplicities. Consider
$$
 \begin{aligned}
 P(Z)&=\sum_{|\partial F|\ge w-r} c_F Z^F,\\
 P({\bf1}+Z)&=1+\sum_{|\partial B|\ge w-s} d_B Z^B.             \tag{1}
 \end{aligned}
$$
Take $0\le r,s<w$. Input monomials need not have the same total degree. A solution gives
$$
 \sum_F c_F\chi_{W\setminus\partial F}(Y+\delta)^F -
      \sum_B d_B\chi_{W\setminus\partial B}Y^B=\chi_W             \tag{2}
$$
by inserting $Z_{ij}=\delta_{ij}Y_{ij}$ in the second line of (1) and multiplying by $\chi_W$. Thus the client at the shifted site uses coefficients of sign degree $\le r$ and at the unshifted site of degree $\le s$.

Conversely, suppose $\chi_W=A(\lambda,Y+\delta)-B(\lambda,Y)$ on **all** masks $Y$ over the prime field with those two degrees at fixed input. Consider arbitrary functions of the masks, with exactly the indicated pair directions. Write their unique reduced polynomials of individual degrees $<p$. Evaluate at $Y=\delta Z$, multiply by $\chi_W$ and average over independent uniform signs. A monomial with coefficient of sign degree $\le r$ at the shifted site becomes a multiple of $({\bf1}+Z)^F$ only if $\chi_{W\setminus\partial F}$ was present. This follows by orthogonality of the $2^w$ characters. At the other site the same argument uses $s$. The average gives (1), first as functions and then as polynomials, since translation preserves the individual degree bounds. For an input monomial restriction stable under permutations of the vertices the averaging preserves that restriction. If $p>w$, a further average over vertex permutations is allowed. This proves equivalence for the full character with these pair masks. Infeasibility with a restriction on $F$ need not imply infeasibility with other monomials or additional masks.

## 2. PIR and actual cost

For $N\ge2$ take $b=\lceil(\log_2 N)/w\rceil$, pad to $w$ blocks of $b$ bits, and use the Walsh transform of the padded database. For each frequency $z$ take $\lambda_i=(-1)^{z_i\cdot x_i}$ at the target $x$. Use the entry of the common mask at the restriction of $z$ to $\{i,j\}$ for edge $ij$. Include the constant and singleton frequencies so these projections also work when blocks of $z$ vanish. A mask entry is one prime symbol. Translate this entire common mask by the corresponding character list. The shifted site computes the first polynomial in (2) without the client factors, aggregated by their projected frequencies, with weights $\widehat X_z$. The unshifted site uses the second polynomial in the same way. The client multiplies by the indicated character values and subtracts. Walsh inversion, valid because $p$ is odd, gives $X_x$ for every seed. All coefficients, orbit averaging and the projections of **database frequencies** are public rules.

Write $M_i=\sum_{j=0}^i\binom wj(2^b-1)^j$. The two uploads have $M_2,M_2$ prime symbols, and the downloads $M_r,M_s$ native words. With $D=(M_2,M_2,eM_r,eM_s)$ the two formats are
$$
    C_{\rm bit}=\sum_{d\in D}\lceil d\log_2 p\rceil,\qquad
    C_{\rm native}=2\lceil M_2/e\rceil+M_r+M_s
      \quad\text{of width }\lceil e\log_2 p\rceil\text{ bits}.
$$
The list $D$ counts duplicates. There is one simultaneous round with no setup. The base mask is uniform and every translation is a permutation. Deterministic computations and replies with fixed scheduling preserve equality of the two distributions for any pair of targets at each fixed database, so the two complete-view TV distances and the correctness error are all zero.

For $w=12$, $r=s=2$ and $p=13$ this gives $O(N^{1/6})$ bits at fixed $e$. It is a local improvement over the degree-two one-sided limit. Fixed prime, fixed width and the earlier one-sided construction of [ODD](ODD.md) already give smaller exponents when one relaxes the direction dictionary. For 4,096 records of one $\mathbb F_{13}$ symbol each there are 79 symbols in each of the four messages, 1,172 bits densely encoded or 316 four-bit words. [two_sided.log](two_sided.log) includes an asymmetric case $w=16$, $r=2,s=4$, $p=1009$.

## 3. A bound with no graph or polynomial assumption on the masks

Let the mask be uniform on any finite abelian group, and let the shift $\delta(x)$ have degree at most two in $w$ Boolean bits. This means a sum of fixed group elements times bit monomials. Suppose
$$
             f(x)=A(x,Y+\delta(x))+B(x,Y)
$$
where the respective degrees in $x$ at fixed local input are $\le r,s$, over any field, and $f$ has a nonzero full Boolean monomial. The maps on the masks are arbitrary. A necessary condition, even at worst-target error $<2^{-w}$, is
$$
             w\le \min\{s+(r+1)2^{s+1},\ r+(s+1)2^{r+1}\}.         \tag{3}
$$
For the first bound, suppose instead that $w\ge s+1+(r+1)2^{s+1}$. Let $x=(t,z)$ with $s+1$ bits in $t$. Write $\delta(t,z)=d_0(z)+d_1(t)+\sum_j z_j b_j(t)$, putting all pure quadratic $z$ terms into $d_0$. Choose disjoint sets $S_u$ of $r+1$ indices in $z$, one for each $u\in\{0,1\}^{s+1}$. Evaluate the identity at every point with
$$
              Y=Y_0-d_0(z)-\sum_u\sum_{j\in S_u}z_j b_j(u).
$$
For each fixed $z$, $B$ sees one mask, so the alternating sum over $t$ is zero. For each fixed $t$, $A$ sees a mask independent of the bits in $S_t$. The alternating sum over those $r+1$ bits is zero too. Thus the full alternating sum vanishes. A uniform $Y_0$ gives each test the correct marginal, so by the union bound some $Y_0$ makes every test right, contradicting the full coefficient. Swap ends and negate the direction for the other bound. This extends the assignment argument of [MATRICES §2](MATRICES.md). It specializes to the exact one-sided quadratic bound when one degree is zero and the other is positive. At $r=s=2$ the necessary bound here is only 26. Higher-degree directions and general couplings are outside this argument.

## 4. Reproducing the finite systems

Use [two_sided.py](two_sided.py), which imports [forest.py](forest.py). In (1) assign a total mass to each input isomorphism type and spread it by averaging over labelings. For each type form a row indexed by all retained subgraph types with $|\partial B|<w-s$, including the empty graph. Its entry counts edge subsets of that type, with multiplicity on parallel edges. The mass condition is that the row combination equal the unit row supported on the empty graph. Indeed all labellings of a retained type receive equal weights and each orbit size divides $w!$, a unit. Conversely permutation averaging applies to any solution within the specified family. The forest recursion records the component containing the root together with all disconnected components. It joins or drops each edge to a child and canonicalizes disconnected components under rerooting. Isolates in the **retained** types can be omitted since the original vertex count is fixed.

Gaussian elimination uses the constant as the last pivot to be eliminated. A nonzero row with that pivot supplies the solution, with its full coefficient dictionary returned by the function solve. For each positive case the code re-sums the containment counts from this dictionary and tests the unit row. The first two positive systems use 84 and 284 input orbits and the dictionary digests are in the log. The dense test on 4,096 records uses a single fixed mask with all entries 5, summing over every sign pattern for each input representative. Conditional on $h$ negative signs, this computes the shifted evaluation by a permutation average. For the unshifted evaluation use every nonempty retained subforest with its edge count and number $k$ of odd vertices. Its mean sign before multiplication by the full character is
$$
    \binom{w}{k}^{-1}\sum_{j=0}^k(-1)^j\binom hj\binom{w-h}{k-j}.
$$
All 13 sign weights are tested. The explicit dense database uses the SHA-256 digest of the decimal zero-based index interpreted as a big-endian integer modulo 13. At target 2,026 the contractions are 9 and 4, returning 5. The displayed simulation evaluates these contractions by symmetry, without enumerating all labelled terms of the physical server lists. Uniform sampling in the protocol is independent of this special test mask.

At $w=14,r=s=2,p=1009$ the empty unit is absent even for the family of graphs with **at most one cycle in the whole graph**. This includes a cycle of length two formed by parallel edges. There are no loops. The forest-only rank is 1,171 on 1,199 input types. For a cycle use each dihedral orbit of lists of rooted trees on the cycle and allow arbitrary disjoint trees. The cycle has length $c\le(w+r)/2$, since at most $r$ vertices have even degree and each odd cycle vertex needs a distinct off-cycle neighbor. For retained graphs keeping all cycle edges, recurse directly on the rooted decorations. For the others, use inclusion-exclusion on which cycle edges were forced absent. Every nonempty deletion leaves a forest, permitting the same exact recursion. The final rank is 13,796 on 38,454 used low types. The reduced unit is nonzero. This is a statement about the specified input family and prime only.

An optional larger run uses only forests at $w=18,r=2,s=4,p=1009$. It is excluded from the routine replay for memory reasons. Run from this directory with

~~~sh
python3 -B two_sided.py large
~~~

The expected result in [two_sided_large.log](two_sided_large.log) is the absence of the empty unit with rank 12,126 on 12,897 input types. None of the negative checks concerns arbitrary graphs, small-error reconstruction in that system, or interactive protocols.
