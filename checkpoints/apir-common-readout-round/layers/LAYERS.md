# Transvection queries with global syndromes weighted by original labels

Fix the binary-label family of [the matrix query](../mv/RESULT.md). Write $N=2^k$, $a=\log_2 k$, $D=\lceil2\log_2(k+2)\rceil$, $d=\sum_{j<D}\binom{k}{j}$, $m=\prod_{p\le D}p$, and $P_p$ for the greatest power of $p$ at most $D$. Use all monomial coordinates $u_z$ through degree $D-1$, including 1. The CRT residues are $s_{iz}\bmod p=[P_p\nmid |z\oplus i|]$. The pair of whole matrix queries gives transformed points $Q u_z$ and $Q u_z+\lambda s_{iz} Q u_i$. Every matrix invertible at all odd prime factors is a possible left mask, with at least one corresponding honest unit $\lambda$.

For each of $B$ linear projections to $\mathbb Z/m$, each of its $m$ colors, and each monomial of degree at most $b$ in the original binary label $z$, send the weighted sum of native database entries in that color. A single row sums over all shards. Set $W=\sum_{j=0}^{\min(b,k)}\binom{k}{j}$. With role tags and potentially different menus, the four lengths of the complete bank are

$$
1+\lceil d^2\log_2 m\rceil,\qquad 1+\lceil d^2\log_2 m\rceil,\qquad BmW,\qquad BmW.
$$

The four logarithms are $O(a^2)$ for $b=O(a)$, $B=2^{O(a^2)}$. The operations on public indices compile to Boolean circuits and then to arithmetic on bits. The weighted sums are integral. Enumerating the bank and records, and multiplying the matrices, costs polynomial time in $N$ for uniformly generated menus in this regime. Both roles use the same circuit. Whole-query privacy follows from the matrix sampler's exact fixed-fair-slot permutation.

**Theorem.** For all sufficiently large $k$, the decoder fails on an honest seed already at the target $i=0$. More generally it suffices that $\log_2 L=o(k)$ and $b=o(k/(\log k)^2)$, where the public catalog of possible Fourier frequencies has size $L$. For the displayed fixed projection menus one can use $L\le 2Bm$. The result allows arbitrary joint decoding and mask-dependent rows contained in the indicated integer banks. No assumption of uniformity on honest matrix states is needed.

## One mask testing every middle layer

Set $G=(\mathbb Z/m)^d$, $S_h=\{z:|z|=h\}$, and $M_h=\binom{k}{h}$. Temporarily draw every entry of $Q$ independently uniformly modulo $m$. This draw serves to prove existence. For distinct nonzero labels the vectors $A_z=Q(u_z-u_0)$ are pairwise independent uniform in $G$. The differences from $u_0$ have distinct nonempty Boolean supports, and every pair has an integer minor of determinant $\pm1$. Each matrix row therefore maps onto both residues jointly.

On $S_h$, let $\phi_1,\ldots,\phi_w$ be an orthonormal basis for the restrictions of multilinear complex polynomials of degree at most $b$, using the uniform probability measure. Then $w\le W$ and $\sum_j|\phi_j(z)|^2=w$ for every $z$ on this layer. Indeed, both the space and its measure are invariant under coordinate permutations. The orthogonal projector has constant diagonal on the orbit, and the normalization of the basis gives its value.

Let $V$ evaluate $\chi_\eta(A_z)\phi_j(z)$, with rows $z\in S_h$ and columns $(\eta,j)$ for the $L$ distinct characters in the catalog. Orthogonality of characters gives $\mathbb E[V^*V/M_h]=I$. For evaluation rows $v_z$ the matrices $v_z^*v_z$ are pairwise independent across $z$. Their individual means may differ, and each matrix has squared Frobenius norm $(Lw)^2$. Subtracting the individual means and using zero cross-covariances yields

$$
\mathbb E\|V^*V/M_h-I\|_F^2 \ \le\ (Lw)^2/M_h .
$$

Rank deficiency forces this squared norm to be at least one. For $\lceil k/4\rceil\le h\le\lfloor k/2\rfloor$, $M_h=2^{\Omega(k)}$, for example by $\binom{k}{h}\ge(k/h)^h$. Also $\log W=o(k)$ since $W\le (b+1)k^b$. A union bound over at most $k$ layers makes the probability of any failure $2^{-\Omega(k)}$. Meanwhile a uniform $Q$ is invertible at all odd primes with probability at least $1/m=2^{-o(k)}$, by the invertible-matrix product formula and $\log m\le D\log D$. Some supported $Q$ therefore has all the asserted ranks. Fix it and take any honest seed above it. The remainder works for the unit $\lambda$ from that seed.

## Recovering the equation at weight zero

If $e_0$ is in the complex row span of the two received banks, translate both transformed points by the common target point $Q u_0$. There are then functions $f(A,z),g(A,z)$ in the span of the products $\chi_\eta(A)z_J$, $|J|\le b$, such that

$$
 f(0,0)+g(0,0)=1,\qquad
 f(A_z,z)+g(A_z+\lambda s_{0z}Q u_0,z)=0\quad(z\ne0).
$$

Write $s(h)=s_{0z}$ on $S_h$. Translation of the $A$ argument preserves the character span. Thus full rank on a middle layer forces the stronger identity

$$
 f(A,z)+g(A+\lambda s(h)Q u_0,z)=0
 \quad\text{for every } A\in G,\ z\in S_h.
$$

This uses the restriction space on the layer, so nonuniqueness of polynomial coefficients on the slice causes no difficulty. Hold $A,s$ fixed. The slice average of $f(A,z)+g(A+\lambda s Q u_0,z)$ is a polynomial in $h$ of degree at most $b$. Indeed the average of $z_J$ on $S_h$ is $\binom{h}{|J|}/\binom{k}{|J|}$. At $h=0$ this polynomial equals the original expression at $z=0$.

Let $s_*$ have residue 1 at every prime, and let $s_p$ agree with $s_*$ except for residue 0 at $p$. Each occurs on more than $b$ distinct middle layers. For $s_*$ choose prime $h\in[k/4,k/2]$. For $s_p$ choose $h=P_p r$ with $r$ prime in $[k/(4P_p),k/(2P_p)]$. The selected primes exceed $D$ for large $k$. The prime number theorem gives $\Omega(k/(D\log k))$ primes in each interval, uniformly over $P_p\le D$: the bound $\pi(2x)-\pi(x)\gg x/\log x$ holds for every sufficiently large real $x$. As $D=O(\log k)$, this exceeds $b$. [Prime number theorem, Chapter 6](https://pub.math.leidenuniv.nl/~evertsejh/ant20-6.pdf)

Interpolation at weight zero gives

$$
 f(A,0)+g(A+\lambda sQ u_0,0)=0
 \qquad(A\in G,\ s\in\{s_*\}\cup\{s_p:p\mid m\}).
$$

Comparing these identities makes $g(\cdot,0)$ invariant under translation by each $\lambda(s_*-s_p)Q u_0$. By CRT, $\sum_p(s_*-s_p)=s_*=1\bmod m$. Therefore $g(\lambda Q u_0,0)=g(0,0)$. At $A=0$, $s=s_*$ the displayed identity contradicts the required target value one.

## How far this test extends in the degree

A longer interval contains many more usable layers than the prime witnesses above. Every $P_p$ exceeds $\sqrt D$: for $p\le\sqrt D$, maximality gives $P_p>D/p$, and for larger $p$ use $P_p=p$. The prime number theorem and partial summation give

$$
 \sum_{p\le D}\frac1{P_p}
 \le \frac{\pi(\sqrt D)}{\sqrt D}+
       \sum_{\sqrt D<p\le D}\frac1p
 =\log 2+o(1)<1 ,
$$

where the logarithm on the right is natural. For the reciprocal sum one can integrate $\pi(t)/t^2$ from $\sqrt D$ to $D$; the boundary terms tend to zero and the uniform relative error in the integral tends to zero. In an interval of length $H$, at most $H\sum 1/P_p+O(\pi(D)+1)$ integers are divisible by a forbidden power. For $s_*$ apply this to $h\in[k/4,k/2]$. For $s_p$ apply it to $r$ in $h=P_p r$ on the corresponding interval, excluding the powers for primes other than $p$. Coprimality with $P_p$ gives exactly the required residues. Every relevant shift therefore has at least $c k/D$ central layers for some absolute $c>0$, uniformly for large $k$.

Thus $b=o(k/\log k)$ still fails for $\log L=o(k)$. For the complete transmitted bank one can quantify a stopping cost. If $b\le c k/(2D)$, then $\log W=o(k)$ by the binomial bound $W\le (ek/b)^b$ for $1\le b\le k/2$. The same Gram argument still succeeds for $\log_2 L\le k/32$, since the middle layers have size at least $2^{k/4-O(1)}$. Otherwise either the catalog of the fixed projections is exponentially large (hence $Bm$ is exponentially large), or $b>c k/(2D)$ and $\log W=\Omega((k/D)\log D)$. For the displayed complete fixed-menu bank, success therefore requires the logarithm of its physical width to be at least $\Omega(k\log\log k/\log k)$. This last counting statement is specifically for sending the displayed $BmW$ entries. A succinct family of high-degree label functions may be much cheaper than sending all monomials up to that degree.

## Consequence over native fields

The bin-and-Boolean-monomial matrix is integral. Its complex row span misses $e_0$. Rational row reduction gives an integer kernel vector whose target is a nonzero integer. The zero database and that vector yield identical full physical replies in every characteristic outside the finite set dividing that target, and over the corresponding extension fields. This disproves all-field, every-seed correctness even for arbitrary nonlinear joint decoding. The asymptotic proof alone does not specify whether 2 or 3 is exceptional.

A short per-mask bank whose frequencies over all masks have a huge union remains open. So does a low-dimensional bank of rows with genuinely high interaction between the original label and the mixed point. Transporting a public probe by $Q^{-T}$ merely reproduces its original, mask-independent value at $Qu_z$ wherever $Q$ is invertible. Any proposed adaptive bank still needs an identity on both physical endpoints.

## Cross-check with the independently archived shared-data transformation

The [shared-data construction at 16caae7](https://github.com/FanShuwi/arithmetic-pir-research/blob/16caae7d15a96d7ff1e60468afdb7d3998aa819b/checkpoints/apir-shared-symbolic-round/shared-data/IDENTIFICATION.md) reserves $2\lceil\log_2 N\rceil$ physical database positions $Z$, runs the original servers on $X-BZ$ where the reserved rows of $B$ form an identity, and transmits $Z$ split between the roles. We checked the target identity and the projection statement directly: on $X=BY$ the old inputs vanish; any unit decomposition restricted to $Y$ has the two disjoint projections forced by the two blocks of $B_i$. This makes the selected row identify an ordinary target while leaving the named query private.

There is a separate check for the present unsuccessful candidate. Even revealing this many arbitrary excluded records to the client cannot repair it. In the Gram proof select a mask with $\|V^*V/M_h-I\|_F<1/4$ for every middle layer, using the same second-moment bound with factor 16. Each deleted row contributes at most $Lw/M_h$ to the operator norm of the normalized Gram matrix (the full squared row norm is $Lw$). Deleting any $t$ wrong records thus preserves full rank on all layers provided $tLW<\tfrac12\min_h M_h$. This holds for $t=2\lceil\log_2 N\rceil$ in the candidate regime. The full interpolation proof goes through for the thinner observations: the restriction space is tested by the surviving points, and full rank recovers its identity on the *whole* slice. Equivalently, the integer kernel witness can be supported outside the $t$ excluded records. The deleted set can even be selected after the mask, independently of the database values.

For any reserved set choose an ordinary target $i$. Recenter labels by $z'=z\oplus i$: the public source differences still give pairwise unimodular minors after flipping the signs of the coordinates with $(u_i)_j=1$, and multilinear polynomials of degree at most $b$ in $z$ stay in the same degree in $z'$. The CRT displacement remains a function of Hamming weight. Hence the witness can be chosen with $Z=0$ and $X_i\ne0$. On this witness the shared-data transform feeds $X$ itself to the old candidate and appends zeros, so it cannot cure the information loss. This does not assert that forcing identification on a *correct* short protocol makes it long or incorrect.

## Finite certificate, with a check in every native characteristic

Use $k=48$, $m=30$, $(P_2,P_3,P_5)=(4,3,5)$ and all monomials through degree four. Here $D=5$ is a finite parameter choice with $\operatorname{lcm}(4,3,5)=60>48$. This is a separate exact instance of the query template. It does not instantiate the asymptotic prescription $D=\lceil2\log_2(k+2)\rceil$ at $k=48$. Take the zero target, all $d$ individual coordinate projections, all 30 bins for each, and all 49 public weights $1,z_1,\ldots,z_{48}$ in every bin on both sides.

Split the 48 label bits into groups of sizes 23 and 25, and let $j,l$ count the ones in each group. Use the identity for $Q$, replacing its constant-coordinate row by the covector that evaluates to $1+j+\gamma l$ on $u_z$. This is unimodular and $Q u_0=e_{\varnothing}$. All nonconstant-coordinate rows are unchanged by the target shift. They are ordinary Boolean monomials $z_T$ through degree four, so their two potentially nonempty bins, multiplied by the supplied weights, are tested by the ordinary monomials through degree five. The distinguished row changes its residue from $1+j+\gamma l$ to $1+j+\gamma l+\lambda s(j+l)$ modulo 30.

A database constant on each of the $24\cdot26=624$ orbits is real data on all $2^{48}$ independently addressable positions. Fixing $e,f$ specified bits to one in the two blocks leaves $\binom{23-e}{j-e}\binom{25-f}{l-f}$ records in the orbit. Multiplying by the corresponding residue indicator gives the distinguished row equations. Thus a kernel certificate in the compressed columns checks *all* actual physical rows. Failure to find a certificate on this restricted test space would be inconclusive.

For $\gamma=7$ a database supported on 72 orbits has zero integer readings at both endpoints simultaneously for **all eight CRT units**. Its target is
$$
1236898226676420000=2^5\,3^3\,5^4\,7^3\,11^2\,17^2\,19^2\,23^2.
$$
The largest signed integer coefficient has 76 bits. This gives failure in every characteristic outside that eight-prime list. For **each** prime on the list, the exception check gives a true-mask database with target 1 and both full packets zero, for every possible unit at its chosen left mask. For 11,19,23 the databases are supported on a smaller face of the same 48-bit cube. Coordinates that use a frozen variable contribute either zero or the unchanged weight from the zero bin. At 2 the chosen $\gamma$ is 1; at 3 it is 7. The honest left mask, database and unit-specific certificate may differ between characteristics. Prime-field witnesses persist in every extension. Hence this fixed physical coordinate-and-linear-label menu fails **in every finite field** at this instance. The growing theorem above quantifies the failure of the all-field guarantee and has its own independent proof.

[Modular orbit computation](certificate.py) · [Integer lift and full verification](integer.py) · [All eight exceptional primes](exceptions.py)
