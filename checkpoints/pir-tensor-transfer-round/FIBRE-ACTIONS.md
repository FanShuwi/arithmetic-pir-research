# A small description even with exponentially many moved blocks

In [ROUTING](ROUTING.md) a server may choose a very large permutation group as a function of the whole database, apply one uniform element to all the marked letters and send a plan. In [TRANSVERSALS](TRANSVERSALS.md) there is a polynomial lower bound with primitive local actions, but a large number of blocks in the local actions costs the counting argument there a large factor. In particular, the first group one might try next is a huge array of lamps, permitting data-dependent bit flips at individual locations and a regular shift of the locations. Neither the group nor its permutation description would have to be sent.

**Result.** Even with an unlimited number of blocks the uniform-action construction with two successive abelian layers needs worst-case traffic $\Omega(N^{1/3})$. This includes arbitrary correlations between the actions at different positions, even different local groups or different groups for different databases. There is an extension to nonabelian actions and to exposed mixtures with statistical losses below. This result is about how a lookup is realized by the adaptive template, not a lower bound on group computation time or on general PIR.

## A criterion on the two marked blocks

Use $r$ input bits, finite coordinate alphabets $\Omega_j$, marked letters $v_{j,0},v_{j,1}$, a group $A$ acting coordinatewise, $s_j=\lceil\log_2|\Omega_j|\rceil$, $s=\sum_j s_j$, $S=2+s+r$. Write $v(x)$ for the marked tuple and $\mathcal T=\{x:v(x)\in A v(0)\}$. The last position may be frozen to zero, in which case the unit vectors below range only over unfrozen positions.

Assume that at each coordinate there is an invariant partition. Denote the two marked blocks by $C_{j,0},C_{j,1}$. They may be the same. Impose the following conditions.

1. Every element stabilizing $C_{j,0}$ setwise also stabilizes $C_{j,1}$ setwise.
2. In fixed identifications of those two blocks, whenever one is carried to another (including itself), the induced map belongs to a list with an $O((s_j+1)^2)$-bit description per map. The identifications and common interpretation of the lists may be fixed using $O((s_j+1)^2)$ bits of auxiliary data per coordinate. In particular it is enough that the two blocks are copies of one finite abelian group and the maps between them are affine over its additive structure.

There is no bound on the order of the permutation group of blocks, and the conditions refer only to the marked pair and maps between the marked blocks. The hypothesis about description refers to fixed decoders shared over the truth tables, without hidden advice dependent on the database. Arbitrary relabelling of the letters is harmless. In the abelian case write the group as a product of cyclic groups, encode the factors, give the image of each standard generator under the linear part, and specify a translation. This uses the claimed number of bits.

**Dichotomy.** Either $\mathcal T$ contains no complete edge in at least one input-bit direction, or $\mathcal T$ has an $O(S^3)$-bit description. In the latter case the same description suffices to test the orbit relation for every pair of marked inputs on the slice.

**Proof.** Suppose each direction $j$ occurs on an edge contained in $\mathcal T$. Take transporters from the base tuple to the two endpoints $x,x+e_j$, with $x_j=0$. The inverse of the former composed with the latter maps the base letter to itself in every other coordinate. At coordinate $j$ it maps the base block to block $C_{j,1}$ by condition 1. Call this group element $t_j$. At every other coordinate it preserves **both** marked blocks. No requirement is imposed on where $t_j$ sends the second block at its own coordinate.

Let $L\le A$ stabilize all the base blocks simultaneously. For any $x$, apply the chosen $t_j$ once per one in $x$, in increasing order, forming $t(x)$. This sends the base blocks to exactly the blocks of $v(x)$. All intermediate blocks are marked, because one's own switch is used only once. Thus
$$
                       w(x)=t(x)^{-1}v(x)
$$
belongs to the product of the base blocks. Two marked tuples have the same $A$-orbit exactly when their two transformed tuples have the same $L$-orbit. Indeed any element carrying one transformed tuple to the other must preserve all the base blocks.

The restrictions of the $t_j$ needed for this calculation cost $O(r\sum_j(s_j+1)^2)=O(S^3)$ bits. We can preserve the orbits of $L$ on **the entire product** of the base blocks by retaining at most $s$ elements. Here is an elementary version of a Schreier graph sampling argument (for two-sided expansion see [Sabatini, Theorem 1](https://arxiv.org/pdf/2105.06378#page=1)). In the real permutation representation on this product let $V$ be the subspace fixed by the elements retained so far, orthogonal to the invariants of $L$. For a uniform $g$ the expected trace of its orthogonal compression to $V$ is zero: averaging over $L$ projects onto the invariants. For each $g$, use an orthonormal basis of $V$ beginning with the part fixed by $g$. The trace is at least $2\dim(V\cap\operatorname{Fix} g)-\dim V$, since each remaining diagonal entry is at least $-1$. Some $g$ therefore halves the dimension still to remove. Starting below $2^s$ we reach zero within $s$ selections. Equality of invariant subspaces gives equality of orbit partitions by taking indicators. Recording these restrictions also costs $O(S^3)$ bits. This proves the dichotomy. $\square$

## Why the criterion covers all metabelian local groups

Let $P_j$ be the image of $A$ on the $j$th alphabet. If $P'_j$, its commutator subgroup, is abelian, take the $P'_j$-orbits as blocks. On those blocks the action factors through the abelian quotient $P_j/P'_j$. If the marked blocks in one position are in different block orbits, the test set $\mathcal T$ never includes $x_j=1$ and is already in the first alternative of the dichotomy. Otherwise stabilizing either block stabilizes both. Inside each block, the transitive action of $P'_j$ is regular after quotienting by the point kernel. Any transport between blocks conjugates these abelian translation groups into each other by normality. It is therefore affine in their coordinates. This argument does not require splitting any extension.

For example, let $\Omega=E\times D$ with $E,D$ finite abelian. One can allow **all**
$$
                     (e,d)\longmapsto(e+a,d+\phi(e))
$$
with $\phi:E\to D$ an arbitrary function, and then use any subgroup and any coupling of such actions. There can be $|D|^{|E|}$ distinct nonlinear tables even for a fixed shift. The proof above uses only the transports on marked fibres, with no dependence on the size of this catalogue. More generally we may allow arbitrary affine maps on $D$ in each fibre and any block action satisfying condition 1.

## From the dichotomy to actual traffic

Take $N=2^n$. Set $r=n+1$ with the pad position frozen to zero when making the reference comparison. A uniform string $X$ of $N$ bits has, with probability $1-o(1)$, at least $N/9$ disjoint edges of each index direction on which **both** bits are $X_0$. To see this, condition on $X_0$ and omit the edge through the origin. In each direction the number of other such edges is binomial with parameters $N/2-1,1/4$. Apply a tail bound and a union bound over $n$ directions. The same statement works with any fixed threshold $\gamma N$ for $\gamma<1/8$.

For every such $X$, a test that agrees with $[X_i=X_0]$ except on at most $\beta N$ inputs, for a fixed $\beta<\gamma$, must contain a complete edge in each direction. Consequently $O(S^3)$ bits for the test, one reference bit and at most $Nh_2(\beta)+O(\log N)$ error bits suffice to describe $X$. Counting all these strings forces $S^3=\Omega(N)$ in the worst case. Traffic (1) in [ROUTING](ROUTING.md) is at least $s$.

This covers perfect encodings. It also covers the following losses. Allow a mode depending on the database, independent of the input, **exposed** to the second server. Given the mode, take a uniform element of its group. For statistical DRE with equal-output TV $\eta$ and per-input error $\epsilon$, the reference orbit test has expected fraction of errors at most $\max(\eta,2\epsilon)$. Equal outputs in distinct orbits have disjoint conditional supports. Opposite outputs in the same orbit have conditional errors summing to at least one. Thus some mode passes the approximation test if this maximum stays below $1/8$ by a fixed gap.

Even without a DRE promise the direct fair-pad PIR construction at the end of [TRANSVERSALS](TRANSVERSALS.md) suffices if $2\zeta_B+8\epsilon$ stays below $1/8$ by a fixed gap. Here $\zeta_B$ is TV of the entire view at B, and $\epsilon$ is worst-case retrieval error. The reference comparison uses one exposed mode and the **same** pad value zero at both inputs. For fixed database, the two conditional laws at B are mixtures of two equally weighted uniform orbits, so unequal unordered pairs cost at least $1/2$ in TV. With error less than $1/4$ averaged over the two pads at both targets in this mode, majority decoding identifies which orbit belongs to which output. The probability of failing these tests is at most $2\zeta_B+8\epsilon$. Hidden mixtures, nonuniform randomization, an arbitrary private plan or arbitrary interactive protocols are not covered.
