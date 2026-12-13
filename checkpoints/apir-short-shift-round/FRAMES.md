# Dense measurements in translated coordinates

Here the short field can simply be binary. A family of coefficient functions on all $N=2^n$ addresses is fixed at each site. The servers can move their coordinate systems, translate the entire family and take arbitrary linear combinations. The functions themselves may be dense and nonlinear as functions of the address. We first give one exact $n$-bit-upload construction and then prove a limitation for this design strategy using random binary projections. The measured linear spaces are the restriction. The result does not bound arbitrary $n$-bit queries.

## 1. Construction using translations alone

Use even $n=2m$, $E=\mathbb F_{2^n}$, $w\in E$ of order three, $M=2^n-1$. Here all $2^n$ affine labels are used. Denote by $c(t),d(k),D(t)$ the counts, distance and power lists of [FIVE](FIVE.md), and put
$$
                           J=\lfloor 2m/3\rfloor .
$$
For target $x$, draw $s$ uniformly from $E$ and let $t=ws$. Send $x+s$ and $x+t$. At each side write $y$ for the record label plus its own received translation. The requested masks are $y^k$ for $k\in D(J)$ on the left and $k\in D(J-1)$ on the right. Use the binary compression of [FIVE §4](FIVE.md), since the lists are closed under Frobenius. The constant one is power zero and is included on the left.

Both views have TV zero, since each translation is uniform for each fixed target and the rest is deterministic with a fixed schedule. For $s=0$ the left side can give $1+y^M$ as the indicator. For $s\ne0$ let $Y$ be the left coordinate and $H=s$ in homogeneous notation, with the constant coordinate suppressed. The right coordinate is $Y+w^2 H$. The desired nonconstant term is $(Y+H)^M$. Now the two bases share one direction $H$, with the other directions $Y$ and $Y+w^2H$. In each parity group of $m$ digits the symmetric-space proof in [FIVE §3](FIVE.md) works with the following replacement of (2):
$$
 A_i+B_j=\text{whole symmetric space if}\quad
                 i+j+\max(i,j)+3\ge m+1 .
$$
Indeed the three multiplicities are $i+1,j+1,\max(i,j)+1$ for $i,j\ge-1$. The shared direction gets the maximum. For $i+j=J-1$ the sum is at least $J+2+\lceil(J-1)/2\rceil\ge m+1$ by the three residues of $m$ modulo three. Telescope the same decompositions, replacing $L$ by $J$. This proves the representation used by the client on every seed. Correctness error is zero. In these distance lists the larger threshold $J$ cannot be decreased on both sides to $J-1$. For $J=0$ both lists would be empty. Otherwise use any $s\ne0$. In the two digit groups place respectively $\lceil J/2\rceil,\lfloor J/2\rfloor$ distinct slot functionals killing the unshared left direction, and the reversed counts killing the unshared right direction. In each group put $\lceil J/2\rceil$ more on the shared direction, in disjoint positions. This fits since $J+\lceil J/2\rceil\le m$. Complete with any of the same three kernels. The product functional is nonzero on the target direction, kills the constant $H^M$ and vanishes on both lists by the argument of [FIVE §5](FIVE.md). Evaluation on the full affine line is injective for degree $\le M$ with this fixed nonzero $H$. This proves the stated balanced obstruction.

The two server lengths are $U=n$ bits each, $V_L=c(J)$ and $V_R=c(J-1)$ words. Count $2n+e(V_L+V_R)$ bits or $2\lceil n/e\rceil+V_L+V_R$ whole $e$-bit words. The answer sum is $2^{H_2(1/3)n+O(\log n)}$ by the same binomial estimates as for the projective variant. In [frames.py](frames.py) the $N=256$ instance uses order-three element 188 modulo $T^8+T^4+T^3+T+1$. It independently forms the binary observation spaces and checks all 256 possible values of $s$. These spaces have dimensions 124 and 36, giving 176 bits on bit records or 496 raw bits and 166 whole three-bit words for $e=3$.

## 2. Arbitrary dense masks

Let $G=\mathbb F_2^n$, let $U,W$ be fixed subspaces of functions $G\to K$ for any field $K$, and let $d=\dim U+\dim W$. Define $S_c v(y)=v(y+c)$. Call $(s,t)$ feasible if
$$
                       e_s\in U+S_{s+t} W,                         \tag{1}
$$
where $e_s$ is the indicator of $s$. In §1, $s,t$ are the coordinates of the target relative to the two translated systems. In (1), even $t$ as a function of $s$ need not be linear or uniquely defined.

**Lemma.** Every matching of feasible pairs has size at most $(20/3)d^2$. This holds for sparse and dense functions equally.

Let there be $l>0$ matched pairs. Then $d\ge1$. At each fixed displacement $s+t$ at most $d$ of these pairs can occur, by independence of the corresponding $e_s$. Choose a random binary linear map $\pi:G\to\mathbb F_2^k$ with all matrix entries independent uniform bits and write $H=2^k$. Push functions forward by summing over each fiber. This commutes with translation in the sense $\pi_* S_c=S_{\pi c}\pi_*$ and sends $e_s$ to $e_{\pi s}$. The projected functions have dimension sum at most $d$. Thus there are at most $dH$ distinct projected pairs, by applying the fixed-displacement bound at each projected displacement.

The number of ordered collisions, including self-pairs, is at least $l^2/(dH)$ by Cauchy–Schwarz. For two distinct matching edges the two endpoint differences are nonzero. They are equal precisely when the displacements agree. Otherwise the differences are independent over the binary field, so both project to zero with probability $H^{-2}$. In the equal case that probability is $H^{-1}$. There are at most $(d-1)l$ ordered distinct pairs with equal displacement. Consequently
$$
 \frac{l^2}{dH}\le l+\frac{(d-1)l}{H}+\frac{(l-d)l}{H^2}.
$$
This upper bound also holds for $l<d$ by first giving all distinct pairs weight $H^{-2}$ and then adding the possible excess. Take $2d\le H<4d$. Rearrangement gives
$$
 l\le d\frac{H^2+(d-1)H-d}{H-d}
 \le d^2\max_{2\le z\le4}\frac{z^2+z}{z-1}
 =\frac{20}3d^2 .                                                 \tag{2}
$$
The last function is convex on this interval. Surjectivity is unnecessary.

## 3. Nonidentical frames and mistakes

A **chart** is a bijection from the full label set to $G$. In a given execution let $\phi_L,\phi_R$ be charts computable from the respective local views. Let $s=\phi_L(x)$ and $t=\phi_R(x)$. Suppose the local linear observations, written in their respective charts, belong to the fixed spaces $U,W$ on each record bit plane. Use $K=\mathbb F_2$ for these spaces, or any binary extension containing the binary masks. Arbitrary nonlinear Boolean functions of the label may be included in these spaces. Select any public finite set $\mathcal B$ of invertible binary linear maps.

Suppose the transition $\psi=\phi_R\phi_L^{-1}$ has the following property on the path in question. For some $B\in\mathcal B$ there exists a Boolean polynomial $h$ in the left coordinate of degree at most $k$, with $h(s)=1$, such that
$$
                 h(y)=1\quad\Longrightarrow\quad
                         \psi(y)=B(y+s)+t .                         \tag{3}
$$
One example is an affine transition whose linear part differs from $B$ by rank at most $k$. The indicator of the kernel of the difference on $y+s$ is the product of at most $k$ affine indicators. Condition (3) permits other, nonlinear, transitions too.

Write $P_k$ for all multilinear polynomials in $n$ bits of degree at most $k$ and $D_k=\sum_{j=0}^{\min(n,k)}\binom nj$. If $e_s=u+v\circ\psi$, multiply by $h$. Put $t'=B^{-1}t$. Then
$$
             e_s\in P_k U + S_{s+t'} P_k (W\circ B).              \tag{4}
$$
Products here mean linear spans of pointwise products. Translation preserves $P_k$, and on the support of $h$ the right argument is $B(y+s+t')$. The dimension sum in (4) is at most $D_k d$. For each fixed $B$ the feasibility graph on $(s,t)$ has matching size at most $(20/3)D_k^2d^2$, since $t\mapsto t'$ is bijective.

Here is a direct protocol implication including possible adaptive access. Use a uniform database of $N$ independent $e$-bit records, a uniform target, and honest tapes. For fixed client target and all tapes, require the affine-leaf condition of [MELLIN §4](MELLIN.md). In particular a tree of adaptive linear tests with arbitrary nonlinear postprocessing works if every test used to form answers or affect execution is included. The spaces and charts must cover the entire resulting path, including untransmitted tests. Let $\epsilon$ be worst-case error, $\eta_L,\eta_R$ the two fixed-database pairwise full-view TV bounds and $\zeta$ the probability that the promised chart, space or transition conditions fail. Choose charts by local rules even on the exceptional event. Then
$$
       N\left(1-\frac{\epsilon}{1-2^{-e}}-\eta_L-\eta_R-\zeta\right)
                 \ \le\ \frac{20}3|\mathcal B|\,D_k^2d^2 .         \tag{5}
$$

Indeed, if the point indicator is outside the sum of the two actual chart spaces, the binary masks on each plane have a common kernel perturbation changing the target on that plane. This follows by linear separation over $\mathbb F_2$, since even the larger $K$ span misses the point. Each plane can change independently within the affine leaf. Its target record is uniform there, so the error averaged on that leaf is $1-2^{-e}$. It suffices that such a certificate hold at any one point of the leaf. Outside a total probability at most $\epsilon/(1-2^{-e})+\zeta$, (4) holds for some $B$.

Each of $s,t$ is within the corresponding $\eta$ in TV of uniform on $G$. For fixed database compare the distribution of the local view with its distribution at an independent uniform target, using the TV bound and convexity. Evaluating the latter chart at the original independent uniform target gives the uniform law. This reasoning uses the entire view once at each site. Trim the good joint distribution to have both marginals bounded above by $1/N$, first removing any left excess and then any right excess. This loses at most $\eta_L+\eta_R$. Multiply the remaining weights by $N$ to obtain a fractional matching. The support graph is covered by the union of $|\mathcal B|$ feasible graphs in (4). Any fractional matching has weight at most the maximum matching size in a bipartite graph. For completeness, from unmatched left vertices of a maximum matching follow alternating paths along unused edges to the right and matched ones back. No unmatched right vertex is reached. Unreached left and reached right vertices cover every edge with one vertex per matched edge, proving the fractional bound. A matching in the union can be partitioned by $B$. This proves (5).

In particular for translations take $\mathcal B=\{I\},k=0$. With small errors one needs dimension sum $\Omega(\sqrt N)$. This covers §1 even if one replaces its powers by arbitrary dense functions and its coupling by any other sampling rule. For bounded $k$ and polynomial $|\mathcal B|$ in $n$, (5) loses at most polynomial factors in $n$.

**Costs and qualification.** For total uploaded message lengths $U_j$ bits and reply counts $V_i$ in $e$-bit words, count $\sum_j U_j+e\sum_i V_i$ bits or $\sum_j\lceil U_j/e\rceil+\sum_i V_i$ whole words. If $d\le b\sum_i V_i$ for a fixed filled format, (5) lower bounds downloads after dividing the dimension bound by $b$. This includes a fixed list of at most $b$ template rows per answer word, moved through the local charts. Having few tests on each path alone does **not** bound the span of all templates across paths. With ordered fixed templates and arbitrary lengths one can use a cutoff and put paths exceeding it in $\zeta$ if the shorter paths satisfy the fixed-space hypothesis. Adaptive controls, computation and preprocessing are allowed within that hypothesis. There is no general linear-measurement, nonlinear-answer or arbitrary two-server PIR lower bound here.

## 4. Eight labels

A second finite construction illustrates arbitrary templates. Encode binary functions as integers with bit $i$ indexing label $i$. Use rows $(121,144)$ on L and $(169,209,23)$ on R. For a uniform $s\in[0,7]$ set $t$ by the permutation $(7,5,3,0,1,4,6,2)$. As in §1, send the translations $x+s,x+t$ with addition by XOR, and apply the rows in the translated coordinates. The two client selection masks, in order of $s$, are $(3,4),(3,5),(1,5),(3,3),(3,7),(3,6),(3,1),(1,7)$. Direct substitution in (1) verifies them. Marginals are exactly uniform, so full TV and correctness error are zero. This uses six uploaded bits and five downloaded words, or $2\lceil3/e\rceil+5$ whole words. For the test's three-bit database, $x=5,s=1$ gives queries 4 and 0, answers $(2,1)$ and $(7,2,3)$ and contractions $3,4$, recovering 7. This small instance checks the identity and does not improve on full download in total bits for bit records.

[frames.py](frames.py) also enumerates all 4,680 binary hashes into dimensions one through four for this matching. It checks all 10,752 choices of an invertible affine transition on three bits and a target for the rank correction, and the independent affine example of §1. See the [log](frames.log).
