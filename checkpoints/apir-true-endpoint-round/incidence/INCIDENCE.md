# The honest incidence-query graph has maximal endpoint-cover density $1+o(1)$

Use the public all-finite-field protocol in [v0.1.5, signed bucket-bit replies, “Exact address marginals from fair bits”, and the three-valued joint sampler](https://github.com/FanShuwi/arithmetic-pir/blob/v0.1.5/Arithmetic_PIR.tex). Its database consists of $N$ independent native field elements. Labels are $N$ distinct $L$-sets of a ground set of size $m$, with $L=pq-1$ and distinct growing primes $p,q$. The actual growing construction has $p,q\asymp\sqrt{\log N/\log\log N}$ and all four lengths at most $\exp(O(\sqrt{\log N\log\log N}))$. This result uses the actual directional constraint on honest queries, including for the jointly sampled three-valued version. It requires neither a particular tie-breaking flow nor uniformity of the projected addresses.

Let $P=\max(p,q)$ and $t=P-1$. Write $v(S)=\phi_t(S)$, the vector of $t$-subset incidences. Honest endpoints $l,r$ of label $S$ satisfy

$$
r_P-l_P=\lambda_{e}v(S),\qquad \lambda_e\in\mathbb F_P^\times.
$$

These are the actual $P$-parts decoded from the physical queries. In the basic scheme this is the fair-slot rotation on a target coset. In the three-valued scheme the two slots are on the same product of target shift lines, and adjacency on the nine-cycle changes *both* colors, so neither branch has zero shift. The multiplier may depend on the entire edge and need not be recovered by any single endpoint. The optional mixed-radix packing is injective. The arithmetic queries consist of named bits computed from random bits. They give the same labeled support and multiplicities over every native field. The following bound never assumes that a direction satisfying this necessary congruence is reachable.

For left and right endpoint tables $A,B$, let $T$ be the labels having a genuine edge in $A\times B$, and define $\rho=\max |T|/(|A|+|B|)$ over positive denominators. Then

$$
\frac{N}{N+1}\ \le\ \rho\ \le\
\frac{1+ N^{1/(2^{P-1}-1)}}2
=1+O\!\left(\frac{\log N}{2^P}\right)
=1+o(1).
$$

The asymptotic is for this growing parameter sequence. In particular no characteristic and no number of jointly chosen partners can create a growing combined endpoint density in this protocol.

**True labeled cycles as weighted trades.** Choose one genuine witness edge for each $S\in T$. Its witness graph has $|T|\le N$ edges, with distinct labels, and at most $|A|+|B|$ vertices. Any cycle in it would, by traversing it with alternating orientations, give a weighted relation $\sum_{S\text{ on cycle}}\pm\lambda_e v(S)=0$ over $\mathbb F_P$ with every coefficient nonzero. Distinct label sets are distinct Boolean vectors. For a monomial on a set $D$ of size $d\le t$, sum the $t$-incidence evaluations over all $t$-sets containing $D$. The resulting value at $S$ is

$$
{\bf1}_{D\subseteq S}\binom{L-d}{t-d}\equiv {\bf1}_{D\subseteq S}\pmod P .
$$

Indeed $L-d=P(q'-1)+(P-1-d)$ with $q'$ the other prime, and $t-d=P-1-d$. The binomial coefficient is one modulo $P$, by the lowest base-$P$ digit (equivalently compare coefficients of degree $<P$ in $(1+X)^{L-d}$). Thus the cycle measure annihilates every multilinear monomial of degree at most $t$.

Over any field, every nonzero weighted measure on distinct Boolean points annihilating degrees at most $j$ has support at least $2^{j+1}$. For $j=0$ its total mass vanishes, so at least two points occur. For $j>0$, split by any varying coordinate $x$. Both restrictions are nonzero measures on the remaining Boolean coordinates. Multiplication by $x$ or $1-x$ tests each restriction against every monomial of degree at most $j-1$, so induction gives $2^j$ points in each. Hence the witness graph has girth at least $2^{P}$, including exclusion of a parallel-edge cycle. Cycles in the whole protocol graph using one label several times do not assert such a trade.

**Converting girth to density.** If the witness edge-to-vertex ratio is at most one, the upper bound holds. Otherwise iteratively delete degree-zero and degree-one vertices. This cannot reduce its ratio. The remaining nonempty graph has minimum degree at least two, $v<E\le N$, average degree $\bar d=2E/v$, and girth at least $2^P$. Start with a uniform directed edge and take $k=2^{P-1}-1$ nonbacktracking steps, each time choosing uniformly among the possible successors. Each directed edge has uniform marginal throughout, since its entry probabilities sum to $1/(2E)$. The conditional entropy of the successor sequence given the initial directed edge is

$$
\frac{k}{2E}\sum_z d_z\log(d_z-1)
\ \ge\ k\log(\bar d-1)
$$

by convexity of $x\log(x-1)$ on $[2,\infty)$. Given the initial directed edge, the trajectory is determined by its terminal vertex: each path is simple, and two distinct such paths with the same endpoint would give a cycle of length at most $2k<2^P$. Therefore this entropy is at most $\log v\le\log N$. Solving for $\bar d/2$ bounds the ratio before deletions and hence the ratio for the two original tables. For the lower bound, take any single positive-probability left endpoint and for each of the $N$ labels choose one of its genuine right partners there. Privacy makes the chosen left endpoint available to every label. This gives one left and at most $N$ right endpoints. In the public parameter sequence $2^P/\log N\to\infty$, giving the displayed asymptotic. This is the standard nonbacktracking-walk proof of an irregular-girth bound, included to track the leading constant.

**Consequence and boundary.** Even the whole family of inequalities $|T(A,B)|\le |A|\ell_L+|B|\ell_R$ from pooling complete endpoint tables cannot rule out $\ell_L=\ell_R=2$ for large $N$ on this graph. This does not supply such replies. Other simultaneous constraints on what one endpoint can send on many different edges may force much larger widths. This example has subpolynomial upload; alone it does not refute a new theorem under an $O(\log^2 N)$ upload hypothesis.

**Exact reproducible check.** Run the adjacent script with Python 3 and compare stdout with exact.log. For $p=2,q=3,L=5,m=8$, the 56 real labels are all the five-subsets. The script checks every incidence lowering, a 56-target star at the actual seed zero, and an eight-cycle on eight different labels with literal left and right addresses. The eight label directions have rank seven in the ternary branch, are independent after any deletion, and their alternating integer sum vanishes. The cycle reaches the proved $2^P=8$ girth on this instance. Its printed seeds are witnesses under the paper's small-prime slot sampler on every coordinate of both branches, not just solutions of the necessary directional equation. No database or characteristic can affect the seeds. The computation illustrates sharpness of the girth step on this one instance; all growing statements above are proved without extrapolation.
