# Charging the actual download after arbitrary compression

The difference between this result and [the local list test](CYLINDERS.md) is the side on which structure is imposed. Here **no bound at all on the public support of an individual decoder function is needed**. We test what happens to independent database blocks under the joint reconstruction. In particular nonlinear compression of an arbitrarily large coefficient table, and changes of the coefficient basis at each seed, do not in themselves escape this test.

All logarithms in this file are base two. Use the simultaneous one-round query pair and the grouped couplings from [PREFIX](PREFIX.md) and [CYLINDERS](CYLINDERS.md). The only required decoding interface is
$$
            X(x)=L_X(\tau)+R_X(\rho;u)                         \tag{1}
$$
in any field $K$, with probability at least $1-\varepsilon$ for each fixed bit database $X$ and target $x$. Each term may be an arbitrary function of that side's answer and the indicated information. In particular $R_X(\rho;\cdot)$ as a whole is determined by the single right answer and the seed, since any $u$ can be tested with those inputs. The right answer need not be linear and has fixed width $b$ bits. The left answer and both query widths are unrestricted. Fix extra coins as in CYLINDERS when measuring dependence at a given seed.

## 1. Test database and the measurable graph

Partition the $n$ positions into a visible part of size $p=\lfloor n/2\rfloor$ and a hidden part of size $r=n-p$. Write a record label as $(z,y)$. Choose $1\le k\le p$. Use the following notation.
$$
 \mathcal J=\binom{[p]}k,\quad D=|\mathcal J|,\quad
 m=2^k,\quad h=\lfloor r/m\rfloor,\quad q=2^r,\quad
 \ell=\lceil\log(D+1)\rceil .
$$
For each $J\in\mathcal J$ take an independent uniform $q$-bit table $G_J$, addressed by $y$. Consider the **integer** test array
$$
             W_G(z,y)=\sum_{J\in\mathcal J} z^J G_J(y) ,
             \qquad z^J=\prod_{i\in J} z_i .
$$
Its $\ell$ binary digit layers $X_e$, $0\le e<\ell$, are honest databases. This representation is just for a lower-bound proof. The PIR itself still takes one bit per record. In characteristic two it suffices to take $\ell=1$ and $X_0=W_G\bmod 2$. In every case $\sum_e 2^e X_e=W_G$ in $K$. Use the **same** query seed on each layer. This costs $\ell b$ actual right bits for these auxiliary evaluations. There is no request to reuse coins in independent protocol sessions with privacy promised for tuples of different targets.

For fixed $\rho$ and a uniform independent public base word $w$ on the $n$-cube, consider the following $D$ functions of $G$:
$$
 Z_J(G)=\sum_{e<\ell}2^e\sum_{s\subseteq J}(-1)^{|s|}
                   R_{X_e}(\rho;w\oplus\mathbf1_s).              \tag{2}
$$
Use one and the same $w$ for all $J$ in this definition. The joint entropy at fixed parameters is at most $\ell b$. Define a directed graph on $\mathcal J$ with an arrow $J'\to J$ for $J'\ne J$ if changing just $G_{J'}$ can change $Z_J$. This is a test of genuine functional dependence at those parameters, after any cancellations. Its indegrees are $d_J$. Define
$$
             h_J=H_G(Z_J\mid G_{\mathcal J\setminus\{J\}}).
$$
These quantities, as well as the graph, may depend on $\rho,w$ and the frozen auxiliary tapes. In particular there is no requirement that a common representation of all the right readouts be known in advance.

## 2. Main bound

Let $\lambda=m2^{-h}\le 1/2$, let $0<\eta<1/2$, and put
$$
 \Delta=1-H_2(\eta)-H_2(\lambda)-\lambda>0,\qquad
 \delta=\eta(1-2^{-q\Delta})-\ell m\varepsilon>0.             \tag{3}
$$
For each $J$, let $e_J$ be the average error of predicting $Z_J$ by its conditional mode given all $G_{J'}$ other than $G_J$, **at the fixed parameters**. Then
$$
 \mathbb E_{\rho,w} e_J\ge\delta,\qquad
 \ell b\ \ge\ \mathbb E_{\rho,w}\sum_J\frac{e_J}{1+d_J}.
                                                                   \tag{4}
$$
More strongly at any fixed parameters and for any induced acyclic subset $A$ of the graph,
$$
                    \ell b\ \ge\ \sum_{J\in A}h_J.               \tag{5}
$$
The expectations include any independent tapes as above. Consequences include
$$
\begin{aligned}
 \ell b&\ge \frac{\delta^2 D}{1+\overline d},\qquad
       \overline d=D^{-1}\mathbb E\sum_J d_J,\\
 \ell b&\ge \delta D-\mathbb E f,
\end{aligned}                                                     \tag{6}
$$
where $f$ is the minimum number of vertices whose deletion leaves an acyclic graph. If the graphs admit a partition into at most $c$ acyclic classes, $\ell b\ge\delta D/c$, regardless of their number of edges. These estimates need no assumption on how much computation the servers or client perform.

**Proof of the first part of (4).** Fix $J$. Couple the $m$ distinct words $t_s=w\oplus\mathbf1_s$, $s\subseteq J$, by giving each its own group of $h$ hidden positions. Freeze $w,\alpha|_{[p]}$, the coins and the coupling parameters. Vary only the hidden word $\alpha|_{\rm hidden}=v$ over the $q$ possibilities. Conditional on $G_{-J}$ the signed difference of the desired outputs on the $\ell$ layers is exactly
$$
          \pm G_J(w|_{\rm hidden}\oplus v).
$$
Indeed $z^{J'}$ misses a differenced bit whenever $J'\ne J$, and $z^J$ is one at just one corner. The sign is fixed given the visible mask and $w$. This vector as $v$ varies has independent binary choices. The corresponding signed sum of the left contributions belongs to a common cylinder sum of dimension at most $\lambda q$, since each observation misses its whole assigned group. This remains true if the digit layers have complicated dependence on the test tables. A predictor of $Z_J$ from $G_{-J}$ adds a known vector, possibly different at each $v$, independent of $G_J$. The information-position counting proof of CYLINDERS applies equally to this affine translate. The expected fraction of disagreements between the desired output vector and the left sum plus the predictor is at least $\eta(1-2^{-q\Delta})$.

Averaging back over $w$, the coupling parameters, visible mask and $v$ gives a uniform honest seed independent of $w$. For each $s$ the target $t_s\oplus\alpha$ is uniform independent of the seed. For every fixed $G$ each digit layer is fixed, so the fraction of tests spoiled by any protocol error has expectation at most $\ell m\varepsilon$. All other disagreements force predictor error. This proves (3)–(4) for every predictor including the conditional mode. Only **one $J$ at a time** was coupled. The resulting inequality is for the same honest distribution at every $J$.

**Proof of (5) and the sum bounds.** Order $A$ topologically. Given every table except $G_J$, all earlier variables $Z_{J'}$ in the ordering are determined, by absence of backwards arrows. Thus the entropy of $Z_J$ given the earlier variables is at least $h_J$. Sum the chain rule and use the bit length of the $\ell$ answers. The inequality $h_J\ge e_J$ follows from $-\log p_{\max}\ge1-p_{\max}$ at each conditioning value. Include each vertex earlier than all its in-neighbors in a common random order. The selected graph is acyclic because arrows go backwards, and selection has probability $1/(1+d_J)$. This proves the second part of (4). Apply Cauchy to $e_J/\sqrt{1+d_J}$ and $\sqrt{1+d_J}$, using $0\le e_J^2\le e_J$, on the joint space of vertices and parameter values. The first inequality of (6) follows. Deleting $f$ vertices loses at most $f$ from $\sum e_J$, proving the other bound. The partition bound follows by summing (5).

## 3. Actual costs and escapes

With $k=\lfloor\log n-\log\log n-4\rfloor$, we have $h\ge8\log n-O(1)$ and $\lambda=o(1)$. For example $\varepsilon\le N^{-1}$ and $\eta=1/4$ give $\delta\ge 1/4-o(1)$. Also
$$
           \log D=(\log n)^2-2(\log n)\log\log n+O(\log n).
$$
Here the logarithms are of $n$, the index length. In terms of $a=\log n$, this is $a^2-2a\log a+O(a)$, as computed below.

Indeed $\log\binom pk=k(\log p-\log k)+O(k)$ by the elementary binomial bounds, $\log p=a+O(1)$ and both $k=a-\log a+O(1)$ and $\log k=\log a+O(1)$ hold. Thus a sub-square-log **actual bit download** requires
$$
           1+\overline d\ \ge\ 2^{a^2-o(a^2)},\qquad
           c\ \ge\ 2^{a^2-o(a^2)} .
$$
These are necessary conditions in this interface. Making the graph dense is not a sufficient construction. An additional limitation can be seen directly. Each $Z_J$ can be unpredictable given all the other inputs even when every $Z_J$ is the same XOR of one independent bit per input. No summation of the separate conditional entropies is justified without an argument such as (5).

Here are two classes covered and a strengthening for the linear case.

* **No creation of public coordinates.** Suppose the right scalar is $K$-linear on the input bits with its usual linear extension to $K^N$. If an input independent of some visible coordinate produces a correction independent of the corresponding public coordinate, the graph is empty. Indeed on $z^{J'}G_{J'}(y)$ the dependence on any bit of $J\setminus J'$ is absent. The integer digit layers reconstruct the sum of these inputs over $K$ by linearity. It is actually enough to assume this condition only for those inputs. Under the full condition it also suffices to check independence on bit databases since they span each such subspace. The expansion of BPP §3.5–3.6 is of this type. An input missing a coordinate has zero Fourier coefficients on sets containing it in the odd reply field. In [their (27)](https://arxiv.org/html/2612.15483v1#S3.SS6) a summand from $T$ goes only to $T_0\cup J$ with $J\subseteq S\subseteq T$ and $T_0\subseteq T$. Thus absent coordinates stay absent for the entire recursion. This argument permits changing the entire reduction subject to the stated condition. In the published protocol the small unmoved frequencies by themselves already show large rank, so using that particular diagonal as evidence for a new lower bound would miss the point.
* **Nonlinear bit responses.** In characteristic two it suffices that changing a database by an XOR independent of one visible bit changes the correction by a function independent of that public bit. The graph is again empty by differencing. More generally neither this condition nor data-linearity is needed for (4)–(6). For instance, one can allow arbitrary dependence on other groups earlier in a different topological order at each seed and base word, and arbitrary nonlinear coding of the resulting vector.
* **A linear shared repair also has to be large.** Under zero error and $K$-linear right correction, let $M$ be the matrix taking the formal blocks $(G_J)_J$ to all the $Z_J$, over $K$. Write $M=P+E$, where $P$ has the **same on-block rows** as $M$ and has an acyclic off-block dependency graph. Then
$$
          b+\mathbb E\operatorname{rank}_K E\ \ge\ (1-\lambda)D .
                                                                  \tag{8}
$$
Indeed for each $J$ the $q$ target evaluations on its own block form a signed permutation matrix on the coupled $v$-rows. The matrix of left evaluations on the unit inputs of this block has rank at most $\lambda q$. Hence for at least $(1-\lambda)q$ choices of $v$ the actual on-block row is nonzero. Averaging gives at least $(1-\lambda)D$ such rows in expectation. In a topological order these nonzero rows of $P$ are independent by using one pivot from each own block. Since $M$ factors through the actual right correction on the database, $\operatorname{rank}M\le b$ even for nonlinear compression. For this last assertion take independent columns of the matrix from physical bit inputs to the differences, so their binary sums yield $2^{\operatorname{rank}}$ different outputs from one answer at the fixed seed. The map through integer layers is only their composition with the linear map putting blocks in the physical coordinates. Rank subadditivity proves (8). For a partition into $c$ acyclic classes with unchanged diagonal blocks, apply the argument to each principal block, obtaining $c(b+\mathbb E\operatorname{rank} E)\ge(1-\lambda)D$ if $c$ is a common upper bound.

It would be incorrect to remove the unchanged-diagonal hypothesis on the small-rank repair. A correction may contain exactly its own data only as part of a common mixed aggregate. Even in that case (4) still tests whether there are enough cycles. Neither the test nor (8) is a lower bound for the ordinary unstructured two-server problem.
