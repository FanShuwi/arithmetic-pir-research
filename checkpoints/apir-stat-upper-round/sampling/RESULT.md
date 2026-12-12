# Testing a shorter sampler on the original recursive queries

Consider changing only the distribution and encoding of the [reviewed dyadic arrays](../../apir-relaxed-ais-review/recursive/RECURSION.md). The candidate strategy was to draw from a much smaller family, allow total variation $\delta_s$ in the entire query at role $s$ between any two targets, and permit some unsuccessful translations. **This strategy cannot improve the asymptotic communication logarithm of that implementation.** The obstruction works on a small projection of the arrays. It also addresses correlated seeds, not just independent truncated pads. A separate calculation below applies to the [ternary table implementation](../../apir-char3-round/codes/TERNARY.md).

Let $\eta$ bound, for each target, the probability that the two locally unpacked arrays fail to satisfy the particular edge relation being tested. This is a sampler condition. It can be zero even when a downstream computation fails, and a protocol with correctness error $\epsilon$ need not have $\eta\le\epsilon$. In particular a protocol using a new identity on other edges is outside this test. A sampler explicitly using aborts as the only invalid edges and counting every abort as failure does have $\eta\le\epsilon$. All unpacking maps in this note are deterministic functions of the complete local query and public parameters only. They need not be efficient. The argument is independent of answer width, decoding and server time.

## 1. A closed projection of the signed dyadic shifts

Write $n=\lceil\log_2 N\rceil$ and $a=\lceil\log_2(n+2)\rceil$. Choose $r$ consecutive levels from the start of the dyadic recursion, $r\ge1$. Partition $(r+1)m$ free target positions into disjoint sets $B_0,\ldots,B_r$ of size $m=\lfloor\lfloor\log_2 N\rfloor/(r+1)\rfloor\ge1$. Other target bits stay zero. Use the standard zero-based target indexing. Denote by $b_1(t)=\lfloor t/2\rfloor\bmod 2$ the **second** bit, of weight two. Keep the following part of the right query.

* Keep the initial bits $\alpha$ on all these positions.
* For every path $v=(v_0,\ldots,v_l)$ with $v_i\in B_i$, $1\le l\le r$, keep the raw word $x_v$ of the corresponding layer. Its row is $v_l$ and its parent label $P_v$ is $\alpha_{v_0}$ for $l=1$, or $b_1(x_{v^-})$ for $l>1$, where $v^-$ removes the last position. The reviewed full arrays contain all these labels because each new layer probes every earlier pad bit in every row.

The left projection at target $j$ is the triangular permutation $A_j$ of this right state, given by
$$
 u=\alpha\oplus j,\qquad y_v=x_v+(-1)^{u_{v_l}}P_v\pmod {K_l}.
$$
Each $K_l$ is a power of two at least four. No cuts, wrap flags or other words are needed to define the projection. Inverting the permutation starts with $\alpha=u\oplus j$, then uses already recovered parent values.

Let $\mu$ be the law of this right projection at the zero target. Put $\kappa=\delta_L+2\delta_R+2\eta$. For each fixed position $i\in B_0$, the map
$$
 G_j=A_{j\oplus e_i}^{-1}A_j
$$
satisfies $\mathrm{TV}((G_j)_*\mu,\mu)\le\kappa$. Indeed, start with $A_j\mu$, switch to the actual right law for $j$, cross to its left law, switch left laws to $j\oplus e_i$, then cross and switch back on the right. The two edge costs are at most $\eta$ each. This uses unconditioned whole-query privacy. For a composition of $d$ such permutations the cost is at most $d\kappa$ by telescoping and invariance of TV under bijections.

## 2. Isolating one leaf bit

Fix a leaf $v=(i,v_1,\ldots,v_r)$. A step $G_j$ flips just $\alpha_i$ among the initial bits. On the other levels, writing primes for the new state,
$$
 x'_w-x_w=s_{w_l}(P_w-P'_w),\qquad
 s_t=(-1)^{\alpha_t\oplus j_t},\quad t\in B_l,\quad l\ge1 .
$$
The row signs are unchanged when $\alpha_i$ is flipped. For a path rooted away from $i$ no word changes. For a path starting at $i$, the first increment is $+1$ or $-1$. Since $b_1(x+1)\ne b_1(x-1)$ even across wrap, exactly one choice of $j_{w_1}$ changes $b_1$ at level one. Inductively, if the parent bit did not change the child stays fixed. If it changed, exactly one choice of the new row sign changes the next bit. Consequently each fixed path through level $r-1$ has exactly one assignment to **its own** row bits $j_{w_1},\ldots,j_{w_{r-1}}$ that changes its final second bit. For $r=1$ the root flip itself is the unique empty assignment.

Pair $G_j$ with $G_{j\oplus e_{v_r}}$ in that order. For the second step all signs through level $r-1$ are unchanged. By the displayed recurrence those levels and the initial bits return to their originals. At level $r$ the two increments cancel except on row $v_r$, where they add to $2s_{v_r}(P_w-P'_w)$. Thus a leaf on row $v_r$ flips its second bit exactly when its parent label changed in the first step. This does not depend on any previous leaf values.

Apply this pair for every one of the $2^{r-1}$ assignments to $j_{v_1},\ldots,j_{v_{r-1}}$, with all other target bits of the first step zero. The desired leaf flips once. Any other leaf with the same root and last row omits at least one of these free positions, so its flip count is even. All remaining leaves were untouched. The composition uses $2^r$ generators and toggles exactly the chosen bit of the vector
$$
 Z=(b_1(x_v):v\text{ a leaf})\in\{0,1\}^{m^{r+1}} .
$$
No claim that the full raw words of the other leaves are identical is needed.

## 3. Consequence for sampler compression

For the law at the zero target, each single-coordinate flip of $Z$ has TV at most $2^r\kappa$ from $Z$. This distance equals the average of $|2p-1|$, where $p$ is the conditional probability of a one given the other coordinates. Since binary entropy satisfies $h_2(p)\ge 1-|2p-1|$, the chain rule gives
$$
 u_R\log_2|F|\ \ge H(Z)\ \ge\sum_v H(Z_v\mid Z_{-v})
 \ \ge m^{r+1}(1-2^r\kappa).
$$
The same estimate holds for the left width up to the edge error. In fact at the zero target the left inverse recovers the right projection with probability at least $1-\eta$. Apply the entropy chain rule to its predicted leaf vector and a disagreement bit to lose at most $1+\eta m^{r+1}$ bits.

In the large-characteristic branch take a prime $N<p<2N$ and $F=\mathbb F_p$. Set $r=\Theta(a)$ as in the reviewed depth schedule. For **any fixed** $c>0$ and $\delta_L,\delta_R,\eta\le N^{-c}$, the loss $2^r\kappa$ tends to zero. Then $\log_2 u_R$ and $\log_2 u_L$ are each at least
$$
 (r+1)(\log_2 n-\log_2(r+1)-O(1))-O(\log n)=\Omega(a^2).
$$
Even though native packing has been allowed in this count, the logarithmic order cannot improve by retaining this part of the translated sampler. Nonnegative download widths do not change that conclusion. The argument imposes no restriction on a sampler removing these paths, computing the replies without local reconstruction of this projection, or using different compatible edges. In particular this is not a lower bound on arbitrary APIR.

## 4. Companion test for a change of support on the ternary table graph

For a family $\mathcal U$ of table sets on a full Boolean target cube, the target vector $v_i$ has one marked slot $i|_U$ in each $U$ table. The rank over $\mathbb F_3$ of all $v_i$ is $d=|\downarrow\mathcal U|$, the number of distinct subsets of members of $\mathcal U$. Indeed the columns of the evaluation matrix are all indicators of assignments to each $U$. They span exactly the squarefree monomials supported inside some $U$ by multiplication and summing indicators. These monomials are independent by Boolean triangular inversion. Restrict to a free subcube if necessary and use the induced projected sets.

Suppose on each target $i$ the decoded tables differ by a nonzero scalar times $v_i$ except with probability at most $\eta$. The scalar may depend arbitrarily on the edge. Choose $d$ independent target directions and project linearly to their basis coordinates. For each such target separately, couple the two endpoint marginals to fixed target-average marginals, costing at most $\delta_L+\delta_R$ in total mismatch. These couplings can be applied conditionally on their original endpoints. Mix the adjusted endpoints by a fresh independent fair bit to form $Y$. Its law no longer depends on the chosen target. For the target corresponding to coordinate $j$, with probability at least $1-\eta-\delta_L-\delta_R$ the endpoints differ precisely at $j$. Conditional on the pair and $Y_{-j}$, their uniform mixture still has one bit of entropy there. Summing conditional entropies yields
$$
 1+\tfrac12(u_L+u_R)\log_2|F|\ \ge H(Y)\ \ge d(1-\eta-\delta_L-\delta_R).
$$
In particular a retained table on $\Theta(a^2)$ free target bits already forces this exponent in a Boolean implementation, independently of whether the ternary table sampler is uniform. The statement allows a biased support and either sign. It makes no assertion that a new lower-degree or pruned menu has such a table.

## Exact checks

Run python3 -B check.py and compare with [exact.log](exact.log). The dyadic test computes the two actual triangular permutations at each step, exhausts every projected state for three small one-path instances and tests branching paths up to depth four, including wrap states. A nonuniform distribution is checked with integer histograms. The table test computes the rank for all 255 nonempty table families in three coordinates over each of three prime fields. The asymptotic claims use the arguments above.
