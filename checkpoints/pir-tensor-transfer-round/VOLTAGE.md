# A sharp obstruction to using local names to undo arbitrary feedback

[REINDEX](REINDEX.md) gives a sufficient way of converting arbitrary interactions into simultaneous PIR. Here is a family for which that step intrinsically costs a power of the database length. Every local relabelling, random splitting, merging and prediction matrix may be reoptimized. Yet the interaction is itself built using a simultaneous protocol! Thus a change of **representation** of the recovery problem can do much better than transferring the original distribution by this test. In particular there is no conclusion separating the optimal interactive and simultaneous costs. All logs are binary unless marked.

## 1. A short, perfectly private, zero-error calibration

Let $m=2^{3k}$, $q=2^k$, $N=mk$. Store $m$ independent $k$-bit records $X_a$ indexed by $a\in\mathbb F_2^{3k}$, and identify each record with $\mathbb F_q$ in a fixed binary basis. Write $\beta(a)$ for projection to the first $k$ index coordinates, as a field element. Fix indices $o,c$ with $\beta(o)=0,\ \beta(c)=1$. The query is for bit $j$ of record $d$. All randomness is independent fair bits at the user. The servers are deterministic.

Prepare a residual word on $m-1$ records,
$$
                Y_d=X_d+\beta(d)X_c\qquad(d\ne c).
$$
The omitted record would be zero. Choose any exact simultaneous protocol on the residual word using a uniform mask $u$ in a set of size $V$ a power of two, partner $\pi_{d,j}(u)$ a permutation, and deterministic server responses. Use a fixed dummy target when $d=c$. Write $L_A,L_B$ for the reply bit budgets of the base. One such protocol is the [shared stage protocol](../pir-shared-stage-round/UPPER.md). No finer constant in its analysis is used.

1. Send uniform $a$ to A and $b=a+d$ to B. A returns $X_a$. Let $D_a=X_a$ when nonzero and $D_a=1$ otherwise.
2. Take independent uniform $z\in\mathbb F_q$ and $u$ as above. Send $(z,u)$ to A and $(t,v)=(z+\beta(b)D_a,\pi_{d,j}(u))$ to B. Receive the base responses on $Y$ and also the respective field elements
$$
             (z+\beta(a)D_a)X_c+X_o,\qquad tX_c+X_o .
$$

Their sum is $D_a\beta(d)X_c$. Divide by the known nonzero $D_a$ using ordinary bit computation. Add bit $j$ of the result to the recovered residual bit, taking the residual as zero for $d=c$. This is exact at **every** mask. The user does not learn $X_c$ for free. The mask correction genuinely supplies the term missing from the residual in this implementation.

At each fixed database the two local request streams are individually uniform, even though their joint permutation depends on a lookup. Indeed given $b$ the second-round $z,u$ are fresh, and the shift and permutation preserve their uniform product law. A's first and second requests are independent uniform by construction. Each answer is fixed by its own requests and the word, proving perfect privacy for the full single-server views. The totals, in bits and in order of the two uploads and two downloads, are
$$
       (4k+\log V,\ 4k+\log V,\ 2k+L_A,\ k+L_B).                    \tag{1}
$$
The extra work is linear in the number of records times polynomial in $k$ with a fixed field representation. One can generate the field by trial at cost polynomial in $m$, and rebuild $Y$ on each execution. No preprocessing assumption, arithmetic gate restriction or computational assumption is needed. In particular the added cost is $O(\log N)$ **bits**, not a factor per base letter. This is a calibration at the old order of growth, not a faster upper bound.

## 2. The obstruction and its quantifiers

Write $R=mqV$. At each word and target, the original pair of traffic transcripts is a uniform matching between $R$ possibilities on each side, since the requests determine the full local traffic at that word. The matching of the request triples is
$$
   h=(a,z,u)\longmapsto h'=
          (b,z+\beta(b)D_a,\pi_{d,j}(u)),\quad b=a+d .              \tag{2}
$$
Allow arbitrary separate kernels to sites with $M_A,M_B$ names as in [REINDEX (3)](REINDEX.md). Each may use the **entire word**. Also allow arbitrary additional client tags appended to the local records, including conditional random tags, and arbitrary public nonnegative operator contractions $W_{d,j}$ in the tail test. The same $W_{d,j}$ is used at every word, which is essential. Every such choice satisfies
$$
 \boxed{\left(\mathbb E Z^{-1}\right)^2
          \ \le\ \frac3q+
             O\left(\sqrt{\frac{\ln(2q V M_*)}{m}}\right).}         \tag{3}
$$
Here $M_*=\min(M_B,N M_A)$, and $Z$ is the likelihood factor in REINDEX, not the mask $z$. In particular for $\log_2 M_*+\log_2 V=m^{o(1)}$ we get
$$
     \mathbb E Z^{-1}\le(\sqrt 3+o(1))q^{-1/2},\qquad
     \Pr[Z\le D]\le(\sqrt 3+o(1))D q^{-1/2}.                         \tag{4}
$$
Thus **either** one of the two site spaces may be arbitrarily large, provided the other satisfies the bound. The right-hand side of (4) is inverse polynomial in $N$ at every cutoff with $\log_2 D=o((\log_2\log_2 N)^2)$. With posterior predictors the Shannon price $\mathcal D$ in REINDEX is at least $k/2-O(1)$ by Jensen. It is at most $k/2$ by a simple choice in §5. The cap test alone therefore cannot be a universal way to remove feedback cheaply. In particular this bound is robust to selecting a small profitable subset of true paths rather than transferring all paths. Any info-limited common record satisfying the small list condition of [REINDEX §6](REINDEX.md) is covered by including the list index in the sites.

## 3. A contraction per word, with or without appended tags

At a fixed word let $F$ be the $R$ by $M_A$ matrix
$$
     F_{h,s}=\frac{J_X(s\mid h)}{\sqrt{\sum_{h_0}J_X(s\mid h_0)}},
$$
omitting empty columns or filling them with zero. Define $G$ analogously on B. Suppress $X$ in these matrices. Each is a nonnegative operator contraction. For a vector of site values take a convex combination at each row with the kernel as weights, use Jensen for its square, and then sum the columns. In particular each row has norm at most one.

On an edge of (2) the traffic probability is $1/R$, both marginal masses $1/R$, and the site marginals are the two column sums of the kernels divided by $R$. Substituting into [REINDEX (3)](REINDEX.md) gives
$$
         \mathbb E Z^{-1}
   \ \le\ \mathbb E_{X,d,j,a,z,u}
       \langle F_{a,z,u}, W_{d,j} G_{b,z+\beta(b)D_a,\pi_{d,j}(u)}\rangle .
                                                                    \tag{5}
$$
Rows used in inner products are treated as column vectors. There is equality with no tags. To see the inequality with tags, at a fixed word and index sum the reciprocal over the actual augmented paths. In each term the path probability cancels its copy in (3) of REINDEX. The two marginal weights are the **index averages**, now on the augmented alphabets. Extend the sum over compatible tags on each base edge to all pairs of tags by nonnegativity. This replaces each kernel by its mixture over that side's tags given its old record and the word, under the index average. The site marginals are unaltered. Apply the untagged identity with these mixed kernels. This step does not require the two original tags to have been independent.

## 4. Squaring before looking at a single data block

In (5) replace $d$ by $b=a+d$, so $b$ is independent uniform given $a$. Use Cauchy–Schwarz against the F rows **after averaging over $b$**, keeping $X,j,a,z,u$ fixed in that inner average. The square on the left is at most the mean over $j,b,b'$ of
$$
 \mathbb E_{X,a,z,u}
   \left\langle
     G_{b,z+\beta(b)D_a,\pi_{a+b,j}(u)},
     C_a G_{b',z+\beta(b')D_a,\pi_{a+b',j}(u)}
   \right\rangle,\quad
 C_a=W_{a+b,j}^{\mathsf T} W_{a+b',j}.                               \tag{6}
$$
The chance that $\beta(b)=\beta(b')$ is $1/q$. Charge at most one there. Fix the other $j,b,b'$ with unequal projections. Put $\omega=\beta(b)+\beta(b')\ne0$ and $\sigma_a=\pi_{a+b',j}\pi_{a+b,j}^{-1}$. Change variables to the first right mask $t,v$. For the two stacked vectors $\mathbf g_b=(G_{b,t,v})_{t,v}$ and $\mathbf g_{b'}$ the expression (6) is
$$
 \frac1{qV}\mathbb E_X\left\langle
      \mathbf g_b,\ \left(\frac1m\sum_a P_a(D_a)\right)
          \mathbf g_{b'}\right\rangle,\qquad
 (P_a(w)h)_{t,v}=C_a h_{t+\omega w,\sigma_a(v)} .                    \tag{7}
$$
Each $P_a(w)$ is a square contraction of dimension $q V M_B$. For norm estimates its effective dimension is at most $q V M_*$, since the joint span of all rows of all $W_{d,j}$ has dimension at most $N M_A$ and $C_a$ is zero on its orthogonal complement, with range in that same span. Restriction to the span is for concentration only. Entrywise nonnegativity below uses the original coordinates. All the blocks $X_a$ are independent on a uniform word. **The vectors in (7) can depend on all those blocks.** Replace the middle operator by its expectation, paying at most
$$
     \mathbb E\left\|\frac1m \sum_a(P_a(D_a)-\mathbb E P_a(D_a))\right\|
       \ \le\ O\left(\sqrt{\frac{\ln(2qVM_*)}{m}}\right) .           \tag{8}
$$
Indeed $\|\mathbf g_b\|,\|\mathbf g_{b'}\|\le\sqrt{qV}$, and the centered operators are independent, mean zero and bounded by two. Apply [Tropp, Theorem 1.3](https://arxiv.org/pdf/1004.4389#page=4) to their self-adjoint dilations, whose squares are bounded by $4I$. The expectation estimate follows by integrating $\min(1,2qVM_*\exp(-m t^2/32))$. No union bound over $b,b'$ or over assignments is needed. This is an expectation bound for every public family fixed before the word. A simultaneous operator bound for *all* public families on one particular word is not asserted.

For the mean operator keep $G$ frozen at its actual value and use an independent block in $P_a$. Each shift has probability at most $2/q$ since zero was mapped to one. The matrix entries are nonnegative. Therefore the contribution at each $a$ is at most
$$
 \frac{2}{q^2 V}\sum_v
   \left\langle\sum_t G_{b,t,v},\, C_a\sum_{t'}G_{b',t',\sigma_a(v)}\right\rangle
     \ \le\ \frac2q.                                                \tag{9}
$$
Both summed rows have norm at most $\sqrt q$, by applying the adjoint of the contraction $G$ to an indicator of $q$ rows. Add the exceptional $1/q$ and the cost (8). This proves (3). The base permutations were entirely unrestricted. In particular $v$ may be far longer than any individual field symbol.

## 5. Tightness and limitations

Take $S=(a,z,u,X_a)$ and $T=(b,t,v)$. At fixed word both are injective renamings. Given $i,S$ the other site is determined, and given $i,T$ the possibilities for $S$ correspond exactly to the $q$ equiprobable values of $X_a$ (the second request is uniform at every fixed word). Using posterior predictions gives $Z=\sqrt q$ on every execution. Thus the order of (4) for the reciprocal mean and the additive accuracy of $k/2$ for the best Shannon cost are both sharp. The interaction transmits only one extra block and two corrections, not an entire table of lookup values.

One cannot conclude that a simultaneous protocol must pay this loss. The **same task** can simply use the base family directly on the whole word. Also (5) only charges a transfer through the given traffic. A different joint decoder may algebraically cancel or replace the correction without ever agreeing on the two actual streams. This example shows exactly why one should examine what the feedback computes for a proposed new upper bound. It is quite possible for the law of the feedback to resist even stochastic alignment while its contribution to the logical task costs very little.

## 6. Check and an important bypass

Run `python3 -B voltage_check.py | diff -u voltage.log -`. For the toy counts $k=2,m=q=4$ (not the asymptotic choice $m=q^3$), the residual protocol sends uniform parity masks on the six bits with the omitted block removed. All $2\,097\,152$ paths are checked, including both marginals and the sharp predictor in §5. The second check uses word-dependent permutations of the right-hand labels and verifies the second moment and independent substitution at the toy sizes. The third checks strict inequality upon adding a shared random path tag. Neither the tail rates nor the matrix concentration are inferred from these examples.

One may freeze most data blocks to a constant, keep a sparse subset of targets, and then $D_a$ is usually fixed. Thus using (3) **on the original distribution** does not rule out a traffic transfer on a subdatabase. [ROBUST](ROBUST.md) changes the lookup so that this bypass fails for all public restrictions of polynomial dimension, even nonlinear. The distinction matters when only the order of communication is at issue.
