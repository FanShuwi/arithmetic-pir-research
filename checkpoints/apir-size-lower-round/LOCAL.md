# Which directions must the two endpoints actually supply?

Everything below is over a field. The rows may have been obtained from a nonlinear protocol by differentiation. Let the target $I$ be uniform in $[N]$. For role $s$ the TV distance between the actual whole query $Q_s$ at any two targets is at most $\eta_s$. The database $X$ is independent of this experiment. We can condition on $X$ throughout. For any event defined by $(I,Q_s)$, replacing its law by the product of its marginals changes the probability by at most $\eta_s$, by convexity. There is no conditioning on a correct seed, on a selected direction, or on a target class.

At fixed $(q,X)$ permit any family of available rows. On an edge, a certificate consists of one row from each end summing to $e_I$. The choice may depend on the whole edge and hidden coins. Zero rows are allowed. We bound the mass $\gamma$ admitting some such certificate. Existence suffices. Select witnesses arbitrarily in proofs.

## 1. Directions and lists, with both replies allowed to change

Let $S$ be the finite set of all nonzero available projective directions from both roles together, at fixed $X$. Normalize each by its first nonzero entry. There are lists $J(z)$, one for each $z\in S$, of size at most

$$L=1+\left\lceil\tfrac12\log_2\max(1,|S|)\right\rceil$$

such that for **every** $y_L+y_R=e_i$ the index $i$ belongs to at least one list $J([y_s])$. The zero vector has empty list.

First give every normalized vector its pivot index. This handles a zero summand, or a summand pivoting at $i$. Otherwise the pivots coincide and the unnormalized entries there are negatives. The two normalized points differ just at $i$, and there they truly differ since the original sum is $1$. For every coordinate $i$ and every nonempty fibre $f$ of the other coordinates, mark $i$ on all but one point in $f$. This covers every such pair.

Here is the simultaneous choice of exceptions. Put $c=L-1$. The network has capacity $|f|-1$ from source to each labelled fibre, one from a fibre to each incident point, and $c$ from each point to sink. For a cut with source-side points $U$, its deficit from the requested total is at most

$$\sum_f (|f\cap U|-1)_+-c|U|.$$

Indeed moving a fibre to the source side saves $|f|-1$ and costs $|f\setminus U|$. For nonempty $U$ take $Z$ uniform on $U$. For $j\ge1$, $j-1\le (j/2)\log_2 j$ (equality at 1 and 2, then use the derivative). Thus the sum is at most

$$\frac{|U|}{2}\sum_i H(Z_i\mid Z_{-i})\ \le\ \frac{|U|}{2}H(Z)\ \le\ c|U|.$$

The middle inequality follows by conditioning on predecessors instead and using the entropy chain rule. Empty $U$ also works. Unit augmentations give an integral maximum flow, hence the marks. For $\{1\}\times\{0,1\}^j$ every nonpivot hypercube edge needs a mark on one of its endpoints, and a nonpivot mark covers just one such edge. This forces at least $j/2$ nonpivot marks on average. These pairs really do sum to a unit after scaling. The factor one half is thus sharp up to rounding and the pivot.

If each local tuple has at most $m$ allowed nonzero directions, then

$$\gamma\le \eta_L+\eta_R+2mL/N. \tag{1}$$

Indeed each site's union of lists is a function of its own query and $X$ and has at most $mL$ entries. This argument also works with arbitrary locally selected subsets of $m$ directions. Over $\mathbb F_p$ with upload lengths $u_s$ one can use $|S|\le m(p^{u_L}+p^{u_R})$. With **no restriction** on contractions inside reply spans of dimensions $d_s$, take $|S|\le\sum_s p^{u_s+d_s}$. For any witness rule choose at each local tuple the directions whose conditional probability is at least $1/m$ (use zero on uncertified edges). Except on mass at most $\eta_L+\eta_R+2mL/N$, each certified edge has an endpoint whose selected direction is locally rarer than $1/m$ **and** lists the target. This says something about the use of replies. The directions need not be visible to the servers and we do not infer a privacy leak.

## 2. Low-dimensional choices, including combinations with arbitrary scalars

The following bound is useful when counting directions as individual points is too expensive. At a local tuple allow the union of $M$ linear spaces each of dimension at most $h\ge1$. Their coefficients can depend on the local tuple, the databases can be symbolic, and no independence is required between the choices of spaces. Define

$$A(k)=M\binom{h+k}{k}.$$

If the queries have $u_s$ native entries over $\mathbb F_p$, then for either starting role $s$ and every integer $k\ge1$, setting $D=\lceil 2(p^{u_s}M)^{1/k}(h+k)\rceil$ gives

$$\gamma \le \eta_L+\eta_R+\frac{k(2Dk+1)A(k)}{N}. \tag{2}$$

Here the privacy loss occurs once per site, even though the proof has $k$ stages. Marks choosing spaces are never assumed to be private.

**Proof.** Use the curve argument of [Ragavan v2, §11.2, especially Lemma 11.6](https://hexagonmath.org/pdf/2612.01006v2#page=117), with a uniform capacity for the set of *usable contributions* per query. Work over a common base field $E$ containing all row and witness entries, then adjoin independent $\xi_i$. Project each row $w$ to $Z(w)=\sum_i w_i m(\xi_i)$, with $m(T)=(T^D,\ldots,T^{2D-1})$. A multilinear homogeneous polynomial $P_0$ of degree $k$ vanishing on all projected starting choices exists since

$$\binom Dk>p^{u_s} A(k).$$

Indeed each space contributes at most $\binom{h+k}k$ restriction equations and the ratio of the two binomials is at least $((D-k+1)/(h+k))^k$. Differentiate along the indices of any nonzero monomial, ending in a nonzero constant. Evaluate along the fixed edge witnesses, alternating sides starting at $s$. Every certified edge has some first zero-to-nonzero transition.

Fix the receiving name, a receiving space, and one transition from $P$ to $\partial_\nu P$. Parametrize its projected points by $Z(w(x))$ in $h$ coefficients $x$. The polynomial

$$P(m(T)-Z(w(x)))$$

has at most $(2Dk+1)\binom{h+k}{k}$ coefficients. At an actual crossing, specialize $x$ in $E$. This polynomial in $T$ vanishes at $\xi_i$ by the preceding value. The coefficient at $T^{D+\nu-1}$ is $\partial_\nu P(-Z(w(x)))\ne0$, since products with two curve entries have degree at least $2D$. Thus $\xi_i$ is algebraic over the field generated over $E$ by those coefficients. Independence bounds the number of such $i$ by the coefficient count. Take a union over the $M$ receiving choices. For each role and query now take the union over its receiving stages. These two target lists together account for at most $k(2Dk+1)A(k)$ possible entries in the sum of the two size bounds. Apply product marginals to the two lists, once per role. Averaging in $X$ proves (2).

More generally the same argument works with $A(k)$ any common upper bound for the dimension of functions on each allowed local set obtained by restricting polynomials in the actual contribution of degree at most $k$. This set can be a finite subset of an $E$-vector space. Choose a basis of restrictions over $E$ before introducing $\xi$. Use $D=\lceil 2k(p^{u_s} A(k))^{1/k}\rceil$ instead, so that $\binom Dk>p^{u_s}A(k)$. In the transition expand the coefficients at each power of $T$ in this same basis. The specialized basis values are in $E$ as needed. This is a bound on local choices after seeing a partner, distinct from a bound only on the initial global interpolation rank.

For comparison, taking $M=1$ and $h=\max(1,d_L,d_R)$ gives the full row criterion used below and in the [earlier robust argument](../apir-relaxed-ais-round/robust/RESULT.md). The useful extra case is $h\ll d_s$ with shared choices at a fixed local query, even where a different space is selected for every partner. The bound concerns the mass of a **two-sided** event. One shallow side alone does not give (2).
