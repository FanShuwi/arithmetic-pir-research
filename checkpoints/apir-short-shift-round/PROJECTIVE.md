# What the scalar matching method already gives

This note supplies the reduction used in [the comparison](PRIOR.md). It is an application of [Dvir–Shpilka, proof of Lemma 2.5, Claims 2.6–2.8](https://www.cs.princeton.edu/~zdvir/papers/DvirShpilka06.pdf#page=8) and [Goldreich–Karloff–Schulman–Trevisan, §3.4](https://lucatrevisan.github.io/pubs/ldc-pir.pdf). The normalization, binary hashing and entropy ideas are theirs. We spell out the weighted and one-sided accounting to avoid attributing a new exponent to a change from codes to PIR. In particular we do **not** charge the potentially very long name of the opposite server.

## 1. A weighted version with a support restriction at just one end

Use exactly the graph, edge weights, label capacities, spaces and mass $\rho$ in [HANKEL §1](HANKEL.md). All logarithms are binary. Let $s_i\ge1$ be the number of vertices used on the side being bounded, after any restriction to a subset there. Assume every vertex space on side $j$ uses at most $P_j\ge1$ distinct projective points among its nonzero edge vectors. Over $F_q$ one can take
$$
            P_j=1+q+\cdots+q^{V_j-1}.
$$
For $V_j=1$ take $P_j=1$ over any field. A bound on just the directions actually used is enough. Then for either side $i$,
$$
       \rho N\ \le\ V_L+V_R+
             (P_L+P_R)\log_2\big((N+1)s_iP_i\big).                \tag{P}
$$

**Step 1.** At vertex $v$ let $T_v$ consist of possible first nonzero coordinates of nonzero vectors of its local space. By row echelon reduction $|T_v|\le V_j$. Delete an edge labelled $t$ if $t\in T_v$ at either end. The capacity $p_v/N$ per label gives loss at most $(V_L+V_R)/N$. On a remaining edge $a+b=e_t$ neither vector is zero. The two first nonzero positions agree and are strictly before $t$. Indeed the earliest must be at or before $t$, and $t$ was excluded. Normalize each vector by dividing by its first nonzero coordinate. The normalized vectors are identical except at $t$, where their difference is nonzero. This works in all characteristics.

**Step 2.** Split a vertex into its used projective points. Each copy inherits weight $p_v$, hence still has incident mass at most $p_v/N$ per label. The sum of copy weights over both sides is at most $P_L+P_R$. Map each field element appearing in a normalized vector to a fair bit, independently for different values, using the same map throughout. Retain the edges whose mapped vectors differ at $t$. Some map retains mass
$$
              \rho'\ \ge\ \tfrac12(\rho-(V_L+V_R)/N).
$$
Each retained pair now differs at exactly one bit. Remove isolated copies. The set of bit strings on side $i$ has size at most $s_iP_i$. Every string on the opposite side is one of their $N$ possible single-bit changes. Thus the joint support has size at most $(N+1)s_iP_i$, without a bound on the other site's vertex count.

**Step 3.** If $\rho'=0$ the bound follows already. Otherwise let $W\le P_L+P_R$ be the sum of surviving copy weights. Draw a copy with probability proportional to weight and write $B$ for its binary vector. For each $t$ and prefix $c$ of length $t-1$ let $m_{t,c}$ be the total retained edge mass for this label and common prefix. The copies extending $c$ with a zero at $t$ have total weight at least $N m_{t,c}$ by capacity, as do those extending it with a one. The entropy inequality $h_2(x)\ge 2\min(x,1-x)$ gives
$$
 \log_2\big((N+1)s_iP_i\big)
     \ \ge\ H(B)=\sum_t H(B_t\mid B_{<t})
     \ \ge\ \frac{2N}{W}\sum_{t,c}m_{t,c}
     =\frac{2N\rho'}{W}.
$$
This proves (P). One may truncate to finite subgraphs before taking a limit. The argument is valid for arbitrary fractional weights and does not require rounding the opposite law to a multiset of prescribed size.

## 2. Consequences on actual wires

Apply [HANKEL §§5–6](HANKEL.md) only for their conversion of executions to labelled edges. In particular this step still needs the full local-view privacy condition, the affine leaf condition for interaction, and the private-tape argument when relevant. The proof of (P) itself uses none of the polynomial method of HANKEL.

Let $\xi$ be the applicable error charge there and let $W_i$ count incoming bits if the local algorithm is deterministic given public randomness, or in a simultaneous scheme. For a server with independent private coins in a genuine interaction use the two-way history. For $\ell\ge0$ restrict to the event $W_i\le\ell$ and both dimension caps. At fixed conditioning data fewer than $2^{\ell+1}$ strings are possible on this side. By (P) and the trimming bound (8) there,
$$
 \Pr[W_i\le \ell,\ \text{caps hold}]
 \le \xi+\eta_L+\eta_R+
 \frac{V_L+V_R+(P_L+P_R)(\ell+1+\log_2((N+1)P_i))}{N}.          \tag{Q}
$$
Suppose $V_L,V_R\le V$ for fixed $V$, $P_L,P_R\le P$ and the success margin $\gamma=1-\xi-\eta_L-\eta_R$ is bounded below by a fixed positive constant. With certain caps, whenever $N/P\gg\log((N+1)P)$, take $\ell=\gamma N/(8P)$. For large $N$ the probability of exceeding $\ell$ is at least $\gamma/2$, giving expected $\Omega_\gamma(N/P)$ bits **at each site**.

For $V=1$ this proves the field-independent linear lower bound directly. For fixed $q,V$ this is linear with a constant depending on them. For fixed $V>1$ and $q\le N^{1/V}$, $P\le 2q^{V-1}$ gives at least order $N/q^{V-1}$, with a constant independent of $q$. Above this cutoff the uniform $N^{1/V}$ conclusion of HANKEL is stronger than this particular estimate. Field characteristic has no separate role in (P). In particular enumerating only $p$ scalar choices over a proper extension of $\mathbb F_p$ would be unjustified.

Combining the two estimates, for every fixed $V\ge1$ and all finite $q$ the qualified expected bit count at **either** site is
$$
             \Omega_{\gamma,V}\!\left(
                      \max\{N/q^{V-1},\,N^{1/V}\}\right).
$$
Only the second term in the large-field, $V>1$ range needs the new finite inequality in this comparison. This is a lower bound within the stated models. No matching upper bound for general $q,V$ is asserted.

## 3. Keeping the large alphabet and using just one side's support

There is a tighter way to use [Dvir, Claim 3.2 and §3.1](https://arxiv.org/pdf/2512.19638v1#page=9). It improves the finite count, including the leading constant for scalar directions. Write $j$ for the side opposite $i$. With the notation of §1,
$$
       \rho N\ \le\ V_L+V_R+P_j+
                   \frac{P_L+P_R}{2}\log_2(s_i P_i).              \tag{R}
$$
In particular $V_L=V_R=1$ gives $\log_2 s_i\ge\rho N-3$ over every field. This counts vertices on a single side, before any conversion of strings to bit lengths. It does not assert a leading constant of one for the expected length with a general constant failure rate.

Keep the normalized vectors and splitting into projective points from steps 1 and 2, before hashing. Let $S$ be the set of surviving normalized vectors on side $i$. We are done if no edge survives. For each copy on side $j$ with normalized vector $b$ choose a vector $c\in S$ having the longest common initial segment with $b$. Replace the vector at this copy by $c$, irrespective of the incident edge. If $c\ne b$, let $k$ be the first differing position. Every neighbor $a\in S$ first differed from $b$ at the edge label $t$, so $t\le k$. Drop all edges here with $t=k$. If $t<k$, the new pair agrees up to $t-1$ and differs at $t$. Later symbols can now differ as well, which is harmless. If $b=c$ just retain all the incident edges. Dropping at most one label per copy on side $j$ costs at most $P_j/N$ in all. The remaining mass $\rho''$ thus satisfies $N\rho''\ge N\rho-V_L-V_R-P_j$.

Take copy weights and their sum $W$ as in step 3. The random vector now belongs to $S$ whichever side was drawn. For a given coordinate $t$ and prefix of length $t-1$, each remaining edge of that label in this prefix contributes a pair of **distinct** symbols. Assign weight equal to $N$ times the edge mass at each of the two copies. The label capacity ensures these assignments fit inside the original copy weights for this coordinate. Conditional on the prefix, the symbol law is therefore a mixture of equal-weight laws on pairs of distinct symbols, plus the leftover mass. Concavity gives at least a bit per unit mixture weight on such pairs. This is exactly the entropy step of Dvir's claim, with fractional weights. Summing over the chain rule gives
$$
                   \log_2 |S|\ \ge\ H(\text{vector})
                           \ \ge\ 2N\rho''/W .
$$
Since $W\le P_L+P_R$ and $|S|\le s_iP_i$, (R) follows. For the length version (Q), simply replace the numerator of its fraction by
$$
          V_L+V_R+P_j+\tfrac12(P_L+P_R)(\ell+1+\log_2 P_i).
$$
This avoids both the binary hashing loss and the factor $N+1$ in the support. Only longest-prefix replacement needs to be added to the normalization and weighted prefix entropy steps. It gives the same three field regimes as §2.
