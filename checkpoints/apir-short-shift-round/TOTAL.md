# Two physical servers with a polynomial reply

All logarithms are binary. This is the combined bound using the [recursive invariant](DEFECT.md) and repeated pair compression. The single-transfer calculation in [BOUND](BOUND.md) is retained as an intermediate comparison. We give the schedule without its terminal cleanup.

Let $n=\lceil\log N\rceil$, $a=\lceil\log(n+2)\rceil$. Fix a public representation of $\mathbb F_{2^e}$ for the records, for example $e=1$ or $e=\lceil\sqrt n\rceil$. Bit operations are allowed. Both servers hold all $N$ records. We obtain one simultaneous round with zero error for every seed, zero statistical distance of the complete view of either server for each fixed database, and
$$
 \begin{split}
  \log C_{\rm bit}
   &=\beta a^2+O(a\log a),\qquad
        \beta=\frac{1}{2\log_2(3/2)}=0.854755645676\ldots,\\
  V&\le n^{3+o(1)} \quad\text{native words downloaded per server}.
 \end{split}                                                      \tag{1}
$$
These estimates are for a filled implementation. With an initial block enlargement described below the remainder can be taken to be $O(a\log^2 a)$ while retaining server time $N^{1+o(1)}$. Neither variant requires a prior database hint or shared secrets. The budget in (1) is still quadratic in $a$ after taking a logarithm.

## 1. Schedule up to the last lift

Use $k=a$ for (1) or $k=a\lceil\log(a+2)\rceil^2$ for the near-linear time variant. In each case put
$$
               w_j=(k+1)2^j-1,\qquad J=\min\{j:w_j\ge n\}.
$$
Then $J=a-O(\log a)$ and $2^J=O(n/k)$. For the finite initial segment where $J<64$, use fixed messages and have one site return the whole database. This does not affect any asymptotic claim.

Use the [cycle lift in BOUND §1](BOUND.md), the 26 early unit decrements after level 5 and the middle pass [DEFECT (1)](DEFECT.md) using the interpolation of [PASS](PASS.md) with
$$
       A_0=3+12/J,\quad M_0=2(J+1)^2+4J(1+(3\lceil\log J\rceil+3)^2)+6,\qquad
       T\longmapsto T-\lceil(T-M_0)/A_0\rceil
$$
while the point cap $T>J^3$ at each lift. Stop directly after these middle passes at the last level. Thus there is no terminal sweep here. The cap arithmetic is independent of the new choice of $k$. In particular if $T_j$ is the cap after any number of passes at level $j>5$, then with the preceding level completed
$$
       D_j\le 2D_{j-1}+4(2T_{j-1}+1-T_j),\quad
       D_j/2^j\le 1+4(6/32-(T_j+1)/2^j)<2 .
$$
This follows by telescoping from $D_5=32,T_5=5$. The additive slack in $M_0$ is larger than $\log_{1+1/J}D_j+W(h)+A_0$, since $1/\log_2(1+1/J)\le J+1$ and $h\le2J^3+1$. Also $M_0=O(J^2)$ and $M_0<J^3$ for $J\ge64$ (use $3\lceil\log J\rceil+3\le3\log J+6$ and divide by $J^3$, giving decreasing upper bounds). For a term with point degree $r$ above the new cap $T'$, $h=r-T'$ satisfies $A_0h\le r-M_0+A_0$, proving the required cutoff. The power of two in the cyclic width refers to growth of the number of positions. It does not pay for any additional servers.

Use the dictionary of old table names in [BOUND §§2–3](BOUND.md). For precision, at a lift we retain every allowed copy of every child name, and in every middle pass retain every extension by an arbitrary one of the current positions, as well as the old name. Include all rotations. At the end intersect the keys with $[n]$ and take their downward closure, including $\varnothing$. Let $u_0$ be the cardinality of this union. This uses the initial ideas of [UPPER, c8aaa6b](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/UPPER.md), with new pass parameters. All single-step lookup shifts come from the same actual target. Namely for each column label $z$ use $\lambda=1+z+x$ on the first $n$ positions and 1 on padded positions. Expand $\lambda^u$ into the actual directions $x^S$ and use the same binary linear combination of the raw mask coordinates for that lookup. Its shift is $\lambda^u$. The design difference is then $[x=z]$ and weighting columns by their records gives [PAIRS (1)](PAIRS.md). The caps at this point may be taken to be
$$
                 r_0=J^3,\qquad D_0=2^{J+1}.                      \tag{2}
$$

## 2. Exact order of the filled original upload

Let $\nu_j$ be the number of middle passes at level $j$, let $j_0$ be the first active level, and write $\gamma=1/\log(3/2)$. For large $J$ one has $j_0=O(\log J)$ since before activation the cap is $6\cdot2^{j-5}-1$ after level $j\ge5$. A pass above $J^3$ multiplies the cap by a factor in $2/3+O(1/J)$, with both upper and lower estimates uniform. After any active level the cap is between $0.65J^3$ and $J^3$, so every following level is active. For every interval of $l$ consecutive active levels, taking the logarithm of the cap at the endpoints gives
$$
                       \sum_{\rm interval}\nu_j=\gamma l+O(1).
$$
Indeed the starting and ending caps are within constant factors, including the cap just before the first active lift. The intervening lifts have factor $2+O(J^{-3})$. Each pass has log decrease $\log(3/2)+O(1/J)$ bounded away from zero. Thus the count is first $O(l+1)$, and the accumulated error is $O((l+1)/J)=O(1)$. Summing suffix counts yields
$$
             \sum_j j\nu_j=\gamma J^2/2+O(J\log J),\qquad
             \sum_j\nu_j=O(J).                                    \tag{3}
$$

For the upper estimate the keys have size at most $K_0=k+O(J)$. Up to rotation each lift cuts a cyclic gap list in at most $K_0$ places. Explicitly a rotated child key becomes a child key in a linear interval, so one of its cyclic gaps is enlarged by the length outside that interval. A pass on width $w_j$ costs at most $w_j+1$ choices per type. The 26 unit decrements contribute $O(\log(k+1))$ to the logarithm. Restore $w_J$ possible rotations and charge at most $2^{K_0}$ per downward closure. It follows that
$$
            \log u_0\le \sum_j j\nu_j+O(k+J\log(k+J)).
$$

For the lower estimate on **this implementation**, always place a particular child at the first positions of its parent. Start with the initial $k$ positions, retaining them through the early unit passes. Up to and including level $J-1$, at each middle pass add a fresh position outside the current set, and after that keep the resulting key. At any active level $w_j\ge J^3$ and the old key size is $k+O(J)=o(J^3)$. There are at least $w_j/2$ choices each time. Every chosen position remains real since $w_{J-1}<n$. For a final set there are at most $(\sum\nu_j)!$ possible orders in which it could have been reached by this rule. Omitting the final active level costs $O(J)$ in the logarithm by the interval count with $l=1$. Consequently
$$
            \log u_0\ge \sum_j j\nu_j-O(J\log J).
$$
This lower estimate uses exactly the stated convention for keeping all extensions. It gives no lower bound on deleting keys under other rules. Since $J=a-O(\log a)$, (3) now yields
$$
          \log u_0=\beta a^2+O(k+a\log a).
                                                                    \tag{4}
$$

## 3. Actual messages after pairing

Apply [PAIRS](PAIRS.md) starting at (2). Use $i=0,\ldots,L-1$ and stop at $r_L=1$. The complete recursion for all sizes is
$$
 \begin{aligned}
 s_i&=\lfloor r_i/2\rfloor,\qquad
 r_{i+1}=r_i-\lceil s_i/2\rceil,\qquad D_{i+1}=s_iD_i,\\
 B_i&=2^{\lceil\log_2((n-1)D_i+1)\rceil},\qquad M_i=(B_i+1)D_i,\\
 P_i&=(M_i+1)((n-1)M_i+1),\\
 U&=u_0\prod_{i<L}P_i,\qquad
 V=D_L+1+(n-1)D_L(D_L+1)/2 .
 \end{aligned}                                                       \tag{5}
$$
Each physical server receives $U$ bits and returns $V$ elements of the record field. Thus the raw and padded totals are
$$
                 C_{\rm bit}=2U+2eV,\qquad
                 C_{\rm native}=2\lceil U/e\rceil+2V,\qquad
                 C_{\rm padded}=e C_{\rm native}.
$$
Packing uses public $e$-bit coordinates and the final incomplete upload word is padded independently at each site. All earlier masks are the designated constant coefficients of later arrays. The changes in (5) are local transformations of a polynomial identity. Only the final pair of queries and pair of responses are sent. Full-view privacy and correctness are proved in [PAIRS §4](PAIRS.md).

Since $L=O(\log a)$, $\log D_L\le\log D_0+O(\log^2 a)\le a+O(\log^2 a)$, and $\log P_i=O(a)$, (5) gives $\log(U/u_0)=O(a\log a)$ and $V\le n^{3+o(1)}$. Equation (4) proves (1) for all $1\le e\le n^{O(1)}$ with the same leading term on padded wires. The ratio of the new bit-record cost to the specific [c8aaa6b total](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/RESULT.md) is $2^{-(1-\beta+o(1))a^2}$. There is no assertion about a practical crossover.

For the enlarged $k$, the generation estimate of [UPPER §5](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/UPPER.md) still has $2^J J\log(a+2)+a^6=o(n)$. The leaf computation is bounded in [PASS](PASS.md) and [DEFECT §4](DEFECT.md) and the pairing circuits in [PAIRS §5](PAIRS.md) take a further $2^{o(n)}$ factor per term. This gives the stated near-linear variant. For either value of $k$, generating dictionaries, binary shifts and the client weights costs $2^{O(a^2)}$ bit operations with polynomially bounded record widths.
