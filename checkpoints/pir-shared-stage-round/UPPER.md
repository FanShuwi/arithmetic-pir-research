# A uniform one-round bit bound

Let $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$. All logarithms in the estimates are binary. This is an improvement within the quadratic scale. We make no claim about priority.

**Theorem.** For $N$ independent bits replicated at two noncommunicating servers, one simultaneous round suffices with fixed worst widths $(U,U,V,V)$ in bits, where for any fixed positive rational $c<1-1/(2\log(10/7))$,
$$
\begin{aligned}
 \log U &\le \biggl(\frac{1}{2\log(10/7)}+c\biggr)a^2
                   + O(a^{3/2}\log a),\\
 V &= \sum_{b=0}^J\binom nb,\qquad
 J=\left\lceil\log\frac{n+1}{1+\lfloor c a^2\rfloor}\right\rceil,\\
 C &= 2U+2V=(2+o(1))\binom nJ,\\
 \log C &= a^2-3a\log a+O(a).
\end{aligned}                                                        \tag{1}
$$
Here and below take $N$ sufficiently large. The coefficient for the upload is $0.981679105$ rounded up at $c=1/100$. To minimize the number of download coordinates one can use, for example, $c=1/36$, giving upload coefficient below $0.999457$ (equivalently $(10/7)^{35}>2^{18}$ for the strict inequality below one). These are two choices of the same schedule. The second makes a larger starting key affordable while keeping the upload strictly lower order than the download.

For each fixed database the TV between each server's complete views for any two indices is zero. Every seed is correct. The protocol needs independent fair client bits only, no setup, no assumed computational hardness or preprocessing. Client work is $2^{O(a^2)}$ and each server uses $N^{1+o(1)}$ bit operations including uniform generation. These are asymptotic bounds with large absolute constants.

We use the lift and dictionary idea from [Ragavan v2, Sections 4–5](https://hexagonmath.org/pdf/2612.01006v2), its gap-one interpolation for the two ends of the schedule, and the sweep and scheduling from [the prior checkpoint](../pir-tensor-round/UPPER.md). The new middle pass uses [three small invariant polynomials and one common pool](PACKETS.md) inside [whole quotient fibers](FIBER-PASS.md). The proof does not assume the prior numerical PIR bound. The two-group move and weight analysis are shared dependencies and are included in the proof. The comparison with $1/(2\log(4/3))=1.204710419\ldots$ is specifically with the bound at `b057e6b`.

## 1. Lifts and three reductions

Write $y_u$ for the bit at a query key $u$ on a given record. For $w$ matching bits $\lambda$ write $\delta(\lambda)_u=\lambda^u=\prod_{p\in u}\lambda_p$. A design satisfies
$$
     F(\lambda,y+\delta(\lambda))+F(\lambda,y)=\lambda^{[w]}.
$$
We use Boolean multilinear representatives over $\mathbb F_2$. Terms with no $y$ can be dropped. Let $T$ bound answer-set size (degree in $\lambda$) and $D$ be a positive upper bound on table factors per term.

**Lift.** On $2w+1$ cyclic positions let $F_p$ be a copy of $F$ on the $w$ positions $B_p$ after $p$. Use
$$
                       \sum_p\lambda_p F_p F_{p+w}.
$$
The two blocks in a summand are disjoint and miss exactly the pivot. In the difference the copies of $\lambda^{[2w+1]}$ give one copy since the length is odd. The two cross sums cancel since $\{p\}\cup B_p=\{p+w\}\cup B_{p+2w}$. The caps become $2T+1,2D$.

**One-unit pass without increasing $D$.** Suppose $A$ has size $r$ and $1\le d<2^r$. To reduce $\lambda^A\prod_{j=1}^d y_{u_j}$, use a field of $2^r$ elements with binary basis $b_p$ indexed by $A$. Put
$$
 x=\sum_{p\in A}b_p\lambda_p,\quad Z_j=\sum_{p\in A}b_p y_{u_j\cup\{p\}}.
$$
At each point $x$ the vector $Z_j+x y_{u_j}$ is unchanged by the shift, even for overlapping sets. The leading coefficient of $\prod_j(Z_j+T y_{u_j})$ as a polynomial of degree at most $d$ in the formal indeterminate $T$ is $\prod_j y_{u_j}$. Interpolate this coefficient from $d+1$ fixed distinct field points, using weights $w_x$, zero elsewhere. For each assignment $\lambda_A$ add to the source term the binary projection of $w_x\prod_j(Z_j+x y_{u_j})$ at its corresponding $x$, with an $\mathbb F_2$-linear projection sending one to one. The added function is invariant. Its coefficient of $\lambda^A$ is the sum over all assignments, precisely $\prod_j y_{u_j}$. Thus the new cap is $r-1$ and the entry count at most $d$. This is the gap-one idea in [Ragavan v2, Proposition 5.7 and Section 9.1.1](https://hexagonmath.org/pdf/2612.01006v2). All field operations here are public coefficient computations over known bits. The full field is constructed by deterministic search for an irreducible polynomial in $2^{O(r)}$ work. For instance enumerate monic candidates and test divisibility up to half degree. The output expansion costs $2^{O(r+d\log(r+2))}$.

**Longer passes.** The two tests (P) and (T) in [FIBER-PASS](FIBER-PASS.md) apply with actual answer size $r$, reduction $h$ and current factor bound $D$. They cost at most $D+3h$ table factors, by Section 3 there. All three passes can extend each old key by at most one position per pass. Always add coefficients before truncation.

## 2. The numerical schedule

Set $k=\max(1,\lfloor c a^2\rfloor)$, $w_j=(k+1)2^j-1$. Take $J$ least with $w_J\ge n$. Use trivial full downloads for the finitely many small values, for example when $J<64$. For large $N$ we have $w_J\le2n+1$ and $J=a-2\log a+O(1)$. Start with $F=y_{[k]}, T=0,D=1$, then make $J$ lifts, with reductions as follows.

1. Just after lift 5, the bounds are $T=31,D=32$. Perform 26 one-unit passes down to $T=5$ with the same $D$. The last pass has $r=6$ and $32<64$. This fixed initial cost saves a whole degree at the end.
2. After each lift, as long as $T>J^3$, use
$$
 A=10/3+12/J,\qquad M=4J^2+20J+80,\qquad
 T'=T-\lceil (T-M)/A\rceil .                                  \tag{2}
$$
Apply the pass only to terms of actual answer size $r>T'$ with $h=r-T'$. Then $Ah<r-M+A$ since $A>1$. Test (P) holds because $\log_{1+1/J}D\le(J+4)(J+2)$ by the factor bound below.
3. After all lifts set $s=\lceil\sqrt J\rceil$, $A'=4s+5$, $M'=\lceil(1+4/s)(J+4)\rceil+9s+40$. Use (2) with $A',M'$ in place of $A,M$ until $T\le M'$. This satisfies (T). Use the one-unit pass for each further decrement to $T=J$ if necessary.

Indeed, after step 1 at level five $D_5=32,T_5=5$. At later stages the recursively maintained bounds satisfy
$$
 D_j\le2D_{j-1}+3(2T_{j-1}+1-T_j),\qquad
 \frac{D_j}{2^j}\le 1+3\left(\frac{6}{32}-\frac{T_j+1}{2^j}\right)<2.       \tag{3}
$$
This follows by telescoping including a partial list of passes. The estimate also holds prior to the last one-unit decrements. Thus $D<2^{J+1}$ and every required decrement with $r>J$ is available. Only the guaranteed numerical bounds are used to generate this plan. There is no dependence on the seed or the outcome of term cancellations.

## 3. Dictionaries and upload

Take a public superset of the query keys. At a lift include every copy in every block. At each pass retain every old key and allow adjoining any single position at the current width. Store a repeated key just once. At the end, identify the $n$ free bit positions with $[n]\subseteq[w_J]$, fixing the rest to zero in every record label. Use the downward closure
$$
    \mathcal D=\bigcup_{u\ {\rm final\ key}} 2^{u\cap[n]},\qquad U=|\mathcal D|.
$$
The actual upload uses this one common list, including its constant. This shares assignment-indicator coordinates across all terms and all sources of the same monomial. See Section 4 for the protocol and [TABLES](TABLES.md) for the rank of this encoding. For $N$ not a power of two we need only the upper bound.

Let $\nu_j$ count (2) with $T>J^3$ at level $j$, excluding all initial and terminal reductions. On any suffix of levels of length $l$, the number of these passes is at most
$$
             \frac{l}{\log(10/7)}+O(1).
$$
Indeed for large $J$, a pass above $J^3$ contracts $T$ by factor $7/10+O(1/J)$ since $M=O(J^2)$. The initial post-lift size is at most $2J^3+1$, so only a bounded number of passes occur per stage. After the first stage requiring such a pass the ending value lies in $[0.65J^3,J^3]$, so every later lift requires one. Start at the first active stage of the suffix. Its initial post-lift $T$ is at most $2J^3+1$, and each following lift has factor $2+O(J^{-3})$. Taking logarithms up to the last post-pass value proves the suffix estimate, since the accumulated $O(1/J)$ terms are bounded. A suffix with no passes needs no estimate. Hence $\sum j\nu_j\le J^2/(2\log(10/7))+O(J)$.

The terminal (T) steps contract $T-M'$ by at least the relative amount $1/(4s+5)$ until integer termination. They take $O(\sqrt J\log J)$ steps. The last unit decrements take $O(\sqrt J)$ steps. Thus the maximum key size $K$ is at most $k+O(J)$.

Counting up to cyclic rotation, a lift can give at most $K$ new key types per old type. Cut the cyclic gap list at the gap into which the new positions are inserted. There are at most the key size many choices. All keys here are nonempty. A pass multiplies the number of types by at most $w_j+1$. Finally restore at most $w_J$ rotations per type. Each key of size $b$ contributes at most $2^b$ monomials, so
$$
 \log U\le K+\log w_J+J\log K+
           \sum_j \nu_j(j+\log(k+1))+O(J^{3/2}\log J).
$$
The last term covers the two terminal schedules and the constant number of passes at level five. This proves the first bound in (1).

## 4. Messages, answers and all-seed proof

Take distinct binary labels $z$ for the $N$ records, for example the binary strings for $0,\ldots,N-1$, padded as in Section 3. Draw independent fair $Q_S$ for $S\in\mathcal D$. Send $Q$ to the first server and $(Q_S+i^S)_{S\in\mathcal D}$ to the second for the target label $i$. All arithmetic is binary. The entire second query is a permutation of the cube for each target. Both complete query laws are uniform. With local deterministic computation this gives TV zero for each complete single-server view at every fixed database.

For a query $Q'$ at either server compute local lookups on record $z$ by expanding the following indicator in a formal Boolean target $\theta$:
$$
  E_{u,z}(\theta)=\prod_{p\in u\cap[n]}(1+z_p+\theta_p)
                 =\sum_{S\subseteq u\cap[n]} c_{u,z,S}\theta^S,\qquad
  y_u(z)=\sum_{S\subseteq u\cap[n]} c_{u,z,S}Q'_S.
$$
The two lookups differ by $E_{u,z}(i)$. This is exactly $\lambda^u$ for $\lambda_p=1+z_p+i_p$ on free positions and $\lambda_p=1$ on padded ones. The lookups need no independence across keys.

At each endpoint compute the multilinear polynomial
$$
        A_{Q'}(\theta)=\sum_z X_z F(\mathbf1+z+\theta,y(z)),
$$
where $\theta$ is also zero-padded. Its degree is at most $J$. Send **its $V$ coefficients**, once each, including zeros. This second aggregation avoids transmitting a separate answer for every assignment on each answer set. Even at the same cap $J$, the latter would use $\sum_{b\le J}2^b\binom{w_J}{b}$ bits per server. The client evaluates both polynomials at $i$ and adds. The coefficient of $X_z$ is $\Delta F=\lambda^{[w_J]}=[z=i]$, for every seed and every database. These protocols are linear in the data, with no computational assumption.

The ratio of consecutive binomial terms when moving downward from $J$ is at most $J/(n-J+1)=o(1)$. Thus $V=(1+o(1))\binom nJ$ and $\log V=J(\log n-\log J+\log_2 e)+O(\log J)$ by the factorial estimate, since $J^2/n=o(1)$. This gives (1), with $U=o(V)$ from the strict slack in the leading coefficient. The exact formula rather than the leading coefficient resolves the charge for all four messages. It need not be the minimum width for this design.

## 5. Implementation

The client generates the lists by sorting and deduplication. All intermediate lists obey the same $2^{O(a^2)}$ estimate. It need not generate the design itself. The servers can generate it by the algorithm in [FIBER-PASS, Section 5](FIBER-PASS.md), together with Section 1 here. Specifically $m=r+1=O(\min(2^j,J^3)+1)$ at stage $j$ and $D=O(2^j)$. The log of the number of terms is at most doubled at a lift plus $\log w_j$, and grows at most additively by $O(2^j\log(a+2))$ at a pass. Summing after amplification by $2^{J-j}$ gives $O(2^J J\log(a+2))$ for $O(J)$ total passes. The intermediate elimination cost adds $O(J^6)$ to the log of the time, since the dense systems are scratch work only. Thus
$$
  \log(\text{generation work}+\text{work per record})
      =O(2^J J\log(a+2)+a^6)=o(n).
$$
This includes polynomial factors for expansion, comparison, homogeneous-coordinate conversion, and sorting. In particular expanding each final matching monomial of size at most $J$ in $\theta$ and summing into the common coefficient dictionary takes at most $2^J$ contributions per term per record. Thus the time is $N^{1+o(1)}$ per server on a word RAM including bit costs. Fixed finite identity tables are constant parts of the uniform algorithm. There is no free table of size growing with $N$. Rational arithmetic, integer ceilings and bit-length operations suffice for the schedule.

The same linear sums apply to native characteristic-two records with one native element per response coordinate. No lift to native fields of other characteristics is claimed. The main comparison here is ordinary information-theoretic two-server **bit** PIR.

## 6. Comparing the sum of the four messages

With $c_1=1/100$ and $c_2=1/36$, write $J_i=J(c_i)$. For all sufficiently large $n$, $J_1-J_2$ is either one or two. Indeed the ratio of the two initial $k+1$ values tends to $100/36$, strictly between 2 and 4. Formula (1) then gives
$$
       \frac{C(c_2)}{C(c_1)}
       =(1+o(1))\left(\frac{a}{n}\right)^{J_1-J_2}.
$$
Thus the $1/36$ version is preferable for **total bits** asymptotically despite its weaker leading bound on the upload. There is no finite crossover claim. At the same cap $J$, replacing the per-assignment dictionary with the coefficients in Section 4 also saves at least a factor $(1-o(1))2^J$ in the download. This comparison to the specified uncompressed interface does not claim optimality of the new interface.

For the literal old scheduled table family at `b057e6b`, [TABLES](TABLES.md) establishes a matching lower estimate on its log cost. Thus for the old actual full-superset implementation, even the comparison of lengths gives
$$
 \log\left(C_{\rm old}/C(c_2)\right)
    \ \ge\ \left(\frac1{2\log(4/3)}-1-o(1)\right)a^2 .
$$
The length comparison uses that base's specified numerical schedule and retained table shifts. The new proof of (1) stands independently of whether further validation changes the comparison baseline.
