# The point budget and the bit budget

The starting point is commit `be355b1f46aaa0c8352c4c5593cec123441347f0`. All relative links to earlier proofs refer to that unmodified checkpoint. Let $N\ge 2$, $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$. All logarithms in length estimates have base two. The native field is $F=\mathbb F_{p^e}$. A record is one arbitrary element of $F$. Neither $p$ nor $e$ needs to be supplied. We use the full arithmetic model. In this file we condition on a successful choice of one public element $g$ independent of the logical protocol. [SAMPLER.md](SAMPLER.md) deals with the choice of $g$ and the other tapes.

## 1. A logical interface

Fix a rational $0<\delta<1$. Put
$$
\ell=\lceil\log_2(2m)\rceil,\quad J=16384\ell^2,\quad
t_*=4096\ell,\quad H_*=3m,\quad b_0=\lceil n/m\rceil .
$$
Choose a sufficiently large **constant** power of two $m$ so that
$$
                  6(2J+t_*+8)/m < \delta .
$$
The first such power has $\ell=O(\log(2/\delta))$, by rounding up a sufficiently large absolute constant times $\delta^{-1}\log^2(2/\delta)$. The constants are large. Write
$$
 \mathcal S=\{S\subseteq[m]: |S|<t_*\},\quad
 M=3^{\min(n,t_* b_0)},\qquad W=H_*|\mathcal S|.
$$
Then $\log W=O(\ell^2)$.

Suppose both parties and the client can construct the same commutative $F$-algebra $\mathcal A$ of rank $c\le b$, with ordered basis starting at $1$, and $M$ points in it with pairwise **unit** differences. The logical protocol has uploads of $Q_0$ bits as defined in (3), with $Q_0=O_\delta(N^{\delta/2})$ eventually. Its common answer width is
$$
                   V_0=2\max(2,W b)+1.                              \tag{1}
$$
It has exact marginal privacy and correctness on every logical tape conditional on this public choice. Its answers are linear in the native records. The number of points governs the algebra rank in this reply.

### Inputs from the previous proof

Use [STRICT](../../apir-two-front-round/upper/STRICT.md) through its early reduction and wrap repair, with its final integer-algebra interpolation replaced as below. We recall the dependencies to specify precisely which choices may vary.

* In each independent alphabet $q=2,3$, put the padded database on $(\mathbb Z/q)^n$, choose $\alpha$ there and put $u=i-\alpha$. Block lengths $b_B$ differ by at most one. Fourier expand a unit column, expressing the hidden characters of $\alpha$ in bits indexed by block, local frequency and symbol. Work first over $\mathbb Z[\omega_q,1/q]$, with $\omega_2=-1$ and $\omega_3^2=-1-\omega_3$. A nonempty word initially has at most $m$ letters. There are fresh pads for all local probes on all old bit labels, with a single-block probe in the binary branch and an ordered pair of distinct blocks with opposite frequency signs in the ternary branch.
* At $t\ge t_*$ active blocks take $d=\lfloor t/(2048\ell)\rfloor$ and $d'=(q-1)d$. For a word of length $H\le H_*$ the $5(d'+1)\lceil\log_2(H+1)\rceil$ primary and $d'+2d$ extra probes fit on disjoint active blocks, including the pairs. The identities of [RESOLVENT, Section 3](../../apir-two-front-round/upper/RESOLVENT.md), [LONG](../../apir-two-front-round/upper/LONG.md), [SLOTS](../../apir-two-front-round/upper/SLOTS.md) and [INTEGRAL, first part](../../apir-two-front-round/upper/INTEGRAL.md) use actual bits as centers. Each translated value is $\beta+v^{-1}X_\gamma$ for the chosen probe $v$. The slot error with more than $d$ auxiliary letters lowers the active count by at least $d+1$. In the center term the nonempty specifications with at most $d$ nonzero multiplicities modulo $q$ cancel by the word equations. Each other retained term also loses at least $d+1$ active blocks, since a nonzero exponent deletes one member of a ternary pair or the corresponding binary block. Only the surviving errors are expanded for recursion, with their signs. This uses the bit identity at actual centers without imposing a Boolean equation on a formal input. Repeated labels are allowed. The word length increases by at most $2d$. Thus it stays at most $m+2m$, and after $J$ steps no count $\ge t_*$ remains, since $m\exp(-J/(2048\ell))<1$.
* Each early raw component has $w=8n$ bits. There are $f_q=q-1$ components per cyclotomic coefficient. Translate cyclically modulo $2^w$, adding at most one in absolute value in each component. In the terminal query the shift is $[u_S=c']X_\gamma$ on an integer pad, with $c'$ an assignment. These translations give a permutation of the entire tuple for each target, by recovering $\alpha$ first and then recovering raw components in order. On regular tuples (all raw components strictly between 0 and $2^w-1$) the shifted values agree with the ordinary integer formulas. The other tuples are repaired below.
* If $q^{\lambda_q}$ clears the word tables, multiply by $D_q=q^{n+J\lambda_q}$ before using the native field. The slot weights are integral. Project the early contributions and terminal tables onto the constant coefficient in the cyclotomic basis after clearing. Each hidden bit commutes with this projection. The remaining recipes are linear forms on native data with integer coefficients. They have the form
$$
                 f(u_S)\prod_{j=1}^H X_{\gamma_j},\qquad
           S\in\mathcal S,\quad 1\le H\le H_* .
$$
The bits $X_\gamma$ are known on the raw side. The recipe for $f$ is known at both sides, independently of the masks. The earlier scalar contributions, including terms with no hidden letters, are evaluated at the translated site. After terminal evaluation the two branches return $D_2 x_i,D_3 x_i$. Their scales are coprime, so a fixed integer Bézout combination gives $x_i$ in every characteristic. The interpolation below incurs no additional scale.

## 2. Terminal computation in a possibly split algebra

Fix $S$, with $M_S=q^{\sum_{B\in S}b_B}\le M$ assignments. Index the first $M_S$ nodes by these assignments and write $z=z_{u_S}$. Interpolate $f(c')=\sum_{\nu<M_S}f_\nu z_{c'}^\nu$ in $\mathcal A$, embedding each native value at $1$. The Vandermonde determinant is a unit. In $\mathcal A[Z]/(Z^{M_S})$ put
$$
 B_j=\sum_{c'}\frac{\beta_{S,c',\gamma_j}}{1-z_{c'}Z},\quad
 L_j=\sum_{c'}\frac{Y_{S,c',\gamma_j}}{1-z_{c'}Z}
     = B_j+\frac{X_{\gamma_j}}{1-zZ},\quad
 \mathcal L_f(A)=\sum_{\nu<M_S} f_\nu [Z^\nu]A .
$$
The inverses are finite geometric series. The translated site knows $u,Y$ and adds the **constant basis coordinate** of
$$
             \mathcal L_f((1-zZ)^{H-1}\prod_j L_j)
$$
to its scalar. The raw site knows $X,\beta$ and adds the whole polynomial
$$
 R_f(T)=\mathcal L_f\left(\sum_{\varnothing\ne I\subseteq[H]}
        (1-TZ)^{|I|-1}\prod_{j\in I}B_j\prod_{j\notin I}X_{\gamma_j}\right)
$$
to its list for $S$. $T$ is formal, $\deg R_f\le H-1$. It sends all $c$ basis coordinates of each of the $H_*$ coefficients of each summed list. It never uses $u$. The client evaluates at $z$, projects **after evaluation**, and subtracts. In the expansion of the translated expression every nonempty choice of pads is exactly the corresponding summand in $R_f(z)$. The empty choice gives $\mathcal L_f((1-zZ)^{-1})\prod_j X_{\gamma_j}=f(u_S)\prod_j X_{\gamma_j}$ embedded at $1$. This verifies the computation also for $S=\varnothing$, for $H\ge p$ and for repeated labels. Projection before the client's evaluation can fail, as checked in [nodes.py](nodes.py).

No expansion of the records themselves into subfield symbols is needed. Arrays of length $M_S$ with truncated convolution and an expansion over the $2^H-1$ nonempty subsets suffice. There is no array of length $M_S^H$.

## 3. Length check for fixed $m$, with all corrections

The earlier proof [STRICT](../../apir-two-front-round/upper/STRICT.md) stated its asymptotic conclusion for $m\to\infty$. We verify separately what is needed at **fixed** $m$. A sufficient allocation is
$$
\begin{aligned}
 E_2 &= \sum_B(2^{b_B}-1),\qquad
 E_3 = \sum_{B\ne C}(3^{b_B}-1)(3^{b_C}-1),\\
 L_{0,q}&=\sum_B q(q^{b_B}-1),\qquad
 L_{j+1,q}=L_{j,q}(1+w f_q E_q),\\
 B_q&=\sum_{0\le j<J} f_q E_q L_{j,q}
     +L_{J,q}\sum_{S\in\mathcal S}q^{\sum_{B\in S} b_B}.             \tag{2}
\end{aligned}
$$
Here $E$ counts the early probes, $L$ counts the live label dictionary and $B_q$ counts the raw pad components. $E_q\le m^2 3^{2b_0}$ and $L_{0,q}\le 3m\,3^{b_0}$. With
$$
              U_q=3n+w B_q+1,\qquad Q_0=1+U_2+U_3+n+2,             \tag{3}
$$
we obtain
$$
       \log Q_0\le (2J+t_*+8)b_0\log 3+O_m(a)
                  \le(\delta/2)n
$$
eventually. In particular the fraction of nonregular tuples is at most $2B_q 2^{-w}$, much less than $1/(1+2^n(N-1))$. No $o(n)$ estimate on $\log B_q$ is required.

Here are the corrections behind (3).

1. For an ideal uniform tuple in a branch there are $D=q^n 2^{wB_q}$ choices and $B=D-q^n(2^w-2)^{B_q}$ are nonregular. Use an independent tag $j$ in $[0,2^n)$ on the translated side, which always also returns $D_q x_j$ or zero for a padded record. The entire translated name and tag are private. On each nonregular tuple replace the raw query by an explicit request for $D_q x_i$. Reserve the first $2^n(N-1)B$ regular tuples in a target-independent order. On each of those with $j=i$ replace the raw query by an explicit request for a different index, in equal groups, and decode with the extra translated coordinate. Each explicit name has $2^n B$ copies, and each ordinary raw name loses a target-independent number of copies. The raw side never sees $j$. Indices start at zero. Mixed-radix rank suffices to implement the reserve.
2. The ideal binary branch is dyadic. For the ternary branch use [FAIR, Part 1](../../apir-two-front-round/upper/FAIR.md) to simulate the entire ideal sampler including the wrap corrections. For clarity, let $K=2^nD$, use a uniform slot in a power of two $F_0\ge4N^2 K$, use the first $A=K\lfloor F_0/K\rfloor$ slots modulo $K$, and mark the rest. Use a second power of two $H'\ge2A$, set $c'=A\lceil H'/(2A)\rceil$ and $u'=c'(F_0-A)/A$. On a mark, send explicit requests $(i,i),(i,\bot),(\bot,i)$ for the scaled records with counts $2c'-H',H'-c',H'-c'$. On an ordinary slot run the ideal pair. For clarity on the balancing step, on the second slot allocate $u'$ copies for each pair of tags in $[N]^2$ except $(i,i)$, here $[N]=\{0,\ldots,N-1\}$. If the first tag is $i$ substitute the other site's ordinary query by an explicit request for its tag. If the second is $i$ do the converse. In the remaining allocated slots keep both ordinary queries with these tags. On unused slots keep ordinary queries with dummy tags. Each ordinary query gets an extra response coordinate for its auxiliary tag. Thus either the ideal decoder works or a visible tag gives the needed scaled value. The allocation fits since $(N^2-1)u'\le H'$. Each ordinary site sees each nondummy tag with $(N-1)u'$ copies per successful first slot and a fixed dummy count. Each explicit tag has $(F_0-A)c'=Au'$ copies per site, apart from a fixed dummy count. This verifies whole-name privacy.
3. Both final bit tapes are independent. Include a role flag in (3). The $2n$ public coordinates in bits, $wB_q$ pad bits, $n$ tag bits and one explicit flag per branch fit in $U_q$. The extra $n+2$ bits and one answer slot implement the ternary fair conversion. The regular translated role uses one scalar plus a wrap slot in each branch. The raw role uses at most $W b$ per branch before the fair slot. This gives (1).

All ordinal operations take time polynomial in their bit lengths. The early finite systems depend on $m$ and use the integral solutions at the linked checkpoint. At fixed $m$ their sizes are constants. The number of terms from one word per stage is at most $2^{O(m(a+\ell))}$, accounting for actual pad spellings, and only $J$ steps occur. Together with (2), the $q^n$ frequencies, $N$ columns, interpolation on at most $M$ nodes and the slot schedules, this is polynomial in $N$. Uniform generation uses the same known-bit arithmetic for comparisons and selection. Integer scalars, including signs, are built from $0,1$ by doubling, addition and subtraction. A finite initial segment failing the block or wrap tests can use constant queries and full download. The tests themselves use polynomial-size integers and do not enumerate the raw tuples.

The same formulas apply for computable growing $m\le n/a^3$ under the size estimates of STRICT. In that case $\log Q_0=O((n/m+a)\ell^2)$, and $W=2^{O(\ell^2)}$. We will use this option only to state a variable tradeoff.

## 4. Obtaining the points and packing bits are separate operations

Choose a polynomial-time computable $s\in[1,n]$ and assume $|F|\ge 2^s$. Put
$$
 b=\min\{j\ge1:2^{sj}\ge M\},\qquad
 D=\min\{j\ge1:p^j\ge2^s\}.                                       \tag{4}
$$
$D$ is now the degree threshold, distinct from the tuple count in Section 3. In this section and the sampler it is the only use of $D$. Test the characteristic by adding ones and testing for zero through $C=\max(2^s,M)$, a polynomial in $N$. If there is no hit, $p>C$. In this case use $D=1$, the prime integers $0,\ldots,M-1$ as nodes and $s$-bit integers in the prime subfield as packed symbols. There is no need for further information about $p$. For known $p$ take $g$ of degree at least $D$, or fix $g=1$ if $D=1$. We pay for one transmitted element $g$ at each site. All degree tests through a bound $z$ ask whether $g^{p^j}=g$ for $1\le j\le z$ in order. They take $O(z\log p)$ field operations and zero tests up to a constant.

**Nodes.** Let $h_0$ be least positive with $p^{h_0}\ge M$. If $\deg g\ge h_0$, use rank one. Interpret the first $M$ ordinals in base $p$ as polynomials of degree $<h_0$ evaluated at $g$. Otherwise recover $h=\deg g$ by the bounded tests. The generated subfield $K=\mathbb F_p(g)$ has $p^h<M$. Its multiplication table in the power basis can be generated from the unique expansion of $g^h$ in that basis, found by at most $p^h$ equality tests. This step does **not** read the representation of $g$. Choose the least $c$ with $p^{hc}\ge M$. Then $c\le b$ since $h\ge D$, and $p^{hc}<M^2$. Enumerate monic polynomials of degree $c$ over this coded $K$, testing for factors up to degree $\lfloor c/2\rfloor$. Finite fields have monic irreducibles of every positive degree. One elementary reason is that the union of the proper intermediate subfields of the degree-$c$ extension over $K$ has size at most $\sum_{j=1}^{\lfloor c/2\rfloor}|K|^j<|K|^c$ for $c>1$. This algorithm costs polynomial time, even if done by the deployed circuit on the known code for $K$.

For the first irreducible $G$ take
$$
                \mathcal A=F[T]/G(T).
$$
The inclusion $K[T]/G\to F[T]/G$ is injective by the monic bases. It supplies $M$ nodes with unit differences even when $G$ splits in $F$. Use ordinals in the $K$-coefficient representation. Irreducibility over the prime field alone would be insufficient when adjoining $g$. The example in [nodes.py](nodes.py) detects this issue. To solve the Vandermonde system, work with its $cM_S$-dimensional scalar matrix over $F$. Find pivots by zero tests, then use safe division. Only this matrix and other public choices, independent of the records, determine pivots. An unused or invalid path may replace a zero denominator with one before division and mask its output.

**Packing.** Let $w_p=\min(s,\lfloor\log_2 p\rfloor)$ for known $p$. Pack $D$ digits of $w_p$ bits per native symbol as $\sum_{j<D} a_jg^j$, padding the last group with zeros. They are recovered using the $D$ equations obtained by taking the powers $p^k$ for $0\le k<D$. The Moore matrix is invertible. A left relation would give a nonzero linearized polynomial of degree at most $p^{D-1}$ vanishing on a span with $p^D$ elements. Test each recovered digit for equality to a known integer below $2^{w_p}$. The same equality method works for unknown $p>C$, using the $2^s$ possible integers. In all cases at least $\lceil s/2\rceil$ known bits fit, since $\lfloor\log_2 p\rfloor\ge(\log_2 p)/2$ for $p\ge2$. Thus a logical message of $B$ bits uses at most
$$
                           1+\lceil 2 B/s\rceil                     \tag{5}
$$
elements with its header. All choices fit fixed padded widths. A marker for $D>1$ can be distinguished by a prime-subfield first coordinate, since every successful $g$ then satisfies $g^p\ne g$.

Equations (4) and (5) separate two thresholds. Rank one in this terminal realization needs a constructed set of $M$ distinct points. Packing an entire $B$-bit message into one payload symbol with a given header instead needs $2^B$ values if every string must fit. Even with two payloads the latter threshold need not be the former. More precisely the shown $K$-algebra construction uses at most $|K|^c$ distinct points. This counting observation is about that construction. For a download obstruction allowing arbitrary re-encoding, see [LIMITS.md](LIMITS.md).

For a promise $p\le N^A$ with $A$ fixed, the same construction also permits any polynomially bounded $s>n$. Cap the characteristic search at $\lceil N^A\rceil$, keep $w_p=\lfloor\log_2 p\rfloor$ when this is smaller than $s$, and implement (5) by the exact count $1+\lceil B/(Dw_p)\rceil$. The number of possible values of one digit is still polynomial. In particular two uploads of length two suffice on the hidden-failure version if $s\ge2Q_0$. This last regime overlaps the previous large-extension theorem.
