# A plan that privately evaluates one point on a random line

Here $N=q$ is a prime power, the table is a Boolean function of $t\in\mathbb F_q$, and $m=\lceil d\log_2 q\rceil$. Server A, before seeing anything target-dependent, sends a plan specifying an affine line $t\mapsto X+tV$ in $\mathbb F_q^d$ and a decoding map. The client asks B at that point. B returns one of $h$ colors. The decoder depends arbitrarily on the plan and the returned color, but **does not use $t$ again**. Both the law of the plan and the coloring may depend on the entire table. Plans need not be uniform, injective or independent of B's coins.

For a particularly simple implementation take $h=2$, return an XOR pad with the plan, and use the widths
$$
             (U_A,U_B,V_A,V_B)=(0,m,2m+1,1).
$$
These count every bit. A has target-independent view. B must have a distribution of the actual point, together with its own tape, nearly independent of $t$ on **each** table. Client privacy is not required. With an arbitrary Boolean decoder on $h$ colors one can send its $h$-bit table instead of a one-bit pad and pay $\lceil\log_2 h\rceil$ for B's answer. Private coins of the client can be included in the plan for analysis. This is an ordinary two-contact PIR candidate. The bounds below use the single field parameter, the form of the point sent and the target-independent final readout. For instance [ROUTING](../pir-tensor-transfer-round/ROUTING.md) with an arbitrary binary-affine map of many input bits does not have to be affine over the large field.

## 1. A statistical obstruction with arbitrary supports

Use a fixed database. Pick one target $t_0$ and let $r$ be the number of targets where the bit is the same as at $t_0$. Suppose the error at $t_0$ is at most $\epsilon_0$, the mean error over all targets at most $\bar\epsilon$, and the TV between B's full views at $t_0$ and each target at most $\zeta$. Write
$$
 e=r/q+\epsilon_0+\bar\epsilon,\qquad
 \sigma=2^{1-d},\quad p=2(d+1),\quad
 K=1+d(8d^2+1)(2d)^d,\qquad \Lambda=2(2K)^{1/p}.
$$

**Theorem.** For every $0<\delta<1$,
$$
 (1+q^d)^{-\zeta/p}
 \le\Lambda\left[(h\delta^\sigma)^{1/p}
                    +(e/\delta)^{1-1/p}\right].                         \tag{1}
$$
In particular when $\zeta\log_2(1+q^d)\le p$, taking $\delta=(h^{-1}(4\Lambda)^{-p})^{1/\sigma}$ gives
$$
                    e\ \ge\ (h^{-1}(4\Lambda)^{-p})^{1/\sigma}
                                    (4\Lambda)^{-p/(p-1)} .            \tag{2}
$$
Thus a fixed dimension and alphabet force a **positive constant** error on a singleton table as $q$ grows with $\zeta=o(1/\log q)$. If a protocol of this type works on every table, has $h$ bounded and both worst error and TV at most $q^{-c}$ for any fixed $c>0$, then
$$
 d\ \ge\ a-\log_2 a-\log_2\log_2 a-O_c(1),\qquad a=\log_2\log_2 q.       \tag{3}
$$
Indeed take the singleton table, take logs of (2) and use $\log_2 K=O(d\log_2(d+1))$. This gives $\log q\le O_c(2^d d\log(d+1))$. Use $d\le a$ to rearrange, since otherwise (3) already holds. For the stated full-width implementation this forces $\Omega(\log q\log\log q)$ bits, far below the best general upper bound. A client receiving a description of the exceptional index and then testing equality to its target would violate the final-readout condition.

**Proof.** Recenter the parameter at $t_0=0$. Draw the plan and B tape once. Let $X$ be the point for zero and $Y=X+TV$ for an independent uniform parameter $T$. Each marginal experiment is correct with its stated error. Write $b$ for the B tape. Given $b$, B has a deterministic coloring $\gamma_b$ of all points. A full realization of the plan fixes its readout, so if the answer at zero is correct, every occurrence of $\gamma_b(X)$ on the parameterized line gives that same decoded bit. Thus the expected fraction of the parameters with this color is at most $e$, by charging $r$ positions, the other errors and a possible failure at zero. With probability at most $e/\delta$ this fraction exceeds $\delta$ (the bad event). In particular a constant line is bad.

Let $\mu_b$ be the law of $X$ given $b$. Define $g_b(x)=(\mu_b(x)+q^{-d})^{1/p}$, so $\sum_x g_b(x)^p=2$. The joint laws of $(b,X)$ and $(b,Y)$ have TV at most $\zeta$ by convexity and data processing. The oscillation of $\ln g_b(x)$ over all tapes and points is at most $\ln(1+q^d)/p$. Consequently
$$
        \mathbb E\frac{g_b(Y)}{g_b(X)}
        \ \ge\ \exp\mathbb E[\ln g_b(Y)-\ln g_b(X)]
        \ \ge\ (1+q^d)^{-\zeta/p}.                                   \tag{4}
$$
This is why no lower bound on individual point probabilities is needed.

On a good line the conditional mean of $g_b(Y)$ is at most $M_\delta g_b(X)$ in [the relative line theorem, equation (5)](RELATIVE.md). At fixed tape, Hölder and $\mu_b(x)/g_b(x)\le\mu_b(x)^{1-1/p}$ bound the good contribution to (4) from above by
$$
       \|M_\delta g_b\|_p \le \Lambda(h\delta^\sigma)^{1/p}.
$$
For the bad lines use the unrestricted maximal estimate including constant lines. If $\eta_b(x)$ is the conditional probability of being bad given $b,X=x$, the first Hölder factor is now at most
$$
 \left(\sum_x \mu_b(x)\eta_b(x)^{p/(p-1)}\right)^{1-1/p}
           \le \Pr[\mathrm{bad}\mid b]^{1-1/p}.
$$
The second is at most $\Lambda$. Average over $b$, using concavity for the last probability. This proves (1). All tapes may be taken finite, and we never assumed that privacy held conditional on B's tape. $\square$

## 2. Exact small dimensions

For the XOR decoder with one B bit let $d(q)$ be the least positive dimension for which **all** Boolean tables on $\mathbb F_q$ work with zero error and perfect privacy. The point and pad are the only data used in this readout. Then
$$
                    d(2)=1,\quad d(3)=d(4)=2,\quad d(5)=d(7)=3.        \tag{5}
$$

**Lower bounds.** Consider a table whose sole one is at zero and assume $q\ge3$. Fix a supported B tape. With perfect privacy the point distribution conditional on the tape is common to every target. Denote its support by $S$. Each point $x$ in $S$ has a nonconstant line through it contained in $S$ with all other points of the opposite color. Obtain it by fixing a supported plan starting at $x$. A line with $q\ge3$ has at most one such exceptional point, so the $|S|$ chosen lines are distinct. For $d=1$ this is impossible. When $q=2$ just take $X$ uniform on the binary field, $V=1$ and use the pad $X$ for the identity function. Complement if needed. Constants are immediate.

In a plane split $S$ into colors with sizes $A\ge B>0$. The $A$ lines of the first color have $(q-1)A$ incidences with the $B$ other points. Distinct lines meet at most once. Counting pairs of lines at these points and using Cauchy gives
$$
             (q-1)^2 A^2/B-(q-1)A\le A(A-1).
$$
So $(q-1)^2\le B+(q-2)B/A\le B+q-2$. This requires at least $2(q^2-3q+3)>q^2$ points for $q\ge5$, impossible in a plane. The same incidence count holds in higher dimension but there is more room.

**An exact existence test for the singleton.** Given any two-coloring, repeatedly delete all points for which no line of the required type remains entirely among the survivors. A nonempty final set suffices. From each survivor fix such a line and go to a uniformly random other point of it. Take a stationary distribution of this finite Markov chain (a rational one exists). Sample the origin from it and multiply a chosen nonzero direction on its line by a uniform nonzero scalar. Every nonzero target now gives a single random transition with the same law as the origin, and every nonzero target changes the color. A sends origin, direction and the appropriate pad. Necessity follows from the support argument above. This test does not assume uniform point probabilities or a partition by lines.

For $q=4$ take $\mathbb F_4=\mathbb F_2[z]/(z^2+z+1)$ in binary order $0,1,z,1+z$. Order the 16 pairs lexicographically, starting with bit zero. The coloring with bit mask `0x11ee` has all 16 points surviving. The script even finds a rule with indegree three at every point, allowing a uniform origin. A different exceptional target is obtained by translating the line parameter, and complementation changes just the pad. The remaining nonconstant patterns have weight two. Each is a nonzero binary-linear form of $t$ plus a constant. Send a uniform $X$ and direction $(1,0)$, take B's color to be that form on the first coordinate, and cancel its value at $X$ by the pad. This handles all four-element tables.

## 3. A multiplicative implementation and its cost

For odd $q$ take $E=\mathbb F_{q^d}$, with quadratic character $\chi$. Suppose that for the prescribed signs $D(t)=(-1)^{f(t)}$ there are $\alpha\in E\setminus\mathbb F_q$, $c\in\{\pm1\}$ such that
$$
                        D(t)=c\chi(\alpha+t)\quad(t\in\mathbb F_q).     \tag{6}
$$
Draw $R$ uniformly from $E^\times$ and use $X=\alpha R$, $V=R$, pad $c\chi(R)$. B sends $\chi(X+tV)$ as one bit. This point is uniform nonzero for every target. Multiplication of signs means XOR. A and B may choose the same field presentation by exhaustive search on the database. The client needs only the public vector space structure for $X+tV$. For constants B can answer the constant and the pad can be trivial. For finite non-dyadic uniform distributions here and in the previous part, use rejection with finite mean time. Rounding a rational sample of total integer weight $W$ using a uniform $(\lceil\log_2 W\rceil+j)$-bit integer modulo $W$ changes the plan law by at most $2^{-j}$. It creates no new support, so correctness stays exact and B-view TV is at most $2^{1-j}$. These protocols can use a single joint sample at A.

If $P$ is monic irreducible of degree $d\ge2$ over $\mathbb F_q$, a root $u$ in $E$ gives $\chi(t-u)=\chi_q(P(t))$ by the norm identity. Thus one can check (6) by enumerating polynomials. For $q=3,5,7$ the following polynomials give singletons up to output complement and translation. A more complete check is needed for all tables.

| $q$ | $P(Z)$ | translation $a$ for $P(t+a)$ | nonconstant patterns modulo complement at this degree |
|---:|---|---:|---:|
| 3 | $Z^2+1$ | 0 | 3 of 3 |
| 5 | $Z^3+Z+1$ | 1 | 15 of 15 |
| 7 | $Z^3+3$ | 0 | 63 of 63 |

[lines.py](lines.py) tests irreducibility by ruling out linear and, when needed up to degree five, irreducible quadratic factors. If the characteristic does not divide the degree, the next-to-leading coefficient can be set to zero and all translations reinserted. The script checks the resulting polynomial count against the irreducible count and separately implements all nonconstant-table decodings and point marginals for $q=3,5,7$. This proves the finite upper cases in (5) by exhaustion. For example the two-coordinate ternary plan and all its three-coordinate quinary and septenary analogues use $m=4,7,9$ respectively. See [the log](lines.log) also for $q=11,13,17$. The higher-degree pattern counts there are for the indicated polynomials, without a minimum-dimension claim.

For arbitrary odd $q$ the standard character-sum argument guarantees (6) with $d=\lceil(2q+2\log_2 q+6)/\log_2 q\rceil$. Indeed write $Q=q^d$. Sum $\prod_{t\in\mathbb F_q}(1+D(t)\chi(z+t))$ over $z\in E$. The constant term gives $Q$. The Weil bound for a squarefree product of $j$ distinct linear factors bounds each nonconstant sum in magnitude by $(j-1)\sqrt Q$. The contribution on $z\in\mathbb F_q$ is at most $q2^q$. Since $\sqrt Q\ge8q2^q$, some $z$ outside that subfield realizes the prescribed pattern. This is a finite-field version of the quadratic-residue offset method, see [Shinagawa et al., Sections 2–3](https://arxiv.org/abs/2209.01859v2). Here a random **nonzero** multiplier hides even the output class at B, and a pad goes only to the client.

The actual traffic $3m+2$ is linear in $q$ at those parameters. Both servers can generate the public extension by searching for an irreducible and store its description. A can enumerate all $Q- q$ offsets with $O(Qq)$ character evaluations in preprocessing, retain one offset and sign, then use field multiplication and a character evaluation per query. B needs one character evaluation. The client uses vector arithmetic over the base field and the transmitted bits. The sizes of the search and the number of table lookups are separate from the communication.

## 4. Why arbitrary recoloring after a uniform scalar mask still fails

One might choose an arbitrary table-dependent Boolean coloring of $E^\times$ instead of a character. Even this relaxation of the multiplicative implementation needs $\Omega(q)$ communication for constant advantage. Suppose conditionally on all mode choices, the coloring and the affine parameters $u,v$, the multiplier $R$ is uniform on $E^\times$. The request is $R(u+tv)$ with all $u+tv$ nonzero. Allow an arbitrary final bit function of the plan, $R$ and the one-bit color, still independent of $t$ except for the color read. Arbitrary mixtures of these modes are allowed. The coloring must be fixed before this uniform mask, in the sense of the conditional uniformity just stated.

For fixed mode write output signs as $a(R)+b(R)g(R(u+tv))$ with $|a|+|b|\le1$ and $g$ the sign coloring. In the normalized Fourier basis of characters of $E^\times$, the mean over $R$ of the second term has the form $\sum_\chi c_\chi\chi(u+tv)$ with $\sum |c_\chi|\le1$ by Cauchy and Parseval. The constant first term adds at most one to this norm. Thus if every table can be recovered with mean signed advantage at least $\gamma$, for **every** sign vector $D$ we need
$$
      \max_{u,v,\chi}\left|\sum_t D(t)\chi(u+tv)\right|
                                  \ge \gamma q/2 .                    \tag{7}
$$
The choice of mixture and coloring may depend entirely on $D$.

For independent fair signs, Hoeffding on real and imaginary parts bounds the probability in each of fewer than $Q^3$ tests by $4\exp(-\gamma^2q/16)$. Consequently $3\ln Q+\ln4\ge\gamma^2q/16$. For explicit point messages of $m=\lceil\log_2 Q\rceil$ bits and constant advantage even an arbitrary coloring therefore has linear cost. This also accounts for the usual independent repetition cost when starting from weak advantage. It is a restriction on the **mask law**, not a converse to the arbitrary affine-plan construction. Neither (1) nor (7) excludes larger-dimensional, nonuniform plans at the desired scale, or general two-server PIR.
