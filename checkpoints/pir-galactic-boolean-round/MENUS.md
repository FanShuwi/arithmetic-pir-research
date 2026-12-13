# Two teams of virtual point evaluations

Consider a client choosing many hidden short addresses in menus computed by two physical servers. The virtual positions may share all their randomness. This would be attractive if it let one regroup many-server polynomial interpolation into two small local computations. Here we obtain a sharp asymptotic cost in **raw point evaluations** for one such regrouping problem, even with interactive adaptive access. It applies to an actual independent-bit database with a particular public interpolation basis. It does not lower-bound the number of bits needed to summarize the evaluations or the cost of a completely different representation.

In the positive direction we use the familiar derivative mechanism of [Woodruff and Yekhanin, Theorem 4 and the discussion in Section 5](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/geomPIR.pdf), with finite differences for multiaffine polynomials. The lower bound requires neither derivatives nor curves. Compare the fixed pair of tensor factors in [adaptive](../apir-pair-round/adaptive/RESULT.md) and the quite different upload-dependent, simultaneous small-letter bound in [CLOSURE](CLOSURE.md).

## 1. What a point menu means

Let $K=\mathbb F_q$, and let $P$ be a uniform element of a specified finite-dimensional $K$-space of polynomial functions on $K^m$. Let $Y$ be an independent target. The client seeks $P(Y)$, or in a binary extension a specified nonzero binary linear functional of it. Allow any finite number of interactions. Fix all random tapes independently of the database and target, in the sense that the joint tape distribution before execution is independent. The two server tapes may be correlated.

Each server uses $P$ only through raw evaluations at points of its choice. Its next point may depend on the local transcript, all its previous observations, public tables and its coins. Allow arbitrary nonlinear functions of the observed values. A precomputed answer qualifies if it can equivalently be generated in this model. No additional dependence on $P$ is free. Neither private choices by the client nor server computations on a menu have to be individually visible on the wire. Count at each site the **union over the execution** of the raw points needed there, of size at most $L_A,L_B$, respectively. For a fixed menu one can replace its cardinality by its evaluation rank after granting a basis of its values, chosen from the menu. Adaptively one may skip locally dependent evaluations as they arise.

In particular, simultaneous $k$ lookups each with a private $r$-bit address can be analyzed by giving the client all $k2^r$ entries at that role, when they are point values of this $P$ or functions of at most that many such values in total. Taking only the union suffices if they overlap. This test does not cover a cell containing an arbitrary linear measurement without an evaluation representation of the stated cost. The local algorithm, including the observation points, must be determined by its own tape, ordinary requests and previous observations. If an unrealized menu is used in the analysis, grant its entire contents without introducing any extra actual requests.

## 2. A product test on the two views

Fix sets of test functions $\mathcal A,\mathcal B$ that are linear spaces over $K$ such that every product $fg$, $f\in\mathcal A$, $g\in\mathcal B$, lies in the database space. Define the $\mathcal A$-closure of the left menu as the points at which every $f\in\mathcal A$ vanishing on the menu vanishes too. This is precisely membership of the point's evaluation vector in the span of the menu's vectors for $\mathcal A$. Define the right closure using $\mathcal B$. Let $p_A,p_B$ be upper bounds on the target-prior masses of these two closures for **any fixed respective menu** within the caps. If the functional varies with the target, the prior can be on pairs of point and requested functional.

Let $\zeta_s$ be a bound on the pairwise TV distances of full single-server views at every fixed database and let $\epsilon$ be mean error on the uniform database and target prior. For a requested bit,
$$
                1-2\epsilon-\zeta_A-\zeta_B\le p_A+p_B.            \tag{1}
$$
For a whole field value replace $1-2\epsilon$ by $1-\epsilon/(1-1/q)$. Identifiable erasures can be filled with independent uniform guesses. All work can be padded, or timing, termination and framing included in the transcripts.

**Proof.** Condition on the target, all tapes, both transcripts and the two complete lists of probes and observed values. Every database consistent with those values follows exactly that path, by replaying all local and client decisions in time order. Conversely the specified observation history forces precisely those linear equations on the database. Thus $P$ is uniform on their common affine fiber. If $Y$ misses both closures, take $f,g$ vanishing on the respective menus but nonzero at $Y$. Translating $P$ by $c f g$ for any $c\in K$ preserves every observation and makes the target range uniformly over the field. The requested bit is balanced too. Consequently the probability of hitting at least one closure is at least the first term on the left of (1), or its field analogue. Each hit separately is a test of the target and that one full view at the fixed database. Replace this view by its distribution at a fixed reference target, paying at most $\zeta_s$. The menu is then independent of the real target, and its hit probability is at most $p_s$. Sum the two bounds. This does not recouple different tapes or different rounds.

The same reasoning gives a Shannon version. With $V_s$ the full local view, $U$ the client's record and $I_s=I(Y;V_s\mid P)$, put $\nu=I(P(Y);U\mid Y)/\log_2 q$. The conditioned fiber argument gives $\nu\le r_A+r_B$ for the actual hit probabilities $r_s$. By data processing against the conditionally independent product law,
$$
 I_s\ \ge\ D_{\rm KL}(\operatorname{Bern}(r_s)\Vert
                      \operatorname{Bern}(p_s))\quad\text{if }r_s\ge p_s .
$$
Indeed under that product law the hit probability is at most $p_s$. An unconditional form, using logs to base two, is
$$
                  I_s\ge r_s\log_2(1/p_s)-h_2(r_s).               \tag{2}
$$
This version is about actual adaptive observations, even when the client sees only compressed messages. It does not assume the conditional probability of correctness is the same on different databases.

## 3. Two choices of tests

For the full degree-$d$ polynomial space, $d<q$, take degrees $j,d-j$ on **all** coordinates. In the uniform target case the masses can be bounded by the exact generalized Hamming weights as in [CLOSURE, (2)](CLOSURE.md). For example if $L_s<\binom{c+h}h$ on a side using degree $h$, its mass is less than $q^{c-m}$. That bound from Heijnen and Pellikaan for $c\le m$ can also be seen by counting standard monomials. No size bound on the uploaded names is used. In particular if $d\ge2$, $m\to\infty$ and $L_s<\binom{c+\lfloor d/2\rfloor}{\lfloor d/2\rfloor}$ on both sides for $c=o(m)$, then for $\log(1/\nu)=o(m\log q)$ one has
$$
                I_A+I_B\ge(1-o(1))\nu m\log_2 q.
$$
Indeed apply (2) and use $h_2(r)\le r\log_2(\mathrm e/r)$ with concavity and $r_A+r_B\ge\nu$. This obstructs [INFORMATION](INFORMATION.md) when $d\ge3$ and the stated raw menu bounds hold. At $d=2$ the leading term alone is insufficient to compare strictly.

For **multiaffine** polynomials of degree at most $d$ it is safe to multiply tests on **disjoint** groups of variables of sizes $m-s,s$. Use degrees $j,d-j$ within these groups. For a uniform full-grid target take the two exact closure fractions from (1) of [CARTESIAN](CARTESIAN.md), using just the projected variables. In particular, for $l$ variables and degree $h$, the mass is at most $q^{-t}$ when
$$
                      L < D_h(l-t),\qquad D_h(z)=\sum_{i=0}^h\binom zi .       \tag{3}
$$
This follows by taking the prefix of $2^{l-t}$ supports, whose grid count is $q^{l-t}$. The projected menus themselves can be arbitrary. Overlapping test variables can create square terms outside the space. No such multiplication is needed below.

## 4. A sharp odd-degree threshold on independent records

Use $K=\mathbb F_4$, $d=2h+1$, $h\ge1$, $h\log(2h)=o(\log m)$, $D=D_d(m)$ and $W=D_h(m)$. There is a publicly fixed basis of $D$ point evaluations such that the following holds. Store $N=2D$ arbitrary bits as the values of $P$ on the basis, in a fixed binary basis of the field. Ask for any one bit of any such value. For either orientation of the roles, with $\delta=1/\lceil\log_2 m\rceil$,
$$
 \begin{split}
     L_A\le(1-\delta)W,\quad L_B\le 2W
     \quad\Longrightarrow\quad
     1-2\epsilon-\zeta_A-\zeta_B
          \le O(h(\log m) W/D).                                   \tag{4}
 \end{split}
$$
Here the prior on the real database bits is uniform and the error can be averaged over bit positions. In particular constant advantage after leakage requires $L_A+L_B\ge(2-o(1))W$. For the uniform full-grid target the same budget implication holds with an exponentially small right side in $m/(h\log m)$, directly from (3). A lower bound proved only for full-grid targets would not by itself imply (4).

**Construction of the public basis.** Let
$$
 s=\lfloor\delta m/(16h)\rfloor,\qquad t=\lfloor s/2\rfloor .
$$
For all sufficiently large $m$,
$$
 (1-\delta)W<D_h(m-s-t),\qquad 2W<D_{h+1}(s-t).                   \tag{5}
$$
For the first, each layer of $W$ keeps at least a $1-h(s+t)/m$ fraction by a union bound on a uniform subset. For the second, $W\le 2m^h/h!$ eventually by consecutive term ratios, while $\binom{s-t}{h+1}\ge (s-t-h)^{h+1}/(h+1)!$. The ratio grows since $(h+1)\log(2h/\delta)=o(\log m)$. Also $t\gg \log D+d$. By (3) every closure for the first projected group at degree $h$ under the first cap, or the second group at degree $h+1$ under the second cap, has uniform mass at most $4^{-t}$.

Choose points successively, uniformly among those whose full degree-$d$ multiaffine row is outside the preceding span. While it is proper, a nonzero multiaffine polynomial of degree at most $d$ vanishes on that span in the sense of evaluation. It is nonzero on at least a $(3/4)^d$ fraction of the grid. To see this, keep a variable from a highest-degree monomial, apply induction to its coefficient and use at most one root on each surviving line. Thus a fixed small closure is hit at each choice with conditional probability at most $4^{-t}(4/3)^d\le4^{-t/2}$.

Each family of possible closures has size at most $4^{2mW}$ for nonempty menus, by specifying a list padded by repeating one point. An empty menu has no hits here. For $k=\lceil 16mW/t\rceil$, the probability that any of the closures has $k$ or more hits in $D$ choices is at most
$$
                       2\cdot 4^{2mW} D^k 4^{-tk/2}<1 .             \tag{6}
$$
Indeed any $k$ specified trials obey the conditional bound, $t\gg\log D$ and $k=o(D)$. The latter follows for instance from
$\binom{m}{2h+1}/\binom{m}h\ge((m-2h)/(2h+1))^{h+1}$.
Fix a successful basis. Each of the two projected hit probabilities is now at most $k/D$ under the uniform basis prior. The same two closure families work if the roles of the physical servers are interchanged. The independent records give a uniform $P$ by invertibility. Apply (1) to obtain (4).

This selection can be performed by exhaustive public search with at most $4^{mD}$ ordered candidates and $2\cdot4^{2mW}$ nonempty tests per candidate, each test polynomial in the displayed dimensions by elimination. Only the selected list and basis inverse are needed subsequently. They depend on no database.

## 5. Matching the raw threshold, with actual bits counted

In fact **any** independent point basis works for the upper bound. Write $\lambda\in K\setminus\{0,1\}$. On desired basis point $y$, choose $a$ uniform on $K^m$ and put $v=(y-a)/\lambda$, $b=a+v$. The two physical queries are $a,b$. Each is uniform individually, since both slopes in the random $a$ are nonzero. No requested bit selector is transmitted. The local list at $z$ returns
$$
                         P(z+\mathbf 1_S)\quad (|S|\le h).
$$
This costs exactly $W$ raw points and $2W$ bits per site. For a multiaffine polynomial the coefficient of $T^S$ in $P(z+T)$ is its mixed forward difference on $S$, given by the alternating sum of values for all subsets of $S$. Contract with $\prod_{i\in S}v_i$ and sum over $|S|=j$. The client now has the order-$j$ Hasse coefficients of $g(t)=P(a+t v)$ at $0,1$ through order $h$. Two polynomials of degree at most $2h+1$ agreeing on these coefficients differ by a multiple of $t^{h+1}(t-1)^{h+1}$, so they agree identically. Recover $g(\lambda)$ and take the desired bit. This is formal polynomial interpolation even when $d\ge q$.

There is no error, privacy loss, prior client advice about the database, retry or communication tail. The four lengths in bits are
$$
                      (2m,2m,2W,2W),\qquad C=4m+4W.
$$
One can invert the public evaluation matrix in $O(D^3)$ field operations and interpolate each database in $O(D^2)$ operations. Evaluating each response directly takes $O(W D (d+1))$ field operations with enumerated monomials. A $4^m$-row table of answers is optional. Client work beyond acquiring the public basis may use $O((m+h+1)W+(d+1)^3)$ basic field and indexing operations with a subset transform. In particular this is only a power-scale upper bound at fixed $h$. For the lower bound the raw evaluations are granted internally even if the actual conversation is much shorter. Its message is that two groups with even $k2^r=N^{o(1)}$ point reads each cannot achieve the desired private-address premise in this representation. It gives no obstacle to a small number of dense non-evaluation measurements.

## 6. Checks

Run `python3 -B menus.py | diff -u menus.log -` from this directory. [Script](menus.py), [output](menus.log). The first tests enumerate pairs of small menus and check every target in the joint evaluation span. A second check reconstructs all unit columns on every three-variable target and mask over $\mathbb F_4$, and samples six-variable degree-five instances. The adaptive check gives one side an internal observation-dependent probe and coarsens its response. It counts conditional affine fibers where the target is determined and where it is uniform. This last computation checks conditioning, not privacy of that example. The final lines check (5) and a sufficient integer inequality for (6) on three finite parameter sets with $\delta=1/2$ in lieu of the asymptotic choice.
