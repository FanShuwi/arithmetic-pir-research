# A size and depth test for joint use of native replies

2026-12-12. Starting point: [Work, pinned at 5e6f5c0](https://github.com/FanShuwi/arithmetic-pir-research/blob/5e6f5c0cd4a9d23925b4ce00e73243fce4c004d9/checkpoints/apir-relaxed-lower-round/RESULT.md). This checkpoint concerns **lower bounds only**. All logarithms are binary, $n=\log N$, and $C=u_L+u_R+d_L+d_R$ counts all four native lengths. Take the full uniform [AIS model](https://opencryptology.org/2026/1224.pdf#page=9), negligible worst-case error $\epsilon$ and negligible statistical distance $\eta_s$ for the complete query to role $s$, uniformly over finite fields. The lower bounds permit asymmetric widths. No field element representation is available to an AIS circuit.

**The unrestricted communication order remains open beyond $\Omega(\log N)$.** I obtain an unconditional constraint on how a short protocol uses both answers, a size implication to the arithmetic complexity of factorial multiples, and a counterexample to obtaining more from only the small-characteristic part of the argument. There is no assertion of an unconditional factorial hardness theorem.

## What is new

1. On the actual characteristic-zero trace, let $h$ bound the number of nonzero decoder partials **per role**, after inserting the honest answers, differentiating along that trace. The selected coordinates, the coefficients and the two active roles' joint effects may depend on the database, target and all randomness. For any fixed $h\ge1$ set $\xi=1/(8h+24)$. A polynomial-size family with $C\le N^\xi$ and this sparsity on a fraction at least $N^{-1/4}$ of generically correct trials needs depth $\Omega(N^\xi)$ **feeding tests or divisors**. It also gives constant-free polynomial-in-$b$ circuits for positive multiples of $(2^b)!$ at $b=\lfloor N^\xi\rfloor$. The depth statement is unconditional. Under eventual superpolynomial ultimate factorial complexity even the polynomial-size implementation is excluded. The physical answers themselves need not have constant width.
2. At polylogarithmic widths and polylogarithmic control depth, on all but $O(N^{-1/4})+\epsilon$ of the characteristic-zero trials, one side has $\Omega(\log N/\log\log N)$ nonzero decoder partials. This applies even if the powers, rational functions or multiplicative depth **following** the controls are unrestricted within polynomial size. The proof also handles alternative local banks with the cost of their rank checks. An arbitrary dense local change of basis is relevant, so we state precisely when this extra freedom is included.
3. For **unrestricted** answers a putative $C\le K\log N$ forces the typical characteristic-zero path to have a product of nonzero control factors vanishing at reductions simultaneously for all $p\le N^{c(K)}$. A polynomial characteristic range alone is insufficient. A second dichotomy in §4, reaching $p\le 2^{N^\xi}$, forces either short factorial multiples or high complexity of the **contributions actually used at individual sites**, even after one jointly selects the successful cases.

Two separate proofs supply the tools.

* [Local direction lists and the derivative crossing bound](LOCAL.md) treat **joint** recovery rather than a single-server extraction interface. A choice from a local list is allowed to depend on the partner without paying a privacy error for the choice.
* [Simultaneous trace reduction](TRACE.md) gives a common short arithmetic program for many exceptional characteristics, including a randomized uniform generator. Its application to packing also covers several rational native symbols, arbitrary mixed adaptive extraction gates and private randomization.

## 1. Basic experiment and the size parameter

Fix a target and fair tape. Keep all native samples $R$ and the database $X$ formal over $\mathbb Q$. On mass at least $1-\epsilon$ over the uniform target and honest fair tape, the substituted composite output equals $X_I$ as a rational function. This follows by taking large primes at fixed $N$ as proved in [TRACE](TRACE.md). Call these trials good. Each has a derivative identity $y_L+y_R=e_I$, where $y_s=\lambda_s M_s$, $M_s$ is the derivative of the local answer with respect to the database, and $\lambda_s$ consists of decoder partials. The characteristic-zero probability here concerns **only** the discrete trial, with the other variables formal. It is not a probability over “uniform rational coins”.

Let $E$ be any good subevent of mass $\rho$, and let $\gamma_p$ upper bound its surviving row certificates under the original prime-field experiment with uniform database. More precisely use a local availability rule supporting the certificate after trace-preserving reduction of each trial in $E$, and take $\gamma_p$ to bound the probability of any such certificate without conditioning on $E$. The [simultaneous lemma](TRACE.md) gives the following whenever $\gamma_p\le\rho/4$ for all $p\le2^b$, $\rho>0$:

$$
T(b)\le O((b+1)s(s+b+l)),\qquad
D_c\ge b-O(\log(s(s+b+l))),\qquad l=\lceil\log(1/\rho)\rceil.
$$

Here $s$ includes inputs, random wires and gates. $D_c$ bounds the depth to any nonzero tested value or divisor on those resolved traces, and $T(b)$ is the minimum cost from $0,1$ by $+,-,\times$ of a positive multiple of $(2^b)!$. The mechanism is that one short integer calculation, sampled on the common characteristic-zero trace, must absorb many small primes. The proof produces ordinary straight-line programs, not a count of their possible outputs. In particular the unconditional depth estimate uses the size bound, since a huge parallel circuit could multiply many factors in small depth.

## 2. A communication versus control depth theorem

Let $E$ consist of good trials where both $\lambda_s$ have at most $h$ nonzero coordinates and the control depth is at most a specified $D_c$. Under reduction with guards preserved, a coefficient identically zero remains zero. At a fixed finite-field query and database the allowed local contributions therefore form a union of at most $M\le (C+1)^h$ spaces of dimension at most $h$ (use all choices of at most $h$ rows of the local derivative matrix, padding by zeros). There is **no** sparsity requirement on the protocols used on exceptional finite-field branches. The certificate test is for existence in the indicated spaces. It need not use the physical decoder's chosen coefficients there.

For $p\le2^b$ use (2) of [LOCAL](LOCAL.md) with $k=\max(1,\lceil C b + \log M\rceil)$, so $D\le 4(h+k)+1$. Thus

$$
\gamma_p\ \le\ \eta_L+\eta_R+
\frac{O(k^2(h+k))\,M\binom{h+k}{k}}{N}. \tag{6}
$$

The distribution here is the honest one in that prime field, including the original fair and native randomness. Both lists of potential subspaces are formed at the local tuple alone. The event in (6) credits the protocol if **any** combination from a space on each side works. It does not require a single-side readout, individual cancellations or nonnegative coefficients.

For constant $h$, $C\le N^\xi$ and $b=\lfloor N^\xi\rfloor$, $k=O_h(N^{2\xi})$. The numerator beyond the TV terms is $O_h(N^{(3h+6)\xi})$ with $(3h+6)\xi<1/2$. Hence $\gamma_p=o(N^{-1/2})$. For $\rho\ge N^{-1/4}$ the bounds in §1 give claim 1. The same proof allows a fraction $N^{-1/4}$ **among** good trials, using $\rho\ge(1-\epsilon)N^{-1/4}$ in place of $N^{-1/4}$.

For $C,D_c\le n^A$, $A\ge1$ fixed, use $b=\lceil n^{A+2}\rceil$ and $h=\lfloor n/(12(A+2)\log n)\rfloor$. Then $k=O(n^{2A+2})$ and

$$
\log\left(M\binom{h+k}k\right)
\le (3A+2+o(1))h\log n\le n/3.
$$

The prefactor is polynomial in $n$. If $\rho\ge N^{-1/4}$, (6) and §1 require depth $\ge b-O(n)$, a contradiction. This proves claim 2. More generally, on any family where the sparse event has positive constant mass, fixed $h$ and control depth $N^{o(1)}$ imply $C>N^{1/(8h+24)}$ for all sufficiently large $N$.

**What survives re-encoding?** A count of nonzero partials in one chosen interface alone is basis dependent. For arbitrary local polynomial-size banks, allow each site at $(q,X)$ to generate at most $M$ subspaces of dimension at most $h$ inside its derivative span, in such a way that on $E$ some sum of one space from each side contains the target. The same proof uses $M$ directly, with the list and rank-check gates included as in [TRACE](TRACE.md). The size conclusion remains valid for $M\le(C+1)^h$ and fixed $h$, with no depth condition for (4) there. For constant $h$ the added rank checks themselves can have logarithmic additional depth after the lists are produced, by testing all minors of at most $2h+1$ rows and columns, in parallel. All degrees, valuations and control depths must include the generation of these lists. This variant is about **possible** recovery from both sets of locally generated directions. With no such lists the unrestricted case below still applies.

## 3. What an unrestricted logarithmic protocol would have to do

Let $C\le K n$, $K\ge1$ fixed, and use the whole local derivative spans in [LOCAL](LOCAL.md), so $h=\max(1,d_L,d_R)$ and $M=1$. Choose $\alpha>0$ small in terms of $K$ with $\alpha\log(e(1+K/\alpha))<1/4$. In (2) take $k=\lfloor\alpha n\rfloor$. For any prime $p\le N^c$ where $0<c<\min(1/8,\alpha/(16K))$, the binomial costs at most $(1/4+o(1))n$ bits and $\log D\le n/8+O(\log n)$. Therefore

$$\gamma_p\le\eta_L+\eta_R+N^{-1/2}$$

for all sufficiently large $N$. This part uses the previously available robust curve bound. The next simultaneous constraint uses the common circuit.

Keep **$X$ formal** this time. At fixed native sample $r$ work on the actual $p$-field query with the local generic derivative spans over $\mathbb F_p(X)$. The same finite-name argument (2) applies over this base field. If the integer guard product $G_{I,B}(r,X)$ is nonzero as a polynomial modulo $p$ on a good trial, these spans contain $e_I$. Sample one vector of integer native inputs as in [TRACE](TRACE.md), increasing the bit width by $O(n)$ to make both the marginal reduction TV and the chance of killing a nonzero generic guard over the integers at most $N^{-3}$. A union bound gives, with probability $1-o(1)$ over the original discrete trial and this vector, a **nonzero** integer polynomial in $X$ whose every coefficient is divisible by the product of all primes $p\le N^c$. An integer evaluation at a similarly sampled $X$ can be made nonzero with the same high-probability conclusion. This proof does not select a uniform $X$ over the rationals.

A related version does not specialize any variables. Write $\Delta=\deg_R G_{I,B}$ on a good tape. If $2\Delta<p$ and a coefficient is nonzero modulo $p$, the polynomial survives on at least half the native samples, by applying the root bound to one nonzero coefficient in $X$. Hence, except for $o(1)$ of trials, **all primes $2\Delta<p\le N^c$ simultaneously divide the content of $G_{I,B}$**. This follows by summing $2\gamma_p$ and the probability of a bad trial. For example, subpolynomial $\Delta$ and subpolynomially many distinct content primes on positive mass exclude $O(\log N)$ on that subsequence, without restricting the database degree or the complexity of the local replies after the controls. Conversely a primitive product alone is insufficient: $\prod_{j<B_0}(T-j)$ vanishes on every point of all prime fields up to $B_0$.

### Why this does not settle the unrestricted problem

For **any polynomial cut-off** $P(N)$ one can wrap any candidate base scheme at polynomial size. Use a single extra flag in each complete query. Red means the characteristic is some $p\le P$ and all $N$ fresh native samples satisfy $z^p=z$. Use zero tests of $p\cdot1$ and repeated squaring for the precomputed prime list. On red the deterministic server evaluates its usual answer on the database $(X_j^p)_j$, and on green it uses the original database. Keep the decoder unchanged. Both sites have the same rule. The flag is independent of target and the two original queries. Each prime field through $P$ has red probability one, exact agreement with the old protocol and **zero actual database derivative on both sides**. In a proper extension the red probability is at most $p^{-N}$, so the added worst-case error is at most $2^{-N}$. Other characteristics never change. Privacy is unaffected and the four lengths become $(u_L+1,u_R+1,d_L,d_R)$. This is stronger for actual trace derivatives than merely observing that a row is zero on the generic database at a rare seed. The prime tests in the generic trace already supply the required small-prime divisors. It is no contradiction for a polynomial-size protocol to have them all.

## 4. A further dichotomy for unrestricted protocols

Suppose $C\le n^A$ with fixed $A$ and let $b=\lfloor N^\xi\rfloor$, $0<\xi<1/4$. Either (4) of [TRACE](TRACE.md) holds with $l=1$ and polynomial $s$, **or** there is a prime $p\le 2^b$ with actual derivative identity probability $\gamma_p^{\rm actual}>(1-\epsilon)/4$. Indeed use the whole good event and measure the actual contracted derivative, whose reduction is guaranteed when the trace survives. In the latter case the contributions used must be complicated even within a fixed site:

* Take $k=\lceil C b+n+1\rceil$. For each local tuple independently choose any subset of possible actual contracted rows whose polynomial restrictions through degree $k$ have dimension at most $A_0=\lfloor N^{1-4\xi}\rfloor$. In the final version of (2) use $D=\lceil4k\rceil$ since $(p^{u_s}A_0)^{1/k}\le2$. The probability of an actual identity using rows from both chosen subsets is at most $\eta_L+\eta_R+O(k^3 A_0/N)=o(1)$. For each fixed pair of local selection rules, a constant mass of actual certificates cannot be reconstructed even by **reselecting** the two contributions within these subsets. It need not be the same exceptional edges for different rules. The bound also permits selection rules using arbitrary alternative contributions within the two local derivative spans, since (2) bounds the existence of any witness.
* With $L$ from (1) and the unrestricted physical spans over $\mathbb F_p$, $L=O(1+C b)$. Taking $m=\lfloor N/(64 L)\rfloor$ shows on constant mass that an actual direction listing the target must occur with conditional probability less than $1/m$ at its own local tuple. No contraction is required to be sent as a message.

The first alternative is a consequence about ultimate factorial complexity, not a known impossibility. To exclude it along every unbounded subsequence one could assume $T(b)$ eventually dominates every polynomial in $b$. Even this assumption would only force the second alternative in the unrestricted case. The [unconditional subexponential construction of Zhang](https://arxiv.org/abs/2610.28338) is an upper bound and supplies no such hardness assumption. A large restriction dimension is compatible with a low-dimensional span: arbitrary coefficients on $O(\log N)$ answer rows can have many independent degree-$k$ monomials. Polynomial-size circuits can use dense coefficient vectors. The proof has no reason to prohibit this second case.

The [earlier small-characteristic bit-plane transfer](../apir-relaxed-lower-round/bridge/RESULT.md) and large-extension masking illustrate why both qualifications matter. The derivative experiment can be defeated throughout a polynomial window, while in very large fields a single native slot can index an enormous list. The new size implication imposes a common cost across a **superpolynomial** prime range when the directions can be restricted. Neither counting small-field failures again nor changing the generic derivative order supplies the missing control of dense joint contractions.

## Replay and scope

Run from this directory:

    python3 -B check.py | diff -u exact.log -

Only the Python standard library is used. The script computes an integral list assignment and checks all two-operand decompositions of unit vectors in dimension four over three fields. It checks the hypercube mark count, exact complete-query laws and databasewise errors of the red wrapper over three primes and two quadratic extensions, a primitive guard with simultaneous null reductions, and an adaptive two-coordinate rational mask example. The last check is a zero-error protocol with a shared uniform native coin $R$ and two masks differing at the target. At a site with mask dot product $D$, return $D/(1+RD)$ and a flag, using the exceptional packet $(0,1)$ for a zero divisor. The ordinary inverse is $Y/(1-RY)$, and on the exceptional branch $D=-1/R$. The client differences the two recovered values with the known sign. Here the generic control product is $\prod_s(1+RD_s)$, since the inverse tests have numerator one. Dual-number evaluation independently verifies the unit derivative at every surviving reduction and exhibits correct nonunit traces at exceptional seeds. The script checks complete marginal histograms as well.

These finite checks exercise failure modes. The cross-field implications, communication tradeoffs and asymptotics are paper proofs. No Lean or novelty claim is made. I also replayed the [pinned parent checks](../apir-relaxed-lower-round/replay.py) at the base commit, without changing them.
