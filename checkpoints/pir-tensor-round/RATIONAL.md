# A native-symbol lower bound from the image and the successful fibers

[FIBERS](FIBERS.md) strengthens the degree threshold below from $q^{1/(2b)}$ to $q^{1/b}$ by counting the components of all successful fibers at once. This file keeps the elementary argument and states the interpolation and chart conventions.

The low-degree restriction here is entirely on local **database dependence**. Queries may be arbitrary, including bit algorithms on representations. Both local answer functions may be chosen afresh. Reconstruction, chart selection and local postprocessing need no algebraic complexity bound. This applies to small error on one field, without taking an all-extension identity.

## Statement and consequence

Let $K=\mathbb F_q$ have characteristic $p$ and let each record be an independent uniform symbol. Fix a local query and a role. Allow the actual answer to be determined by a choice of one of at most $L_s$ public lists and the values of its $b_s$ rational functions of the database over $K$. The choice can depend arbitrarily on the database. Both the numerator and denominator degrees are at most $D\ge1$. Denominators are nonzero polynomials and only lists with defined values can be used. One may also have an uncovered set of probability at most $\omega_s$ per name where arbitrary answers are allowed. A nullary list encoding a fixed answer is fine.

Set $b=b_L+b_R\ge1$, $L=\max(L_L,L_R)$, $\mathsf e=\exp(1)$, and assume
$$
 p>(\mathsf e D)^b,\qquad
 \rho=1-\epsilon-\zeta_L-\zeta_R-\omega_L-\omega_R-
 L_LL_R\,\frac{2bD+(\mathsf e^2D^2)^b}{q}>0 .  \tag{R1}
$$
Here $\epsilon$ bounds the average symbol error per target, $\zeta_s$ bounds the pairwise TV distance between entire query marginals. Worst-case database error also suffices. Let $2^{u_s}$ bound the number of possible names at server $s$. Then for either role, $d\ge k\ge1$, $H=\binom{b+k}k$,
$$
 \binom dk>2^{u_s}LH
 \quad\Longrightarrow\quad
             \rho N\le k(2dk+1)LH.   \tag{R2}
$$
Thus if $b=O(1)$, $\rho=\Omega(1)$ and $L\le N^{1-\delta}$ for fixed $\delta>0$, both uploads have at least $N^{\Omega_{b,\delta}(1)}$ bits. This follows by $k=\lceil u_s+\log_2 L\rceil+1$, $d=\lceil 4k H^{1/k}\rceil$, giving $\rho N/L\le (u_s+\log_2 L+2)^{O(b+1)}$. In particular in a **polynomial-size prime field**, $q=p=N^{\Theta(1)}$, $D,L=N^{o(1)}$, negligible error, statistical privacy and $\omega_L+\omega_R=o(1)$, the conclusion also holds in native upload elements. The list size is the genuine download when these rational values are sent. More general local encodings are covered as long as they factor as above. Width alone gives no such factorization.

For a single rational list at each name, constant $b$, $p=q=N^{\Theta(1)}$, the same result holds up to $D\le q^{1/(2b)-\delta}$ with any fixed positive $\delta<1/(2b)$. In particular a subpolynomial upload with constant raw rational download on this promise requires database degrees of order at least $q^{1/(2b)}$ up to constants, or a failure of the other assumptions. The proof gives no general lower bound on branch-heavy or high-degree AIS.

## Field facts and counts

Fix a tape, a pair of charts, and the concatenated list $f=(f_1,\dots,f_b)$ of rational functions in $X=(X_1,\dots,X_N)$. Write $r=\operatorname{trdeg}_K K(f)$, and reorder so that $f_1,\dots,f_r$ are algebraically independent.

**Generic independence of the first $r$ gradients.** Extend those $r$ functions to a transcendence basis of $K(X)$ by adjoining $N-r$ coordinate variables. Over the field $K'$ of the latter variables write the remaining variables as $Z$. Then
$$
   [K'(Z):K'(f_1,\dots,f_r)]\le (rD)^r/r!\le(\mathsf e D)^r
$$
for $r>0$. To verify the first bound, take any $M$ linearly independent elements over $K'(f_1,\dots,f_r)$ and clear their denominators by a common factor, obtaining polynomials in $Z$ of bounded degree $c$. Multiplying them by the monomials $\prod_{j\le r} f_j^{a_j}$, $0\le a_j\le T$, gives $M(T+1)^r$ elements independent over $K'$. One common clearing of the $r$ denominators to the power $T$ gives polynomials of degree at most $rDT+c$. Compare with $\binom{rDT+c+r}r$ and let $T$ grow. Algebraicity of the finitely generated extension gives finiteness.

By (R1) the extension has degree below $p$ and is separable. Differentiating the minimal equation of each $Z_j$ over $K'(f_1,\dots,f_r)$, with $K'$ fixed, expresses its differential in the span of the $df_j$ since the derivative of the minimal polynomial is nonzero at that root. Consequently the minor in these $r$ variables is nonzero. The case $r=0$ is empty. This is the usual large-characteristic Jacobian reasoning. See also the [algebraic-independence preliminaries in ICALP 2026](https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.93/LIPIcs.ICALP.2026.93.html).

**Number of distinct defined outputs.** This is at most
$$
              \binom{bD(q-1)+r}r. \tag{R3}
$$
Indeed every defined output in $K^b$ can be isolated by a polynomial of degree at most $q-1$ in each output coordinate (the product of coordinate indicators). Pull these polynomials back by $f$. They are linearly independent over $K$ as rational functions by evaluation on one witness per output. They remain independent over $K'$ since the extra coordinate variables are algebraically independent over $K(f)$. To verify this preservation of independence, clear denominators and compare monomials. Clear the $b$ denominators to power $q-1$ in the $r$ remaining variables. The resulting polynomials have degree $\le bD(q-1)$. This proves (R3) even if some outputs are algebraically redundant. When $r=0$ the bound is one.

**Nonsingular preimages in $r$ variables.** For any $r$ rational functions of the same degree bound in $r$ variables, a fixed output has at most $(\mathsf e D)^r$ defined preimages at which the Jacobian is invertible (one if $r=0$). Here is a direct argument. At each nonsingular preimage of $a$, construct formal series $Z(T)$ mapping to $a+T$, with constant term the given preimage. At each new total degree the coefficient is solved for by the same invertible Jacobian. All denominators are units in the power series ring. The series tuple is algebraically independent over the ground field since its generated field contains the independent $a+T$. Thus each such preimage supplies a different embedding of the rational function field in $Z$ into the fraction field of the series, with the same identification of the subfield of the $r$ output functions. There are at most the extension degree many embeddings. Apply the preceding dimension count, now with no extra variables. This argument does not need a point-count asymptotic in $N$.

## One tape at which the target row is absent

Suppose $e_i$ is outside the span, over $K(X)$, of **all** local gradients in the two lists. Appending $e_i$ to the first $r$ gradients increases the rank to $r+1$. Expand a nonzero minor along $e_i$, obtaining a nonsingular generic $r$-minor in coordinates not including $i$. The numerator after clearing the squared row denominators has degree at most $2rD$, so its zero set has probability at most $2rD/q$ under a uniform database by the polynomial root bound.

Fix the $N-r-1$ coordinates outside this minor and $i$. For any specified output $f(X)$, success of an arbitrary deterministic decoder specifies **one** value of $X_i$. With this value fixed, the first $r$ output values have at most $(\mathsf e D)^r$ nonsingular preimages in the $r$ minor coordinates. This count ignores the extra restrictions for selecting that chart, so remains an upper bound. Thus the probability of correct recovery on the chart pair is at most
$$
 \frac{2rD}{q}
    +\frac{\binom{bD(q-1)+r}r(\mathsf e D)^r}{q^{r+1}}
 \ \le\ \frac{2bD+(\mathsf e^2D^2)^b}{q}.
$$
For $r>0$ use $\binom{bD(q-1)+r}r\le(\mathsf e bDq/r)^r$ and monotonicity of $(\mathsf e^2D^2 b/r)^r$ for $1\le r\le b$. The displayed estimate also holds for $r=0$.

## Back to the two-server protocol

Trim query marginals as in [LOWER, Section 2](LOWER.md). Discard tapes for which no pair of chart lists gives a gradient span containing $e_i$. Their contribution to the original success probability is at most $\omega_L+\omega_R$ plus the union bound over the $L_LL_R$ pairs just proved. Thus surviving mass is at least $\rho$ for each target. No post-selection privacy statement is needed. On each retained tape, choose any successful pair of *gradient* lists. Over the common field $K(X)$ of rational functions in formal variables, each name now has at most $L$ maps linear in its contraction coefficients. Apply the proof of (5) in [LOWER](LOWER.md) with these lists. Vanishing at the starting name costs $L$ sets of coefficient equations. At a destination name union over at most $L$ choices in the algebraic-root count. This gives (R2). There is no requirement that different tapes pick the same pair of lists.

## Scope checks

* The use of characteristic is essential to this proof. For a query returning $X_i^p$ in characteristic $p$, a representation-aware decoder can invert the permutation on any finite extension, though the formal derivative vanishes. The statement deliberately excludes this degree-characteristic regime.
* A fixed low-degree *decoder* was not assumed. A rational or polynomial upper bound on **message width** does not imply a low-degree representation of an answer. Bit extraction, arbitrary high-degree local coding and too many pieces can all invalidate the hypothesis. In particular this does not rule out the existing native short-extension tradeoff or settle constant download with subpolynomial upload.
* If the decoder uses more randomness, include it on the tape. If server-side independent coins are used, they can be fixed by averaging the overall uniform-target, uniform-database success. The argument only needs this average and the original private name marginals.
