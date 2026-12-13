# Download at a grid of actual right queries, with growing left dimension

This test was motivated by the [first tabulation of a three-query code](PRIOR.md) and by the possible escape of assigning a different row space to every right query. It permits new encoders on **both** sides and a new readout at every edge. Its restriction is on the pairing of query names and on how much database information the left answer uses. There is no bound on its degree in the mask or on the right answer's computation. For a one-bit left answer of growing degree in the **database**, see [GRID-BIT](GRID-BIT.md).

## 1. Query families and the resulting obstruction

Let $q=N=2^m$, $K=\mathbb F_q$, $b\ge0$, $B=b+1$. The database is a vector of $q$ independent bits, indexed by $K$. For each $u\in K$ take any $b$-tuple of polynomials $\Psi_u(s,W)$ over $K$, with $W=(W_1,\dots,W_b)$. Assume that for every $u,\gamma\in K$, $V\mapsto\Psi_u(\gamma,V)$ permutes $K^b$. Assume total degree at most $\Delta_j\ge1$ on component $j$ in $(s,W)$, with no restriction in $u$. Put $\Delta=\prod_j\Delta_j$.

To read $i$ choose $(u,V)$ uniformly with $mB$ fair bits. Send
$$
       (u,V),\qquad z=(\gamma,\beta)=(i+u,\Psi_u(i+u,V)).
$$
Either map from the tape to its entire outgoing query is bijective. Thus on each fixed database, single-server view TV, including the local answer, is zero. Both servers can have different roles. There is one simultaneous round and no computational assumption. The four worst lengths are $mB,mB,L,t$ **bits**. We allow arbitrary auxiliary random tapes independent of the query tape, provided the structural conditions hold at each fixing. For an average-error lower bound fix these at average error or better. The same applies to client randomness conditional on a given target and query pair by sampling all such local choices in advance. No common setup correlated with the database is supplied to the client.

Let $\epsilon$ denote bit error averaged over uniform independent $X,i$ and the protocol randomness. A per-database, per-target bound suffices. Let the left answer at every $(u,V)$ have conditional entropy at most $1-\eta$ bits given $\ell$ local binary linear measurements of uniform $X$, for some $0<\eta\le1$. In particular $\eta=1$ permits any function of the measurements. They can differ at every address. The right answer and the decoder are arbitrary.

**Theorem.** If $\Delta<q$, for every integer $1\le d<q$,
$$
 \boxed{\quad
 \frac{(\ell+1)(t+q h_2(\epsilon))}{\eta}
 \ \ge\
 \left(\frac d q\right)^B
 \left(\frac{q-d+1}{\Delta}-B d\ell\right).
 \quad}                                                        \tag{1}
$$
Here $h_2$ is binary entropy. Taking $d=\lfloor q/(2(1+B\ell\Delta))\rfloor$ for $q\ge 2(1+B\ell\Delta)$ gives
$$
     t+q h_2(\epsilon)
     \ \ge\ \frac{\eta q}{2\Delta(\ell+1)[4(1+B\ell\Delta)]^B}.
                                                                    \tag{2}
$$
The argument charges a left space by its dimension, not its number of binary combinations. The weights can be chosen after seeing the whole pair. In the exact binary linear case on both sides, replace the left side of (1) by $t$ if the left row dimension is at most $\ell$.

Examples with $\eta=\Omega(1)$ and $\epsilon\le N^{-5}$:

* For fixed $B,\Delta$ a left answer of $\ell$ parities requires $t=\Omega_{B,\Delta}(N/(\ell+1)^{B+1})-o(1)$ bits even with arbitrary right encoding and decoder. This allows polynomially growing $\ell$. If both sides are linear and exact, the exponent $B+1$ here improves to $B$.
* With $\Delta=1$ the model includes any vector $v(u)$ in $V=\beta+v(u)\gamma$, and any invertible mixing of $V$ depending on $u$. When $B\log_2(2+B\ell)=o(m)$ one needs $t=N^{1-o(1)}$. This includes $B$ as large as $o(m/(\log m)^2)$ even with $\ell=2^{O((\log m)^2)}$. For $\ell=m^{O(1)}$ the range is $B=o(m/\log m)$. Neither the query-name count nor [a common correction table](../pir-galactic-boolean-round/FOLD.md) would prove this actual message lower bound.
* It suffices that **some $d$ distinct first coordinates $u$** have the stated left and geometric properties. No uniformity over all other $u$ is required. In the affine example, if these $d$ slopes lie in an affine $r$-plane, use $B=r+1$ in (1), even if the rest of the slopes span a huge space. Subtract the common slope by an invertible shear at the right, change basis in the masks and fix the remaining common mask coordinates. Apply the rank test separately to each slice and average. This uses the actual uniform tape and charges the same right message on the slice. It does not claim privacy for conditioning on the first coordinate or on an entire query pair.
* A perturbation of the **joint** law within $\rho$ TV for every target, with the same response model, can be tested by replacing $\epsilon$ by an upper bound $\epsilon+\rho\le1/2$ on ideal mean error. Complete the decoder arbitrarily on missing edges, using the conditional tape law on common edges. This coupling does not follow from control of the two marginals alone. Nothing here proves a lower bound for general statistical privacy, unrestricted query families, unrestricted nonlinear left computation, or adaptive interaction.

## 2. An actual row at each edge

Use the entropy potential in [Ragavan v2, Remark 11.10](https://hexagonmath.org/pdf/2612.01006v2#page=121), allowing errors. Fix $z$. Then $u$ determines $V$ and $i=u+\gamma$. Let $U_{u,V}$ be the left measurement space. Let $Y_z$ be the right message. Start with $S=0$ and while some tested $u$ has $e_i\notin S+U_{u,V}$, enlarge $S$ to $S+U_{u,V}+\langle e_i\rangle$. On uniform $X$, the new target bit is independent of $(S+U_{u,V})X$. With $Y_z$ and the left answer it has conditional entropy at most $h_2(\epsilon_{u,z})$, where the error here is on $X$. The left answer has residual entropy at most $1-\eta$ given $(S+U_{u,V})X,Y_z$. So $I(SX;Y_z)$ increases by at least $\eta-h_2(\epsilon_{u,z})$ in this step. No index is selected twice, and the potential is at most $t$.

Upon termination choose for each tested $u$ a row $A_{u,z}$ in $U_{u,V}$ with
$$
             R_u(z)=e_{u+\gamma}+A_{u,z}\in S.
$$
Put $r_z=\operatorname{rank}_K(R_u(z))_u$ on the tested indices. Scalar extension does not change binary rank. Each step adds at most $\ell+1$ dimensions. Averaging gives
$$
        \mathbb E_z r_z\le (\ell+1)(t+q h_2(\epsilon))/\eta.         \tag{3}
$$
Indeed $u,z$ are uniform and independent when the index is uniform. The entropy error sum can always charge all $q$ indices. When both replies are linear with exact decoding, each $e_i$ must belong to the sum of the two row spaces, by considering their common kernel even for a nonlinear decoder. Use the right space itself for $S$.

## 3. A multiplicity test that charges the whole left space at once

The rank assertion works over $K$, for **any** $A_{u,z}$ in the $K$-span of the $\ell$ rows at $(u,V)$. The coefficients need not be polynomials, binary, low complexity or fixed across partners. Use just $d$ distinct $u$. A power of two $T$ will tend to infinity with $q,B,d,\Delta_j$ held fixed. Put
$$
    D=Td-1,\quad H=q-d,\quad J=\lfloor D/q\rfloor<T.
$$
Take unknown polynomials $P_h(s,Z)$, $0\le h\le H$, in $B$ variables with weights $(1,\Delta_1,\ldots,\Delta_b)$ and weighted degree at most $D$. Give each database column $x\in K$ the formal polynomial
$$
                     P[x]=\sum_{h=0}^H x^{Th}P_h(s,Z).
$$
At exponent zero the value is one, also for $x=0$.

**Right constraints.** At every $z$ impose vanishing to order $T$ of $R_u(z)P$ for the tested $u$. The row here is frozen at that exact grid point. Order $T$ means zero coefficients in the local Taylor expansion through total order $T-1$, without factorials. This costs at most
$$
                 \binom{T+B-1}B\sum_z r_z
$$
linear equations. Every polynomial substitution taking a point to $z$ preserves at least this order. Also $(u+\gamma)^{Th}$ and $(u+s)^{Th}$ are interchangeable **inside these jets** since $(s-\gamma)^T=s^T-\gamma^T$.

**Left constraints.** For each of the $d$ first coordinates $u$ form
$$
      P_h^{(u)}(s,W)=P_h(s,\Psi_u(s,W)).
$$
This has total degree at most $D$. For each fixed $V$ and each of its $\ell$ local rows $A$ require that
$$
  [Y^\nu]\sum_x A(x)\sum_h x^{Th}P_h^{(u)}(s,V+Y)=0
              \quad (|\nu|\le J)
$$
as polynomials in $s$. This freezes the **basis rows at the single left address**, without prescribing the edge decoder. The total cost is at most
$$
                d\ell q^b\binom{J+b}b(D+1).
$$

**Why nothing survives.** Define
$$
                 G_u(s,W)=\sum_h(u+s)^{Th}P_h^{(u)}(s,W).
$$
Its total degree is at most $TH+D=qT-1$ and its degree in $W$ at most $D$. At each actual $(\gamma,V)$, for $|\nu|=j\le J$, the coefficient $[Y^\nu]G_u(s,V+Y)$ vanishes to order at least $T-j$ in $s-\gamma$. This follows by substituting in the right constraints and subtracting the required linear combination of left constraints there, whatever combination the given edge uses.

Induct on $j$. If all lower transverse coefficients have vanished identically in $s$ on every $V$, each nonzero $[s^a]G_u$ has multiplicity at least $j$ on $K^b$. Thus it has degree at least $qj$ by the multiplicity grid bound below. Consequently the current transverse coefficient has degree in $s$ at most $qT-1-qj<q(T-j)$. The $q$ roots with multiplicity $T-j$ force it to vanish identically. This starts with $j=0$ without a hypothesis. At $J+1$ a nonzero coefficient in $W$ would need degree at least $q(J+1)>D$. Hence $G_u=0$ as a **formal polynomial**. For $b=0$ use only the univariate step.

Since $(s,W)\mapsto(s,\Psi_u(s,W))$ has injective formal substitution (below), $\sum_h(s+u)^{Th}P_h(s,Z)=0$. In the polynomial ring $K[s,Z,X']$, the polynomial $\sum_h P_h(s,Z)(X')^h$ therefore has all $d$ distinct monic factors $X'-(s+u)^T$. These prime factors are nonassociate, so their product divides it. A nonzero multiple has $s$-degree at least $Td>D$. This is impossible. All unknowns are zero.

**Dimension count.** There are
$$
           (H+1)\left(D^B/(B!\Delta)+O_{B,\Delta}(D^{B-1})\right)
$$
unknown coefficients by counting unit boxes in a weighted simplex, between the simplices with thresholds $D$ and $D+1+\sum\Delta_j$. Compare to the two displayed constraint counts, divide by $q^B\binom{T+B-1}B$ and let $T$ tend to infinity. The left cost divided by this denominator tends to $d\ell B(d/q)^B$, also when $b=0$. The resulting lower bound on $\mathbb E_z r_z$ together with (3) proves (1). No protocol message, tape or running time depends on the proof parameter $T$.

## 4. Grid facts used in the argument

For a nonzero polynomial $f$ of total degree $D'$ in $b$ variables its average multiplicity on $K^b$ is at most $D'/q$. To see this, write it in its last variable with leading term $f_a X_b^a$. At each choice of the first $b-1$ coordinates take a Taylor coefficient of minimum order $j$ witnessing the multiplicity of $f_a$. The corresponding univariate polynomial has degree $a$ and multiplicity at least the original multiplicity minus $j$. Average over the last coordinate, then induct on the remaining variables using $\deg f_a\le D'-a$. This is [Dvir–Kopparty–Saraf–Sudan, Lemma 8](https://arxiv.org/pdf/0901.2529v2#page=9).

Here is a short version of the weighted Perron argument, to avoid assuming that an arbitrary finite permutation induces an injective substitution. Suppose a minimal dependent subfamily $f_1,\ldots,f_{k+1}$ of the output polynomials has degree bounds $d_j$ taken from $1,\Delta_1,\ldots,\Delta_b$. The first $k$ are algebraically independent. Extend them to a transcendence basis of the input function field by $B-k$ of the input variables. These extra variables are algebraically independent even over $K(f_1,\ldots,f_{k+1})$, an algebraic extension of $K(f_1,\ldots,f_k)$.

The relation ideal on the subfamily is principal, generated by an irreducible relation $P$, by taking the minimal polynomial of the last element and applying Gauss's lemma. Order monomials by weighted degree (input variables weight one) with a multiplicative tie break. Let $Y^\lambda$ be the leading monomial of $P$. Monomials of weight at most $M$ in the subfamily and the extra input variables, not divisible by $Y^\lambda$, have independent images by the leading monomial property and independence of the extra variables. There are
$$
 \frac{\sum d_j\lambda_j}{\prod d_j}\,\frac{M^B}{B!}+O(M^{B-1})
$$
such monomials. Split by the first deficient exponent, fixing it below $\lambda_j$, and count the remaining weighted simplices. Their images have degree at most $M$ in the original $B$ variables, so comparison with $\binom{M+B}B$ gives $\deg P\le\sum d_j\lambda_j\le\prod d_j\le\Delta<q$. A nonzero polynomial of degree below $q$ cannot vanish on the full output grid, which the permutation covers. This contradiction proves injectivity. In the affine example it follows directly from invertibility.
