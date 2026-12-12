# What actually limits the tradeoff

These are comparisons and necessary conditions. The protocol proofs do not assume a lower bound. We include the real-matrix argument to be precise about imperfect privacy, full native records and nonlinear computation. The second-moment method is due to [Keewoo Lee, 2026/1959](https://opencryptology.org/2026/1959), in the line of [Kerenidis and de Wolf](https://arxiv.org/abs/quant-ph/0208062). Here a tensor power and an even-trace estimate suffice. We make no priority claim for the lower-bound method.

## A necessary native download, allowing both errors and arbitrary re-encoding

Fix **one** field of size $Q\ge2$. Use arbitrary one-round two-server PIR, with fixed native lengths $U_L,U_R,V_L,V_R$, deterministic answer functions and arbitrary client randomness and decoding. Let $\epsilon$ bound the error on each database and index, and $\eta_L,\eta_R$ the two maximal whole-name TVs. Put
$$
 \gamma=1-2\epsilon-\eta_L-\eta_R>0,\quad
 U=\max(U_L,U_R),\quad V=\max(V_L,V_R).
$$
Then
$$
                  N\gamma^2\le 256\,(3+U+V)\,Q^V.                  \tag{8}
$$
In particular this applies to protocols over the whole class in the main result, including their imperfect versions. No rank, common-query or degree hypothesis occurs.

**Proof.** Restrict each record to a fixed alphabet of $2^w$ different native symbols, $w=\lfloor\log_2 Q\rfloor$. We obtain $d=Nw$ independent signs $\xi_j$. Each requested record recovers every one of its signs with error at most $\epsilon$. Use a fixed default sign for outputs outside the alphabet. This restriction and the sign extraction are used in the proof only.

Take the actual left and right marginal laws $\alpha,\beta$ at a fixed reference record. For each requested record retain a subprobability measure $\nu$ on its honest tapes with marginals dominated pointwise by $\alpha,\beta$. First thin the excess above $\alpha$ on the left, then the remaining excess above $\beta$ on the right. This loses mass at most $\eta_L+\eta_R$. Tapes over the same query pair need not have the same decoder. For each sign $j$ belonging to this record form the real rectangular matrix
$$
 M_j[(q,a),(r,b)]=\frac{1}{\sqrt{\alpha_q\beta_r}}
     \int_{\{\mathrm{queries}=(q,r)\}}\mathrm{dec}_j(\tau,a,b)\,d\nu(\tau)
$$
with zero entries at zero denominators. Here $a,b$ range over all respective answer strings and the decoder returns a sign. On database $\xi$ put entries $\sqrt{\alpha_q}$ on the one actual answer at each $q$ in a vector $u$, and entries $\sqrt{\beta_r}$ similarly in $v$. All other entries are zero. These are unit vectors independent of the requested record. Therefore
$$
 \xi_j u^{\mathsf T} M_j v\ge \gamma .
$$
With $B_j$ the symmetric off-diagonal dilation of $M_j$ and $\psi=(u,v)/\sqrt2$, the same holds for $\xi_j\psi^{\mathsf T}B_j\psi$. Moreover
$$
 \psi^{\mathsf T}B_j^2\psi
   =(\|M_j v\|^2+\|M_j^{\mathsf T}u\|^2)/2
   \le (Q^{V_L}+Q^{V_R})/2\le Q^V .
$$
Indeed each coordinate $(q,a)$ of $M_jv$ has absolute value at most $\alpha_q/\sqrt{\alpha_q}$ by marginal domination and the one-hot support. Then sum over $a,q$. The transposed calculation uses the other marginal. Using an operator norm in place of this second moment would unnecessarily square the answer alphabet bound.

Take $t=\lceil4Q^V/\gamma^2\rceil$ tensor factors. In their tensor product let $C_j$ be the spectral sign of the sum of the $t$ operators each applying $B_j$ to one factor. It has norm at most one. In an orthonormal eigenbasis of $B_j$, the squared coordinates of $\psi$ are probabilities on the eigenvalues. The squared coordinates of $\psi^{\otimes t}$ give $t$ independent draws. By the preceding mean and second moment, the chance their sum has the wrong sign or is zero is at most $Q^V/(t\gamma^2)\le1/4$ by Chebyshev. Thus for every $\xi$
$$
 \left\|\sum_{j\le d}\xi_j C_j\right\|\ge d/2
$$
by testing on $\psi^{\otimes t}$. The matrices $C_j$ are independent of $\xi$.

The dimension is at most $D_0^t$ for $D_0=Q^{U_L+V_L}+Q^{U_R+V_R}$. Take $r=\lceil t\ln D_0\rceil$ and average the trace of the $2r$-th power over all signs. Only words with even multiplicities survive. There are at most $(2r-1)!!\, d^r$ such words by pairing positions. Each trace has absolute value at most $D_0^t$ by submultiplicativity. The even power controls the norm pointwise, so
$$
 (d/2)^{2r}\le D_0^t (2r)^r d^r,\qquad d\le 8\exp(1)r .
$$
Use $r\le t(1+\ln D_0)$, $t\le5Q^V/\gamma^2$, $w\ge(\log_2 Q)/2$ and $1+\ln D_0\le (3+U+V)\ln Q$ to get (8).

**Consequences.** If $U\le N^\delta$ for fixed $\delta<1$ and $\gamma$ stays positive and bounded away from zero, then
$$
              V\ge\frac{(1-\delta)\log_2 N-O(1)}{\log_2 Q}.        \tag{9}
$$
It suffices to prove this when $V\le\log_2 N$, where $3+U+V=O_\delta(N^\delta)$ for $\delta>0$. Larger $V$ already suffices. Thus at fixed $p$, constant download per site requires $e=\Omega(\log N)$. If $V$ is bounded and $Q=N^{o(1)}$, even $U\ge N^{1-o(1)}$ is necessary. With a promise $Q\ge2^s$, $1\le s\le n$, the field of size $2^s$ is included, so (9) matches the order $\lceil n/s\rceil$ of the new maximum download at any fixed $0<\delta<1$. In the both-exact version take a list including $s$ for $p=2$, or use the unconditional TV bound. At least one answer symbol is necessary when $\gamma>0$. The constants as functions of $\delta$ are not matched.

This is also an alphabet limitation for ordinary information-theoretic two-server PIR. Changing the server count or assuming computational privacy could change it. It is not a lower bound on arbitrary computational PIR.

## Why two uploaded elements do not follow here

There are two independent obstructions. The first uses linearity in the records. Apply [Ragavan v2, Lemma 11.3, (29)](https://hexagonmath.org/pdf/2612.01006v2#page=119) to the successful logical protocol at any fixed $g$. Both ordinary query names include the header if needed. The logical protocol alone has perfect privacy and correctness, with linear reconstruction. It follows that bounded download $V$ needs $U\log_2 Q=N^{\Omega_V(1)}$ as a lower bound. This rules out two-element uploads for this approach at $Q=N^{O(1)}$.

For clarity, this consequence also holds without a revealed good event in a wide class. Assume the two answers are affine in the records at each honest query, and allow any nonlinear decoder. Trim as above. Additionally discard edges on which the target is outside the two answer row spaces combined. On a uniform database the target is uniform and independent of the answers on such an edge, even given the tape. Thus their pre-trimming probability was at most $\epsilon/(1-1/Q)$ for each target. There remains mass at least
$$
         \rho=1-\eta_L-\eta_R-\epsilon/(1-1/Q).
$$
Suppose $\rho$ is bounded below by a positive constant. On the remaining pairs choose one exact row certificate each. Ragavan's (29) with the whole starting side applies with $\rho N$ in place of $N$. To verify this small variant, the vanishing polynomial, differentiated polynomials and exceptional sets $E_r(q)$ in the proof of Lemma 11.3 use only pairs with exact row certificates. Start with weight $1/N$ per target and its remaining submeasure, without renormalizing. The initial nonvanishing probability is zero, and the final one is at least $\rho$. At each step the mass with $i\in E_r(q)$ is at most $\sum_q\pi(q)|E_r(q)|/N$, where $\pi$ is the corresponding **dominating** marginal. This is the same upper bound as in the exact proof.

In more detail, put $k=\max(1,\lceil U\log_2 Q\rceil)$ and $d'=4(V+k)$ for $V\ge1$. There are at most $2^k$ starting query names, and $\binom{d'}k>2^k\binom{V+k}k$ by comparing factors. Thus
$$
       \rho N \le k(2d' k+1)\binom{V+k}{k}=O_V((1+k)^{V+3}).
$$
This calculation uses the published degree argument, not a new general lower bound. If $Q$ is polynomial and $U=N^{o(1)}$, this rules out constant $V$ in particular for the affine answer model. It does not rule out arbitrary nonlinear answers on large alphabets.

The second obstruction is the [zero-tape bound](../../apir-two-front-round/upper/MARKERS.md). If every seed must work, the same two answer circuits with a common interface and prime constants satisfy $p^U V\ge N$ when the field has characteristic $p$. On the all-zero tape the query names lie in the prime field, and on prime-field records the responses do too. Reading all names recovers the database. This proof does not assume privacy on that tape. It explains the need for a marker budget of logarithmic order in the zero-error version at small $p$, even when $e$ is very large.

## Simultaneous exactness on a full tail would contradict (8)

Fix $N,p$. Suppose a single full arithmetic circuit family is exact on every tape and has exact marginal privacy for all sufficiently large degrees $e$, with the same widths. For each fixed prime-field name and pair of targets, compare the integer numbers of preimages of that name. On a degree-$r$ extension for prime $r$, nonfixed tapes form orbits of size $r$ under Frobenius. All gate operations commute with Frobenius, taking the permitted convention with division by zero equal to zero (or protected divisions). Hence equality of counts upstairs implies divisibility of the prime-field discrepancy by $r$. Infinitely many such primes force it to be zero. Correctness descends on prime-field inputs and tapes by restriction. This is the [earlier descent argument](../../apir-two-front-round/upper/BALANCE.md), now combined with (8).

Consequently at fixed small $p$ the two perfect guarantees on **all** degrees $e\ge D$ would force $V=\Omega_\delta(\log N)$ for $U\le N^\delta$, $\delta<1$. In fact each sufficiently large fixed $N$ at constant $V$ permits only finitely many prime degrees with both exact properties. The high-density union in [SAMPLER.md](SAMPLER.md) is compatible with this obstruction. The relative loss in privacy on uncovered degrees can be exponentially small, but a positive loss there must not be rounded down to zero.
