# A conditional channel for all message bits

Research note, 13 December 2026. This sharpens the transfer in [WEIGHTS at 6b12be6](https://github.com/FanShuwi/arithmetic-pir-research/blob/6b12be689964f40cfee839896596ad97cc7c815e/checkpoints/pir-tensor-transfer-round/WEIGHTS.md). The goal is to use arbitrary maximizers, which can be spiky and depend on the whole database, as local answer maps. We keep **all** the message coordinates in the weak protocol. Even the entropy charge can use the **smallest** of the site sets. A second ingredient in [COLLIDE](COLLIDE.md) gives a quantitative two-role bound with only one sign and one letter transmitted by each role.

## 1. The result

Use $k\ge2$ roles with $M_j\ge1$ sites and alphabets of sizes $r_j\ge1$. Set $m=\min_j M_j$, $M=\max_j M_j$. Fix $1<p_j<\infty$, $\gamma_j=1/p_j$, $\sum_j\gamma_j=1$, $P=\max_j p_j$. There are $N$ real arrays $T_i(\mathbf a,\mathbf z)$, indexed by site tuples and letter tuples. Require positive domination and signed growth as follows.
$$
 \begin{split}
 R_i(\mathbf a)&=\max_{\mathbf z}|T_i(\mathbf a,\mathbf z)|,\quad
 \sup_{u_j\ge0,\ \|u_j\|_{p_j}=1}\sum_{\mathbf a} R_i(\mathbf a)\prod_j u_j(a_j)\le1,\\
 \mathbb E_{Y\in\{\pm1\}^N}\left\|\sum_i Y_iT_i\right\|&\ge gN,\qquad 0<g\le1.             \tag{1}
 \end{split}
$$
The norm in the second line acts on the product of the $\ell_{p_j}^{M_j}(\ell_1^{r_j})$ unit balls. The input signs are independent uniform. A lower $\ell_1$ embedding estimate suffices for the second line. No positive estimate on the absolute values is inferred from an ordinary signed operator bound.

Write $\ln$ for natural logarithms. The following explicit condition suffices:
$$
 T=4P\ln(8m/g),\qquad T/N\le (g/4)^P.                              \tag{2}
$$
When all site sets are small one may instead use $2\ln M/N\le(g/2)^P$.

**Transfer.** There is a simultaneous scheme on $N$ signs with one name from $[M_j]$ sent to role $j$ and **one sign and one letter** returned by that role. For each fixed word the entire view of each single role is independent of the target. Finite fair user coins and deterministic replies suffice. The signed mean advantage (twice success probability minus one for a uniform word and position) is at least $g^{O_{k,P}(1)}$ times a positive constant depending only on $k,P$. For $k=p_1=p_2=2$ the advantage is at least
$$
                 b\ \gtrsim\ \frac{g^2}{\log^3(2/g)} .              \tag{3}
$$
Only this intermediate claim averages over databases and positions.

**Two servers.** Apply [SIMULTANEOUS, (1)](../pir-tensor-transfer-round/SIMULTANEOUS.md) to obtain a simultaneous protocol with zero error on every word, position and seed and perfect privacy. Put $n=\lceil\log_2 N\rceil$, $u=\lceil\log_2 m\rceil$, $v_j=1+\lceil\log_2 r_j\rceil$, $N\ge2$. The four actual bit lengths are
$$
  \big(O(n(u+n)/b^2),\ O(n(u+n)/b^2),\
       O(n(v_1+1)/b^2),\ O(n(v_2+1)/b^2)\big).                     \tag{4}
$$
There is no multiplier for running separate copies on blocks of the word. The larger site count can be arbitrarily high. In the intended regime $\log_2(2+u+v_1+v_2+1/g)=o((\log_2\log_2 N)^2)$ condition (2) holds automatically for fixed exponents. No example achieving that regime is asserted here.

**Scalar forms.** For fixed $k,p_j,g$ and $r_j=1$, (1) implies a binary $k$-query LDC of length $O_k(M)$ for $\Omega_{k,P,g}(N)$ bits with constant advantage and corruption tolerance. This gives a rate-preserving converse in the positively dominated critical case of the question of [Briët, arXiv:1611.06385v2, p. 6](https://arxiv.org/pdf/1611.06385v2#page=6), including the corresponding plane sub-stochastic forms. See §6 for parameters and the large-$m$ case. Arbitrary signed forms remain outside the statement.

## 2. The posterior distributions

Fix a maximizer for each $Y$. For given local amplitude budgets we can successively choose signed coordinate vectors in each $\ell_1$ ball. Thus take local signs $s_j(a,Y)$, letters $z_j(a,Y)$ and nonnegative amplitudes $u_j(a,Y)$ with $\sum_a u_j(a,Y)^{p_j}=1$. This includes the case of a zero signed sum. Write $U(y)=2^{-N}$. Put
$$
 \rho_j(a)=\mathbb E_Y u_j(a,Y)^{p_j},\quad
 P_{ja}(y)=U(y)u_j(a,y)^{p_j}/\rho_j(a),\quad
 W_i(\mathbf a)=R_i(\mathbf a)\prod_j\rho_j(a_j)^{\gamma_j}.
$$
Delete sites of zero mass. Both $\rho_j$ and $P_{ja}$ are probabilities. Each $W_i$ has mass at most one. Its marginal $W_{ij}$ satisfies
$$
 \sum_a W_{ij}(a)\left(\frac{W_{ij}(a)}{\rho_j(a)}\right)^{1/(p_j-1)}\le1              \tag{5}
$$
by duality in the $j$-th factor with all other amplitudes set to $\rho_l^{\gamma_l}$. These are the common laws from WEIGHTS. Unlike the densities there, $P_{ja}$ here denotes probability mass.

At a tuple write $P_j=P_{ja_j}$, $V(y)=\prod_jP_j(y)^{\gamma_j}$ and
$$
 D_{i\mathbf a}(y)=\frac{T_i(\mathbf a,(z_j(a_j,y))_j)}{R_i(\mathbf a)}
                                      \prod_j s_j(a_j,y)
$$
(zero for a zero block). In this notation
$$
 g\le\mathbb E_i\sum_{\mathbf a}W_i(\mathbf a)
                           \sum_y V(y)y_iD_{i\mathbf a}(y).           \tag{6}
$$
Here $|D|\le1$, $\sum_y V(y)\le1$. The dependence of $V$ on the tuple is implicit.

## 3. Replace a restriction by a sequential channel

At each site, in the common order $1,\ldots,N$, put $\mu_{jt}(w)=\mathbb E_{P_j}(Y_t\mid Y_{<t}=w)$, taking zero at null prefixes. For a fresh word $x\in\{\pm1\}^N$ define
$$
 Q_j(y\mid x)=P_j(y)\prod_{t=1}^N\big(1+\tau x_t(y_t-\mu_{jt}(y_{<t}))\big).             \tag{7}
$$
For real $|\tau|\le1/2$ this is a probability for **every** $x$ and site. Each next-bit kernel has conditional mass one by centering, so multiply the kernels. No normalization depending on the tuple is needed.

For $X$ uniform define the new score
$$
 F(\tau)=\mathbb E_{i,X}\sum_{\mathbf a}W_i(\mathbf a)
                  \sum_y X_iD_{i\mathbf a}(y)\prod_j Q_j(y\mid X)^{\gamma_j}.            \tag{8}
$$
In complex arguments interpret the powers in (7) factor by factor using the branch at 1 and leave zero-mass paths at zero. Near zero, differentiating and averaging over the independent $X_t$ gives
$$
 F'(0)=\mathbb E_i\sum_{\mathbf a}W_i(\mathbf a)\sum_y
         V(y)D_{i\mathbf a}(y)\Big(y_i-\sum_j\gamma_j\mu_{ji}(y_{<i})\Big).             \tag{9}
$$
The channel is allowed to be different at every site. The two tasks are to show that the subtractions in (9) cost little and that the usable real interval does not shrink with $N$.

### 3.1. The entropy cost

Let $H_j(y)=\sum_t\mu_{jt}(y_{<t})^2$ at a site. To sum the cost of $|\mu_{ji}|$ on any site-local good event $G_{ja}(y)$ use $W_i V=U R_i\prod_l u_l$. Apply the positive bound in (1) with $u_j$ replaced by $u_j|\mu_{ji}|1_{G_{ja}}$ and then Jensen. The result is at most
$$
 \left(\mathbb E_{i}\sum_a\rho_j(a)
           \mathbb E_{P_{ja}}|\mu_{ji}|^{p_j}1_{G_{ja}}\right)^{1/p_j}
 \ \le\
 \left(\sum_a\rho_j(a)\mathbb E_{P_{ja}}[H_j 1_{G_{ja}}]/N\right)^{1/\max(2,p_j)}.       \tag{10}
$$
For the last inequality use monotonicity of probability norms for $p_j\le2$, and $|\mu_{ji}|\le1$ otherwise.

If no events are removed, $\sum_a \rho_j(a)\mathbb E_{P_{ja}}H_j\le 2\ln M_j$. Indeed under the joint law $\rho_j(a)P_{ja}(y)$ the marginal of $Y$ is uniform. By the chain rule its mutual information with the site, in nats, is the sum of conditional divergences from a fair coin. Each divergence is at least $\mu^2/2$, by convexity or Pinsker. The information is at most the entropy of the name. This proves $F'(0)\ge g/2$ under the alternative condition using $M$.

### 3.2. Only one short name is needed

Let $s$ satisfy $M_s=m$. Use the preceding entropy estimate for $j=s$. For $j\ne s$ take $G_{ja}=\{H_j\le T\}$. To control its complement note the path inequality
$$
             \sum_y \sqrt{U(y)P_j(y)}\exp(H_j(y)/8)\le1.            \tag{11}
$$
At a given prefix the affinity of the fair and biased next-bit laws is $(\sqrt{1+\mu}+\sqrt{1-\mu})/2$. Its square is $(1+\sqrt{1-\mu^2})/2\le1-\mu^2/4$. Multiply the one-step estimates, summing from the last bit backwards.

Since $u_s\le1$, we have $P_s(y)\le U(y)/\rho_s(a_s)$. Write $c=\min(\gamma_s,\gamma_j)$. Apply Hölder to the factor $(\sqrt{UP_j}\exp(H_j/8))^{2c}$ and to the remaining powers of probability masses, of total exponent $1-2c$. Thus
$$
 \sum_{H_j>T} V(y)\le \rho_s(a_s)^{-\gamma_s}\exp(-cT/4).
$$
This still needs averaging over tuples, potentially with very rare $s$-sites. But
$\sum_{\mathbf a} W_i(\mathbf a)\rho_s(a_s)^{-\gamma_s}\le m^{\gamma_s}$
by (1) with the vector of ones at role $s$. Hence the discarded cost for this $j$ is at most $m^{\gamma_s}\exp(-T/(4P))\le g/8$. The good cost in (10) for every role is at most $(T/N)^{1/P}\le g/4$. The coefficients $\gamma_j$ in (9) sum to one, so again $F'(0)\ge g/2$. No target-dependent union bound over the larger name sets has been used.

## 4. A fixed disk for the signed score

For a prefix $w$ of length $t-1$, set $\pi(w)=\prod_j P_j(w)^{\gamma_j}$ using the prefix probabilities, $\bar\mu=\sum_j\gamma_j\mu_{jt}(w)$ and $v_t(w)=\sum_j\gamma_j(\mu_{jt}(w)-\bar\mu)^2$. We have
$$
 \sum_{b=\pm1}\pi(wb)\le \pi(w)(1-v_t(w)/4),
 \qquad
 \sum_y V(y)\exp\left(\tfrac14\sum_t v_t(y_{<t})\right)\le1.         \tag{12}
$$
For the first inequality, at a positive prefix let $h_j$ be the two-vector of square roots of the conditional probabilities. The left side divided by $\pi(w)$ is at most $\|\sum\gamma_jh_j\|_2^2$ by weighted AM-GM. The deficit of this squared norm from one is $\sum_{j,l}\gamma_j\gamma_l\|h_j-h_l\|^2/2$. The $\ell_1$ distance of the conditional laws equals $|\mu_{jt}-\mu_{lt}|$ and is at most $2\|h_j-h_l\|_2$. This proves the first inequality. The second follows by summing the compensated masses down the tree, as in (11).

For a fixed tuple and path write
$$
 A_{\pm,t}=\prod_j(1\pm\tau(y_t-\mu_{jt}))^{\gamma_j},\quad
 E_t=(A_{+,t}+A_{-,t})/2,\quad O_t=(A_{+,t}-A_{-,t})/2 .
$$
On $|\tau|\le1/16$ we claim
$$
             |E_t|\le \exp(4|\tau|^2 v_t),\qquad |O_t|\le1.         \tag{13}
$$
Indeed, the second derivative of $\log(1\pm\tau(y_t-u))$ in real $u\in[-1,1]$ has modulus at most $|\tau|^2/(1-2|\tau|)^2$. Taylor expansion at $\bar\mu$ cancels the linear term in the weighted mean. Thus the logarithm differs from its value at $\bar\mu$ by at most $|\tau|^2 v_t$. After exponentiation each $A_{\pm,t}$ differs from $1\pm\tau(y_t-\bar\mu)$ by at most $4|\tau|^2 v_t$. This proves (13).

The average over $X$ in (8), at this path, contributes the factor $O_i\prod_{t\ne i}E_t$ in addition to $D_{i\mathbf a}(y)V(y)$. Its absolute value is bounded by $\exp(\sum_t v_t/4)$, by (13). Using (12) and $\sum W_i\le1$, the odd holomorphic function $F$ is bounded by one throughout the disk. A bound on each complex $Q_j$ in total variation separately could grow exponentially in $N$. The overlap estimate is what permits a constant radius.

### 4.1. Extract a real slope

Take $c_0=1/32$ and any odd $L=O(\log(2/g))$ large enough that $2^{-L}\le c_0g/(4L)$. Cauchy's estimate on the disk gives uniform error at most $2^{-L}$ on $[-c_0,c_0]$ for the Taylor polynomial $B_L$ of degree $L$. By the center case of Bernstein's polynomial inequality,
$$
 \max_{[-c_0,c_0]} |B_L|\ge c_0|B'_L(0)|/L\ge c_0g/(2L).
$$
For completeness, on $[-1,1]$ a strict violation would allow subtracting a multiple of $\cos(L\arccos x)$ with the same derivative at zero and sup norm strictly larger than that of the odd polynomial. The difference alternates at the $L+1$ extrema, so has at least $L$ roots in the intermediate intervals. The central root is at least triple by oddness and the matching derivative, impossible. Rescale to $[-c_0,c_0]$.

Consequently for some real $\tau$ in this interval, using oddness,
$$
                         F(\tau)\ge h=c_0 g/(4L).                   \tag{14}
$$
From now on fix this $\tau$. Every site has a probability $Q_j(\cdot\mid x)$ for every $x$, and the desired signed score is (8). In particular the same $x$ can use very different $y$ at different sites.

## 5. Actual local letters for fixed arity

This section gives a polynomial bound for any fixed $k,P$. For two Hilbert roles use [COLLIDE](COLLIDE.md) for the stronger (3). The $y$ in (8) need never be sent.

Put $A=(8k/h)^P$. Drop tuples with some $W_{ij}(a_j)>A\rho_j(a_j)$. By (5) and Hölder on $y$ the absolute loss is at most $kA^{-1/(P-1)}\le h/8$. For a fixed $x,\mathbf a,y$ write $q_j=Q_j(y\mid x)$. Ignore zero products. Put
$$
 l_j=\lfloor-\log_2 q_j\rfloor,\quad l=\min_j l_j,\quad d_j=l_j-l.
$$
For $D=\lceil P\log_2(16k/h)\rceil$ discard terms with $\max d_j>D$. At such a term $\prod q_j^{\gamma_j}\le 2\max_j q_j\,2^{-D/P}$, so summing over $y$ loses at most $h/8$ at any tuple. Split the remaining signed expression by $\mathbf d$. With $J=(D+1)^k$, some one fixed profile has signed contribution at least $h/(2J)$. All these discards involving $q_j$ are for the analysis of the score. Requests use only the first, tuple-based deletion.

Give atoms $(y,l)$ mass $2^{-l}$, for all $y$ and $0\le l\le l_{\max}$, where $l_{\max}$ bounds every finite local bucket in these finite tables. For each $x$, at a site of role $j$ accept at such an atom with probability
$$
 f_j(y,l)=1[l_j=l+d_j]\,\lambda\,2^{-d_j}(2^{l+d_j}q_j)^{\gamma_j},
 \qquad \lambda=h/(100kJ) .
$$
Set this to zero for $q_j=0$. We have $f_j\le\lambda$ and $\int f_j\le 2\lambda$, because each $y$ can use at most one $l$, with $2^{-l-d_j}\le2q_j$. Add a separate atom of mass one for each role, accepted only by that role's sites with site-dependent probability to bring each integral to one. Let $S$ be total mass.

For each $x$ use a shared iid sequence of atoms drawn proportionally to mass. Given the atoms make independent acceptance choices at each site and trial. Each site uses its first acceptance. On the real atoms use the letter and sign at $y$ from §2. On private dummy atoms use arbitrary local values. Multiply the signs by trial signs, independent between trials, uniform on the $k$ signs with product $+1$, one per role. Each site in a role uses its role's sign from its selected trial. All these choices design a table and will be fixed. For each site the wait is finite almost surely since the per-trial chance is $1/S$.

The score is the product of reported signs times $T_i/R_i$ at the reported letters. After averaging trial signs, different trials give zero, since every proper nonempty subset of a trial's signs has mean-zero product. At a given tuple the first trial with any acceptance has union mass
$$
 U_*=\int\left(1-\prod_j(1-f_j)\right)\in[k-\tbinom{k}{2}\lambda,k].
$$
Indeed intersections of pairs have mass at most $\lambda$, and dummy atoms do not overlap. The probability that the first acceptances of all $k$ sites coincide at a given real atom is its mass times $\prod f_j/U_*$. The numerator, summed over $l$ for a given $y$, is exactly
$$
  1[\text{selected profile}]\ \lambda^k 2^{-\sum_j(1-\gamma_j)d_j}
                                             \prod_j q_j^{\gamma_j}.
$$
Replacing $1/U_*$ by $1/k$ has relative error at most $k\lambda$ measured against $1/k$. Even with arbitrary signs the integrated absolute weight before the common coefficient is at most one. Thus setting $c=\lambda^k 2^{-\sum_j(1-\gamma_j)d_j}/k$, the expected score with the retained $W_i$ is at least $c(h/(2J)-k\lambda)\ge ch/(4J)$. Fix deterministic local tables attaining this much. Divide retained $W_i$ by $A$ for subprobability request masses with all marginals bounded by the respective $\rho_j$.

### 5.1. Privacy, coins and finite tables

Generally suppose the active masses have marginals at most $\rho_j$ and signed mean score at least $b_0>0$ counting zero on the rest. Replace each bounded decoder by a best sign prediction for its target, tuple and answer pattern, with no loss in mean. Take a power of two $K\ge\max(2M,4\prod_j M_j/b_0)$. Use the floor of $K/2$ times each active mass as the number of active slots. Loss from half the score is at most $\prod_j M_j/K$. At role $j$ assign total counts of at least $\lceil K\rho_j(a)/2\rceil$ summing to $K$, possible since $K/2+M\le K$. These counts dominate all active marginals for every target. Couple the lists of deficits in any order and make them padding slots with a fair user output. Sample a slot uniformly. Only the individual names are sent. This gives signed mean advantage at least $b_0/4$ and exactly common marginals, including the padding. Replies are fixed given the database and site, hence each full view is private. In §5 take $b_0=ch/(4JA)$, polynomially large in $g$ for fixed $k,P$.

Finite tables, including their letters, can be indexed by all $2^N$ words and the local sites. The query and decoding tables at the user are independent of the actual database. The design may require enormous time and space. Given rational parameter promises, one can exhaustively search over finite tables, slot sizes and sign rules for any strictly weakened rational guarantee, checking by finite sums. The random trials above are not executed online. There is no uncharged rejection tail, real-valued symbol or database-dependent user advice.

## 6. Scalar corollary

For the large-site alternative, if $2\ln M/N>(g/2)^P$ then $M\ge2^{c_{P,g}N}$ for some positive constant $c_{P,g}$. Use the binary Hadamard table on $\lfloor\log_2 M\rfloor$ message bits (or fewer), querying a uniform location and its translate for the desired bit. This has constant decoding advantage for any fixed error fraction below $1/4$. The rounding of small dimensions can be handled by a one-bit repetition code. The query bound is at most $k$.

Otherwise §5 gives average signed advantage $b>0$ depending only on $k,P,g$. For $r_j=1$ concatenate the signs of all roles into a binary encoding. Clone a site of marginal $\alpha$ into $\lceil M\alpha\rceil$ copies and query a uniform copy, omitting unused sites. The total length $m_0$ is at most $2kM$. Each position is read with probability at most $1/M\le2k/m_0$. This is a $(k,2k,b/2)$ average-case smooth code in [Briët–Dvir–Gopi, arXiv:1609.06355v2, Definitions 1.8 and 1.10](https://arxiv.org/pdf/1609.06355v2#page=7). Their Lemma 1.11, proved in §4 via shattering the image of the mean decoding functions, gives at the same length an LDC for $\Omega(b^2N/\log(2/b))$ bits with corruption tolerance $\Omega(b/k)$ and advantage $\Omega(b)$. This step keeps a constant fraction for fixed parameters. It need not give a linear code or perfect completeness.

The geometric statement concerns a restricted class of forms and a different decoding model. For ordinary PIR the claimed bit costs are (4), conditional on (1). No multilinear construction meeting the desired short lengths follows merely from a paper on scalar LDCs.

## 7. Comparison and removing the size proviso

The parallel [TRANSPORT at c945acd](https://github.com/FanShuwi/arithmetic-pir-research/blob/c945acdf23579ba294aa731a5cb648b01ee98ee4/checkpoints/pir-tensor-transfer-round/TRANSPORT.md) also uses the centered channel and obtains the constant-parameter scalar result and full message transfer. Its real-valued comparison uses a second-order loss and a smaller real slope. See its finite [checks](../pir-tensor-transfer-round/transport_check.py). The features used here for (3) are the exponential path estimate, the analytic argument and the one-letter collision correction. The bound in terms of the **smaller** site set in (2) matters for unboundedly unequal name counts.

We can likewise fill in the large-name case of the weak transfer with no proviso, even for **unequal** $M_j$. Set $d=\min(N,\max(1,\lfloor\log_2 m\rfloor))$. For $m\ge2$ use the first two roles for Hadamard retrieval on $d$ bits. For a later target give the two roles identical uniform names from this same $2^d$-set and guess by a fair coin. Remaining roles are constant. For $m=1$ send the first bit from a fixed role and guess the rest. This yields signed mean $d/N$. When (2) fails and $d<N$,
$$
 N < 4P(4/g)^P\ln(8m/g)
           \ \le\ O_P(g^{-P})\,d\ln(2/g).
$$
Thus $d/N\gtrsim_P g^P/\ln(2/g)$, sufficient also for (3). Combining cases, (1) alone gives the weak protocol with the stated widths and biases, and hence (4). The diagonal point-mass example in TRANSPORT explains why the centered channel by itself need not give the guarantee for arbitrarily many names.
