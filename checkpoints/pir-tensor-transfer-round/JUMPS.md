# Pricing posterior jumps and sampling only pairs that use them

This improves [CONDITION](CONDITION.md) for ordinary simultaneous bit PIR. The original two papers and the reason for trying this modification are in [PRIOR](PRIOR.md). There is no assumption on the strategy for computing, compressing, or jointly decoding the two replies.

Let $n=\log_2N$. Two noncommunicating classical servers have the same $N$-bit database. The client has no database-dependent advice. The client sends both queries before getting either answer, using coins independent of the servers. Their coins may be correlated with one another. The complete single-server views at each fixed database have pairwise TV at most $\zeta_A,\zeta_B$. The average bit error $\epsilon$ on independent uniform database and index satisfies $1-2\epsilon-\zeta_A-\zeta_B\ge g>0$ for a fixed $g$. Count all four message lengths in bits, with no free signalling or timing. Write $C$ for their worst total on one execution.

**Result.** With fixed widths and $C=O(n)$ write $u$ for the smaller upload, $h$ and $H$ for the smaller and the larger download. Then
$$
                  6u+7h+3H\ge21n-O_g(\log n).                    \tag{1}
$$
In particular, even allowing variable lengths charged by worst total,
$$
                  C\ge (41/7)n-O_g(\log n).                       \tag{2}
$$
The comparison with $6$ in [Lee, Theorems 4,8](https://opencryptology.org/2026/1959.pdf) is about **unequal actual widths**. We do not improve his equal-width number. These are lower bounds on $C$, not on its logarithm.

## 1. Setup and two estimates already available

It suffices to prove (2) when $C\le 8n$. Use [UNSAMPLED, Sections 1 and 5](UNSAMPLED.md) and [CONDITION, Parameters and Sections 1–2](CONDITION.md). We recall the exact properties needed there. Fix server coins, trim query laws to common dominating marginals, choose a tuple of four lengths if necessary, set wrong-length replies to a sentinel with score zero, and discard very rare query names and edges of very low correlation. A real tuple of total length at most $C$ works. These operations do not assume privacy conditional on such a tuple. The choice of server coins is legitimate precisely because it leaves the original query laws unchanged. Let $X$ be uniform and $x_i=(-1)^{X_i}$.

We have public name laws $p,q$ on A and B, and subprobabilities $\nu_i(a,b)$ with respective marginals bounded by $p,q$. Without conditioning on the actual lengths, use the score $f_{iab}(\alpha_a,\beta_b)\in[-1,1]$ for the two answers. With $\delta\ge g/(1+C)^4$,
$$
          \mathbb E_{X,i}\sum_{a,b} x_i \nu_i(a,b)
                       f_{iab}(\alpha_a(X),\beta_b(X))\ge\delta/2. \tag{3}
$$
Use $\lesssim_*$ to allow any fixed polynomial in $n+1/\delta+2$ and $\mathrm{negl}$ for decay faster than every inverse such polynomial. All asymptotic contradiction statements below can be made along a subsequence. Put $M=2^u$, let A be the shorter-answer side and take alphabet bounds $s=2^h+1$, $t=2(2^H+1)$ including an extra analysis bit on B. The two-sided sampling and maximum-answer estimates in UNSAMPLED give
$$
               M\gtrsim_* N^2,\qquad t\gtrsim_* N.
$$
In particular no bound on the true length of the other upload besides $O(n)$ is being hidden. Define
$$
  w_{aij}(b,c)=\frac{\nu_i(a,b)\nu_j(a,c)}{p_a q_b q_c},
  \qquad
  P_b(c)=\frac{q_c}{N^2}\sum_{aij}w_{aij}(b,c).
$$
Ignore zero denominators. Under independent $b,c\sim q$, each row sum $\sum_{aj}w_{aij}$ is at most $H_0\lesssim_* M$ pointwise and at most $N$ after averaging over either name. Indeed each name pair supports at most polynomially many targets, and the ratio $\min(p_a,q_b)/(p_a q_b)\lesssim_* M$ on retained edges. This was the row estimate in [UNSAMPLED §3](UNSAMPLED.md). By [CONDITION (7)](CONDITION.md) for every $0\le z_{bc}\le1$ with $\sum_{bc} q_b q_c z_{bc}=\rho$ we have
$$
        \sum_{bc}q_b P_b(c) z_{bc}
        \ \lesssim_*\ (1+(M/N)\rho+\sqrt{M\rho})/N.              \tag{4}
$$
Apply the set bound to each level set for each $b$ and average by concavity. This step is what transfers a rare event for *independent draws* to the actual two-step path weights.

## 2. A useful symbol cannot be on a short list too often

Attach one bit to $\beta_b(X)$ to mark
$$
 d_b(X)=\left[
   \frac1{Nq_b}\sum_{ia} x_i\nu_i(a,b)
                f_{iab}(\alpha_a(X),\beta_b(X))\ge\delta/4
         \right].
$$
Call the augmented symbol $Y_b$. The bit can use the entire database, private protocol description included. It is available only in hypothetical records for a lower bound. Zeroing unmarked contributions in (3) leaves at least $\delta/4$. This device is useful even with constant average error.

Let $Z$ be **any** advice of at most $KJ$ bits, with $J=O(1+C)$ large enough for a name and an augmented answer, $P=2+n+J+1/\delta$, and $K=\lfloor N/P^{30}\rfloor$. It may be randomized and depend on $X$. For each $b,Z$ let there be a public list of at most $R\ge1$ marked symbols. Write $\mu(X,Z)$ for the $q$-mass of names at which the true symbol is on its list. Then
$$
             \mathbb E\mu(X,Z)\lesssim_* (s+R)/N                 \tag{5}
$$
for $R\le 2^{O(n)}$.

Indeed set $m=P^{10}(s+R)/N$ and suppose $m<1$. If the event $\mu\ge m$ has probability at least $N^{-4}$ then the conditional database entropy on it is at least $N-4n$, since every database originally had probability $2^{-N}$. For each such input and advice, encode the advice and copies of
$$
  \frac1{\sqrt2}\left(
         \sum_a\sqrt{p_a}|A,a,\alpha_a\rangle
          +\sum_{b:\mathrm{hit}}\sqrt{q_b/\mu}\,|B,b,Y_b\rangle
           \right).
$$
The observable for $i$ has zero diagonal blocks and the off-diagonal matrix
$\nu_i(a,b) f_{iab}(\alpha,\beta)/\sqrt{p_a q_b}$ restricted to all A symbols and all *listed* B symbols. The advice determines the lists. Its mean, averaged against $x_i$ over $i$ at fixed $X,Z$, is at least $(\delta/4)\sqrt\mu$. Each mean has absolute value at most $\sqrt\mu$ by B domination. This latter fact is essential for converting a small mean into constant advantage.

The second moment at every $i$ is at most $(s+R)/2$. On the A half it is bounded by
$$
       \frac{s}{2\mu}\sum_a\frac{(\sum_{b:\mathrm{hit}}\nu_i(a,b))^2}{p_a}
                  \le s/2
$$
and on B by $\frac R2\sum_b(\sum_a\nu_i(a,b))^2/q_b\le R/2$. Average $O((s+R)/(m\delta^2))$ independent outcomes and divide by $\sqrt{\mu}$, then clip to $[-1,1]$ and use the value as a sign expectation. A dyadic bin $w\le\mu<2w$ costs $O(\log(n+2))$ additional bits and one may instead divide by $\sqrt{2w}$. Before sampling noise the average correlation is at least $\delta/(4\sqrt2)$ and there is no clipping bias. The expected absolute sampling loss can be made at most $\delta/16$. This gives $\Omega(\delta)$ average advantage at total cost
$$
          KJ+O(\log(n+2))+O((s+R)(1+C+\log R)/(m\delta^2))
                 =o(\delta^2N).
$$
The conditioning event leaves database entropy $N-O(n)$, so the chain rule, Holevo and binary Fano still require $\Omega(\delta^2N)$ bits or qubits. This proves (5). In particular no distribution conditioned on a hit is claimed to be a private query law.

## 3. Pay for large likelihood ratios only after a hit

Draw $K$ independent $q$ names, recording each with its $Y$ value. Let $Z_k$ be the first $k$ records, $0\le k\le K$. Fix a name $b$ and possible marked value $y$, and write
$$
              p_k(y)=\Pr[Y_b=y\mid Z_k].
$$
Under the experiment conditioned on $Y_b=y$, the reciprocal $1/p_k(y)$ is a nonnegative supermartingale. In fact the next observation has conditional law $P_1$ given $y$ versus $P_0$ without this conditioning. Its likelihood ratio is $p_{k+1}(y)/p_k(y)$. Under $P_1$ the mean reciprocal ratio is at most one. If $\tau$ is the first $k\le K$ with $p_k(y)\ge1/R$, then
$$
        \Pr_y[\tau\le K]\le 2\Pr_y[p_K(y)\ge 1/(2R)].              \tag{6}
$$
This follows by conditional Markov at the bounded first hit. Zero-prior symbols are omitted.

Let $L\ge 8$. Under $P_1$ the chance the likelihood ratio exceeds $L$ is at most $D_{\rm KL}(P_1\Vert P_0)$ in nats. Indeed integrate $\ln l-1+1/l$ for $l=dP_1/dP_0$. It is nonnegative, exceeds one for $l\ge8$, and its expectation is at most the divergence. The divergence is the conditional mean increment of $\ln p_k(y)$ under the fixed-$y$ experiment. Summing from a hit until the last step thus gives expected post-hit count at most $\ln R$, conditional on the history of the hit. There can be at most one additional jump **into** the first hit. This argument conditions on $y$ first and stops using unaltered posterior probabilities. It does not apply the entropy chain rule under a changed, unmarked observation law.

Choose $k$ uniformly from $0,\ldots,K-1$ and set $Z=(k,Z_k)$. For independent fresh names $b,c\sim q$, on their actual answers define
$$
    l_{bc}=\frac{\Pr[Y_b,Y_c\mid Z]}{\Pr[Y_b\mid Z]\Pr[Y_c\mid Z]}
$$
using the probabilities of the observed values. This includes $b=c$. Use the filter
$$
    E_b=[d_b=1,\ p_k(Y_b)\ge1/(tP^4)] .
$$
It drops at most $P^{-4}$ additional total correlation in (3), by counting symbols. Take $R=\lceil tP^4/L\rceil\ge1$. On $E_b$ and $l_{bc}>L$ the next observation of $c,Y_c$ takes the true symbol onto the $1/R$ list or it was already hit earlier. Summing (6) with the jump-count bound, averaging over $y,b$, and using (5) for the final lists of size $2R$ yields
$$
     \rho:=\Pr[E_b E_c=1,\ l_{bc}>L]
                 \lesssim_* \frac{s+t/L}{N^2}.                   \tag{7}
$$
This estimate is for the actual joint values under two **independent name draws**. It uses $1/K\lesssim_*1/N$, and is stronger in its range than using the entropy budget on every symbol whether or not it ever enters a short list.

## 4. Two different estimators for the same Gram matrix

Use [CONDITION Sections 3–4](CONDITION.md) with $Y_b$ as the symbol and set all local score vectors $g_{aib}$ to zero when $E_b=0$. This filter is computable from $Z,b,Y_b$. All vectors below refer to this filtering. The conditional normalization there gives vectors $v_{aib}$ of squared norm at most $2s$, a witness $u_a$ of norm at most one and the true scores as their inner products. The conditional product-law value of the mean squared inner product over paths is at most $4s$. On real pairs with $l_{bc}\le L$ the same mean is at most $4sL$, by change of measure before summing with nonnegative weights. On the remaining pairs, by (4) and (7) it is at most
$$
          4s^2\cdot O_*\!\left(\frac{1+(M/N)\rho+\sqrt{M\rho}}{N}\right).
                                                                    \tag{8}
$$
Here $O_*$ means the same polynomial losses as $\lesssim_*$. In a pair of duplicated names the product law still independently resamples the two values.

To spell out the variance accounting, use the two nonnegative parts of the **square** of the inner product on the two events. For columns $j$ omit the same indices in both parts when either weighted column second moment in [CONDITION (11)](CONDITION.md) exceeds its own threshold. Set
$$
 S_0=P^{30}(1+4sL),\qquad
 S_1=P^{30}\left(1+4s^2\mathbb E\sum_{bc}q_bP_b(c)
                           [E_b E_c=1,l_{bc}>L]\right).
$$
These are public constants. The expected fraction of omitted columns is at most $2P^{-30}$. If more than $N/P^{10}$ are omitted, declare failure and use zero matrices. Otherwise send the indices as part of the proof record. The row bound and column bound for the two summands of $D_{bc}=F_b^\top F_c$ give, for each fixed $X,Z$ and test vector $z$,
$$
       \mathbb E_{bc}\|D_{bc}^{(l)}z\|^2\le (H_0/N)S_l\|z\|^2,
       \quad l=0,1 .                                              \tag{9}
$$
For the first part the same calculation after averaging over either variable costs just $S_0\|z\|^2$, since masking entries by the event does not increase the nonnegative row weights. In (9) the split is by the event on the whole pair, so these two matrices sum to the original pair matrix after filtering and omissions. The *total* mean is still a positive Gram matrix.

* For $l=0$ use the ordinary two lists of $K$ new independent B names and answers. The mean-square variance coefficient is at most $S_0(2/K+H_0/(NK^2))$.
* For $l=1$ take $K$ independent **pairs conditional on the exceptional event at this fixed database and advice**, and multiply their empirical mean by its probability $\rho(X,Z)$ under $q\times q$. This needs only two records per pair and the event probability, not all the rejected trials. If $\rho(X,Z)=0$ take zero. For arbitrary laws, to keep a fixed bit budget give a dyadic upper bound $r'\in[\rho(X,Z),2\rho(X,Z)]$ and in each sample insert a null item with probability $1-\rho(X,Z)/r'$. The estimate remains unbiased. If $\rho(X,Z)<N^{-100}$ use $r'=N^{-100}$ rounded up dyadically with the same null convention. The bin index needs $O(\log(n+2))$ bits. This is sampling in a mathematical encoding of the database, not at the real client. The variance coefficient by (9) is at most $r'H_0 S_1/(NK)$.

For the last step publicly bound $\rho$ by $\rho_0=(s+t/L)/N^2$ times a sufficiently large fixed polynomial in $P$ as in (7). Include a failure flag and zero everything if $\rho(X,Z)>P^{12}\rho_0$. This loses probability at most $P^{-12}$ by Markov. Thus the sum of the two variance coefficients, when $M\gtrsim_*N^2$, is bounded up to polynomial factors by
$$
      \Delta\ \lesssim_*\ \frac{M}{N^3}
                      \left(S_0+N\rho_0 S_1\right).              \tag{10}
$$
The two estimates use independent fresh samples given $X,Z$. All filters, omissions and flags precede them. Their combined record has $O(KJ+(1+N/P^{10})n)$ bits. The use of ordinary pairs rather than an entire Cartesian square for the rare term is important.

## 5. Exponents

Suppose $M^6s^7t^3/N^{21}=\mathrm{negl}$. Put
$$
    r=M/N^2,\qquad b=t/N,\qquad
    Q=(rs/N)^{-1}.
$$
Then $r,b\gtrsim_*1$, and the assumption is $r^6s^7b^3/N^6=\mathrm{negl}$. It implies $1/Q=\mathrm{negl}$. To absorb all polynomial losses simultaneously, let $A=N^6/(r^6s^7b^3)$ and **take** $L=Q/\min(A^{1/20},Q^{1/2})$. Both $L$ and $Q/L$ are larger than every fixed polynomial in $P$. Write $w=Q/L$. The first term in (10) is at most $O_*(1/w)$. For the second we have
$$
 \rho_0\lesssim_* w r s b/N^2,\qquad
 M\rho_0/N^2\lesssim_* w r^2 s b/N^2
                  =w A^{-1/3}s^{-4/3}\cdot O_*(1).
$$
We can and do take the upper bound $\rho_0$ with $\sqrt{M\rho_0}\gtrsim_*1$. The linear term in (8) is dominated by the square-root term since $M\rho_0/N^2\ll1$. Consequently
$$
 \frac{M}{N^3}\,N\rho_0 S_1
 \lesssim_* \frac{w r^2 s b}{N^2}
          + \frac{w^{3/2} r^3 s^{7/2}b^{3/2}}{N^3}
   \le O_*(w A^{-1/3}+w^{3/2}A^{-1/2})
   =\mathrm{negl}.
$$

Thus $\Delta$ is negligible. As in [UNSAMPLED Sections 3–4](UNSAMPLED.md), for the total positive Gram matrix we have trace at most $2s$, a unit-ball witness, and expected correlation at least $\delta/4-o(\delta)$ after the flags and omissions. The surviving matrix can have a different set of columns for every database and advice, described in the record. The estimate has mean-square error at most $\Delta$ on every fixed unit vector given $X,Z$, and at most $N\Delta$ in squared Frobenius error. The regularized witness with threshold $\delta/16$ and projection onto left singular values of the estimate above $(\delta/16)^2$ therefore gives expected projection length $\Omega(\delta)$ of the normalized sign vector onto a subspace of expected dimension $O(s/\delta^2+N\Delta/\delta^4)=o(\delta^2 N)$. Here $s/N$ is negligible. The projection is known from $o(\delta^2N)$ bits, contradicting [UNSAMPLED (10) and the following exponential-moment inequality](UNSAMPLED.md).

This proves (1). Since $u\ge 2n-O_g(\log n)$ and $H\ge n-O_g(\log n)$, use
$$
  7(2u+h+H)=(6u+7h+3H)+8u+4H\ge41n-O_g(\log n)
$$
on the same tuple. The sum of these four widths never exceeds the worst real total. Thus (2) holds. All conditional measurements, marked symbols and records above are proofs by information cost. None are available to a server or a client in the given PIR.
