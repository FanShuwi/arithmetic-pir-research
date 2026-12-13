# Applying correlation rounding to a weighted two-step query

The definitions and public trimming follow [UNSAMPLED §1–2](UNSAMPLED.md). Here both replies are arbitrary. Let $C$ be the worst cost on one execution and $n=\log_2 N$. Use simultaneous requests with no database-dependent setup at the user, no interserver communication and no timing channel. Independent client randomness, possibly correlated server tapes, arbitrary computation, arbitrary storage and variable message lengths are allowed. Let $g=1-2\epsilon-\zeta_A-\zeta_B$ have a positive constant lower bound, with the same uniform average error and fixed-database complete-view TV as there. All costs are classical bits.

One obtains
$$
              C\ \ge\ \tfrac{23}{4}\log_2 N-O_g(\log\log N).       \tag{1}
$$
For fixed widths let $u$ be the shorter upload and $h$ the shorter download, on either side. The stronger assertion when $C=O(\log N)$ is
$$
       u\ge 2n-O_g(\log n),\qquad
       u+\tfrac43 h\ge 3n-O_g(\log n).                              \tag{2}
$$
For example reducing one answer from $n$ to $n/2$ now forces **both** uploads up to $(7/3)n-O_g(\log n)$. The earlier crossing test only forced $2n-O_g(\log n)$ in this example. When charging equal widths one already has [Lee's leading constant 6](https://opencryptology.org/2026/1959.pdf). This proof uses Lee for the larger answer. It does not assert an improvement on that symmetric bound.

## Parameters and records

It is enough for (1) to consider $C\le 8n$. When lengths vary, take a tuple with significant signed contribution as in [UNSAMPLED §5](UNSAMPLED.md), using one sentinel for each wrong reply length. The marginal bounds used below are for unconditioned public query weights, with unwanted names having zero edge weight. Work from now on with that tuple or the given fixed widths. The names on the two sides have counts at most $M_A,M_B$, respectively, with $M=\min(M_A,M_B)\le 2^u$. Take A to have the shorter answer, with alphabet size $s\le 2^h+1$. Write $J=O(1+C)$ for a bound on the bits needed to specify a name with its reply or a dummy outcome. The probability laws $p,q$ and the names are public. After fixing server tapes, removing marginal excess and choosing the tuple, the signed contribution on a uniform database is at least $\delta\ge g/(1+C)^4$. After light-name and low-correlation trimming it remains at least $\delta/2$.

Throughout this proof $A_1\lesssim_* A_2$ means a loss at most a fixed power of $2+n+J+1/\delta$. All powers in this notation are independent of alphabet sizes. In particular
$$
 M\gtrsim_* N^2,\quad
 \nu_i(a,b)\le D p_a q_b,\quad D=8M/\delta,\quad
 \sum_i\nu_i(a,b)\le T\min(p_a,q_b),\quad T\lesssim_*1.             \tag{3}
$$
The first inequality was proved by the two-sided estimate in [UNSAMPLED §1](UNSAMPLED.md). Each $\nu_i$ has marginals dominated by $p,q$. Every retained triple has
$$
    \mathbb E_X x_i f_{iab}(\alpha_a(X),\beta_b(X))\ge\delta/4,
         \quad |f_{iab}|\le1,\qquad x_i=(-1)^{X_i}.                 \tag{4}
$$
In (2) the only remaining bound to show is
$$
                            M s^{4/3}\gtrsim_* N^3.                 \tag{5}
$$
Suppose otherwise along a sequence where $M s^{4/3}/N^3$ is smaller than any fixed negative power of $2+n+J+1/\delta$. This suffices by taking a subsequence of any putative violation of all constant powers. Write $\mathrm{negl}$ for a quantity with this faster-than-polynomial decay in $n$. Thus $M\le N^3$, $s\lesssim_* N^{3/4}$ and any fixed polynomial in $n$ times $\mathrm{negl}$ still tends to zero. We will encode information about $X$ with $o(\delta^2 N)$ classical bits, for use only in the proof.

## 1. Every rectangle of request names

Let $z_a,w_b\in[0,1]$, $\alpha=\sum_a p_a z_a$, $\beta=\sum_b q_b w_b$. These are arbitrary numbers independent of the current draw of the database. Then
$$
 \sum_i r_i\ \lesssim_*\ \alpha+\beta+
               \sqrt{M\alpha\beta\min(\alpha,\beta)},\qquad
             r_i=\sum_{ab}z_a w_b\nu_i(a,b).                       \tag{6}
$$
Indeed $r_i\le\min(\alpha,\beta)$. For those with $r_i\ge r>0$, sample A and B independently from $p_a z_a/\alpha$ and $q_b w_b/\beta$. Store $k$ names and replies on each side. Form the mean on all $k^2$ pairs of
$$
       \frac{\alpha\beta\,\nu_i(a,b)}{p_aq_b r_i}
                      f_{iab}(\alpha_a(X),\beta_b(X)).
$$
The expectation at fixed $X$ is in $[-1,1]$ and has correlation at least $\delta/4$ with $x_i$ by (4). Its estimator has variance at most
$$
                 \frac{D\alpha\beta}{r k^2}
                       +\frac{\alpha+\beta}{r k}.
$$
The single-pair second moment uses (3) and that the mean weight equals one. Fixing the first or the second sample leaves conditional mean weight at most $\alpha/r_i$ or $\beta/r_i$ respectively, and its average is one. Overlap of just one sample costs that bound. Choose $k$ of order $\delta^{-2}((\alpha+\beta)/r+\sqrt{D\alpha\beta/r})$ with a large absolute prefactor and clip estimates to $[-1,1]$. The correlation on each retained target is at least $\delta/8$. The entropy bound for a $2kJ$-bit record yields
$$
        |\{i:r_i\ge r\}|\lesssim_*
          \frac{\alpha+\beta}r+\sqrt{\frac{M\alpha\beta}r}.
$$
Sum on dyadic scales down to $\min(\alpha,\beta)/N$ and charge at most $\min(\alpha,\beta)$ below that to obtain (6). Zero masses are immediate. No condition on privacy restricted to these rectangles has been imposed.

## 2. Weight of pairs through an unsampled name

For a name $b$ of positive probability let
$$
  \rho_b(a)=\sum_i \frac{\nu_i(a,b)}{Nq_b p_a},\qquad
  P_b(c)=\sum_{a,j}\rho_b(a)\frac{\nu_j(a,c)}N .
$$
Treat unused entries as zero. Thus $\sum_a p_a\rho_b(a)\le1$ and $0\le \rho_b(a)\le B=TD/N$, by (3) and the at most $T$ distinct targets per pair from trimming. The latter fact, not just an upper bound on the total pair weight, is used here. The subprobability $P_b$ follows a length-two path through A. For any subset $E$ of B of mass $\beta=q(E)$, insert $z_a=\rho_b(a)/B$ and $w_c=\mathbf 1_E(c)$ in (6). Using $\alpha\le1/B$ gives
$$
                 P_b(E)\lesssim_*
             \frac{1+B\beta+\sqrt{M\beta}}{N}.                      \tag{7}
$$
The square root uses the **smaller** of the two masses in (6), bounded above by $\alpha$. A density estimate just for square boxes does not suffice for (7).

Let $K=\lfloor N/(2+n+J+1/\delta)^{12}\rfloor$. Take as advice $Z$ a list of $k<K$ independent B names sampled from $q$ with their replies. The integer $k$ can be chosen publicly so that
$$
       \sum_{b,c} q_b q_c I(\beta_b;\beta_c\mid Z)\le J/K.           \tag{8}
$$
This follows by telescoping the average residual entropy of a fresh independent B probe over $K$ sampled names. More precisely, average $H(\beta_b\mid Z)$ over $b\sim q$ and each additional independent name decreases that average by the left side of (8). This is the pair case of [correlation rounding](https://arxiv.org/pdf/1808.07226#page=8), here with replacement and nonuniform weights. Advice and conditionals do not change the PIR queries.

Apply (7) to the level sets of the numbers $I_{bc}=I(\beta_b;\beta_c\mid Z)$, which lie in $[0,J]$. Integrate and average over $q_b$. Cauchy–Schwarz bounds the square-root term and yields
$$
 \sum_{b,c} q_b P_b(c) I_{bc}
 \lesssim_* \frac{J+BJ/K+\sqrt{MJ^2/K}}N
 \ \lesssim_*\ \sqrt{\frac{M}{N^3}}.                              \tag{9}
$$
The last step uses $N^2\lesssim_* M\le N^3$, $B\lesssim_* M/N$, and $N/K\lesssim_* 1$.

## 3. Changing the metric using only the advice

For $p_a>0$ let $\lambda_{aib}=\nu_i(a,b)/(Np_a)$, a subprobability on $(i,b)$ for each $a$. Put
$$
 g_{aib}(X)=\big(f_{iab}(t,\beta_b(X))\big)_{t\in[s]},\quad
 R_a(X)=\sum_{ib}\lambda_{aib}g_{aib}(X)g_{aib}(X)^\top,\quad
 D_a=(I+\mathbb E[R_a(X)\mid Z])^{-1/2}.
$$
The rescaling $D_a$ is known from the advice. It is never computed by either server. Use
$$
 v_{iab}=\sqrt 2 D_a g_{aib},\qquad
 u_a= D_a^{-1}e_{\alpha_a(X)}/\sqrt2.
$$
The diagonals of $R_a$ are at most one, hence $\|u_a\|\le1$. Every $v_{iab}$ has norm at most $\sqrt{2s}$ and $u_a^\top v_{iab}$ is exactly the original score. Define
$$
  W(X,Z)=\sum_a p_a\!\!\sum_{ib,jc}\lambda_{aib}\lambda_{ajc}
                   \langle v_{aib},v_{ajc}\rangle^2 .
$$
Then
$$
                  \mathbb E W\lesssim_*
                  s+s^2\sqrt{M/N^3}.                               \tag{10}
$$
To see this, condition on the advice. For each fixed pair use the product of the two conditional marginal laws of $\beta_b,\beta_c$ first, meaning independent draws even if $b=c$. Averaging over the two indices at $a$ gives
$4\operatorname{tr}[(D_a\mathbb E[R_a\mid Z]D_a)^2]\le4s$.
For a random function value $0\le V\le 4s^2$ and laws $\mu,\pi$ of the argument,
$$
     \mathbb E_\mu V
       \le (e-1)\mathbb E_\pi V+4s^2 D_{\rm KL}(\mu\Vert\pi)
$$
with divergence in nats. Use Jensen on the likelihood ratio to bound
$\mathbb E_\mu(V/(4s^2))$ by the divergence plus the log moment generating function under $\pi$, and $e^v\le1+(e-1)v$ on $[0,1]$. The joint conditional answer distribution versus the product charges $\ln(2) I_{bc}$ after averaging the advice. The weights summed over $a,i,j$ are exactly $q_bP_b(c)$, so (9) gives (10).

## 4. Trimming target coordinates in the analysis

For fixed $X,Z$, write $W=N^{-1}\sum_j W_j$ by holding the second target $j$ fixed in its definition (so $W_j$ includes a factor $N$). Put
$$
  S=(2+n+J+1/\delta)^{24}\!\left(1+\mathbb E W\right).
$$
Omit every column $j$ for which $W_j>S$ from the Gram estimator. The set omitted can depend on the database. If it has more than $r=\lfloor N/(2+n+J+1/\delta)^{10}\rfloor$ entries send one failure flag for the record and use the zero projector. This happens with probability $O((2+n+J+1/\delta)^{-14})$. Otherwise send a list of the omitted indices, with fixed-length padding. Together with the advice and two fresh independent lists of $K$ B samples, this uses $o(\delta^2 N)$ bits. The expected omitted fraction before the failure test is at most $(2+n+J+1/\delta)^{-24}$. This auxiliary record is only a counting argument and may depend on the whole database.

Use the definitions of $F_b,F,G$ in [UNSAMPLED §2](UNSAMPLED.md) with these new $v_{iab}$, putting zero in the omitted columns. Write $u=\oplus_a\sqrt{p_a}u_a$ in the following matrix formulas only. On failure take all matrices to be zero. The vector $t=F^\top u$ still has norm at most one, and for $x=(x_i)/\sqrt N$,
$$
 \mathbb E_{X,Z}\langle x,t\rangle\ge\delta/2-o(\delta),\qquad
     \operatorname{tr}G\le2s .
$$
Each omitted column costs at most $1/N$ in the inner product. All the omissions and the advice are fixed before the new independent samples are drawn.

For fixed $X,Z$ take $b,c$ independently from $q$. Define
$$
  w_{aij}(b,c)=\frac{\nu_i(a,b)\nu_j(a,c)}{p_a q_b q_c}
$$
on retained columns and zero otherwise. For $D_{bc}=F_b^\top F_c$ we have
$$
   D_{bc}(i,j)=\frac1N\sum_a w_{aij}(b,c)\langle v_{aib},v_{ajc}\rangle,
 \qquad
   \frac1N\mathbb E_{bc}\sum_{ai} w_{aij}(b,c)
                \langle v_{aib},v_{ajc}\rangle^2\le S .             \tag{11}
$$
The second formula is exactly the definition of $W_j$ before omissions for a surviving column. As in [UNSAMPLED §3](UNSAMPLED.md), each row has $\sum_{aj}w_{aij}\le TD$. After averaging over either $b$ or $c$, each row has weight at most $N$. For every vector $y$ fixed before the new samples, apply Cauchy–Schwarz to each row with these **nonnegative weights** and then use (11):
$$
 \mathbb E\|D_{bc}y\|^2\le (TD/N)S\|y\|^2,\qquad
 \mathbb E\|(\mathbb E[D_{bc}\mid b])y\|^2\le S\|y\|^2 ,
$$
and the second bound holds also conditional on $c$. For the conditional means the averaging variable is included in the weighted row Cauchy–Schwarz. Thus for the average $\widehat G$ over the two new lists, both variance estimates (9) of [UNSAMPLED](UNSAMPLED.md) hold with
$$
         \Delta=S\left(\frac2K+\frac{TD}{NK^2}\right)
             \ \lesssim_*\
     \frac{M}{N^3}\left(s+s^2\sqrt{M/N^3}\right)
           =\mathrm{negl}.                                         \tag{12}
$$
Here the $1/K$ term is covered by the already proved $M\gtrsim_* N^2$. For the last equality use the contradiction hypothesis in (5). In particular the second term ignoring polynomial losses equals $(Ms^{4/3}/N^3)^{3/2}$. This uses a mean-square estimate on a witness vector, not the product of the vector's norm with the Frobenius-norm error.

Apply [UNSAMPLED §4](UNSAMPLED.md) with $\tau=\delta/8$ and threshold $\delta^2/128$. Conditional on $X,Z$ the regularized witness is fixed, the advice determines $D_a$, and the two lists determine the Gram estimate using only the recorded omission set. Its large left singular space gives a projector $P$ satisfying
$$
     \mathbb E\|Px\|\ge 3\delta/8-o(\delta),\qquad
     \mathbb E\operatorname{rank} P=O(s/\delta^2+N\Delta/\delta^4)
                            =o(\delta^2 N).
$$
But a projector determined by a record of $o(\delta^2N)$ bits with this expected rank has $\mathbb E\|Px\|^2=o(\delta^2)$ by the exponential moment bound there. This proves (5).

Combining (2) with $\max(V_A,V_B)\ge n-O_g(\log n)$ from the same tuple gives
$$
 C\ge 5n+h+2(n-\tfrac43h)_+-O_g(\log n).
$$
The minimum over $h$ occurs at $3n/4$, proving (1). There is no charge for names on an impossible execution. The public thinning, rectangle samples, conditioning, and coordinate omissions are **only inside the lower-bound proof**. They impose neither a sampling method nor a linear reply condition on a real client or either server.

## Limitation of this estimate

At $M=N^2$ up to logarithmic factors, (8) gives average mutual information of order at most $1/N$ up to those factors. The square root in (7) may charge $N^{-1/2}$ after weighting by the two-step law. This gives the $s^2/\sqrt N$ term in (10). To reach the leading constant six merely sharpening (10) to $s$ up to logarithmic losses would suffice. A global correlation-rounding guarantee for independent names alone gives no such statement. A witness against such a sharpening would have to obey (6) on unbalanced rectangles as well as on the whole graph.
