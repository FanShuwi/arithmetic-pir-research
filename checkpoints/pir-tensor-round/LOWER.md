# Nonlinear readout of quadratic measurements on bits

[ODD](ODD.md) covers mixed fixed moduli, [BINARY](BINARY.md) gives an additional condition for binary quadratics, and [CUBIC](CUBIC.md) starts the whole-field results. The common polynomial-map lemma is (5) below.

This is a one-round, two noncolluding server, information-theoretic lower bound. Both servers may depend on their own entire query, both may be changed simultaneously, and the decoder on an edge may be arbitrary. No time or uniformity assumption is needed.

**Model.** There are $N$ independent bits. Write them as signs $\sigma_j\in\{-1,1\}$ in a fixed odd prime field $\mathbb F_p$ (ordinary $0,1$ inputs are equivalent by affine change). Each response is determined by a list of $b_s$ degree-at-most-two polynomials in these variables, arbitrary and possibly dense, specified by that server's local query. Further processing of those values may be nonlinear. Set $b=b_L+b_R$. When the values themselves are returned, the downloads cost $b_s\log_2 p$ bits up to rounding, or $b_s\lceil\log_2 p\rceil$ by separate encodings. When only functions of them are sent, the following tradeoff is in the **number of measurements**, not necessarily the compressed bit length. Queries can be arbitrary bit strings of fixed widths $u_s$.

Assume single-server marginal distributions have pairwise total variation at most $\zeta_s$ (each server's entire query) and each target's average error under a uniform random database is at most $\epsilon$. Take any $\tau<1/2$ with $\Delta=1-\epsilon/\tau-\zeta_L-\zeta_R>0$, $\tau>0$, and write $\eta=1-2\tau$. In particular small statistical privacy error and small worst-database error suffice.

**Result.** Put $B=1+b+\log_2(1/\eta)$. There is $t=O_p(B)$ such that for **each** server, all integers $d\ge k\ge1$, and $L=\binom{t+2k}{2k}$,
$$
 \binom dk>2^{u_s} L\quad\Longrightarrow\quad
 \frac{\Delta N}{O_p(B)}\le k(2dk+1)L. \tag{4}
$$
For fixed positive $\Delta,\eta$ this forces $u_s=\Omega_p(\log^2 N)$ at $b=O(\log N)$ and $u_s=\Omega_p(\log^2 N/\log\log N)$ at $b=\log^{O(1)}N$. Constants can also depend on the fixed bounds. For $b$ fixed each upload is at least a positive power of $N$. In particular the raw-measurement total communication is $\Omega_p(\log^2 N/\log\log N)$ even with arbitrary joint decoding. These conclusions do not apply to unrestricted Boolean answer circuits.

The key issue is that a decoder of two lists of quadratic values need not be linear and the database is not uniform over $\mathbb F_p^N$. A whole-field derivative argument would miss both points.

## 1. A parametrized version of the curve argument

Here is the interpolation device we use, following [Ragavan v2, Lemmas 11.3–11.6](https://hexagonmath.org/pdf/2612.01006v2#page=117). For each target $i$ retain a subprobability distribution on its original tape edges. Its marginals are dominated by probability measures $\pi_L,\pi_R$ independent of $i$. Suppose the retained masses average at least $\delta$ over $i$. For each local name $q$ let a polynomial map $Z_q:K^t\to K^N$ of degree $\le D$ be fixed over a field $K$. Allow different maps on the two sides. On each retained edge $(q,q')$ for $i$, suppose
$$
                  e_i=Z_q(v)+Z_{q'}(v')
$$
for some parameters in $K$ which may depend on the entire edge. With $L_D=\binom{t+Dk}{Dk}$ it follows that
$$
 \binom dk>2^{u_s} L_D
 \quad\Longrightarrow\quad
                 \delta N\le k(2dk+1)L_D . \tag{5}
$$
The maps are auxiliary witnesses for this proof. They need not be outputs transmitted by the protocol.

**Proof.** Over $K(\xi_1,\ldots,\xi_N)$ with algebraically independent $\xi_i$, send $e_j$ linearly to $m(\xi_j)$, where $m(U)=(U^d,\ldots,U^{2d-1})$. Write $W_q$ for the resulting polynomial map. By the hypothesis on dimensions there is a nonzero homogeneous multilinear polynomial $P$ of degree $k$ vanishing identically on every $W_q(x)$ for the chosen role. Indeed each name contributes at most $L_D$ equations on the coefficients. Differentiate successively in the coordinates of one nonzero monomial. The last polynomial is a nonzero constant. On each retained edge evaluate along this chain, starting at the chosen endpoint and switching endpoints on each derivative. At some step a homogeneous polynomial $P_j$ gives zero at the old endpoint and $Q=\partial_\nu P_j$ gives nonzero at the new one.

Fix the step and new name $q'$. The coefficients of
$$
                   P_j(m(U)-W_{q'}(x))
$$
generate a field over $K$ of transcendence degree at most $(2dk+1)L_D$. After substituting the witnessed $v'$ from $K$, the polynomial vanishes at $\xi_i$, but its $U^{d+\nu-1}$ coefficient is $Q(-W_{q'}(v'))\ne0$ by homogeneity. Two factors from $m$ would have degree at least $2d$. Thus $\xi_i$ is algebraic over this coefficient field and at most $(2dk+1)L_D$ distinct targets can make this transition at that name. Sum with weights $\pi_s$ for the destination role, then over the $k$ steps. Marginal domination proves (5).

For clarity, the numerical consequences follow by taking $d=\lceil 2k\,2^{u_s/k} L_D^{1/k}\rceil$, using $\binom dk\ge(d/k)^k$. This gives
$$
 \log_2(\delta N)\le u_s/k +(1+1/k)\log_2 L_D+O(\log(k+2)).
$$
For $t=O(\log N)$ take $k=\lfloor c\log N\rfloor$ with $c$ sufficiently small, since $\log L_D\le Dk\log_2(e(1+t/(Dk)))$. For polylogarithmic $t$ use $k=\lfloor c\log N/\log\log N\rfloor$. For constant $t$ use $k=u_s+1$ and $L_D=\binom{t+Dk}t$ to obtain $\delta N\le (u_s+2)^{O_D(t+1)}$. These computations use fixed $D$.

## 2. Find one biased linear combination on each good edge

Take $\pi_s$ to be the query marginal for one fixed reference index. For each $i$ trim its tape distribution in the first marginal by retaining at each name the ratio of its common mass with $\pi_L$ to its original mass (ignore zero masses). Do the same in the second marginal, using its original ratio. The product of the two retention factors loses at most $\zeta_L+\zeta_R$. Discard tapes with average error above $\tau$, losing at most $\epsilon/\tau$ of original mass. Thus at least $\Delta$ survives and both marginals are dominated. We work with subprobabilities throughout. No conditional privacy is assumed.

Fix such a tape and combine both lists as $P(\sigma)\in\mathbb F_p^b$. Turn the decoded bit into a sign $f(P(\sigma))$, with arbitrary sign values off the range. Then $\mathbb E\sigma_i f(P(\sigma))\ge\eta$. Fourier expansion of $f$ on $\mathbb F_p^b$, Parseval and Cauchy–Schwarz give a $\lambda\in\mathbb F_p^b$ such that with $\chi(x)=\exp(2\pi\mathrm i x/p)$,
$$
 \beta=\left|\mathbb E_\sigma \sigma_i\chi(\lambda\cdot P(\sigma))\right|
       \ge\eta p^{-b/2}.
$$
Independently reduce every measurement on signs to its squarefree form (squares equal one). Write
$$
       \lambda\cdot P(\sigma)=c+\ell^\top\sigma+\tfrac12\sigma^\top A\sigma
$$
with $A$ symmetric of diagonal zero. The data $\ell,A$ are sums of the corresponding local objects, linear in the local parts of $\lambda$.

## 3. A small disjoint minor and a sparse frequency

Let $r$ be the largest order of an invertible $A_{R,C}$ with $R\cap C=\varnothing$. For fixed outside signs the phase with the factor $\sigma_i$ has the form $f_R(x)f_C(y)\chi(x^\top A_{R,C} y)$ with unit-modulus factors. Cauchy–Schwarz in $y$ and then in the pair $x,x'$ gives
$$
 \beta^4\le
 \mathbb E_{x,x'}\prod_{j\in C}
       \cos^2(2\pi((x-x')^\top A_{R,C})_j/p)
 \le ((1+\rho^2)/2)^r,\qquad \rho=\cos(\pi/p)<1.
$$
Indeed for fixed $x'$ simultaneous zero in any $j$-subset of these coordinates has probability at most $2^{-j}$, by fixing all but $j$ input pivots. Bound each factor by $\rho^2+(1-\rho^2)[\mathrm{zero}]$ and expand. The estimate is uniform in outside signs. Consequently $r=O_p(B)$.

Complete the diagonal so the resulting symmetric matrix $M$ has rank at most $5r$. For distinct $j,k$ outside $R\cup C$, maximality implies
$$
 A_{jk}=A_{j,C} A_{R,C}^{-1} A_{R,k}
$$
by adjoining that row and column. Use the right side also for the outside diagonal to obtain rank $\le r$ on the outside block. Adding the remaining $2r$ rows and columns costs at most $4r$. For $r=0$ take $M=0$. A diagonal change affects only $c$ on the sign cube.

If $e_i$ belongs to the span of the columns of $M$ other than $i$, set $v=e_i$, $a=0$ and use at most $5r$ of those columns. This case needs no Fourier expansion of the completed phase. It matters even for the two-by-two exchange matrix, whose first column is indispensable for its image but whose second column alone is $e_1$.

In the remaining case set $a=1$. We may then arrange that the columns of $M$ **other than column $i$** span its image. If $e_i$ is outside the image this already holds, by a radical vector with nonzero $i$-th coordinate. If $e_i$ is inside but outside the span of the other columns, take $w$ with $Mw=e_i$, so $w_i\ne0$. Subtract $e_i e_i^\top/w_i$ from $M$. This makes $w$ a radical vector and expresses the new $i$-th column through the unchanged others. Rank has not increased.

In this remaining case the function $\chi(\tfrac12 x^\top M x)$ on **all** of $\mathbb F_p^N$ is constant on cosets of the radical. Its Fourier support lies in $\operatorname{im}M$, and its Fourier $\ell^1$ norm is at most $p^{\operatorname{rank}(M)/2}$. Evaluating that expansion on the sign cube shows that some $v\in\ell+\operatorname{im}M$ has $v_i\ne0$ and
$$
       \beta \le p^{\operatorname{rank}(M)/2}\rho^{|\operatorname{supp}v|-1}.
$$
Indeed the $i$-th expectation with an extra sign is zero if $v_i=0$, and the other nonzero factors have magnitude at most $\rho$. Thus $|\operatorname{supp}v|\le O_p(B)$. In either case the shift $v-a\ell$ uses only a basis of at most $5r$ columns excluding $i$.

## 4. A common random projection for both endpoints

Fix these witnesses on every surviving tape. Associate to each one a set of at most $M_0=O_p(B)$ indices excluding $i$ by combining the chosen basis indices and $\operatorname{supp}v\setminus\{i\}$. Include each coordinate independently in $J$ with probability $1/(M_0+1)$, taking $M_0\ge1$. The chance that $i\in J$ and all listed indices lie outside $J$ is at least $1/(4(M_0+1))$. On this event
$$
      v_i e_i|_J\in a\ell|_J+\operatorname{im} A_{J,J^c}.
$$
The diagonal correction is gone. For a fixed edge the off-block has rank at most $5r$. Take $m=5r_{\max}+2$ common independent uniform probes $H_1,\ldots,H_m\in\mathbb F_p^N$, where $r_{\max}=O_p(B)$ bounds all surviving ranks. With probability at least $1-p^{-2}$ their $J^c$ parts map onto this image. A union bound over nonzero dual vectors proves it.

Averaging fixes **one** $J,H$ retaining mass at least $\delta=\Delta/(8(M_0+1))$ on average over the original $N$ targets. The new measures are still dominated. Embed $J$-rows by zeros elsewhere. At one name $q$ use
$$
  Z_q(\lambda_q,\theta_0,\ldots,\theta_m)
  =\theta_0\ell_q(\lambda_q)|_J+
    A_q(\lambda_q)_{J,J^c}\left(\sum_{j=1}^m\theta_j H_j|_{J^c}\right).
$$
This has degree at most two in $O_p(B)$ parameters. Combining the two maps with the same $\theta$ and the respective parts of $\lambda$ gives the unit row, absorbing $v_i^{-1}$ into the parameters. Applying (5) proves (4). This is a restriction of proof certificates on the original supports. Servers need not know any of the selected parameters or make any extra measurements.

See [CUBIC](CUBIC.md) for a different whole-field variant and the obstruction to a direct use of this calculation in characteristic two.
