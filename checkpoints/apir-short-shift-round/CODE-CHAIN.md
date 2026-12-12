# Scalar shifts using a linear code with block distance

This is a separate, many-server theorem. It does not improve the number of physical servers in the two-server protocol. We use [Ragavan v2 §7.3](https://hexagonmath.org/pdf/2612.01006v2#page=70) for the idea of omitting a set of positions, interpolating the remaining mask products and then summing over the omitted sets. We replace the family of binary matrices with **one** distance code applied to a product in an auxiliary binary field. Multiple bits of one code symbol can be tested at once. This also works with just one bit per symbol, and improves the server coefficient in that case.

All logs are binary. In the model below the last server has a scalar answer, and each of the preceding servers sees just earlier independent masks and a pure translate of a fresh mask. Every answer is added in characteristic two. The size of the common database is $N$ records, $n=\lceil\log N\rceil$, $a=\lceil\log(n+2)\rceil$.

## 1. Local degree step

Let $1\le h\le w$ and $b\ge1$ be integers, and put $L=b(h-1)+1$, $m=w-h+1$. Suppose there is an $\mathbb F_2$-linear code
$$
 E:\mathbb F_2^L\ \longrightarrow\ (\mathbb F_2^b)^m
$$
whose every nonzero message has at least $h$ nonzero blocks. We will reduce the Boolean degree bound from $w$ to $w-h$ with directions of degree at most $b+1$.

For every $w-h<t\le w$, put $h'=t-(w-h)$, so $1\le h'\le h$ and $t-h'+1=m$. Use $t$ local point variables $x_i$. The mask has coordinates indexed by all nonempty $J\subseteq[t]$ of size at most $b+1$, and the translation at $x$ adds $\delta_J(x)=x^J$. For a polynomial $P(x)=\sum_J p_Jx^J$ on this list let $Y[P]=\sum_J p_J Y_J$. We prove that a Boolean function $A_t$ of the mask alone satisfies
$$
                 \deg_x\big(A_t(Y+\delta(x))+x^{[t]}\big)\le w-h
                 \quad\text{for every }Y.                         \tag{1}
$$

**Code test.** Take an omitted set $S\subseteq[t]$ of size $c<h'$ and put $R=[t]\setminus S$. Thus $|R|\ge m$. Embed $\mathbb F_2^c$ linearly and injectively in $K=\mathbb F_{2^L}$ by a map $\iota_S$. This is possible since $c\le h-1\le L$. Assign the $m$ code positions to the first $m$ members of $R$, using zero blocks on any further positions. The resulting coordinate maps are $E_q$ for $q\in R$. For $v\in K$ write
$$
  D_q(v,x_S)=E_q\left(v\,\iota_S(\mathbf 1+x_S)\right),\qquad
  G_q(v,x_S)=\prod_{\ell=1}^b(1+D_q(v,x_S)_\ell).
$$
Here $K$ has a fixed binary basis. Every entry of $D_q$ is linear in the bits of $v$ and affine in $x_S$ separately. The Boolean zero test $G_q$ therefore has degree at most $b$ in each group separately. In particular
$$
                 \psi_q(v,Y)=Y[x_qG_q(v,x_S)]
$$
is available using the given coordinates and has degree at most $b$ in $v$. To see this, multilinearize $x_qG_q$ in $x$ and take its coefficients, a binary linear operation. This polynomial uses only nonempty keys as $q\notin S$. At $v=0$ it gives $\psi_q(0,Y)=Y_{\{q\}}$.

**Interpolation.** If $v\ne0$ and $x_S\ne\mathbf1$, the message fed to $E$ is nonzero. Hence at least $h$ positions have $G_q=0$. If $x_S=\mathbf1$, every $G_q=1$. Consequently for any $J\subseteq R$ with $|J|<h'$ and any $v\ne0$,
$$
             \prod_{q\in R\setminus J}x_qG_q(v,x_S)=x^{[t]\setminus J}.
                                                                    \tag{2}
$$
The same conclusion holds for $S=\varnothing$. Now form
$$
          A_{t,S}(Y)=\sum_{v\in K\setminus\{0\}}\prod_{q\in R}\psi_q(v,Y).
$$
In the shifted product choose the original mask term on $J$ and the point term on $R\setminus J$. For $|J|\ge h'$ the point dependence omits $J$ and has degree at most $t-h'=w-h$. For $|J|<h'$ use (2). The product of the $|J|$ original mask terms is of degree at most $b|J|<L$ in $v$. Summed over all $2^L$ vectors it is zero, since each monomial misses a bit. The sum over $v\ne0$ therefore equals its value at zero, even for $J=\varnothing$. This proves the following congruence modulo point degree at most $w-h$,
$$
 A_{t,S}(Y+\delta(x))\equiv
       \sum_{\substack{J\subseteq R\\|J|<h'}} x^{[t]\setminus J}
                                   \prod_{q\in J}Y_{\{q\}} .        \tag{3}
$$

**Eliminating the residual terms.** Put
$$
       A_t=\sum_{\substack{T\subseteq[t]\\ |T|<h'}}\ \sum_{S\subseteq T} A_{t,S}.
$$
For a fixed $J$ in (3), the number of $S\subseteq T$ disjoint from $J$ is $2^{|T\setminus J|}$. Its parity is one just when $T\subseteq J$. Since $|J|<h'$, the remaining sum counts every subset of $J$ once and has parity $[J=\varnothing]$. This gives (1).

The auxiliary field $K$ is used locally in specifying a binary function. No element of $K$ has to be transmitted. The omitted set and the interpolation value are enumerated by the server, not received from the client. The mask consists of the common monomial coordinates. This distinction is important when $L$ is large.

## 2. Exact protocol and four kinds of costs

Use raw labels $x\in\mathbb F_2^n$ and pad the database with zeros. Initially $g_0(x)=X_x$ has Boolean degree at most $n$. For each step $j$ we know a cap $w_j$ and choose $h_j,b_j,E_j$ as in §1. With
$$
 u_j=\sum_{i=1}^{\min(b_j+1,n)}\binom ni
$$
use one common fresh $u_j$-bit mask $y_j$ for **all** monomials at that step. Its direction comprises all $x^J$ on the indicated nonempty index sets. For an input
$g_{j-1}=\sum_T c_T x^T$ let $A_{g_{j-1}}$ be the sum of $c_T A_{|T|}$ over terms above the new cap. Identify the local positions with $T$ in increasing order. Coefficients and the database may belong to any public $\mathbb F_{2^e}$, with a binary $A_t$ embedded in this field. Define
$$
          g_j(x)=g_{j-1}(x)+A_{g_{j-1}}(y_j+\delta_j(x)).
$$
Equation (1) gives $\deg g_j\le w_j-h_j=w_{j+1}$. If $w_j\le b_j+1$, one can go directly to zero by replacing every nonconstant monomial by the corresponding shifted mask coordinate. Unit steps with $h_j=1$ are also always possible. Continue to degree zero in $r$ steps.

The client samples all raw bits independently. Site $j$, $1\le j\le r$, receives $(y_1,\ldots,y_{j-1},y_j+\delta_j(x))$ and returns $A_{g_{j-1}}$ at that last argument. All earlier residual functions can be computed using the earlier masks and the database, on dummy variables, with no knowledge of the client's label. The last site receives $(y_1,\ldots,y_r)$ and returns the constant $g_r$. Adding the $r+1$ scalars telescopes to $X_x$ for every seed. Each site's entire received vector is uniformly distributed for every target. At fixed database the local computations and reply are deterministic functions of that vector, and the message schedule is fixed. Correctness error is zero and each full-view TV is zero. This is one simultaneous round with $r+1$ noncolluding replicated servers and no shared randomness.

Let $U_j=\sum_{\ell\le j}u_\ell$ for $1\le j\le r$, and $U_{r+1}=U_r$. The actual charged message at site $j$ is $U_j$ upload bits and one $e$-bit record as download. Thus
$$
 C_{\rm bit}=\sum_{j=1}^r(r-j+2)u_j+(r+1)e,\qquad
 C_{\rm native}=\sum_{j=1}^{r+1}\lceil U_j/e\rceil+(r+1).
$$
The second quantity is in $e$-bit words with per-message padding, or $e C_{\rm native}$ bits. For a fixed $b_j=b$ and the filled lists $u_j=u$ these become
$$
 C_{\rm bit}=\frac{r(r+3)}{2}\,u+(r+1)e,\qquad
 C_{\rm native}=\sum_{j=1}^r\lceil ju/e\rceil+\lceil ru/e\rceil+r+1 .
$$
In particular the initial mask is charged $r+1$ times. An implementation using smaller lists on some final steps uses the first formulas. Time is unrestricted here. One can enumerate codes or their generator matrices, use polynomial arithmetic in the finite fields, and tabulate all required Boolean functions.

## 3. Codes and server counts

The following sufficient condition needs no asymptotic coding theorem:
$$
 (2^L-1)\sum_{i=0}^{h-1}\binom mi (2^b-1)^i < 2^{bm}.               \tag{4}
$$
Indeed a binary linear map with independent uniform entries maps each fixed nonzero message to a uniform $bm$-bit vector. The left side divided by the right side bounds the chance of even one message of weight less than $h$ by a union bound. The map can be fixed before any queries. The protocol has no randomized construction failure.

To make the coefficient explicit, let $y>2$ be a constant such that
$$
       b(y-1)>y\log y-(y-1)\log(y-1)+\log(2^b-1).                  \tag{5}
$$
Use $h=\lfloor w/(1+y)\rfloor$. For large $w$, $m/h\to y$ and $L/h\to b$. The volume sum in (4) is at most
$2^{m H_2((h-1)/m)}(2^b-1)^{h-1}$, where $H_2$ is binary entropy. This follows by summing the binomial distribution of parameter $(h-1)/m\le1/2$ and bounding every summand's probability per subset below by that of a subset of size $h-1$. Hence (5) implies (4) for sufficiently large $w$. At smaller widths use unit steps. Integer rounding in the reduction adds at most 1 per step, so after $j$ steps the cap is at most $(y/(1+y))^j n+O_y(1)$. Therefore
$$
       r\le\frac{a}{\log_2(1+1/y)}+O_{b,y}(1).
$$
For fixed $b,y$, both $e=1$ and $e=\lceil\sqrt n\rceil$ have
$C_{\rm bit}, e C_{\rm native}=O_{b,y}(n^{b+1}a^2)$. The following safe rational choices are checked by integer arithmetic in [chain.py](chain.py).

| $b$ | $y$ | upper coefficient of $a$ in the shift count, rounded up | filled upload order |
|---:|---:|---:|---:|
| 1 | 4.404 | 3.388 | $O(n^2a^2)$ |
| 2 | 3.236 | 2.575 | $O(n^3a^2)$ |
| 4 | 2.602 | 2.132 | $O(n^5a^2)$ |
| 8 | 2.282 | 1.908 | $O(n^9a^2)$ |

The first line uses quadratic and singleton directions. For comparison, [Ragavan v2, Lemma 7.16](https://hexagonmath.org/pdf/2612.01006v2#page=72) uses $\lceil\log_{8/7} n\rceil+6$ or fewer shifts, with leading upper coefficient about $5.191$. The mechanism here bounds the number of codeword tests using the $L$-bit field product. For every fixed $\eta>0$, take $y>2$ sufficiently close to 2 and then fixed $b$ sufficiently large. Equation (5) holds because its left side minus $\log(2^b-1)$ grows at least as $b(y-2)$. Thus with polynomial communication in $n$ one gets
$$
             r\le (1/\log_2(3/2)+\eta)a+O_\eta(1).
$$
This is about $1.710a$ in the limit over fixed choices. The exponent on $n$ depends on $\eta$. These are explicit upper bounds on the server count for this class of chains, with no claim that they are optimal. [TRANSLATIONS §3](TRANSLATIONS.md) requires at least $a-\log_2 a-O(1)$ pure binary shifts for a polynomial bit budget. The two estimates apply to the same pure-shift scalar architecture. The permutation inside each Work segment has another form. In particular the server-count lower bound here is consistent with that result.
