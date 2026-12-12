# Local residues, periodic errors and a common lift

Put $n=\lceil\log_2 N\rceil$ and $a=\lceil\log_2(n+2)\rceil$. All logs in bounds are binary. This note changes the correlation step of [BPP, Lemma 5 and Proposition 16](https://arxiv.org/html/2612.15483v1#S4) and [Wang, sections 2–3](https://hexagonmath.org/2612.01306v1). It is used in [the protocol](PROTOCOL.md).

**Claim.** Let $m_0=\lceil n / 2^{\lceil\log_2 a^2\rceil}\rceil$ and $L=6m_0$. For all sufficiently large $n$, each $t_*\le t\le m_0$ has parameters $s\le t$, $d\ge1$, $d+1\ge t/8192$ and an integral linear form $z(q)=\sum_{i=1}^s\theta_i(-1)^{q_i}$. For every $2d\le D\le L$ there are signed weights $\mu_D$ on the Boolean $s$-cube with
$$
\sum_q\mu_D(q)z(q)^D=1,\qquad
\sum_q\mu_D(q)Q(q)z(q)^e=0\quad(\deg Q\le d,\ 0\le e<D-d).
$$
Here $t_*=O(a)$. All denominators have no prime divisor above $L$. The same constants work over every finite extension of every prime $p>L$. Signed weights are used in sums, never sampled.

## 1. Separate the modulus from the local determinants

Choose
$$
J=\left\lceil 4a/\lfloor\log_2 a\rfloor\right\rceil,\quad
m_1,\ldots,m_J\text{ distinct primes in }[a,a^2],\quad M=\prod_jm_j.
$$
There are enough primes for large $a$. For example apply BPP Lemma 19 to the largest power of two at most $a^2$ and discard at most $a$ smaller primes. Trial division suffices. Then $2^{4a}\le M\le 2^{(8+o(1))a}$. Use
$$
b=8\lceil\log_2(a^2+1)\rceil,\quad d_0=\lfloor b/256\rfloor,\quad
H=\sum_{i\le d_0}\binom bi,\quad t_*=4Jb.
$$
Each $m_j$ has its own subset-sum vector $\omega_j\in(\mathbb Z/m_j)^b$. On residue $u$ take the degree-at-most-$d_0$ Walsh matrix $V_u$ (rows are characters, columns are Boolean points of this fiber) and $G_u=V_u V_u^\top$. We can choose $\omega_j$ so all these integer matrices are nonsingular, with $1\le\det G_u<L$.

Indeed, as in the two sources, distinct nonzero Boolean vectors give pairwise independent uniform subset sums since some two columns have determinant $\pm1$. For uniform $\omega_j$, summing the entry variances over residues, including the squared bias of the zero point, gives
$$
\mathbb E\sum_u\|G_u-(2^b/m_j)I\|_F^2=H^2 2^b(1-1/m_j)<(2^b/m_j)^2 .
$$
Here $H\le 2^{h_2(1/256)b}\le2^{b/24}=O(a^{2/3})$. The strict bound excludes a singular matrix for the chosen vector. Hadamard gives
$\log_2\det G_u\le H(b+\tfrac12\log_2 H)=o(a)$ whereas $\log_2 L=a-O(\log a)$. Enumerate $m_j^b$ choices and test by exact integer arithmetic. On each fiber take the signed mass $\sigma_{j,u}=V_u^\top G_u^{-1}e_{\varnothing}$. Its mass is one, and all moments through degree $d_0$ are independent of $u$ by Walsh expansion.

## 2. Accept periodic defects

Set
$$
K=\lfloor t/(2Jb)\rfloor,\quad B=KJb,\quad s=2B,\quad
l=\lfloor J/8\rfloor,\quad d=(l+1)K(d_0+1)-1.
$$
Then $d+1\ge t/8192$ and $d\le B$. The first $B$ bits are raw bits $X_{j,k,i}$, with $K$ blocks per prime. For $0\le r<M$, independently for each $j$ average the tensor products of the $K$ local signed weights over all residue tuples summing to $r\bmod m_j$. The multiplier for this average is $m_j^{1-K}$. Write $\lambda_r$ for the resulting raw mass.

For any monomial of degree less than $K(d_0+1)$ within group $j$, one local block uses degree at most $d_0$. Its constant moment allows summing the other residues freely. Thus for any raw monomial of degree at most $d$, its moment depends only on $r\bmod m_I$ for some $I\subseteq[J]$, $|I|\le l$, where $m_I=\prod_{j\in I}m_j$. Indeed every exposed group costs at least $K(d_0+1)$ degree. Different monomials may expose different groups. A linear combination is a **sum** of such periodic functions. We do not charge it one common short period.

Use the CRT idempotent for $j$ to lift each raw coefficient of $\omega_j$ to $[0,M)$ with zero residues at the other primes. Let $W(X)$ be the sum of these lifted weights times the raw bits. On the support, $W\equiv r\bmod M$ and $0\le W<BM$. Distribute each raw weight uniformly over the last $B$ bits $Y$ of Hamming weight $(W-r)/M$. This defines $\nu_r$, of mass one. Give every carry bit coefficient $-M$. The sign form with these and the lifted raw coefficients has
$$
z(X,Y)=\sum_i\theta_i-2(W-M|Y|)=c-2r.
$$
For $X^A Y^E$ of degree at most $d$, conditional averaging over the carry bits replaces it by
$$
X^A\binom{(W-r)/M}{|E|}\big/\binom{B}{|E|}.
$$
This is a polynomial in $r$ of degree at most $|E|$ whose coefficients as functions of $X$ have degree at most $|A|+|E|$. Consequently the $\nu_r$ moment of $Q z^e$ in the claim is a sum of terms $f_I(r)P_I(r)$ with $f_I$ periodic modulo $m_I$, $|I|\le l$ and $\deg P_I\le d+e<D$. This assertion is only needed on $0\le r<M$. The formulas for the periodic functions extend to all integers.

## 3. A finite stencil that kills every defect

Let $E$ now denote forward shift on the integer argument. Take
$$
A_D(E)=(E-1)^D\prod_{\substack{\emptyset\ne I\subseteq[J]\\|I|\le l}}
(1+E+\cdots+E^{m_I-1})^D=\sum_r a_r E^r .
$$
For any permitted $I$ the operator is divisible by $(E^{m_I}-1)^D$, including $I=\emptyset$. This kills the corresponding periodic coefficient times a polynomial of degree below $D$. The same factor $(E-1)^D$ can be reused for **each** summand. On $(c-2r)^D$ it gives the nonzero constant $(-2)^D D!$ before the geometric factors, each of which contributes $m_I^D$.

Most importantly the stencil stays within the carry table:
$$
\deg A_D \le D(1+2^J(a^2)^l)\le 2^{(2+o(1))a}<M .
$$
Take
$$
\mu_D=\frac{\sum_r a_r\nu_r}{(-2)^D D!\prod_{0<|I|\le l}m_I^D}.
$$
This proves both identities, first over the rationals and then in the claimed characteristics, testing the second on monomials. The factors come from the local determinants, the small primes, 2, the carry layer binomials dividing $B!$, and $D!$. In particular no uncontrolled new large prime comes from a determinant on the full group. Applying just the consecutive $D$-th difference without the geometric factors would miss the periodic errors.

## 4. Generation and range

All non-asymptotic checks in this construction can be enforced by the generator: enough primes, positive determinant below $L$, $t_*\le m_0$, $a^2<L$, the stencil degree test at $L$, and the schedule and cut bounds of the protocol. Failure for the bounded prefix of $N$ invokes direct download. For large sizes $J=O(a/\log a)$, $M=n^{O(1)}$ and $\deg A_D=n^{O(1)}$. Convolution over integers suffices. Its coefficient bit sizes are bounded by the log of its coefficient 1-norm, at most $D(1+\sum_I\log_2 m_I)$. At an actual point the residue tuple and $r$ are fixed by its raw bits, so evaluation uses a product of local weights, a carry test and one table coefficient. Products and denominators have polynomial bit length in $n$. Precomputing the full tables costs $2^{O(n)}$ bit operations. No arithmetic on unknown native representations is used.

For comparison, using a single modulus larger than $D$ needed a local fiber large enough for this whole modulus. The previous [large-characteristic checkpoint](../apir-relaxed-ais-round/RESULT.md) proved a sufficient range $p>2^{n^\xi}$ for any fixed $\xi>0$, in addition to individual primes avoiding all its denominators. This modification provides a contiguous range much farther down. It does not assert that every skipped prime broke the old protocol.
