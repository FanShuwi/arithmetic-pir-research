# Pairing over any finite field with additive growth in mask degree

This is a generalization of [COUPLINGS](COUPLINGS.md) and [CODED-PAIRS](CODED-PAIRS.md). The degree loss per round of algebra is at most **twice the number of excess corrected positions** in the formula below. No multiplicative loss in the degree for changing characteristic or reading new digits is necessary. All operations are local, with a single simultaneous transmission of the final queries and answers.

## 1. Input and statement

Take any prime $p$, $K=\mathbb F_{p^e}$ in a fixed basis, and any client sampler of $(q_L,q_R,h)$ before the answers, depending on the target. The queries have bit lengths at most $u-1$ with a fixed encoding including length information, and $h\in\mathbb F_p^m$, $m\ge2$, can depend on the target and both queries. Suppose the difference of local functions evaluated at this private parameter would give the client's output, with error $\epsilon$ per target and database. The sum convention is equivalent by negating one function. Use the side tag and padding of COUPLINGS to view both functions as one function $F(X,y,h)$ on $u$ bits $y$. A specified common function needs no tag. Allow arbitrary dependence on database $X$ and use ordinary degree $\le r_0$ in $h$ over $K$, with $r_0\ge1$. In a term with $h$ monomial fixed, use multilinear functions of $y$ of degree at most $D_0$, with $D_0=u$ always available. Take $D_0\ge1$.

Put $b=\lceil\log_2 p\rceil$, $u_0=u$, $K_0=1$. Here $K_i$ with subscript is a nonnegative integer bound. Iterate while $r_i>1$:
$$
\begin{aligned}
 s_i&=\lfloor r_i/2\rfloor,\quad t_i=\lfloor(s_i-1)/2\rfloor,\\
 r_{i+1}&=r_i-t_i-1,\quad D_{i+1}=D_i+2t_i,\quad
 K_{i+1}=\max(K_i,D_{i+1}-1),\\
 B_i&=p^{\lceil\log_p((m-1)K_i+1)\rceil},\quad
 M_i=(1+B_i)K_i,\quad P_i=(M_i+1)((m-1)M_i+1),\\
 u_{i+1}&=u_i(1+b(P_i-1)).
\end{aligned}                                                     \tag{1}
$$
For the final $J$ with $r_J=1$, each site receives $U=u_J$ bits and returns
$$
                   V=K_J+1+(m-1)K_J(K_J+1)/2
$$
native words. The output and the two local-view statistical distances are preserved exactly. In particular, for $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$, if $u,m,e,p\le n^{O(1)}$ and $r_0=n^{o(1)}$, then **$\log_2 C_{\rm bit}=o(a^2)$**. This is a sufficient condition on the initial pair of local functions.

## 2. A low-degree polynomial robust to whole corrupted columns

We need a formal identity uniform in the prime. Take $d$ bits $v_1,\ldots,v_d$. Give the polynomial $s\ge 2t+1$ columns of purported copies of this same vector. Require that, with at most $t$ columns replaced by arbitrary *indeterminates*, the result is $\prod_i v_i$ as a polynomial in those indeterminates.

Write $M_j$ for the multilinear extension of Boolean majority on the first $2j+1$ remaining columns of the current bit, with $M_0$ the first entry. For example sum the basis products $\prod_{\nu\in S}Z_\nu\prod_{\nu\notin S}(1-Z_\nu)$ over $|S|>j$. Whenever at most $j$ entries are indeterminates and the rest are identical bits, $M_j$ equals the common bit formally. This follows from agreement at all Boolean inputs and uniqueness of the multilinear extension over any field.

Let $R_{0,t}=1$. Recursing to the next bit, define
$$
 R_{d,t}=M_0 R_{d-1,t}+
          \sum_{j=1}^t(M_j-M_{j-1})R_{d-1,t-j}^{(+2j)},          \tag{2}
$$
where the superscript skips the first **$2j$** columns for the recursive call. The zero branch skips none. For the positive branch, if fewer than $j$ corruptions lie in those $2j$ columns, $M_{j-1}$ and $M_j$ both equal the true bit. Indeed even if column $2j+1$ is corrupted the larger majority tolerates it. Otherwise at most $t-j$ corruptions remain for the tail. Thus in every term one may replace the recursive call by the product on the remaining bits. The multipliers telescope to $M_t$, which is the true first bit. This proves the desired property. Induction gives
$$
                         \deg R_{d,t}\le d+2t.                     \tag{3}
$$
A positive branch contributes at most $2j+1$ plus $d-1+2(t-j)$. The zero branch contributes at most one plus $d-1+2t$. The polynomial is multilinear in each individual cell since successive calls use different bits. In the expansion at the true matrix plus independent perturbations, every nonconstant term must touch at least $t+1$ columns. Otherwise set all other perturbations to zero, contradicting the formal identity.

## 3. Applying the polynomial to the same arrays

Suppress the stage index. Put
$$
 L_h(Z)=\sum_{j=0}^{m-1}h_jZ^j,\quad H_{k,c}=[Z^c]L_h(Z)^k,\quad
 L=1-WL_h(Z),\qquad Q=L^{-1}.
$$
Use the prime field with $W^{M+1}=Z^{(m-1)M+1}=0$. Terms of the current function have a coefficient depending on $X$, a monomial $f(y)$ of $d\le D$ bits, and at most $r$ factors $H_{k,c}$ with $k\le K_i$ and $0\le c\le(m-1)k$. Use $H_{0,0}=1$ for padding. Initially $H_{1,j}=h_j$. By Frobenius over the prime field,
$$
 H_{k,c}H_{\ell,d'}=[W^{k+B\ell}Z^{c+Bd'}]Q .
$$
In fact $\deg_Z L_h^k<B$ and $L_h^{B\ell}=L_h(Z^B)^\ell$. Thus two factors are a single coefficient of $Q$. Pair the first $2s$ factors in the term, with coefficient projections $\pi_1,\ldots,\pi_s$, and write $a_*$ for the unused factor or 1.

For every **bit** $y_j$ use one array $Y_j$ on the $P$ cells, with constant cell $y_j$. Draw the other left cells independently uniformly in $\mathbb F_p$, independent of the previous triple. Set
$$
            Y_j^R=Y_j^L+(y_j^R-y_j^L)Q,\qquad I_j=y_j-LY_j .
$$
The constant cells are correct, and $I_j$ is identical at both ends. A physical encoding uses one bit for the constant and $b$ bits for each other cell. In all columns of (2) use the *same* arrays as coefficients, with separate formal copies of $W,Z$. For a term define an invariant, omitting the factor depending on $X$,
$$
 a_*\,(\pi_1\otimes\cdots\otimes\pi_s)
 \left(\prod_{\ell=1}^s Q^{(\ell)}
         \cdot R_{d,t}\left((I_{j_\nu}^{(\ell)})_{\nu,\ell}\right)\right)
                                                                  \tag{4}
$$
where $j_\nu$ are the bit indices of $f$. Subtract this from the term on both sides. Its empty perturbation is the original term, cancelling it. A touched column with $h'$ selected cells, $h'\ge1$, contributes
$$
 (-1)^{h'}\pi_\ell\left(L^{h'-1}\prod_{\nu\ {\rm selected}}
                                              Y_{j_\nu}\right).
$$
Expand $L^{h'-1}$ by the binomial formula. Each summand needs at most one factor $H_{k,c}$ with $k\le h'-1$. All other coefficients in this column are ordinary polynomials in the array entries, calculable locally. The tensor projection factors since after expanding (2) each column uses its own indeterminates. An untouched column contributes its original pair. At least $t+1$ columns are touched by §2, proving the new cap on $r$.

In the entire expansion each cell of (2) was replaced by $y_j$ or $-LY_j$. Thus the degree in the local bit and array variables is at most $D+2t$, counting all selected and unselected variables. Rewrite any prime symbol $z$ as $\sum_{\nu=0}^{b-1}2^\nu z_\nu$ in its representative bits. This is a **linear** substitution over the prime field, including inside repeated factors. It cannot increase total degree. Reduce repeated bits and use exactly this binary encoding in the next stage. No attempt to compute binary digits by a low-degree polynomial over the field is made. It suffices to read the digits on the wire. This proves all of (1), with no factor of $p$ in the degree update.

## 4. Counts and distributions

The cap decreases by $\lceil\lfloor r_i/2\rfloor/2\rceil$, so $J=O(\log(2r_0))$. Moreover
$$
            D_J\le D_0+2(r_0-1),\qquad K_J\le\max(1,D_J).
$$
Thus $P_i=O(p^2m^3(D_0+2r_0)^4)$, and
$$
 \log_2(U/u)=O\left(\log(2r_0)\log(2+pm(D_0+r_0))\right).
$$
Only the final nested arrays are sent. The servers return all coefficients indexed by the last $H_{k,c}$ including the constant. The client evaluates them at $h$ and subtracts the two results. If $W_e=\lceil e\log_2p\rceil$, raw binary cost with whole-word replies is $2U+2VW_e$. Dense separate encoding of the two reply lists gives $2U+2\lceil Ve\log_2p\rceil$ bits. Using whole native words in both directions gives
$$
                  2\lceil U/(e\log_2p)\rceil+2V
$$
words of width $W_e$, by encoding each upload bit string as an integer in base $p^e$. These counts include both sites and all constants. The client needs no prior information on $X$.

The new cells at each site are uniform independent prime symbols conditional on the entire old triple, except for the constant cells containing the site's own old bits. Their fixed binary encodings need not be uniform bits. On each side the old query is recoverable, and the rest of its law is an independent product, so every pairwise TV is unchanged. For a fixed database, deterministic work, padding, fixed scheduling and the answer do not change these distances. Each realized output is preserved by subtraction of the common invariants, so the correctness error is also unchanged. This holds for imperfect initial couplings as well. No extra round of interaction is claimed.

## 5. Checks

[prime_pairs.py](prime_pairs.py) expands (2) over the integers, checking every term after substitution of the true bits and formal errors, including the example $d=8,t=2$ with 133,886 expanded coefficients. Over primes three and five it checks the actual projection, its expansion by zero, one and two selected entries, and the difference before and after (4), for all choices of two private prime parameters and two original bits with fixed test arrays and complementary right bits. The examples use 25 and 49 cells. The large filled cost of further iterations on small examples is included in [prime_pairs.log](prime_pairs.log). The small example of [ORBIT](ORBIT.md) uses far fewer bits without this transformation.
