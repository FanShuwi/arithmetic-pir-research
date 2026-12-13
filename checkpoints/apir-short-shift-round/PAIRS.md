# Repeated pairing with one polynomial

This is the final compression used in the improved bound. It uses the shift and empty-selection cancellation of [RECIPROCAL §§1–4](RECIPROCAL.md) with a different arrangement of the projections. All computations below are binary, with database coefficients allowed in any public binary extension. No conversion of the database to a single long field element is used.

## 1. Input and output

Let $x\in\mathbb F_2^n$, $n\ge2$. Suppose
$$
                  F_X(x,y)+F_X(x,y+\delta(x))=X_x                 \tag{1}
$$
for every mask of $u$ bits. The direction $\delta(x)$ is an arbitrary public binary map. Assume an expansion of $F_X$ as a sum of terms
$$
                   \alpha(X)\, f(y)\prod_{\nu=1}^m H_{k_\nu,c_\nu}(x),
              \qquad m\le r,\quad r\ge 2,                          \tag{2}
$$
where $f$ is a binary monomial of degree at most $D\ge1$ in mask bits. Products of at most $D$ binary linear forms work too. Define
$$
 L_x(Z)=\sum_{i=0}^{n-1} x_i Z^i,\qquad
 H_{k,c}(x)=[Z^c]L_x(Z)^k,\qquad 0\le k\le D,\quad
                              0\le c\le(n-1)k.                     \tag{3}
$$
In particular $H_{1,i}=x_i$ and $H_{0,0}=1$. Any usual point polynomial of Boolean degree at most $r$ meets the assumption. The binary property of the $H_{k,c}$ and $f(y)$ is used below. We carry the coefficient $\alpha(X)$ along by linearity and do not apply a majority operation to it.

One transformation produces (1) again, with
$$
 \begin{split}
  B&=2^{\lceil\log_2((n-1)D+1)\rceil},\quad M=(B+1)D,\quad
  P=(M+1)((n-1)M+1),\\
  u'&=uP,\qquad r'=r-\left\lceil\frac{\lfloor r/2\rfloor}{2}\right\rceil,
                       \qquad D'=\lfloor r/2\rfloor D.             \tag{4}
 \end{split}
$$
The same $L_x$ in (3) suffices for the new terms. This last property is what permits iteration without introducing an ever larger set of underlying variables.

## 2. One invariant for any pair

Use the binary truncated ring modulo $W^{M+1}$ and $Z^{(n-1)M+1}$, and put
$$
       L=1+W L_x(Z),\qquad Q=L^{-1}=\sum_{k=0}^M W^k L_x(Z)^k .
$$
Every pair $a=H_{k,c}H_{l,d}$ from (3) satisfies
$$
              a=\pi Q,\qquad \pi=[W^{k+Bl}Z^{c+Bd}].               \tag{5}
$$
Indeed $L_x^{k+Bl}=L_x^k\,L_x(Z^B)^l$ over binary coefficients. The first factor has degree $<B$ in $Z$, preventing carries in the address. All exponents fit (4). The same rectangle is used for every pair, including pairs from different terms and different records.

Replace each mask bit with a uniform array $Y_j$ of $P$ independent bits. Read $y_j=[W^0 Z^0]Y_j$. The new translation is
$$
                           Y_j\mapsto Y_j+\delta_j(x)Q .           \tag{6}
$$
Thus $y$ shifts by $\delta(x)$. Put $I_j=y_j+LY_j$, which is invariant under (6). For $f=\prod_{i=1}^d y_{j_i}$ define, using precisely the same arrays for every pair,
$$
        g_a=\pi\left(Q\prod_{i=1}^d I_{j_i}\right)
                      = a f(y)+e_a .                             \tag{7}
$$
In particular $g_a$ is invariant. The error term here is an algebraic remainder, with no probabilistic failure. The empty selection in the product gives $af$. Every nonempty selection $J$ gives
$$
  \pi\left(L^{|J|-1}\prod_{i\in J}Y_{j_i}\prod_{i\notin J}y_{j_i}\right).
$$
It follows that $e_a$ is a linear combination of single functions $H_{k,c}$ with $0\le k\le D-1$. Its coefficients depend only on the new mask, with degree at most $D$. More explicitly the coefficient for $(k,c)$ is the sum over the nonempty $J$ of
$$
 \binom{|J|-1}{k}
       \pi\left(W^k Z^c\prod_{i\in J}Y_{j_i}\prod_{i\notin J}y_{j_i}\right)
$$
over the binary field. For linear forms in place of the bits, use the same forms on the arrays. This formula contains no secret $x$ in the server's coefficient calculation.

## 3. Flatness across the pairs

Take a term of (2) with $m\ge2$. Set $s=\lfloor m/2\rfloor$ and split its first $2s$ functions into pairs $a_1,\ldots,a_s$. Let $p$ be the remaining function if present, or 1 otherwise. Use the following invariant, a polynomial in binary values:
$$
        I = p\sum_{\substack{T\subseteq[s]\\ |T|>s/2}}
                         \prod_{i\in T}g_{a_i}
                         \prod_{i\notin T}(a_i+g_{a_i}).           \tag{8}
$$
No independence of the $g_{a_i}$ is needed. For each $i$ the sum of the two available factors is $a_i$. For $f(y)=0$ the first factor is $e_{a_i}$ and the second is $a_i+e_{a_i}$. Thus each term has at least $\lfloor s/2\rfloor+1$ remainders. For $f(y)=1$, adding the original term $p\prod_i a_i$ changes the sum to its complementary list $|T|\le s/2$. Each such term has $s-|T|\ge\lceil s/2\rceil$ remainders. This proves that
$$
                  I+p f(y)\prod_i a_i
$$
expands in terms with at least $\lceil s/2\rceil$ pair positions replaced by remainders. The same claim covers even $s$ with the stated strict threshold.

For a direct server algorithm, order the pairs and let $R$ be the set of replaced positions. With $\rho=|R|$ and $b_0=\lfloor s/2\rfloor$, put
$$
 A_\rho=\sum_{i=b_0+1}^\rho\binom{\rho}{i}\bmod2,\qquad
 B_\rho=\sum_{i=0}^{b_0-(s-\rho)}\binom{\rho}{i}\bmod2
$$
with empty sums zero. Then the expression after adding the invariant is
$$
 p\sum_{|R|\ge\lceil s/2\rceil}\big((1+f(y))A_\rho+f(y)B_\rho\big)
            \prod_{i\in R}e_{a_i}\prod_{i\notin R}a_i .             \tag{9}
$$
Indeed for the first branch one needs $T\subseteq R$ and $|T|>s/2$. For the second one needs $[s]\setminus R\subseteq T$ and $|T|\le s/2$.

**Tie convention.** In detail $B_\rho$ sums the terms with index at least $s-b_0$ after reversal. For odd $s$ this equals $b_0+1$, so $B_\rho=A_\rho$. For even $s$ it is $b_0$ and the two coefficients can differ. In the even case the degree bound needs one extra observation. Their difference is $\binom{\rho}{b_0}$ modulo two. At $\rho=s=2b_0$ this is even for $b_0>0$ by pairing a subset with its complement. Hence a surviving extra $f(y)$ can occur only for $\rho<s$. This proves the mask-degree bound $sD$ for (9) in both cases.

Each replaced pair contributes at most **one** function from (3). Hence the new length is at most $m-\lceil\lfloor m/2\rfloor/2\rceil$, which is nondecreasing in $m$. Terms of length 0 or 1 can be left unchanged with $y$ read at the constant coefficients. Reinsert the coefficients $\alpha(X)$ and sum. Since the change in each term was invariant, the new two-query difference is (1). Even though $p$ and the $a_i$ can depend on the target, they are retained symbolically as products on the public list. Neither server needs their evaluations. This proves (4).

## 4. Iteration, privacy and actual widths

Starting with $r_0\ge2,D_0,u_0$, iterate (4), one deterministic change of description at a time, until $r_J=1$ (here $J$ denotes just the number of these transformations). For $r\ge2$ one has $r'\le4r/5$ by considering $r\bmod4$. Therefore $J=O(\log r_0)$, $D_J\le D_0 r_0^J$. At the last transformation $r_{J-1}=2$, so $D_J=D_{J-1}$. The filled lists at a single server have lengths
$$
 U=u_0\prod_{i<J}P_i\quad\text{bits uploaded},\qquad
 V=\sum_{k=0}^{D_J}\big(1+(n-1)k\big)
      =D_J+1+(n-1)D_J(D_J+1)/2\quad\text{native words downloaded}. \tag{10}
$$
Send the coefficients on the whole list (3), combining the constant slot with all terms of length zero. The client contracts both replies with (3) evaluated at $x$ and adds. This is one round. Earlier arrays are entirely represented by constant coefficients of later ones. No intermediate client communication occurs. At the physical endpoints the client samples one uniform binary vector of length $U$ and sends it to the first site, and sends its translate by the final direction to the second. The direction is built recursively by (6) from public maps of $x$. For every fixed target it is a permutation of the uniform vector. At a fixed database, each site's full local view has the same distribution for all targets, including its deterministic computations, fixed timing, and reply. Both statistical distances and correctness error are zero.

Over a public binary extension of width $e$ the totals are $2U+2eV$ bits, or $2\lceil U/e\rceil+2V$ full words of $e$ bits with at most $2(e-1)$ padding bits in all. Since $P=O(n^3D^4)$, the extra upload logarithm obeys
$$
     \log_2(U/u_0)=O\!\left(\log r_0\big(\log(nD_0)+\log^2 r_0\big)\right).
$$
For $r_0=O(a)$ and $D_0=O(n)$, where $a=\lceil\log_2(n+2)\rceil$, this is $O(a\log a)$ and $V\le n^{3+o(1)}$.

## 5. Circuit size if one wants to retain fast servers

It is also possible to avoid expansion in the new mask monomials. The argument of §§2–3 works termwise for **any binary polynomial circuit** $f(y)$ of formal degree at most $D$ that is binary on all honest inputs. In (7) use $f(I)$ and expand
$$
                    f(y+T Y)=\sum_{s=0}^D T^s f_s(y,Y).
$$
Here the coefficient ring is the same truncated ring and $T$ is another indeterminate. The constant coefficient is $f(y)$. Substitution of $L$ for $T$ gives exactly the expansion in (7), now with $f_s$ in place of the subset sum of size $s$. The identity follows in the polynomial ring before substitution because the degree is at most $D$. The coefficients are computed by evaluation of the circuit with convolution at each gate. Their formal degree in the new mask bits is still at most $D$. Use (9) to combine them into circuits for the next step. No multilinear reduction is needed on those circuits. The two branch identities use only that $f(y)$ is binary on the actual masks. Constants depending on the database can be left outside the circuits by treating each original monomial separately.

For $r_0=O(a), D_0=O(n)$, all numeric grids and the list (3) have $2^{O(a)}$ positions at each stage. Enumerating the subsets and expanding only the generator lists in (9) takes a factor $2^{O(a^2)}$ in size per stage, including polynomial overhead for convolutions and indexing by names. The product over $O(\log a)$ stages is $2^{O(a^2\log a)}=2^{o(n)}$ per original term. Hence a $2^{o(n)}$-term expansion per column with $2^{o(n)}$ generation cost, as used in [BOUND](BOUND.md), still permits $N^{1+o(1)}$ server time for the stated short binary fields. The communication result is independent of this time estimate.
