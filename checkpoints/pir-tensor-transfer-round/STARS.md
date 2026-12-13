# Interpolation with a common value on a star

This route constructs a binary shift protocol. The basic variable is a whole group of public bits represented by one field element, and a lookup can touch **two groups at once**. The identities below do not use the fiber pass from the preceding checkpoint.

## A gluing polynomial for a word

Let $s\ge2$, let $E$ be the pairs of vertices of $K_s$, and put an $H$-letter vector $W_e$ on every edge. The star property of $P$ is

$$
    W_e=x\text{ for every }e\ni v
       \quad\Longrightarrow\quad P(W)=f(x):=\prod_{\ell=1}^H x_\ell . \tag{S}
$$

This must hold as a polynomial in all the other entries, for **every** vertex $v$ and every binary $x$. We work over a binary extension. It is not sufficient to test binary assignments off the star. The resulting formal identity can also be used over a commutative algebra with zero divisors. For $H=0$ use the constant one, with no reduction required.

**One letter.** Keep two lists of possible monochromatic stars, one for each bit. Both start with all the vertices. While both are nonempty choose a vertex from each and query their edge. If they coincide, query any incident edge. Delete the selected candidate of the color opposite to the observed bit. No true monochromatic star is deleted. Return the color with nonempty list when the other becomes empty. Depth is at most $2s-1$. Repeated tests may be removed by using the known outcome. The tree arithmetizes by replacing a test of $w$ by $(1-w)P_0+wP_1$. Even if a variable was queried earlier, eliminating that test first gives a multilinear polynomial. On a fixed binary star all reachable leaves have the correct value. Induction on the tree proves the formal identity on untested arbitrary variables. Call this polynomial $p$. There is no need for $p(1+W)=1+p(W)$.

**Many letters.** For a nonempty vertex set $S$ construct $G_S$ on consecutive segments of the word, correct on the stars of $S$. Use only edges within $S$ if $|S|\ge 2$, and allow any incident edge at a singleton. For one or two vertices take the product on one common incident edge. Use 1 on empty words. For larger sets split into two nonempty parts $A,B$ differing in size by at most one. Write $L_b=G_A(1,\ldots,b)$, $R_b=G_B(b+1,\ldots,H)$, and let $p_b$ be the one-letter polynomial for the complete graph on $S$ at index $b$. Set
$$
         G_S=L_H+\sum_{b=1}^H (L_{b-1}p_b-L_b)R_b.               \tag{1}
$$
On a star in $A$ all parenthesized terms are zero. On a star in $B$ use $p_bR_b=R_{b-1}$ to telescope. The auxiliary edge for a singleton can always be chosen in its parent, so the required graph supports are respected. This argument applies to words with repeated letter names by first treating all positions as distinct. It also works on a fixed point of a star under any substitution of the remaining entries.

The degree of $G_S$ on an $H$-letter word is at most $H+2|S|\lceil\log_2|S|\rceil$. Indeed the overheads of the children add, along with at most $2|S|$ for this split, and there are at most $\lceil\log_2|S|\rceil$ levels of splits. The number of distinct edges in each monomial is at most $s+2s\lceil\log_2s\rceil$, since an entire leaf uses just one edge. These are separate estimates. The number of factors from one and the same edge need not be bounded by the second estimate.

## Denominators and shifts

Let $T_v$ be a public variable that will take a value $t_v$ in $K=\mathbb F_{2^g}$. Here "public variable" means the client knows its value and the two parties can use it **as an indeterminate**, not that either party sees the value. Use the algebra
$$
  \mathcal R=K[T_1,\ldots,T_s][Z_1,\ldots,Z_s]/(Z_v^{D+1}:v\le s).
$$
Put $D_v=1-T_vZ_v$, $\Psi_{vw}=D_vD_w$, $D_*= \prod_vD_v$. Inverses are finite geometric series with constant coefficient one. Do not use division at a possibly zero field value.

Here are two separate applications. For either one, a vector polynomial $B_{vw,\ell}$ has only the two $Z$ variables $Z_v,Z_w$, all coefficients independent of $T$. It is represented by $(D+1)^2$ field elements. If the same key is reused on different words, substitute the same array after proving the identities.

1. **Transport from the hidden side.** Suppose a right-hand word has actual bit values $x_\ell$. Take independent uniform arrays $B$ on that side and
$$
           Y_{e,\ell}= B_{e,\ell}+\frac{x_\ell}{\Psi_e}
$$
at the left, at $T=t$. The requisite translated array coefficients are precisely $x_\ell t_v^j t_w^k$. For each exponent vector $d\in[0,D]^s$ the client wants $t^d f(x)$. The left computes at its actual $Y$ the value at $t$ of
$$
           [Z^d]\,D_*^{-1} P((\Psi_e Y_{e,\ell})_{e,\ell})       \tag{2}
$$
when it knows $t$, or sends coefficients when it does not. The matching right residual is
$$
           [Z^d]\,D_*^{-1}\big(P((x_\ell+\Psi_e B_{e,\ell})_{e,\ell})-f(x)\big).   \tag{3}
$$
Subtraction gives the requested term since $[Z^d]D_*^{-1}=T^d$. This is the triangular mask convention. It requires the word on the right to consist of true bits, which may be bit coordinates of independent earlier masks. The two arrays alone reveal no information about $t$ through their separate laws provided the right words do not use the fresh pads. If $t$ is known to the left it must already have a target-independent distribution there.

2. **Symmetric replacement inside a design.** A side holds bits $x_\ell$ from old keys, shifted by arbitrary bits $\delta_\ell$ at the other side. Supply $B$ on the first side, shifted by $\delta_\ell/\Psi_e$ at the other side, with no dependence on any local old values. The expression
$$
        G(T,x,B)=[Z^d]\, D_*^{-1}
          \big(f(x)-P((x_\ell+\Psi_e B_{e,\ell})_{e,\ell})\big)  \tag{4}
$$
has endpoint difference equal to that of $T^d f(x)$, **at $T=t$**. Indeed the second term is invariant as a whole at the actual point, by $2=0$. There is no assertion of formal invariance at other points. In a repeated pass the old bits may be basis projections of field entries, so their shifts are the same binary-linear projections of the old shift functions. Only the explicit old bits multiplying the public monomial are substituted. A constant term with no shifted factor has zero difference and can be dropped.

Here is what makes these formulas useful. For $H>0$ every monomial of $P$ meets every vertex, by setting the corresponding star to zero in (S). The same statement holds for
$$
              P((x_\ell+U_{e,\ell})_{e,\ell})-f(x)
$$
in the variables $U$, by setting an entire star of $U$ to zero. For formal Boolean $x$ reduce $x_\ell^2=x_\ell$ and apply uniqueness of multilinear representation to the coefficients. Thus in **each surviving monomial** of (2), (3) or (4), if $m_v$ is the number of incident factors counted with multiplicity, then $m_v\ge1$. Its $T$ dependence before coefficient extraction is
$$
                         \prod_v(1-T_vZ_v)^{m_v-1}.              \tag{5}
$$
In particular it has ordinary total degree at most $2\deg P-s$. Its Boolean degree as a function of the $sg$ bits of $t$ is at most
$$
              \sum_v\min(g,\lfloor\log_2 m_v\rfloor)
                  \le s\log_2(2\deg P/s).                       \tag{6}
$$
Indeed any exponent $0\le j<m_v$ has Hamming weight $\le\lfloor\log_2 m_v\rfloor$, and $t_v^{2^j}$ is binary-linear. Jensen's inequality gives the last bound. The hidden word length in (3) and (4), after expanding array entries in a binary basis, is at most $\deg P$. There is **no** extra cost of $H$ per vertex in that bound.

The same proof translates into an interpolation statement. With a label $c$ attached to an incident occurrence take the factor $(1-cZ)^{-1}$. For a list $C$ of possibly repeated labels define
$$
 I_C(t)=[Z^d](1-tZ)^{|C|-1}\prod_{c\in C}(1-cZ)^{-1}.
$$
Then $I_\varnothing(t)=t^d$. If any sublist of entries equal to $t$ is removed, the value at $t$ is unchanged. This explains why a missing vertex in the shift expansion calls for a full inverse, and why repetitions must be counted when using (5).

## One actual four-message protocol

Take $n=\lceil\log_2N\rceil$, $g\ge1$, $s=\lceil n/g\rceil\ge2$, and $D=2^g-1$. Encode the padded index by $s$ field elements as above. Let $f_X(T)$ interpolate the database, padded by zeros, on the full grid with individual degrees $\le D$. Tensor Lagrange interpolation or point indicators $1-(T_v-z_v)^D$ suffice. This step is linear in the database. It is local to each server. Apply (2) and (3) with a single constant hidden bit 1 to all monomials of $f_X$ with the **same** arrays. The client gives one side $B$ and the other $Y=B+(1/\Psi_e)_e$. Both roles send the coefficients of their actual aggregated polynomials, after converting the $t_v$ to their $g$ Boolean coordinates and reducing Boolean powers. The client evaluates at its index and subtracts. The two roles can also use their actual monomial dictionaries with field powers in $[0,2s-2]$ if the decision tree is used, or $[0,s-2]$ because the one-letter polynomial is squarefree with at most $s-1$ incident edges. The latter bound gives the fixed bit widths
$$
         U_L=U_R=g\binom{s}{2}2^{2g},\qquad V_L=V_R=g(s-1)^s
$$
with zeros permitted. Both are for **this one-pass protocol**. Direct tree construction and term expansion, including products of truncated series, need at most $2^{O(n+s\log(s+1))}$ bit operations and space per party by naive array convolution and summation. A field can be found by deterministic enumeration of monic binary polynomials of degree $g$ and trial division. With $g\asymp\sqrt{n\log n}$ this gives $2^{O(\sqrt{n\log n})}$ bits and polynomial time in $N$. This is much worse than the comparison bound. No arbitrary flag or star recognition oracle is used.

One can instead apply (4) repeatedly. Suppose there are $M$ current hidden binary coordinates and all terms to be treated use **one fixed partition** of the same public bit variables. Include the old bits and at most $Mg\binom{s}{2}2^{2g}$ new bits in the query dictionary for this step. The shift is computed from the target alone, the fresh bits form a product cube, and translation on the **whole** old and new cube is bijective. Hence at a fixed database both complete one-server views have TV distance zero for any two targets, including their deterministic replies. Evaluation and the identities are exact for all seeds. If the partition has to vary by term, the union of all names is required. In particular (6) is not an assertion that a term-specific regrouping is free.

The one-letter bound becomes $O(s)$ in (6), which makes a large grouping initially attractive. A long word with $H/s$ exponential in $g$ makes this bound useless. Simply charging the number of distinct edges instead of their multiplicity would remove the most important obstruction. [The test of that step](ORDERS.md) explains why it fails.
