# A common shift difference and a recursive correction

This improves the middle pass of [TRIPLES](TRIPLES.md) from $31/10+o(1)$ to $3+o(1)$ without any finite search certificates. The gain affects the total bits for two servers, see [TOTAL](TOTAL.md). We use [PASS](PASS.md) for the subspace interpolation, [ROW-POLY §1](ROW-POLY.md) for the reverse transfer and [HALF §2](HALF.md) for a stopping rule. No change is made to the uploads within a pass. Logarithms are binary unless a base is marked.

## 1. Invariant and pass

Let $J\ge64$, $D\ge1$, $H\ge0$ be integers. Put
$$
 \alpha=3+12/J,\quad \Lambda(D)=\log_{1+1/J}D,\quad
 l_H=\lceil\log(H+1)\rceil,\quad W(H)=4J(1+l_H^2).
$$
For any
$$
                    m\ \ge\ \alpha H+\Lambda(D)+W(H)               \tag{1}
$$
and $t,Y_i\in\mathbb F_2^m$, $1\le i\le D$, there is an invariant under every independent shift $Y_i\mapsto Y_i+t$ of the form
$$
       [t=e]\prod_i\varphi(Y_i)+E(t,Y),\qquad \deg_t E\le m-H-1.    \tag{2}
$$
Here $e=\mathbf 1$ and $\varphi$ reads the first coordinate. The total degree in the row bits is at most $D+4H$. The restriction to these $e,\varphi$ suffices and a change of basis permits any pair with $\varphi(e)=1$.

Consequently a term of point degree $r$ and table degree $D$ can be lowered by $h$ if (1) holds with $m=r+1,\ H=h$. As in [PASS](PASS.md), every key gains at most one position and the table degree increases by at most $4h$. This last claim follows by setting $t=(1,\lambda_A)$, $Y_i=(y_{u_i},(y_{u_i\cup\{p\}})_{p\in A})$ in the remainder of (2). The leading term becomes $\lambda^A\prod_i y_{u_i}$ and the original table shift adds a bit multiple of $t$ to each row.

Here is the internal correction problem. For $d\ge1$ marked rows take a point with $b$ coordinates packed into $X$ and $d$ further bits $v_i$. Row $i$ has the corresponding $A_i$ and $C_i$. We want an invariant of
$$
                 (A_i,C_i)\mapsto(A_i+X,C_i+v_i)
$$
independently for every $i$, equal to
$$
                   [X=0]\prod_i C_i+E,\qquad
                        \deg_{X,v} E\le b-q-1 .                    \tag{3}
$$
The degree here counts bits. We will use $q=H-\ell$ when there are $d\le\ell\le H$ marks in a leaf of dimension $\ell$. Arbitrary binary linear forms on $t,Y_i$ can be substituted in corresponding positions.

## 2. One row with a nonzero shift difference

Work formally over characteristic two. One slot holds a variable which is shifted by 1. For a row write $C,v$ for its bits. There is one distinguished slot $u$ and, at level $j$, at most $2j+1$ extra slots. We construct $L_j$ whose difference under the simultaneous shift of all its slots by 1 and of $C$ by $v$ is the **same** at all levels,
$$
            \Delta L_j=M=C+v u,\qquad \Delta M=0.                 \tag{4}
$$
Further, every monomial of $L_j+C$ uses at least $j+1$ distinct slots after subtracting the degree in $v$. Each slot is used at most once per term. At level zero we take $L_0=C(1+u)$, with no extra slot needed.

For the construction, on $2j+2$ bits including $u$ let $m_j$ be majority, breaking a tie in favor of $u$. Define $g_j$ to be $1+u$ on weights above $j+1$ and zero elsewhere. Use their unique multilinear polynomials. On bits, with $z$ the full slot vector,
$$
 m_j(z+\mathbf1)=m_j(z)+1,\qquad
 g_j(z+\mathbf1)+g_j(z)=u+m_j(z).
$$
The right side of the second identity vanishes in a tie. Both identities hold formally by multilinearity. Put
$$
                   L_j=C(1+m_j)+v g_j.
$$
This gives (4), including the stated zero level. The two functions vanish below weights $j+1$ and $j+2$, respectively, so each monomial has at least that many slot factors by Boolean inversion. For $j>0$, using common prefixes for the slots, the sum $D_j=L_j+L_{j-1}$ is invariant, with at least $j$ slots net of the $v$-degree. Its row degree, counting $C$ and the slots, is at most $2j+3$.

## 3. A joint correction of the zero levels

An ordinary binary row polynomial $P$ of gap $s+1$ on $f$ rows has $P(a)=\prod_i a_i$ at binary centers and no terms $Z^\beta$ in $P(Z+a)$ with $0<\operatorname{wt}(|\beta|)\le s$. Here $|\beta|$ is the ordinary sum of the exponents with carries and $\operatorname{wt}$ is the binary weight. Call $w$ a sufficient width if $\deg P\le2^w-1$. Entry degree means the maximum sum of binary weights of the individual exponents. At $f=0$ take $P=1,\ w=0$.

For an index set $I$ of $f$ rows at level zero form
$$
    Q_I(Z)=\sum_{a\in\mathbb F_2^I}P(Z+a)
                  \prod_{i\in I}\big(L_{i,0}+(1+a_i)M_i\big).       \tag{5}
$$
Under a shift in any one of these rows, including $Z_i\mapsto Z_i+1$, the sum merely reindexes, by (4). Its constant in $Z$ is exactly $\prod_{i\in I}L_{i,0}$. All other terms have $\operatorname{wt}(|\beta|)\ge s+1$. In each product the distinguished slot pays for every explicit $v_i$ that occurs. In particular the nonconstant terms still gain $s+1$ after this payment. If the entry degree of $P$ is at most $f+4s$, the row degree after substituting Frobenius slots for $Z_i$ is at most $3f+4s$. Indeed each factor outside $P$ uses at most two row entries. Translation by a bit only takes submasks of exponents, by Frobenius.

Use the following sum for (3). Reserve the first $d$ positions as one private slot $u_i$ per row. Take every vector $j_1,\ldots,j_d\ge0$ with $p=\sum_i j_i\le q$. Put $I=\{i:j_i=0\}$, $s=q-p$, and use the term
$$
                          Q_I(Z)\prod_{j_i>0}D_{i,j_i}.             \tag{6}
$$
After the $d$ positions, take $2j_i+1$ fresh slots for each positive row, in order, so the prefix up to a given row depends only on the choices so far. Use the next $w(f,s)$ positions for $P$ in (5). Thus a sufficient width is
$$
 b\ \ge\ d+\max_{\mathbf j}\left\{
            \sum_{j_i>0}(2j_i+1)+w(|I|,q-p)\right\}.                \tag{7}
$$
For clarity, positions numbered $k$ refer to $(A_i/X)^{2^k}$, and $Z_i=(A_i/X)^{2^k}$ for the **first** position $k$ in the final interval. Calculations are in a Laurent polynomial ring over $\mathbb F_{2^b}$, with $X,A_i$ the field encodings of the respective bit vectors in any fixed basis.

Every summand is invariant. For a monomial let $B$ be the sum of the powers of two selected from the local slots plus $2^k|\beta|$ from the final interval (zero for an empty interval). The intervals are disjoint, so $B\le 2^b-1$ and their binary weights add. The terms using a nonconstant monomial in $Z$ have $\operatorname{wt}(B)-\deg_v\ge p+s+1=q+1$. The degree in row entries is at most
$$
        3f+4s+\sum_{j_i>0}(2j_i+3)\ \le\ 3d+4q.
$$

It remains to check the sum using just the constants in $Z$. This is a truncated telescoping product with level zero $D_{i,0}=L_{i,0}$. The sum differs from $\prod C_i$ only by terms of net weight at least $q+1$. Indeed on a suffix with remaining budget $t$ replace the next suffix by its target product. Summing the current choices $j=0,\ldots,t$ then gives $L_{i,t}$ times that product, with error of net weight at least $t+1$. Each next-suffix error has net weight at least $t-j+1$ by induction and is multiplied by a term of net weight at least $j$. The unused part of the private slots and all extra slots in the next suffix are disjoint from the prefix. This argument uses that the current $L_{i,j-1}$ has the same slots as at the previous choice, though the next suffix can start in a different place.

Multiply the sum by $X^{2^b-1}$. All powers are now nonnegative and the shift identity remains valid at $X=0$. The leading indicator $[X\ne0]$ may be replaced in (3) by $[X=0]$ at the cost of a point-independent remainder. Indeed $b>q$ for the widths we use. Every error monomial has point degree at most
$$
             b-\operatorname{wt}(B)+\deg_v\ \le\ b-q-1
$$
by complementary binary digits. Project by a binary linear map taking 1 to 1. This proves (3), with total row degree at most $3d+4q$, assuming the stated ordinary row polynomials. Only the $b$ binary coordinates are used, with no extra communicated extension elements.

## 4. Closing the recursion

We prove (1)–(2) by induction on $H$. For $H=0$ use the invariant $[t=0]\prod_i\varphi(Y_i)$. The sum of its indicator and $[t=e]$ has degree at most $m-1$ since their top coefficients agree.

For $H>0$ take the interpolation of [PASS](PASS.md), testing degree at most $H$ in $t$ and linearity separately in each of the $D$ forms. Its temporary donor bound
$$
               J+1+\Lambda(4D)+i(1+12/J)<m-i\quad (0\le i<H)
$$
follows from (1), $\Lambda(4)\le2(J+1)$ and $W(H)\ge8J$. Each leaf is a subspace of dimension $\ell\le H$, with $d\le\ell$ marks and unmarked rank $R\le1+J+\Lambda(D)+(1+12/J)\ell$. A leaf with no marks is already invariant after multiplication by its indicator. For the others put $q=H-\ell$. We check $R+\ell+b\le m$ for (7).

If $s\ge f$, [HALF §2](HALF.md) with $f+2s$ slots, substituted as Frobenius powers on separate positions, gives $w(f,s)\le f+2s\le3s$ with entry degree at most $f+2s$. Indeed after a binary translation each term in the perturbation uses at least $s+1$ distinct positions, at most one factor per position. When $f=0$ keep width zero.

Otherwise $s<f\le d\le\ell$, so $H\ge 2s+1$. Apply the induction hypothesis with $D'=f,\ H'=s$ on $m'=\lceil\alpha s+\Lambda(f)+W(s)\rceil$ bits. By [ROW-POLY §1](ROW-POLY.md) its reverse transfer gives the required row polynomial with entry degree $\le f+4s$ and ordinary degree $\le f(2^{m'}-1)$. Thus
$$
           w(f,s)\le \alpha s+\Lambda(f)+W(s)+1+\lceil\log f\rceil.
$$
In this case $l_H\ge l_s+1$, whence $W(H)-W(s)\ge4J l_H$. This pays for all the extra terms since
$$
           1+J+\Lambda(f)+1+\lceil\log f\rceil
             \le 2+J+(J+2)l_H\ \le\ 4J l_H .
$$
For both cases use $\sum_{j_i>0}(2j_i+1)\le3p$. The core dimension is
$$
         (1+12/J)\ell+\ell+d+3p+\alpha s
                 \ \le\ \alpha(\ell+p+s)=\alpha H .
$$
Adding $\Lambda(D)$ and $W(H)$ therefore suffices for $R+\ell+b$. The chosen maximum in (7) can use actual widths $f+2s$ or $m'+\lceil\log f\rceil$ in the two cases. In particular $b>q$ by considering all $j_i=0$.

Use (3) with these $b$ additional coordinates in a subspace of dimension $\ell+b$ between the leaf and the common kernel of the unmarked forms. The $b$ coordinates cut out the leaf in this subspace. Multiply by its indicator and by the unmarked row factors. The error has point degree at most $m-\ell-b+b-q-1=m-H-1$ and row degree at most
$$
                         D-d+3d+4q\le D+4H .
$$
Sum the leaf invariants. The leading terms agree with the target in all point degrees $\ge m-H$ by the interpolation pairings in [PASS](PASS.md). This proves (2). In particular the recursive use of the reverse transfer is well founded and requires no repeated expansion of actual query keys.

To generate a pass efficiently one may retain the basic solution of the interpolation in [FIBER-PASS §5](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/FIBER-PASS.md). At a marked leaf solve the binary equations for (3) on the $b+d$ point bits and at most $d(b+1)$ row bits, imposing both degree caps. Existence has just been proved. This costs $2^{O(m^2)}$ bit operations, using $b+d\le m$. The resulting polynomial has at most $2^{O(m\log(m+2))}$ monomials, by total degree $O(m)$ in $O(m^2)$ variables. After linear substitutions the same estimate applies. Including unmarked factors this gives exactly the expansion and scratch work bounds of FIBER-PASS §5 up to absolute constants.

## 5. How little width could a universal correction use?

Even allowing every off-diagonal entry of $C_{ij}$ as in [GROUPS](GROUPS.md), with shift by $v_j$ in row $i$, any Boolean invariant satisfying (3) for independent inputs and target $\prod_i C_{ii}$ must have
$$
                               b\ge d+2q+1.                        \tag{8}
$$
If $b\le q$, the error is zero, impossible at $X=0$ by a row shift. Otherwise split $X=(X_L,X_R)$ with $|X_L|=q$, $|X_R|=b-q$. Set all rows to $(v,X_L,0)$ and shift all by $(v,X_L,X_R)$, obtaining rows $(0,0,X_R)$. Invariance implies
$$
  [X=0]\prod_i v_i=E(v,X;(v,X_L,0)^d)+E(v,X;(0,0,X_R)^d),
$$
where superscript $d$ repeats a row. In the first term the degree in $X_R$ is at most $b-q-1$. In the second term the degree in $(v,X_L)$ is at most $b-q-1$. If $d+q\ge b-q$ both terms miss the full monomial in all $d+b$ variables, a contradiction.

The lower bound is attained for one row at every $q$ by [GROUPS §2](GROUPS.md), for two rows at $q=0,1,2$ and for three rows at $q=0,1$ by [TRIPLES §1](TRIPLES.md), after clearing powers. At $q=0$ our (7) may take $w(d,0)=\lceil\log(d+1)\rceil$ using $\prod Z_i$, within an additive logarithm of (8). This lower bound concerns one universal correction with independent coordinates. It is not a bound on joint cancellation among leaves, on the rank paid by interpolation, on all degree reductions or on PIR communication.
