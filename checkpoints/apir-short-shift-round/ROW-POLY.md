# A converse transfer for row polynomials and a uniform slope

We use the exact definition and conventions in [Ragavan v2, Definitions 5.2–5.4 and §12](https://hexagonmath.org/pdf/2612.01006v2#page=33). Logarithms are binary. A gap-$h$ row polynomial in $D$ variables is an ordinary binary polynomial $P$ such that at every $b\in\mathbb F_2^D$,
$$
 [Z^0]P(Z+b)=\prod_i b_i,\qquad
 [Z^\beta]P(Z+b)=0\quad(0<\operatorname{wt}(|\beta|)<h).
$$
Here $|\beta|=\sum_i\beta_i$ is added as an ordinary integer with carries. The entry degree counts instead $\sum_i\operatorname{wt}(\beta_i)$ in each term.

**Theorem.** For all $D,h\ge1$ there are such polynomials of entry degree at most $D+2(h-1)$ with
$$
 \log_2\deg P\ \le\ A(h-1)+3\log_2 D+13,\qquad
 A=\tfrac{21}{10}+2\log_2(\tfrac32+\sqrt2)
   =5.18621321265445\ldots .                                      \tag{1}
$$
In particular this is a slope in the sense of Definition 5.4. The comparison is with Theorem 6.22 of that paper, $7+\Lambda$ where $\Lambda\simeq4.403497$. We do not assert minimality or make a priority claim. The sharpest displayed version uses the checked finite identities in [TRIPLES](TRIPLES.md). Using just the analytic correction from [CARRIES](CARRIES.md) proves (1) with $21/10$ replaced by $9/4$, giving $5.33621321265445\ldots$ without any search certificate.

There are two improvements in the calculation. A **reverse** transfer uses an already completed binary invariant, so no separate multiplication by polynomials for the blank positions of a word family is necessary. A piecewise linear function combines the two donor moves of [FIBER-PASS §4, c8aaa6b](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/FIBER-PASS.md) with the fixed coefficient 2 on $\log D$ in the dimension. The tunable coefficient on $\log D$ in [TOTAL](TOTAL.md) would not suffice for (1).

## 1. Turning a Boolean invariant into a formal polynomial

Let $V=\mathbb F_2^m$, $h\le m$, $v\in V$, and $\varphi\in V^*$ with $\varphi(v)=1$. Use $D$ separate rows $Y_i\in V$. Suppose there is a **Boolean function** $I(t;Y)$, invariant when any individual row is replaced by $Y_i+t$, with
$$
 I(t;Y)=[t=v]\prod_i\varphi(Y_i)+E(t;Y),\qquad
                      \deg_t E\le m-h.                             \tag{2}
$$
Suppose the row degree of $I$ is at most $B$, counting the total number of binary row entries. Neither formal invariance nor a separated-row expression is necessary. We show that a gap-$h$ polynomial exists with entry degree at most $B$ and ordinary degree at most $D(2^m-1)$.

Identify $V$ with $K=\mathbb F_{2^m}$ by a binary basis. First define a polynomial **function** on $K^D$ by
$$
                  P_0(Z)=\sum_{t\in K} I(t;((t+v)Z_i)_i).
$$
Let $P_0$ now denote its unique representative with individual degrees below $2^m$. These representatives are unique by successive univariate interpolation. Each binary row bit under the substitution is a binary linear function of $Z_i$, represented by a linearized polynomial (e.g. an absolute trace). A product of $B$ such bits has entry degree at most $B$, by adding powers of two. Reducing each positive exponent by $2^m-1$ while it is at least $2^m$ preserves this upper bound. Equivalently replace powers $2^r$, $r\ge m$, by $2^{r-m}$ and carry pairs until all digits are distinct and below $m$. This never increases their count.

For binary $b$, row invariance gives exactly
$$
 P_0(Z+b)=\prod_i b_i+
                 \sum_{t\in K} E(t;(v b_i+(t+v)Z_i)_i).           \tag{3}
$$
Indeed the extra $tb_i$ in row $i$ can be removed, and at $t=v$ the variables $Z$ disappear. For each $t$ represent $E(t;(v b_i+W_i)_i)$ by its polynomial of individual degrees below $2^m$ in $W$. Each coefficient $e_\beta(t)$ has Boolean degree at most $m-h$ in $t$, since interpolation is a fixed $K$-linear map of the value vector. Substitution $W_i=(t+v)Z_i$ needs no further reduction. Also **translation preserves the individual degree bounds**, so (3) is now a formal polynomial identity. The error coefficient of $Z^\beta$ is
$$
                         \sum_{t\in K} e_\beta(t)(t+v)^{|\beta|}.
$$
This sum is zero for $\operatorname{wt}(|\beta|)<h$, including $\beta=0$. By Frobenius every summand as a function of $t$ has Boolean degree less than $m$, and each squarefree monomial misses a bit. Apply a binary linear map $K\to\mathbb F_2$ fixing 1 to the coefficients of $P_0$. It commutes with binary translations and gives the asserted polynomial.

The direction from row polynomials to a Boolean lowering already occurs in Ragavan Proposition 5.7. More precisely, given such a polynomial of degree at most $2^r-1$ and entry degree $B$, one gets (2) with $m=r+1$. Write $t=(c,x)$, $Y_i=(y_i,w_i)$ with $x,w_i\in\mathbb F_{2^r}$, $c,y_i$ bits, $v=(1,0)$ and $\varphi$ the first coordinate. For $x\ne0$ take
$$
                  c x^{2^r-1} P((y_i+w_i/x)_i)
$$
and expand after clearing denominators to define it also at zero. Use a binary linear projection fixing 1. It is invariant when $c=1$, by the polynomial identity before specialization, and zero for $c=0$. The constant in the expansion gives $c[x=0]\prod_i y_i+c\prod_i y_i$. The other terms have point degree at most $1+r-h$ by complementary binary digits in $2^r-1-|\beta|$. The row degree is at most $B$. This explains the two-way comparison, allowing the factor $D$ in degree in the reverse direction. An affine slice alone can be extended by zero outside $c=1$ when the degree budget pays for the extra bit.

## 2. Two redistribution rules

Here are details of the interpolation giving (2). They also fix the constants for (1). Put $H=h-1$. We will write evaluation at $(v;\varphi,\ldots,\varphi)$ on functions of degree at most $H$ in $t$ and separately linear in each form as a sum of
$$
                   \sum_{t\in P} f(t;\sigma_1,\ldots,\sigma_D).     \tag{4}
$$
Here $\ell=\dim P\le H$, at most $d\le\ell$ slots are marked, all other forms vanish on $P$, and the unmarked rank will be bounded in §3. This is the subspace version of [Ragavan Definition 6.7 and §6.4](https://hexagonmath.org/pdf/2612.01006v2#page=47) used in FIBER-PASS.

Initially take a dual basis containing $\varphi$. For an evaluation write the point as a sum of primal basis vectors and split the difference from zero along the corresponding path. The slots carrying the dual vector $\alpha$ paired with the current direction form an active group of size $u$. A second basis element $\beta$ serves as donor with $b$ slots. Split until at most one active slot remains. Remove the current direction by going to the quotient by its span. A sum of values on a pair of endpoints at that difference is well-defined on the quotient, of degree at most one less (extract the coefficient of the direction bit). Freeze and mark the one detecting slot if present. All other slot forms descend. Repeat on the quotient, stopping at point degree zero or at an evaluation at zero on the path expansion. A frozen slot is not changed in lower quotients. Pulling a zero evaluation back through $\ell$ quotients gives precisely (4) on the full preimage subspace. Unmarked forms remain copies of members of one dual basis and their rank is the number of occupied labels.

We restate the two rules for $u\ge2$. Each changes just the two labels, on each branch replacing the direction by a basis direction and leaving an active group of size $c\ge1$. Both use binary sums. Use whichever bound is smaller.

* Joint move. Let $n'=u+b$ and $s=\lfloor(n'+1)/3\rfloor$. Use $E_B$ for the tensor taking $\beta$ on $B$ and $\alpha$ elsewhere on these $n'$ slots. Use $T_S=\sum_{B\subseteq S}E_B$, with $\alpha+\beta$ on $S$. The vectors $T_S$ with $s\le |S|\le n'-s$ span after restriction to $|B|<s$. A dual relation is a polynomial of degree $<s$ vanishing on those layers. Fixing $s$ ones, it vanishes on the bottom $s$ layers of the remaining cube since $3s\le n'+1$. It vanishes identically there by triangularity. Thus it vanishes on all weights at least $s$ and hence everywhere by the complementary bottom layers. Express the given tensor by these $T_S$ and remaining $E_B$ with $|B|\ge s$. The all-$\beta$ word cannot occur. For each $T_S$ split the old direction into the two directions dual to $\alpha,\alpha+\beta$. For each remainder retain it. In each case $c\le n'-s$, giving $c-1\le 2(u-1+b)/3$.
* Dyadic move. Define $F(0)=0$ and $F(x)=\min(M/2,x-M/4)$ when $M/2<x\le M$ for a power of two $M$. This continuous extension is nondecreasing and 1-Lipschitz. Take $M$ for $u$. Put $d'=M/2$ if $u\ge3M/4$, else $d'=M/4$. In the $u$ active slots vary $\alpha$ to $\alpha+\beta$ according to all words of length $2d'-1$ and weight $d'$, truncating to length $u$ or padding with zeros. Summing a monomial of positive degree $j<d'$ over these words gives zero by the parity of $\binom{2d'-1-j}{d'-j}$ (the two summands $d'-j$ and $d'-1$ have an overlapping 1). The constant gives one. Monomials of degree greater than $d'$ give zero, and monomials touching padded positions also vanish. Thus the original word is the sum over this list plus terms changing $d'$ active slots to $\beta$. On the list each of the two active labels occurs between 1 and $F(u)$ times, including after any truncation. Expand the donor slots by $\beta=\alpha+(\alpha+\beta)$ and split the direction. The remaining terms changing $d'$ active slots leave $u-d'$ active. Thus $c\le F(u)+b$, hence $c-1\le F(u-1)+b$.

## 3. A piecewise linear potential

Write $z=\sqrt2$, $G=3/2+z$ and $\gamma=\log_z G$. For $1\le x\le2$ put
$$
 \psi(x)=(2+z)x-\tfrac12-\max(0,x-3/2).
$$
Extend by $\psi(2x)=2\psi(x)$ and $\psi(0)=0$. We have $Gx\le\psi(x)\le(G+1/6)x$. For all $a,b\ge0$ and $0\le c\le\min(2(a+b)/3,F(a)+b)$ the following holds:
$$
                 a+b-c+z\psi(c)\le\psi(a)+zG b.                  \tag{5}
$$
Here $a$ and $c$ are **excesses**, active sizes minus one. The left side increases with $c$. If $a=0$, use $\psi(c)\le(G+1/6)c$ and $c\le2b/3$. Otherwise scale to $1\le a\le2$ and use the maximum allowed $c$. For $b\ge 2a-3F(a)$ we have $c=2(a+b)/3$. The slope of the left side in $b$ is at most $1/3+(2/3)z(2+z)<zG$. It remains to check the bounded region $0\le b\le 2a-3F(a)$. On $1\le a\le3/2$ it is a triangle with vertices $(1,0),(1,1/2),(3/2,0)$, cut by $a-1/2+b=3/4$, giving two more vertices $(1,1/4),(5/4,0)$. On $3/2\le a\le2$ it is the triangle with vertices $(3/2,0),(2,0),(2,1)$, cut by $1+b=3/2$, adding $(7/4,1/2),(2,1/2)$. At these vertices the right side minus the left side belongs to $\{0,z/8,z/4,z/2\}$. This proves (5) by piecewise affinity. [row_poly.py](row_poly.py) checks these inequalities exactly in $\mathbb Q(\sqrt2)$.

Sort group sizes in decreasing order at the start of each quotient (positions start at 0) and let $P_0$ denote the sum of the sizes weighted by $z^{\rm position}$. A group starting at $i$ moves through subsequent donors until a singleton is reached, always leaving the stopped slots in the preceding position. At move $j$ let $b_j$ be the old size at $i+j$ and $a_j$ the new active excess. The stopped size is $a_{j-1}+b_j-a_j$. By (5), after $l$ moves
$$
 \sum_{j=1}^l z^{j-1}(a_{j-1}+b_j-a_j)+z^l\psi(a_l)
              \ \le\ \psi(a_0)+G\sum_{j=1}^l z^j b_j.            \tag{6}
$$
With empty donors the excess contracts to zero. At the stopping time remove the singleton and its direction. Subsequent groups shift down one index. A direction with zero active slots is removed at once. In the nonempty case write $P_{<i}$ for the weight strictly before $i$. Inequality (6) bounds the new sorted weight by
$$
              GP_0-(G-1)P_{<i}+z^i a_0/6.
$$
When $i>0$ the subtracted term dominates the extra term since $P_{<i}\ge z^{i-1}a_0$. At $i=0$ the extra is at most $D/6$. Therefore after $\ell$ quotients the weight is at most $2D G^\ell$ by the geometric sum starting at $D$. In particular
$$
                       R\le 3+2\log D+\gamma\ell                  \tag{7}
$$
for the unmarked rank. During a sweep, if a further donor is needed, $a_l\ge1$. Multiplying (6) by $z^i$ gives $z^{i+l}\le4P_0$ (use $z^i a_0\le P_0$ and $\psi(1)>1$). Thus the next requested index is at most $7+2\log D+\gamma\ell$ at depth $\ell$. The argument can first treat missing donors as formal empty positions. The next dimension bound shows they are available in the actual space.

## 4. Completing the invariant

For the version with finite identities choose
$$
              m=\lceil A H+2\log D\rceil+12 .
$$
The donor bound is strictly less than $m-\ell$ for $\ell<H$. In a leaf of (4), let $U$ be the common kernel of the unmarked forms. It contains $P$ and has dimension $m-R$. With no marked slots the function $[t\in P]\prod_i \sigma_i(Y_i)$ is invariant already. Otherwise put $q=H-\ell$ and take
$$
             b'=\left\lceil(11d+31q)/10\right\rceil+2 .
$$
We have $R+\ell+b'\le 6+2\log D+(\gamma+2.1)\ell+3.1q\le m$. Choose $P\subseteq\Theta\subseteq U$ with $\dim\Theta=\ell+b'$. Use $b'$ linear forms cutting out $P$ inside $\Theta$. The correction in [TRIPLES §§1–3](TRIPLES.md), applied to those forms and the marked row forms, is invariant under each row shift. Its leading term on $\Theta$ is the indicator of $P$ times the product of the marked row forms, up to point degree $b'-q-1$. Multiply by the indicator of $\Theta$ and the unmarked factors. This remains invariant, and the error has degree at most
$$
                     m-\ell-b'+b'-q-1=m-h .
$$
Its row degree is at most $D-d+3d+2q\le D+2H$. For the version without certificates use $b'=\lceil(5d+13q)/4\rceil+2$ from [CARRIES](CARRIES.md) and replace $2.1,3.1$ by $2.25,3.25$ throughout.

Sum the resulting invariants. By (4) their leading terms agree with $[t=v]\prod_i\varphi(Y_i)$ when paired with every point test of degree at most $H$, for each fixed $Y$. The difference therefore has degree at most $m-H-1=m-h$: the coefficient on a set of at least $m-H$ coordinates is obtained by summing over the coordinates in that set while setting the others to zero, a pairing with the indicator that those at most $H$ other coordinates are zero. This proves (2). Section 1 gives (1) since $\log\deg P<m+\log D$.

This proof uses the rank bound and the two moves as above, not the older global numerical PIR bound. For the leading constant of the actual two-server implementation [TOTAL](TOTAL.md), the large-$J$ estimate remains preferable. There $\log D$ can have a growing coefficient without changing the leading term.

## 5. One row gives an exact minimum and a lower bound on slopes

For $h\ge1$ put $s=2h-1$ and
$$
 j_*=\max\{j:h\le j\le s,\ \binom{j-1}{h-1}\text{ is odd}\}.
$$
The least ordinary degree for **one row** is exactly
$$
                            2^s-2^{s-j_*}.                           \tag{8}
$$
Taking the repetition code in Ragavan Lemma 6.1 already gives the construction. The following uniqueness argument proves the minimum. A univariate polynomial of degree below $2^s$ corresponds bijectively, term by term, to a multilinear polynomial on $s$ slots by replacing $Z^{2^i}$ by slot $i$. Translating $Z$ by a bit translates all slots by that bit. No two distinct slot monomials merge under the substitution back. The gap at 0 says the value on inputs of weight at most $h-1$ is zero. The gap at 1 says the value on inputs of weight at least $h$ is one. These equivalences follow by restricting to all subcubes through the respective center of dimension at most $h-1$. Hence the unique slot polynomial is majority. By Boolean inversion its coefficient on a set of size $j\ge h$ is $\sum_{i=h}^j\binom ji=\binom{j-1}{h-1}$ modulo two. The largest surviving exponent uses the highest $j_*$ slots. This gives (8), and any larger degree range cannot lower this minimum. In particular every slope of Definition 5.4 must be **at least 2** by $D=1$. We have not proved that slope 2 suffices for arbitrary $D$.

## 6. Independent finite tests

[row_poly.py](row_poly.py) uses direct binary elimination on the row cosets for (2), enforcing the point-degree and row-degree bounds separately. It applies §1 to these invariants on all field points and checks every coefficient after translation at every Boolean center, both before and after binary projection. At $m=4,D=2,h=2$ the binary system has 1,216 unknowns and rank 868. The resulting binary polynomial has 39 terms, degree 22 and entry degree 4. These checks do not require the sweep. See [log](row_poly.log).

A separate direct column elimination [row_min.py](row_min.py) obtains the following **minimum total degrees** without a cap on entry degree.

| Gap | $D=1$ | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 6 | 7 | 11 | 13 | 14 | 15 |
| 3 | 30 | 31 | 47 | | | |
| 4 | 120 | 126 | | | | |

For completeness it suffices to enumerate terms $Z^\alpha$ with every $\alpha_i>0$. The operator adding back the specialization at $Z_i=0$ preserves the gap and the Boolean values and removes the other terms. The specialization has zero prescribed values and cannot introduce a forbidden derivative. Terms of total degree with weight below $h$ then have zero coefficients by the condition at the zero center. At every remaining term the center constant is $\prod b_i$. The derivative at exponent $\beta$ survives precisely for digitwise submasks $\beta_i\subseteq\alpha_i$ and has coefficient $\prod_{i:\alpha_i\ne\beta_i} b_i$. Use a row for each forbidden $\beta$ and each such Boolean coefficient monomial, plus one row for the common constant pattern. Solvability is exactly whether the latter unit vector is in the column span. Columns are inserted in nondecreasing degree. On first success the program independently expands the chosen solution at every center. See [log](row_min.log). No extrapolation of the finite minima is used in (1).
