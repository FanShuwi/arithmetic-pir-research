# A limitation on successive additive shifts

The result here concerns **pure translations of fresh masks**, with arbitrary functions at the translated site. It allows new masks of any dimension. There is no hypothesis that a server reconstructs a table from an earlier construction. There are no independent terminal tables or frequency projections in this argument.

## 1. A scalar step over an elementary abelian group

Let $p$ be prime, $K$ any field of characteristic $p$, $D$ a finite target domain, and $G=\mathbb F_p^u$. Let $\delta:D\to G$ be arbitrary. For a space $H$ of $\mathbb F_p$-valued functions on $D$ containing the constant $1$, write $H^{\langle p\rangle}$ for the span of products of at most $p$ members, with pointwise multiplication. Extend scalars to $K$ when needed.

Suppose a function $f:D\to K$ has the identity
$$
 f(x)=A(y+\delta(x))+B(x,y),\qquad B(\cdot,y)\in K H
 \quad\text{for every }y\in G.                                      \tag{1}
$$
Then
$$
 f\in K\bigl( H^{\langle p\rangle} + \operatorname{span}\{\delta_1,\dots,\delta_u\}\bigr).       \tag{2}
$$
The coefficients in $H$ can be nonlinear in the target. The map $A$ and the dependence of $B$ on $y$ can be completely arbitrary. The direction must be a fixed function of $x$ in this statement. It need not have low degree.

### Product identity

Let $R$ be a commutative algebra in characteristic $p$. Let $M_j\in R$ satisfy $M_j^p=0$, and $l(x)=\sum_j h_j(x)M_j$ for $h_j\in H$. If $z\in\mathbb F_p^D$ annihilates $H^{\langle p\rangle}$, write $m_x\in[0,p-1]$ for the integer representative of $z_x$. Then
$$
                 \prod_{x\in D}(1+l(x))^{m_x}=1.                    \tag{3}
$$

Work first with indeterminates $M_j$ modulo $M_j^p$. View the factors as a list with $m_x$ copies of label $x$. To calculate the coefficient of a nonconstant monomial with exponents $e_j<p$, make $e_j$ distinguishable slots of type $j$. Sum over injections of these slots into the list, multiplying the corresponding values of $h_j$. Divide by $\prod_j e_j!$, a unit. Inclusion-exclusion for the equalities of list positions expresses this sum as a sum over partitions of the slots. Each block $B$ contributes the factor
$$
 (-1)^{|B|-1} (|B|-1)!\sum_x z_x\prod_{i\in B}h_{j(i)}(x).
$$
Indeed the coefficient of a partition in the injectivity formula is the signed number of permutations with those cycle blocks. For a map of slots to the list, the sum of signs of permutations fixing that map is one if it is injective, and zero otherwise by the transposition of two equal images. If $|B|\le p$ the moment is zero. If $|B|>p$ the factorial is zero in $K$. Every nonempty partition vanishes. Substitution proves (3).

### Translation proof

On functions on $G$ let $T_x$ translate by $\delta(x)$, so $(T_x A)(y)=A(y+\delta(x))$. The operators commute and $T_x^p=I$. Work on the span of all translates of $A$ and the constant functions. Choose a basis $h_1,\ldots,h_d$ for $H$ and points $b_1,\ldots,b_d$ with invertible evaluation matrix. Make a basis change so that $h_j(b_i)=[i=j]$. Put
$$
 U_x=\sum_j h_j(x)T_{b_j}=I+\sum_j h_j(x)(T_{b_j}-I),\qquad E_x=T_x-U_x .
$$
Here $\sum h_j=1$ and $(T_{b_j}-I)^p=0$. By (1),
$$
 E_x A=\left(f(x)-\sum_j h_j(x) f(b_j)\right)\mathbf 1 .
$$
This identity holds on every translate of $A$ with the same constant. Each $E_x$ kills constants, so $E_x E_{x'}=0$ on this span. Also $U_{x'}E_x=E_x$ there.

Take $z$ annihilating the space on the right in (2). The product of the $T_x^{m_x}$ is $I$ since the directions sum to zero. The product of the $U_x^{m_x}$ is $I$ by (3). Expanding the first product as a product of $U_x+E_x$ leaves
$$
                0=\sum_x z_x E_x .
$$
Applying to $A$ shows $z\cdot f=0$. The annihilator over $\mathbb F_p$ gives the same span test after extending scalars to $K$. This proves (2).

### A local version for errors

The proof needs considerably fewer good masks than all of $G$. For fixed $z$ list $x_1,\dots,x_m$ with the indicated repetitions. Let
$$
 W=\operatorname{span}_{\mathbb F_p}\{\delta(b_1),\ldots,\delta(b_d)\},\qquad
 s_j=\sum_{\ell\le j}\delta(x_\ell),\quad s_0=0 .
$$
It suffices that (1) holds at every target for masks in a translate of
$$
                   \bigcup_{j=0}^{m-1}(s_j+W).                    \tag{4}
$$
Indeed subtract the products using the telescoping terms
$T_{x_1}\cdots T_{x_{j-1}}E_{x_j}U_{x_{j+1}}\cdots U_{x_m}$.
The rightmost factors are a linear combination of translations from $W$ of total coefficient one. Evaluate at the base mask. The middle discrepancy has the required constant value on the needed points by (4), proving the same conclusion. Only target $x_j$ and the $d$ interpolation points are tested at term $j$.

If $B(\cdot,y)\in KH$ for every $y$, and the failure probability of (1) for each target on a uniform mask is at most $\epsilon$, (2) still follows provided
$$
                    (p-1)|D|(d+1)p^d\epsilon <1.                   \tag{5}
$$
For each fixed $z$, a uniformly random base mask makes every required individual test good with positive probability by a union bound. This criterion is sufficient and can be weak for large $d$. It is not an exact-to-statistical reduction for arbitrary PIR.

## 2. Counting consequences

* With $H$ of dimension $d$ including $1$, all functions recovered using the same $\delta,H$ in (1) belong to a common space of dimension at most $u+\binom{d-1+p}{p}$. For binary masks the stronger bound is $u+1+(d-1)+\binom{d-1}{2}$ since squares of binary functions are themselves. The quadratic term cannot generally be replaced by a linear one. Take $D$ to be all subsets of $[b]$ of size at most two, $x$ their indicator vectors, $\delta(x)=x$, and $H=\langle 1,x_1,\ldots,x_b\rangle$. The products $x_i x_j$ are recovered by $A(y)=y_i y_j$ with all cross terms in $H$. Constants and singletons are in $H$. These functions span all of $K^D$ by triangularity. More generally on $m$ binary variables, taking all monomials through degree $r$ both as directions (apart from the constant) and in $H$ recovers every monomial through degree $2r$ by the same product rule. This is a sharpness example for the factor two with those dictionaries.
* On a Boolean $w$-cube in characteristic two, if the coordinates of $\delta$ have degree at most $k<w$ and $H$ has point degree at most $r$, then recovery of $x^{[w]}$ requires $w\le 2r$. Even without a degree cap, for binary monomial dictionaries either a query key contains the full set or the union of **two** answer keys contains it. In particular the cost charging $2^{|S|}$ per key is at least $2^{w/2}$ in this one-sided exact case. Compare [GLOBAL §1 at c8aaa6b](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/GLOBAL.md), which gives $w\le 2^k r$. This is a statement about the indicated one-sided identity, not both sides reading the matching variables.
* For a fixed $c>0$ the table version also has an inverse-polynomial-error consequence. Suppose the per-point error is at most $2^{-cw}$ and the two dictionaries charged as above have combined cost $C_0$. Then $\log_2 C_0\ge(\tfrac12-o(1))(\log_2 w)^2$. Here are details. Put $a_0=\log_2 w$. Assume for some fixed $0<\eta<1/2$ that $\log_2 C_0\le(1/2-\eta)a_0^2$. Every key has size $\le a_0^2$. Leave $m=\lfloor(1-\eta)a_0\rfloor$ positions free uniformly without replacement and fix all others to one. The chance any key meets at least $t=\lceil m/2\rceil$ free positions is at most
$$
              C_0\binom{\lfloor a_0^2\rfloor}{t}(m/w)^t=o(1).
$$
  Thus one restriction has both degrees below $t$, with $2(t-1)<m$. On this restricted domain $|D|=2^m$ and $d\le2^m=o(w)$, so (5) holds for large $w$. The full monomial survives, contradicting (2). This does not assume that the same random masks work for all targets beforehand.

## 3. A server-count obstruction with no table dictionary

Consider $r$ scalar steps on a common domain of $N$ indices, with independent uniform masks $y_j\in\mathbb F_p^{u_j}$ and public directions $\delta_j(x)$ fixed independently of all masks and the database. In order, the first $r$ servers get
$$
       (y_1,\ldots,y_{j-1},\, y_j+\delta_j(x)),
$$
and each returns an arbitrary element of $K$. The last gets all raw masks and returns $V$ elements of $K$. Assume the client adds the first $r$ replies and a linear combination of the last replies by fixed functions of $x$ alone. A target-only constant may be included. If the coefficients take values in $K=\mathbb F_{p^e}$, expand them in the fixed prime-field basis and put $d_r\le 1+eV$ for the dimension of their prime-coordinate span with $1$. For prime-valued coefficients one can use $1+V$.

The communication is $(\sum_{j=1}^r(r-j+2)u_j)\lceil\log_2 p\rceil$ uploaded bits with separate prime-symbol encoding, and $(r+V)\lceil e\log_2p\rceil$ downloaded bits. Per-message dense encodings need the corresponding ceilings on each message. The number of native extension symbols for packed uploads is $\sum_{j=1}^r\lceil(\sum_{\ell\le j}u_\ell)/e\rceil+\lceil(\sum_{\ell\le r}u_\ell)/e\rceil$, plus $r+V$ symbols for downloads. In these counts every repeated prefix is paid again. With the honest sampler each single-server view at fixed database has TV zero, by uniformity and independence. The following limitation assumes exact recovery on every mask tuple.

Set $g_j(x;y_{\le j})$ equal to the requested database function minus the first $j$ answers. For a fixed earlier history the next answer is a function of its last shifted input. Apply (2) backwards starting with the last reply space (any fixed target-only offset can be removed by subtracting the zero database protocol). At every step there is a common prime-defined space for $g_{j-1}$ of dimension bounded by
$$
 d_{j-1}\le u_j+\binom{d_j-1+p}{p}\le u_j+d_j^p .
$$
For the last inequality, products of exactly $p$ basis elements already suffice because $1$ is in their span. Correctness for the unit databases implies $N\le d_0$. With $C$ the total bits and any fixed-width encodings above, $d_r\le C+1$ and $\sum u_j\le C$. Thus
$$
               N\le (1+2C)^{p^r},\qquad
               \log_2(1+2C)\ge \frac{\log_2 N}{p^r}.
$$
One can use $1+C$ in place of $1+2C$ when $eV+\sum u_j\le C$. In characteristic two, writing $a=\lceil\log_2(\lceil\log_2 N\rceil+2)\rceil$, even $\log_2 C=O(a^2)$ needs $r\ge a-2\log_2 a-O(1)$. Polylogarithmic communication needs $r\ge a-\log_2 a-O(1)$. This parameter count pertains to this specified scalar chain only. It does not require the intermediate functions to be low degree. Each server may use arbitrary preprocessing of the replicated data.

The argument would not apply unchanged if the later direction dictionaries varied with old masks, if the action on the fresh mask were a general permutation, or if one decoded using arbitrary mask-dependent coefficients. In particular the within-segment triangular permutation in the supplied Work construction is not a pure shift on the fresh tape. No conclusion about all two-server PIR, all many-server PIR, or statistical chains follows.
