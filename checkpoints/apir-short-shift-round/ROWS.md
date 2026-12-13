# Combining rows in the odd-characteristic construction

Here are two tests of possible ways to use [ODD](ODD.md) for a repeated degree reduction. The first is a limitation. The second is a construction that avoids the limitation at a cost depending on the number of rows. The tests are for a step, with the cost of inserting such a step in a protocol made explicit below.

## 1. Independent amplitudes force additive high coefficients

Let $x$ range over a finite set. Let $H$ be a space of $K$-valued functions of $x$ containing the constant 1, with $K$ a field, and let $H^2$ denote the span of all pairwise products. Take an additive group $G$ of possible masks. For $u$ in an abelian group $E$, let $T_{u,x}$ translate the argument of functions on $G$ by $v(u,x)$, additive in $u$ for each $x$. Suppose that for **every** $u$ and mask $Y$
$$
                   T_{u,x}P(Y)=f(u,x)+R(u,Y,x),\qquad
                   R(u,Y,\cdot)\in H.                             \tag{1}
$$
Here $P$ is a single function independent of $x$ and $u$. Then the class of $f(u,\cdot)$ modulo $H^2$ is additive in $u$.

Let $W$ be the span of constants and all differences $P(Y+b)-P(Y+c)$. By (1) translating any fixed element of $W$ gives only entries in $H$, **including** its constant coordinate. Write
$$
              T_{u,x}P=P+f(u,x)\mathbf1+L_{u,x}.
$$
As a function of $Y$, $L_{u,x}$ lies in $W$, and all coefficients of $L_{u,x}$ in a fixed basis of $W$ are in $H$ by (1). Therefore $T_{v,x}L_{u,x}$ has entries in $H^2$. Using the group law on $P$ and taking classes modulo $H^2$ gives the assertion.

For binary block characters over odd characteristic let $H$ be all frequencies of weight at most $r$. Then $H^2$ uses weights at most $2r$. A coefficient of weight $w>2r$ cannot equal $u_1u_2$ for all independent $u_1,u_2\in\mathbb F_p$, for example by evaluating at $(1,0),(0,1),(1,1)$. In particular (1) does not turn the scalar step into such a product step by simply giving one input row per amplitude. The obstruction allows any size $G$ and arbitrary dependence on $Y$. It needs (1) for all amplitudes of the group. It permits no extra $x$ dependence in $P$, and does not cover a nonlinear embedding of just the allowed amplitudes.

## 2. Distribution of frequency labels with prescribed deletions

Work with the binary vector space $A=\mathbb F_2^w$, characters $\chi_t$, and mask and coefficient fields as in [ODD](ODD.md). For $D\ge1$ rows and $s\in A$ we seek signed weights $b(t_1,\ldots,t_D)$ in the prime field with the following properties.

* Deleting any one row, by summing over its value, leaves the point mass on the all-zero tuple of the remaining rows.
* Whenever the weight is nonzero, $|s+\sum_i t_i|\le l$.

The least $l$, for the worst $s$, is exactly
$$
                         \min(w,\lfloor\log_2 D\rfloor).           \tag{2}
$$

Indeed form $\widehat b(z_1,\ldots,z_D)=\sum_t b(t)\prod_i\chi_{t_i}(z_i)$. Deletion means that $\widehat b=1$ whenever one $z_i$ is zero. In coordinates $z_i=z+c_i$ with $c_1=0$, the second property says precisely that for each fixed list of differences, $\chi_s(z)\widehat b(z+c_1,\ldots,z+c_D)$ has degree at most $l$ in $z$. The character and multilinear Boolean degree filtrations agree since 2 is a unit. The converse follows by Fourier inversion in the $c_i$ as well. Thus it suffices to interpolate $\chi_s$ on each list of at most $D$ points including zero by a polynomial of that degree.

On any $M$ distinct points of the cube, greedy selection of independent monomial evaluation columns in a degree-compatible monomial order gives a downward closed basis of size $M$. Indeed if a squarefree monomial is dependent on earlier columns then multiplying by additional variables and reducing squares makes every squarefree multiple dependent on earlier columns too. In graded lexicographic order, products hitting the new variables lose degree on reduction, and disjoint products preserve the comparison. The columns span all functions by the point indicators. A selected monomial of degree $l'$ entails all its $2^{l'}$ divisors. This proves the upper bound. Conversely take a subcube through zero of dimension (2), pad the list with repetitions, and take $s$ to be all ones there. Its restriction has that exact degree, proving necessity.

## 3. What (2) buys, including the spread of an approximate row

In row $i$ the basic variable is $Y_{i,0}$. Each available coordinate $Y_{i,t}$ translates by $u_i\chi_t(x)$ with independent $u_i\in\mathbb F_p$. Suppose that for every label $t$ there is an expression $e_{i,t}$ in the row and in $x$ changing by exactly $u_i$, with frequency support in the ball around $t$ of radius $r_t$. Use $e_{i,0}=Y_{i,0}$. For labels exactly available take $e_{i,t}=\chi_t(x)Y_{i,t}$ of radius zero. For other labels supported on $a$ bits, one choice uses [ODD (1)](ODD.md) on those bits, with $h=\lceil a/p\rceil+L_p$. Precisely,
$$
 e_{i,t}=\chi_t(x)\left(P_t(Y_i)-Y_{i,0}\sum_j\chi_j(x)\partial_jP_t(Y_i)\right).
$$
The sum is invariant under the row translation, by differentiating the formal identity in the translation parameter and using characteristic $p$. Under translation the expression in parentheses changes by $u_i^p\chi_t(x)=u_i\chi_t(x)$. Thus $r_t\le h$, and this uses row labels of weight through $h$ in those bits.

Using weights above, the expression
$$
             \chi_s(x)\sum_t b(t)\prod_i e_{i,t_i}                 \tag{3}
$$
has the same difference under every joint translation as $\chi_s(x)\prod_iY_{i,0}$. In each term of the difference some rows contribute $u_i$ in place of their factors. Summing out those rows leaves exactly the point mass on zero for the rest. The degree in $x$ of (3) is bounded by
$$
           \max_{b(t)\ne0}\left(|s+\textstyle\sum_i t_i|
                                      +\textstyle\sum_i r_{t_i}\right).
$$
In particular (2) alone cannot be substituted as the new degree if the row labels are approximated.

For a different tradeoff with a bound on the sum of radii use the following explicit variant of the weights. For $D=2$, list the set bits of $s$ in a fixed order, and write $a_j$ for their first $j$ bits as a vector, $c_j=s+a_j$. For nonzero $s$ put $+1$ at $(a_{j-1},c_j)$ for $1\le j\le|s|$ and $-1$ at $(a_j,c_j)$ for $1\le j<|s|$. At zero use only the zero tuple with weight 1. Both marginals are the point mass on zero by telescoping. Each pair is disjointly supported inside $s$ and misses at most one bit. For a binary tree with $D$ leaves split every parent label by this rule, multiplying weights. Deletion of any leaf forces all siblings on its path to be zero after summation and transfers the deletion to the parent. A zero parent has only the all-zero split. Thus the required marginals hold by induction. The surviving labels are disjoint, have total weight at most $|s|$, and miss at most $D-1$ bits. With ODD this gives a degree at most
$$
                D-1+|s|/p+D(1+L_p).
$$
This step allows explicit dependence on $x$ at both sites and hence is outside (1).

**Cost if used as a pass.** On $w$ bits, using filled rows for this last recipe means $h=\min(w,\lceil w/p\rceil+L_p)$, $M=\sum_{i=0}^h\binom wi$ coordinates per row. For $D$ independent rows send $DM$ prime symbols to *each* side, including the original coordinates once. Draw all extra pads uniformly and translate them as specified. A fixed additive difference leaves each marginal uniform, and in a joint sampler the same holds conditionally on its previous data for the extra pads. If using the resulting degree cap $r$ directly as a two-sided decoder with a full frequency list, each side returns $V=\sum_{i=0}^{\min(w,r)}\binom wi$ extension words. The cost of that filled format is $2\lceil DM\log_2p\rceil+2\lceil eV\log_2p\rceil$ bits, or $2\lceil DM/e\rceil+2V$ words of $\lceil e\log_2p\rceil$ bits. Inserting (3) into an identity preserves the output on every edge and changes neither error nor either local-view distance. It is a transformation of a given identity and does not supply a whole retrieval protocol by itself. The row degree can grow to $pD$. These costs and the loss proportional to $D$ prevent inferring the target communication order from this step.

## 4. Finite checks

[rows.py](rows.py) checks Fourier inversion and each individual deletion marginal for four sets of parameters, then checks disjointness and marginals for three tree choices. In the two-row example it reuses the exact weight lists of [odd.py](odd.py). There are five positions and two independent rows, each with all 26 labels through weight three. The path uses nine pairs. When a label of weight four is used, the other label has weight zero or one. The spread is at most three, and the missed count at most one, so the resulting degree is at most four. Thus a filled application of just this pass with $e=1$ would allocate 52 prime symbols up and 31 down at each end, for $2\lceil52\log_2 5\rceil+2\lceil31\log_2 5\rceil=386$ bits, or 166 three-bit words. The test checks the joint difference for 160 choices of points and amplitudes. See [rows.log](rows.log).
