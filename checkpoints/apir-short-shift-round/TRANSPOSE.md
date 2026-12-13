# Can the short reply become the short query?

This is a test of a particular approach to going below quadratic logarithmic cost. It gives a reduction, a finite obstruction, and a family of lower bounds for a **universal** conversion. It does not imply that the specific two-server construction in [TOTAL](TOTAL.md) lacks a suitable conversion.

## 1. A sufficient statement for a smaller order

For one database bit plane, put the two-server identity in the form
$$
    h(x)\cdot(A(y+d(x))+A(y))=f(x),\quad
    y,d\in\mathbb F_2^u,\quad h,A\in\mathbb F_2^v.                 \tag{1}
$$
The function $A$ can depend on the database. The directions and decoder weights do not. The prospective exchange uses a mask $z\in\mathbb F_2^v$ and an expression $B(d,z)$, with
$$
     B(d(x),z+h(x))+B(d(x),z)=f(x)\quad \text{for all }x,z.        \tag{2}
$$
Low Boolean degree in $d$, measured *before* substituting the direction functions of the target, would be useful. Taking $B(d,z)=d\cdot A'(z)$ would simply exchange the directions and decoder weights. Evaluating (1) at $y=0$ gives an exchange with degree up to $\deg A$, by taking $B(d,z)=z\cdot(A(d)+A(0))$. That degree bound is too expensive.

For the construction in [TOTAL §3](TOTAL.md), $v\le n^{3+o(1)}$ and **every** coordinate of $d$ is a product of $O(a)$ members of one list of $n^{O(1)}$ binary functions of $x$. Indeed start with $k=a$, so the original dictionary uses monomials of length $O(a)$. Each step of [PAIRS](PAIRS.md) multiplies a direction by one coefficient of a reciprocal, i.e. a single function of the form $[Z^c]L_x^j$ with $j\le M_i$. The union of these lists has polynomial size since $\log M_i=O(a)$ and there are $O(\log a)$ steps.

If (2) could be achieved with $\deg_d B\le a^{O(1)}$ for this family and every unit database column, it would give **$\log C=O(a\log a)$ for two servers**. To see this, substitute the above products into (2). Regard the list of $m=n^{O(1)}$ binary functions as the new input bits to [PAIRS](PAIRS.md). Only the actual labels need to satisfy the difference identity. The list can include the original $x_i$. Expand the $z$ dependence into Boolean monomials of degree $\le v$ and sum the unit reconstructions with the database coefficients. The starting mask length is $v$, the mask degree is at most $v$, and the initial product length is $a^{O(1)}$. Equation (10) and the following bound in PAIRS give $\log U=O(a\log a)$ and $V=n^{O(1)}$ in the new protocol. The communication would again be $2U+2eV$ bits or $2\lceil U/e\rceil+2V$ words of width $e$ for $e\le n^{O(1)}$. Perfect per-view privacy and zero error would hold. This is a conditional reduction. We have not proved the low-degree premise.

## 2. A nine-record counterexample to direct exchange

Use $u=v=4$. Index nine record bits $X_{ij}$ by row-major order $0\le i,j<3$. Use low-bit-first binary coordinates, so vector addition of the integers in this display is XOR. Set
$$
   D=(d_{ij})=\begin{pmatrix}1&2&3\\4&8&12\\5&10&15\end{pmatrix},
     \qquad p=(0,1,2),\qquad q=(8,12,14),\qquad h_{ij}=p_i+q_j .
$$
For a mask $y$, put $A_X(y)=\sum_s y^s C_s(X)$ with the following nonzero coefficient vectors. An integer in the table is a nine-bit row to be dotted with the database. The exponent mask $s$ specifies a squarefree monomial.

| $s$ | $C_{s,0}$ | $C_{s,1}$ | $C_{s,2}$ | $C_{s,3}$ |
|---:|---:|---:|---:|---:|
|1|0|0|0|1|
|2|0|7|0|2|
|4|0|73|0|8|
|5|0|0|511|0|
|6|511|511|511|511|
|8|228|113|0|244|
|9|511|511|511|0|
|12|511|0|0|511|

The function has Boolean degree at most two in $y$. For verification, contract each four-vector in the table with $h_{ij}$. The coefficient mask of the constant term of its $d_{ij}$-difference is the XOR of the contracted entries with $s\subseteq d_{ij}$, giving
$$
       \begin{pmatrix}1&2&4\\8&16&32\\64&128&256\end{pmatrix}.
$$
For the coefficient of $y_l$ take the XOR of the entries for $s=2^l+2^k$ over $k\ne l$ with $(d_{ij})_k=1$. Each of the four resulting matrices is zero. This proves (1) with $f(i,j)=X_{ij}$. The two servers see $y$ and $y+d_{ij}$ respectively and return their four bits evaluated at those points. Each query is uniform, so at any fixed database the two full-view statistical distances are 0 and 0. Correctness error is 0. This illustrative binary example costs $2\cdot4+2\cdot4=16$ bits.

Now suppose the swapped decoder uses the linear weights $d_{ij}$ and arbitrary functions $A'_L,A'_R$ of the new mask and database. Write the nine required identities at seeds $z=p_i$. Their left hand sides are
$$
               d_{ij}\cdot(A'_L(p_i)+A'_R(q_j)).
$$
Every row and every column of $D$ sums to zero. Thus the XOR of these nine quantities is zero, contradicting any odd-parity database. This proof even allows different responses on the two sides. For the same pair list, degree two in $d$ suffices by the observation after (2). [transpose.py](transpose.py) checks every database, label and seed and computes the dimensions of the attainable spaces. They are $9,8,9$ before exchange, after linear exchange, and after degree-two exchange with the nonempty monomials, respectively. See [transpose.log](transpose.log).

## 3. A general limitation with unrestricted pair lists

Take $u\ge2$ and $v=2^u$. Index the $v$ coordinates by $b\in E=\mathbb F_2^u$. In (1) take $A(y)$ to be the unit vector at $y$. Use **all** pairs $(d,h)$ such that $h(b+d)+h(b)$ is constant in $b$, with that constant as $f(d,h)$. In particular the instance includes $d=0$ and all $h$, and all $d$ with $h=0$. This is one scalar exchange problem. There is no requirement that every database be attainable for this pair list.

We claim that every solution of (2) has
$$
                          4\deg_d B\ge u+1 .                        \tag{3}
$$
Two different functions on the two sides give the same problem because the pairs with $h=0$ force equality at every $d,z$. The claim shows why an absolute constant number of extra products cannot work on arbitrary inputs. Its scale is $\Theta(\log v)$ for this example since the trivial exchange has degree $\le u$. It does not rule out a bound polynomial in $\log v$.

### Matching representation

Regard $z$ as a truth table on $E$. For a fixed nonzero $d$, let $\mathcal E_d$ be the pairs $\{b,b+d\}$. Pairwise constant truth tables $h$ have $f=0$, so $B(d,z)$ depends only on the $2^{u-1}$ parities $w_{\{b,b+d\}}=z_b+z_{b+d}$. Some $h$ with $f=1$ flips all those parities, hence the induced Boolean function $\Phi_d$ satisfies
$$
                     \Phi_d(w+\mathbf1)+\Phi_d(w)=1 .               \tag{4}
$$
At $d=0$ the function is constant in $z$.

Let $r=\deg_d B$. For $m\ge1$ let $a(d;b_1,\ldots,b_m)$ be the coefficient of $z_{b_1}\cdots z_{b_m}$ in the Boolean expansion for distinct $b_i$, and set it to zero on a repetition. Its degree in $d$ is at most $r$ since taking a coefficient is a binary linear operation. It is invariant under each $b_i\mapsto b_i+d$. Indeed it vanishes if two indices are in the same pair. Otherwise it is the coefficient for that set of $m$ parities of $\Phi_d$, as is seen by expanding the disjoint parity sums. At $d=0$ it is identically zero.

Fix all but one $b_i$, denoted by $b$, and define $G(b,c)=a(b+c;\ldots,b,\ldots)$. Its Boolean degree in $c$ is at most $r$. Symmetry under interchange of $b,c$ gives the same bound in $b$. In $G(b,b+d)$, all terms surviving subtraction of $G(b,b)=0$ use at least one $d$ factor, leaving degree in $b$ at most $2r-1$. The case $r=0$ already contradicts (4). For any fixed $d\ne0$, choose a linear transversal of the pairs, of dimension $u-1$. The parity coefficient tensor on this transversal is symmetric, zero on repetitions, and has degree at most $2r-1$ in **each** slot.

### Summing over unordered sets

Let $W$ consist of all functions of degree $\le 2r-1$ on the transversal. A tensor as above is a linear combination of determinants $(\det(g_i(b_j)))$ with $g_i\in W$. Indeed, extend a basis of $W$ to one of all functions. The degree restriction in each slot excludes every basis product using a function outside $W$. Symmetry and vanishing on repetitions give an alternating tensor in this basis. To see the latter directly, contract two slots with the same linear functional. Terms with distinct indices cancel in pairs, and equal indices have zero coefficient. Group the remaining basis products by their unordered sets of distinct indices to obtain the determinants.

Sum one determinant over all unordered $m$-subsets of the transversal. Its expansion gives the sum of $\prod_i g_i(b_i)$ over ordered **distinct** points. In characteristic two this equals the sum over partitions into pairs and singletons, with a factor $\sum_b g_i(b)g_j(b)$ per pair and $\sum_b g_i(b)$ per singleton. Indeed impose distinctness by the signed permutation expansion in [TRANSLATIONS §1](TRANSLATIONS.md). The coefficient of a block of size $l$ is $(-1)^{l-1}(l-1)!$, zero for $l\ge3$. Equivalently, one can use the symmetric pairing
$\sum_b g_i(b)g_j(b)+(\sum_b g_i(b))(\sum_b g_j(b))$, pairing off all slots except one if $m$ is odd. In that expansion any prescribed set of disjoint pairs has an odd number of completions by singleton factors. The finite check uses this equivalent form.

If $4r-2<u-1$, all singleton and pair sums vanish because their Boolean degrees are strictly below the dimension of the transversal. Therefore the sum of the coefficients of each positive degree $m$ in $\Phi_d$ is zero. Adding these conclusions gives $\Phi_d(\mathbf1)+\Phi_d(0)=0$, contradicting (4). This proves (3).

Only an unrestricted exchange statement for the same directions and decoder weights is tested here. Changing the shift, enlarging it, using other decoder functions of the target, or seeking an exchange specialized to [PAIRS](PAIRS.md) leaves other possibilities.
