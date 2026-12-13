# A rank budget on a Cartesian grid, with unequal side lengths

This arose in trying to turn many private virtual reads into two physical queries. One server could know a whole list of candidate evaluations. How many targets can all its values together determine? We give the exact answer for multiaffine polynomials of bounded total degree. Equivalently this gives **all generalized Hamming weights** of the Cartesian square-free code of degree **at most** $h$. The result holds for every rank and all side lengths. A separate argument gives all weights for **homogeneous** square-free degree $h$ on equal size sets containing zero, including the corresponding projective code on the full field. See [MENUS](MENUS.md) for the two-server use.

For context, [Carvalho, López and San-José, journal version, 21 September 2026](https://doi.org/10.1007/s40590-026-00963-5), Theorems 3.1 and 3.2, reduce the weights to extremizing a footprint. Their Corollaries 4.4 and 4.5 give formulas for $r\le m+1-h$ under a condition on the side lengths. Compare [preprint v1](https://arxiv.org/pdf/2511.08304v1), with different numbering, and [Patanker and Singh v4, Theorem 3.7 and Section 4](https://arxiv.org/pdf/2002.10920v4). Below the extremizer for bounded degree is a single binary ordering. We include a proof from scratch. We have not established priority.

## 1. Formula

Let $A_i$ be subsets of a field $K$, $n_i=|A_i|$, and order the coordinates so that
$$
              n_1\ge n_2\ge\cdots\ge n_m\ge2,\qquad a_i=n_i-1 .
$$
The largest alphabet has the **least significant** bit. Put $X=\prod_i A_i$, $M=|X|$. A subset $S$ is the integer $\sum_{i\in S}2^{i-1}$. Write $v_h(x)=(\prod_{i\in S}x_i)_{|S|\le h}$, $D_h(m)=\sum_{j=0}^h\binom mj$. For $0\le b\le 2^m$ put
$$
 F_h(b)=\#\{0\le S<b:|S|\le h\},\qquad
 W_a(b)=\sum_{0\le S<b}\prod_{i\in S}a_i,\qquad
 B_h(L)=\max\{b:F_h(b)\le L\}.
$$
Here $|S|$ counts one bits. Let $0\le h\le m$ and $0\le L\le D_h(m)$.

**Theorem.**
$$
 \max_{\dim U\le L}\#\{x\in X:v_h(x)\in U\}
       =W_a(B_h(L)),\qquad
 d_r=M-W_a(B_h(D_h(m)-r))\quad(1\le r\le D_h(m)).                \tag{1}
$$
To attain it pick one base value per coordinate and take all points whose support of deviations has integer name less than $B_h(L)$. Take $U$ spanned by these rows. Thus the extremizers can be nested at every rank. To compute the answer, find the first forbidden low-weight integer by binary search and sum complete lower-bit blocks. Neither grid enumeration nor a search through subspaces is required.

The weight identity follows because the evaluations on the whole grid are injective on the coefficient space. Indeed, restrict each coordinate to two values and interpolate separately. The zero set of a subcode is given by membership of the evaluation row in the annihilator of its coefficient space. Its complement is the subcode support. This also gives a nested chain of extremal subcodes by taking annihilators.

## 2. Two inequalities on integers

For $p\ge q\ge0$, [SCHUR, Section 1](SCHUR.md) gives
$$
 F_h(p+q)\le F_h(p)+F_{h-1}(q),                                  \tag{2}
$$
with $F_{-1}=0$. For clarity, induct on $p+q$ for all $h$, extending to arbitrarily many binary digits. At $q=0$ or $h\le0$ the claim is immediate. Write $p=2s+\alpha,\ q=2t+\beta$ with binary remainders. Split each sum into even and odd terms. Since $s+\alpha\ge t+\beta$ and $s\ge t$, induction gives a lower bound $F_h(s+t+\alpha+\beta)+F_{h-1}(s+t)$ for the right. This equals the left unless both remainders are one. Then use $|j+1|\le |j|+1$ for $j=s+t$ to see that the bound is at least the left.

For weights $a_1\ge\cdots\ge a_l\ge c\ge1$ and $p+q\le2^l$, the needed weighted inequalities are
$$
 W_a(p+q)\ge W_a(p)+cW_a(q),\qquad
 W_{1/a}(p+q)\le W_{1/a}(p)+c^{-1}W_{1/a}(q).                    \tag{3}
$$
The reciprocal is taken componentwise. Append as many copies of $c$ as needed without changing the sums. Induct on $p+q$ simultaneously for all such lists. At $q=0$ there is equality. At $p=q=1$ use $a_1\ge c$ and the reciprocal comparison. Use the same parity split, deleting the first weight to obtain $a'$, so $W_a(p)=W_{a'}(s+\alpha)+a_1W_{a'}(s)$. The first right side of (3) is at most
$$
          W_{a'}(s+t+\alpha+\beta)+a_1 W_{a'}(s+t)
$$
by induction, since both smaller pairs have smaller sum for $p+q>2$. When both remainders are one, the displayed quantity is at most $W_a(p+q)$ because increasing the integer $s+t$ by one multiplies its individual weight for $a'$ by at most $a_1$. One bit is set, and only weights at least one are removed. Other remainders give equality in this last comparison. Taking reciprocal weights reverses all the inequalities, including the one-step comparison. This proves (3).

## 3. The extremal downward family

For a family $\mathcal D$ of subsets closed under taking subsets, $b=|\mathcal D|$, we have
$$
 |\{S\in\mathcal D:|S|\le h\}|\ge F_h(b),\qquad
        \sum_{S\in\mathcal D}\prod_{i\in S}a_i\le W_a(b).           \tag{4}
$$
For the first inequality split according to membership of $m$. The sizes are $p\ge q$, since deleting $m$ embeds the upper slice in the lower slice. Induction and (2) suffice. For the weighted statement, let $H=2^{m-1}$ and $w=W_{(a_1,\ldots,a_{m-1})}$. Induction gives an upper bound $w(p)+a_m w(q)$. If $p+q\le H$, (3) gives the result. Otherwise set $s=H-q,\ t=H-p$. Then $s\ge t$ and $s+t\le H$. Complementing all $m-1$ bits gives
$$
 w(H)-w(H-j)=\left(\prod_{i<m}a_i\right) W_{(1/a_i)_{i<m}}(j).
$$
The reciprocal inequality in (3) at $(s,t)$ with $c=a_m$ says exactly
$$
           w(H)-w(p)\ge a_m(w(q)-w(p+q-H)).
$$
This yields the desired bound also in the overflow case. At $m=0$ both statements are immediate. In particular the same prefix of $b$ subsets minimizes the low layers and maximizes the weighted size. Counting only the number of supports would miss unequal multiplicities.

## 4. From the grid to the family and back

Take any $E\subset X$ of evaluation rank at most $L$. In a degree-compatible monomial order on all exponents, keep a monomial exactly when its restriction to $E$ is independent of earlier restrictions. The selected exponents form a downward set. Indeed a dependence multiplied by a monomial stays a dependence on earlier monomials. The polynomial $\prod_{z\in A_i}(T_i-z)$ vanishes, so all selected exponents are below $n_i$ in that coordinate. There are $|E|$ selected monomials because the full grid admits point interpolation.

Let $\mathcal D$ be the family of supports of the selected monomials. It is downward, and the square-free monomial on each support is selected too. At most $L$ supports have size at most $h$. The number of selected exponents with a given support $S$ is at most $\prod_{i\in S}a_i$. Applying both parts of (4) yields $|E|\le W_a(B_h(L))$.

Conversely translate the chosen base values to zero. Translation preserves the space of all multiaffine polynomials of degree at most $h$. For any downward family of allowed supports, monomials with supports outside it vanish on all allowed points. The remaining square-free monomials are independent there, by testing a single point of each support having entries equal to fixed nonzero alternatives on that support. Ordered by inclusion this is triangular with nonzero diagonal. Taking the prefix of length $B_h(L)$ proves (1).

## 5. A homogeneous consequence with a different budget

Assume $1\le h\le m$, every alphabet contains zero and all lengths equal $n$, put $a=n-1$. Use only the $\binom mh$ monomials of degree **exactly** $h$. Replace $F_h$ by $F_{=h}$ counting exactly $h$ bits and define $b=B_{=h}(L)$ using that count. The largest closure of a subspace of dimension $L$ is
$$
        \sum_{j<h}\binom mj a^j
               +\sum_{\substack{0\le S<b\\ |S|\ge h}}a^{|S|}.       \tag{5}
$$
Subtract this from $n^m$ with $L=\binom mh-r$ to get every generalized weight. For $A_i=K=\mathbb F_q$, divide each such weight by $q-1$ for the projective square-free code. In fact zero never contributes to homogeneous support and every nonzero scalar orbit contributes either zero or all its points.

To prove (5), repeat the downward-set argument with at most $L$ supports at layer $h$. For every $j>h$, the $h$-shadow of its $j$-sets has size at most $L$. By the Kruskal–Katona theorem, initial segments of $j$-sets in the binary ordering minimize that shadow, which is itself initial. This follows by iterating the ordinary one-step theorem, see [Serra and Vena v1, Theorem 1 and the paragraphs following it](https://arxiv.org/pdf/2305.10152v1#page=2). The largest initial segment with the required shadow consists precisely of the $j$-sets less than $b$. Indeed the largest $h$-subset of a $j$-set is given by its $h$ most significant one bits. If the first forbidden $h$-set is $b$, those bits have integer value at least $b$ whenever the $j$-set is at least $b$. When there is no forbidden $h$-set all layers are allowed. This proves (5) since all supports in each layer have the same weight. To attain it include every support below layer $h$ and every support less than $b$ in the higher layers, including layer $h$. The resulting family is downward. Using zero as base and testing actual $h$-sets gives the exact requested rank.

The homogeneous assumptions matter. In particular the zero-free torus for exact degree is a different problem. For unequal lengths, shadow counts alone need not maximize weighted size within a layer. For example take five sets containing zero of sizes $(5,5,3,3,3)$, $h=3,L=3$. A four-set would contain four triples, so only the triple weights differ once all smaller supports are included. The first three triples in binary order are $123,124,134$ with total weight $32+32+16=80$. Taking $123,124,125$ gives $32+32+32=96$. Thus changing (5) just by putting the unequal weights on the same sets would give an incorrect answer.

## 6. Verification

Run `python3 -B cartesian.py | diff -u cartesian.log -` with Python 3.10 or later. [Program](cartesian.py), [output](cartesian.log). It checks the two weighted interval comparisons, all downward families through five coordinates against several unequal weight lists, and independently enumerates closures by row reduction on six small actual grids. The program also computes the full projective cubic hierarchy for six coordinates over the four-element field. It uses integer arithmetic for the formulas. No PIR communication conclusion relies on executing a particular code-search package.
