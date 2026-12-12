# A sharp test on a sum of original terms

Work over $\mathbb F_2$. The obstruction below uses *the combined coefficient after cancellation*. It allows the two replacements to be different. No answer function is required to be linear in the table bits. It is a statement about preserving a block of the design, under a hypothesis about realizable changes. It does not apply to arbitrary PIR.

## 1. Mixed differences

Write $x$ for the matching positions still visible to the block, $Y$ for all its table entries, and let $\mathcal D_x$ be the actual possible shift vectors when the remaining positions vary. These outside positions may affect the shift but not the local polynomials below. Suppose an original function $F(x,Y)$ used by both roles can be replaced by $G_L,G_R$ satisfying
$$
 G_L(x,Y)+G_R(x,Y+v)=F(x,Y)+F(x,Y+v)
 \qquad(v\in\mathcal D_x,\ \text{all }Y).                      \tag{1}
$$
Thus $K_x(Y)=G_L(x,Y)+F(x,Y)$ is invariant under translations by
$W_x=\langle v+v': v,v'\in\mathcal D_x\rangle$. This follows by comparing the two shifts at a common right argument. It does not condition a privacy law on a target.

Suppose the $x$-dependence of $G_L$ at each fixed $Y$ belongs to a prescribed vector space $B$. For any set $S$ of labels with $\sum_{x\in S} b(x)=0$ for all $b\in B$, it is necessary that
$$
       \left(\prod_{x\in S} D_{w_x}\right)\sum_{x\in S} F(x,Y)=0
       \quad\text{for every }w_x\in W_x,\quad D_w f(Y)=f(Y+w)+f(Y).
                                                                  \tag{2}
$$
In fact the sum in (2) equals $\sum_{x\in S} K_x$, each summand is killed by one factor and the differences commute. Reversing roles gives the other test. Another version allows label-dependent coefficients over any fixed bit coordinate set of the lookup. We only need the scalar test displayed here.

In particular suppose $F=[x=\mathbf1]f(y)$ where $y$ is a linear projection of $Y$ and **each** $W_x$ surjects under this projection. Then any $S$ containing $\mathbf1$ in (2) must have size **strictly greater** than the actual Boolean degree $D$ of $f$ if $f$ is nonconstant. Choose $|S|$ distinct coordinates of one degree-$D$ monomial. The corresponding derivative of $f$ is not zero, since that monomial has a unique residual support under these fixed deletions. Lift each selected coordinate difference to its $W_x$. For degree at most $s<r$ on an $r$-bit label, use an $(s+1)$-cube containing $\mathbf1$. Its size is $2^{s+1}$ and it annihilates that degree. Thus
$$
              s\ge \min(r,\lfloor\log_2 D\rfloor).
$$
This holds with unlimited additional table entries, not only single-position extensions. In a real design, surjectivity holds, for example, when the old nonempty keys are disjoint outside the visible matching bits and use none of the visible bits. Varying the outside positions then gives all activation patterns. More generally the differences of the old activation patterns need only span. Surjectivity on a large list of disjoint *terms* is not being assumed.

## 2. A matching construction for this block, and its cost

Give each of the $m$ old row entries a split copy for every $x\in\mathbb F_2^r$, with formal rows $Z_{j,x}$ and $y_j=\sum_x Z_{j,x}$. At a given label $x$ all the changes are in column $x$, where every binary change vector is possible. This is the full split of a disjoint key by all the visible positions. It is implemented by the Boolean subset tests on those positions and their invertible change to point indicators. Concretely an extension $u_j\cup A$ has change $\lambda^{u_j}\lambda^A$ and the linear combination corresponding to $[x=t]$ changes only slot $t$. When using the tests, row variables may first be treated independently and actual entries substituted afterward.

Expand $f$ on the row sums. Each resulting monomial touches a set $H$ of at most $D$ distinct columns. Its difference vanishes for $x\notin H$. Replace its selector by any polynomial agreeing with $[x=\mathbf1]$ on $H$. Degree $s=\min(r,\lfloor\log_2 D\rfloor)$ always suffices. For $s<r$ a dependency on evaluation of that degree has at least $2^{s+1}$ points. Indeed split a nonempty dependent set along any varying coordinate. Each nonempty half annihilates degree $s-1$ by inserting the corresponding bit indicator. Start with the even-cardinality test for constants. Thus evaluation on $H$ is onto. Solve by binary elimination, or keep the original indicator if $s=r$. Use the same replacement at both roles. Constant terms do not need to be read. This proves sharpness including for a sum of arbitrarily many original monomials with a common selector.

More generally, for a full split and any $F=\sum_M a_M(x)Z^M$, write $H_M$ for the columns touched by $M$. An exact common replacement in $B$ exists iff each $a_M|_{H_M}$ belongs to $B|_{H_M}$. Indeed a function is invariant under all changes in column $x$ iff it has no surviving monomial touching that column. Apply this to $G+F$ at $x$ and interpolate the coefficients separately. Even if separate replacements are allowed, the zero shift is among the possibilities and forces $G_L=G_R$. This is an exact combined-term test, including cancellations; it covers no case with an altered shift model unless its hypotheses are verified.

The full split may cost $2^r$ slots **per** original row before tabulating over addresses, and expansion takes up to $2^{rD}$ choices per original degree-$D$ term. It is not a fast protocol. At $D$ of order $2^a/\operatorname{poly}(a)$ the cap from (2) is already $a-O(\log a)$ for a sufficiently wide visible block. This explains a terminal limit in the projected model. A cap alone is not a count of distinct answers. In particular the argument says nothing about cancellations involving other outside selectors, which are present in actual large designs. A small example in [checks.py](checks.py) makes the degree change under aggregation explicit.
