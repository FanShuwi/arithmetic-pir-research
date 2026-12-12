# Ordered slots at the interpolation threshold

This is an elementary interpolation lemma. It is used twice below, once as a stand-alone improvement to a row-polynomial ingredient, and once **without** a field extension in the actual PIR pass. References to R are to [Ragavan, v2](https://hexagonmath.org/pdf/2612.01006v2).

## The lemma

Over $K=\mathbb F_2$, put $V=K\oplus K^d$, $H=0\oplus K^d$ and $v_b=(1,b)$ for $b\in\{0,1\}^d$. At each $b$ take the following tensors in $V^{\otimes l}$:

* put $v_b$ in each slot outside $S\subseteq[l]$, $|S|\le t$,
* in every slot of $S$ put a freely chosen standard basis vector of $H$.

For $l\ge d+2t$, **all these tensors for all centers are linearly independent**, including the different orderings of the exceptional slots. In particular there is a multilinear functional $L$ on $l$ copies of $V$ that takes value $\prod_i b_i$ on the unperturbed tensor and zero on each tensor having $1\le |S|\le t$ exceptional slots. By expanding around $v_b$, this functional on $((1,b_1'),\ldots,(1,b_l'))$ recovers $\prod_i b_i$ whenever at most $t$ of the input *vectors* $b'_j$ differ from $b$.

**Short proof by paired positions.** To test a particular ordered pattern with center $a$ and $s\le t$ exceptions, reserve a distinct clean partner for each exception, and $d$ further clean positions, one for each center coordinate. This needs $2s+d\le l$ positions. Write $D_{j,c}(X)=X_j+(1+c)X_0$ for $c\in\mathbb F_2$. This linear form on $v_b$ tests $b_j=c$, and on an exceptional basis vector it tests whether its label is $j$.

For a desired exception of label $j$ use $D_{j,1+a_j}$ there and $D_{j,a_j}$ at its partner. Use $D_{j,a_j}$ on the additional observer for coordinate $j$, and $X_0$ elsewhere. The product of these forms tests one slot at a time. Its value on the specified tensor is one. Any tensor passing the test needs an exception in every pair because the two requirements on the same bit conflict. With at most $s$ exceptions the observers therefore see the true center, which must be $a$. Then every pair has the exception in the prescribed position with the prescribed label. Thus this test isolates the chosen ordered tensor among **all** patterns with at most $s$ exceptions.

In a nontrivial dependence take a nonzero term with the largest number of exceptions and apply its test. This is impossible. Equivalently, sorting by the number of exceptions gives a unit triangular matrix of product tests. Back substitution constructs the functional. [Jets.lean](Jets.lean) proves the reservation, isolation and absence of any nontrivial additive dependence for this matrix with arbitrary finite slot and label sets.

**Second proof and threshold calculation.** For a fixed center the indicated tensors are a subset of the product basis given by $v_b$ and the standard basis of $H$. Write a hypothetical relation as $\sum_b T_b=0$, with $T_b$ in their span.

Induct on $t$. For $t>0$ choose any two slots and contract them against $\alpha\otimes\beta-\beta\otimes\alpha$ for arbitrary linear forms $\alpha,\beta$ on $V$. Each term with no exceptional slot in this pair dies. Every surviving term has at most $t-1$ exceptions on $l-2\ge d+2(t-1)$ slots. The induction hypothesis makes the contraction of each $T_b$ zero separately. Testing all coordinate forms gives invariance of $T_b$ under this transposition, also in characteristic two. The pair was arbitrary. Thus each $T_b$ is symmetric. This is automatic at $t=0$.

In the product basis at $b$, a symmetric $T_b$ has a single coefficient $c_{b,\gamma}$ for each exception-count vector $\gamma\in\mathbb N^d$ with $|\gamma|\le t$. The basis for the symmetric subspace here consists of **orbit sums with every distinct word counted once**. No division by the order of a symmetric group is valid or needed.

Pair the relation with each degree-$l$ word of dual basis vectors in the original coordinates $(X_0,X_1,\ldots,X_d)$. Dehomogenize the corresponding monomial by $X_0=1$. The pairing with the orbit sum for $(b,\gamma)$ is precisely the coefficient $[Z^\gamma]f(b+Z)$ of this monomial $f$. This follows by deciding in which ordered slots to take a $Z_i$ and in which to take a constant. Padding by $X_0$ permits every monomial of degree at most $l$. Consequently
$$
\sum_{b,\gamma} c_{b,\gamma}\,[Z^\gamma] f(b+Z)=0
\quad\text{for all }\deg f\le l .
$$
For every center $a$ and every $|\nu|\le t$ take
$$
f_{a,\nu}(X)=\prod_{j=1}^d(1+X_j+a_j)\,
               \prod_{j=1}^d(X_j^2+X_j)^{\nu_j}.
$$
The degree is at most $d+2t$. At $b$ there are no terms below degree $|\nu|$, and the part of degree $|\nu|$ is $[a=b]Z^\nu$. Descending from $|\nu|=t$ proves that every coefficient is zero. This includes the induction base. $\square$

The length $d+2t$ is the sharp threshold for **all** the stated jets to be independent when $d\ge1$. Indeed, at $l=d+2t-1$ the space of ordinary translated jets has dimension $2^d\binom{d+t}{t}$. The polynomials $X^A\prod_j(X_j^2+X_j)^{\nu_j}$ for squarefree $X^A$ and arbitrary $\nu$ form a triangular basis by their distinct leading monomials $X^{1_A+2\nu}$. Those with $|\nu|>t$ give zero jets. Total degree $\le l$ omits at least the basis term with $A=[d]$, $|\nu|=t$, so there is a nonzero relation among the ordinary jets. If $l\ge t$, the corresponding orbit sums at each center yield a relation of the ordered kind. For smaller $l$ use monotonicity of the ordered independence property under adding a slot when $l\ge t$. For $l<t$, the tensors at a single center already span all of $V^{\otimes l}$. Equivalently for $t\le l<d+2t$ one can use the same triangular count directly.

This sharpness concerns arbitrary prescribed jets. It is stronger than required for the one prescribed AND functional. For instance the latter exists for $(d,t,l)=(2,1,3)$ even though the 28 ordered constraints have rank 26.

## Consequence for R's open slope question

For $h\ge2$, use $t=h-1$ and $1\le d\le h-1$. Take $l=d+2t\le 3h-3$ and substitute the slots $(1,Z_1^{2^j},\ldots,Z_d^{2^j})$ into $L$, $0\le j<l$. At a Boolean translate $b+Z$ each slot is $v_b+(0,Z_1^{2^j},\ldots,Z_d^{2^j})$. Every surviving nonconstant term uses at least $h$ perturbed slots. Its total degree has those distinct binary positions and hence weight at least $h$. The constant is $\prod b_i$. The degree is $<2^l$ and the entry degree is at most $l$. This recovers the small-row hypothesis of [R, Proposition 6.5](https://hexagonmath.org/pdf/2612.01006v2#page=50) with $3h-3$ in place of $\lceil\Lambda h\rceil+h-1$.

Using R, Corollary 6.37 and Lemma 6.9 unchanged gives a word family with $m-1<6h-6+2\log_2 D$. Proposition 6.5 therefore gives a row polynomial for $D$ rows with
$$
\log_2\deg P\le(3h-3)+\log_2 D+(m-1)<9h+3\log_2 D,
\qquad \deg_{\rm entry}P\le D+3h-3 .
$$
For $h=1$ just take the product. These numerical bounds improve the small-row ingredient and the coefficient of $h$ in R's bounds. This gives slope $9$ in R's Definition 5.4, which allows $A\ge1$. Proposition 5.21 requires $A\ge10$, so one cannot simply cite it with $A=9$. Also a terminal answer cap $3\log_2 D+O(1)$ could now dominate the upload. The separate [affine-chart pass](UPPER.md) handles both points.

## Calibration

[jet_check.py](jet_check.py) constructs the ordered constraints directly by binary elimination, solves for one functional when possible and expands the resulting polynomials under every Boolean translate. The finite tests include a sharp full-rank threshold and non-sharp AND examples. They are separate from the preceding proof.
