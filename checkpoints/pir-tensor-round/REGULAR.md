# Bounded-degree rational observations in every characteristic above the degree

This strengthens the constant-list, constant-degree part of [FIBERS](FIBERS.md) when the characteristic may be far smaller than the degree of the field extension of functions. We use the small-subalgebra theorem of [Ananyan and Hochster, Theorem B](https://arxiv.org/pdf/1610.09268#page=4). The role of this result is to reduce the **points needed to test derivatives**. Ordinary gradients at a single generic point can miss the target even under our degree hypothesis.

## Protocol consequence

Take the one-round two-server model of [RATIONAL](RATIONAL.md), allowing arbitrary queries, list selection, local postprocessing and decoding. Let $K=\mathbb F_q$ with characteristic $p>D$, where $D$ bounds all database numerator and denominator degrees. Let $b=b_L+b_R\ge1$ be the number of rational observations in a pair of lists and $L_s$ the number of local lists per name, with $L=\max_s L_s$. Under the original error, privacy and uncovered-input assumptions, write
$$
    \rho=1-\epsilon-\zeta_L-\zeta_R-\omega_L-\omega_R
                   -L_L L_R\,\frac{D^b+(2D)^b}{q}.
$$
If $\rho>0$, (R2) of [RATIONAL](RATIONAL.md) holds with $H=\binom{t+k}k$ for a $t$ depending only on $b,D$. More explicitly take $m$ to be a uniform bound from Theorem B for at most $2bD+1$ homogeneous forms of positive degree at most $D$, and take
$$
           t=2b\binom{m+D-1}{D-1}.
$$
No small numerical size of this constant is asserted. If $b,D$ are constant, $q=N^{\Theta(1)}$, $p>D$, $L_s=N^{o(1)}$, and the sum of the errors, TV and uncovered fractions is bounded away from one, then **each** upload is $N^{\Omega_{b,D}(1)}$ even in native elements. This includes fixed characteristic and growing extension degree when that prime exceeds $D$. There is no single-measurement-side hypothesis. The result says nothing about general response circuits involving large formal degrees or many pieces.

Indeed the argument of [FIBERS](FIBERS.md) gives retained mass at least $\rho$ on real target tapes where one pair of lists makes $X_i$ algebraic over the combined measurement field, after trimming by the target-independent dominating laws. Replace the selected rational functions in the proof by **both** numerator and denominator polynomials. Algebraicity persists. The lemma below gives at most $t$ local rows per chart, over one common field, whose two spans together contain the unit row $e_i$. Then the proof of (R2) applies. All samples and field changes below are for the **proof**. Neither the protocol nor its privacy experiment is changed.

## A common formal slice

Let $F_1,\ldots,F_l$ be polynomials of degree at most $D$ in $X_1,\ldots,X_N$, $l\le2b$, and suppose $X_i$ is algebraic over $K(F_1,\ldots,F_l)$. Let $A$ be the same $N$ by $m$ matrix of algebraically independent indeterminates for **every** tape. Work over $\mathcal K=\overline{K(A)}$. Form a list of rows consisting of all vector coefficients of the polynomials
$$
                     (\nabla F_j)(Ay)\in(\mathcal K[y_1,\ldots,y_m])^N
$$
in $y$, for $1\le j\le l$. Here $\nabla$ differentiates in the original $N$ variables before substitution. We claim the span contains $e_i$. The rows coming from each polynomial are local, independent of which other list, partner or target was used. The proof uses only a bounded number of variables $y$.

Work first over $\bar K$. Put all the positive-degree homogeneous components of the $F_j$ and also $X_i$ in one small graded subalgebra given by Theorem B. There are homogeneous forms $h_1,\ldots,h_c$ of positive degrees $w_1,\ldots,w_c\le D$, $c\le m$, forming a regular sequence and generating such an algebra. In the notation $H=(H_1,\ldots,H_c)$ with weights $w_j$, we have
$$
                 F_j=P_j(h),\qquad X_i=B(h),
$$
where $P_j$ has weight at most $D$ and $B$ has weight one. Existence at these weights follows by taking homogeneous components. The $h_j$ may depend on the full tape and on $i$. They will not be used as local rows.

We spell out why we can project after restriction. The common zero set of the $h_j$ has codimension $c$. Thus a general linear subspace of dimension $c$ through the origin meets this homogeneous zero set only at the origin. In projective space this follows by cutting by general hyperplanes down to dimension $c-1$ in the ambient space, starting with a set of dimension at most $N-1-c$. This also covers $c=N$. The first $c$ columns of $A$ give just such a subspace, since the defining forms were chosen over $\bar K$. Writing $h'=h(Ay)$, the $h'_j$ together with $y_{c+1},\ldots,y_m$ are therefore a homogeneous system of parameters in $\mathcal K[y]$. They form a regular sequence since a polynomial ring is Cohen–Macaulay. In particular $h'_1,\ldots,h'_c$ are regular and algebraically independent.

There is a weight-preserving $\mathcal K[H]$-linear retraction
$$
           \pi:\mathcal K[y]\longrightarrow \mathcal K[H],
                         \qquad \pi(P(h'))=P(H).
$$
Indeed lift a homogeneous vector-space basis of $\mathcal K[y]/(h')$ containing $1$ to homogeneous representatives including $1$. They generate the ring as a module over $\mathcal K[H]$, $H_j$ acting by $h'_j$, by induction on degree. The Hilbert series of that quotient equals the series of the ring times $\prod_j(1-z^{w_j})$ by regularity. Thus the generating free module has the same graded dimensions as the ring and the representatives are a free basis. Project to the coefficient at $1$. This also proves the independence used here.

## Integrating only below the characteristic

Suppose a vector $z\in\mathcal K^N$ annihilates all the displayed local rows. Write $\partial_z$ for the directional derivative in the original coordinates. Then $(\partial_z F_j)(Ay)=0$ for every $j$. Define a derivation on $\mathcal K[H]$ by
$$
         \mathcal D H_l=\pi((\partial_z h_l)(Ay)).
$$
This lowers weight by one. The chain rule followed by module linearity gives
$$
                 \mathcal D P_j=0,\qquad \mathcal D B=z_i .
$$
The retraction need not respect products of two arbitrary elements of $\mathcal K[y]$. Only the coefficients $(\partial P_j/\partial H_l)(h')$ are pulled out.

Define an honest substitution on the generators by
$$
             H_l\ \longmapsto\
        \sum_{r=0}^{w_l}\frac{T^r}{r!}\mathcal D^r H_l .
$$
It extends as an algebra homomorphism to all polynomials. For each polynomial $P$ of weight at most $D<p$ its value is exactly $\sum_{r=0}^D T^r\mathcal D^rP/r!$. This follows from the iterated Leibniz formula on monomials, since the total weight bounds the sum of the orders used. We make **no** exponential-series assertion on the higher weights. This substitution fixes all $P_j$ and sends $B$ to $B+Tz_i$.

By algebraic independence of $h$, the original algebraic relation for $X_i$ gives an identity $R(P_1,\ldots,P_l,B)=0$ in $\mathcal K[H]$, with $R(P_1,\ldots,P_l,U)$ nonzero in the indeterminate $U$ after clearing denominators. Applying the substitution to the identity contradicts this nonzero polynomial if $z_i\ne0$, since $T$ is transcendental. Hence $z_i=0$. By duality $e_i$ lies in the original span of local coefficient rows. This proves the claim even when the minimal polynomial of the target is inseparable.

## Calibration and scope

In characteristic eleven, take $t=X_i$ and $Q=x_1x_2+x_3x_4$, and use $f=t^4Q$, $g=tQ^3$. The largest degree is seven. We have $f^3=t^{11}g$, so $t$ is algebraic and is recovered off the zero locus of $g$ on any finite extension by inverting Frobenius. At a single generic point the gradients are proportional, and neither spans $e_i$. Indeed differentiation gives $3f^2\,df=t^{11}\,dg$ there. This shows why ordinary generic-point separability at just $p>D$ would be a false shortcut. On the two-dimensional slice $t=u$, $x_1=x_2=v$, $x_3=x_4=0$, the coefficient of $u^3v^2$ in $\nabla f$ is exactly $4e_i$. This explicit slice illustrates the coefficient test. The lemma uses one generic matrix, so all tapes are covered simultaneously. See `slice_check.py`.

At $D=p$ the example $t^p$ already defeats the ordinary-gradient conclusion on every slice. [INSEPARABLE](INSEPARABLE.md) treats one scalar side separately even at or above this boundary. The upper bound on $b,D$ is used to keep the small-subalgebra constants bounded. It is not legitimate to infer polylogarithmic $t$ from arbitrary polylogarithmic $b$ by Theorem B alone.
