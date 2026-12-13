# An exact quadratic-direction step by odd forests

For every $t\ge0$ put $m=2t+1$, $w=2m=4t+2$. Take an odd prime $p>w$ and any record field $K=\mathbb F_{p^e}$. With Boolean addresses of length $w$, **degree two in the directions and degree $2t$ in the residual suffice**, with one scalar at the translated site. In this one-sided setting $w\le 2+2r$ is necessary for residual degree $r$, even with arbitrary replies at the translated site. Thus the step is sharp at these parameters. Its polynomial mixes degrees. It does not obey the single scaling law of [NEWTON](NEWTON.md).

We give the construction over any field of characteristic zero or prime $>w$. No computation bounds are needed. When used on blocks it gives a communication tradeoff, not a subquadratic logarithm of total communication at two servers. It also yields a simple geometric decay step with no asymptotic slack for a prefix chain if the characteristic can grow. The graph and degree precedents used in deciding to pursue this approach are listed in [CHOICES](CHOICES.md).

## 1. A finite forest identity

Use one variable $Y_{ij}$ for each unordered pair of distinct vertices of $[w]$. For a graph $B$ let $Y^B$ be the product of its edge variables and $\partial B$ the set of its odd-degree vertices. An **odd forest** here is a simple forest all of whose vertices have odd degree. We will construct a symmetric linear combination
$$
                P(Y)=\sum_{F\ {\rm odd\ forest}} c_F Y^F
$$
such that
$$
    P({\bf 1}+Y)=1+\sum_{|\partial B|\ge m+1} d_B Y^B.             \tag{1}
$$
Equivalently the total mass is 1 and every nonempty subforest $B$ with $\le m-1$ odd vertices has zero containment sum $\sum_{F\supseteq B}c_F$. Parity makes the thresholds equivalent. Forests of different sizes are allowed but **every** input monomial has odd set $[w]$. All powers in each individual edge are at most one.

### Weighted graph test

We work with formal polynomial identities. For a finite color set $I$ use indeterminates $\mu_i,\nu_i$ and a symmetric array $Z_{ij}$ including the diagonal. Split each color into two signed colors $x=(i,\sigma)$, $\sigma=\pm1$. Set
$$
 w_x=(\mu_i+\sigma\nu_i)/2,\qquad
 K_{xy}=1+\sigma\tau Z_{ij}\quad(y=(j,\tau)).
$$
In this proof $K_{xy}$ denotes a kernel entry. Write $\int f=\sum_x w_x f(x)$ and $L=\int 1=\sum_i\mu_i$. For an abstract graph $F$ define
$$
 T(F)=\sum_{x:V(F)\to I\times\{\pm1\}}
                 \ \prod_{i\in V(F)} w_{x(i)}
                   \prod_{ij\in F} K_{x(i)x(j)} .
$$
Labels can repeat. Disjoint union means multiplication. Let $O_d$ denote the ideal of terms of total $\nu$-degree at least $d$. Expand the kernel factors at their constant 1. A chosen subgraph $B$ contributes $Z$ on its edges, $\mu$ at even vertices and $\nu$ at odd vertices, summed over ordinary colors. Consequently it is enough to produce, for every odd $m$, a linear combination of $T(F)$ on odd forests of exactly $2m$ vertices equal to
$$
                              L^{2m}+O_{m+1}.                     \tag{2}
$$

Here and below the coefficients are independent of the color set. For clarity on the converse in this test, use $2m$ colors and take the coefficient in which every color occurs once, with $\nu_i$ at the prescribed odd set and $\mu_i$ elsewhere. Read also the monomial in $Z$ for a particular retained labelled subgraph. Only bijections contribute. Dividing by $(2m)!$ therefore gives exactly its coefficient in the average over all vertex labellings of the forest combination. The analogous constant-edge coefficient is 1 by (2). This proves (1) from (2), as the factorial is a unit. The test uses no analytic property of a real measure.

## 2. The stronger induction statement

Put
$$
 M(x)=\int K_{xy}\,dw_y=L+\sigma (Z\nu)_i,\qquad
 S=\int M=L^2+\nu^T Z\nu,\qquad
 D(x)=M(x)^2-S .
$$
The integral notation means the same finite weighted sum, here in the indicated argument. We allow denominators in $L$ for the proof. Work in the formal $\nu$-adic expansion, or truncate after any needed order.

For every one-variable polynomial $f$ there is a homogeneous forest combination $P_m[f]$ on $2m$ vertices such that
$$
                    P_m[f]=L^{2m} f(S/L^2)+O_{m+1}.              \tag{3}
$$
Here $P_m[f]$ denotes an expression in weighted homomorphism sums, not the edge polynomial of (1). Taking $f=1$ gives the required case. Only the Taylor coefficients at 1 through degree $(m-1)/2$ matter. Thus one may use formal series at 1, truncated to that degree, as $f$. For $m=1$ use $f(1)S$, a single edge.

All expressions are homogeneous in the weights $\mu,\nu$ with one degree per vertex. In proving (3) we may normalize $L=1$ **after** taking any indicated derivative. Formally divide all weights by the original $L$, which is independent of $\nu$. Rescaling and then clearing the unit $L$ in this localization recovers the polynomial identity. The filtration degree is unchanged by the normalization.

Two observations about (3) will be useful. In a signed function write its even and odd parts as $a_i+\sigma b_i$. The even part of $D$ has order at least 2 in $\nu$ and the odd part order at least 1. For $j$ even, $D^j$ has parts of orders at least $j,j+1$ respectively. For $j$ odd they have orders at least $j+1,j$. Integrating an odd part introduces an extra $\nu$. In particular at $L=1$ the following two quantities have order at least $j$ for even $j\ge2$:
$$
                    A_j=\int D^j,\qquad B_j=\int M D^{j-1}.
$$
In the second expression use that $M$ has parts of orders 0 and 1. The same order bounds hold before normalization.

## 3. Using exactly the available vertices

Fix odd $m>1$ and assume (3) for all smaller odd indices. We claim that **both** $u(S)A_j$ and $u(S)B_j$ can be represented at $L=1$ modulo $O_{m+1}$ on exactly $2m$ vertices, for any series $u$ at 1 and every even $j$ with $2\le j\le m-1$. Proceed in decreasing $j$. Put $l=m-j$, positive and odd.

First, $B_j$ itself is a combination of odd forests with $2j$ vertices. Use one integrated center, one leaf for $M$, and expand $D^{j-1}=(M^2-S)^{j-1}$. Every $M^2$ attaches two fresh leaves, and every $S$ adds a disjoint edge. The center has odd degree. Multiply by $P_l[u]$. The new error has order $\ge(l+1)+j=m+1$.

For $A_j$ use the first variation of $P_l[g]$ in the vertex weights, in the direction
$$
                     \dot w_x=w_x D(x)^j .
$$
The direction uses the old weights and is held fixed in taking the coefficient of the variation parameter. The kernel stays fixed. Combinatorially, sum over a marked vertex of each forest. At that vertex attach zero or more pairs of fresh leaves and add disjoint edges, expanding $(M^2-S)^j$. This adds exactly $2j$ vertices, preserves odd degrees and introduces no cycle.

On the two unsigned coordinates for a color, if $D^j=a_i+\sigma b_i$, then $\dot\mu_i=\mu_i a_i+\nu_i b_i$ and $\dot\nu_i=\nu_i a_i+\mu_i b_i$. Their orders are at least $j,j+1$. Thus the derivative of an $O_{l+1}$ term is $O_{m+1}$, even when a derivative first loses a factor of $\nu$. This also holds for the localized expressions by the quotient rule. Since $\dot L=\int D^j$ and by symmetry $\dot S=2\int M D^j$, differentiating **before** setting $L=1$ gives the representation
$$
          2(l g(S)-Sg'(S))A_j+2g'(S)\int M D^j + O_{m+1}.        \tag{4}
$$

### Triangular elimination of the higher orders

At $L=1$, $M$ is the unique square root of $S+D$ with constant term 1. Over series in $S-1$ write, formally in $D$,
$$
            M-\sqrt S
             =\sum_{h=2,4,\ldots}
                       (a_h(S)D^h+b_h(S)M D^{h-1}).               \tag{5}
$$
Indeed the basis term for an odd power $i$ starts with $\sqrt S D^i$ and the one for an even power is $D^i$. One can eliminate each power successively since $\sqrt S$ is a unit. All square roots here can be computed by coefficient recursion, dividing only by 2. For (4) multiply (5) by $D^j$ and integrate. The extra terms other than $\sqrt S A_j$ are series multiples of $A_{j+h},B_{j+h}$. They have already been obtained at this vertex count in the descending induction, or are of order at least $m+1$ and are discarded. Hence (4) realizes
$$
                 \big(2l g(S)+2(\sqrt S-S)g'(S)\big) A_j
                             \pmod {O_{m+1}} .                    \tag{6}
$$
Only coefficients of the bracket through degree $(l-1)/2$ in $S-1$ are needed. As $2(\sqrt S-S)=-(S-1)+O((S-1)^2)$, the linear transformation on these coefficients is triangular with diagonal $2l-i$ at powers $i=0,\ldots,(l-1)/2$. Every diagonal entry is positive and at most $2m$, hence invertible. Solve for $g$ to get any requested $u$ in (6). This proves the claim. When using a truncated $g$ one uses that chosen polynomial throughout (4), including its actual derivative.

Finally $S^m$ is attained by a matching. Integrating (5) without the extra $D^j$ shows that $S-\sqrt S$ is a series combination of $A_h,B_h$. Every series multiple of it can therefore be attained on $2m$ vertices to the required order. Since $S-\sqrt S$ has a simple zero at 1, write
$$
             f(S)=f(1) S^m
               +\frac{f(S)-f(1)S^m}{S-\sqrt S}\ (S-\sqrt S)
$$
using a series coefficient regular at 1. This proves (3) by induction. All uses of series were finite modulo the indicated order. The divisions and factorial in the graph test are valid under the stated characteristic assumption. The forest polynomial is multiaffine of total degree at most $2m-1$.

## 4. Translation and physical messages

For $w$ single bits $x_i$, set $\lambda_i=(-1)^{x_i}$ and $\delta_{ij}=\lambda_i\lambda_j$. In a product indexed by an odd forest, replacing an edge variable by $\delta_{ij}$ times the variable gives the same multiplier $\prod_i\lambda_i$ for every forest. Consequently
$$
 \begin{aligned}
        P(Y+\delta)
          &=\left(\prod_i\lambda_i\right) P({\bf1}+(\delta_{ij}Y_{ij})_{ij})\\
          &=\prod_i\lambda_i+\sum_{|\partial B|\ge m+1}
                       d_B\,Y^B\prod_{i\notin\partial B}\lambda_i .
 \end{aligned}                                                     \tag{7}
$$
Each remaining target factor uses at most $m-1=2t$ positions. This is residual degree $r=m-1$ in the original Boolean bits. Every smaller character can be handled by setting some $\lambda_i=1$ and using the corresponding masks, including singleton and constant directions.

For an actual protocol on $N$ records take $b=\lceil(\log_2 N)/w\rceil$, with $N\ge2$, and label records by $w$ binary blocks of length $b$ with zero padding of the database. For frequency $s$ take $\lambda_i=(-1)^{s_i\cdot x_i}$. These product characters are a basis by Walsh orthogonality, since the number of padded addresses is invertible in $K$. Use one mask $Y_u\in\mathbb F_p$ for each frequency $u$ on at most two nonzero blocks. In (7) read the entry on edge $ij$ at the frequency restricting $s$ to these blocks, even when some entries coincide. The identity is polynomial and survives this substitution without any independence assumption. Its shift is exactly $\lambda_i\lambda_j$.

The client samples the whole mask uniformly. One site receives its translate by the actual character vector, the other receives the original mask. The shifted site returns the sum of the polynomials in (7) weighted by the database's Walsh coefficients. The unshifted site computes the remaining terms grouped by their target frequency and returns the list of coefficients. These operations use no hidden target information. The client evaluates the unshifted list at $x$ and subtracts it from the shifted scalar. This gives the requested record for **every** seed, error zero. Both full-view TV distances are zero separately for each fixed database and pair of targets, by the permutation of the uniform query and deterministic replies with fixed scheduling. There is one physical round and no setup.

Write $M_j=\sum_{i=0}^j\binom wi(2^b-1)^i$, $U=M_2$, $V=M_r$. Each query has $U$ prime symbols. The two downloads are one and $V$ native $K$ words. For $m=1$ the residual list can be included as written. The transmitted lengths with dense messages and with whole-word packing respectively are
$$
       C_{\rm bit}=2\lceil U\log_2p\rceil+\lceil e\log_2p\rceil+
                         \lceil eV\log_2p\rceil,\qquad
       C_{\rm native}=2\lceil U/e\rceil+1+V                       \tag{8}
$$
with whole-word width $\lceil e\log_2 p\rceil$ bits. At $w=6$ the degree pair $(2,2)$ gives order $N^{1/3}$ for fixed $p>6$ and fixed $e$. Larger $w$ gives a worse balanced tradeoff but an exact degree step with a quadratic dictionary, independent of $p$ beyond the stated condition.

## 5. Matching upper limit on the width

Consider any finite abelian query group, with the degree of the direction as a function of $w$ Boolean point bits bounded by $k\ge1$. Here degree means representability by sums of group elements times squarefree bit monomials of size through $k$. It suffices that for one particular set of $k$ positions the alternating sum over them be constant in the other positions. This holds by cancellation for degree at most $k$. Assume
$$
                 f(x)=A(Y+\delta(x))+B(Y,x)
$$
with arbitrary $A$ and degree at most $r$ in $x$ for each fixed $Y$ in $B$. The output field is arbitrary. If $f$ is the indicator of the all-ones address or any function with nonzero full monomial, then
$$
                         w\le k+2^{k-1}r .                        \tag{9}
$$
This refines the $2^k r$ test of [GLOBAL §1](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/GLOBAL.md) when $r$ is large. Keep the better of both when applicable.

For $w>k$ write $x=(a,z)$ where $a$ comprises the $k$ indicated bits. Split its values by the two signs in the alternating sum. Let $l=2^{k-1}$. For either list $a_1,\ldots,a_l$, the function
$$
       A\left(Y+\sum_{i=1}^l\delta(a_i,z_i)\right)
                                 -\sum_{i=1}^l f(a_i,z_i)
$$
has degree at most $r$ separately in every $z_i$ by holding the other shifts fixed and using them in the base mask. Hence on the diagonal it has degree at most $lr$ in $z$. The two sums of directions on the diagonal differ by a **constant**, so shift one of the base masks by that constant and subtract. The $A$ terms cancel, leaving the alternating difference of $f$ in the $k$ bits, whose full monomial in $z$ is nonzero. This proves (9).

For worst-target failure at most $\epsilon$ on a uniform mask the same proof holds if
$$
                       2 l\, 2^{l(w-k)}\epsilon<1 .
$$
Indeed that many pointwise tests without $\epsilon$ suffice, each at a translate of one uniform base mask. The stated error bound is sufficient, not a claimed optimal one. For $k=2$ and $r=2t$, (9) gives $w\le4t+2$, exactly attained in (7). The product character in (7) has nonzero full monomial since the characteristic is odd. This is a limitation on one scalar at the translated site with the given degree restriction at the other. It gives no lower bound for unrestricted protocols.

## 6. Many-site consequence and limits of the chain

Let $n=\lceil\log_2 N\rceil$, $U=1+n+\binom n2$, and use a fixed prime $p>n+3$ in the protocol for this $N$. One can take $p<2(n+3)$ by Bertrand's postulate. At a Walsh degree bound $d>0$, pad the support of each character with constant factors to the least $w=4t+2$ with $w\ge d$. Include the constant and the singleton frequencies in the common list. By (7) the cap becomes $2t=2\lceil(d-2)/4\rceil$. This is the least even cap allowed by (9). For $d=1,2$ the new cap is zero. After the first step the cap is even, and thereafter half the cap changes from $h$ to $\lfloor h/2\rfloor$. Thus $J=2+\lfloor\log_2\lceil(d-2)/4\rceil\rfloor$ steps starting at $d=n>2$ suffice, and $J=1$ for $n\le2$. Equivalently $J=\log_2 n+O(1)$.

Use the prefix construction of [CODE-CHAIN §2](CODE-CHAIN.md) with subtraction in the residual. Write $g_0(x)=X_x$, let $A_j$ be the shifted scalar for the Walsh expansion of $g_{j-1}$, and put $g_j(x)=g_{j-1}(x)-A_j(Y_j+\delta(x))$. Here the indexed symbols $A_j$ refer to site replies, distinct from the moment notation in §2 above. Site $j$ sees all earlier raw masks and the current shifted mask and can compute this answer. The last site sees the raw masks and sends the constant $g_J$. The client adds every answer. For $U_j=jU$ through $J$, $U_{J+1}=JU$, each site receives $U_j$ prime symbols and sends one $K$ symbol. The messages are simultaneous, the masks are independent, the local views are target-independent on each fixed database, and the sum telescopes for each seed. Total costs are
$$
 \sum_{j=1}^{J+1}\lceil U_j\log_2p\rceil+(J+1)\lceil e\log_2p\rceil
 \quad\text{bits},\qquad
 \sum_{j=1}^{J+1}\lceil U_j/e\rceil+J+1
 \quad\text{words of width }\lceil e\log_2p\rceil .
$$
This gives no reduction to two physical sites. In particular, putting two successive prefix views at a single site lets it difference a raw and a translated mask.

## 7. Reproduction

[forest.py](forest.py) computes the actual orbit masses in the induction for every $f=(S-1)^i$, $0\le i\le(m-1)/2$. In (5) the coefficients obey $a_h(S)=a_h(1)S^{1/2-h}$ and $b_h(S)=b_h(1)S^{1-h}$ by substituting $D/S$ in the square root. Independently, the checker counts all retained edge subsets by rooted tree recursion, then forgets the root and isolates. The total low-order mass must be one on the matching of size $i$ and zero elsewhere. This follows by expanding $L^{2m-2i}(S-L^2)^i$. For widths $2,6,10,14,18$ these checks pass at $p=19,1009$. At width 18 and $p=1009$ they cover 301 low-order types and 19,367,424 choices counted with multiplicity across five basis polynomials.

At width 6 the coefficient **per labelled graph** is $3/8$ on the six stars, $-1/8$ on the sixty unions of a three-leaf star and an edge, and $5/12$ on the fifteen perfect matchings. Their masses add to 1. The nonempty low-order subforests possible are a single edge and a two-edge path, with sums $2(3/8)-16/8+3(5/12)=0$ and $3/8-3/8=0$. This specific formula also works at $p=5$ without a factorial division. The separate labelled check tests the polynomial and a dense database of 64 entries over each prime field with $p=5,7,17$, two explicit masks per field and all 64 targets. At $p=7$ there are 22 prime symbols per upload and $1+22$ per download pair. This is 189 dense bits or 67 three-bit symbols. See [forest.log](forest.log) for the other counts. The test uses deterministic masks for replay. The protocol uses uniform masks.
