# A scalar on one side in every odd prime characteristic

This addresses the exact one-sided additive model in [TRANSLATIONS](TRANSLATIONS.md). For every fixed odd prime $p$ and every fixed record field $K=\mathbb F_{p^e}$ the optimal **exponent** of total bit communication in that model is $1/p$. The upper bound below is $N^{1/p}2^{O_p(\sqrt{\log N})}$ times the cost of one field word. The lower bound from TRANSLATIONS is $\Omega_p(N^{1/p})$ bits. For $p=3$ the smaller explicit construction in [TERNARY](TERNARY.md) also removes the extra factor. This result concerns a restricted model. It does not improve the order in [TOTAL](TOTAL.md).

The key algebraic fact is the existence of modular weights on unordered decompositions of a frequency. We prove it including an explicit, deliberately loose dependence on $p$. All linear systems and all chain and cochain groups in the proof are over $\mathbb F_p$. Logarithms are binary.

**Subsequent improvement.** [PLANES](PLANES.md) gives a different construction on matrix characters that replaces the factor $2^{O_p(\sqrt{\log N})}$ by a constant at fixed $p$. The sparse binary support result and the marginal lemma below are retained.

## 1. Parameters and required polynomial

Use a positive integer $w$, a finite binary vector space $B=\mathbb F_2^d$ with $d\ge1$, and $A=B^w$. Write $|t|$ for the number of nonzero blocks of $t\in A$. Define
$$
 m_0=p-1,\qquad L_p=2p\binom{p-1}{2},\qquad
 k_0=\lceil w/p\rceil,\quad k=k_0+L_p,\quad
 D=\{t\in A:|t|\le k\}.
$$
For $x,t\in A$, let $\delta_t(x)=(-1)^{t\cdot x}$, using the binary dot product. Thus $\delta_t\delta_u=\delta_{t+u}$, with addition in $A$. Denote by $\delta(x)$ the vector on $D$.

**Claim.** For each $s\in A$ there is a homogeneous polynomial $P_s(Y)$ of degree $p$ on the variables $Y_t$, $t\in D$, such that, formally in $Z,Y$, for every $x$,
$$
 P_s(Y+Z\delta(x))=
 P_s(Y)+Z\sum_{t\in D}\delta_t(x)\partial_t P_s(Y)
                       +Z^p\delta_s(x).                         \tag{1}
$$
The last term uses the actual character, even when $s\notin D$.

Take all multisets of $p$ labels in $D$ summing to $s$. A multiset $T$ gives the monomial $\prod_{t\in T}Y_t$, using multiplicities. Seek weights $c_T$ with sum 1 and with zero marginal on **every** retained multiset of $p-2$ entries. The multiplicity used in a marginal is the number of positional choices with those entries. The marginal on $i$ retained entries for $1\le i\le p-2$ is zero as well. Indeed summing over all ways to retain them via $p-2$ entries counts each choice $\binom{p-i}{2}$ times, nonzero modulo $p$. With $i$ retained entries the product of the other shift characters is determined by $s$ and the retained entries. Taking the weighted sum proves (1).

By finite-dimensional duality, failure to find such weights gives a function $a$ of a $(p-2)$-multiset satisfying
$$
                 1=\sum_{i<j} a((t_l)_{l\ne i,j})                 \tag{2}
$$
on every ordered tuple with $\sum t_i=s$ and every $|t_i|\le k$. In fact the all-ones row would annihilate the kernel of the marginal matrix, so would be a combination of its rows. The rest of the proof rules out (2). If $s\in D$ one can also use $P_s=Y_s^p$ immediately.

## 2. The complex of partial sums

For an integer $h\ge k_0$ write
$$
 X_h=\{(t_1,\ldots,t_p):t_i\in A,\ \sum t_i=s,\ |t_i|\le h\}.
$$
It is nonempty by assigning each nonzero block of $s$ to a single slot in balanced order. Let $\Pi$ be the poset of partitions of the $p$ slots, **excluding** the discrete partition, ordered by merging blocks. It includes the one-block partition. For a partition $\pi$, let $\pi(t)$ list the sums of $t_i$ within its blocks. Use the discrete partition for the empty chain only.

Let $C_j(h)$ be the direct sum over strict chains of $j$ partitions in $\Pi$ of the function spaces on $\pi X_h$, where $\pi$ is the last partition of the chain. Thus $C_0(h)$ consists of functions on $X_h$. Above $m_0=p-1$ the spaces are zero. The boundary $\partial$ deletes one partition at a time with alternating signs starting with $+$, pulling functions back along the merging map when deleting the last partition. Then $\partial^2=0$. Let $E_j$ be the subcomplex of constants, one copy per chain, and $Q_j(h)=C_j(h)/E_j$. The complex $E$ is the augmented chain complex of a cone with apex the one-block partition. It is exact, as is seen by attaching the apex with the boundary sign to chains not yet containing it.

All restrictions from larger to smaller $h$ commute with the boundary and the cyclic permutation $g$ of the slots. For (2), each pair $i,j$ gives a one-vertex chain, the partition merging just those two slots. Its projection determines all other entries. Thus (2) supplies an invariant $f\in C_1(k)$ with $\partial f=1$.

**Restriction lemma.** For $1\le j\le m_0$, a cycle in $C_j(h)$ becomes a boundary at budget
$$
                   h-2p(m_0-j)                                    \tag{3}
$$
whenever this is at least $k_0$. The conclusion holds in $Q$ too. To pass to $Q$, lift a cycle. Its boundary is constant per chain and can be killed by subtracting a constant chain by exactness of $E$. Apply (3) and project back.

We prove the lemma in §§3–5, then use it in §6.

## 3. Sets on which Fourier analysis is exact

Think of a tuple as $w$ columns. Column $a$ is any $p$-tuple of elements of $B$ summing to $s_a$. A box allows a certain set $S$ of columns to vary freely and fixes every other column. Use all boxes for which, in every row,
$$
                  \#\{\text{nonzero fixed entries}\}+|S|\le h.     \tag{4}
$$
They cover $X_h$ by the singleton boxes. Nonempty intersections are boxes, and the family for a smaller budget is a subfamily. Give all boxes a fixed common total order. No equivariance of this order will be needed.

On any box $R$ the complex $C_j(R)$ defined with $R$ in place of $X_h$ is exact at all positive $j$. To see this, take Fourier characters on its free columns, after choosing one origin. The characters are a basis because the groups are binary and $p$ is odd. A character can be specified by a frequency vector for each of the $p$ rows on those columns, modulo common translation. It factors through $\pi R$ exactly when these vectors are equal within every block of $\pi$. Indeed the kernel is generated by simultaneously adding the same element at two rows in one block of one free column. Normalize the characters at the origin to make the pullbacks agree. The summand for this character is the augmented complex of chains of non-discrete partitions refining the equality partition of the frequency vectors. It is either empty in positive degrees or has that equality partition as an apex. This proves exactness.

## 4. Gluing on overlaps with an explicit loss

For $l\ge0$ form $C_j^l(h)$ by taking one copy of $C_j(R)$ for every nonempty intersection $R$ of an ordered increasing list of $l+1$ distinct boxes in the family. The cochain differential $\mathrm d$ takes the alternating sum of restrictions obtained by deleting one box. In degree $-1$ use $C_j^{-1}(h)=C_j(h)$, with $\mathrm d$ the restriction to all boxes. It is injective there. The two operators $\partial,\mathrm d$ commute. At each $l\ge0$ exactness of $\partial$ in positive degrees follows from §3.

For each fixed chain ending at $\pi$, the cochain direction splits over values $b\in\pi X_h$. The summand for $b$ is the augmented simplicial cochain complex of the nerve of the boxes restricted to the fiber $\pi(t)=b$. A list contributes one copy precisely when its intersection contains some lift of $b$. A fiber lost on restriction contributes nothing in the smaller complex.

We show that for $0\le l\le p-2$ the map on reduced cohomology in degree $l$ is zero from $h$ to $h-2p$. The following construction is for one $b$ surviving in the smaller complex.

For column $a$ let $B_a$ be the finite nonempty set of column lifts of its prescribed block sums in $b$. Replace each allowed finite set by the simplex on that set. Every box in the fiber becomes a product with factors either the full simplex $\Delta(B_a)$ or one vertex. Intersections have the same description or are empty, exactly as for the original boxes. Let $U_h$ be the union of these products inside $\prod_a\Delta(B_a)$. The reduced cohomology of this union agrees with that of the nerve, naturally for inclusions of the box families. One elementary verification is to subdivide the product into simplices respecting all faces, and use the double complex of simplicial cochains on all intersections with the alternating restriction differential. For each simplex the boxes containing it form a simplex of indices, so augmentation by the cochains of the union is exact in that direction. Each nonempty intersection is contractible, so in the other direction the only ordinary cohomology is one constant per intersection in degree zero. The two computations identify ordinary cohomology and its constants, and commute with restriction. Equivalently this is the finite subcomplex form of the nerve lemma.

Put $h'=h-2p$. In the product take the polytope $P$ cut out by the $p$ inequalities that the expected number of nonzero entries in each row is at most $h'$. Here each simplex coordinate gives its own distribution on its column. All inequalities are linear and $U_{h'}\subseteq P$ by (4). The smaller union is a union of product faces contained in $P$, each still a face of $P$.

Every face of $P$ of dimension at most $l+1$ is contained in $U_h$. At a relative interior point of the face, its smallest product face has dimension at most $p+l+1$, because the additional tight linear inequalities have rank at most $p$. Thus at most $p+l+1\le2p$ columns have more than one vertex available in this product face. Free all such columns, fixing the other entries. In each row the nonzero fixed entries already count at most $h'$ by feasibility. The enlarged box satisfies (4) at $h$ and contains the whole face in the given fiber.

Now any reduced $l$-cycle in $U_{h'}$ bounds in the nonempty convex $P$. Using cellular chains of the face complex of $P$ gives a filling using only faces of dimension at most $l+1$, hence a filling in $U_h$. This applies also to reduced zero-cycles. The inclusion induces the zero map on reduced homology and, by duality over the field, the restriction induces zero on reduced cohomology. Consequently every $\mathrm d$-cocycle in degree $0\le l\le p-2$ becomes a coboundary after a loss of $2p$ in the budget. For degree zero this says the compatible local values descend from the global functions in degree $-1$ after the restriction.

## 5. Proof of the restriction lemma

Let $z\in C_j^{-1}(h)$ be a cycle. For $j=m_0$ each box already has zero top kernel, so $z=0$. Otherwise choose
$$
 a_0\in C_{j+1}^0,\qquad \partial a_0=\mathrm d z,
 \qquad a_l\in C_{j+1+l}^l,\qquad \partial a_l=\mathrm d a_{l-1}.
$$
Continue to $l=m_0-j-1$. These choices exist by the box exactness, starting with $\partial\mathrm dz=0$, then using $\mathrm d^2=0$. At the last level $\mathrm d a_l=0$ by injectivity of the top boundary. Descend to $l=0$. At each step, after restricting by $2p$, write $a_l=\mathrm d b$ by §4. For $l>0$, replace $a_{l-1}$ by $a_{l-1}-\partial b$. Its boundary is unchanged and it is now $\mathrm d$-closed. For $l=0$, the primitive $b$ is global and $\mathrm d(\partial b-z)=0$, so $\partial b=z$ by injectivity. Exactly $m_0-j$ restrictions suffice. This proves (3).

## 6. The cyclic obstruction

On the quotient $Q_j(h)$, for $j\ge1$, the kernel of $g-1$ equals the image of $\mathcal N=1+g+\cdots+g^{p-1}$, and the kernel of $\mathcal N$ equals the image of $g-1$. Indeed every chain of partitions lies in an orbit of length $p$, except for the chain consisting only of the one-block partition. A preserved chain would have every partition preserved, and an equivalence relation invariant under the regular cyclic action of prime size is given by cosets of a subgroup. The discrete partition is excluded. The exceptional chain has constant functions only, hence is zero in $Q$. On a length-$p$ orbit, identify the summands by transport. The assertion reduces to the facts that cyclic differences give all lists with sum zero and cyclic summation gives all constant lists. Also every invariant quotient vector in positive degree lifts to an invariant in $C$, by lifting one representative on each free orbit and transporting it.

Suppose (2) holds and use the invariant $f$ of §2. Write $z_1$ for its image in $Q_1$. It is an invariant cycle. Set $D_i=g-1$ for odd $i$ and $D_i=\mathcal N$ for even $i$. Thus $D_{i+1}D_i=0$. By successively applying (3) in $Q$ obtain
$$
           \partial z_2=z_1,\qquad
           \partial z_{i+1}=D_{i-1}z_i\quad(2\le i<m_0).
$$
The first further right-hand side is a cycle because $D_1 z_1=0$, and later ones by the two consecutive operators. Restrict all previously chosen chains whenever necessary. The total loss is at most
$$
           2p\sum_{i=1}^{m_0-1}(m_0-i)=L_p .
$$
At the top $D_{m_0-1}z_{m_0}=0$ by the zero top kernel in $Q$.

For $i=m_0,m_0-1,\ldots,3$, having $D_{i-1}z_i=0$, write $z_i=D_{i-2}c_i$ by the kernel identities and replace $z_{i-1}$ by $z_{i-1}-\partial c_i$. Its boundary does not change, and $D_{i-2}$ now kills it. We end with $D_1z_2=0$ and $\partial z_2=z_1$. This also holds directly for $m_0=2$. Lift $z_2$ to an invariant $\widetilde z_2$ in $C_2$. Now $f-\partial\widetilde z_2$ is an invariant constant chain in $E_1$ with boundary 1.

The one invariant apex needs care. The initial $f$ has zero apex entry because $p>2$ and it uses only pair mergers. The boundary of an invariant two-vertex chain also has zero apex entry. All chains ending there occur in free orbits of length $p$, and each has a **constant** coefficient because the one-block projection has fixed value $s$. Each orbit hence contributes $p$ copies of the same signed constant, zero. Thus the invariant constant chain just constructed has zero apex entry. Every other orbit also contributes zero to its boundary by length $p$. This contradicts boundary 1, proves that (2) is impossible, and establishes (1).

## 7. Physical messages and asymptotics

Take $wd\ge n=\lceil\log_2 N\rceil$ and use fixed padding to $A$. Extend the database by zeros. Over $K$ set
$$
 \widehat X_s=|A|^{-1}\sum_{x\in A}X_x\delta_s(x),\qquad
 P_X=\sum_s\widehat X_s P_s.
$$
Here $|A|=2^{wd}$ is invertible in $K$. Character orthogonality follows by pairing on a differing bit, so $\sum_s\widehat X_s\delta_s(x)=X_x$.

Let $m=|D|=\sum_{i=0}^{\min(k,w)}\binom wi(2^d-1)^i$. Draw $Y$ uniformly in $\mathbb F_p^m$. The shifted site receives $Y+\delta(x)$ and returns $P_X(Y+\delta(x))$. The original site receives $Y$ and returns $\nabla P_X(Y)+P_X(Y)e_0$ in $K^m$, with $e_0$ the unit vector at the zero frequency. Subtract its inner product with $\delta(x)$ from the shifted scalar. Equation (1) at $Z=1$ and $\delta_0=1$ prove correctness. The construction requires only solving finite public systems for the weights, with no communication for that computation. The initial database is replicated. There is one simultaneous round and no common secret. Each site receives a uniform vector for every target. Given the fixed database all further local computations, times under a fixed schedule and outputs depend only on that vector. The two complete-view distances are respectively 0 and 0. Correctness error is 0 for every seed.

Each site receives $m$ prime symbols of $\log_2 p$ information bits apiece. Replies have 1 and $m$ extension words. Dense coding of each physical message uses
$$
 2\lceil m\log_2 p\rceil+\lceil e\log_2 p\rceil+
                                    \lceil me\log_2 p\rceil
$$
bits. An interface with whole $K$ words uses $2\lceil m/e\rceil+1+m$ words of $\lceil e\log_2 p\rceil$ bits by packing the two uploads separately.

Choose $d=\lceil\sqrt n\rceil$, $w=\lceil n/d\rceil$. Since $\log m\le w+dk$, we get
$$
 \log m\le n/p+w+(1+1/p+L_p)d=n/p+O_p(\sqrt n).
$$
Conversely the $p$-fold product bound in [TRANSLATIONS §2](TRANSLATIONS.md) applies to the whole scalar model with the same target-only linear decoding on the original side. In terms of upload of $u$ prime symbols to each side and original reply of $V$ extension words, $N\le u+\binom{eV+p}{p}$, giving the claimed lower exponent for fixed $p$. Time here can be large. No part of (1) assumes an efficient construction of the weights or sends a table of them.

For use purely as a degree lemma, take $d=1$ and characters on a subset of the bits. The frequency support of each term on the unshifted side has size at most $\lceil w/p\rceil+L_p$. Label multiplication in (1) is binary even though the scalar protocol works in odd characteristic. The same prime has to be used for the mask additions and the cancellations. Its size is charged in both directions.

## 8. A nontrivial prime-five calculation

[odd.py](odd.py) uses $p=5$, $d=1$, $w=5$ and searches the marginal equations directly at $k=3$, below the conservative sufficient bound. The frequencies of weight at most three use the fifth power. The other weights four and five use orbit sums under permutations of the first four active positions. This group has order 24, invertible modulo five. The code uses orbit **total** weights as unknowns, then divides by the orbit size. Since marginal maps respect the group, zero totals per output orbit suffice. Independently of the search reduction, it expands all retained subsets of size 0 through 3 for each solution, checking the total and all individual coefficients. Permuting the active positions covers the other frequencies. This verifies (1) for every mask including repeated entries in a monomial.

The solutions of weights four and five use 438 and 1,924 terms. For a dense 32-record database over $\mathbb F_{25}$ it evaluates 96 complete decodings. Each site receives 26 prime symbols, and the shifted and original sites return 1 and 26 extension symbols. The physical messages use $61+61+5+121=248$ bits when densely encoded, or $13+13+1+26=53$ five-bit words. Target 23 in the last trial gives $(3,0)-(1,2)=(2,3)$. See [odd.log](odd.log). This small example tests the identities and accounting, with no efficiency claim at that size.
