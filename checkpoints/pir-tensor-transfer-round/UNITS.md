# One binary answer, many partners, and the units of a group algebra

This argument targets the one-bit interface, without an a priori degree bound on any target displacement or on any function computed by a server. It distinguishes the rank at each seed from the dimension of a space that works simultaneously on a set of seeds.

## Interface

Let $G$ be a finite group written additively, abelian in this file. On target $i\in[N]$ take the right query $r$ uniform in $G$ and the left query $r+v_i$. A left answer is $H(r+v_i)X$, one bit, with $H:G\to\mathbb F_2^N$. For each $r$ define the matrix
$$
 B_r[i,:]=e_i+H(r+v_i).
$$
The right answer can send inner products of $X$ with a basis of the rows of $B_r$. Its width is $s=\max_r \operatorname{rank}B_r$ bits. The four lengths are $\lceil\log |G|\rceil,\lceil\log |G|\rceil,1,s$. All logarithms are binary. Selection of coefficients and recovery use $i,r$ and the two actual answers. Uniform translation gives TV zero on each separate full view at any fixed $X$. Every edge is correct. For a 2-group uniform sampling uses fixed fair bits. The algebraic conclusions concern all edges irrespective of the method of sampling. Computation of these tables could be enormous.

A useful version allows arbitrary right answers, as long as the right answer and the target and seed determine all the bits $B_r[i,:]X$. Counting the joint values at each $r$ forces at least $\operatorname{rank}B_r$ bits. An arbitrary zero-error decoder given the one left bit need not have this form. Even with linear right answers it may ignore the left bit on some edges. The statements below concern the displayed $B_r$.

## Elementary abelian displacements

Let $G=\mathbb F_2^m$ and set
$$
 C=\operatorname{span}\bigl(\mathbf1,\ {\rm col}(B_r+B_0): r\in G\bigr)
                  \le\mathbb F_2^N,\qquad t=\dim C.
$$
Use $C^{*2}$ for the linear span of all coordinatewise products of two words of $C$. Write $V$ for the span of the $m$ columns of $[v_i]_{i\in[N]}$.

**Theorem 1.** There is the exact inclusion
$$
 \mathbb F_2^N=V+{\rm col}(B_0)+C^{*2}.                                     \tag{1}
$$
In particular
$$
 N\le m+\operatorname{rank}B_0+1+(t-1)+\binom{t-1}{2}.
$$
If the target-side coefficient columns of the right reply lie in one common space $C_0$ containing $\mathbf1$, one has $\mathbb F_2^N=V+C_0^{*2}$. This implies a square-root communication obstruction for one seed-independent list of $s$ coefficient functions, even with completely arbitrary tables on the servers and arbitrary nonlinear displacement coordinates. A union of $b$ such lists has $\dim C_0\le 1+bs$. For subpolynomial upload and right width this forces $b\ge N^{1/2-o(1)}$. With targets indexed by all $n$-bit strings, if all these columns have Boolean degree at most $d$, one must have $\sum_{j\le 2d}\binom nj\ge 2^n-m$. When $m=2^{o(n)}$, even $2d\le(1-\varepsilon)n$ for fixed $\varepsilon>0$ is impossible for large $n$.

**Proof.** Let the algebra $A$ be the group algebra over $\mathbb F_2$ acting by translations on the vector-valued function $H$, modulo the annihilator of $H$. The map $z\mapsto zH$ is injective on this quotient. If $H=0$, $B_0=I$ and there is nothing to show. Let $J$ be the image of the augmentation ideal. Its elements all square to zero, by commutativity, characteristic two and $g^2=1$ for each group element. Put
$$
 Z=\{z\in J:zH\text{ is constant}\}=\{z\in J:Jz=0\}.
$$
The equality follows by translating $zH$ and using injectivity. In particular $1+J$ is an elementary abelian group and $1+Z$ is an additive copy of $Z$ within it. Extend the homomorphism
$$
    1+z\mapsto (zH)(0),\qquad z\in Z
$$
to a group homomorphism $\mathcal L:1+J\to\mathbb F_2^N$, by basis extension. This map is additive **for the multiplicative group law**.

Write $T_i$ for translation by $v_i$, $x_i=T_i+1$. Choose pivot labels $p_a$ so that $x_{p_a}$ give a basis of the span of all $x_i$ modulo $Z$. Write
$$
 x_i=z_i+\sum_a c_{ia}x_{p_a},\qquad z_i\in Z .
$$
The array of row differences
$$
 (x_iH)(r)+(x_iH)(0)=(B_r+B_0)[i,:]+H(r)+H(0)
$$
is an injective representation of the class of $x_i$ in $J/Z$. Therefore every column $c_{\cdot a}$ belongs to $C$. The coefficients can be obtained by linear functionals on these arrays.

For commuting $y_a$ with $y_a^2=0$ in characteristic two,
$$
  1+\sum_{a\in S} y_a
   =\prod_{a\in S}(1+y_a)\prod_{\{a,b\}\subseteq S}(1+y_a y_b).                  \tag{2}
$$
Indeed a squarefree coefficient on $k$ selected indices counts involutions on them. Its parity is zero for $k\ge2$ by the recurrence $I_k=I_{k-1}+(k-1)I_{k-2}$ and $I_0=I_1=1$. Higher powers vanish. Since $JZ=0$,
$$
 \begin{aligned}
 (z_iH)(0)
 &=\mathcal L(T_i)+\sum_a c_{ia}\mathcal L(T_{p_a})
       +\sum_{a<b} c_{ia}c_{ib}\mathcal L(1+x_{p_a}x_{p_b}).
 \end{aligned}
$$
The first term is linear in $v_i$, since the translations form a homomorphic image of $G$. Finally
$$
 e_i=B_0[i,:]+H(0)+(z_iH)(0)+\sum_a c_{ia}(x_{p_a}H)(0).
$$
Reading each coordinate down the target rows proves (1). In a basis of $C$ beginning with $\mathbf1$ each nonconstant basis word squares to itself, which gives the dimension bound.

The same argument applies on any orbit of commuting involutive permutations by indexing the orbit by the elementary abelian quotient by the stabilizer. More locally one can restrict to targets $I$ with $v_i$ in one coset of a subspace $W$, restrict the right seeds to any coset of $W$ and restrict the database to $I$. A fixed shift of the left table removes the displacement offset. This is a deterministic all-edges restriction, requiring no claim that conditioning arbitrary seeds preserves privacy.

For example, partition the right seeds into classes with distinct target-side coefficient templates. On any affine flat lying within a class, the result controls every subfamily of directions inside a translate of the direction space of that flat. Crossing between classes with an arbitrary decoder need not satisfy any single small-dimensional version of (1).


## Larger exponents

Let $G$ be any finite abelian group with 2-primary part $G_2$ of exponent $2^h$ and generator number $m_2$. Put
$$
 C_0=\operatorname{span}(\mathbf1,\ {\rm col}(B_r):r\in G),\qquad t_0=\dim C_0 .
$$

**Theorem 2.** If $h=0$, $N\le t_0$. For $h\ge1$ define
$$
 b(h)=\max\{k\ge1: 2^{k-1}\le k(2^h-1)\}.
$$
Then
$$
 N\le t_0+m_2+\sum_{k=1}^{b(h)}\binom{t_0}{k}.                              \tag{3}
$$
In particular $b(h)\le h+\log(h+1)+O(1)$ (take $k\ge h+\lceil\log(h+1)\rceil+4$). For bounded $h$, one common dictionary of right target coefficients still requires polynomial communication. With such a dictionary, even $h=O(\log N/(\log\log N)^2)$ excludes $\log C_{\rm total}=o((\log\log N)^2)$. This is a restriction on the exponent **of the 2-part** of the address group.

**Proof.** Sum the $B_r$ over the odd part at each fixed 2-part. The odd multiplicity leaves $e_i$ unchanged, and the translations in the odd part merely permute the summands of $H$. This gives the same interface over $G_2$ with all target coefficient columns in $C_0$. For the trivial 2-part these columns and $\mathbf1$ give the whole space. Otherwise use the pivot construction of Theorem 1 in the corresponding quotient of the group algebra. Write $t'\le t_0$ for the number of pivots. Now every $x\in J$ satisfies $x^{2^h}=0$, and $Z$ still annihilates $J$. Basis extension of $\mathcal L$ could fail. We count generators instead.

Put $y_j=x_{p_j}$, $f(S)=1+\sum_{j\in S} y_j$. In the multiplicative group $1+J$, use
$$
 U_S=\prod_{D\subseteq S} f(D)^{(-1)^{|S|-|D|}},\qquad
 f(S)=\prod_{D\subseteq S}U_D.
$$
For $k=|S|\ge1$ the difference between the products over even and odd $D$ in the first equation is homogeneous of degree $2^{k-1}$ in the $y_j$ before evaluation (or identically zero). To see this use
$$
 P(t)=\prod_{D\text{ even}}\left(t+\sum_{j\in D}y_j\right).
$$
This is additive in $t$. Start with the zero space of subsets and polynomial $t$. On adjoining a generator with sum $a$ replace the current polynomial $Q(t)$ by $Q(t)Q(t+a)=Q(t)^2+Q(a)Q(t)$. This proves additivity without requiring the images of the generators to be independent. For any $j\in S$ the two products are $P(1)$ and $P(1+y_j)$, whose difference is $P(y_j)$. If $2^{k-1}>k(2^h-1)$ every monomial in this homogeneous polynomial vanishes. Hence $U_S=1$ for $k>b(h)$.

The units $1+z_i=T_i f(\{a:c_{ia}=1\})^{-1}$ belong to an abelian group generated by $m_2$ translations and at most $\sum_{k=1}^{b(h)}\binom{t'}k$ units $U_S$. They are 2-torsion. An abelian group with $D$ generators has at most $2^D$ elements of order dividing two when finite, by counting the kernel and the cokernel of squaring. Since $1+Z$ has additive multiplication, the vectors $(z_iH)(0)$ span dimension at most this generator count $D$. The other terms in the final identity of Theorem 1 have columns in $C_0$. This proves (3).

The upper bound in (3) uses no genericity of the shifts. It does not price an arbitrary family of low-rank $B_r$ by $\max_r \operatorname{rank}B_r$ in place of $t_0$. In particular random or combinatorially structured changes of column space with the seed are a real remaining freedom.
