# Why testing ranks only over the recovered coordinates fails

This is a counterexample to a possible reduction. It is not an obstruction for PIR itself. A second realization on a true simultaneous query graph separates the quantifiers over decoder choices.

## 1. Proposed shortcut and a finite check

Lift a uniform database $X$ to a longer vector $Z$. Suppose $PZ=X$ and each local list is $L_jZ$. One would like
$$
         \dim PW\le c\,\mathbb E_j\dim L_jW\quad\text{for all subspaces }W
       \quad\Longrightarrow\quad
         H(PZ)\le c\,\mathbb E_j H(L_jZ).                         \tag{1}
$$
With the identity on the left the discrete Brascamp–Lieb theorem is exactly the kind of input one can use. But here $P$ is a projection. See [PRIOR](PRIOR.md).

For three bits take $Z=0,e_1,\ldots,e_7$ on the eight inputs in order, $Pe_i$ the binary digits of $i$. Uniformly quotient by the span of one of the 28 different nonzero differences of two input images. Each drops entropy from $3$ to $11/4$. To check any $W$ pass to a subspace $W'$ of dimension $k=\dim PW$ inside $W$ mapping injectively. Among the 28 differences, at most $\binom{k+1}2$ belong to $W'$. Indeed the eight points split into cosets, and a spanning forest of the cliques within cosets has independent differences by affine independence. Thus the number of independent differences in this forest is at most $k$ and concentrating them in one clique maximizes the sum of pair counts. As $k\le3$, the average quotient rank is at least $13k/14$. But $3>(14/13)(11/4)$. The inequality fails even for three fully independent desired bits.

## 2. An unbounded loss using degree two

Let $V$ be the symmetric $N\times N$ matrices over $\mathbb F_2$ and $P$ their diagonal. Put $Z=XX^\top$. For a uniform binary $2h\times N$ matrix $R$ with $h=\lceil 8\sqrt N\rceil$ take $L_R(M)=RMR^\top$. Clearly $PZ=X$ and $H(L_R Z)\le2h$ for every $R$. Nevertheless, for every subspace $W\subset V$,
$$
       \mathbb E_R\dim L_R W\ \ge\ (1-o(1))\dim PW ,               \tag{2}
$$
with uniform $o(1)$. Thus even an order $\sqrt N$ gap in entropy is possible. Both ranks and entropies are for the actual binary field.

**Rank counts inside a section.** Reduce as before to a $k$-dimensional subspace $W'$ with $P$ injective. Use $k$ independent diagonal entries as parameters. On the parameter subset giving rank at most $s$, every $(s+1)$-fold product of distinct parameters equals a polynomial of degree at most $s$. Use the corresponding principal minor. In the determinant expansion, cycles of length at least three cancel with reverse orientations in characteristic two (take the cycle through the first eligible label). Each remaining nonidentity involution has a squared off-diagonal linear form from a transposition, and this square evaluates as a linear form on bits. Thus all other terms lose a degree. Reducing monomials successively, all functions on this parameter subset are spanned by the monomials of degree at most $s$. Its size is at most $\sum_{j=0}^s\binom{k}j$, using the zero convention for $j>k$.

**A fixed nonzero matrix.** Let $M$ have rank $s$. The first $h$ rows of $RM$ are uniform and independent in an $s$-space. Write $m=\min(h,s)$. Their rank is below $m/2$ with probability at most $4\cdot 2^{-hs/4}$. For $j=\lfloor m/2\rfloor$ take a union bound over $j$-spaces, using $\binom{s}{j}_2\le4\cdot2^{j(s-j)}$ for their Gaussian count and probability $2^{-(s-j)h}$ in a fixed one. The Gaussian bound follows from the product formula, with $\prod_{i\ge1}(1-2^{-i})>1/4$ by taking the first three factors and a union bound for the tail. Otherwise each of the last $h$ rows of $R$ must meet at least $m/2$ independent linear conditions for the off-diagonal block to vanish. In particular
$$
              \Pr[L_R(M)=0]\le5\cdot2^{-h\min(h,s)/4}.
$$

Sum this over $M\in W'\setminus0$. For $1\le s\le h$ the terms sum to at most $5\sum_{s=1}^h ((2N)2^{-h/4})^s=o(1)$. For all larger ranks together use $5\cdot2^{N-h^2/4}=o(1)$. With probability $1-o(1)$ the map is injective on $W'$, proving (2). The good matrices $R$ need not be common to all $W'$.

## 3. Putting these readings on real private edges

This shows that a proof trying (1) on *any chosen* complete XOR decomposition of a protocol runs into a genuine ambiguity. The example also has a much simpler decoder. It cannot refute an argument choosing the best decomposition.

Let $N=d^2$, and write a database as a $d\times d$ matrix $D$, vectorization $X$. Take $t=2h$. Let $\iota$ pad a length-$d$ row by zeros to length $t$. Write $T_u X=\iota(u^\top D)$. A public list indexed by $J$ contains pairs of $t\times N$ binary matrices $R_{J1},R_{J2}$. Each server on query $(J,u,v)$ returns
$$
           Y_1=(R_{J1}+T_u)X,\qquad Y_2=(R_{J2}+T_v)X .
$$
For target $(i,j)$ take uniform independent $J,u,v$ and random $g\in\{(1,0),(0,1),(1,1)\}$ with e.g. probabilities $1/2,1/4,1/4$. Send $(J,u,v)$ and $(J,u+g_1 e_i,v+g_2 e_i)$. Each complete query is uniform because each shift is a permutation at fixed $g$. Ordinary deterministic replies thus preserve perfect privacy for every database. Select any $\ell$ with $\ell\cdot g=1$. Add the $j$-th coordinate of $\ell_1Y_1+\ell_2Y_2$ from the two sides. This is $D_{ij}$ on every seed.

Now include extra local terms in the same additive decoder. The client privately chooses any two indices $s,s'\in[t]$ (repetitions allowed) or the option of skipping the term, with positive probabilities obtainable by finite fair bits. To **each** of the two local readings add
$$
                (g_2 Y_1+g_1 Y_2)_s(g_2 Y_1+g_1 Y_2)_{s'} .
$$
The vector in parentheses agrees across the two sides, so correctness and privacy do not change. At every name on either side, both choices of the axes of $g$ and the skip option are supported. The resulting local binary span contains all entries of $Y_1Y_1^\top$ and $Y_2Y_2^\top$ by subtraction. The lift in §2 represents all these readings linearly, including linear terms by using the diagonal. The joint entropy of the chosen readings at a name is at most $2t$.

For all large $N$ a fixed public list of length $2^{\lceil4\log N\rceil}$ suffices for the average rank in (2) to be at least $0.9\dim PW$ at the actual uniform marginal. Indeed take independent uniform entries in the list. For each fixed diagonal-injective $W'$ the average, over a uniform $u$, of the indicator of injection of $L_{R_{J1}+T_u}$ on $W'$ is a number in $[0,1]$ of expectation $1-o(1)$ over an entry. Independent entries, Hoeffding, and at most $2^{O(N^3)}$ choices of $W'$ of dimension at most $N$ give the claim simultaneously. The local readings include these maps, so they also meet the rank bound. No simultaneous injection is claimed for any individual entry.

The four lengths are $\lceil4\log N\rceil+2d$ twice up and $2t$ twice down. The scheme is one-round, zero-error and perfectly private, with a polynomial-size public nonuniform list and direct $O(tN)$ binary server work. This is not a competitive communication bound. Even here a rank test on projected dimensions can pass uniformly while the entropy conclusion fails by a power. Removing the superfluous terms restores the ordinary linear row protocol. A useful strengthening would have to account for choice of representation or charge information beyond the projected ranks.
