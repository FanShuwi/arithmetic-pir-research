# Which earlier masks have to change when a target bit changes?

This tests a proposal to reuse information through a sequence of local permutations. It is useful even for noncommuting query transformations, with no prescribed terminal tables. The single-layer disjoint-row comparison is [Ragavan v2, Lemma 5.8 and Theorem 5.9](https://hexagonmath.org/pdf/2612.01006v2#page=37). In that theorem the rows and allowed extensions are specified by the original design. Here the only locality needed is for the **change of one whole query while holding the opposite query fixed**. There need be no rows in the sense of that paper. See [CHOICES](CHOICES.md).

## 1. A finite support test

Let $x$ be an $n$-bit target, and $X$ a database of words in $K=\mathbb F_{2^e}$. Consider an additive identity
$$
        X_x = F_X(x,y)+G_X(x,\pi_x y).                            \tag{1}
$$
Here $y$ is uniform on a finite product of alphabets indexed by $j$, and $\pi_x$ is a bijection to a fixed second space. The first and second sites get $y$ and $\pi_x y$, respectively. The dependence on $x$ in (1) is for the client to evaluate after receiving coefficients. Suppose for fixed second input $G_X$ has Boolean degree at most $s<n$ in $x$. Suppose $F_X$ is a sum of terms
$$
                    x^A f_{X,A,H}((y_j)_{j\in H}),\qquad |A|\le r.
$$
The coefficient functions may be arbitrary, including on wide integer coordinates, and different terms can use different sets $H$. No linearity in $X$ is assumed. Even a high-degree dependence of the messages on $X$ is allowed.

Fix $I\subseteq[n]$ of size $s+1$. Write $x=(t,z)$ on $I,\overline I$, choose $t_0$ once, and use the coupled first inputs
$$
           y(t,z)=\pi_{(t,z)}^{-1}\pi_{(t_0,z)} y .             \tag{2}
$$
For each $j$ let $D_j(I)\subseteq\overline I$ suffice to determine $y(t,z)_j$ from $z$, given $y,t,t_0$. Unchanged coordinates use $D_j(I)=\varnothing$.

**Necessary condition.** If correctness error is less than $2^{-n}$ on every database and target, for each $I$ as above some term at the first site has
$$
                \overline I\subseteq A\ \cup\
                                    \bigcup_{j\in H}D_j(I).    \tag{3}
$$
This is also true for a fixed database equal to one just at the all-ones address if the error bound holds there.

Indeed sum (1) on this database, with (2), over all $(t,z)$. All desired values sum to one. For each fixed $z$ the right input stays fixed across $t$, so $G_X$ sums to zero by its degree. If (3) fails, each first-site term misses some bit of $z$, so each sums to zero too. At every initial $y$ at least one test fails. Each $y(t,z)$ is uniform for its own target, so the average error over targets is at least $2^{-n}$. One may also fix independent public parameters of the sampler if the hypotheses hold uniformly. The identity covers the case of simultaneous answers and a fixed additive reconstruction. It imposes no converse on arbitrary adaptive or nonlinear reconstructions.

A useful specialization assigns a set $S_j$ of at most $c$ bit positions to every first coordinate. If $S_j$ misses $I$, require that coordinate to be unchanged in (2). Otherwise use $D_j(I)=S_j\setminus I$. Suppose in every term at most $b$ members of the list $(S_j)_{j\in H}$ contain any given position. Then
$$
                  n\le r+(s+1)(1+b(c-1)).                        \tag{4}
$$
In fact at most $b(s+1)$ members meet $I$, each contributing at most $c-1$ outside positions. The list may include equal sets on different coordinates. For $s=0$ and pairwise disjoint labels **within each term** this gives $n\le r+c$. Repetition across different terms is free. Conversely, to get $r,s=n^{o(1)}$ with $c=n^{o(1)}$ the indicated maximum $b$ must reach $n^{1-o(1)}$ in this model, or the locality of (2) must fail. This does not lower-bound the number of transmitted bits by that of a previous construction.

## 2. Integer masks and boundary effects

For each coordinate take an independent uniform integer $y_j$ in $[0,B_j)$, with a right translation $y_j+\delta_j(x)$. Suppose $0\le\delta_j(x)\le d_j<B_j$ and $\delta_j$ is any function of the bits at $S_j$. On a fixed schedule the full-view distances at fixed database are zero on the first site and at most
$$
   1-\prod_j(1-d_j/B_j)\le\sum_j d_j/B_j
$$
on the second. This follows by counting the interval intersections. For example, $m$ masks of common shift bound $d\ge1$ and $B\ge m d N^A$ give leakage at most $N^{-A}$. Honest exact algebraic identities have correctness error zero without any wraparound.

For (2) use the ordinary integer differences from the two translations. The locality just stated implies the specialization preceding (4), including when replies can read arbitrary bits of the integers. For the proof take initial pads in $[d_j,B_j-d_j)$ so every translated pad is legal. Each prescribed test fails for at most an $\epsilon$ fraction of the **whole** pad box pulled back by an injection. Thus (3) and (4) still follow when
$$
                2^n\epsilon < \prod_j\max(0,1-2d_j/B_j).
$$
With cyclic masks all changes are permutations and the first bound $2^n\epsilon<1$ suffices. A construction using integer identities on cyclic masks must account for its own wraparound error. This test does not require a ring homomorphism from the masks to the record field.

For explicit per-coordinate encoding the two uploads are $U_L=\sum_j\lceil\log_2 B_j\rceil$ and $U_R=\sum_j\lceil\log_2(B_j+d_j)\rceil$. If both polynomial replies in (1) are sent densely the two downloads are $V_L=\sum_{i\le r}\binom ni$ and $V_R=\sum_{i\le s}\binom ni$ words. This costs $U_L+U_R+e(V_L+V_R)$ bits or $\lceil U_L/e\rceil+\lceil U_R/e\rceil+V_L+V_R$ native words with separate padding. Reading upper bits is permitted but an integer coordinate is charged at full width.

## 3. Sharpness at a scalar second site using nested masks

Take $1\le c\le n$, $r=n-c$, $s=0$. A triangular transformation attains (4) with $b=1$. Allocate one independent fair bit $y_T$ for every rooted tree $T$ on a nonempty subset of at most $c$ of the $n$ distinct labels. The children are unordered. Its set $S_T$ is its vertex set. For a tree with root $i$ and child forest $\mathcal F$ send to the right
$$
                   z_T=y_T+x_i\prod_{U\in\mathcal F} y_U.          \tag{5}
$$
The empty child product is one. At the left send $y$. Order the variables by increasing tree size. Each row is a translation given earlier rows and $x$, so (5) is a permutation. The two full-view TV distances are zero. The second input at a singleton is $y_i+x_i$. A two-node tree with root $i$ and child $j$ has $z_{i,j}=y_{i,j}+x_i y_j$. Applying the target-$i$ and target-$j$ unit transformations in opposite orders to the all-zero input gives different results on that tree. In particular these are genuinely noncommuting permutations for $c\ge2$. Inverting (5) in order shows by induction that (2) changes only coordinates whose trees meet $I$ and each changed coordinate depends only on $S_T\setminus I$ outside $I$.

We prove (1) for all monomials $x^W$, which span all databases. For $|W|\le r$ leave the monomial at the first site. Otherwise start the right answer with $\prod_{i\in W}z_i$ on singletons. Substituting (5), the top term cancels $x^W$. Every residual term has the form
$$
                      x^{W\setminus B}\prod_{T\in\mathcal F} y_T
$$
where $\mathcal F$ is a forest partitioning a nonempty set $B\subseteq W$. Process $|B|=1,\ldots,|W|-r-1$ in increasing order. For a surviving term choose $i\in W\setminus B$ and add to the right answer
$$
              z_{(i,\mathcal F)}\prod_{j\in W\setminus(B\cup\{i\})} z_j .
$$
Here $(i,\mathcal F)$ is the tree with the indicated root and children. It has size at most $|W|-r\le c$. The term selecting all shift parts from (5) is precisely the requested cancellation. Choosing any unshifted part strictly increases the occupied label count $|B|$ and preserves the forest property. After the last correction the entire residual has degree at most $r$ in $x$ and meets the disjointness requirement. This construction works as a formal multilinear identity and has zero error at every seed. The residual is the left polynomial, obtainable by expansion with no target information.

This is a parameter check, not an efficient total. By the labelled tree count (choose a root after the Prüfer code), each upload is
$$
               U=\sum_{j=1}^c\binom nj j^{j-1}
$$
bits. The simultaneous downloads are $V=\sum_{j\le r}\binom nj$ words on the left and one on the right. The two ends together use $2U+e(V+1)$ bits or $2\lceil U/e\rceil+V+1$ full native words. When $r$ is small the query list is very large.

[Program](pivots.py) and [log](pivots.log) construct all trees and build both maps. They check the forest property, expand the saved formulas afresh, test coupled query coordinates, and run all targets and all Boolean database monomials on the selected seeds. For $n=3,c=2$, all 512 seeds give 32,768 basis checks. At $n=4,c=3$ the two uploads are 52 bits each and the downloads are five and one native words. For $e=3$ this is 122 bits unsplit or 42 full words with padding. At zero-based address 5 on the first sampled pair the contractions are 5 and 2, yielding 7. Records are the low three bits of the first SHA-256 byte of their decimal index.
