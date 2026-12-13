# Sharp price of aligning many public addresses

[BOTH](BOTH.md) uses $m$ public words and hides $\lfloor l/m\rfloor$ binary positions from the left query at each of them. Could one align exponentially more words on the **same** array by clever choice of all the pads?

Consider the directed product mask of [GRID](../pir-galactic-boolean-round/GRID.md). Keep the $p$ varying row positions disjoint from the $l$ varying column positions. For all fixed public words $u$ in a set $\mathcal U\subseteq\{0,1\}^p$, use the **same** array of right pads $B(y)$, one arbitrary matrix of $p$ by $l$ bits for each $y\in\{0,1\}^l$. Look at just the indicated part of the left queries
$$
                L_u(y)=B(y)+uy^\top .
$$
This ignores any distinguishing information elsewhere. Let $m=|\mathcal U|\ge1$ and $Y$ be uniform. Then
$$
          \sum_{u\in\mathcal U} H(Y\mid L_u(Y))\le l,\qquad
          \sum_{u\in\mathcal U}|\mathrm{im}(L_u)|\ge m2^{l-l/m}.             \tag{1}
$$
The first inequality works for arbitrary laws of $Y$ with $H(Y)$ in place of $l$ and the deterministic array fixed.

For a prefix of the public word, condition on the corresponding earlier rows $C$ of the left matrix. The two possibilities for the next row are $A=B_i(Y)$ and $A'=B_i(Y)+Y$. Together they determine $Y$. Thus
$$
 H(A\mid C)+H(A'\mid C)\ge H(Y\mid C).
$$
By determinism both are functions of $Y$, so
$$
 H(Y\mid C,A)+H(Y\mid C,A')\le H(Y\mid C).
$$
Sum down the public binary tree and discard unused leaves. This proves the entropy bound. For uniform $Y$, $\log_2|\mathrm{im}(L_u)|\ge l-H(Y\mid L_u)$, so AM–GM proves the second. Equivalently the product of the $m$ image sizes is at least $2^{(m-1)l}$. When $l$ is a multiple of $m$, assign $l/m$ columns to each $u$, setting $B_{:j}(y)=u y_j$ on its columns. For any one $u$ the assigned columns vanish and each remaining column reveals its bit. This gives equality throughout. An extra common matrix shift can make the pad uniform on any one member of the array. For general $l$ the product bound is still attained by splitting the columns as equally as possible.

One can allow a randomized way of generating the array. Freeze it before counting the distinct left queries in that array. In particular, the first inequality is **not** valid simply omitting the array from the conditioning if $B$ is a fresh independent uniform matrix. The per-array image-size lower bound still applies. It applies to the count of complete left queries because the different public words themselves distinguish them. Counting many different left queries does not prove the corresponding actual answers have high joint entropy.

There is a coordinate-free variant over the binary field. The rows need only be indexed by a binary decision tree for the tested public words. At a branch the two corresponding functions of $Y$ must jointly determine $Y$ given the prefix. Determinism conditional on the frozen array gives the same proof. For an algebraic analogue on $q>2$ symbols, pairwise reconstruction alone only bounds the sum at a node by $q/2$ times its uncertainty. Already for one row with $Y=(y_1,y_2)$ over a field with at least three elements, the three functions $y_1,y_2,y_1+y_2$ achieve the $3/2$ factor under a uniform law.

**Consequences.** In a bound based on sending whole left answers on these arrays and charging for their distinct queries, the factor $m2^{-l/m}$ in (4) of BOTH is optimal up to rounding for this product mask. This is a limit on that proof, not a PIR lower bound by itself. In particular it supplies no contradiction to the nine-position scheme in GRID. With $l=3$, four public words do not even give one whole free bit each. In the $q$-ary nine-block construction the shares of a block are split indicators, not arbitrary independent database target bits. One cannot treat all $9(q-1)$ indicator positions as free target positions for (2) of BOTH. Formula (1) applies unchanged on genuinely binary, disjoint row and column slots.

[Exact check](alignment_check.py) exhausts every array for two row bits and two column bits. It verifies both inequalities over every nonempty row subset without evaluating floating point logarithms.
