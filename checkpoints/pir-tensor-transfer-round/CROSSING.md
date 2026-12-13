# Crossing two wires on a real query

This file records the direct transfer attempts, including a change to **target-dependent displacements**. It separates the rank charged to a server for one actual query from the dimension of a wire through which many inputs can be processed in a batch. The obstructions in this file do not preclude arbitrary endpoint-local replies.

## Conditioning the crossing identity

Use a field $K$, a data label $j$, a target $i$, and two auxiliary wires $u,v$. In a two-cut factorization, write
$$
 \delta_{ij}\Omega_{uv}
  =\sum_{k=1}^{R_+} A_{iu,k}B_{jv,k}
   +\sum_{k=1}^{R_-} C_{iv,k}D_{ju,k}.                           \tag{1}
$$
This includes [Euclidean geometry in the asymptotic spectrum of tensors, Theorem 4.1](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf#page=16), with $\Omega=I$. The theorem gives integral coefficients. In a fixed aspect ratio regime, with $N=2^{nt+o(n)}$ and auxiliary dimension $d=2^{nu+o(n)}$, it allows ranks $2^{n\sqrt{t^2+u^2\pm\delta}+o(n)}$. Corollary 6.2 proves sharpness of the common exponent at $\delta=0$, even with border. Here $n$ is the scaling parameter of that theorem, not necessarily the bit length of a PIR index.

The tempting cost per query is $R_+/d+R_-/d$. Even the estimate $\sqrt{t^2+u^2}-u\sim t^2/(2u)$ in the favorable unbalanced regime would require a **uniform** error estimate as the aspect ratio changes. There is a more immediate problem. For any fixed auxiliary contractions $\alpha,\beta$ with $\alpha^{\mathsf T}\Omega\beta\ne0$,
$$
 N\ \le\ \operatorname{rank}_{j,k}\bigg(\sum_v\beta_v B_{jv,k}\bigg)
             +\operatorname{rank}_{j,k}\bigg(\sum_u\alpha_u D_{ju,k}\bigg).       \tag{2}
$$
Contract (1) and use rank subadditivity. At a fixed input pair, the two proposed answer banks recover **every** database coordinate. This remains a counting obstruction if one must losslessly encode the banks nonlinearly: on $N$ independent input bits they distinguish $2^N$ databases. Choosing a random matched auxiliary index just makes the matching serve all targets at once. A degenerate pairing producing zero on some pairs gives no successful edge there. A deterministic projection applied to (1) at a fixed such pair still has (2) if it preserves the full identity.

## Making the right side depend on the label

Replace the left side of (1) by $\delta_{ij}(\Omega_i)_{uv}$. Suppose queries are indices in $[d]$ and privacy is by uniform marginals. For each target, a permutation in the nonzero support of $\Omega_i$ would be sufficient. Use a uniform $v$ and the corresponding $u$. Four widths for binary coefficients and binary data would be $\lceil\log_2 d\rceil,\lceil\log_2 d\rceil,b_L,b_R$ bits if the ranks of the two contracted banks are at most $b_L,b_R$ respectively. Each sends the inner products with an independent row basis of its local bank. Recovery uses the two terms in (1). A nonzero coefficient could be divided out locally in a larger field, charging the bit widths of its actual elements. This has TV zero on each complete view at fixed database and zero error if uniform sampling is exact. For arbitrary $d$, a fair-bit tape of $\lceil\log_2d\rceil+h$ local bits reduced modulo $d$ costs no communication, keeps zero error and gives TV $\le 2^{1-h}$ on the permuted end by comparison to uniform. An unrestricted finite table may cost exponential workspace or time. No free computing or communication of the other auxiliary index by a server is allowed.

There are two restrictions even before dealing with operators.

* Each pair lies in at most $b_L+b_R$ nonzero supports, by the rank of the diagonal in $i,j$ at that pair. More generally if each successful edge can serve at most $b$ independent targets and the queries are distributional, this assertion is made only for the simultaneous identities on the selected supports.
* Here is an elementary support estimate for a matrix $\Omega$ containing a nonzero permutation. Permute to a nonzero diagonal. Use a uniform random ordering of the indices and keep $i$ if it is first among the nonzero columns of its own row. In that order the retained principal submatrix is upper triangular with nonzero diagonal. The expected size is the sum of reciprocal row weights, at least $d^2/\operatorname{nnz}(\Omega)$ by Cauchy. This gives $\operatorname{rank}\Omega\cdot\operatorname{nnz}(\Omega)\ge d^2$. Consequently
$$
     \sum_{i=1}^N\frac{1}{\operatorname{rank}\Omega_i}
                           \le b_L+b_R.                    \tag{3}
$$
Thus replacing the common pairing by low-rank masks, for example sums of few separable phases, also fails. A dense matrix with scattered zeroes is charged for every entry where the identity is usable.

## A displacement attempt using the commutator directly

One may try to use $D$-dimensional *unprojected* operators to avoid summing over intermediate states for each output. If
$$
            A_i B_j-B_j A_i=\delta_{ij}\Omega_i,
                             \tag{4}
$$
then the column of $B(X)=\sum_jX_j B_j$ at $v$ and its row at $u$ are candidate answers. The two local ranks of these banks still have to be counted as in (2), (3). Choosing a different permutation matrix for each $\Omega_i$ looks like a way to enforce selective pairing with no common diagonal.

**Theorem.** If $t$ of the $\Omega_i$ in (4) are invertible, then $D^2\ge 2^t$ over every field. This is independent of the local ranks and the number of other targets.

Order the $t$ corresponding labels. Let $W$ be the span of ordered products of the preceding $B_j$, each used at most once, with later labels on the left, including the empty product. Take $P+B_i Q=0$ with $P,Q\in W$. Both commute with $A_i$. Commuting the relation with $A_i$ gives $\Omega_i Q=0$, hence $Q=0$ and then $P=0$. The dimension doubles at each step. This gives $2^t$ independent matrices in dimension $D^2$. The same proof works for homogeneous operators on a $\mathbb Z/2$-graded space with the graded commutator, by taking homogeneous parts of the relation first. The binary case needs no grading for signs. In this checkpoint the theorem is asserted for the ordinary commutator and this graded variant only.

In particular a full-space binary commutator with a permutation for each diagonal and query states indexed directly by a basis of this space needs at least $N/2$ upload bits per side. A singular support mask with a perfect matching is **not** an invertible matrix. Nor does the argument apply to extraction from a sum of shifted products, projections onto a window of energies, or low rank on only a selected set of states. The rigidity of the operator algebra explains why directly replacing the identity pairing in a finite-dimensional commutator by permutations fails, even though this change evades (2).

## A boundary that matters

In fact an arbitrary binary protocol using a permutation on $d$ query names per target and linear local answers can be embedded into (1) with $\Omega_i$ a permutation. Select linear recovering coefficients on the real edges and set them to zero elsewhere. A first local bank of length $b_L$ gives columns $k=(v,\ell)$ for $1\le\ell\le b_L$, supported at $v$ on the $B$ side. The corresponding $A$ stores the decoding coefficient at $(i,u)$ using the compatible $v$. For the other bank reverse $v,u$ and use $b_R$ columns per $u$. Equation (1) follows on and off the support, with $R_+\le db_L$, $R_-\le db_R$. Local ranks are still at most $b_L,b_R$.

An even stronger sanity check is the three-layer trick. Given any such two-cut identity over $\mathbb F_2$, use a direct sum of an input space, the two intermediate wires, and an output space. Let the first operator take one intermediate wire to the output and the input to the other wire, using $A,C$. Let the second take the input to the first wire and the other wire to the output, using $B,D$. Their commutator has just one possibly nonzero block, namely the input-to-output identity with $\Omega_i$ at $i=j$. Every full operator on the right is singular even when its selected block is a permutation. This realizes the projection loophole explicitly and prevents any inference here of a general PIR lower bound.
