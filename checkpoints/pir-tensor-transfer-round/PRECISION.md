# Unbounded precision can be allowed at adaptive local tests

Which nonlinear responses are covered by the random completion test? A particularly tempting option is to encode the whole database in one real, take very large moduli, choose thresholds adaptively, and then send just one or a few output bits. Counting the characteristic, number of wraps or all leaves of such a procedure as download bits would be incorrect. We give a different test. This also connects the question with the dyadic phase problem for **arbitrary** simultaneous query laws.

## 1. One measurement

Let $x\in\{0,1\}^N$ be uniform. Consider $z=a_0+\sum a_i x_i$, on the line or on the circle $\mathbb R/\mathbb Z$. A measurement labels $z$ using at most $J$ boundary points. The label is constant between successive boundaries. Endpoint values can be arbitrary and the partition can wrap around zero. A measurement of equality to any of $J$ specified points in **any abelian group** is allowed as well, with one default value outside. Assume $J\ge1$.

**Lemma.** For $k\ge 1$, the measurement agrees, except with probability at most $J2^{-k}$, with a function of at most $k+1$ additive measurements modulo $P=2^{\lceil\log_2(32N^2+1)\rceil}$. Each coefficient used in the separate integer sums has magnitude at most $8N$. No bound on the original coefficients or continuity margin is assumed. For $k>N$ simply read the $N$ bits. For counting **level sets of the replacement measurements**, one need not list any real boundaries.

*Proof.* For $1\le k\le N$, take the largest possible minimum separation $\Delta$ of all $2^k$ subset sums on a choice of $k$ distinct input positions, including the empty sum. The metric is ordinary absolute difference on the line, circular distance on the circle, and discrete distance in a general group. Coincident sums count with distance zero. Take positions $H$ whose subset sums are pairwise separated by **strictly more than** $\Delta$, inclusion maximal for this property. Such a set has size less than $k$. For each position write
$$
       a_i=\sum_{j\in H} d_{ij} a_j+e_i,\qquad
       d_{ij}\in\{-1,0,1\},\quad \|e_i\|\le\Delta.                 \tag{1}
$$
For $i\in H$ use the coordinate itself. Otherwise adding $i$ creates two sums at distance at most $\Delta$, exactly one using $i$. This proves (1). In the discrete case with $\Delta>0$, simply predict the default. Condition on all bits except the maximizing $k$ positions: their sums are distinct, so the error bound holds. If $\Delta=0$ every error in (1) is zero. In this case the $|H|$ signed sums $\sum_i d_{ij}x_i$ give the exact result. They are recovered as ordinary integers from the specified modulus.

In the two remaining metric cases take the residual in $[-\Delta,\Delta]$ and round $8N e_i/\Delta$ to an integer $q_i$ in $[-8N,8N]$. One additional sum $\sum_i q_i x_i$ suffices. Its magnitude is at most $8N^2$ and is recovered without aliasing. The reconstructed scalar differs by at most $\Delta/16$ in the relevant metric. For a mistake the true value must be within $\Delta/16$ of some boundary. Given the other bits the $2^k$ values obtained on a maximizing set of positions have separation at least $\Delta>0$. At most one can hit the neighbourhood of any given boundary. This proves the stated bound. The postprocessing can be stored as a finite table even for arbitrary real thresholds. $\square$

For an ordinary halfspace **small integer approximators were already known**. See [the prior comparison](PRIOR.md) for Theorem 2 of De et al. The use here includes a cyclic order with arbitrarily many wraps in its real lift, and comparisons or equality chosen adaptively.

## 2. Trees with many branches

At a B name and fixed coins consider a finite adaptive measurement tree with at most $2^b$ leaves. Contract trivial nodes and take only paths of length at most $b$. This latter condition is automatic for $b$ binary tests but is an additional assumption if only the number of leaves is given. Allow nodes from §1, each with at most $J$ boundaries, and also ordinary finite abelian sum measurements if their total path budget is at most $b$ measured in bits of group orders. One can prescribe arbitrary postprocessing, including entirely different choices at each name. Choose
$$
                    k=b+\lceil\log_2(J/\tau)\rceil ,
                   \qquad 0<\tau<1 .
$$
There are fewer than $2^b$ internal nodes. Substitute the approximations of §1. Use the full-cube error at each original node and an unconditional union bound, including nodes normally reached on a biased distribution. Neither the event of reaching a node nor earlier signs are treated as independent of the input. Whenever all original tests agree the new tree follows exactly the same branches. Hence its answer disagrees on at most a $\tau$ fraction of the words at each name.

The replacement is a tree of abelian sum measurements with path budget
$$
                         h_* = b+b(k+1)\log_2 P .                   \tag{2}
$$
The postprocessing of a sum can be arbitrary. In any simultaneous bit PIR, the request at B is independent of the word. Thus the mean score loss is at most $2\tau$, with **no privacy loss or increase in the original transmitted widths**. This is not a worst-word statement, and no claim is made that the real constants can be recognized by a uniform algorithm. The lemma uses finitely many bounded sums and finite local postprocessing, not free transmission of real numbers.

**Random matchings.** Each level set of the whole new path has a description of length $O((N+1)h_*)$. Record the group cyclic factors, coefficients of the additive tests and the actual outcomes on that path. For a path to correspond to the listed outcomes, satisfying exactly those equations is necessary and sufficient, as an induction through a deterministic tree shows. To count the sets one does not record the instructions at unvisited nodes or how the tree branches on other values. There are at most $2^{h_*}$ leaves, by the product bound on branching. Use the path as the measurement in [LIFTS](LIFTS.md), with $h=h_*$. This applies even to a graph-dependent choice of huge real constants and an arbitrary and different postprocessing at every such tree. In particular $v,b,\log(2J),1/g=N^{o(1)}$ cannot give mean advantage $g$ on typical independent uniform permutations, by taking $\tau=g/8$ and $\eta=g/32$. Here $v$ bounds the unrestricted A answer in bits. The B test budget remains a hypothesis. We are not charging for model-internal measurements as if they had been transmitted.

**Arbitrary simultaneous query graphs.** Suppose $\log_2 C=o((\log_2\log_2 N)^2)$, with $b,\log_2(2J)$ also at most $2^{o((\log_2\log_2 N)^2)}$, and positive constant signed advantage after subtracting both whole-query leakages. Take $\tau$ a sufficiently small constant. Now [TORUS, sections 2–5](TORUS.md) applies with $h=h_*$, with the opposite answer entirely unrestricted. The proof uses only the uniform-word mean at the extraction step (and simultaneous query marginals there), so the approximation does not require correctness on a virtual non-Boolean input. At the new length, a fixed positive power of the original length up to subpolynomial factors, **one short dyadic sum on each side and a gap test on their combined phase** would suffice, with perfect single-server privacy, no error and the same target order. The converse is immediate by using the dyadic sum as a finite abelian test. This is a normal form for this class, not a lower bound for that last dyadic problem. An ordinary one-bit MSB or LSB of a long signed integer linear form modulo a power of two is an arc test on a suitable smaller circle, whatever the length of the integer coefficients.

**Limitation.** A depth-one instruction that first encodes $x$ as the integer $\sum 2^i x_i$ (indices starting at zero) and then runs an arbitrary lookup on that integer can implement any function. If that lookup is a union of $2^{\Theta(N)}$ alternating ranges, $k$ in this lemma no longer has the target small bound. No uncharged arbitrary lookup is admitted as a one-boundary test.
