# Testing dense reuse at actual endpoints

Use [BOTH](BOTH.md). We now require **no** locality of the recovery functions in the visible coordinates. Either side can mix the entire database, use a new factorization at every endpoint, and change the selected readout at every partner. The two-direction property of the statistic there is still needed. A consequence is a necessary condition on **actual access to a subdatabase** by the right response, independent of the choice of binary affine row bases.

## 1. The point test

Take $p$ tag bits and $l=n-p$ hidden bits. Give each of the $D=2^p$ tags $t$ an independent uniform binary table $G_t$ indexed by the hidden bits. At a reference right object $\rho$, the probe $Z_t$ uses $u=(t\oplus v_{\rm out},0)$. Thus the target has exactly tag $t$. All probes use just the **same** right message. For any fixed $S\subseteq[D]\setminus\{t\}$ the test in BOTH applies with $m=|S|+1$. On varying the hidden word, the $S$ probes can all be computed on success given $G_{-t}$ and the aligned left answers. The $t$ probe then decodes the required independent bits.

Define
$$
            L(D,d)=\sum_{j=0}^d\binom{D-1}j,\qquad
            \gamma=L(D,d)\delta_{d+1},                             \tag{1}
$$
where $0\le d<D$, $\delta$ is as in (4) of BOTH, and $\xi_{d+1}\le 1/2$. Let $h_{t,S}(\rho,g)$ be the entropy of $Z_t$ conditioned on $Z_S$ over the remaining uniform table $G_t$, at fixed $G_{-t}=g$ and fixed query and tapes. Then
$$
       \mathbb E_{\rho,g}\ \max_{|S|\le d} (1-h_{t,S}(\rho,g))_+
                                                    \ \le\gamma.   \tag{2}
$$
Indeed (4) applies separately and the maximum is at most the sum. This permits **changing the inspected subset with the true query**, the frozen coins and the other data. The subsets are not picked after looking at the unknown table. If only $M$ candidate subsets are ever needed at this $t$, replace $L$ by $M$ when they are fixed in advance. The estimates for (2) also hold with the contrasts in [CONTRAST](CONTRAST.md) at the larger test cost specified there.

Call a block accessible to the test at parameters $\rho,g$ if for some $|S|\le d$ we have
$$
 h_{t,S}(\rho,g)=H_{G_t}(Z_t\mid Z_j,\ j\ne t).                   \tag{3}
$$
For example, all the other $Z_j$ on this fiber may be determined by those $d$ values. Write $\omega_t$ for the probability that the block is accessible. The entropy chain gives
$$
                \boxed{b_R\ \ge\ \sum_{t=1}^{D}(\omega_t-\gamma).} \tag{4}
$$
Indeed at a fixed query the answer determines all probes. In the entropy chain on them further condition on the other probes and the other data before estimating each term. For parameters obeying (3) this conditional entropy is at least one minus the maximum loss in (2). On the remainder it is nonnegative.

Here are useful hypotheses implying (3).

* If changing $G_t$ at fixed other data can produce at most $d+1$ distinct right messages, at most $d$ of the other probe functions separate all their distinct joint values. Repeatedly pick a function distinguishing two tuples not separated so far. The number of classes increases at least once per step. This version is nonlinear, subject to the edge statistic of BOTH.
* If the right answer after fixing the other blocks and the query is affine of rank $\le d$ in $G_t$, and the $Z_j$ are affine contractions of the answer, choose any basis of the linear parts of the **other** probes. All those probes are determined by that basis. More generally only the dimension of the affine span of the joint off-block tuple as $G_t$ varies matters. A large local computation need not imply a large such dimension.
* With binary affine answers on both sides and arbitrary decoding, for uniform databases linear recovery may be assumed with no larger **average** failure. On an edge lacking the requested unit in the two row spaces, pair along a kernel vector which changes the requested bit. Any decoder has error at least $1/2$ there. On the remaining edges choose any actual affine recovery. The proof of (4) uses only average error over these databases. This also applies with small failure probabilities in the protocol. For the contrast test with a restricted database use the same reduction on that linear sublibrary and its uniform distribution if the structural assumptions hold for the chosen new split. With nonbinary data representations on bits we make no automatic affine recovery claim.

In particular for binary affine answers, a low **projection rank of the right answer on tag $t$** suffices. This condition has nothing to do with the sparsity of a particular row chosen for one target. It is invariant under arbitrary changes of basis at either site. If the right answer is an arbitrary encoding enabling a family of actual linear probes, one can work directly with their rank on the block. A count of the names of all potential rows would not suffice for this conclusion.

## 2. Scale of the obstruction

For example, assume the individual errors and TVs are $\le N^{-5}$, grouping one bit at a time. Put $k=d+1\le n^{1/2-\theta}$ for fixed $0<\theta<1/2$, and take
$$
                 p=\left\lfloor\frac{n}{16 k^2}\right\rfloor.
$$
Then $\log_2 L(D,d)\le \log_2 k+dp\le\log_2 k+n/(16k)$, and for large $n$,
$\lfloor(n-p)/k\rfloor\ge 7n/(8k)$. Thus if $\log_2(b_L+1)\le n/(4k)$ then $\gamma=o(1)$, even after accounting for every term in (1). Whenever a fixed positive average fraction of tags is accessible,
$$
                   \log_2 C\ \ge\ \lfloor n/(16k^2)\rfloor-O(1)
$$
in this case or if the left answer is already larger. For constant conditional dimension this is a polynomial cost in $N$, despite allowing the other answer to be dense. Conversely if $\log_2 C=O((\log n)^2)$ almost all these tag blocks must, on average, have larger conditional dimension unless another hypothesis fails.

A useful setting with a **much smaller subdatabase per tag** takes
$$
 a=\log_2 n,\qquad d=\lfloor a\rfloor,\qquad k=d+1,\qquad
 p=\lceil 2a^2\rceil,\qquad l=\lceil16 k^2 a^2\rceil .
$$
Here $p+l<n$ and one freezes the other label positions, testing any such slice. In detail, choose all untested target positions to be a fixed word, and extend the requested public share there by that word XOR the corresponding right share. This is allowed in BOTH and gives the same estimate, with all other records fixed. If $\log_2(b_L+1)\le 1.1a^2$, then $\gamma=o(1)$. Thus if in addition $\log_2(b_R+1)\le 1.1a^2$, almost every tested right-query and tag pair needs more than $\lfloor a\rfloor$ independent directions on the block in the affine setting. More generally one can reduce $p$ toward the proposed log right width and pick $l$ just above $k(dp+\log_2(b_L+1)+O(\log n))$ when (3) of BOTH is small enough. This test uses the original query graph, not a protocol recompiled on the slice.

The most useful case for (2) is often the following linear statement. Form the matrix whose row $j$ is the contribution at this real right query for tag $j$, with columns restricted to the $t$th table. Except on probability at most $\gamma$, its row $t$ **does not belong to the span of any $d$ other rows**, over the binary field. Otherwise $h_{t,S}=0$ for such a list. If the restriction has rank at most $d$, the $t$th row therefore admits a dual vector supported only in that block that kills **all other probes**. If many tags have such a private direction, they give a diagonal submatrix after blockwise column operations. This is another proof of (4) in the binary case. The proof works even when every pair of off-diagonal blocks has nonzero entries. In contrast, suppose a single scalar aggregate of all tags is reused identically at every probe. Then any other probe determines the $t$th one, contradicting (2) for $d=1$ at small $\gamma$.

## 3. What still escapes

The projection-rank hypothesis is substantive. A short bank of dense random linear combinations can have full projection rank on every large subdatabase. Moreover a system of independent tests on small lists, taken in isolation, cannot establish a joint width of $D$. For example let $15$ probes be the $15$ nonzero columns of a binary four-dimensional simplex generator, each acting on the same four-bit XOR of all tag words. Then at any fixed other tags every one probe has a fresh bit of entropy relative to any one other probe. Yet there are just four transmitted bits, and two other probes can determine the selected one. More generally, for any $d$, Vandermonde columns of length $d+1$ over a sufficiently large binary extension have every $d+1$ columns independent. Apply them to the same sum of all independent length-$(d+1)$ vectors and return one nonzero binary linear projection of each field-valued probe. Even for the binary projections any $d+1$ probes are independent when all but a single input block are fixed, while the whole tuple is determined by $(d+1)\lceil\log_2(D+1)\rceil$ bits. This is a counterexample to **dropping the accessibility hypothesis from an argument based only on (2)**. It is not an implementation of a PIR edge. The true alignment conditions over many seeds can be stronger than this necessary entropy test.

[The finite check](banks_check.py) separates these cases and tests the real common alignment on both the point tags and the contrast tags.
