# A test on the actual PIR edge, with a varying split for every summand

All logarithms here are binary. Let $N_0=\prod_{j=1}^k D_j$ independent bits be indexed by $(i_1,\ldots,i_k)$. A protocol on a larger database may restrict to a product sublibrary by fixing the other data to zero. Use coordinate row spaces in $\bigotimes_{j=1}^k\mathbb F_2^{D_j}$. The target row $e_I$ is a pure product. Use the same conventions over any field when considering linear data over it.

## 1. Probability bound

In a one-round scheme let $A_q$ and $B_p$ be the row spaces accessible at the respective endpoints. Each depends only on that role's query, with dimensions at most $s_0,s_1$. The roles may change their spaces arbitrarily with the query, and public fixed affine offsets can be ignored. Suppose each whole query marginal has TV at most $\eta_\sigma$ between any two targets. Let $I$ be uniform on the product library. Consider the event that **some** decomposition
$$
           e_I=u+v,\qquad u\in A_q,\ v\in B_p                \tag{1}
$$
has partition rank at most $t$ on at least one contribution. The choices can be made after seeing the entire edge and the target. Since $e_I$ is pure, both ranks are then at most $t+1$.

Put $h=(t+1)\max(s_0,s_1)$ and $W=[16(k+h+1)]^{40^k}$. By the [two-list lemma](SEPARATION.md),
$$
 \Pr[\text{event}]\le 2W\sum_{j=1}^k D_j^{-1}
                          +\eta_0+\eta_1.                   \tag{2}
$$
For $k=3$ one can use $W=h+h(2h+1)$. For $k=2$ the sharper bound is
$$
            \frac{s_0(t+1)}{D_1}+\frac{s_1(t+1)}{D_2}
                          +\eta_0+\eta_1.                   \tag{3}
$$
If the rank bound $t$ is required on a specified side, use $t$ rather than $t+1$ on that side.

Indeed, in each endpoint space select a basis of the span of its elements of partition rank at most $t+1$, **choosing basis elements of that rank or less**. Choose at most $t+1$ split terms per basis vector, giving the two local lists. The lemma makes the event imply a coordinate exception on at least one list alone. A subspace of dimension $W$ contains at most $W$ distinct coordinate vectors. If the query had the law at one fixed target independently of the random target, the exceptional probability for that role would be at most $W\sum_j1/D_j$. Replacing this marginal by the actual one costs at most $\eta_\sigma$. No independence between servers has been assumed. The two-leg proof only needs a column span on the first side and a row span on the second, yielding (3). It also works if the two lists are augmented by the same public core of dimension $c$, using dimensions $s_\sigma+c$. Thus the test can be applied after adding and subtracting a chosen element of that core.

For arbitrary decoding of binary linear replies, if the maximum per-database per-index error is $\varepsilon$, the probability that (1) has **no** decomposition is at most $2\varepsilon$. At a fixed client seed with no span inclusion there is a database direction in the common kernel flipping the target. Pairing databases along this direction gives error at least $1/2$ on a uniform database. This is a statement about the availability of a linear recovery relation at most edges. It does not make a nonlinear decoder syntactically linear. In particular, if the proposed architecture supplies a low-partition-rank split on every spanning edge, the left side of (2) is at least $1-2\varepsilon$. If it only supplies such a split on some edges, (2) bounds their genuine probability. The bound on the event itself also holds for nonlinear answers if the asserted linear certificates use such endpoint-local spaces. We make no deduction of their existence from arbitrary nonlinear answers.

For fixed $k$, $D_j=N_0^{\Theta(1)}$ and $s_\sigma=N_0^{o(1)}$, almost all successful edges require **both** contributions of every decomposition to have partition rank $N_0^{\Omega_k(1)}$ when $\eta_\sigma,\varepsilon=o(1)$. The same conclusion about exclusion of rank $2^{O(a^2)}$ holds with $k$ growing, for example $2\le k\le a/10$ with $a=\lceil\log_2(\lceil\log_2 N_0\rceil+2)\rceil$, dimensions obtained by splitting binary labels evenly, and $s_\sigma\le2^{O(a^2)}$. Indeed $\log W\le40^k O(a^2)=o((\log N_0)/k)$. This addresses mixed, edge-selected and layer-dependent cuts, including very unbalanced trees if the single legs are still sufficiently large. It requires a small decomposition of the **final contribution** over these label legs. A tensor allowed to cross all the label legs in each term need not satisfy this hypothesis.

## 2. Consequences for the permutation proposal

Take a uniform $m$-bit seed $r$, the two queries $\pi_I(r)$ and $r$ for permutations $\pi_I$, the one-bit reply $H(\pi_I(r))X$, and the independent rows of
$$
                      B_r(I,:)=e_I+H(\pi_I(r)).
$$
The four widths are $m,m,1,s$ after padding to $s=\max_r\operatorname{rank} B_r$. Each complete view at fixed database has TV zero, and the sum with the requested row of the second answer is exact for every seed. Runtime is separate, and arbitrary lookup data can be exponential. The test works on the actual witness $H$ regardless of the other possible decodings. With $D_1=D_2=D$ in (3) it yields
$$
        \Pr_{q\ \mathrm{uniform}}[\operatorname{rank}_{D\times D} H(q)\le t]
                  \le \frac{t+s(t+1)}{D}.                    \tag{4}
$$
For $N_0=D^2$, even a single balanced flattening must therefore be almost of full **logarithmic** rank for most seeds if $s=N_0^{o(1)}$. This concerns the reshaped *database coefficients*, not the rank of $B_r$. Equation (2) also rules out low partition rank using a different nontrivial cut in each summand. This includes any readout obtained by adding few separated corrections to a small common public span, or any attempt to take a small linear list of tensor-product component rows at each query and interpolate them into the final left mask.

The conclusion does not rule out the permutation proposal with highly entangled masks. For instance a permutation of all column labels need not respect the split used in a test. The right question is whether **some fixed relabeling** makes the proposed edge contributions cheap across cuts on a non-negligible mass of edges. Choosing a new relabeling after seeing the edge does not justify (2).

## 3. Limits and transfer

* For any fixed $k$ the same exclusion applies to small **border** partition rank in the correct characteristic. For a tensor over $\mathbb F_2$, [Bik–Draisma–Lampert–Ziegler, Theorem 1.14](https://arxiv.org/pdf/2502.10007v2#page=5) gives actual partition rank $O_k(b^{k-1}\log(2+b))$ if the border rank in their sense is $b$. This is their tensor theorem, which does not require a large characteristic. One can instead apply the list lemma over an extension whenever actual decompositions and (1) are already available there. Nothing here transfers a relation valid only in characteristic zero to characteristic two.
* By [Chen–Ye, Theorem 1.1](https://arxiv.org/pdf/2611.30721v1#page=2), at fixed order the high-rank conclusion implies exponentially small bias of each selected high-rank tensor tested on independent uniform dual inputs on its legs. With a nonzero additive character the bias is bounded by $2^{-N_0^{\Omega_k(1)}}$ for typical edges as above. This concerns random product tests; correct recovery is still demanded on the specified databases.
* The argument tests a proposed route to **short downloads**, with no charge for finding a decomposition. It cannot show a total lower bound for arbitrary PIR. In particular it does not limit the entropy of a dense, rapidly generated high-partition-rank mask, or the low crossing rank of an operation on a larger set of non-label legs. It applies to one-round endpoints and any situation where the stated fixed marginal and local-space conditions are actually met. Interactive queries depending on the database require separate reasoning.
