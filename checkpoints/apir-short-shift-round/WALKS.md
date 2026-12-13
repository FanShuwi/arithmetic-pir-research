# A cost of reconstructing a direction at two endpoints

The question here is whether one can replace a large additive mask by two short descriptions from which the original shift can still be realized. This file tests even a relaxation. Each endpoint may assign a whole vector to its description **and the hidden target**, subject only to a bound on the number of different values as the target varies at fixed description. We allow the two vectors to have completely arbitrary distributions. We do not ask that their values separately be real masks or that the shift still be uniform. Even the difference need only agree after projection onto some of the old coordinates.

We prove a large cost for this type of reconstruction. The theorem also applies outside PIR. It concerns the two descriptions themselves, so there is no assumption of a linear projection of a table, or of simultaneous nonadaptive messages. It is not a lower bound on schemes that just recover the requested record.

## 1. A bound using sums of independent labels

Let $X$ be uniform on a finite set $\mathcal X$ of size $2^B$, and let $d(x)$ have values in a finite binary vector space. Write
$$
 \alpha_t=\max_z\Pr[d(X_1)+\cdots+d(X_t)=z]
$$
for **independent uniform** labels on this set. Here and below logs are binary.

Consider any joint law of $(X,Q_L,Q_R)$. For $i=L,R$ let $Q_i$ have at most $2^{M_i}$ possible values, and let the largest pairwise TV distance between its distributions at different targets be at most $\eta_i$. Let $b_i(q,x)$ be a vector in the same space as $d$. At each fixed $q$ suppose that
$$
                |\{b_i(q,x):x\in\mathcal X\}|\le 2^{r_i}.
$$
It suffices to impose this for labels compatible with $q$. Suppose the event
$$
                  b_L(Q_L,X)+b_R(Q_R,X)=d(X)                       \tag{1}
$$
has probability at least $1-\epsilon$. Put $\rho=1-\epsilon-\eta_L-\eta_R>0$, $r=\max(r_L,r_R)$. **For either endpoint $i$ and every integer $t\ge1$** one has
$$
            M_i+r_i\ \ge\ -\log\alpha_t-t(r+\log(1/\rho)).         \tag{2}
$$
In particular there is no factor $t$ multiplying the allowed probability of failure in the hypothesis. It is the logarithm of the surviving fraction that is charged per step.

**Proof.** Write $P$ for the joint law, $P_i$ for its marginal on $Q_i$, and $U$ for the uniform label law. By convexity of TV,
$$
             \operatorname{TV}(P_{X,Q_i},U\times P_i)\le\eta_i.
$$
Delete the failures of (1). For each side also thin the original law by the factor
$\min(1,U(x)P_i(q)/P_{X,Q_i}(x,q))$ on positive-probability atoms, multiplying the two factors and the success indicator. The mass lost is at most $\epsilon+\eta_L+\eta_R$ by the union bound. Normalize the retained law to $P'$. At both ends
$$
                   P'_{X,Q_i}\le (U\times P_i)/\rho .
$$
Thus the relative entropy in bits with respect to $U\times P_i$ is at most $\log(1/\rho)$. By expanding the log likelihood ratio it is
$B-H'(X\mid Q_i)+D_{\rm KL}(P'_{Q_i}\Vert P_i)$, and the last summand is nonnegative. At the vertex $V_i=(Q_i,b_i(Q_i,X))$ this gives
$$
                 H'(X\mid V_i)\ge B-\log(1/\rho)-r_i.             \tag{3}
$$

Make a bipartite graph with these vertices. Each retained atom is an edge labeled $x$ and weighted by its probability under $P'$. To end on side $i$ after $t$ steps, start on the side of the required parity with its vertex marginal and at every step choose an incident edge proportionally to its weight. Sampling the starting vertex this way ensures that every step has the same edge law, in alternating orientations. Denote the successive vertices by $V_0,\ldots,V_t$ and the traversed labels by $Z_1,\ldots,Z_t$. They need not be independent. Given the current vertex, the next edge is independent of the past. Conditioning on this vertex in each term of the entropy chain rule yields
$$
 H(Z_1,\ldots,Z_t\mid V_0)\ge
           \sum_{j=1}^t H(Z_j\mid V_{j-1})\ge t(B-\log(1/\rho)-r).
$$
On the other hand the two endpoint vectors determine the sum of the $d(Z_j)$ by (1), since each intermediate vector occurs twice. At each pair of endpoints the number of possible ordered label sequences is at most $2^{tB}\alpha_t$ by the definition using independent labels. Hence the conditional entropy is at most $M_i+r_i+tB+\log\alpha_t$. This proves (2). The same proof allows $r_i$ in (3) and at the final vertex to be bounds on conditional entropies under the retained law.

For a protocol one can take $Q_i$ to be the entire local bit transcript, including both directions if needed. If $b_i$ also uses local state that is not determined by the transcript, its description must be accounted for in $M_i$ or separately justified. The lemma does not charge a giant private state as a short message by fiat. Full-view privacy implies the marginal hypotheses on any actual transcript. With fixed lengths or a binary protocol tree of depth $C$, the corresponding support log is at most $C$ per endpoint. With other ways of marking boundaries one can always use the actual support logs.

## 2. An elementary bound for products on disjoint blocks

Take $k\ge2$ disjoint blocks of independent fair bits of lengths $b_1,\dots,b_{k-1},m$, where $b_j\ge m\ge1$. Use the full list
$$
             d(x)=x^{(1)}\otimes\cdots\otimes x^{(k)}
$$
over the binary field, i.e. one product per choice of one position in each block. The same calculation works if this is a linear projection of the desired direction list. Set
$$
              t_*=\prod_{j<k}(b_j-m+1).
$$
Then for $1\le t\le t_*$ one has
$$
            \alpha_t\le (k2^{-m})^t,\qquad
       M_i+r_i\ge t\big(m-\log k-r-\log(1/\rho)\big).             \tag{4}
$$

To prove this, for $1\le l<k$ consider any linear subspace $W$ of dimension strictly less than $\prod_{j\le l}(b_j-m+1)$. A random tensor of the first $l$ blocks is in $W$ with probability at most $l\,2^{-m}$. For $l=1$ this follows by counting. Given a prefix tensor $v$, the allowed last factors $z$ with $v\otimes z\in W$ form a subspace. For the exceptional prefixes on which this subspace has dimension at least $b_l-m+1$, their span has dimension at most $\dim W/(b_l-m+1)$. Indeed each independent prefix in a basis drawn from them contributes a direct subspace of dimension at least $b_l-m+1$ to $W$. Apply induction to the exceptional span. For every other prefix the conditional probability is at most $2^{-m}$, proving the assertion.

Expose the first $k-1$ blocks of each of $t$ labels, obtaining tensors $v_1,\ldots,v_t$. For the rank $R_j$ of the first $j$ tensors, the chance of no increase at step $j$ given the past is at most $(k-1)2^{-m}$ by the subspace bound, since $j-1<t_*$. Consequently
$$
     \mathbb E[2^{-m R_j}\mid v_1,\ldots,v_{j-1}]
                    \le 2^{-m R_{j-1}} k2^{-m}.
$$
Given all the $v_j$, the last blocks are still independent uniform vectors. Their sum with tensor coefficients $v_j$ is uniform on a subspace of dimension $mR_t$. Every particular value has conditional probability at most $2^{-mR_t}$. Taking expectations proves (4).

## 3. Application to the filled dictionary of TOTAL

For simplicity take $N=2^n$ and $k_0=a$ as initial block size, with $a,J,w_j,\nu_j,\beta$ as in [TOTAL §§1–2](TOTAL.md). Let $d_{\rm old}$ be the original binary direction list just before [PAIRS](PAIRS.md). The final list also contains it on the nested constant coordinates. Take $r\le a^c$ for any fixed $c$, and $\rho$ bounded away from zero. For any realization (1) of this list, even just on the tensor projection constructed next, **each side** needs
$$
                  \log_2 M_i \ge \beta a^2-O_c(a\log a).           \tag{5}
$$
This matches the leading term of the filled mask length on this restricted task. With $r=0$ ordinary linear span already forces a large cost in the exact setting. The point of (5) is that even $2^{a^c}$ possible target-dependent reconstruction values per fixed endpoint are allowed, and the joint error and individual leakages need only sum to less than a fixed constant below one.

Here are details of the tensor projection. Embed each child in its parent's first positions. At levels $j$ from $j_1=\lceil(c+8)\log_2(a+2)\rceil$ through $J-1$, split positions $w_{j-1}+1,\ldots,w_j$ as evenly as possible into $\nu_j$ disjoint blocks, one for each pass, skipping inactive levels. By [TOTAL (3)](TOTAL.md), $\nu_j=O(1)$ and the active levels begin at $O(\log a)$. Thus each used block has length $2^{j+\log_2(k_0+1)-O(1)}$ and all positions are real. Take one bit from each block for one key, extending at the corresponding pass, then delete every extra position using downward closure. All choices are present simultaneously in the filled list. Keep one of the first blocks at length only $m=\lceil a^{c+2}\rceil$ and regard it as the last tensor factor. All remaining blocks have length at least $2m$ for sufficiently large $a$. There are $k=O(a)$ factors, and for the $t_*$ in (4),
$$
             \log t_* \ge \sum_{j=1}^J j\nu_j-O_c(a\log a)
                          =\beta a^2-O_c(a\log a).
$$
Indeed the omitted initial levels cost $O_c(\log^2 a)$ in this weighted sum, and the omitted last level and the shortened factor cost $O_c(a)$ more. Restrict all unused bits to constants and sample the remaining labels uniformly. For a worst-case error bound the restriction preserves all the hypotheses. For an average error under uniform full labels one can instead keep the unused bits random, since they do not change the projected sum probabilities. Now (4) gives (5).

One example of the range condition is a proposed substitution of the two old mask vectors by target-dependent vectors at the new endpoints such that, for each fixed description, **all** products of the substituted bits have Boolean point degree at most $a^{O(1)}$. Indeed indicators for particular vector values are linear combinations of those products. Distinct nonempty cells have linearly independent indicators. Their number is at most the dimension of this degree space, at most $(n+1)^{a^{O(1)}}$, whose logarithm is still $a^{O(1)}$. The conclusion also holds if low-degree extensions are provided just on the compatible labels.

In fact in this example it suffices that **all products of length at most $D$** have the degree guarantee, if the dimension bound $R$ on the degree space satisfies $2^{D+1}-1>R$. This covers the mask-degree cap $D_0=2^{J+1}$ in TOTAL for any fixed polynomial in $a$ as point-degree cap. Among the proper subproducts of any $D+1$ coordinates there is a linear dependence, since there are $2^{D+1}-1$ such formal subproducts. Choose an inclusion-maximal support in that relation and multiply by the complementary coordinates. Every other support in the relation misses at least one position of the maximal one. This expresses the full product by shorter ones, using idempotence. Induction reduces all products to length at most $D$, proving the same range bound.

This last example is a sufficient condition for applying the bound. Keeping low degree only for selected final response combinations may behave quite differently. The result does not assume the design F itself is used, does not force a protocol to realize any old masks, and does not limit direct simulations of answers without (1).
