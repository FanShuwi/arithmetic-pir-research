# Simultaneous differences and the price of separating masks

Here a *label* is a point at which the proposed identity must work. It can be a hidden share and need not be the actual PIR address. The first test below is on final identities, the second on attempts to construct them using a small family of common invariants. The tests allow arbitrary permutations. Only the second uses a formal polynomial parameter. They are restrictions on specific constructions. The requirement of separating states is substantial.

## 1. From a single flat to many partial differences

For comparison see [CHOICES](CHOICES.md), [Ragavan v2, Corollary 10.4](https://hexagonmath.org/pdf/2612.01006v2#page=99) and [CODE-CHAIN](CODE-CHAIN.md). If
$$
 f(a)=A_0(Y)+\sum_{i=1}^b A_i(Y_{<i},Y_i+d_i(a))
$$
for arbitrary binary masks $Y_i$, then one binary function $A$ has $b$-fold difference $f(a)$ for all base points. Append one selector bit to each mask and take directions $(d_i(a),1)$ in separate blocks. At selector zero set $A=A_0$, at unit selector $i$ use $A_i$ on the indicated unshifted inputs, and at other selectors set $A=0$. Summing on a coset gives the displayed equation with base masks read at the zero selector. This gives one identity. Physically sending all coset points as separate queries costs $2^b(b+\sum_i |Y_i|+e)$ bits, with one $e$-bit word per reply. The uniform point at each of these $2^b$ separate sites gives perfect individual privacy. Putting all points together at a single site would also give it the direction subspace.

A different goal is to use a vector of answers and one pair of queries. Take $n$-bit $a$ uniform, $u=a+x$, and shared notation for $n$ independent left masks $\beta_i$ of $m_i$ bits. The left query is $(a,\beta)$ and the right is
$$
                  (u,v),\qquad v_i=\beta_i+u_i d_i(a).
$$
This is a permutation for every actual target $x$. Both queries are uniform, giving complete local TV zero with deterministic replies and a fixed schedule. The $d_i$ need not have a small range. Let the right reply be $A_X(u,v)\in K^d$, with $K=\mathbb F_{2^e}$. Let the client use $h(a)^T A_X$ and the left lookup coefficients in $u$ of degree $<k$. Here $1\le k\le n$. For every database $X$, mask and $a$, the **necessary and sufficient** conditions for exactness are
$$
 \sum_{\operatorname{supp}u\subseteq I}
                   h(a)^T A_X(u,\beta+(u_i d_i(a))_i)
       =\sum_{\operatorname{supp}u\subseteq I} X_{a+u}
                 \qquad(k\le |I|\le n).                           \tag{1}
$$
Indeed each equation compares one high coefficient of two Boolean polynomials. If these agree the left site can compute the low coefficients by the same formula at all smaller $I$, adding both sides. The client contracts and adds. The wire lengths are $U=n+\sum_i m_i$ bits to each site, $V=\sum_{j<k}\binom nj$ words back from the left, $d$ words back from the right. This costs $2U+e(V+d)$ bits or $2\lceil U/e\rceil+V+d$ whole words. A low-degree private description of $h$ and small $k$ can also be of interest as input to [CODED-PAIRS](CODED-PAIRS.md), counting all its new masks. The equation is not a general construction.

For a single $I$, take the $a$'s to be a set of representatives of the cosets of the face on $I$. Then the right side realizes an **arbitrary scalar function** on $2^{n-|I|}$ labels by setting just those representatives in the database. In this test fix the masks outside $I$, which do not move. On the remaining masks (1) has $s=2^{|I|}$ terms. Each term sees a permutation of exactly the same base state. The identities at all $I$ in (1) require the same $A_X$ and $h$. The coset observation above for a single $I$ does not establish that compatibility.

## 2. A weighted test on one face or on an entire protocol

Let labels be $t\in T$, $|T|=L$, and base seeds $y\in[M]$. For each label let site $j$ see the name $\pi_{j,t}(y)$, a permutation of $[M]$. There can be any number $s$ of terms. Consider
$$
      f(t)=\sum_{j=1}^s B_{j,f}(\pi_{j,t}(y),t).                   \tag{2}
$$
For each fixed name require $B_{j,f}(\cdot,t)$ as a function of $t$ to be in a common space $H\le K^T$ containing 1. The intended meaning is $t\mapsto B_{j,f}(z,t)$ at fixed $z$. The dependence on $f$ can be nonlinear. Permit an error on at most $\epsilon_t M$ seeds at each $t$ for the particular $f$ used in a test. In (1), $H$ may contain just the span of the decoder coordinates and 1.

Suppose for each $j$ there are vectors $p_{j,z}(t)$ with entries in a space $G\le K^T$ containing 1. They must agree across sites at corresponding names, with at most $\delta_t M$ bad seeds at $t$. The first coordinate may be set to 1. For $r\ge0$ let $p^{(r)}$ be the column of all monomials of degree at most $r$ in the vector entries, including 1. Form the matrix $P$ with columns $p_{1,\pi_{1,t_0}(y)}(t_0)^{(r)}$.

Write $H G^{2r}$ for the linear span of products with one factor in $H$ and at most $2r$ in $G$. Suppose a relation $\sum_{t\in S} c_t b(t)=0$ holds for every $b$ in that space, $c_{t_0}\ne0$, $t_0\in S$. It is enough to require agreement and good evaluations on $S$. If (2) can realize the indicator of $t_0$ on $S$, then
$$
       2\operatorname{rank}P-M
        \ \le\ \operatorname{rank}(P P^T)
        \ \le\ M\sum_{t\in S}(\epsilon_t+(s+1)\delta_t).           \tag{3}
$$
Indeed, at each label form the sum over all sites and names of
$$
       B_{j,f}(z,t)\ p_{j,z}(t)^{(r)}(p_{j,z}(t)^{(r)})^T.
$$
Every entry satisfies the relation. Reindex the terms at that label by the seed. On seeds with agreement the summands at all sites share the same outer product. Failure of (2) then costs at most one rank. Failure of agreement costs at most $s+1$ by including the desired rank-one summand. Applying the relation leaves $c_{t_0} P P^T$ plus these errors. The left inequality is the rank inequality for a composite. It does not assume positive definiteness. If each site's discrepancy from the first has a separate bound, the agreement-error charge can instead be the sum of twice those bounds over $j>1$, by replacing one outer product at a time.

In the exact case even a **single nonzero moment** of degree at most $2r$ on the first list is impossible under the stated relation. This follows from $P P^T=0$ by splitting that moment's factors. In particular if $P$ has full column rank then (3) forces $\sum_S(\epsilon_t+(s+1)\delta_t)\ge1$. If a relation exists, one can take one supported on at most $1+\dim(H G^{2r})$ labels by taking a basis among the remaining evaluations. The dimensional test can be used without knowing a relation in advance, provided separation holds for whichever label it selects.

* At a fixed label where $m$ binary mask coordinates are linear combinations of the entries of $p$ and 1, every seed being distinguished by these coordinates, $r=m$ gives full column rank. Products of the matching literals give the individual indicator columns after transposition. If the $p$ entries themselves are binary at that label and merely distinguish $M$ names, $r=\lfloor\log_2 M\rfloor$ suffices. For this, take the first independent evaluations of monomials in a graded monomial order. If one is selected, so are all divisors, by multiplying any previous dependence. Selected monomials are squarefree on a binary set. A selected monomial of degree $j$ therefore requires at least $2^j$ independent evaluations. The argument works over the ambient binary extension.
* In the univariate case with $L$ distinct labels in $K$ and degrees $D_H,D_G$ a relation exists on any $D_H+2r D_G+2$ labels if there are this many. All its coefficients are nonzero by the Vandermonde determinant. In (1), $L=2^{n-|I|}$, so polynomial ordinary degrees and polynomial mask length cannot furnish a low-degree family separating the whole mask on this face when $|I|=n^{o(1)}$ and $n$ grows. For the binary-coordinate version it suffices to be able to read off these bits at **one** prescribed label, using linear combinations of the invariant vector there.
* For a two-site additive PIR without prescribed masks, take $S$ a relation for $H^{2r+1}$ on target labels. For any unit databases **outside** $S$, use as common vectors the decoder contributions from the left and the negatives from the right. On $S$ they agree wherever all those unit tests succeed. Include 1. Use $f$ the unit database at $t_0$ in (3). For exact correctness the moment matrix is zero without any old-mask assumption. With errors one pays the union of the selected unit-test failures for $\delta_t$ and the $t_0$ test for $\epsilon_t$. The labels of a face test are hidden shares. Error rates conditional on them in (1) require their own proof and are not automatically the original worst-target error.

A version of the two-site test uses equal-size sets of $M$ possible query names and imperfect privacy. Suppose their marginals are within $\eta_{j,t}$ of the respective **uniform** laws at each label. Thin the successful joint law to keep row and column sums at most $1/M$, losing at most $\eta_{1,t}+\eta_{2,t}$ additional mass. This is done by capping each side in turn, and thinning never increases a marginal. Multiply by $M$. The support graph of the retained law has a matching of size at least its total scaled mass, since each vertex in a vertex cover accounts for at most one unit and the bipartite minimum cover equals the maximum matching. Extend this matching arbitrarily to a permutation. Apply the proof with at most an $\epsilon_t+\delta_t+\eta_{1,t}+\eta_{2,t}$ fraction of possibly bad seeds, charging at most three ranks per bad seed. One must use events determined by the two names, label and fixed functions (or ones guaranteeing existence of a good edge for those names). This variation does not take a nearly private nonuniform law to be nearly uniform.

## 3. Rigidity of the proposed invariants even without a decoder

For this test we need only two lists $p_i(t),q_i(t)$ indexed by $i\in[M]$, with entries ordinary polynomials of degree at most $D$ over any field $K$, first coordinate 1. At distinct parameter values $t$ the lists can be matched by permutations except for at most $b_t$ unmatched entries per list. At a single value for each side (possibly different) suppose the columns $p_i^{(r)}$ or respectively $q_i^{(r)}$ are independent, where $r\ge1$. It suffices that the columns be independent over $K(t)$.

**Exact case.** More than $(2r+1)D$ exact matches of the two *whole lists* at distinct parameter values imply a single common permutation of the polynomial columns. At any parameter with distinct columns this permutation is forced. Indeed the two sums of $p_i^{(r)}\otimes p_i^{(r)}\otimes p_i$ and corresponding $q$ tensors agree by polynomial interpolation. Apply [Kruskal's theorem, as stated in Lovitz–Petrov, Theorem 1](https://arxiv.org/pdf/2103.15633v2#page=4) over $K(t)$. The first two column sets have full rank $M$, and in the third any two are independent by the constant coordinate and distinctness. For $M=1$ the conclusion is immediate. For larger $M$ these three ranks meet the theorem's condition. The first coordinates fix the scalings. The following argument proves a version including errors directly.

**With losses.** On a set $S$ of $3rD+1$ distinct values put $B=\sum_{t\in S} b_t$. Then at least
$$
                         M-4B                                    \tag{4}
$$
of the columns have distinct partners as formal polynomial identities. No matching outside $S$ is used. This is useful when the absolute number of seed states is huge but the sum of the fractional losses is small.

Write $u_i=p_i^{(r)}$ and $v_i=q_i^{(r)}$ over $K(t)$. The difference of $\sum_i u_i^{\otimes3}$ and $\sum_j v_j^{\otimes3}$ is a vector polynomial of degree $\le 3rD$. At each sample it is the sum of at most $2b_t$ signed simple tensors. Lagrange interpolation shows that projecting its **third** space by a subspace of dimension at most $2B$ kills this difference over $K(t)$. Take the span of all the unmatched sample columns on both sides. Thus
$$
                \sum_i u_i u_i^T\otimes \bar u_i
                    =\sum_j v_j v_j^T\otimes \bar v_j .           \tag{5}
$$
Among the $M$ original $u_i$, the projected columns have rank at least $M-2B$. Group nonzero images by proportionality. The number of classes is at least this rank. The number of singleton classes is at least $M-4B$, since every extra member of a class costs at most one additional singleton.

Here is a direct justification that each singleton forces a match. Work over an infinite extension if necessary. Contract the third factor with a linear form $\lambda$ nonzero on all nonzero images on both sides. The resulting matrix has image the span of the $u_i$ with nonzero image and also of the $v_j$ with nonzero image. Indeed each retained column matrix is injective and its transpose is surjective, with the diagonal weights invertible. The two retained lists are bases of the same space. Choose another linear form $\mu$ such that the ratios $\mu(z)/\lambda(z)$ separate the finitely many different projective classes on either side, avoiding a finite union of proper hyperplanes. The contraction with $\mu$ factors through the contraction with $\lambda$ since it kills its kernel. The induced endomorphism on the common image has the $u_i$ as eigenvectors with those ratios as eigenvalues, and also the $v_j$ with the corresponding ratios. A singleton gives a one-dimensional eigenspace and hence a partner proportional to $u_i$. The constant coordinate makes them equal, including all degree-one entries. This proves (4). With $B=0$ one may use the original third factor, recovering the exact statement with its smaller cutoff.

For example, suppose the states are in a group and the desired matchings at two labels are disjoint translations. If the lists are pointwise injective at both labels, any formal matches plus the actual matches at these two labels must be consistent except for the lost entries. Consequently $M\le 4B+b_t+b_{t'}$ for these two labels. With $b_t/M\le\zeta$ everywhere and enough labels this gives $1\le (12rD+6)\zeta$. No assumption on the amount of computation used to generate the permutations is needed.

## 4. What these checks leave open

One attempt to combine small coset decoders would expand every error in a common family of functions constant across the paired copies of a state. If the family spans all such functions at each label, it separates all states on either side with $r=1$. Even the ability to read their bits at one value per side suffices at the larger $r$ above. Thus a parameter with very low ordinary degree cannot play this role for many different shifts. In contrast, using separate arbitrary Boolean functions of the label can make $H G^{2r}$ the full function space already at small $r$. Also one can seek cancellations that do not separate whole states. Neither (3) nor (4) rules these out. A small number of coefficients times *arbitrarily many* parameter pieces is not a low-degree ordinary polynomial over all labels.

These arguments use no lower bound for general PIR. In (1), when passing to separate face identities one should not count the $2^{|I|}$ mathematical copies as separately contacted servers. They are evaluations in a test of two-site correctness, with the actual communication given in §1.

## 5. Checks

[Program](gluing.py), [output](gluing.log).

* A two-level chain on $a\in\mathbb F_2^2$ uses the product of the two shifted bits at the first step and the mixed bilinear form between the original first pair and the shifted second pair at the second step. The sum and the two base terms yield $a_1a_2$. Its four-point flat is tested for every label, mask pair and selector, 256 cases.
* For $n=3,k=2$, the right answer in [LISTS §1](LISTS.md) can use just one bit, with eight letters, repeating $a$ in all positions. Two equal letters identify the only possible label on the list. Omit the last parity bit in each independent row, so $m_i=7$ and $d_i(a)$ is a truncated unit vector. The executable checks (1) 3,072 times and 6,144 unit outputs on twelve sampled base masks with all $a$, targets and unit columns. At each of the two sites send 24 bits. Obtain 4 bits at the left and one at the right, 53 bits total. This is a small compatibility check.
* Over $\mathbb F_{29}$ take seven labels $0,\ldots,6$, $M=4$ seeds, $p$ the constant and the two seed bits at both sites with identity pairing, $H$ the polynomials of degree five or less and $G$ the constants. With $r=2$ the product rank is four. At seed $i$ use the interpolation polynomial agreeing with the indicator of zero on all points except $i+1$, and a zero second term. There are exactly four incorrect seed-label pairs. This attains (3) as an identity test for that indicator, with no disagreement of the invariant vectors.
* For (4), take the 128 seven-bit words, append a constant and add $t$ to the first bit over $\mathbb F_{29}$. Permute the second list and replace one last bit by 2. Squarefree degree-seven columns have rank 128 at zero on both sides. The 22 samples each lose one entry. The bound forces 40 common formal columns, the actual number is 127. The rank and matching tests here do not use the PIR example.
