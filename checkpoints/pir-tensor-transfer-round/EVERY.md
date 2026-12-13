# Can one defeat the path obstruction by choosing a public subdatabase?

**Yes** for the simple public digest in [ROBUST](ROBUST.md), if public parameters can first be fixed as in [STEERING §5](STEERING.md). **No** as a universal rule, even if the simulation may use any simultaneous PIR graph, arbitrary many-to-one nominations at the two ends, entirely new frequencies for the simulated paths and any fixed nonlinear representation of a polynomially smaller database. Here is a counterexample with no long common random seed to reveal. This stronger example has a large cost in **public description and evaluation**. [REALIZE](REALIZE.md) already gives the full-word bound without that cost.

## 1. Claim in bit units

For $N=2^n$ bit positions put $L=\lceil\log_2(n+2)\rceil$, $k=2Ln$, $m=q=2^k$. For large $N$ there is a fixed public table, independent of the input word and target, defining the two-round protocol below. On every word and every seed it is correct and each full single-server view has TV zero. Added communication above a simultaneous base protocol on $N-1$ bits costs $O(k)$ bits per link. There is no computational assumption or user setup.

The following holds **for the same table**. Let $T$ be any integer with
$$
                  2^{\lceil n/\sqrt L\rceil}\le T\le N .
$$
Take *any* source on the physical words with min-entropy at least $T$ bits and *any* independent target distribution of maximum point mass at most $1/T$. All may be chosen after seeing the table. In the [local path nomination experiment](REALIZE.md), let $u$ be the shorter simultaneous upload width, $M\le 2^u$ its number of possible symbols (use $u+1$ for variable widths), and $\eta$ the mean probability that the two local nominations form a legal original request pair at the target. There is **no bound on the longer upload** or on answer complexity. Let $\zeta_A,\zeta_B$ bound the two single-role marginal distances to common reference distributions. These can for instance be the pairwise TV bounds. For $u\le T$,
$$
 \boxed{\quad \eta-\zeta_A-\zeta_B
        \ \le\ O\left(T^{-1/16}+
              \left(\frac{k+u+\log_2 T}{T\log_2 T}\right)^{1/4}\right).\quad}       \tag{1}
$$
The constants are absolute. In particular, preserving $T=N^{\Omega(1)}$ independent logical bits via **any** fixed injection into words and distinct designated physical targets, a constant advantage requires **each** new upload to exceed $T$ bits eventually. Using $T^{o(1)}$ nominees per side still costs $T^{1-o(1)}$ bits each for $T^{-o(1)}$ chance to find a compatible pair and polynomially small TV, by nominating one uniform entry from each list. As always, the claim concerns the existence of the required *local* nominations, not the complexity of synthesizing outputs in some other way. It does not prove any separation of the optimal costs of one-round and two-round PIR.

## 2. The two-round protocol

Index the $N$ positions by $j\in\mathbb F_{2^n}$. Work with the additive anchor group $G=(\mathbb F_{2^n})^{2L}$ and directions
$$
                    d_j=(1,j,\ldots,j^{2L-1}).
$$
Any at most $2L$ distinct directions are independent over $\mathbb F_2$, by the square Vandermonde matrix on the first as many rows. Fix a binary linear bijection $\beta:G\to\mathbb F_q$ and a binary functional $\theta$ with $\theta(\beta(d_j))=1$ for every $j$, using the constant coordinate. Fix a table $D_a(X)\in\mathbb F_q^\times$ indexed by all words and anchors, as chosen below. Both servers hold the same $X$. Use the residual word $X_j+X_0$ for $j\ne0$, and dummy base requests at zero.

Send uniform $a\in G$ and $b=a+d_j$ to the two servers. Receive $D_a(X)$ at the left. Send uniform $z\in\mathbb F_q$ and $t=z+\beta(b)D_a(X)$, together with an independent pair of the original permutation-base masks $u_0,\pi_j(u_0)$ as in REALIZE. The field corrections are
$$
       (z+\beta(a)D_a(X))X_0+r(X),\qquad tX_0+r(X)
$$
with any common pad, for example the next $k$ bits of the word in a fixed basis. Add, divide by the received nonzero multiplier and apply $\theta$. This gives $X_0$ exactly. Add the requested residual if $j\ne0$. Fresh masks make both entire request triples uniform at every database, and responses are deterministic locally. The four totals at base slot count $V$ and base response lengths $L_A,L_B$ are
$$
              2k+\log_2 V,\quad 2k+\log_2 V,\quad 2k+L_A,\quad k+L_B.               \tag{2}
$$
All protocol randomness is finite and fair when $V$ is a power of two. As in REALIZE, returning $X_0$ directly with one base response is a simple simultaneous **replacement** that ignores the path requirement.

## 3. A finite family of graphs suffices

To prove (1), trim the new joint distributions per target to be dominated by the reference marginals as in REALIZE. This costs at most $\zeta_A+\zeta_B$ in mean success. It suffices to consider uniform targets on any $T$-set. For fixed assignments one may take the $T$ largest trimmed target scores, which average at least as high as any distribution with the stated mass cap. Random nominations are no better than deterministic optimum at each word. These choices do not need to be encoded in the graph.

Write $M$ for the cardinality of the smaller name space, and $p,r$ for the small and large reference probabilities. Draw $R=TM$ aliases independently from $r$. For each drawn large name $v$ and each target $i$ in the $T$-set, independently choose a small neighbour $s$ with probability $P_i(s,v)/r_v$ where $P_i$ is the trimmed law. Allow a missing neighbour for the remaining mass. Each alias now has weight $1/R$ at each target. Using the old nominations for each copy preserves expected score over the whole word source. If a small site has more than $\lfloor Rp_s\rfloor$ aliases at a target, delete excess edges arbitrarily. In expectation, deletions cost at most
$$
           \sum_s\sqrt{p_s/R}+M/R\le T^{-1/2}+T^{-1}
$$
per target in normalized mass by the binomial variance. Some draw retains at least the resulting mean. The construction is for counting graphs only. In particular it need not itself be a private protocol.

Each resulting graph has dominated conditional row and column masses at every target. Only graphs with this property are needed. The number to consider for fixed $M,T$, including choice of targets and side, is at most
$$
                   2\binom NT (M+1)^{RT}.                          \tag{3}
$$
No identification of the original large sites is needed. The graph optimum permits any assignment to the aliases. The dominating marginals are only used in the proof and can be chosen canonically by taking maxima of the per-target masses and padding.

## 4. Successful mass must use many different left anchors

Fix one graph in (3), and one assignment of nominations on each side. Write $\pi_s,\tau_v$ for the dominating probabilities in actual left and right order, with no assumption as to which has the smaller set of names. Keep only the edges passing the two anchor equations $b=a+d_i$, $t=z+\beta(b)D_a$. Edge masses include the $1/T$ target weights. If these edges have weight at least $\alpha$, iteratively prune any vertex carrying less than $\alpha/4$ of its dominating mass in incident retained edges, removing its incident edges. At most $\alpha/2$ total mass is lost.

For every fixed anchor $a$, the surviving left sites with this assignment satisfy
$$
             \sum_{s:\ a_s=a,\ s\ {\rm survives}}\pi_s
                      \le B=L!\left(\frac{8}{T\alpha}\right)^L                     \tag{4}
$$
provided $L/T\le\alpha/8$. Start with those left masses, and walk $L$ steps on surviving edges. Use each edge mass divided by the current site's dominating probability as its transition weight, in either direction. Do not allow a repeated target. At each step the retained outgoing mass is at least $\alpha/4-L/T$, since each target accounts for at most $1/T$. Thus the walk retains at least $(\alpha/8)^L$ times the starting mass. Reverse the paths. Each individual path has exactly the same weight starting with the end's dominating mass in the reverse experiment, by cancellation of intermediate denominators. From a given endpoint its anchor and the starting anchor determine the sum of all $L$ directions. There is at most one **unordered set** of those distinct directions with that sum. For each ordering, the transition weight is at most $T^{-L}$ **summed over possible walks in that order**, by the per-target marginal bound. There are at most $L!$ orderings. Now sum over the end's dominating probabilities to get (4). No vertex count or lower bound on an individual site mass was used.

## 5. The optimal score has a strong upper tail

For a single word, temporarily draw the lookup values independently, uniformly from the field with zero replaced by one. Let $F$ be the best score on the graph for these field equations. Each assignment can use all lookup values. The proof of [REALIZE (3)](REALIZE.md) applies directly to dominated graphs of total mass at most one. With $\ell=1/T$ and at most $R$ names on either side, it yields
$$
            \mathbb E F\le K_0
                \left(T^{-1/16}
                  + \left(\frac{k+\log_2 M+\log_2 T}{T\log_2 T}\right)^{1/4}\right).
                                                                        \tag{5}
$$
Indeed if $\ln(2+B_*)\ge\sqrt T$ the denominator of $L$ in REALIZE is at least $(\ln T)/2$ up to an absolute constant. Otherwise even the estimate $O(T^{-1/8})$ suffices. Here $L$ in this file always denotes the walk length. Take a dyadic $\alpha$ between eight and sixteen times the right side of (5), increasing the absolute constant as needed. In the range $\log_2 M\le T$ it is less than one for all sufficiently large $N$, uniformly in $T$.

Maximize the score again, now permitting abstention at any left vertex, but capping the dominating left mass assigned to each anchor at $B$ from (4). Call this optimum $f$. It has mean at most $\alpha/8$. If $F\ge\alpha$ then $f\ge\alpha/2$ by §4. Let $f_a$ be the same capped optimum after deleting the possible contribution at anchor $a$. It does not depend on the random multiplier there. Looking at any one maximizer of $f$,
$$
             0\le f-f_a\le B,\qquad \sum_a(f-f_a)\le f.
$$
Therefore
$$
                \Pr[F\ge\alpha]\le \exp(-\alpha/(4B)).                 \tag{6}
$$

For completeness here is the entropy argument for these independent, nonbinary coordinates. It is the [self-bounding function estimate](https://arxiv.org/pdf/1005.2791#page=3). Put $Z=f/B$, $Z_a=f_a/B$, $H(t)=\ln\mathbb E e^{tZ}$. For positive $U$ write $\mathrm{Ent}(U)=\mathbb E(U\ln U)-\mathbb EU\ln\mathbb EU$. The entropy is at most the sum of the means of its one-coordinate versions. To see this, divide by $\mathbb EU$ and tilt the product law by $U/\mathbb EU$. The left side is relative entropy, expanded by its chain rule using earlier coordinates. On the right the individual conditional relative entropies condition on **all other** coordinates, increasing the expectation by convexity. On each coordinate use
$\mathrm{Ent}_a(U)\le\mathbb E_a[U\ln(U/c)-U+c]$ with $U=e^{tZ},c=e^{tZ_a}$. For $t>0$ and $0\le d\le1$, $td-1+e^{-td}\le d(t-1+e^{-t})$. Summing gives
$$
             t H'(t)-H(t)\le(t-1+e^{-t})H'(t).
$$
Thus $H(t)/(e^t-1)$ is nonincreasing, with limit $\mathbb E Z$ at zero. Apply Markov at $t=1$ and use $\mathbb E f\le\alpha/8$ to get (6).

## 6. One table for all restrictions

The exponent in (6) exceeds $N^6$ for all sufficiently large lengths. Indeed $\alpha\ge T^{-1/16}$, so
$$
       \log_2(\alpha/(4B))\ge
         (15L/16-1/16)\log_2 T-O(L\log_2(L+2))
                       \ge (15/16-o(1))n\sqrt L .
$$
Now draw independent lookup vectors for **all** $2^N$ words, once. For a fixed graph the probability that $\lceil 2^T/T\rceil$ or more words have $F\ge\alpha$ is at most
$$
       \left(2^N e^{-N^6}\right)^{\lceil2^T/T\rceil}.
$$
By (3), the log number of graphs is $O(N+T^2 2^T (T+1))$ since $M\le 2^T$. The negative exponent dominates, even after summing over all $T$ and $M$. Some fixed table therefore has fewer than $\lceil2^T/T\rceil$ bad words on every graph. Under **any** word prior of min-entropy at least $T$ these words have mass at most $1/T$. The mean score is at most $\alpha+1/T$, and restoring the sampling and trimming losses of §3 proves (1).

## 7. Assumptions and nonconclusions

The additional fixed table has $k\,m\,2^N$ bits. It can be chosen by finite search and the finite exceptional-set certificate above, using dyadic bounds and exact enumeration, with no claim of practicality. Equivalently a public table drawn offline has the property with high probability, and the proof needs only existence. Full enumeration or table storage is exponential or worse. There is no public coin of this size sent at run time, no database-dependent setup at the user, no computational privacy assumption, and no claim of polynomial-time uniformity. Correctness and perfect privacy of the original protocol in (2) hold for **every** such table, even one failing the lower bound.

The lower bound covers restrictions fixing a single physical word encoding and physical target positions independently of the new private query seeds. It also covers stochastic encodings yielding the stated priors. It does not cover changing which task is being decoded as a function of the partner's message or changing the stored representation in a query-dependent way on the two sides. It says nothing about approximating only the **logical result** of a path, or directly computing the bit in a new manner. The residual-word shortcut in §2 remains available even for this fixed table.

### Exact checks

Run `python3 -B every_check.py | diff -u every.log -`. With four directions on four binary anchor coordinates, two aliases per anchor and unequal reference probabilities, the walk test verifies reversal path by path for two distinct steps. Its mass is $51/128$, with at most $51/2048$ at any one starting anchor. In a separate four-anchor test it optimizes over capped assignments with abstention at three left sites, all possible right labels and all 81 nonzero multiplier lists in the four-element field. For each list the individual optimum drops are at most the cap and their sum is at most the optimum. The last test computes the exact expected trimming loss for six independently drawn aliases with an extra null symbol. These finite tests do not check the asymptotic tail estimate, which uses Sections 4–6 above.
