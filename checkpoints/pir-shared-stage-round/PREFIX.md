# Why two physical endpoints cannot just collect a chain of virtual prefixes

This is a candidate shortcut for the [one-sided recursion in Ragavan v2, Section 7.3, Theorem 7.17](https://hexagonmath.org/pdf/2612.01006v2#page=72). We test whether multiple logical steps can share the actual messages of two servers. The proof works even if paths are chosen after seeing early answers, without conditioning the privacy law on any particular answer.

## A list test in the full-view experiment

Fix the database. For target $i$ let $\mathcal V_s$ be the whole view of role $s$, including replies, coins and local timing. Suppose its pairwise TV is at most $\zeta_s$. For any local procedure assigning a set $A_s(\mathcal V_s)$ of at most $b_s$ possible indices, we have
$$
 \frac1N \sum_i \Pr_i[i\in A_L(\mathcal V_L)\cup A_R(\mathcal V_R)]
      \le \frac{b_L+b_R}{N}+\zeta_L+\zeta_R.
$$
Indeed use the union bound and replace each role's view by its marginal at a single reference target. After replacement, summing the event indicators counts the set size. This also gives the same inequality using the actual expected sizes under the reference target.

Write $\mu(i)$ for a public injective shift, which in the cited application includes all singletons. The virtual requests of one path are
$$
  (Y_1,\ldots,Y_{\ell-1},Y_\ell+\mu(i)),\qquad
          (Y_1,\ldots,Y_R)\ \text{at the end}.
$$
Here $R\ge2$. Any two **different levels of this path** reveal $i$ by adding the entries at the earlier terminal position. Suppose each role can generate a list of $\le L_s$ complete names with level tags, without a target-dependent hint. The names may be dummy, unpaired, arbitrarily correlated, repeated and mixed with other messages. If all levels of some common path can be found in the union with probability at least $1-\eta$ per target, some role has two levels. Its local list of candidate indices obtained from all pairs has size at most $\binom{L_s}2$. Thus
$$
    \binom{L_L}2+\binom{L_R}2\ge (1-\eta-\zeta_L-\zeta_R)N.
$$
In particular the literal non-obfuscated grouping with the server knowing its two assigned levels gives TV one on that role when a fixed pair of levels is present for every target. The list statement is about **accessible names**. It is a communication lower bound of order $\sqrt N$ for implementations sending or reading a charged bit per candidate name. It is not such a bound if a short seed implicitly generates a very long list.

## Odd sums and common moments

A stronger failure concerns aggregating **arbitrarily many** paths with binary weights. We permit signed parity cancellations and do not assume that a client selects a single unchanged path. Use an odd sum of paths for a fixed target. At each level form just the coordinatewise first moment, namely the XOR of that level's names over those paths with coefficient one. The last added shift is still exactly $\mu(i)$. In every earlier slot the moment is the same across all later levels. The moment names therefore form another complete path. If each of these moments is computable locally at one of two roles, the same list argument applies using only the lists of candidate moments. This conclusion needs no upper bound on the number of underlying paths. The parity calculation also works for weights summing to one in a characteristic-two field with names embedded componentwise.

The odd-sum condition is forced for a universal linear telescoping proof treating intermediate residual values as formal independent symbols. More precisely, make a finite layered graph of prefixes. Give the root its own variable, each internal prefix its own variable, and the sink value zero. Treat each tested edge as returning the sum of its endpoint variables. To equal the root for all assignments the parity subgraph has even degree at all internal vertices and odd degree at the root and sink. A path exists, and the XOR of the names of selected transitions at each level satisfies the same first-moment equations by conservation of parity at prefixes. At a boundary the odd mass from the root remains odd. This proof allows cancellations when paths meet.

There are two important exclusions. First, if one level's aggregate is *split between the physical roles*, the moment may be available only jointly. Second, if a server knows just an aggregated **answer functional** rather than the aggregate name, no recovery of a moment follows without a further argument. The true residuals in Ragavan's recursion are constrained functions of common data and are not arbitrary formal symbols. The underlying path and full-view list bounds remain valid whenever their stated extraction hypotheses are met. No general lower bound for arbitrary interaction follows.

## Consequence for the adaptive attempt

The concrete adaptive proposal of relaying some prefix-dependent requests after reading early linear replies encounters the list test whenever actual prefixes or their odd moments are retained locally. If the aggregation hides those moments but the local readings stay affine after fixing the local history, [ADAPTIVE](ADAPTIVE.md) gives a simultaneous version at the same communication order. This leaves both nonlinear state transitions and genuinely distributed hidden moments as open possibilities.
