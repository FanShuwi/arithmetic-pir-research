# Whole shifts, including interactions and identical entries

This note concerns the **actual reconstructed tables**. It applies to protocols that keep them, even with nonlinear coding or many rounds. It does not require each old term to be available separately. It does not apply merely because the target is recovered.

## Information cost

Use the model of [ADAPTIVE](ADAPTIVE.md), now with arbitrary answers and optionally independent private coins at each server. For a fixed database let local variables $Y_L,Y_R$ be computed from the two respective entire views, possibly using the database. Suppose that for every target $i$,
$$
 \Pr_i[Y_R=Y_L+D(i)]\ge 1-\eta
$$
in a common binary vector space. Reconstructing the variables does not require a server to know the target. The event here concerns the shift, not the correctness error of a general protocol. If failures are bounded separately for $m$ grouped entries, one may use the sum of their bounds, capped at one.

Fix $i_0$ and let $d=\dim\langle D(i)+D(i_0):i\rangle$. Put $\rho=\min(1,\zeta_L+\zeta_R+2\eta)$. The law of $Y_L$ at $i_0$ is within TV $\rho$ of its translate by every one of the listed differences. Indeed change target on the left, cross the edge at $i$, change target on the right, and cross back at $i_0$. The same proof works in reverse for the other role. Choose $d$ differences forming a basis, extend it to the ambient space, and project to those $d$ coordinates. The law of either projection $Z_s$ is within $\rho$ of each unit flip. The TV for bit $j$ is the mean absolute conditional bias $|1-2p|$ of that bit given all other bits. Binary entropy is at least $1-|1-2p|$. Conditioning on the preceding coordinates only increases entropy relative to conditioning on all the other coordinates. Thus
$$
 H(Z_s\mid i_0,X)\ge (1-\rho)d.
$$

For deterministic servers, fixed $X$ makes the whole local view a function of the incoming path. Hence **each upload** $U_s\ge(1-\rho)d$, counting all rounds. This includes schemes in which the client uses early answers to generate the remaining traffic.

For independent server coins, at $i_0,X$ the two projections agree up to a known translation and error probability $\eta$. For $0\le\eta\le1/2$, conditioning on success gives
$$
 I(Z_L;Z_R)\ \ge\ (1-\rho-\eta)d-h_2(\eta).
$$
This is at most $U_s+V_s$ across either cut. Indeed, for fixed input and tapes the interaction is deterministic. For any given transcript across the cut isolating server $s$, compatibility factors into a predicate on that server's tape and a predicate on the other tapes. The two sides are conditionally independent given that transcript because their tapes were independent. Data processing bounds the mutual information by the entropy of the cut transcript. The proof does not allow free common random tape hidden from this accounting.

For exact shifts and perfect privacy, $d$ is also sufficient for each upload when masks can be chosen freely subject to the shift. Choose the left vector uniformly on the difference span, the right by adding $D(i)$, and encode each in its public affine coset with $d$ bits. Every originally valid deterministic identity on all masks continues to hold. This can change the actual joint law from an implementation that demanded independently uniform full tables.

## Dimension on a label family

For a family $\mathcal U$ of subsets of $[w]$, concatenate the vectors
$$
 D(i)_{u,\tau}=[i|_u=\tau].
$$
Let $\mathcal D=\bigcup_{u\in\mathcal U}2^u$ be its downward closure. All the coordinate functions of $D$ span precisely the restrictions to the label set of the squarefree monomials on $\mathcal D$. Expand each indicator for one inclusion, and sum indicators fixing selected bits to one for the reverse. For nonempty $\mathcal U$ constants are in this span. Subtracting the evaluation at $i_0$ removes exactly one dimension. In particular
$$
 d\ge|\{B\in\mathcal D:B\subseteq S\}|-1
$$
for every set $S$ shattered by the labels, since these monomials restrict to independent functions on the full $S$-cube. There is equality for $S=[w]$ on the full cube. This already accounts for identical entries, repetitions, constants and all other binary linear dependencies. The entropy argument also applies to arbitrary lossless nonlinear encodings.

## The scheduled superset at `b057e6b`

Consider exactly the public **superset** rule of [UPPER, Section 2](../pir-tensor-round/UPPER.md) at `b057e6b727dbf1ae0f2ae91f6b4d9efb4a8f915b`. Take all rotated copies at a lift and retain every old set and every extension by one position at a scheduled pass. We only need the numerical schedule, and do not rely on the interpolation or on an independent validation of the PIR upper bound.

Let $n=\lceil\log N\rceil$, $a=\lceil\log(n+2)\rceil$, $k=a\lceil\log(a+2)\rceil$ or $a\lceil\log(a+2)\rceil^2$, $w_j=(k+1)2^j-1$, and $J$ the first index with $w_J\ge n$. Put $\gamma=1/\log(4/3)$. For **any** $N$ distinct binary labels of length $w_J$, the superset shifts satisfy
$$
 \log d\ \ge\ \tfrac{\gamma}{2} a^2-O(a\log a).
$$

Here are the details. Until the terminal cleanup put $B=J^3$, $M=3J^2+10J+40$, $T_0=0$. A lift doubles $T$ and adds one, and while $T>B$ replace it by $T-\lceil J(T-M)/(4J+12)\rceil$. Denote the number of such passes at stage $j$ by $\nu_j$. The first active stage occurs by $O(\log J)$ since before then $T=2^j-1$. At every active stage the starting value after lifting is at most $2B+1$. The new value after a pass is $(3/4+O(1/J))T$ since $T>B$ and $M=O(J^2)$. Thus $\nu_j=O(1)$ uniformly, and the ending value is between $0.7B$ and $B$ for large $J$. All subsequent stages are active. For any suffix starting after the first active stage, taking logarithms telescopes bounded endpoint terms and gives
$$
 \sum_{j=t}^J\nu_j=\gamma(J-t+1)+O(1)
$$
because the cumulative rounding and relative errors over $O(J)$ operations are $O(1)$. Therefore $\sum j\nu_j=\gamma J^2/2+O(J\log J)$. Additional terminal passes can only enlarge the scheduled superset.

Since $w_J\le2n+1$, for large $N$ the label family shatters $S$ with $|S|\ge c w_J$ for an absolute $c>0$, for example $c=1/32$. Indeed the number of shattered sets is at least the number of labels, by splitting on the last coordinate and counting the union and intersection of the two trace families inductively. If no such set were shattered the binomial tail would give at most $2^{H_2(c)w_J}<N$ labels.

Start from all $w_J$ positions and repeatedly split the current cyclic copy into a pivot and its two consecutive children of size $w_{j-1}$. Choose the denser child in $S$. If possible use a pivot outside $S$, and if all positions are in $S$ use any pivot. The chosen child's density never decreases. Whenever the discarded band, including the pivot, contains fewer than $c w_{j-1}/2$ points of $S$, the new density increases by a factor at least $3/2$ since the old density was at least $c$. There can be only $O(1)$ such exceptional stages.

Read this fixed nested chain from bottom to top. At every nonexceptional stage extend the inherited key by any $\nu_j$ distinct points from $S$ in the discarded band. These choices exist for large $J$ and are allowed by the superset. At exceptional stages simply keep the inherited key. Across all stages the bands are disjoint, so after removing the initial key from the final set, its chosen points give at least
$$
 \prod_{\text{nonexceptional }j}\binom{\lceil c w_{j-1}/2\rceil}{\nu_j}
$$
distinct members of $\mathcal D$ contained in $S$. The log is at least $\sum j\nu_j-O(J\log J)$ by the stage sizes and bounded $\nu_j$. Finally $J=a-O(\log a)$. This proves the claim.

Thus, if retaining this superset as actual shifted local objects, even adaptive protocols with $\eta,\zeta_s=o(1)$ retain the leading log coefficient $\gamma/2$ as a lower bound on the larger communication, and on both uploads for deterministic servers. There is no conclusion about the family surviving full cancellation in the design, masks shared by a different rule, or protocols that recover the bit without reconstructing this shift. The proof explains why one should delete or replace genuine table requirements before trying to encode them.
