# Biasing whole query displacements, and the entropy obstruction

## Motivation

One alternative to the additive lookup table is to **generate** the collection of mixed terms locally from a short seed, without reconstructing that old table. An exact comparison interface for a label $x\in\mathbb F_2^u$ uses two local arrays $(y,A)$, with $y\in\mathbb F_2^c$, $A\in\mathbb F_2^{u\times c}$. At target $x$ we want
$$
             y_L\ne y_R,\qquad A_L+A_R=x(y_L+y_R)^{\mathsf T}.        \tag{1}
$$
Then the locally computable values $A_s+z y_s^{\mathsf T}$ agree **exactly** at label $z=x$, and disagree in a rank-one matrix at every other label. We tried to get this field of comparisons essentially free by taking $A_s$ to be a function of the local $y_s$. For a fixed $x$ one can pair a point with any other point in the same fiber of $A_s+x y_s^{\mathsf T}$. The hard part is doing this privately for *every* $x$. No claim is made that these comparisons alone already retrieve one bit. A scheme exploiting them would still have to handle the downloads.

The test below uses the actual marginal entropies, not the number of names in a dictionary. It applies even if the client can choose the displacement direction $y_L+y_R$ depending on the entire edge. It works for a single implemented layer too, with only the number of distinct slopes in that layer charged. It does not require the remainder of the computation to be linear. Local maps may be completely different, deterministic or randomized, and computed using the whole local view. In an interactive application fix a database, and in a public-coin application condition only if the required privacy and edge bounds still hold. As stated, the result is on entropy of the generated arrays.

## Theorem

Take $M\ge2$ distinct binary vector labels. For each label there is a joint law on the two arrays. Assume each side's law at any two labels differs in total variation by at most $\eta_s$. Suppose (1) fails with probability at most $\xi$ at any label. Let $W=(y,A)$ have the equally weighted mixture of the two marginal laws at **one fixed reference** label. Write $m(y)$ for the number of distinct $A$'s supported there at $y$, taking both roles. The following bound holds in bits:
$$
 H(W)\ \ge\ M(1-\xi-\eta_L-\eta_R)
    -\sum_{h\ge0}\min(2^h,M)\,
                  \mathbb E\log_2(1+(m(y)-1)2^{-h}).               \tag{2}
$$
In particular if each role has a possibly different graph $A_s=P_s(y_s)$, the loss is $O(1+\log M)$. If each $m(y)\le L$ it is at most $O((L-1)(1+\log M))$. If $W$ lies on a single graph, there is no loss. With deterministic arrays of the queries in a one-round protocol, $H(W)\le 1+(u_L+u_R)/2$ for the two actual fixed upload lengths. For graphs, $H(W)\le c+1$ as well. With public randomness included in the local views, a large entropy paid independently by public or server coins cannot in general be counted as upload. For arrays deterministic from the messages there is no such qualification.

## Proof

View arrays as matrices with first row $y^{\mathsf T}$ followed by $A$. For a linear space $E\le\mathbb F_2^{1+u}$, write $[E]$ for the space of matrices whose columns belong to $E$, and $\pi_E$ for reduction modulo $[E]$. Set $d(E)=H(W\mid\pi_E W)$. This function is monotone and supermodular:
$$
     d(E)+d(F)\le d(E+F)+d(E\cap F).
$$
The joint projections determine and are determined by $\pi_{E\cap F}$, and both determine $\pi_{E+F}$. Apply conditional mutual information to their entropies and subtract from $2H(W)$.

For each label $x$, let $E_x=\langle (1,x)\rangle$. Then $d(E_x)\ge 1-\xi-\eta_L-\eta_R$. To see this, take the law of the pair at $x$ and retain a submeasure whose two marginals are bounded by the respective reference laws. Trim excess above the left law, in proportion within each left fiber, losing at most $\eta_L$; then do the same on the right, losing at most $\eta_R$. Discard failures. Mix the two endpoints of this retained submeasure using a fresh fair coin. The resulting measure is dominated by the reference mixture, and its remaining mass is at least the stated bound. Conditional on the retained pair, its two endpoints are different and have the same projection by (1). They thus give one bit of conditional entropy. Conditioning further on the retained vs leftover choice and on the retained pair proves the bound for $W$. This argument avoids an error factor depending on the output alphabet size.

Build a binary tree by testing independent uniform binary linear functionals on $x$. Stop on sets of size one, omit empty sets, and use the same functional throughout a level. All labels are separated almost surely in finite time. The space for a node is the span of the $(1,x)$ in it. At a split at depth $h$ (previous tests $l_1,\ldots,l_h$), the intersection of its two child spaces is contained in
$$
           E(h)=\{(0,v): l_j(v)=0,\ 1\le j\le h\}.
$$
Indeed the next test is identically zero on one child and equals the first coordinate on the other. The previous tests give the remaining equations. Sum supermodularity down this tree. The sum of leaf entropies is at most $H(W)+\sum_{h\ge0}\min(2^h,M)d(E(h))$, where counting unary nodes only enlarges the bound.

The projection by $E(h)$ determines $y$. For any actual $(y,A)$, each different $A'$ in that same fiber collides only if all $h$ tests kill the column space of $A-A'$, with probability $2^{-h\operatorname{rank}(A-A')}\le 2^{-h}$. Conditional entropy is at most expected log support of the fiber of the projection. Taking expectations in the random tree and using Jensen's inequality bounds $\mathbb E_{\rm tree}d(E(h))$ by the expectation in (2). All terms are nonnegative. This proves (2); the crude loss estimate follows using $\log_2(1+v)\le v/\ln 2$ and splitting at $\lceil\log_2 M\rceil$. One can retain the actual rank in this collision estimate when differences have high rank. $\square$

## Tight calibration and scope

On a single graph with perfect privacy and no failures the lower bound $c\ge M$ is attained for this **comparison**. Take $y$ uniform in $\mathbb F_2^M$ and pair by toggling the coordinate indexed by $x$. Let column $z$ of $P(y)$ be $z y_z$. This is a full-length upload and gives no improvement.

Without any fiber restriction take $c=1$, $y_L=0,y_R=1$, and a uniform $A_L$ of $u$ bits, $A_R=A_L+x$. Each whole law is independent of the target, and (1) always holds. Here $m(y)=2^u$ and $H(W)=1+u$. This counterexample precludes dropping the loss in (2). A high number of possible arrays at a given base costs only its **logarithm** to index. Thus this theorem does not rule out general additive masks, and in particular does not repeat a lower bound on the entropy for reconstructing the previous full dictionary.

A second boundary is directions from an alphabet of large order. The common-intersection estimate used a binary test distinguishing the two children. Any application over a larger field must establish the corresponding tree inequalities rather than assuming the same bound for distinct directions on a line over that field.
