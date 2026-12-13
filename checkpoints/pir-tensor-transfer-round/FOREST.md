# A download test on sparsified prefix forests

This is the main negative test of this round. It asks about **changing the actual masked prefix** instead of representing a given tree more economically. The lower bound is on the number of **bits of the other answer**, even if computed and decoded nonlinearly. It charges no cost at all for a formal coefficient dictionary.

The motivation is [Ball–Podolskii–Prior (BPP), Sections 3 and 5.1](https://arxiv.org/html/2612.15483v1#S3.SS2). In their correction each new public word masks a bit from a single earlier pad or an original root. The part contributed by the public prefix is a sum of functions of the public string and the respective *current* stages. Try deleting almost all word nodes, changing the branching and stage schedule, allowing long single paths and arbitrary new stage functions. Could the right still give a short correction? We will see why even making the tree deep and extremely uneven cannot achieve the desired order in this model. No property of the correlation lemma, intermediate degree, flat extension, or particular BPP decoding algorithm is used.

## 1. Statement

Let $N=2^n$ independent database bits $X(x)$ be indexed by the $n$-cube. Write $a=\log_2 n$. The client makes one simultaneous pair of queries. The right seed $\rho$ contains $n$ independent uniform bits $\alpha_j$ at the roots and independent uniform values $B_v$ in finite abelian groups $G_v$ at the other vertices of a public rooted forest. Each nonroot has a stage, strictly later than its parent's, and a public index $i(v)\in[n]$. Skips and repetitions are allowed. The left query has $u=x\oplus\alpha$ and one word per nonroot
$$
 V_v=B_v+(-1)^{u_{i(v)}}\,g_v(B_{\mathrm{par}(v)}),                  \tag{1}
$$
where $B_{\mathrm{root}\ j}=\alpha_j$. The functions $g_v$ are completely arbitrary, with values in $G_v$. Thus reusing a bit, combining the digits of *one* parent, and using different moduli are allowed. Each query, including all its words jointly, is uniform for every target. This follows by triangular inversion for the left query. The full single-server TVs are zero at every fixed database, with noncommunicating servers.

Use any abelian group for the additive decoding identity, with two distinct encodings of 0 and 1. Allow arbitrary functions of the database. Assume recovery has the form
$$
 X(u\oplus\alpha)=\sum_d A_{d,X}(u,V^d)+R_X(\rho;u),              \tag{2}
$$
where $V^d$ denotes the **whole** stage $d$ of the public words, and $X(\cdot)$ here is identified with its encoding. A term of $u$ alone can be included. The left may compute all its contributions and send just their sum when the alphabet allows. It can also send an arbitrary answer, provided its contribution to (2) has this decomposition. The right sends $b$ bits. Its entire function $u\mapsto R_X(\rho;u)$ must be available from those same bits and the right seed. This permits a new decoder at every seed and carries **no** hypothesis of linearity, bounded degree, support preservation, or limited mixing of input blocks. There is no restriction on time or local storage. Additional independent public or server tapes can be frozen through the auxiliary evaluations and included in the success probability. Require (2) with failure probability $\le\varepsilon$ for each database and target over the actual seed. We test equality in the decoding group, not just classification after a lossy map.

Take one root with $s$ vertices in its tree, including itself. Put
$$
 f(t)=\tfrac12\max(0,\log_2(t/32))^2,\quad f(0)=0 .
$$
For $n\ge256$, assume $f(n)-\log_2 s>f(256)$, and set
$$
             m_*=\left\lceil32\,2^{\sqrt{2(f(n)-\log_2 s)}}\right\rceil .
$$
Then, if $2sN^2\varepsilon<1/2$,
$$
            4s\,2^{n-m_*} b\ \ge\ 2^{n-1}-1.                    \tag{3}
$$
In particular, if $\log_2 s\le(\gamma+o(1))a^2$ for fixed $\gamma<1/2$ and $\varepsilon\le N^{-5}$,
$$
           \log_2(b+1)\ge n^{\sqrt{1-2\gamma}-o(1)}.            \tag{4}
$$
The lower bound works for **any** such root. All trees need to be large if the correction is short.

Here is the total-bit consequence. With $M$ nonroots in all, the four widths are
$$
   n+\sum_v\lceil\log_2|G_v|\rceil,\quad
   n+\sum_v\lceil\log_2|G_v|\rceil,\quad b_L,\quad b
$$
in order left query, right query, left reply and right reply. Trivial groups can be deleted, using their constant effects in their children's public offsets or assigning those children to any earlier root with a constant function. For tree bounds one can also keep them if their number is charged. If $b$ or an upload already exceeds $2^{a^2}$ stop. Otherwise $\log_2 s\le a^2+1$ under the nontrivial-group convention, and (3) forces $m_*=O(a^2)$ whenever it applies. Thus, for $\varepsilon\le N^{-5}$,
$$
     \log_2 C\ge f(n)-O((\log a)^2)=\tfrac12a^2-O(a),\quad
                  C=U_L+U_R+b_L+b .                          \tag{5}
$$
An injective lossless encoding of either whole query has the same implication since the query contains independent uniform words. Conversely (3) itself is a seed-size versus **actual download** test, not a requirement to pay for every word under any possible new query distribution. In BPP the public prefix contribution in (23) uses the current stage, the fixed public polynomial coefficients and $u$. The earlier hidden labels enter that computation by the current masked words. The final correction in Theorem 22 is evaluated at $u$ on the seed side. These are exactly the dependencies of (2). The small-error truncation of [PAD-FRONTIER](PAD-FRONTIER.md) uses a modified support and a local completion that can mix stages. It need not satisfy the premises here.

## 2. Expanding an actual difference

Fix a database and the tapes. All pairs in this proof will be **auxiliary evaluations** of the original algorithm. No server sees a bundle of correlated sessions in a privacy game. At a fixed public $u$, compare two right seeds differing only at a vertex $v$. For a root take a flip of its bit. For a nonroot the difference to test is a change of the word $V_v$ in the contribution of its birth stage. Realize it by changing $B_v$ alone. Since stages are strictly increasing along paths, every other word in this stage agrees. Use the second value minus the first for differences.

Subtract the two instances of (2). For the root the left side is a difference of input records. For a nonroot it is zero, and we solve for the single birth-stage difference. In either case what remains is a difference of right corrections, and changes in contributions at stages containing **direct children** of $v$, with known signs. At such a stage, the public words that change are precisely among these children, since later $B$'s are held fixed. A child $w$'s public increment is
$$
                  \Delta_w=(-1)^{u_{i(w)}}\lambda_w,\qquad
                  \lambda_w=g_w(B_v^1)-g_w(B_v^0).
$$
The two instances use the same pads at every child. The difference being solved for does not use those pads, so we may choose their common values before doing the subtraction.

Telescope a stage change by moving its affected words one by one. The difference for $w$ can be evaluated at two actual seeds differing only at $w$. From the first state of the parent, add the increments of preceding children of this stage to their pads, and then compare with and without the increment at $w$. Equivalently work backwards from the second state, subtracting the increments of later children and undoing the change at $w$. The two ways describe exactly the same pair of **stage** words. Descendant stages need not agree between these ways. This is why we require the decomposition in (2). Apply the same subtraction recursively to each of these birth-stage differences. There is one recursive call per child. At a leaf the right correction alone is left, up to sign.

## 3. Controlling the number of distinct seeds

A call will range over a public subcube with $m$ free positions. Its two incoming seeds are already fixed there. Across the original cube, the call for a vertex can occur on a partition into many such subcubes. The partition only uses public positions, forest sizes and tie rules. The right-hand letters $B_v^0,B_v^1$ need not be independent of one another. We will keep the number of *distinct* right answer evaluations small while expanding all $2^n$ identities.

At each vertex, order **all** its children by nonincreasing subtree size, with public ties. For the child in place $j$ its subtree size is at most that of the parent divided by $j$. If there is a child let $h$ be the first. Split the free positions into $A,B$ as evenly as possible with $i(h)$ in $A$ if free. Assign a child to the corresponding part by its index, assigning fixed positions to $A$. At each affected stage, first process its $A$ children in increasing place and then its $B$ children in decreasing place. Use the forward telescope for the former and the backward telescope for the latter.

There is a special choice at $h$ that avoids paying a factor two on every step down a long path. Take its common pad in the parent subtraction to be its incoming value if the sign at $i(h)$ is positive, and that value **plus** $\lambda_h$ if negative. In the negative case it moves back by $\lambda_h$. Since it is first in its own stage, the resulting pair for its birth-stage difference is exactly the same pair of seeds as in the positive case, in reverse order. More precisely start with parent state 0 and the original pad at $h$, and compare with that same seed with $\lambda_h$ added at $h$. Use the sign as an external multiplier. These two seeds are independent of the whole current subcube. The recursive call at $h$ thus keeps $m$ free positions. The two right answers needed in the **parent** subtraction may depend on the orientation. There are at most four of them on that subcube.

For a child in place $j\ge2$ fix only the free positions on which the seed pair used for its telescope depends. This loses at most $j$ positions. They are the indices at or before it within its side of that stage in order of increasing place, and possibly $i(h)$ if not already present. They all have global place at most $j$. The same number is at most $\lceil m/2\rceil+1$ because we work from the nearer side. No dependence on the other side is needed, even if the contribution is an arbitrary function jointly of every word at that stage. Thus the next count obeys
$$
         m'\ge\max\{m-j,\ \lfloor m/2\rfloor-1\},\quad j\ge2.      \tag{6}
$$
To bound the loss, $f(m)-f(m')\le\log_2 j$ for $m\ge256$. For $j=1$ it is zero. For $2\le j\le m/2$, $f(m)-f(m-j)$ is convex in $j$ by concavity of $f$ on $[128,\infty)$. Compare with the concave $\log_2 j$ at the endpoints. At $2$ the difference is below one, by $f'(128)=2/(128\ln2)$ and monotonicity of the derivative on this interval. At $m/2$ it is $\log_2(m/32)-1/2$. For larger $j$, use $m'\ge m/2-2$ and $f(m)-f(m/2-2)\le \log_2(m/32)-1/2+2f'(126)<\log_2(m/2)$. This proves the inequality. The product of places on a path is at most $s$, so every recursive subcube has dimension at least $m_*$. In fact the potential never reaches $f(256)$ by the strict hypothesis, which justifies every step. At any given vertex the incoming subcubes form a partition. Their count is at most $2^{n-m_*}$. Hence across **all** public words $u$ we need at most $4s\,2^{n-m_*}$ right answers.

## 4. Error and information counting

Take the starting seed uniform, with its root flip. For a single fixed $u$, each of the at most $2s$ actual seeds in the subtractions has the original uniform marginal. Indeed each modification is a root bit flip or the addition of a value determined by earlier word values and $u$ to a pad. Tracking the two inputs to a step jointly is harmless. Both are triangular maps of the initial independent variables, and at the coordinate being changed the offset depends only on strictly earlier coordinates of the initial seed. This remains true for the oriented child pair, for the backwards telescope, and when one earlier value affects many later comparisons. The choices of sides and stages do not inspect any pad. Equal values in a pair can be used as they stand.

For each such uniform seed, the target evaluated is $u\oplus\alpha$ for its own root string, which is **not** independent of it. The failure probability is at most $N\varepsilon$ by a union over all fixed targets. Next take a union over all $u$ and all calls. This gives the error budget $2sN^2\varepsilon$, without independence between calls or a promise for fixed seed prefixes. A uniform database can be averaged into this assertion. There is a fixing of the initial seed and all independent tapes for which the reconstructed table of root differences is right on more than half of all databases.

Set the records with the selected root bit zero to zero, leaving the other $N/2$ bits uniform and independent, and do the preceding averaging for this distribution. The differences determine **all** these bits, since the two input encodings are distinct and the order in the difference is known. At the fixing above, the list of at most $4s\,2^{n-m_*}$ right answers therefore has more than $2^{N/2-1}$ different values. This proves (3), and (4)–(5) follow. In particular, neither a matrix-rank estimate nor a statement about access to individual right coefficients is used here.

## 5. Boundaries

An implementation can change (1) or (2). One possible change is to give several positions joint control of the sign or to let one pad depend simultaneously on a large bundle of unrelated ancestors. Another is to make the actual left contribution depend on products of different stages. In that case a telescope comparing the same two *stage* words need not give the change in the whole function. The result also does not apply to a rare-error protocol whose additive group identity often fails but whose final rounded bit is usually correct. It is not a lower bound for all prefix encodings, all simultaneous protocols, or arbitrary multiround PIR.
