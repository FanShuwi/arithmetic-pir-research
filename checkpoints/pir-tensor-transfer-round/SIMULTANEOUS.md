# Both requests can stay simultaneous while removing all errors

## 1. Statement

Consider ordinary information-theoretic, one-round, two-server bit PIR. The two honest, noncommunicating servers each have the whole $N$-bit word, $N\ge2$. The user makes two requests before getting either answer. There is no setup at the user. Charge the four worst message lengths $(u_A,u_B,v,w)$ in bits. Arbitrary local functions and large public tables are allowed. Privacy is against each server separately and concerns the **whole** view at the actual database. There is no privacy requirement for the database against the user. Server tapes may be correlated with each other but are independent of the user and inputs. Fixed widths are convenient. Framing four variable lengths bounded in sum by $C$ is also possible at constant-factor worst overhead.

Let $n=\lceil\log_2 N\rceil$, $u=\min(u_A,u_B)$. Let $\epsilon$ be average error over an independent uniform database and position. Let $\zeta_A,\zeta_B$ bound the TV distances between the single-role query laws at any two positions. In this simultaneous model queries do not depend on the word and these distances are bounded by the corresponding full-view leakages. Put $g=1-2\epsilon-\zeta_A-\zeta_B$.

**Theorem.** If $g>0$, there exists a **simultaneous**, perfectly private protocol correct on **every** choice of its finitely many fair coins with deterministic replies and lengths bounded by
$$
 \boxed{\quad
 \big(O(n(u+n)/g^2),\ O(n(u+n)/g^2),\
           O(n(v+1)/g^2),\ O(n(w+1)/g^2)\big).
 \quad}                                                        \tag{1}
$$
The shorter original request may be on either side. In particular the conversion also works for the mean-correlation plans of [PLANS §1](PLANS.md) with one completely unpriced request. It preserves the target scale $\log_2 C=o((\log_2\log_2 N)^2)$ whenever $\log(1/g)=o((\log\log N)^2)$. It does not itself establish that scale, and need not preserve linearity of answers, number of random bits, efficient construction or near-optimal polynomial running time. For an arbitrary interleaved starting protocol use the different result in [REPAIR](REPAIR.md). For small enough errors that result has only constant-factor communication overhead but can add contacts.

Here is why mere amplification does not give (1). On an individual word one can independently repeat on the order of $n$ times and make a failure very unlikely. An input word with failures at a particular seed can still exist for **every** seed. Repeating until a union bound over all $2^N$ words succeeds could cost order $N$ repetitions. Instead we arrange that, for *each* word, the residual failures can be covered by **fifteen labelled entries at each endpoint**. The failing edges and their assignments may change entirely with the word. The query graph never changes with it.

## 2. An ordinary matching with small worst-input error

We first produce a base protocol with $M=2^m$ slots on each side. At target $i$ it asks $(s,\pi_i(s))$ for a uniform slot $s$ and a public permutation $\pi_i$. At the left slot there is one deterministic $v_0$-bit answer function, at the right slot one deterministic $w_0$-bit function. There is a public decoder depending on $i,s$. At each fixed word $X$ and target $i$ the set $E_{X,i}$ of erroneous left slots has size at most $2^{-12}M$. We need
$$
        m=O((u+n)/g^2),\qquad v_0=O(v/g^2),\qquad w_0=O(w/g^2).
                                                                    \tag{2}
$$
This step is empirical balancing, included to pin the dependence on both uploads. Compare [the parallel plan proof](../pir-galactic-boolean-round/PLANS.md). Swap the roles first if necessary so the shorter initial request goes to B.

* Freeze both server tapes for at least the original mean success. At each position, trim the original joint law to put its marginals below two fixed reference marginals, one at each role. First remove excess on A, then on B. This discards at most $\zeta_A+\zeta_B$ of the original mass. Fill the two resulting deficits with any coupling of them, predicting fairly on the added mass. The mean sign correlation is at least $g$ since discarded mass had score at most one. The new marginals are identical across positions. Draw an A name and all the conditional B requests and decoder choices, one experiment per target. This is a random plan $s$, independent of $X$, with a single A response and a B name $q_i(s)$ of length $u$ having the same law at every $i$. For a given $s,i$ all coins used in the reading can be part of the plan. The original A name need never be sent. One can start at this point with any plans satisfying [PLANS (1)](PLANS.md).
* Assume $g\ge 1/N$, since otherwise one whole-word answer from a side with a nonempty answer alphabet fits (1) and no target-dependent request is necessary. Relabel positions by a random permutation and mask the word by a random $N$-bit string. Undo the mask in the reading. For each $X,i$ the transformed instance is uniform, so its mean correlation, also averaging over plans, is at least $g$. A list of $2^r$ relabellings, $r=O(n)$, chosen before receiving the database, suffices for the mean correlation at **each** $X,i$ to be at least $g/2$. Indeed average over the plans first and apply Hoeffding to $N2^N$ bounded functions of the relabelling, using $2^r\ge 32(N+\ln N+1)/g^2$. Include a uniform list index in the B name. Its joint law with the chosen B name still does not depend on $i$.
* Take an odd $l=O(1/g^2)$ independent plans with independent list indices, using majority to make error at most $2^{-18}$ at each $X,i$. For example choose $l\ge 8\ln(2^{18})/g^2$. The B name now has $u'=l(u+r)$ bits. There are $lv$ and $lw$ answer bits, in the current order.
* Sample $M$ independent such plans and give each an equally likely slot. Choose $m=O(n+u')$ so that for every $X,i$ the error in these slots is at most $2^{-16}$ and for each $i$ the empirical B law has TV at most $2^{-16}$ to its original common law. Apply Hoeffding over $N2^N$ error tests and $N2^{2^{u'}}$ subset tests. For example $m=64+2(n+u')$ suffices. This is a choice of a public finite table. Make a B slot list using the names for one fixed reference target. For each $i$, match equal B names to this list first, then pair unused slots arbitrarily. This is a permutation $\pi_i$. At most $2^{-15}$ of the slots have changed B name. Even counting every such slot as a mistake gives the claimed $2^{-12}$ bound.

When the roles had been exchanged, exchange back, invert the permutations and reindex the public decoders. The error counts are unchanged. This proves (2). In the rest of the proof, procedures can inspect any base plan, including the underlying local functions of the opposite role. All are public descriptions, not an extra link.

## 3. Different targets align different subsets

Take
$$
 k=8n,\qquad p=256k,\qquad
 \ell=pm+128(n+1),\qquad d=pm+\ell,\qquad D=2^d .
$$
Choose public $k$-subsets $S_i$ of $[p]$ with $|S_i\cap S_j|<k/4$ whenever $i\ne j$. To see existence, given one set, the probability a uniform $k$-subset contains some specified $k/4$ of its elements is at most
$$
             \binom{k}{k/4}(k/p)^{k/4}\le 2^{-k}
$$
after a union bound over the choices. Another union bound over pairs suffices.

On each side the actual names are $D$ vertices of the form
$$
             (a_1,\ldots,a_p,z)\in [M]^p\times[2^\ell].
$$
For each target $i$ and each fixed **ordered projection** $(a_j)_{j\in S_i}$, choose a uniform random bijection from the corresponding set of left vertices to the set of right vertices satisfying
$$
                         b_j=\pi_i(a_j)\quad(j\in S_i).
$$
Different targets and different projected tuples use independent choices. Each fiber contains
$$
                F=2^\ell M^{p-k}=2^{d-km}\ge 2^{d/2}               \tag{3}
$$
vertices. Every $i$ thus has one perfect matching, even if two different colours give parallel edges. All these bijections will be fixed **once for all databases**, by the existence proof below. The actual user asks one uniform $d$-bit vertex and its matched vertex under the requested colour. Both uploads have length $d$. Each entire name is uniform on its respective side. Neither server learns the selected subset from its name.

Each role first returns the old answers on **all** its $p$ slots. The client can compute the majority reading on the $k$ aligned coordinates (fix one tie rule). For each $X$, form the bipartite multigraph of **bad** edges where this majority gives the wrong bit. To be bad, at least $k/2$ selected left slots must belong to $E_{X,i}$. Equivalently this many selected right slots must belong to $\pi_i(E_{X,i})$. In particular the test is local to either endpoint given the colour and word. A single wrong seed or an undetectable mistake at the client is allowed here.

## 4. Two simultaneous properties of the random graph

Let $r=N+d$ (an integer). We will use a graph with both properties:

* no vertex set of size $1\le s\le 2r$ spans $4s$ or more edges in the full graph, counting multiplicities;
* for every word $X$ there is no **simple path of $r$ edges** all bad for $X$.

The first assertion does not involve the word. For size $s$ the probability of a violation is at most
$$
            (2D)^s(Ns^2)^{4s}(2/F)^{4s}.                           \tag{4}
$$
Indeed specify the vertices and $4s$ **distinct coloured** edge tests. Inconsistent prescriptions have probability zero. Consistent ones within each bijection have distinct inputs and outputs and probability the reciprocal of a falling factorial in $F$. By (3), $8r\le F/2$. This gives (4), including for parallel edges. To check the slack, $d\ge256$, $n\le d/128$, and
$\log_2(2r)\le 2+n+\log_2 d\le d/16$.
Thus the base-two logarithm of (4) divided by $s$ is at most
$5-d+4n+8(d/16)\le-d/4$. The sum is below $1/4$.

For the second assertion fix $X$, the starting vertex and a sequence of $r$ colours. Adjacent colours must differ since each is a matching. Expose the walk one edge at a time. Stop upon repeating a vertex. At the $j$th exposure, while the previous vertices are distinct, the required match is still unexposed. In fact the current vertex was fresh upon arrival and the outgoing colour differs from the arriving colour. This also works on reverse traversals. Conditional on the entire revealed past, the destination is uniform on the appropriate fiber with at most $r$ names removed.

At that destination, examine the **next** colour. Under the uniform law on the complete fiber the coordinates outside the arriving subset are independent uniform slots. Fewer than $k/4$ positions of the new subset were fixed, regardless of the old values. To have the next edge bad, at least $k/4$ new positions must then be in that colour's erroneous set on this side. Thus, for either direction of arrival, its conditional probability before removing used vertices is at most
$$
             2^k(2^{-12})^{k/4}=2^{-2k}.
$$
Removing used vertices and insisting also on a fresh destination give an upper bound $2^{1-2k}$ on the joint event of freshness and failure of the next edge. We do **not** condition first on freshness. No test of this next error exposes the remaining part of its matching. The error of the **first** edge is not charged. Hence a union bound for any forbidden path on any database is
$$
          2^N (2D) N^r (2^{1-2k})^{r-1}<1/4 .                     \tag{5}
$$
Indeed the base-two logarithm is at most $r+1+nr+(1-16n)(r-1)$ and $r\ge258$. A simple path is needed here, since an edge already revealed would not have the claimed conditional law.

Both properties therefore hold for some fixed choice. The factor $2^N$ is present in (5), where it is paid by the *length of a witness path*, not the number of slots sent by either server.

## 5. Fifteen labelled corrections at each vertex

For a given word, any nonempty subgraph of the bad graph has a vertex of degree at most 15. Suppose instead there were a subgraph of minimum degree at least 16. It has more than $2r$ vertices by the first property. Run depth-first search on that subgraph, restarting on new components if necessary. When exactly $r$ vertices are finished the stack has at most $r$ vertices, since it is a simple path and the second property excludes $r$ edges. Every neighbour of a finished vertex is finished or on the stack. These at most $2r$ vertices span at least $16r/2$ edges, contradicting the first property. The incidence count within the finished set costs a factor of at most two even for parallel edges.

Remove a vertex of degree at most 15 at a time in a public deterministic order, assigning its remaining edges to it. Every bad edge belongs to exactly one endpoint. Both servers can compute this same assignment locally, from $X$ and the public graph. At a queried vertex send 15 pairs, padded with a null label. A pair consists of the edge colour $i$ and the **actual bit $X_i$** for an assigned edge. A vertex has at most one edge of each colour. In particular a report of the requested colour cannot refer to another edge with that same colour and endpoint. The client uses the correction if present at either side and the ordinary majority otherwise. This is always correct and needs no follow-up.

The four worst lengths are exactly, after padding,
$$
 \big(d,\ d,\ pv_0+15(\lceil\log_2(N+1)\rceil+1),\
                  pw_0+15(\lceil\log_2(N+1)\rceil+1)\big).          \tag{6}
$$
All messages are ordinary bit strings. Each reply is one deterministic function of the word and its own vertex, including all corrections. The complete one-server view at a fixed word has TV zero because each matching is a permutation. The client uses exactly $d$ independent fair bits. There is no database privacy. The additional entries can reveal bits other than the one requested. The constants in this argument were chosen for simple inequalities and are not suggested implementation parameters.

**Cost of computation.** The combinatorial tables may be found by exhaustive finite search when given finite tables with the stated guarantees, using integer tests for fixed finite instances. The final matching can be stored in $O(N D d)$ bits and its properties checked by exhaustive enumeration. At an actual word the servers can evaluate the two base response tables and test $ND$ edges, then peel the failures by adjacency lists. This may be exponential in the communication budget. The earlier balancing may require truth tables exponential in $N$. Public tables are selected independently of the actual word. No local setup is assumed at the user. This proof is about existence and communication, not polynomial-time uniformity or an arithmetic circuit result.

## 6. Consequences and limits

1. A search for $\log C=o((\log\log N)^2)$ with simultaneous queries can focus on **mean** advantage $g=2^{-o((\log\log N)^2)}$ and a single short-name dictionary with the other side unconstrained as in [PLANS](PLANS.md). The output still has two simultaneous uploads and worst-case zero error. A lower bound on perfect simultaneous **arbitrary** bit PIR transfers with the explicit overhead (1). A lower bound assuming linear replies does not.
2. A nonadaptive two-probe decoder with query marginals bounded by $c$ times fixed reference laws converts to this setting at loss $c$ in mean sign correlation. Put mass $1/c$ on the original experiment. Couple the two remaining marginal deficits with a fair guess on that mass. For smoothness over $m_0$ positions take the uniform laws and $u=\lceil\log_2 m_0\rceil$. From the final PIR one obtains a perfectly smooth two-probe code: store both sides as two halves, pad answer alphabets and uniformly randomize the order of the two probes. Each probe is uniform. Any fraction $\delta$ of corrupted symbols causes error at most $2\delta$ by a union bound. The alphabet **grows**, and the block length is twice $2^d$. The binary alphabet lower bounds for relaxed decoding are not contradicted. See [PRIOR](PRIOR.md) for the scope of the comparisons.
3. The two design choices matter. Repeating every colour on the same $k$ coordinates leaves the next edge constrained on all its positions. Giving every colour the Cartesian power of its old matching can even preserve a high-degree bad component at every power. Neither an expected-degree estimate separately at each word nor a high-probability correctness statement for each fixed seed replaces (4)–(5).
