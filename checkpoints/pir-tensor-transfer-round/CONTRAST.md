# A square-log obstruction even when the client uses both complete queries

Use the one-round model and [alignment](BOTH.md), with additive recovery in an abelian group. Both actual messages can be nonlinear. The only extra hypothesis for the main bound is a locality condition on **changes in the right contribution**. In particular this test does not require the left contribution to be a single value known at the left query, a fixed answer basis, sparse support on each input or a bound on the size of field elements used inside the computation.

## 1. Probes and cost

Reserve $p$ visible positions, $l$ hidden positions and $n-p-l$ tag positions. Fix $1\le k\le p$, let $\mathcal J=\binom{[p]}k$, $D=|\mathcal J|$, and suppose $2^{n-p-l}\ge D$. Assign distinct tags to $\mathcal J$. On a tag $J$ use the physical database
$$
               X(z,y,J)=[z|_J=\mathbf0]\ G_J(y),
$$
where $z$ is visible and $y$ hidden. All unused tags carry zero. The blocks $G_J$ are independent uniform binary tables. Each record carries one bit, without a sum over layers.

At right query $\rho=(v,B)$, for the tag $J$ and $W\subseteq J$ take the left share $u$ with visible part $\mathbf1_W$, hidden part zero and tag equal to the assigned tag XOR the tag of $v$. Take
$$
                Z_J(\rho)=\sum_{W\subseteq J}(-1)^{|W|}Z(u;\rho).
$$
A translated visible base and a fixed hidden base could be used as well. On success, adding the corresponding signed left contributions gives one bit $G_J(v_{\rm hid})$ up to a known sign and additive constant: exactly one corner can meet the visible condition. This uses injectivity of the encodings of 0 and 1. If all other data are given, the contrast for another tag is calculable from its left answers. Thus (4) of BOTH applies to $t=J$ and any $d$ additional tags using $m\le(d+1)2^k$ words. In particular
$$
           \mathbb E H_G(Z_J\mid G_{-J})\ge 1-\delta_{2^k}.
$$

Suppose at every fixed right query, changing a database only by changing $G_K$ changes the function $u\mapsto Z(u;\rho)$ by a function **independent of the visible positions outside $K$**. Dependence on all hidden and tag positions is free. This holds, for instance, if the right scalar is database linear and sends inputs independent of any selected visible coordinate to functions independent of the corresponding public bit. Then changing $G_K$, $K\ne J$, cannot change $Z_J$, by pairing the corners differing at one position of $J\setminus K$. Therefore
$$
                         b_R\ \ge\ (1-\delta_{2^k})D.             \tag{1}
$$
Indeed at the same right query all contrasts are calculable from its $b_R$ bits, and each is a function only of its own independent table. The same count works with extra interactions in the **mathematical functions**: if the arrows $K\to J$ where $G_K$ can affect $Z_J$ for $K\ne J$ are acyclic, order the contrasts topologically. The conditional entropy given all earlier contrasts is at least $H_G(Z_J\mid G_{-J})$ since those earlier contrasts are determined by $G_{-J}$. This proof works for a different order at every query and every fixing of the tapes. A partition into $c$ acyclic classes divides the bound by $c$.

For $p=l=\lfloor n/3\rfloor$, $a=\log_2 n$, take
$$
                  k=\lfloor a-2\log_2 a-5\rfloor .
$$
The tags fit for large $n$. Either $\log_2(b_L+1)>a^2$ or $\lfloor l/2^k\rfloor> 8a^2$ for large $n$ and $\delta_{2^k}=o(1)$ if each of the errors and TVs in BOTH is $\le N^{-5}$. Thus in the local or acyclic case
$$
       \log_2(U_L+U_R+b_L+b_R)\ge a^2-3a\log_2 a-O(a).              \tag{2}
$$
Here $\log_2\binom pk=k(\log_2 p-\log_2 k)+O(k)$ by elementary binomial bounds. More generally (1) is a direct tradeoff of the paid bit widths, not a lower bound on an internal expansion. It uses no hypothesis on the computation of the left answer or on the space of contractions for that answer. It permits the client to change that contraction after seeing the entire query pair.

## 2. How much nonlocality is allowed?

A version of (1) permits changes that have **full dependence** on all the visible positions inside the active set and also terms extending outside. At fixed $\rho$ and every assignment of the data, suppose the change in $Z$ when changing $G_K$ can be written as a sum of functions on the positions of $K$, all tag and hidden positions, and at most $d$ additional visible positions **per summand**, which may vary between summands. No common support list is needed. For a term to affect $Z_J$ one must have $|J\setminus K|\le d$. The undirected graph on the possible nonzero interactions has closed degree at most
$$
                 L_d=\sum_{j=0}^d\binom{k}j\binom{p-k}j.
$$
A greedy coloring, or (1) applied to color classes, gives $b_R\ge (1-\delta_{2^k})D/L_d$. For $d=o(a)$ this still has leading coefficient 1 in the log lower bound, and for $d\le(1-\theta)k$ with fixed $\theta>0$ it has leading coefficient at least $\theta$. The qualifier **outside** matters. Merely bounding total degree by $n^{o(1)}$ would allow all $k$ visible positions of any other $J$.

There is another version with no graph condition. At a fixed query and conditioned on $G_{-J}$, suppose all information in the other contrasts about $Z_J$ can be obtained by inspecting at most $d$ of them, selected before varying $G_J$. By (4) of BOTH, the entropy chain gives (1) with the deficit replaced by
$$
           \left(\sum_{j\le d}\binom{D-1}j\right)\delta_{(d+1)2^k}.
$$
This follows by the union and entropy argument in [DENSE](DENSE.md). It is useful when the contrasts themselves are globally mixed. Selection can depend on the actual query and the other data, even in the presence of cycles. For fixed $d$ subtract another sufficiently large constant depending on $d$ in $k$. This still gives (2). For a bound $d=n^{o(1)}$ one can subtract $2\lceil\log_2(d+1)\rceil$ and a sufficiently large absolute constant, retaining leading coefficient 1.

## 3. Applications and limits

* For [RECTANGLE](RECTANGLE.md), the scalar (2) has the absence property for full $g$-bit slots at either role: an input missing a slot has interpolating polynomial missing that slot; in the scalar the corresponding series exponent is zero and the unknown share in that slot does not occur. Use one designated visible bit per visible slot and freeze the other visible bits at the test database, meaning the table is constant in them. Place tags, hidden groups and visible slots in disjoint sets of slots. With $s$ slots, take $\lfloor s/3\rfloor$ visible slots, as many hidden slots, and use at least one tag bit per remaining slot if needed. This gives the leading coefficient 1 with $\log_2 s$ in place of $a$ and the same $\log_2 s-2\log_2\log_2 s-O(1)$ choice of $k$ even with whole-slot groups. In particular for $g=n^{o(1)}$ the leading coefficient is 1 with $a=\log_2 n$ as well. It does **not** need independently sampled constants or a large field. It also survives changing both answers and the actual interpolation so long as the right scalar still preserves those absences. Thus selecting small $q$ and nonuniform correlated pads, omitted by (7) of MIXED-PADS, does not give the desired order with this readout.
* One can replace $P$ in the series formula by a different formal comparison for each input monomial, and still use the same test if the scalar is linear in the input polynomial and absent indices are never reintroduced. There is no appeal to nonvanishing of a specific formal top layer. In particular this statement differs from the single $P$ used for the large-rank proof.
* For separate hidden-root masks, the coupling applies at any depth. The condition on the **right** scalar holds for BPP's support-preserving corrections as explained in [FANOUT](FANOUT.md). Allowing the **left** to send a very wide bank and to change its contribution at each paired right query is a genuine difference from the scalar-left test. Apart from the right absence or mixing hypothesis, the argument no longer uses their correction formula. This is a property of the indicated split, not an assertion about every possible decomposition of a given PIR protocol.
* A dense common bit provides a sanity check on the entropy accounting. Set every putative contrast equal to the XOR of one independent bit from every block. Then all individual conditional entropies given the other blocks are one, yet the total entropy is one. This cannot satisfy the simultaneous estimate (4) for two probes in the small-deficit regime. More general dense mixtures can meet every fixed small-probe test. We give the exact finite example in DENSE. We cannot drop the hypotheses on the joint dependencies merely because each contrast separately has entropy.
* This result concerns the query coupling and the additive split. A change that lets an input on one tag reappear through high-order interactions on many unrelated tag probes is outside the local case. Nor does this show that all two-server PIR queries, in particular a general permutation of one shared random seed, have such an alignment. Actual adaptive interaction with the database is not covered.
