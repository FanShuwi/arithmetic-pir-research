# Simultaneous alignment with two actual answers

The key change from [FANOUT](FANOUT.md) is that a client may read the **left** answer in a different way on every single edge, even nonlinearly. We pay for that **whole answer**, once on each aligned group. Also a single alignment can control an arbitrary small family of probes, including off-diagonal contributions from other records. We will obtain two communication consequences. One matches the square-log order for a locality property without assuming any sparsity of the dictionary. The other tests dense answers whose mixing can change with the entire query.

## 1. Query and decoder hypotheses

Use one simultaneous pair of physical queries. A bit database has $N=2^n$ positions. The right query is $\rho=(v,B)$, on the left $(u,Y)$, with
$$
           u=x\oplus v,\qquad Y=\Phi(u,v,B).                          \tag{1}
$$
Here $x$ is the target, $u,v$ are $n$-bit words, and $B\mapsto\Phi(u,v,B)$ is a bijection of finite sets. For the width bound on database responses we use deterministic answer rules, or independent tapes which can be frozen through the tests. The queries are database independent. The sampler can be arbitrary. Let $\eta$ bound failure of (1) at each target, $\zeta_L,\zeta_R$ bound pairwise TV of each complete individual view, and $\varepsilon$ bound error at every fixed database and target. Use
$$
                       \kappa=\eta+\zeta_L+\zeta_R .
$$
A decoder on compatible pairs uses these queries, the target and the two answers. With extra independent tapes the tests can include them. A decoder using a private random variable conditional on the queries can also be represented with a fresh independent tape and the conditional law on each pair, provided the structural assumptions below apply after that representation. There is no conditioning of the privacy guarantee on the private tape.

Reserve $l$ of the $n$ positions as hidden positions of $v$, and use a subscript "out" for all remaining positions. In the basic version each hidden position has its own part of $B$ and of $Y$. Holding $u$ and $v_{\rm out}$ fixed, the part map is a separate permutation depending on that hidden bit only. The remaining pad map may depend on $u$ and $v_{\rm out}$ but on no hidden bits. There need be **no independence of sampled parts**. The proof also works if the parts are groups of hidden bits, one group per slot needed in Section 2. In particular this covers full pad trees separated by hidden ancestor as in [PREFIX](PREFIX.md).

Another version works for
$$
 \Phi(u,v,B)=D_{u,v_{\rm out}}\left(B+\sum_{i\ {\rm hidden}}\phi_i(u,v_{\rm out},v_i)\right)
$$
on any common abelian pad group, with $D$ a permutation. The shifts may mix all pads. In [RECTANGLE](RECTANGLE.md), for example, one can reserve entire $g$-bit slots and partition them into groups rather than single bits. In the main inequalities below $h$ is the smallest number of bits in any group. Round $h$ down to a multiple of $g$ for indivisible slots. With a new choice of $\Phi$ one must actually prove the coupling described below.

Let $b_L,b_R$ be the two actual fixed answer lengths **in bits** after any compression. In an ordinary implementation with all independent pads used, the uploads have widths $n+\lceil\log_2|\mathcal B|\rceil$ each, where $\mathcal B$ is the pad alphabet. Other encodings pay their actual two lengths. No upper bound on either upload, running time or storage is used. Assume two noncommunicating sites with the whole database and no independent setup advice to the client about the database. All tests are mathematical auxiliary evaluations. Nobody sends collections of aligned sessions to a server in the privacy experiment.

We need the following property of the readout. At a compatible pair let $Z(u;\rho)$ be a statistic calculable from the right answer, $\rho,u$ and the frozen tapes. Let $A$ be the actual left answer. There must be a rule that, on success, computes $Z$ from the requested bit, $A$ and the queries, and a rule that recovers the requested bit from $Z,A$ and the queries. Both rules can depend on the edge. Thus this covers additive recovery
$$
             X_{u\oplus v}=L(A,u,\rho)+Z(u;\rho)
$$
in any field or abelian group, with distinct encodings of the bits. The left contribution is allowed **all** the other query information, including $B$. In the first application below we use just this additive version. In the second we can even allow other maps with the two stated directions. For linear simultaneous answers over a finite field on field databases, exact linear recovery has the additive form. For binary affine answers on bits, arbitrary exact decoding implies this form on each edge by the kernel test. We never infer the two-direction property for arbitrary nonlinear decoding. In particular the entire right answer may contain more information than a statistic $Z$.

## 2. The alignment

Use a reference right marginal and a reference left marginal at one fixed target. The pushforward of the right law by (1) at $x$ is within $\kappa$ of the left law, by the real coupling and both TVs. This holds also backwards because the map is invertible. As in [MIXED-PADS](MIXED-PADS.md), the share marginals are within $\kappa$ of uniform. Change them both to uniform with unchanged conditional pad laws $\mu_v,\nu_u$ (arbitrary at missing shares). Call this right experiment the reference experiment below. We have
$$
             \mathbb E_{u,v}\operatorname{TV}(\Phi(u,v,\cdot)_*\mu_v,\nu_u)
                              \le 3\kappa,                           \tag{2}
$$
for **independent** uniform $u,v$, by averaging over all labels. Every fixed target succeeds under the new right law and the deterministic compatible partner except with probability $\varepsilon+2\kappa$ at most. For the usual independent uniform pad law and exact privacy this is just the original experiment.

Consider $m$ specified words $u_j$ which may depend on $v_{\rm out}$ and a common independent parameter but not on the hidden bits or pads. Duplicates can be merged. Split the $l$ hidden positions into disjoint groups, assigning at least $h=\lfloor l/m\rfloor$ bits to each $j$ (or the rounded group bound above). Draw $v^0$ uniform, $B^0\sim\mu_{v^0}$. Write $v(y)$ for $v^0$ flipped by a word $y$ on the hidden positions, $y\in\{0,1\}^l$. We construct one array of right queries $\rho(y)=(v(y),B(y))$. Across the array, at word $u_j$ the **whole left query** is independent of the $j$th group of $y$ when the other groups are fixed.

Indeed, as each group is flipped in turn, apply the inverse pad map at the new hidden setting to the old pad image at $u_j$. The change affects only the assigned part in the separate version. In the additive version it adds the old-minus-new contribution from that group evaluated at $u_j$, independent of the other groups. The operations commute and give the claimed property regardless of the order. This construction needs only $m\,2^{l-h}$ different left answers for **all** $m2^l$ trials, including when the client decoder uses the complete pair.

For each fixed relative $y$, $\rho(y)$ has law within $6mN\kappa$ of the reference experiment, also jointly with the independent public parameter. Every intermediate share is uniform, as it is changed by a fixed relative flip. At each step the two costs from (2), averaged over that share, are at most $3N\kappa$ each even for a chosen $u_j$ by summing over the $N$ words. Propagate accumulated errors by TV contraction. For an endpoint $u_j$ tested at $\rho(y)$ the target $u_j\oplus v(y)$ may be a function of the seed. A union over targets in the reference experiment gives failure at most $N(\varepsilon+2\kappa)$. Thus at each $y$ the chance of any failure among the $m$ edges is at most
$$
                 \xi_m=mN(\varepsilon+2\kappa)+6m^2N\kappa.           \tag{3}
$$
These generous bounds allow, for instance, errors and leaks of $N^{-5}$. They do not require a privacy statement at any frozen seed.

## 3. Measuring one block while giving away other probes

Use independent uniform binary tables $G_j$ indexed by all $l$ hidden bits, one per tested database block, embedded in a physical bit database. Fix one block $t$ and a set $S$ of other probes. At each $\rho$ define $Z_j(\rho)$ for $j\in S\cup\{t\}$ using this same one right answer. They can also depend on a common frozen parameter. Include all words used in these probes in the preceding alignment. The following property suffices. At each $y$ on success, given the left answers on the aligned queries, the alignment parameters and all other data $G_{-t}$,

* one can calculate all $Z_j(\rho(y))$ for $j\in S$, and
* the additional value $Z_t(\rho(y))$ lets one calculate a single bit $G_t(y\oplus w)$ where $w$ is fixed throughout the array.

For a fixed right query and fixed auxiliary parameters used in the probes define, in bits,
$$
 H_{t,S}=H_G\left(Z_t\mid (Z_j)_{j\in S},G_{-t}\right).
$$
For $\xi_m\le1/2$,
$$
 \boxed{\mathbb E\,(1-H_{t,S})_+\le
     \delta_m:=m b_L 2^{-h}+H_2(\xi_m)+\xi_m+6mN\kappa.}             \tag{4}
$$
Expectation is in the single reference experiment. In particular, for exact privacy and zero error with bit groups it suffices to take $\delta_m=m b_L2^{-\lfloor l/m\rfloor}$.

**Proof.** Freeze the alignment and the tapes, and write $A_*$ for all distinct left answers. For each $y$ let $p_y$ be the failure probability over the databases. Set $D_y=G_t(y\oplus w)$. On success the two properties above apply, so
$$
 H_G(D_y\mid A_*,G_{-t})
       \le H_2(p_y)+p_y+H_{t,S}(\rho(y)).
$$
To see this expose the failure flag, pay at most one bit on failure, and on success use $Z_t$ given the other probes. Its success-weighted conditional entropy is at most the unconditional-on-success-flag conditional entropy in $H_{t,S}$, by dropping $A_*$ after providing the other probes and averaging the flag. The bound also holds with the right side capped at one. All $D_y$ are independent conditionally on $G_{-t}$. Thus the sum of their individual entropy losses from one is at most $H_G(A_*)\le m2^{l-h}b_L$. Average over $y$ and the alignment. Concavity and (3) give the failure terms in (4). The positive part on the left is bounded by one, so replacing its query law by the single reference law costs only $6mN\kappa$. This proves (4).

One may alternatively take the positive part **before averaging over** $G_{-t}$, using $H(Z_t\mid Z_S,G_{-t}=g)$ and expectation over $g$. Just fix $g$ at the start and use $H(A_*\mid G_{-t}=g)\le m2^{l-h}b_L$, averaging errors at the end. This order matters for nonlinear replies.

The two applications [tag contrasts](CONTRAST.md) and [dense mixing](DENSE.md) specify actual probes and physical databases. In particular, no step of (4) supposes other probes from other sessions have been independently sampled. The comparison must be proved for the **same** list of probes on the **same** right query in the reference experiment.
