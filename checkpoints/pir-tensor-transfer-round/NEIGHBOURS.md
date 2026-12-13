# Changing the address in a real interactive protocol

Here both servers may answer arbitrarily, the client may alternate between them, and later requests may depend on all earlier answers. The lower bound is conditional on a property of **how requests change**, with no restriction on answer length or the database degree of any function. It is stronger than counting the possible requests at the two servers separately. [Holmgren–Wu, Lemma 3.1](https://arxiv.org/pdf/2609.18020#page=8) suggested looking at a replacement while fixing a common transcript. Their transcript is that of an evaluator in a decomposable randomized encoding. Here an anchor is the view at one PIR server. It can depend arbitrarily on the database, the other view can contain private information needed for decoding, and the replacement must be usable in an interactive run.

## 1. Two lists, at very different prices

Let $X$ be a uniform $N$-bit database. The client has a private random tape independent of the database and of the server tapes. The servers have no communication, and their tapes are independent of $X$ (they may be correlated with each other). Fix a public padded schedule including any timing or framing needed for simulation. The total uploads and downloads in bits at role $s$ are $U_s,V_s$, over **all** visits. Use $T_s=(Q_s,Y_s)$ for the transcript, with $Q_s$ the full uploaded string. Write $R_s$ for the tape of that role. Allow average bit error $\epsilon$ on uniform independent database and target. The full views at B, for each fixed database and any two targets, have TV distance at most $\zeta_B$. The first test requires no privacy assumption at A.

Use a public directed graph on the targets with $d$ distinct out-neighbours $\mathcal D_i$ at each $i$ and indegree $d$ at every target. Let $I$ be uniform and $J$ a uniform out-neighbour. Couple two executions on $X$, at $I,J$, using the same server tapes. Use any public coupling of the two client tapes for each ordered pair, independent of $X$ and the server tapes, with the right marginals. In particular using the same tape is legal. Primes denote the second execution. The following lists cover the *requests*, not hypothetical answers.

* B has a list of at most $L_B$ possible $Q'_B$ depending only on $(T_B,R_B)$. Include $Q_B$ in the list.
* A has a list of at most $L_A$ possible $Q'_A$ depending on $(I,T_A,T_B,R_B)$. Include $Q_A$. It does not depend on $J$ or the client tape. These are mathematical lists, not messages of the protocol.

Let $\delta$ bound the probability that at least one actual new stream misses its list. It may be an average over the two runs. Put $h(p)=h_2(\min\{1/2,p\})$. Then
$$
 \boxed{\frac{1+U_A+L_A V_A}{d}
       +\frac{U_B+L_B V_B}{N}
       \ \ge\ 1-h\big(\epsilon+(\delta+\zeta_B)/2\big).}       \tag{1}
$$

One must use **one and the same coupling for both lists**. Separate private marginals would give single-entry lists by separate couplings even for efficient PIR, which would contradict (1). The actual lists can be very long. In particular this is not an unconditional quadratic lower bound on PIR.

### Proof

For every $X$, take as reference the B view at a public fixed target. Call its tape and transcript $R^*,T^*$. Draw this once. It will be used for all centres $i$. The marginal of $R^*$ is independent of the database. Record $W$ consisting of

1. the incoming stream in $T^*$, and
2. the B answers on all its listed streams, always from the initial state, with the same tape $R^*$ and database.

Put the reference input first. Its answers recover $T^*$ so all other list entries can now be computed. The bound on $W$ is $U_B+L_B V_B$ bits, padding when necessary. Feeding arbitrary off-path streams is harmless after defining the protocol on them in any fixed way. There is no charge for a huge random tape in this **entropy proof** because $I(X;R^*)=0$.

For each centre $i$ couple the actual B view at $i$ to this reference, maximally conditional on $X$, then complete the anchor execution by its true conditional distribution. Equivalently first draw a true anchor and couple just its B view to the reference. The mismatch probability is at most $\zeta_B$. Given the common reference and $X$, these couplings can be sampled for all $i$ independently. On mismatch store a failure bit. Otherwise store a success bit, $Q_A$, and A's response table for its list, from the same $R_A$ as at the anchor. Again place the anchor input first. Call these local data $W_i$ of length at most $1+U_A+L_A V_A$ each. They may depend arbitrarily on $X$. They have been generated without the choice of a neighbour.

Given $i,j,R^*,W,W_i$ on success, both anchor transcripts are available. Sample the anchor client tape **from its prior restricted to those client tapes consistent with these transcripts at $i$**. This does not use $X$. Indeed fixed transcripts test a condition on the client tape, and a separate condition on $X$ and the server tapes. The matching operation used only $X$ and the B view. The response tables use only $X$, the tapes of the servers and fixed transcripts. Thus the conditional law of the anchor client tape is exactly this restricted prior even with those extra data fixed. Use the public coupling to sample the new client tape conditional on the first. Simulate the client at $j$. Each time a reply is needed, use any entry of the corresponding table extending the incoming prefix seen so far. The fixed initialization and tape guarantee the same output prefix. If neither stream misses its list, every answer and the final output are correct simulations of the coupled execution. If a needed prefix is missing, guess by an independent fair bit. Do likewise on a view mismatch.

This is a predictor for $X_j$ with average error at most $\epsilon+(\delta+\zeta_B)/2$. On completed simulations its unconditional error contribution is at most the true unconditional error at $J$, which is uniform. A missed list that still permits completion gives the same real prefix answers. Only the detected aborts require fair guesses. No correctness or privacy conditional on keeping a transcript is assumed.

By the chain rule, conditioning reduces entropy, and each target occurs $d$ times, so
$$
  d H(X\mid R^*,W)\le\sum_i H(X_{\mathcal D_i}\mid R^*,W).
$$
This is the conditional equal-cover form of [Shearer's inequality](https://arxiv.org/pdf/0901.0044v2#page=5). Add $W_i$ on the right at its bit cost, then bound each remaining conditional bit entropy by the binary entropy of its prediction error, using the better of the predictor and a fair guess. Average by concavity. The left side is at least $d(N-U_B-L_B V_B)$. Rearranging proves (1). The bound uses overlapping neighbourhoods and expected errors. It needs neither disjoint packings nor a union bound over all perturbed targets.

### Entropy formulation

Under the true coupled experiment let
$$
 e_A=H(Q'_A\mid I,T_A,T_B,R_B),\qquad e_B=H(Q'_B\mid T_B,R_B).
$$
For real $r_A,r_B>0$ use lists of size $1+\lfloor2^{r_s}\rfloor$. Besides the anchor include all incoming streams of conditional probability at least $2^{-r_s}$, using the true **unconditional in $X$** experiment. Markov's inequality applied to surprisal gives $\delta\le e_A/r_A+e_B/r_B$. In particular if $C$ bounds all communication, $d/C\to\infty$, and $2^{r_A}C=o(d)$, $2^{r_B}C=o(N)$, then
$$
                   e_A/r_A+e_B/r_B\ \ge\ 1-2\epsilon-\zeta_B-o(1).      \tag{2}
$$
When a stream is literally unchanged the corresponding entropy term is zero and a singleton list suffices. The entropy test is unchanged by public bijective recodings of whole requests when they also preserve the given transcripts up to bijection. Appending fresh randomness blindly can increase the entropies, which is why cheap replay from a list and optimization of the coupling are more fundamental than a tail estimate under any particular coupling.

## 2. All contacts with A followed by all contacts with B

Now allow any number of rounds inside each phase and any internal computation. Suppose A's full views have TV at most $\zeta_A$ between targets for every fixed $X$. One can **always** implement a variant of (1) with $L_A=1$, avoiding the need to assume an input-independent first request. In this variant one bounds the B-list miss probability under the following experiment.

For each $i,t$ let $\nu_{i,t}$ be the public prior of client tapes conditioned only on the client-side test of consistency with A transcript $t$ at $i$. The pair of client and server tapes compatible with $t$ is a product for fixed $X$. Thus when $t$ has positive probability this is the correct conditional distribution of the client tape. For each $i,j,t$ allowing both tests choose **any public coupling** of $\nu_{i,t},\nu_{j,t}$. In this paragraph assume independent server tapes. For the two targets couple the A transcripts and A tapes maximally given $X$, and use the same independent B tape. On equal first views use the public coupling of client tapes just described. Otherwise sample tapes independently from their respective conditional distributions. This coupling has the correct individual run laws and equality of A views fails with probability at most $\zeta_A$. In (1) one may now take $L_A=1$ and replace $\delta$ by $\zeta_A+\delta_B$, with $\delta_B$ the miss bound for B under this experiment.

The delicate point is that an undetected A mismatch can cost a full error. We need to detect rejection with the right probability without reading $X$ or sending one flag per neighbour.

Let $p_i(t)$ be the prior mass of client tapes passing the A-phase test, so $\Pr[T_A=t\mid i,X]=p_i(t)c_X(t)$ with the same server factor $c_X$ for all indices. Given the anchor transcript $t$, keep it for neighbour $j$ with probability
$$
                         \min\{1,p_j(t)/p_i(t)\}.                     \tag{3}
$$
This is **public** and samples exactly the common part of the two A-view laws, including the server tape, because the same factor multiplies both client masses. The common part has mass at least $1-\zeta_A$ at each $X$. On rejection guess a fair bit. On acceptance draw the old client tape using both anchor transcripts as in Section 1. Apply the public tape coupling conditional on that old tape for $t$, keep A unchanged and replay B using the listed responses. This proves the stated sharper loss $\epsilon+(\zeta_A+\delta_B+\zeta_B)/2$ with no new flag recorded, even though the rejection can depend on the neighbour. Equivalently define $\delta_B$ just on the matched part. Only the two-phase factorization licenses (3), not equality of marginal privacy after arbitrary conditioning.

## 3. A quantitative change-of-request condition

Take $N=2^n$ and the graph of all Hamming changes of exactly $k$ bits, $d=\binom nk$. With the two phases of Section 2 suppose $d/C\to\infty$, $C=N^{o(1)}$ and $\epsilon,\zeta_A,\zeta_B=o(1)$. Choose $r_B=n-\log_2(C+1)-2\log_2 n$. Then
$$
              H(Q'_B\mid T_B,R_B)\ \ge\ (1-o(1))n .                 \tag{4}
$$
In fact any list of at most $\lfloor2^{r_B}\rfloor$ guesses using this view has hit probability $o(1)$. This is a smooth support bound, not just counting the bits written in the second request. It applies for **each** public choice of the tape transports in Section 2.

There is a version using just **single-bit changes**. For every oriented edge of the index cube fix a public coupling of the conditional client tapes. At uniform $I$, flip a uniformly chosen bit, and use the Section 2 experiment with a public thinning step and fresh conditional tapes on the unmatched mass. Let $e$ be the conditional entropy of the new B upload given only the original B upload and B tape. Complete unmatched pairs by any coupling of the two residual A-view distributions given $X$, and their prescribed client laws. Always keep the B tape fixed. Then
$$
                            k e\ge(1-o(1))n .                       \tag{5}
$$
Here assume in addition $k\zeta_A=o(1)$.

Indeed take $k$ successive flips in a uniformly random order of $k$ distinct bits. Every step is a uniform oriented edge, and with the above transition the execution at each intermediate target has the correct distribution even conditional on the entire index path and $X$. On the event of successive matches the user can sample the final tape by composing the public transitions and (3), keeping $T_A$ fixed. Intermediate B answers are not needed. A failure can be detected by thinning, of probability at most $k\zeta_A$. The proof of (1) with this composite transition again forces the final B upload to have conditional entropy at least $(1-o(1))n$ given the initial B view. The chain rule, dropping conditioning down to the previous upload and the B tape, bounds this entropy by $ke$. The same proof along a shortest path bounds the expected Hamming distance on one step by comparison with a Hamming ball on the terminal step.

For example write $a=\log_2 n$. If $\log_2 C=o(a^2)$, one can take $k=o(a)$ with $\binom nk/C\to\infty$, so $e=\omega(n/a)$. Consequently the expected Hamming distance of the two B uploads on one step must be $\omega(n/a^3)$. For the latter bound take terminal radius $D= \lfloor n/(2\log_2(2+U_B))\rfloor$. The number of requests within it is at most $(1+U_B)^D$ (pad the list of flipped positions with blanks), so the terminal hit probability is $o(1)$ and the mean terminal distance is at least $(1-o(1))D$. Use the triangle inequality. In a simultaneous scheme with a uniform first query and a deterministic partner permutation $\pi_i$, take the same first query for every target. Condition (5) then tests the entropy of $\pi_{I'}(r)$ given $\pi_I(r)$ for adjacent targets. It is not restricted to translations, XOR readout, or small left replies.

## 4. Consequences for the label construction

For [ROUTING](ROUTING.md) suppose $n$ data-index labels each use at most $s_0$ bits. A hidden extra label, decoder, or side information in the transmitted plan can have arbitrary width charged to $C$. A change of $k$ positions gives at most $1+\binom nk 2^{k s_0}$ possible requests at B conditional on the anchor. Thus if the charges summed over the first contact are $o(\binom nk)$ and $(1+\binom nk 2^{k s_0})(V_B+1)=o(N)$, error plus half the TV losses approaches at least $1/2$. In particular if $C=o(n^2)$ and all index labels are at most $(1/2-\delta)n$ bits for fixed $\delta>0$, take $k=2$. This recovers a quadratic obstruction for equal-width literal labels even with an arbitrary client decoder and (polynomially) many bits returned in the second phase subject to the displayed costs. The conclusion about equal-width DREs by themselves is already implicit in [Holmgren–Wu](https://arxiv.org/pdf/2609.18020#page=8). Here the choices can be correlated and database-dependent and the first plan need not be an encoding private from the user.

Long labels, globally mixed addresses, or a large per-step entropy of the rerouted query can make this test vacuous. It does not establish the target asymptotic order for general two-server PIR.
