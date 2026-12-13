# When fresh interaction can be removed from a two-server protocol

The test here concerns the **joint law of the two complete streams**, including requests that depend on previous answers. It requires no linearity, bound on the number of measurements, fixed matching graph, or efficiency. One can change the names of local transcripts using the entire word, separately in each replica but consistently across all targets. The test charges for the residual cost of predicting the partners after that change, and for dependencies the renaming would erase. Low cost gives a simultaneous protocol, including exact privacy and recovery at every seed. High cost for one choice of names proves no converse for a different choice.

## 1. Model and a sufficient information bound

Use [DIALOGUE §1](DIALOGUE.md). The server links are private. There is no database-dependent setup at the user. Count all traffic with padding and fixed public order. The budgets $U_A,U_B,V_A,V_B$ count bits in the two requests and the two replies **summed over every round**. Write $C_s=U_s+V_s$, $C=C_A+C_B$, $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$.

Let $X$ be a uniformly random $N$-bit word, $I$ an independent uniform target, $A,B$ the two complete local traffic transcripts, and $\epsilon$ mean bit error. Tapes are independent. Extra common randomness known to both servers can be included by conditioning throughout. In particular a conditional information formula should use that tape alongside $X$ for selecting the old laws, and as public side information in predictor laws. In the following first omit this tape.

Invent two finite site variables $S,T$ by arbitrary kernels
$$
                 J_X(s\mid A),\qquad K_X(t\mid B).
$$
Use independent draws given $X,A,B$. The kernels cannot take $I$ separately. Site spaces have sizes $M_A,M_B$. There is no requirement of a one-to-one encoding, and the same site may represent different traffic on different words. These drawings are analytical operations. **The new client never learns the word and does not draw from either word-dependent kernel.**

The useful quantity, in bits, is
$$
\begin{split}
 \mathcal D={}&
 I(A;B\mid I,X)-I(S;T\mid I,X)\\
 &+\tfrac12\left(I(X;S\mid I,T)+I(X;T\mid I,S)\right)\\
 &+ I(I;A\mid X)+I(I;B\mid X)
       -\tfrac12\left(I(I;S\mid X)+I(I;T\mid X)\right).
\end{split}                                                       \tag{1}
$$
Here $I(\ ;\mid\ )$ denotes mutual information and $I$ *inside* a slot denotes the index. Each line is nonnegative by data processing. With perfect privacy the last line is zero. Under full-view TV bounds $\zeta_s$ at every word it is at most
$$
          \sum_{s=A,B}(\zeta_s\log_2 N+h_2(\zeta_s))
$$
for $\zeta_s\le 1/2$, by the distance to the average marginal, coupling the actual and uniform posteriors of the target, and entropy continuity (or conditioning on a mismatch event). Thus polynomially small statistical leakage contributes $o(1)$.

**Consequence.** Suppose
$$
 \begin{gathered}
 \log_2(2+C+\log_2 M_A+\log_2 M_B)=o(a^2),\qquad
 \mathcal D=o(a^2),\qquad 1/2-\epsilon\ge c>0 .
 \end{gathered}                                                     \tag{2}
$$
Then there is an ordinary simultaneous pair of queries and replies with $\log_2 C'=o(a^2)$, perfect privacy of each entire server view at every database and zero error on every choice of the finite fair coins. The cost bound with parameters is (7) below. No efficiency claim is made for the conversion. It may use enormous input-independent tables and optimize both encoders over the entire set of words.

For deterministic servers, take $S,T$ to be the complete streams of **requests**, including requests sent after earlier answers. At fixed $X$, these streams determine the two local transcripts individually. The first line vanishes even if the replies are arbitrarily nonlinear. With perfect privacy there remains only
$$
              \tfrac12\big(I(X;S\mid I,T)+I(X;T\mid I,S)\big).
$$
Each request stream individually may reveal a long common part of the word. Even when the displayed quantity is huge, changing request names by a different permutation for each word is free in (1). With local private coins the first line matters. Setting the two sites equal to the *full* traffic records instead of the requests can unnecessarily pay for ordinary noninteractive answers, as already seen in [PREDICT](../pir-galactic-boolean-round/PREDICT.md).

## 2. A tail certificate that suffices without a mean bound

Write $p_i^X(A,B)$ for the traffic law at target $i$ on word $X$. Write $p_X(A), q_X(B)$ for its individual marginals averaged over $i$, and $\rho_X(s),\tau_X(t)$ for the corresponding site marginals. The upper-case letters in an argument also denote their realized values. Take arbitrary public subprobability kernels $L_i(t\mid s)$ and $H_i(s\mid t)$ and put
$$
      W_i(s,t)=\sqrt{L_i(t\mid s)H_i(s\mid t)},\qquad
      Z=\frac{p_i^X(A,B)\sqrt{\rho_X(s)\tau_X(t)}}
                       {p_X(A)q_X(B)\,W_i(s,t)}.                  \tag{3}
$$
Use $Z=+\infty$ when the denominator vanishes on a true event. All probabilities involving $Z$ use the **real** protocol with both analytical site draws. If there is a threshold $D\ge1$ with
$$
                   \delta=\Pr[Z\le D]-2\epsilon>0,                 \tag{4}
$$
there is a transfer with norm gain $g=\delta/(8D)$. More generally one may put any nonnegative matrix of operator norm at most one in place of $W_i$. Cauchy–Schwarz proves this bound for the displayed choice by summing $L_i$ along its rows and $H_i$ along its columns.

For the posterior predictors given the target and one site, $\mathbb E\log_2 Z=\mathcal D$. Indeed the first probability ratio contributes $I(A;B\mid I,X)+I(I;A\mid X)+I(I;B\mid X)$. The remaining contribution is
$$
             \tfrac12\big(H(S\mid T,I)+H(T\mid S,I)
                                  -H(S\mid X)-H(T\mid X)\big).
$$
Expanding proves (1). Also $\mathbb E(1/Z)\le1$ even **at each fixed** $X,i$. Cancel $p_i^X$ and fill in all omitted pairs with nonnegative terms. What remains is bounded by $\sum_{s,t}\sqrt{\rho_X(s)\tau_X(t)}W_i(s,t)\le1$. Therefore the negative part of $\log_2 Z$ has expectation at most $1/(\mathrm e\ln 2)$, using $\ln y\le y/\mathrm e$ for $y\ge1$. Under (2) take
$$
     \log_2 D=(\mathcal D+1/(\mathrm e\ln 2))/c .
$$
Markov gives $\delta\ge c$. The tail version also covers a profitable fraction and a very expensive remainder.

## 3. From actual path probabilities to one word-independent signed table

Use [DIALOGUE (3)](DIALOGUE.md), here restated. Put $t_A^X(A)$ equal to the probability that a server on the recorded incoming traffic would produce the recorded answers, and likewise for B. Put $r_i(A,B)$ equal to the probability that the client would send both request streams when fed the two answer streams. Let $\sigma_i(A,B)\in[-1,1]$ be the mean signed output on those consistent client tapes, zero when there are none. Causality and independence give
$$
                    p_i^X(A,B)=t_A^X(A)t_B^X(B)r_i(A,B).
$$
In particular $r_i,\sigma_i$ do not depend on $X$. A prescription of a local stream and compatible behavior of the other machines has probability at most one, so $p_X(A)\le t_A^X(A)$, $q_X(B)\le t_B^X(B)$. The step would fail for general **hidden** correlated tapes treated as independent.

Define two scales, on positive marginals,
$$
          w_A=\frac{t_A^X(A)\sqrt{\rho_X(s)}}{p_X(A)},
       \qquad
          w_B=\frac{t_B^X(B)\sqrt{\tau_X(t)}}{q_X(B)} .
$$
Then $r_i w_A w_B=Z W_i$ wherever $W_i>0$. This equality alone cannot be used as a protocol since it mentions the word. We now make a finite, **input-independent** table. Take
$$
       B_s=2+C_s+\lceil\log_2 M_s\rceil+\lceil\log_2(8/\delta)\rceil
                  \quad(s=A,B).
$$
At A drop local outcomes with $p_X(A)<\delta/(8\cdot 2^{C_A})$ or $\rho_X(s)<\delta/(8 M_A)$. Apply the analogous rule at B. The total dropped probability is at most $\delta/2$ by the four marginal counts, averaged over the target. On remaining outcomes $2^{-B_A}\le w_A\le2^{B_A}$ and likewise at B. Replace $w_A$ by a distribution on the two bracketing powers of two of **exactly** that mean, and similarly at B, independently. Each power used is at most twice the original scale. The letters at A contain the transcript $A$ and exponent $j$ in $[-B_A,B_A]$ or a null letter. Use $B,l$ at B. Set the public table to zero for null letters and otherwise to
$$
    T_i(s,t;(A,j),(B,l))=
       \sigma_i(A,B)\min\left\{ W_i(s,t),
                         \frac{r_i(A,B)2^{j+l}}{4D}\right\}.        \tag{5}
$$
Its block maxima are dominated by $W_i$ **including impossible letters and edges**.

For each word choose the following witnesses in the two spaces $\ell_2^{M_s}(\ell_1^{r_s})$, with $r_s$ the corresponding alphabet size. At site $s$ of A use $\sqrt{\rho_X(s)}$ times the conditional distribution of its letter at $s$ using $p_X(A)J_X(s\mid A)$, with the bracketing or the null letter above. Use zero at a site of zero mass. Likewise at B. Both vectors have norm one. In the bilinear contraction, an untrimmed pair with $Z\le D$ never hits the cap beyond equality. Averaging the two powers and multiplying out their weights gives its unsigned mass exactly
$$
                 \frac{p_i^X(A,B)J_X(s\mid A)K_X(t\mid B)}{4D}.
$$
Every other pair has unsigned mass **at most** this quantity, including zero mass on paths impossible at the word. Thus the surviving correct mass minus incorrect mass, averaged over targets and words, contributes at least $(\Pr[Z\le D]-\delta/2-2\epsilon)/(4D)$. This proves
$$
       \mathbb E_X\left\|\sum_i(-1)^{X_i}T_i\right\|\ge
                         N\delta/(8D)=Ng.                         \tag{6}
$$
No marginal privacy conditional on any forced answer was assumed. When an additional random tape is common to the two servers, use the test conditional on the tape. Fix one value with at least the displayed average of good probability minus twice error before the construction (arbitrary slack is harmless). This fixing is only for the signed score, since privacy of the **new** scheme comes from the transfer.

## 4. All costs of the simultaneous protocol

Assume $8\ln(8\min(M_A,M_B)/g)/N\le(g/4)^2$, automatic in (2). Use [CHANNEL (2), (14)](../pir-galactic-boolean-round/CHANNEL.md), [SCALES (3)](SCALES.md) and [SIMULTANEOUS (1)](SIMULTANEOUS.md). They give a perfectly private simultaneous protocol with mean correlation $\Omega(g^2/\log^2(2/g))$ before the exact correction. Put $u=\lceil\log_2\min(M_A,M_B)\rceil$ and $v_s=C_s+\lceil\log_2(2B_s+2)\rceil+1$. The final **four worst widths** in bits are
$$
 \boxed{\big(O(n(u+n)),\ O(n(u+n)),\ O(n(v_A+1)),\ O(n(v_B+1))\big)
                   \,\frac{\log^4(2/g)}{g^4}.}                    \tag{7}
$$
They account for all old transcript bits if those are used as letters, both quantities identifying the bracketing exponents and the sign. If a transcript is determined by the site and a shorter label independent of the word once that label is fixed, use that shorter label in (5) instead. The scales, tables and optimizing witnesses in the proof may require arbitrary computational cost. No real numbers, setup, coordinatewise private promises or shared tapes are required in the resulting bit protocol. The matching and finite balancing in the cited conversion charge each actual request. Its two query marginals are target-independent, replies are deterministic, and every seed is correct.

Thus any separation at the scale in (2) by **genuinely adaptive** protocols would have to defeat the test even after local, word-dependent renaming or splitting. Failure of this test on one representation is not an interactive advantage. The contrapositive is conditional on the nonexistence of the corresponding simultaneous answer, which is still an open problem.

## 5. How to use the test

For deterministic servers with perfect privacy let $S,T$ be word-dependent injective renamings of the two *reachable* request streams. This preserves the conditional mutual information of the traffic because the word is fixed in the first line of (1). Now (3) has the simpler form
$$
    Z^2=
          \frac{\Pr[T=t\mid S=s,I=i,X]\Pr[S=s\mid T=t,I=i,X]}
               {L_i(t\mid s)H_i(s\mid t)} .                       \tag{8}
$$
Examples of sufficient hypotheses follow.

* If on a fraction $\xi>2\epsilon$ of honest executions the two partners each appear on public lists of sizes $k_A,k_B$, computed only from the corresponding site and target, choose uniform predictions. Then (4) holds with $D=\sqrt{k_A k_B}$ and $\delta\ge\xi-2\epsilon$. The remaining edges can have unboundedly large lists. List cardinality need not bound conditional information on the whole law.
* More generally a mixture of $K$ public joint laws for each target after relabelling suffices, provided that at each word the joint law is a convex combination of these templates. Use the uniform average of their conditional predictions (zero at missing names). Conditional mixture weights can be different at every site, yet (8) gives $Z\le K$. The individual site supports can be huge. In particular if $\log K=o(a^2)$ we lose no order at the target scale. Public lists are a special way to predict, not a necessary condition.

**Calibration with actual traffic.** Take $k\ge3$, $m\ge k$ and a word of $N=m+k$ bits $(P,Y)$. Define a $k$-bit key by
$$
 w_0=P_0\oplus Y_0,\qquad
 w_j=P_j\oplus Y_{(j+w_0)\bmod k}\quad(1\le j<k).
$$
The map to $(w,Y)$ is invertible. The first server sends $w$ without an upload. For a target in $Y$ use that coordinate $d$, for $P_0$ use $d=0$, and for any other $P_j$ use $d=(j+w_0)\bmod k$. Run any simultaneous, exact deterministic PIR for $Y$ having uniform matching requests $s,\pi_d(s)$ on a common power-of-two slot set with at least $k$ address bits, but XOR $w$ into the first $k$ bits of the second request. Both servers know $w$ and can run the original responses after undoing the mask. Decode $Y_d$ and XOR $w_j$ for a prefix target. Every seed works. The first report of $w$ is nonlinear in the physical bits. The full first view consists of this key, a uniform slot and the local answer, and the second view of a uniform slot and its corresponding local answer, all at fixed word. The two TVs are zero. Costs add just $k$ bits to the first download if the base slots are sufficiently long (otherwise pad both uploads with copied uniform bits). One can use a short simultaneous protocol here. This example is to test a criterion, not to improve costs.

Given one **original** request and the target, the other is uniform on at least $2^{k-1}$ possibilities in the min-entropy sense, since $w$ is uniform even after observing either single request, and the base pairing has at most two possibilities. Given the word, the partner is deterministic. The cost (1) for the raw request names is at least $k-1$. Undo the XOR by a word-dependent relabelling at B. Now there are at most two alternatives in each direction and (8) gives $Z\le2$. Some pairs of colours can use coincident permutations at one word and distinct ones at another (compare $P_1$ with $Y_1$ when $\pi_1\ne\pi_2$). No pair of bijections, even chosen after seeing the word, can conjugate those coloured patterns to one **constant** pattern. Thus the tail test is more flexible than common graph isomorphism. Taking $k$ much larger than $a^2$ distinguishes the two tests asymptotically.

The exact small example in [reindex.log](reindex.log) uses $k=m=3$, a uniform binary parity mask and the same rule. It also tests a stochastic grouping at both ends and a variant with private server tapes, using rational coefficients and squared radicals. These checks are finite. Equations (1)–(7) supply the general argument.

## 6. Two different kinds of additional information

**Part of the same execution.** The client can mark the two paths with a common $b$-bit tag $Y$ computed from its own target, replies and tape, even if the original servers could not determine it. Apply (1)–(7) with $A'=(Y,A)$ and $B'=(Y,B)$, using the joint law of the tagged paths. Charge the extra $b$ bits in each transcript alphabet. The tagged client factor $r_i$ just requires the tags to agree and the user to output the given tag. Its signed score averages on this smaller event. The local replay probabilities $t_s$ ignore the tags, so the factorization and $p_X(A')\le t_A^X(A)$ still hold. One cannot discard the last line of (1) unless target independence survives adding the tag.

For example consider any number of stages, with fresh uniform slot $q$ at A in each stage and $\pi_{i,Y_{\rm past}}(q)$ at B, a permutation given the index and the public rule's feedback string up to that time. The feedback can use **both** previous answers. Allow arbitrary deterministic server algorithms. At every fixed word, given the entire past, each of the two new request marginals is uniform. Thus each whole local view is perfectly private in the original protocol. If $Y$ is the complete string of selectors (no need to include all earlier replies), take $S,T$ equal to the corresponding local stream of requests together with this tag. At fixed word these sites determine the tagged transcripts. Given either site and the index one can compute the other site without the word by running the permutations or their inverses. Thus (1) reduces to
$$
             \mathcal D=\tfrac12\big(I(I;Y\mid A,X)+I(I;Y\mid B,X)\big).       \tag{9}
$$
For deterministic feedback given the traffic and index these two terms are $H(Y\mid A,X)$ and $H(Y\mid B,X)$. In (9) the *original* transcript, not its already tagged version, conditions each term. Even if the total selector length is much larger than $a^2$, a negligible cost in (9) relative to $a^2$ suffices provided the tag length itself has logarithm $o(a^2)$. This includes deterministic history relabellings at the two servers before applying a public permutation. They can be undone in the sites by each server on the entire word and its local history. Both directions must be invertible given the word locally, and the remaining permutation and inverse must be public given $i$ and the tag. In contrast, simply sending both servers a transcript of all the feedback may reveal the target.

**Learning about the database before any execution.** Now take a different record $W$, drawn from the word and independent of the target and all tapes conditional on the word. Let $b=I(X;W)$ bits. Assume the tail condition (4) is met on average over $W$, allowing different site kernels and predictors at different $W$, with uniform site cardinality bounds. The additional logarithmic site cost for each role can be limited to $O((1+b)/\delta+\log\log(4/\delta))$ even if $W$ has much larger entropy. One can use $\delta/2$ for the new margin.

To see this, define $f(x,w)=\Pr[Z\le D\mid x,w]\in[0,1]$ using the test chosen at $w$. Put $R=4(b+1/(\mathrm e\ln 2))/\delta$. Discard $w$ with $\Pr[w\mid x]/\Pr[w]>2^R$. The average discarded probability is at most $\delta/4$ by the negative-part argument in §2. At each $x$ write $m_x$ for the retained mean of $f$ with discarded contributions **zero**. If $m_x>\delta/8$, the retained mass with $f\ge m_x-\delta/8$ is at least $\delta/8$. It thus has prior probability at least $2^{-R}\delta/8$. A list of $\lceil 2^R(8/\delta)\ln(8/\delta)\rceil$ independent draws from the prior misses this set with probability at most $\delta/8$. If $m_x\le\delta/8$, the trivial bound zero suffices. There is a single public list on which choosing the best entry $j(x)$ costs at most $\delta/2$ in the overall mean of $f$. This selection is a function of the whole word and no other part of an execution. Include $j(x)$ in both site names, and use the direct sum of the corresponding predictor matrices, of operator norm at most one. The factors $p_X,q_X$ are unchanged, since the record was drawn independently conditional on $X$. Now apply the construction with the enlarged names. The analyst's list can be huge and never appears in a communication transcript. Only the logarithmic site lengths are charged. This does not apply to advice conditioned on the particular target or on the execution tapes.
