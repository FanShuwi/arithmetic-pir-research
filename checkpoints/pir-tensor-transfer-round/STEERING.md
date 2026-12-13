# Replay a reference word, changing the user's random tape

## 1. A different way to remove rounds

The obstruction in [ROBUST](ROBUST.md) concerns the given traffic distribution, even after fixing any high-entropy subdatabase before the fresh public coins. Here is a positive criterion that can bypass it. It permits a change in the represented database **after fixing public independent parts of the experiment**. It can also handle extremely sensitive individual request paths when their distributions are stable. The protocol in [ROBUST](ROBUST.md) itself passes the new test with no loss, as shown in §5. There is no separation of optimal PIR costs in that example.

Two noncolluding servers hold the same $N$-bit word, and have independent private coins. There is no user setup. The original protocol can have arbitrary interaction on a public padded schedule, with timing, lengths and stopping charged. Use finite alphabets and full tapes. The distributions and tables are public, with no computational restriction. Write $U_s,V_s$ for the two bit totals to and from server $s$. Let $\zeta_s$ bound full single-server view TV at every fixed database between every pair of targets. Let $\epsilon$ be average bit error for uniform independent database and target. A known common tape of the servers can be handled separately as discussed below. Marginal privacy for secret correlated server tapes alone is not covered by this replay argument.

For a fixed pair of server tapes $\omega$, target $i$ and word $x$, let $p_{i,\omega}^x$ be the law of the **joint pair of all requests** $q=(q_A,q_B)$, including requests that depend on replies. This law is over client coins only. It is not a product of the single-server laws. Set $f_{i,\omega}(x)_q=\sqrt{p_{i,\omega}^x(q)}$.

Select $m\ge2$ logical positions $J\subset[N]$, and a public injection $E:\{0,1\}^m\to\{0,1\}^N$ whose bits at $J$ are precisely the logical inputs. More generally use a random choice of $(J,E)$ made in advance, then a uniform $i\in J$ and independent uniform logical words $Z,Z'$. Write $X=E(Z)$ and $Y=E(Z')$. Use the average error $\epsilon_*$ of the original protocol on this $(i,X)$ law. Include independent $\omega$ in the expectations. Define
$$
\begin{aligned}
 h &= \mathbb E\langle f_{i,\omega}(X),f_{i,\omega}(Y)\rangle,\\
 b_\tau &= \Pr_{q\sim p_{i,\omega}^Y}
       [\,p_{i,\omega}^X(q)\ge\tau p_{i,\omega}^Y(q)\,],
       \qquad \tau>0 .
\end{aligned}
$$
The probability includes all the outer choices. Then a simultaneous bit PIR on $m$ logical bits has correlation minus the two TVs at least
$$
 g=\max\{1-\sqrt{1-h^2}-2\epsilon_*,
                   \ b_\tau-2\epsilon_*/\tau\}
                   -\zeta_A-\zeta_B .                              \tag{1}
$$
For zero error one may replace $b_\tau$ and its penalty by the probability of $p_{i,\omega}^X(q)>0$ and zero. The lengths are
$$
           (U_A+V_A,\ U_B+V_B,\ V_A,\ V_B) .                         \tag{2}
$$
For deterministic servers omit $V_s$ from the corresponding upload. Correlation here is $1-2$ times the average error. This intermediate result need not have good worst-input error.

If $g>0$, [SIMULTANEOUS §1](SIMULTANEOUS.md) produces perfect single-role privacy and zero error on every fair seed. Put $l=\lceil\log_2 m\rceil$ and let $u$ be the smaller upload in (2). Its costs are
$$
  \left(O(l(u+l)),\ O(l(u+l)),\ O(l(V_A+1)),\ O(l(V_B+1))\right)/g^2. \tag{3}
$$
For $m\ge N^\gamma$ at fixed $\gamma>0$ the target order $\log C=o((\log\log N)^2)$ survives if $\log(1/g)=o((\log\log N)^2)$. These are communication statements, permitting large nonuniform, data-independent tables. For a bound for all logical lengths one needs a family with suitable spacing. In particular one may start with $N=\lceil M^{1/\gamma}\rceil$ if the hypotheses are guaranteed for all sufficiently large physical lengths and pad to $m\ge M$.

## 2. Why the client can do the likelihood test

Fix $(J,E,Y)$ publicly for now. Simulate the entire original protocol at $Y$. Use a fresh client tape and both server tapes for the simulation. Send server $s$ its own chronological request and answer records on $Y$, in one message. Each server samples a private tape from its prior conditioned on reproducing its own recorded replies on $Y$ when forced along just its recorded requests. This conditioning uses neither the target nor the partner's transcript. Given the client tape and both records, the two original tapes have **exactly** these independent conditional laws. Indeed the event fixing the records is the intersection of two separate forced local tests once the public client consistency test passes. Consequently we may analyze the resampled tapes as the same $\omega$ as in the reference experiment. For deterministic servers the simulated answers at $Y$ can be recomputed locally.

Each server now returns its full answers to the **forced requests** on the actual word $X$ using its resampled tape. These answers are defined even off trajectory, by a fixed default if necessary. At fixed logical database, sending the original local records at $Y$ gives query TV at most $\zeta_s$. Sampling the local tape and answering are postprocessings of that record and the fixed database. Thus privacy holds for the whole new single-server view. There is no conditional privacy assertion at fixed $\omega$.

Given the pair of request streams and a pair of forced answer streams, the client can check any client tape by feeding it the purported answers and seeing if it makes **all** those requests. Its prior mass of passing tapes is exactly the desired $p_{i,\omega}^{X}(q)$ or $p_{i,\omega}^{Y}(q)$ by causality. Actual server tapes are not needed for either evaluation. For $p^X(q)>0$ the client can sample the *new* posterior client decision given $q$ on $X$. Its conditional error is the true one at these server tapes and requests. Requiring the original client tape still to work would be an unnecessary loss.

For the first estimate in (1), accept with probability $\min(1,p^X(q)/p^Y(q))$, otherwise guess fairly. The mean acceptance mass is the expected overlap $\sum_q\min(p^X(q),p^Y(q))$. For each pair, Cauchy–Schwarz on the difference and sum of the square roots shows this overlap is at least $1-\sqrt{1-\langle f(X),f(Y)\rangle^2}$. Average and use convexity. The mean error **on accepted paths**, without renormalization, is at most $\epsilon_*$ because their mass is dominated by $p^X$. For the second estimate accept only on the stated likelihood event and charge errors by $p^X/\tau$. Choose the better mean rule. For zero error an arbitrary consistent tape at $X$ suffices. Finally fix $(J,E,Y)$ by averaging. All original query TV bounds apply at every $Y$ and every pair in $J$.

A tape independent of the user and known to both servers can instead be included in the initial random choice and held fixed within this argument. Average full-view TV including that tape bounds the expected distance of the corresponding conditional marginals for each target pair. To keep the pairwise bounds after forming a protocol, fix $(J,E,Y)$ by averaging just as above, and use a public list of $O((1+\log m)/g^2)$ independent draws of the common tape. By bounded differences for independent samples and a union bound there is such a list approximating the mean correlation and all pairwise distances to $g/6$ each. Send a uniform list index to both and use the indexed tape in the simulation. This costs $O(\log((1+\log m)/g))$ additional bits per request, leaving at least $g/2$ in (1) before applying (3). The intermediate use of arbitrary finite probabilities is harmless in the finite-table argument of SIMULTANEOUS. Its last sampling step gives exact privacy and recovery with finite fair coins.

## 3. A Fourier criterion with no assumption on how the answers are computed

Put $J$ uniform among $m$ positions and fill the other positions with common independent fair bits, giving the injection $E$. Thus $X$ and $Y$ are uniform with a fresh resampling of $J$, and $i$ is uniform in $J$. Then $\epsilon_*=\epsilon$. Write $\widehat f(S)=2^{-N}\sum_x(-1)^{\sum_{j\in S}x_j} f(x)$ in the ordinary Euclidean space of request pairs. We have $\sum_S\|\widehat f(S)\|^2=1$. Averaging the same character on $X$ and $Y$ annihilates all pairs of unequal frequencies and all frequencies meeting $J$. Hence
$$
 h=\mathbb E_{i,\omega}\!
          \sum_{S:\,i\notin S}
             \frac{\binom{N-1-|S|}{m-1}}{\binom{N-1}{m-1}}
                             \|\widehat f_{i,\omega}(S)\|^2 .        \tag{4}
$$
The condition $i\notin S$ cannot simply be deleted. However the loss due to resampling $i$ after resampling the other $m-1$ coordinates is at most a factor two. At fixed unaltered coordinates outside $J$, let $v_0,v_1$ be the mean of $f$ on the two slices of bit $i$. These vectors are nonnegative. Consequently
$$
 \|(v_0+v_1)/2\|^2\ge (\|v_0\|^2+\|v_1\|^2)/4 .
$$
Any frequency of size at most $D$ avoids the $m-1$ other positions with probability at least $1-D(m-1)/(N-1)$. Thus if $L_D$ denotes the average mass $\mathbb E_{i,\omega}\sum_{|S|\le D}\|\widehat f_{i,\omega}(S)\|^2$, then
$$
        h\ \ge\ \tfrac12(1-D(m-1)/(N-1)) L_D.                       \tag{5}
$$

In particular if $L_{N^{1-\gamma}}\ge 2^{-o((\log\log N)^2)}$ for **any fixed** $0<\gamma<1$ (round the cutoff down), take $m=\lfloor N^\gamma/4\rfloor$. Under inverse-polynomial error and privacy losses, the cost of (3) preserves the sought log order. This is a test of the *distribution* of the requests. Individual tapes may depend arbitrarily on all word bits. In the other direction, to beat every simultaneous scheme at the order level by using interaction, a proposed protocol must evade this conversion. This is not a claim that simultaneous PIR at that order is impossible.

The coordinate test can be strengthened. Take any $m$-dimensional binary subspace $H$ on which the coordinates in $J$ are independent. Use a uniformly random coset of $H$ and its bijective projection onto $J$ to define $E$. The term in (4) for a given $i,\omega$ now becomes $\sum_{S\in H^\perp}\|\widehat f(S)\|^2$ for this $H$. The correct weighting of $i$ is uniform on $J$. If positions are selected nonuniformly, use the corresponding error $\epsilon_*$ in (1), for example the worst-position error. The projection condition makes the logical positions independent even if the allowed flips are dense.

## 4. A test using only genuine histories

By the degree formula for influence applied coordinatewise,
$$
 \sum_S |S|\|\widehat f(S)\|^2
      =\tfrac14\sum_j\mathbb E_X\|f(X)-f(X+e_j)\|^2 .               \tag{6}
$$
For square roots of probability laws the squared distance is at most twice the TV. Couple the two runs with identical client tape at the fixed server tapes. A first difference in the **requests** is possible only after some answer affecting later requests has changed. To get an upper bound one may specify any collection of local summaries of answers from which the user generates all future requests given its own tape. At each time allow a summary depending on the full local history of requests, recomputing all earlier local answers if needed. Use the same physical tape. At an actual history let its sensitivity be the number of single-bit flips in the word that change this summary **under the fixed history of requests**. Sum these sensitivities over the two actual paths up to but not including any answers that serve only the final decoder. By the first-difference argument the expectation of that sum bounds twice the average left hand side of (6). No unproved density assumption on the distribution of the word conditional on the history is needed.

If this expected sum is $\le N^{1-\eta}$ for fixed $\eta>0$, Markov in (6) gives $L_{\lfloor N^{1-\eta/2}\rfloor}=1-o(1)$ and (5) applies with a constant advantage for vanishing errors and leakage. For example the sum may be bounded by the total number of coordinates inspected in computing the steering summaries at the true histories, even for adaptive inspections. All nonsteering answers may be arbitrary nonlinear functions of the entire word. This gives a concrete class of interactive protocols for which the feedback itself cannot account for a change of order.

The use of square roots of laws instead of fixed tapes can be essential. Let the first answer contain a $k$-bit word prefix. XOR the prefix into the first $k$ bits of a fresh uniform mask later used in a simultaneous permutation-based PIR, sending the shifted mask to A and its target-dependent permutation to B. At fixed word neither role's view depends on the target, and the exact base remains exact. Across independent words and a fixed common client tape the request pairs agree with probability $2^{-k}$. The joint laws are identical, and (1) has $h=1$. The example is for the distinction between tests, without any claim of an improved PIR cost.

## 5. Later choices of representation matter

In [ROBUST §3](ROBUST.md) **fix** any common seed $h$, including $\beta$. This is permitted because the original calculation gives perfect privacy and correctness separately at every such common seed. Merely conditioning on a private interactive mask does not in general preserve privacy. With this public choice the $m_0=2pl$ extracted bits are binary linear in $X$. Each bit is an inner product with a fixed evaluation of a polynomial linear in the word. The multiplier substitutions and the replacement of zero by one can be nonlinear, but depend on the word only through those $m_0$ bits. Take $H$ to be the kernel of the extracted bits. Its dimension is at least $N-m_0=N-o(N)$. Take $J$ to be any information set for $H$, obtained by eliminating the equations and keeping all free coordinates. On this $H$ every multiplier is one. The original query pair is now independent of the database and (1) has $h_{\rm affinity}=1$. Even the first answer can be omitted. The two uploads have lengths at most $n+k+\log V$ each and the two downloads $L_A+k,L_B+k$. All seeds of this simultaneous protocol are good. Gaussian elimination and the new encoding take polynomial time in $N$ in addition to the base work. This is a direct counterexample to upgrading the quantifiers of ROBUST to a restriction that can depend on a previously fixed seed. It avoids both the transfer loss and a need to infer separations from artificial dialogue.

The same observation does not require linear digests in the exact case. If, after any privacy-preserving public fixing, all genuine requests at every full tape depend on the word only through a common $s$-bit function, its largest fibre contains at least $2^{N-s}$ words. By [Sauer's theorem](https://doi.org/10.1016/0097-3165(72)90019-2) it projects onto every bit pattern on some $m$ coordinates whenever $\sum_{j<m}\binom Nj<2^{N-s}$. Use one extension per pattern. In particular $N-s\ge N^\eta$ suffices for polynomially many logical positions. The same reasoning works if, at fixed server tapes, only the laws over client tapes are constant in that fibre. The query distribution then incurs no overlap loss. One still has to bound the error on the chosen extensions. A worst-word bound suffices. A possibly tiny probability of hitting that fibre under a uniform word does not by itself control the error there.

These arguments leave open feedback depending on unrevealed local masks and having no such stable joint laws after change of encoding. In the field-shift family the long digest was common after the fixing. A concrete new interactive proposal should first be tested for that property before making any claim about a round advantage.

## 6. Finite checks

Run `python3 -B steering_check.py | diff -u steering.log -`. In the four-bit protocol A sends $t=\omega\oplus X_1X_2$ for a private fair bit $\omega$. The later request pair is $(r,r+e_i+d e_0)$ with $r$ uniform and $d=t$ with probability $3/4$, otherwise $d=0$. A sends its parity and $X_0$, B sends its parity. Both the original procedure and all accepted posterior decisions are exact. In the test on words with differing steering states the original tape remains compatible on $1/4$ of paths, whereas fresh-tape support agreement is $5/8$. The script also verifies (4) for all four restriction sizes and checks the information set argument for two toy fixed linear hash bits. No asymptotic claim is inferred from these computations.
