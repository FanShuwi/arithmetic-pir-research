# Simultaneous requests — a test using only unlabelled names

All variables in this note refer to a **single use** of ordinary two-server bit PIR or [a simultaneous plan](PLANS.md). No additional privacy promise is imposed. Suppose there is a plan $s$ drawn independently of a uniform $N$-bit database $X$, determining

* one answer $A_s(X)$ of at most $v$ bits, common over targets;
* for each target $i$, a name $q_i(s)$ at B. The response at any name $q$ is a fixed $w$-bit function $B_q(X)$;
* arbitrary readings of $A_s(X),B_{q_i(s)}(X)$ using $s,i$.

Fixed widths or fixed alphabet sizes are intended. Allow a gigantic number of plans or names. Let the mean error at uniform $X,i,s$ be $e<1/2$ and $g=1-2e$.

For simultaneous PIR with perfect A privacy this representation is free for a lower bound. Choose A's name, then couple the conditional B requests with each other across **all** targets in any way, keeping their actual joint laws with the decoder randomness for each single target. A plan can include both independent-of-user server tapes. Reveal these tapes as part of the public conditioning in the test, or fix them to minimize average error. In the latter case the name distribution is unaffected. With A leakage $\zeta_A$, couple A to a fixed reference marginal, score a mismatch by a fair prediction on a dummy B name. This loses at most $\zeta_A$ in mean sign correlation. That version tests the resulting plans, including dummies. There is never a requirement that any star of simultaneous experiments be jointly private.

## 1. Recovering a list of positions from a tuple of names

Choose an ordered $t$-tuple $T$ of **different** targets independently of the plan and of $X$, with each component uniform. It need not be a uniform subset. Write $S$ for its unordered set. Observe only the B names
$$
                       Q=(q_j(s):j\in T)
$$
in tuple order. Let $w_Q$ be the total width of the distinct B names in $Q$. Then there exists a list $L(Q)$ of at most $w_Q$ positions, independent of $s$ given $Q$ and using neither $T$ nor $X$, such that
$$
 \boxed{\quad \mathbb E\, |S\cap L(Q)| \ \ge\ t(1-h_2(e))-v .\quad}       \tag{1}
$$
One can use the same functions even when the response encodings are chosen with unbounded local computation. The optimal list of a given size is obtained by taking the largest conditional inclusion probabilities $\Pr(j\in S\mid Q)$, a test on the names alone. For a converse it is enough to find *one* coupling with insufficient predicted mass.

For each fixed tuple of names $q$, let $Y_q$ be the tuple of actual B answers on a fresh uniform $X$. Use the same variable order $1,\dots,N$ for all the names. Set
$$
 a_j(q)=1-H(X_j\mid X_{<j},Y_q).
$$
Then $0\le a_j\le1$ and $\sum a_j=H(Y_q)\le w_q$. Fix a plan and targets giving $q$. Removing all prior bits outside $S$ from the conditioning gives
$$
 \sum_{j\in S}a_j(q)\ \ge\ t-H(X_S\mid Y_q)
                   \ \ge\ t-v-\sum_{j\in S} h_2(e_{s,j}),            \tag{2}
$$
where $e_{s,j}$ is the failure probability over the word. The last step adds the single common A answer and uses the actual decoders. Average, condition on $Q=q$ and maximize the conditional expected weight of $S$ over the unit box with sum at most $w_q$. Its maximum is the sum of the $w_q$ largest conditional inclusion probabilities. Jensen on $h_2$ proves (1). In particular, if $e=0$ the *same fractional weights* work on every zero-error-compatible set at $q$, and the coordinates of weight at least $1/2$ give a deterministic list of size at most $2w_q$ missing at most $2v$ members of **each** such set. For exact retrieval a weaker hitting statement also follows from greedily collecting disjoint sets of $v+1$ labels and counting endpoints. The average statement here does not require even one exact edge.

## 2. A saturation condition on families of proposals

If a random member of $T$ is within TV $\eta$ of being uniform independent of the entire ordered tuple $Q$ (or the mean of the corresponding $t$ distances is at most $\eta$), (1) forces
$$
              \frac vt+\frac {tw}N\ \ge\ 1-h_2(e)-\eta.             \tag{3}
$$
Thus any candidate having this property for some $t\gg v$ with $tw=o(N)$ fails, even at constant advantage and $o(1)$ leakage. The condition is on the **derived** tuple. It holds, for example, when given a random tuple of distinct targets the $t$ partner names have approximately the same common joint law for every tuple, including $t$-wise independent uniform names. Independence is not necessary. The test also sees complete masking of each member separately by a tuple that does reveal other facts about the set. When (3) holds through $t\asymp\sqrt{vN/w}$, with $1-h_2(e)-\eta$ bounded below, it implies $vw=\Omega(N)$, up to the elementary rounding cases for $v,w\ge1$.

For i.i.d. uniform targets with replacement, the proof subtracts at most $\binom t2/N$ from (1), since repeated positions are decoded only once. In that case use independent arms given A's name, leaving no need to fix a common random tape of private decoder choices. Then $P_t(k)$ defined as in [the interleaved test](STARS-OF-TRAJECTORIES.md), **with names only**, satisfies
$$
        P_t(tw)\ge 1-h_2(e)-v/t-(t-1)/(2N).
$$
In this inequality the maximizing list can depend on the position of the desired arm. In fact a common list predicts that well on average and the law is exchangeable. If $v,w=N^{o(1)}$ and error is vanishing, the other server can nearly identify each hidden label to a subpolynomial list after $(v+1)\log(2N)$ such names. In particular the conditional entropy of a label given the names is $o(\log N)$, by splitting on the list event. Full independence fails severely. On the other hand the pairwise privacy of a single name can be exact.

As a concrete example of (3), take a random nonzero vector $a$ in $\mathbb F_p^d$, a uniform target $i\in\mathbb F_p$, and a uniform B name $b$ satisfying $a\cdot b=i$. Both names are short. For $d\ge2$ the conditional law of $b$ given a nonzero $i$ is uniform on nonzero vectors, and for $i=0$ the exceptional mass at zero is $p^{1-d}$. Individual TV is thus at most $p^{1-d}$. The pair reveals the exact target. But with i.i.d. targets the unlabelled partner law given $a$ is exactly uniform on all vectors, independent of $a$. No number of further arms improves the list success for the first index beyond $k/p+p^{1-d}$. Consequently $vw=\Omega(p)$ at constant advantage, independent of $d$. For exact retrieval one can obtain other bounds on this particular dense example by simpler endpoint counting. The point of (1) is that a candidate with arbitrary imperfect readout and no all-word exact pairs must still pass the test.

## 3. Why demanding a leak after just two or three names would fail

Take $N=2^v-1$ positions indexed by the nonzero $v$-bit columns $h_i$. The user chooses independent uniform $N$-bit masks $r_1,\ldots,r_v$. A receives them all and returns the $v$ parities against $X$. B receives
$$
                     e_i+\sum_j h_{ij}r_j
$$
where $h_{ij}$ denotes component $j$ of $h_i$, and returns one parity. Read by adding the indicated subset of parity answers. This is perfectly private, exact and uses $(Nv,N,v,1)$ bits. The uploads are large. It is a calibration of the **number of observations**, not an economical upper bound.

Take a uniform ordered tuple of $t$ different targets. Whenever their $h_i$ are independent the tuple of B names is uniform on all $t$-tuples of masks. The dependent probability for $t<v$ is at most $\sum_{j<t}2^j/(2^v-t)$. Thus even the best size-$k$ list based on all the names hits a random member with probability at most $k/N+2^t/(2^v-t)$. In particular $t=v-\omega(1)$ can still be inadequate. At $t=2$ the exact probability is $k/N$. At $t>v$, (1) already forces a list of at most $t$ hitting fraction $1-v/t$. The linear scale in the length of the shared answer is material.

There is also a way to hide fixed-order observations with **short** real traffic. Take any short simultaneous perfect one-shot PIR. Send A a batch of $l$ independent A requests, and send B the single partner name belonging to an independent uniform choice among those $l$ trials, known only to the client. Read that pair. The four lengths are $(lU_A,U_B,lV_A,V_B)$. With $t$ distinct targets choosing their trials independently on one A batch, a random arm has a trial all to itself except with probability at most $(t-1)/l$. Conditional on that success its own B name is fresh and private. For an ordered sample of distinct targets the *other* labels slightly predict it by exclusions, so a size-$k$ list has success at most $k/(N-t+1)+(t-1)/l$. With sampling with replacement the first term is $k/N$. Even $l$ mildly superconstant invalidates a universal constant-number claim for this natural coupling, while preserving $\log C=O((\log\log N)^2)$ for $l$ polylogarithmic given the baseline. The need to distinguish one particular coupling from all possible couplings is real.

## 4. Why interleaved lists may have to see the word

Here is a sharp distinction from [the general test](STARS-OF-TRAJECTORIES.md). Put $M=2^n$, $N=M+n$, and write the uniform word as a cyclic $M$-bit array and an independent $n$-bit rotation $Z$. A first sends $Z$. The user and both servers now use the array relabelled by $Z$. On a data request use the correspondingly rotated index. On a request for a bit of $Z$, use an independent uniform array index as dummy and return the initial bit. For retrieval in the array use any perfect simultaneous scheme with deterministic replies, each request and reply of length $O(M^{1/3})$. For example put the bits in distinct squarefree cubic coefficients in $m=O(M^{1/3})$ variables, use the characteristic vector of the target triple as the point, choose an independent uniform direction in $\mathbb F_4^m$, and send each server the point plus a different nonzero multiple of that direction. Each answers with value and gradient. The restriction to the line is a cubic, determined by the two values and the two directional derivatives over any field since its difference would have two distinct double roots. This costs $(2m,2m,2(m+1)+n,2(m+1))$ ordinary bits. The role returning $Z$ may also receive an initial fixed dummy bit, if needed. Both complete views are perfectly private at every fixed word, and correctness is exact.

In the star experiment conditional on $X$ and the full A transcript, the labels are i.i.d. uniform. The A requests are independent of the rotated word, position and $Z$. An equivalent way to draw the star is to draw $Z$ and a uniform independent rotated word, draw a common uniform A request, draw the arm types (data or rotation bit) independently, draw independent uniform rotated indices, and then compute the corresponding B transcripts. Thus, conditional on the data type of an arm, **the original position is uniform given the entire tuple of B transcripts alone**, by the unseen independent rotation. A list with no $X$ has success at most $k/M+n/N$. This remains true at $t=\lfloor M^{1/2}\rfloor$, when $c_A/t=o(1)$ and $tw=o(N)$. Giving the actual word to B as required by the model resolves the obstruction. No analogue of the unconditioned public list for arbitrary feedback can be inferred from single-use perfect privacy alone.
