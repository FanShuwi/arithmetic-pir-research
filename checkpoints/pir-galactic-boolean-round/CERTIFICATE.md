# A bound from one server's local certificates, including interleaved interaction

A candidate for a very short adaptive protocol is to send a random plan, look up a few copies of the truth table at addresses determined by the plan and the target, and combine them by an arbitrary Boolean function. The plan and the failing queries may depend on the entire table. This note rules out that approach with *few actual table entries*, even if the plan is split across interleaved contacts. It also treats replies which need not be computed by looking up few entries. It places **no restriction** on the local computation, storage or precomputation of the other server.

The role of a certificate here is mathematical. No certificate, index list or database-dependent hint is supplied to the user.

## 1. Statement

Work in ordinary two-server PIR. Take a uniform $N$-bit database $X$, a uniform independent target and average bit error at most $\epsilon$. For every fixed database, the full views of each server for any two targets have TV at most $\zeta_A,\zeta_B$ respectively. Use a public padded bit schedule including any framing, timing and stopping information. The client's tape is independent of the database and of the two server tapes. The latter can be correlated, but are independent of the database. We state the proof for finite tapes. All logs for entropy are binary.

Let $U,V$ be the total request and reply widths at **A** over all contacts. A can be arbitrary. There is no bound in the theorem on the traffic at **B**. Optionally choose an arbitrary deterministic summary $Z(X)$ of at most $s$ bits, fixed independently of all tapes and targets. Taking $s=0$ is allowed. It will only be used in the proof. Even if an identical summary is already on both servers, it is counted once here. It is **not** an allowance for free communication.

Write $b$ for B's tape and complete transcript. On the set of databases with the same $Z$ as the true one, let $F_b$ be the predicate that feeding the recorded requests to B from the start, with that tape, gives exactly the recorded replies. Define
$$
 k(X,b)=\min \sum_{j=1}^N w_j,\qquad
 0\le w_j\le1,\quad
 \sum_{j:X_j\ne X'_j} w_j\ge1
 \quad\text{if }Z(X')=Z(X),\ F_b(X')=0 .                     \tag{1}
$$
The true database has $F_b(X)=1$. This is its **fractional certificate complexity** for the forced local path. It is a statistic of B's full view including $X$, and the target is not a separate argument. A minimizer can be chosen with a fixed tie rule. Let $k$ be an upper bound, at most $N$, on the expectation of (1) at **one fixed reference target**, over $X$ and the original coins. A worst-case bound suffices.

**Zero error and perfect privacy imply**
$$
                   \boxed{\quad U+V+s\ \ge\ \frac{N-k}{k+1}.\quad}      \tag{2}
$$
In particular, if either server can obtain its responses using only $k$ raw entries of $X$ on average and an $s$-bit summary, this applies to the other server's communication. The addresses read can be adaptive. Fix the values of the entries actually read. The same computation follows, giving an integral certificate for (1). There is no converse assumption that finding or checking a certificate is efficient.

Here are two error bounds. Put $H(p)=h_2(\min\{1/2,p\})$ for $p\ge0$ and $\zeta=\zeta_A+\zeta_B$. Then
$$
 U+V+s\ \ge\
     \sum_{m=1}^N\left[1-H\left(\epsilon+\zeta+\frac{mk}{N}\right)\right].        \tag{3}
$$
In particular fixed advantage with sufficiently small leakage still implies $(U+V+s+1)(k+1)=\Omega(N)$. The bound charges only the communication at A and the optional summary in the analysis.

For $\lambda>0$ put $q=\lambda/(1+\lambda)$ and, for $0\le t\le1$,
$$
 G_\lambda(t)=-(1+\lambda)\log_2
   \left(2^{-1/(1+\lambda)}
     \left[\left(\frac{1+t}{2}\right)^q+\left(\frac{1-t}{2}\right)^q\right]\right).
$$
For any $1\le L\le N$ set
$$
 \alpha=\max\left\{0,\ 1-\frac{(L+1)k}{2N},\
               \mathbf1_{L=N}\frac{N-k}{N(k+1)}\right\}-\zeta .
$$
For $\alpha>0$,
$$
       U+V+s+\lambda U\ \ge\
       L\alpha\,G_\lambda\big((1-2\epsilon/\alpha)_+\big).              \tag{4}
$$
With $\epsilon=0$, take $L=N$ and $\lambda\downarrow0$ to get (2) with additive loss at most $N\zeta$. For $\lambda=1$ the function is $-\log_2((1+\sqrt{1-t^2})/2)$. If $U=0$, the limit $\lambda\to\infty$ gives $1-h_2((1-t)/2)$. When $\epsilon,\zeta$ are smaller than $1/N$ by any fixed power, the leading constant of (2) is retained for $k=o(N)$, by first fixing a small $\lambda>0$ and then letting it decrease.

## 2. Hiding a suffix and certifying the response

Independently choose a uniformly random order of the $N$ database positions. For suffix length $m$ let $R$ be the suffix and $i$ its **first** position. The other positions, outside $R$, are called the prefix. At this target run the actual protocol. A record for our argument is
$$
             W=(R_A,Q_A,Y_A,Z)
$$
consisting of the A tape, its requests, its replies and the summary. For any record $w$, let $S_w$ be **all** databases with the given summary on which the A tape and recorded requests give the recorded replies. Ignore the client and B when defining this set. Write $\nu_w$ for the uniform measure on $S_w$. At the specified prefix values $h$ let
$$
             b_\nu(w,h,i)=\left|\mathbb E_{\nu_w}
                              [(-1)^{X_i}\mid X_{\bar R}=h]\right|.
$$
Only feasible $(w,h)$ are used. The law of $X$ given an actual $W$ need **not** be $\nu_w$.

Given an actual execution, say that it is certified if B would give the same replies to its recorded requests on **every** database with the fixed prefix and summary. One could also restrict those completions to $S_w$. This is a property of the order, $w,h$ and the B path, independent of the remaining unknown bits. A sufficient but unnecessary condition for certification is $\sum_{j\in R} w_j<1$ in (1). We use existence of the certificate, never a claim that the selected weights are determined by the prefix.

At fixed $m$, replace the joint law of $(X,b)$ for the actual target by the law at the reference target. This costs at most $\zeta_B$ by the full-view hypothesis, averaged over $X$. In that law the weights are independent of the order, so the expected suffix mass is at most $mk/N$. Markov gives
$$
       \Pr[\text{not certified}]\le mk/N+\zeta_B.                       \tag{5}
$$
For the average over **all** suffix lengths we have a sharper result.

**Permutation calculation.** For fixed weights in $[0,1]$ of total $K$, reveal them in random order, and let $\tau$ be the first time the running sum reaches one, or $N+1$ if it never does. Then
$$
                    \mathbb E\tau\ \ge\ \frac{N+1}{K+1}.
$$
Induct on $N$ starting with the empty list. If the first weight is $w_j<1$, rescale the rest by $1/(1-w_j)$, clipping each at one, which leaves the stopping time for the remainder unchanged. Its total is at most $(K-w_j)/(1-w_j)$. Its mean stopping time is at least
$N(1-w_j)/(K+1-2w_j)\ge N(1-w_j)/(K+1)$. If $w_j=1$ use zero. Add one and average over $j$ to obtain the claim. For zero-one weights there is equality. Reversing the order, $\tau-1$ is the number of nonempty suffixes of mass below one. Average over the reference law and use convexity in $K$. Thus if $m$ is uniform on $1,\ldots,L$,
$$
 \Pr[\text{certified}]\ \ge\
   \max\left\{0,1-\frac{(L+1)k}{2N},
      \mathbf1_{L=N}\frac{N-k}{N(k+1)}\right\}-\zeta_B .                  \tag{6}
$$

**Conditional law on a certified path.** Fix $w,h$, the order and target, both server tapes, the client tape and the complete transcript at B. For an actual execution, the probability of those fixed tapes is independent of $X$. The transcript conditions on $X$ are precisely membership in $S_w$ and acceptance by $F_b$, because the client-side consistency test uses only the fixed transcripts, its tape and target. For a certified path the second condition holds throughout the prefix slice. Hence the remaining database is uniform on $S_w$ with this prefix. This argument works even for interleaved adaptive requests. It proves
$$
       \mathbb E[\mathbf1_{\rm cert}(1-b_\nu)]\le 2\epsilon.            \tag{7}
$$
Indeed no guess fixed by the tapes and transcripts can have conditional error below $(1-b_\nu)/2$ on that slice.

A second useful description fixes just the order, target, $w,h$. On a certified path the conditional law of the other tapes and transcripts **given the database and certification** is independent of the unseen bits. Enumerate client and B tapes with their prior probabilities conditional on $R_A$, check client consistency and keep only certified B paths. The total weight and the normalized output law are the same for all compatible unseen bits. If there is no such path, use an arbitrary guess. Thus a predictor given only $W$ and the prefix can attain error at most $\epsilon+\Pr[\text{not certified}]$ in the actual experiment. To see this explicitly, on certification resample from that same conditional law and on its complement charge one full error. Neither statement substitutes a reference distribution in the middle of a true interaction.

## 3. Transferring to a common record

Let $P_*$ be the joint law of $(X,W)$ when the target is fixed at the reference. It is independent of the order. For every actual target we may couple $(X,W)$ to this law with the same $X$ and mismatch probability at most $\zeta_A$. Complete the true run conditionally, or couple after drawing the true run. This is a proof about the distributions of **complete records**. It does not turn a multiround protocol statistically private at one step into a perfectly private execution.

The predictor just constructed incurs at most $\zeta_A$ additional error under $P_*$. For each fixed $m$, averaged over the order, its error is at most $\epsilon+\zeta+mk/N$. By the entropy chain rule in that order and the binary prediction bound, summed over positions, this gives (3), since
$$
              I_{P_*}(X;W)\le U+V+s .
$$
Here the A tape itself is independent of $X$.

For the sharper bound use $\mu_w=P_*(X\mid W=w)$. With binary relative entropy in bits,
$$
 \mathbb E_{P_*} D(\mu_w\Vert\nu_w)
   = I_{P_*}(X;W)-\mathbb E_{P_*}\log(2^N/|S_w|)\ \le U .              \tag{8}
$$
For the inequality, at fixed A tape and request string, the probabilities $|S_w|/2^N$ form a distribution on pairs consisting of reply string and summary. Use the cross-entropy bound for their **actual** conditional distribution given the tape and requests. This gives at least $H(Y_A,Z\mid R_A,Q_A)$ for the subtracted term. Meanwhile $I(X;W)\le H(Q_A,Y_A,Z\mid R_A)$. Complete any off-path response rules arbitrarily to make the local experiment total.

Expand the two relative entropies $I(X;W)=\mathbb E D(\mu_w\Vert{\rm unif})$ and (8) by the chain rule in the same random order. On a prefix the contribution to their sum with multiplier $\lambda$ on (8) is
$$
               D(\mu_i\Vert(1/2,1/2))+\lambda D(\mu_i\Vert\nu_i)
                       \ \ge\ G_\lambda(b_\nu).
$$
Here the two bit laws condition on that prefix. Minimize over the first bit law, which gives weights proportional to $\nu_i^q$, or apply nonnegativity of divergence to this minimizer. The minimum is a convex even function of the signed bias by joint convexity and minimization over the first law. It is consequently nondecreasing and convex on $[0,1]$. All terms are nonnegative.

Keep only the last $L$ positions in the sum, taking their average by sampling $m$ uniformly in $1,\ldots,L$. Couple to the actual experiment above. Restrict the lower bound to the event that the records match **and** the actual path is certified. Its mass $p$ is at least $\alpha$ by (6). On it the reference $b_\nu$ is the very same as in (7). The mean of $1-b_\nu$ there is at most $2\epsilon/p$, since the integrand in (7) is nonnegative. Jensen gives (4), using that $pG_\lambda((1-2\epsilon/p)_+)$ is nondecreasing in $p$. For zero error each retained prefix bit is forced. Then one can also apply the chain rule for $I(X;W)$ alone, as $\mu_w$ is supported on $S_w$.

## 4. What counts as small

* Raw lookups followed by arbitrary postprocessing suffice, including arbitrary database-dependent failures. A lookup can be a function of any previously read values. If the second server computes a few affine combinations, the certificate cost with $s=0$ is the number of raw positions in their union, **not** the number of combinations. A single parity on all positions has cost $N$ at every database.
* A common list of $s$ parity checks can instead be put into $Z$. Thus even if, on each forced path, every tested row can be changed by an arbitrary combination of those checks, it suffices that the residual rows together use at most $k$ positions. This also applies to nonlinear functions computed after those measurements. The summary need not be linear.
* It is enough to bound the **real bounded approximate degree** of the forced transcript predicate. On the slice of fixed summary require a polynomial of degree $d$ with error at most $\eta<1/2$, taking values in $[0,1]$ on the whole cube, even off that slice. Then
$$
                 k(X,b)\ \le\ \frac{\pi^2 d^2}{4(1-2\eta)} .               \tag{9}
$$
In particular a uniform bound $d$ gives $(U+V+s+1)(1+d^2)=\Omega(N)$ with fixed margins. If $d$ varies, average its **square**. This concerns the predicate on full transcripts, not the binary-field degree of an answer.

Here is the argument for (9) using the Chebyshev construction of [Anshu, Ben-David and Kundu, Lemma 28](https://doi.org/10.4230/LIPIcs.CCC.2021.30) and an endpoint derivative. Translate the true input to zero by flipping individual bits, and complement the output so that its true value is zero. Use the dual linear program of (1). Give weights $a_B\ge0$ to the supports of differing inputs, subject to $\sum_{B\ni j}a_B\le1$. The maximum sum equals (1), since the upper bounds $w_j\le1$ were redundant at the optimum. Use rational optimal weights, and take an arbitrarily large multiple $l$ of their common denominator.

For $h=\lceil\pi\sqrt l/2\rceil$ and Chebyshev polynomial $T_h$, let
$$
                 r(t)=\frac{1-T_h(1-(1-\cos(\pi/h))t)}2 .
$$
Then $r(0)=0$, $r(1)=1$ and $0\le r(t)\le1$ for $0\le t\le l$ by $1-\cos x\le x^2/2$. Multilinearize the given approximant on the original cube. It remains in $[0,1]$ throughout the solid cube by multilinear interpolation. Make $la_B$ copies of block $B$, each controlled by a distinct Boolean variable. For original coordinate $j$ substitute $r$ of the sum of the controls of copies containing $j$. Each sum uses at most $l$ variables. The resulting polynomial is bounded in $[0,1]$ on the control cube and has degree at most $dh$. At the empty choice its value is at most $\eta$, and at every singleton choice at least $1-\eta$.

Turn on each control independently with probability $t$. The expectation is a polynomial of degree at most $dh$ by multilinearization, bounded in $[0,1]$ on the unit interval. Its derivative at zero is the sum of the singleton gains, at least $(1-2\eta)l\sum_Ba_B$. The endpoint Markov inequality gives at most $(dh)^2$ (scale both axes from $[-1,1]$). Divide by $l$ and take the limit. This proves (9) without requiring the accepting sets to partition into small subcubes.

## 5. Calibration, including the cost of the random partition

Suppose $1\le k<N$ and $k+1$ divides $N$. Let $g=N/(k+1)$. Fix a public family of $P\le1+\binom{N}{k+1}$ partitions into blocks of size $k+1$, with rational probabilities such that the block containing any fixed $i$ is uniform among all $(k+1)$-subsets containing $i$. To obtain it, average the zero-one block incidence vectors over all partitions. If the support exceeds the stated bound, take a nonzero rational affine dependence, move the weights along it until some positive weight becomes zero, and repeat. This preserves all marginals and terminates. Exhaustive generation and storage may be huge.

A samples one such partition independently of the target and sends its **identifier and all $g$ block parities**. With probability $1-k/N$ the client asks B for the $k$ other members of the target block. With probability $k/N$ it asks for a uniform $k$-set containing $i$. B returns the raw bits of the chosen set in sorted order. In the first case use the block parity, in the second read the requested bit. For every $i$, the requested set is uniform on all $k$-sets by the two conditional laws, so privacy is perfect and error zero. Each full path at B has certificate cost exactly $k$ for $s=0$ (every queried bit is essential). The traffic in the order $(U_A,U_B,V_A,V_B)$ is
$$
             \left(0,\ \left\lceil\log\binom Nk\right\rceil,\
                          \lceil\log P\rceil+g,\ k\right).
$$
The lower bound on A's cost is $g-k/(k+1)$. The identifier cannot simply be omitted. For $k^2\log N=o(N)$ both A's communication and the actual total are $(1+o(1))N/(k+1)$, approaching the leading constant. This is not a finite equality assertion or an improvement over the short general PIR constructions. Sampling finite rational weights by rejection has finite expected time and fixed traffic. For a cap, use a random integer modulo the total weight for each finite choice. Allow $\lceil\log W\rceil+h$ random bits for total integer weight $W$. The deviation from each exact law is at most $2^{-h}$. At most three such draws are needed (partition, branch, set). Thus each pair of complete views has TV at most $6\cdot2^{-h}$, with all support choices still correct. A's own sampling remains target independent. The client and servers need only public ordering tables, each server its own raw database, and A can compute the parities in a single scan after the partition is chosen.

This test allows arbitrary repeated interaction, but its useful conclusions depend on (1). Precomputing a huge lookup of dense independent functions can make that quantity large even when the online lookup itself is fast. The theorem does not charge that computational cost as communication.
