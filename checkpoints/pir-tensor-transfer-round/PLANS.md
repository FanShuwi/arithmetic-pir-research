# Three messages suffice when the starting point is simultaneous

## 1. An upper-bound problem about arbitrary functions, with no exact identities

Here is a target representation for a constructive search. The bit model is [REPAIR §1](REPAIR.md). Put $n=\lceil\log_2 N\rceil,\ D=2^n$. At first we need only a **weak mean correlation**. Public data consist of a distribution on plans $s$, independent of the database, and the following functions.

* Each plan specifies one local answer function $A_s(X)$ of $v$ bits, common to all $i$.
* There is a public map $(i,s)\mapsto q_i(s)$ taking values in $u$ bits, such that all $q_i(s)$ have **the same law**. At each name $q$ there is one $w$-bit function $B_q(X)$, common to all the plans that reach this name.
* For every $i,s$ there is any public sign-valued reading $F_{i,s}$ of the two answers. The test is
$$
             \mathbb E_{X,i,s}(-1)^{X_i}
                  F_{i,s}(A_s(X), B_{q_i(s)}(X))\ge g>0,          \tag{1}
$$
where $X,i$ are independent uniform. One can even replace the functions by the optimal such correlations. In particular there is no requirement that an edge work on every database. Plan entropy, number of plans and description sizes of the functions are unrestricted.

**Conversion.** Put $l=\lceil 2g^{-2}\ln(128D^2)\rceil$. There is a protocol with perfect privacy of the whole view at both roles and zero error on each seed. It uses three messages in the order A to user, user to B, B to user. For an explicit choice
$$
     b_B=l(u+40n+64),\qquad H=100(n+1)+4b_B,
$$
the four worst bit lengths, listed as uploads to A and B and downloads from A and B, can be taken to be
$$
              (0,\ b_B,\ H+lv+n+1+b_B,\ lw).                     \tag{2}
$$
One can have deterministic servers by adding $O(H+n)$ bits of initial upload to A. Neither implementation requires a prior hint. There is even a **simultaneous**, small-error protocol with perfect privacy and cost $O(l(u+n+v+w))$ from (1), by the first part of the proof without its final rounding and repair (see §5).

Conversely any simultaneous two-server scheme of fixed bit lengths $u_A,u_B,v,w$ and average signed success advantage $\beta=1-2\epsilon$ on uniform inputs, with whole-query pairwise TVs $\zeta_A,\zeta_B$, gives (1) with $u=u_B$ and $g=\beta-\zeta_A-\zeta_B$ if positive. Fix all server tapes for at least the average correlation. Simultaneous requests do not depend on server outputs. For each target trim excess over the two reference marginals successively, losing at most the two TVs. Complete both deficits by a coupling with fair random prediction on the added pairs. The reference marginals now hold exactly. Draw a common A name, then jointly sample the B requests and the decoder choices for **all** targets by taking independent conditional samples given that name. This is one plan. It does not depend on $X$. Independent fair randomization of a score in $[-1,1]$ to a sign gives the same conclusion. For a finite table one can work throughout with probability vectors on finite sets of deterministic functions.

Hence a witness with $u,v,w,1/g\le 2^{o((\log\log N)^2)}$ would meet the target asymptotic scale, including all upload and download bits. This is an alternative objective for searching, not such a witness. In an upper-bound search one would evaluate the *best labeling for a random truth table* rather than assume an identity on one column.

## 2. Average to worst, then a list of short names

For one trial sample a uniform permutation of positions and an independent uniform database mask. Relabel both the requested index and the masked database, then undo the bit mask in the reading. This is for the design calculation. For every $X,i$ the mean score, also over $s$, is at least $g$. A list of independent trials will be used, so the subsequent estimates need not be conditioned on a fixed relabelling. The B name containing the relabelling would be too long. Choose a list of **ordered relabellings** before using real data. Here are the parameters for selecting the list.

We use (2) for $g\ge D^{-1}$, which includes the asymptotic useful regime. For $g<D^{-1}$ send all $N$ bits from A, within the bounds (2), padding the other messages. In the nontrivial regime take $l$ as in §1. For each of the $l$ trial positions make an independent public list of $2^{40n+64}$ uniform relabellings. Draw one uniform entry from each list independently on a run. We require that, averaged over the selected entries and independent plans, majority error for each $X,i$ be at most $1/(64D^2)$.

Indeed with full uniform relabellings Hoeffding gives error at most $1/(128D^2)$, even counting ties as errors. Replace the uniform law by one list at a time. With previous lists fixed and the remaining trials still uniform, sample a list preserving the mean of each of the $N2^N$ current error functions to within $1/(128lD^2)$. Hoeffding and the union bound apply since $l\le 2D^2\ln(128D^2)+1$. Summing the errors proves the requirement. The B request includes the list addresses, so the $l$ original requests and these indices take $b_B$ bits. In the resulting plan distribution $\mu$, this whole B name has the same law $\pi$ for every target, including conditional equality of the original names given the relabellings. A plan still determines one fixed A instruction for all targets. The B response depends only on $X$ and the B name.

Next take $M=2^H$ independent plans from $\mu$ and use their empirical uniform law. They now have $H$-bit names at A. There is a choice satisfying both

1. at every $X$ the union of all erroneous target events occupies at most $\beta_0=1/(32D)$ of the $M$ slots;
2. at every $i$ the empirical B law $P_i$ is within $1/(64D^2)$ TV of $\pi$.

For 1, the original union bound gives $N/(64D^2)\le1/(64D)$, so use Hoeffding over $2^N$ words. For 2, use all subsets of the $2^{b_B}$ possible names as tests, or bound every singleton to additive $2^{-b_B}/(64D^2)$. The bound on $H$ includes the B list addresses. We used
$$
                 H=100(n+1)+4b_B                                \tag{3}
$$
throughout (2). This choice handles either union bound. It remains $O(l(u+n))$. The generated functions and decoders are attached to the public slots. They need not be compactly described or efficiently found.

## 3. A sends one real answer and one independent proposal

At the actual $X$, server A identifies every slot that decodes **all** $N$ targets correctly on exactly that word. This check can simulate B. It does not test all words. Keep $K=M(1-\beta_0)$ such slots by a fixed rule. To obtain an exactly fair-bit sampling rule, distribute $M'=128DM$ sample tickets as evenly as possible over these $K$ slots. Thus every retained slot has mass at most
$$
               1/K+1/M'\le \frac{1+1/(16D)}M .
$$
Call the induced B laws $Q_{X,i}$. They can depend on $X$, and in general need not coincide. Nevertheless
$$
 \sum_b\max_i Q_{X,i}(b)
 \le (1+1/(16D))\sum_b\max_i P_i(b)
 \le (1+1/(16D))(1+N/(64D^2))
 \le D/(D-1).                                                     \tag{4}
$$
Compute $Q_X^*$ and $R_{X,i}$ by [REPAIR (3)](REPAIR.md) using these laws. The ticket denominator is a power of two, so $R_{X,i}$ needs at most $H+2n+7$ fair bits. Now:

1. A samples a retained slot $s$ by tickets. Independently it chooses a uniform $n$-bit padded label $J$ with bit $X_J$ (zero if padded). It prepares a B request $b'$ distributed as $R_{X,J}$, with an arbitrary default for a padded label. It sends the slot name $s$, the $lv$ ordinary A answer bits on this slot, $J,X_J,b'$.
2. If $i=J$ the user asks B the request $b'$, ignores the answer and uses $X_J$. Otherwise it asks the ordinary B name determined by $i,s$, and decodes from the two replies using this plan.
3. B gives the same $lw$-bit answer function in both cases.

The A view is independent of $i$ by construction. At B the full request has law $(1-1/D)Q_{X,i}+R_{X,i}/D=Q_X^*$. The B reply is deterministic at fixed $X$ and request. All seeds give a correct output, including collisions on a padded slot. The cost is (2) with (3). Sending the ticket, guessed label and corrective sample tapes to A first costs at most $2H+4n+14$ bits and removes its randomness. Both versions let the user learn an extra database bit and are not symmetric PIR.

## 4. Starting with extremely small errors

If a simultaneous protocol is already correct except for probability $\epsilon$ on each input and has TV leakages $\zeta_A,\zeta_B$, the trimming and completion in §1 produce average error on **each** input at most $\epsilon+(\zeta_A+\zeta_B)/2$ with the original server tapes. Shared randomness of the two servers, if present, is independent of the user. For a deterministic-servers version of the plan proof one can at actual $X$ choose the pair of server tapes minimizing the number of slots with at least one error. Both replicas know $X$ and choose by the same fixed rule. This choice does not affect the names.

In particular if $\epsilon+(\zeta_A+\zeta_B)/2\le1/(64D^2)$, take one copy with **no relabelling**. In the sampling of $M$ slots preserve the expectation over the server tapes of the union of the $N$ failures. For each $X$ at least one pair of tapes realizes union mass at most $\beta_0$. Choose a minimizing pair. The costs in (2) now hold with $l=1,b_B=u_B,H=100(n+1)+4u_B$. One can also exchange roles. With private server coins the exact sequential protocol costs $O(n+v+w+\min(u_A,u_B))$ even with extreme upload asymmetry. For (1) itself the A names may have arbitrary entropy. This last estimate does not allow one to delete all uploads without paying for the slot name from A.

## 5. What stays simultaneous?

With constant $g$, a sample of B plans gives small average error per input but not exact uniformity of B's request. A simultaneous variant is to **let the user** pick the uniform slot of §2 and ask both servers, without the $X$-dependent pruning or the guess. This gives TV at most $1/(32D^2)$ at B, zero at A and pointwise error at most $1/(32D)$, with lengths $(H,b_B,lv,lw)$. To keep B exactly private, for each $i$ change its request on a fraction equal to the TV distance from one fixed empirical B law. This is a coupling of two lists of $M$ tickets; pair common names first, then pair the remaining slots arbitrarily. The user knows the index and slot and can use the old reading on unaltered requests. Even counting every changed request as a mistake, the extra error is at most $1/(32D^2)$. To get error $N^{-c}$ for any fixed $c$, take sufficiently many independent parallel copies with majority, a constant depending on $c$ for large $N$.

All these variants use only public data selected independently of the actual $X$ and charged transmissions. For example there can be a table of $2^H$ plans with their $N$ possible names and readings, and a truth table for each of the local answer functions. A can enumerate all $2^H N$ target-slot pairs for the actual word. Offline selection and storage may be exponential or worse. This is a statement for unrestricted local computation and not a small circuit bound.
