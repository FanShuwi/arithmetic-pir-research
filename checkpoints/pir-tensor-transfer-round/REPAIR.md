# From database-dependent errors to exact, perfectly private retrieval

## 1. A reduction for the general interactive question

Use two honest noncommunicating classical servers with the same $N\ge2$ bit word $X$. An ordinary user knows $i\in[N]$, not $X$. No setup or database-dependent user advice. Each link is private. The aim is retrieval with privacy of the requested index from each individual server, **without** database privacy against the user. This last convention matters. Algorithms and public tables can be nonuniform and arbitrarily large. Local coins are independent, with an optional additional common tape known to both servers and independent of the user. For clarity take public fixed message lengths and sender order, with total bit budgets $(U_A,U_B,V_A,V_B)$ in the four directions, over all rounds, and sum $C$. There is no bound on the number of contacts. Section 7 discusses variable schedules.

Let $n=\lceil\log_2 N\rceil$, $D=2^n$. Always compare the laws of the **entire** view of one server at fixed $X$ between any two targets, including all its coins. Call the maximum TV on either server $\zeta$. Let $\epsilon$ be worst error over databases and targets, on fresh randomness.

**Theorem.** Suppose
$$
       \zeta\le 2^{-8}D^{-2},\qquad
       \epsilon\le 2^{-18}D^{-7}.                                \tag{1}
$$
Then there is an interactive two-server bit protocol for the same $N$ whose four worst bit budgets sum to $O(C+n)$. It has perfect privacy at each server and is correct on **every** choice of its finite fair coins. Even deterministic servers suffice. The extra contacts are bounded by a constant. All extra traffic, including the descriptions of fallback instructions, is charged. The transformation does not require a single all-database successful seed, linearity of either reply, a particular set of queries or any bound on local running time.

For example, with both errors at most $N^{-5}$, a constant number of independent repetitions and a majority suffice for (1) for large $N$. With either guarantee $N^{-c}$ for any fixed $c>0$ one can instead work at a fixed polynomially larger size and fix unused bits to zero. With privacy $O(N^{-c})$ and correctness advantage bounded away from zero, ordinary amplification costs $O(\log N)$ repetitions. These losses preserve $\log C=o((\log\log N)^2)$, if achieved, and that last regime of errors and privacy is **equivalent at that scale** to perfect, zero-error interactive retrieval. For simultaneous protocols even constant privacy loss relative to the advantage is enough for a one-way order of contacts, as shown in [PLANS](PLANS.md).

This result concerns the cost of *communication*, not of finding the best tables. It does not give a cheaper asymptotic PIR by itself. The treatment of successful queries differs from [MATCHING](MATCHING.md), which stays simultaneous and needs edges known to work on every database.

## 2. Repairing privacy if the output is already correct

This is the main use of interaction. For earlier hidden-guess corrections in conditional disclosure see [Grinko, Lemma 7](https://hexagonmath.org/pdf/2612.00364v1#page=10) and [Bogner–Verduyn Lunel §4.3](https://hexagonmath.org/pdf/2612.01087v1). Here both entire server views have to be fixed at once, each conditional on that server’s own guess. First use deterministic servers, a finite fair user tape of length $b$, and a protocol correct on every seed. At fixed $X$, the entire local view of server $s$ is a deterministic function of its **incoming stream** $w$ of $U_s$ bits. Conversely the server sees this stream. Write $P_{s,i}$ for its law. It is enough that on each side
$$
             \Lambda_s=\sum_w\max_i P_{s,i}(w)
                         \ \le\ \frac{D}{D-1}.                    \tag{2}
$$
Indeed $\Lambda_s\le1+(N-1)\zeta_s$, by comparing with one fixed target and summing positive parts. TV at most $D^{-2}$ is sufficient. The distributions in this section may change with $X$.

For each side independently choose the common distribution $P_s^*$ by taking
$$
 P_s^*(w)\ \ge\ (1-1/D)\max_i P_{s,i}(w)
$$
and putting all unused mass on any feasible stream, with a fixed choice rule. Define
$$
              R_{s,i}=D P_s^*-(D-1)P_{s,i}.                      \tag{3}
$$
These are probability laws. All are dyadic with denominator dividing $2^{b+n}$. A replicated server can compute all these laws from the database and the protocol. For $P_{s,i}$, simulate the two deterministic roles and all user tapes. No approximation of a law or rejection sampling is needed.

Before running anything, each server $s$, independently of the other, sends the following package to the user:

1. A uniform $n$-bit label $J_s$ in $[D]$ and the bit $X_{J_s}$, taking padded bits to be zero.
2. For the **opposite** server $t$, a default incoming stream $W_t^0$ of law $P_t^*$ and a corrective incoming stream $W_t^1$ of law $R_{t,J_s}$, conditionally independently. For padded labels use $P_t^*$ as the corrective law too.

Each server then ignores its package and implements its usual deterministic strategy. The user has a fresh independent ordinary tape. If **neither** guess equals $i$, run the ordinary protocol. Otherwise use the guessed bit and run the same message schedule, ignoring replies. To each $s$ feed its complete stream chosen from the package sent by $t$:

| Event for $s$ | Stream sent to $s$ |
|---|---|
| $J_s=i$ (including two hits) | $W_s^0$ |
| $J_s\ne i$ and $J_t=i$ | $W_s^1$ |

The two replay streams need not be jointly realizable in a single original execution. They are each valid *locally*. The user can send any recorded incoming bits on the fixed schedule. If both guesses hit, both servers must get defaults in this implementation.

**Full privacy.** Fix $X$ and condition on *all* of server $s$'s package coins. Their law does not depend on $i$. The package that determines an incoming replay at $s$ came from the opposite server. If $J_s=i$ the conditional incoming law is $P_s^*$. If $J_s\ne i$ the opposite guess hits independently with probability $1/D$, so the conditional law is
$$
                 (1-1/D)P_{s,i}+(1/D)R_{s,i}=P_s^* .             \tag{4}
$$
All the replies of $s$ are determined from that stream and $X$. This proves TV zero even including the sampling instructions and coins. Replaying a dummy at a guessed server without specifying this conditional law would not establish privacy. Every seed returns the right bit, including guesses of two padded labels.

The four costs become
$$
       (U_A,\ U_B,\ V_A+n+1+2U_B,\ V_B+n+1+2U_A).                \tag{5}
$$
To remove server randomness, have the user first send each role a fresh $n+2(b+n)$-bit tape for its package. The tape was already counted in its view. This costs $2b+3n$ **more** bits per upload, with no extra setup. The user keeps the ordinary tape separate.

## 3. Making a wrong answer detectable on one side

Now allow errors. Suppose there are deterministic servers and an independent fair $b_0$-bit user tape $r$, with $M=2^{b_0}$ possibilities. Use $\epsilon_0,\zeta_0$ for the current errors and TV. To avoid needing the whole user tape at a server, use a **variable amount of public hashing depending only on the actual observed stream**.

Fix $X$. Let $t$ be the original incoming stream at A. For target $i$ let $S_{i,t}$ be the tapes producing $t$, $k_{i,t}=|S_{i,t}|$, and $m_t=\max_i k_{i,t}$. Put
$$
           B_t=\{r:\text{for some }i,\ r\in S_{i,t}
                       \text{ and the old output is wrong}\}.
$$
A can find all these sets from $X$. In particular
$$
            \sum_t |B_t|\le N\epsilon_0 M,\qquad
            \sum_t m_t/M\le 1+(N-1)\zeta_0 .
$$
The first inequality counts failed pairs of a target and a tape before taking unions. There is no restriction on how the errors for different inputs overlap.

Run the original protocol. For a public integer $L\ge1$, let $K_t=2^{d_t}$ be the largest power of two at most $\max(1,m_t/L)$. Append these contacts, padded even when unused.

* A gives $d_t$ to the user in $\lceil\log_2(b_0+1)\rceil$ bits.
* The user takes an independent uniform $\sigma\in\mathbb F_{2^{b_0}}$, sends $\sigma$ and the first $d_t$ bits of $\sigma r$ to A, padding that prefix to $b_0$ bits. Use a fixed binary basis, and take $b_0\ge1$ by padding. Denote the unpadded prefix by $h_\sigma(r)$.
* A gives one flag, true exactly when this bucket meets $B_t$. Finally send B the flag and $i$ on a flag, or a flag zero and a dummy index otherwise. B gives one bit reading that index, using a real fixed index on a dummy. Use it on a flag and otherwise use the old output.

If the old output was wrong, its own tape is in $B_t$. Thus the new protocol is correct on every input and coin string. It temporarily leaks a small amount of information. We next quantify it before using (5).

### A's leakage

For fixed $i,t$ with positive mass, the original tape is uniform on $S_{i,t}$. For distinct tapes the collision probability over $\sigma$ is exactly $1/K_t$. Thus, if $p_\sigma$ is the bucket law of this uniform set,
$$
  \mathbb E_\sigma\sum_j(p_\sigma(j)-1/K_t)^2
             =(1-1/K_t)/k_{i,t}.
$$
By Cauchy–Schwarz the conditional TV of $(\sigma,h_\sigma(r))$ from an independent uniform pair is at most $\sqrt{K_t/k_{i,t}}/2$ and is zero at $K_t=1$. Averaging with $k_{i,t}/M$ and applying Cauchy–Schwarz once more gives
$$
 \frac12\sqrt{\sum_{t:K_t>1} K_t/M}
       \le \tfrac12\sqrt{(1+(N-1)\zeta_0)/L}.
$$
The comparison pair is sampled by the same rule from $t$ for all targets. This bounds full TV via the triangle inequality, including the flag, by
$$
                  \zeta'_A\le \zeta_0+\sqrt{(1+(N-1)\zeta_0)/L}. \tag{6}
$$
We did **not** assume that the tape retains $b_0-C$ bits of entropy at every local transcript. We used the actual conditional counts to choose the hash length.

### B's leakage

For a given target $i$, a flag can result from the original tape itself lying in $B_t$, or a collision with a different tape in $B_t$. By independence of the new seed,
$$
 \Pr_i[\text{flag}]
    \le\sum_t\frac{|B_t|}M\left(1+\frac{k_{i,t}}{K_t}\right)
    \le(1+2L)N\epsilon_0.
$$
For $m_t<L$ we used $K_t=1$, and otherwise $K_t\ge m_t/(2L)$. At B the entire extension differs from appending a fixed dummy question only on a flag. Hence
$$
                    \zeta'_B\le \zeta_0+2(1+2L)N\epsilon_0 .       \tag{7}
$$
Equations (6)–(7) concern each fixed database. A's flag and the transcript at B can be strongly dependent.

### Parameters and traffic

At $\zeta_0\le2^{-6}D^{-2}$ and $\epsilon_0\le2^{-16}D^{-7}$ take $L=2^8D^4$. Both bounds are below $D^{-2}$, sufficient for (2). The total additions to the four bit counts are
$$
      (2b_0,\ n+1,\ \lceil\log_2(b_0+1)\rceil+1,\ 1).             \tag{8}
$$
The user tape now has $b=2b_0$ bits. Apply (5) to these new lengths; the sampled streams for the opposite server include its incoming hash or last index, as appropriate. In particular the order in which the transformations are applied matters. The occasional plaintext index in this intermediate construction **does not** occur with a target-dependent view law in the final protocol.

## 4. Short tapes and arbitrary server strategies

For completeness here is a finite sampling argument with generous constants. It prevents an uncharged original tape from becoming a very long request. All coins are independent of the inputs. An optional common server tape is known to both servers. It may be used to implement their joint randomness when the common value is part of both views. No assumption is made about what happens after conditioning on the common value.

Put $\rho=2^{-22}D^{-8}$. A sampled tape index of width
$$
                    b_0=4C+64n+256
$$
suffices in each of the following steps. A table of $2^{b_0}$ strategies may contain repetitions.

* First replace any common server tape by an empirical list. Preserve, up to additive $\rho$, the expected error at each $X,i$, and for each $s,X,i,j$ the **expectation of the TV conditional on the common tape and that server's private tape**, integrating out its private tape first. These are bounded functions of the common tape. The latter expectation equals full-view TV, since both tape laws are common across targets and the tapes are observed.
* With the common tape fixed, sample independent lists of user strategies and of the private strategies of each server. Preserve, for each player being sampled, the law of the **joint transcript and output** to TV $\rho$ for every $X,i$ and every pair of fixed deterministic actions of the two other players on their realized inputs, before their coins are drawn. Here a deterministic action means a whole contingent strategy. Also preserve to $\rho$ for each server the mean over its own tape of its conditional TV at every $X,i,j$, with the other two players still using their original laws at this common tape.
* The lists for the private server coins may depend on the common index. Take the **same user list** at every common index. The transcript tests against every pair of fixed strategies include all possibilities for the two servers, so the user list requires no knowledge of their common tape.

To justify these choices, on a fixed input a deterministic strategy for any role has a truth table indexed by histories of at most $C$ transmitted bits. A padded schedule gives fewer than $2^{C+1}$ candidate histories. Choosing the next transmitted bit or the output there is enough. For the transcript test one can take all events on at most $2^{C+1}$ possible joint transcript and output strings. The log of the number of tests, including all inputs and the pairs of pure strategies, is at most $100(N+2^{C+1})$ in each individual sampling task. By Hoeffding and a union bound, $2\exp(-2\rho^2 2^{b_0})$ times this number of tests is below one. The finitely many common indices may be handled separately. One need not bound the size of a table of strategies **as a function of all inputs** to count the tests for each fixed input.

Replacing the three independent strategies successively changes error by at most $3\rho$ after sampling the common tape. For privacy, at a fixed own strategy the laws at either target change in TV by at most $2\rho$, by replacing the user and the opposite server. The pairwise TV thus increases by at most $4\rho$. Add $\rho$ for replacing the mean over the server's own strategies and $\rho$ for the common tape. These bounds average over the server's actual sampled tape indices even if a strategy occurs repeatedly. The errors after all replacements are at most $\epsilon+4\rho$ and $\zeta+6\rho$, within the limits of §3.

Finally **the user** draws and sends each server its own $b_0$-bit private strategy index and, if needed, the common $b_0$-bit index. This costs at most $2b_0$ additional bits per upload. Both indices were part of that role's view. The user uses the old independent strategy for the old protocol. The servers are now deterministic. In §3 use as the user tape the concatenation of these indices (one copy of the common index) and the user's independent index. Its length $b_1$ is at most $4b_0$. Correspondingly substitute $b_1$ for the symbol $b_0$ of §3. For originally deterministic servers only the user sampling is needed, $b_1=b_0$, and the additional index uploads are zero.

## 5. Putting the costs together

Write $U'_A,U'_B$ for the uploads after making servers deterministic. Write
$$
 \begin{array}{ll}
 H_A=U'_A+2b_1,& K_A=V_A+\lceil\log_2(b_1+1)\rceil+1,\\
 H_B=U'_B+n+1,& K_B=V_B+1 .
 \end{array}
$$
For private server coins the four final worst costs are bounded by
$$
         (H_A,\ H_B,\ K_A+n+1+2H_B,\ K_B+n+1+2H_A).               \tag{9}
$$
For deterministic servers add $4b_1+3n$ to **each** upload. This counts every round. The new protocol uses only fixed-length fair seeds. Exact probabilities used by the servers can be found by enumeration. Apart from the cost of the original strategies, the public dictionaries can be stored as truth tables of size $2^{O(N+C)}$ including the argument $X$. For example, after the sampling tables have been chosen, simulation of all seeds and targets to compute a distribution in §2 needs $N\,2^{2b_1}$ ordinary protocol simulations. The selection of the initial tables may cost much more. For finite bit protocols one can even search exhaustively through deterministic tables and check the required inequalities with integer counts. We claim no polynomial-time compiler. No database-dependent information is available to the user before the first charged bits.

In this regime $n=O(C+1)$ independently of the more precise bounds in [DIALOGUE](DIALOGUE.md). Fix all coins for average error on the uniform database and target. Listing for each server the replies on every possible incoming stream, padded by an arbitrary default at irrelevant histories, lets a user reconstruct every target's execution. There are at most $2 C 2^C$ listed bits. By subadditivity of conditional entropy and binary Fano, at least $N(1-h_2(\epsilon))$ bits are necessary. Thus the overhead in (9) is a constant factor in the total worst-case bit cost under (1). It need not be a small numeric constant. It can change the allocation between uploads and downloads.

## 6. Two relaxations and the lower-bound implication

**Average instances.** One can start with $\epsilon$ averaged over uniform databases and indices and TV on a server averaged over a uniform database and a uniform *ordered distinct pair* of indices. The TV is taken **before** averaging over the database. Allow a factor of two slack in (1). Use a public list of relabellings. Each consists of an independent uniform bit mask on all $N$ positions and a uniform permutation of the positions, acting simultaneously on the database and index. On a request for $i$ use the permuted masked word and the permuted position and undo the mask at the client. For fixed $X,i$ the transformed instance is uniform; for fixed $X,i\ne j$ the transformed pair is uniform as stated. By sampling a power-of-two list of $\mathrm{poly}(N)$ entries all error and conditional TV averages can be made accurate to $2^{-20}D^{-8}$ simultaneously, by Hoeffding over fewer than $10\cdot 2^N N^2$ tests. The user sends the index of one independently chosen entry to both roles at $O(n)$ bits each. The list itself was chosen without the real database. The two observed indices are included in the privacy calculation. This is not a transformation from TV of a mixture that hides the database from its owner.

**Constant correctness advantage.** With $\epsilon\le1/2-\beta$ and worst TV $\zeta$, run $l$ independent copies, majority decoding. Error is at most $\exp(-2l\beta^2)$ and full TV is at most $l\zeta$ by coupling. Thus $l=O(\log(2N)/\beta^2)$ suffices if $\zeta$ is at most a sufficiently small constant times $D^{-2}/l$. Independent copies do not mean repeatedly querying the same sampled plan. For inverse-power leakage and subpolynomial $1/\beta$, padding the starting instance by a fixed polynomial factor suffices. A larger original database for padding can first be symmetrized on that larger size if the original guarantees were average ones.

Consequently **any** lower bound for interactive, deterministic-server, perfectly private, every-seed correct PIR on this model transfers to protocols under (1) up to a constant factor (for nontrivial communication). This is an equivalence of models for that comparison and does not alone improve the general order of either bound. One cannot use a lower bound for a *simultaneous* model in this implication.

## 7. Scheduling and trust assumptions

For private, untimed links one can also use variable lengths if the server sees just its local ordered exchanges, each request elicits a reply, and framing is charged or the number of exchanges is bounded by $O(C+1)$. Use a self-delimiting local representation with an end marker and pad to a fixed total per role. There is at most constant-factor overhead, for example doubling data bits and using special symbols for end-of-word and end-of-link. View changes before the new steps are deterministic transformations of the old local view. When replaying, operate the two links in any interleaving preserving their separate local orders. Virtual histories in §4 can be recorded by bit, party and direction in $O(C+1)$ bits, using that larger bound for the sampling parameters. This argument does **not** assert that together two arbitrary local recordings are consistent with a public transcript of an adaptive global schedule or with visible timing side channels. With public timing take the original fixed layout throughout.

The method uses replication, honest behavior and the permissibility of the user receiving additional database bits. It does not simulate a symmetric PIR, a quantum server, setup with unobserved correlated advice, a streaming server without the database, or malicious-security auditing. It is not a one-round simultaneous compilation. It is also not a polynomial-size arithmetic implementation. Those differences matter when comparing [the closest original results](PRIOR.md).
