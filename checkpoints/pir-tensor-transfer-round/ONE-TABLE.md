# A one-table test by deleting incidences

The two expensive design choices in a simultaneous protocol seem to be the joint private query generator and two compatible short answer tables. One can instead design **only one table**, use no query probabilities in the test, and constrain the putative other reply to be a few cells of this very table plus individual bits of the database. This is an equivalence for the communication scale, without efficiency constraints. The last section of [PRIOR](PRIOR.md) gives the comparison that led to this test. A class ruled out by the test is in [ROW-PROFILES](ROW-PROFILES.md).

## 1. A construction goal

Let $X$ be a uniform $N$-bit word and $\sigma_i=(-1)^{X_i}$. All logarithms except $\ln$ are binary. Use a table of $M$ arbitrary functions $B_q(X)$ of at most $w$ bits each, $M\ge1$. Put $u=\lceil\log M\rceil$. For a list $L$ of at most $t$ examples $(j,h)$ set
$$
               T_L(X)=(X_j,B_h(X))_{(j,h)\in L}.
$$
For any observation $Y$ write $b_i(Y)=\mathbb E|\mathbb E[\sigma_i\mid Y]|$, twice the success probability of the best predictor minus one. Consider the following test, for $0<\lambda,\gamma<1$.

1. For each cell $q$ an adversary independently **has the freedom** to mark any set $D_q$ of at most $\lambda N$ indices. The choices can be coordinated across the entire table. The mark is on $(q,i)$, not on a database input.
2. After the marks are known there must be one list $L$ such that **more than** $\lambda N$ different $i$ have some $q$ satisfying
$$
                  i\notin D_q,\qquad b_i(T_L,B_q)\ge\gamma .        \tag{1}
$$

The one list must work for all these indices. Different deletion patterns may have different lists. There is no distributional assumption on the marks. The examples may use marked incidences. The test also has a necessary version using only unmarked examples.

**Equivalence at the target scale.** Write $n=\lceil\log N\rceil$, $a=\log n$, for growing $N$. There is a simultaneous, ordinary, two-server information-theoretic PIR with perfect privacy and zero error for every seed and $\log C=o(a^2)$ if and only if tables passing the test exist with
$$
     \log(2+u+w+t+1/\lambda+1/\gamma)=o(a^2).
$$
One can fix $\lambda=1/4,\ \gamma=1/2$ in the equivalence. One can also ask that all examples be unmarked, all the indices counted in (1) be outside the list, their validating $q$ be outside the list, and
$$
           b_i(T_L),\ b_i(B_q)\ \le\ N^{-1/6}.
$$
These strengthenings are for the asymptotic assertion with those constants. The amplifications below may change the table, so one cannot infer that a particular good table for a weak threshold passes a stronger test.

The bit model allows arbitrary public tables, local computation and answers determined by the entire database. Both servers are honest, they do not communicate and each holds the same word. The client has no previous advice from the database. This test does not require the same statement for interactive protocols. [CUBES](CUBES.md) gives some sufficient conditions for transferring the test to them.

## 2. Necessity, with an actual table and incremental information

Fix a simultaneous protocol with first answer length $v$, second answer length $w$, and second requests in $[M]$. Let $\epsilon$ be mean error on independent uniform inputs and targets, and $\zeta_s$ bound each complete query marginal's pairwise TV. The entire view at a fixed database gives at least this much control. Write $g=1-2\epsilon-\zeta_A-\zeta_B>0$. Fix the two server tapes for at least the original mean signed advantage, since the requests are made independently of these tapes. Call the first functions $A_\ell$ and the second functions $B_q$. They may be arbitrary and different at every request.

On a triple $(\ell,q,i)$ call the optimal advantage $b_i(A_\ell,B_q)$ its score. Over a uniform index and actual requests the mean score is at least $1-2\epsilon$. Hence triples of score at least $g/2$ have mass at least $1-2\epsilon-g/2$. By using the law at a fixed reference index for each role, any event that puts each local name in charge of at most $h$ target indices has probability at most $h/N+\zeta_s$. Thus after marking a $\lambda$ fraction per B name the good unmarked triples have mass at least $g/2-\lambda+\zeta_A$. Some A name has good unmarked partners for at least $(g/2-\lambda)N$ different indices, by the same estimate at A. This argument does not require conditional privacy.

Here is the incremental step from [Ragavan v2, Remark 11.10](https://hexagonmath.org/pdf/2612.01006v2#page=121), using the arbitrary-functions formulation of [ONEQUAD §2](../pir-galactic-boolean-round/ONEQUAD.md). It holds simultaneously at a fixed first function $A$ for **any** set of useful pairs $(i,q)$ on which
$$
                    I(X_i;A,B_q)\ge 2\rho .
$$
Start with $T$ empty. Whenever $I(X_i;T,B_q)<\rho$ at one of these pairs, append the example $X_i,B_q$. This increases $I(A;T)$ by at least
$$
 I(A;X_i\mid T,B_q)
 = I(X_i;A,T,B_q)-I(X_i;T,B_q)>\rho.
$$
After at most $v/\rho$ additions it stops. Each remaining useful pair, and each selected one, has $b_i(T,B_q)\ge I(X_i;T,B_q)\ge\rho$. In bits we used
$$
      b_i(Y)^2/(2\ln2)\le I(X_i;Y)\le b_i(Y).
$$
The lower bound is Pinsker plus Jensen. The upper bound follows from the chords of the binary entropy curve. In the noisy setting take $\rho=g^2/16$, $\lambda=g/8$, $\gamma=\rho$. This proves the necessity with $t\le\lfloor v/\rho\rfloor$.

For perfect privacy and zero error on every seed all positive triples have mutual information one. Use $\rho=1/2$. Mark up to $N/4$ indices per B site and also mark indices with $b_i(B_q)>N^{-1/6}$. The latter add at most $2(\ln 2)wN^{1/3}$ indices per site by independence and $\sum_i I(X_i;B_q)\le H(B_q)$. At the target scale this is $o(N)$. Choose one A name covering at least $(3/4-o(1))N$ unmarked targets and use at most $2v$ unmarked examples. Removing all indices with $b_i(T)>N^{-1/6}$ costs another $o(N)$ by the same calculation since $H(T)\le 2v(w+1)$. This removes every example index and every useful target whose only partners are example sites, since $T$ already contains all those answers. This proves all the claimed simultaneous strengthenings.

## 3. Sufficiency without a balance assumption on the witnesses

Build a bipartite graph with one left name for each list and one right name for each table site. An edge of colour $i$ is present when $b_i(T_L,B_q)\ge\gamma$. The readings are the corresponding optimal Boolean decoders. The test says precisely that no assignment of lists of $\le\lambda N$ forbidden colours to each vertex covers every edge by a prohibition at either endpoint. Indeed, given the right prohibitions, the smallest left lists are exactly the colours with at least one remaining incident edge.

For completeness, the fractional version is the following finite linear program. Choose probability laws $r_L,s_q$ and nonnegative edge weights $z_{Lqi}$ maximizing $\sum z_{Lqi}$ with
$$
           \sum_q z_{Lqi}\le r_L\quad(\forall L,i),\qquad
           \sum_L z_{Lqi}\le s_q\quad(\forall q,i).
$$
Only edges of the graph are used. The dual minimizes
$$
  \max_L\sum_i c_{Li}+\max_q\sum_i d_{qi},
 \qquad c,d\ge0,\qquad c_{Li}+d_{qi}\ge1\quad\text{on every edge}.   \tag{2}
$$
This follows by taking $c,d$ as multipliers for the displayed load constraints and maximizing over the two simplexes. The finite primal is feasible and bounded. If the dual value were at most $\lambda N/2$, marking entries of either dual table at least $1/2$ would cover every edge within the forbidden budget. Thus by strong duality the total primal weight exceeds $\lambda N/2$.

Use each colour's edge weights as the first part of its joint request distribution. The residual marginals have equal mass, so fill them by their normalized product, if needed, and guess fairly on the added part. Every target sees exactly the same full marginal at each role. The actual replies are the example values and the extra cell under that request, deterministic at each fixed database. The signed advantage averaged over uniform words and indices exceeds $\lambda\gamma/2$. This is a mathematical intermediate distribution. It need not itself be a fair-bit sampler.

By [the simultaneous conversion](SIMULTANEOUS.md) (also [independently reviewed](../../research/pir-review-notes-2026-12-14/SIMULTANEOUS.md)) the resulting final protocol has whole-view TV zero at **each** role at each database, zero error for every fixed-length fair-bit seed, and the four worst communication costs
$$
 \boxed{\big(O(n(u+n)),\,O(n(u+n)),\,
             O(n(t(w+1)+1)),\,O(n(w+1))\big)
                   \cdot O((\lambda\gamma)^{-2})}.                \tag{3}
$$
The original list index could cost $\lceil\log (1+NM)^t\rceil$ bits. It is the **shorter** upload that matters in the conversion, bounded by $u$. No query distribution is chosen using the secret word. The decoder reads auxiliary data that a symmetric PIR client might not be entitled to. Neither polynomial time nor a succinct description of all the tables is assured. A bound in (3) holds regardless of how expensive it is to find a list for each deletion.

## 4. Scope and a fast test

If the B table consists of binary linear forms or lists of forms, every positive bias in (1) is automatically one. It suffices and is necessary that $e_i$ lie in the span of the example coordinate rows, their corresponding B rows and the one extra site's rows. The list space can be chosen once for all its successful indices. In this case the exact certificate conversion in [MATCHING](MATCHING.md) can keep the final replies linear. The criterion as stated also works for highly nonlinear B and does not test rank over the rationals.

For example a singleton table $B_q=X_q$ covers all indices with no deletions. Marking $q$ at site $q$ leaves at most two indices for a single example, on any database length. Even optimizing the private law on the entire graph with this one-example alphabet, the fractional value in (2) is just three for $N\ge3$ (charge two colours at each left vertex and one at each right). The log contains an attaining flow for $N=12$, verified by [the code](rowprofiles_check.py). Conversely $B_q(X)=q\cdot X+X_1X_2X_3$ on three bits meets the small test by pairing $q$ and $q+e_i$. [All 65,536 mark patterns](rowprofiles.log) of at most one mark per site leave at least two targets for some common first cell. Its upload grows linearly if extended to all $q$ in higher dimensions, so it is a calibration only.

[ROW-PROFILES](ROW-PROFILES.md) excludes a class of one-table constructions by an explicit marking principle, with no limit on the original query alphabet. The open constructive problem is to pass this test with short cell names **and** short values and example lists. Merely optimizing the number of useful pairs for one fixed list without the marks would miss the singleton counterexample.
