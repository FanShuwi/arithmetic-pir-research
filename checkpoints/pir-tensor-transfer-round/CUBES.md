# Removing feedback by searching translated databases

## 1. Statement

A client need not obtain a compatible pair of local paths **on the real word**. A compatible pair on a word differing by a client-known mask gives the desired bit just as well. Here one simultaneous call searches $2^t$ masks. The communication is for two descriptions on a $t$-cube. Under a structural hypothesis the descriptions are short even if the feedback is long. The query pair itself is just a recording on an independent word.

Take two noncommunicating honest replicas of an arbitrary $N$-bit word, no user setup and the charged schedule of [STEERING](STEERING.md). Client and server tapes are independent finite random variables. The servers may in addition have a common tape **known to both of them**, independent of the other coins. The full single-role TVs between any two targets, at every fixed word, are bounded by $\zeta_A,\zeta_B$. Mean error is $\epsilon$ on independent uniform word and target. Total uploads to each role and downloads from each across *all* contacts are $U_s,V_s$. Off-line costs and computation are unrestricted.

At fixed tapes and target, partition words by the entire execution, optionally refined by local internal observations. Write $F$ for one nonempty cell. Feeding both recorded streams of requests back to the servers and imposing both sets of local tests must characterize $F$. This holds for the ordinary partition, since the first departure from a fixed valid execution must be seen in one local test. It also holds for refinements such as recording the branches taken in local decision trees. The client output is constant on $F$. Set
$$
  B=\mathbb E_{i,\mathrm{tapes}}\sum_F p_F\ln(1/p_F),\qquad
  p_F=|F|/2^N .
$$
Without refinement $B\le (V_A+V_B)\ln 2$ because the answers determine the entire execution at fixed tapes and target. Refinements are charged to their actual entropy.

Here is the local description test. Generate a public dummy word $Y$ uniform, simulate the protocol on $Y$ and fix the recorded data. Independently draw a uniform binary mask $r\in\{0,1\}^N$ and two independent uniform maps $h_1,h_2:[N]\to[t]$. For actual word $X$ define
$$
   Z_j(y)=r_j\oplus y_{h_1(j)}\oplus y_{h_2(j)},\qquad
   W(y)=X\oplus Z(y),\qquad y\in\{0,1\}^t .                         \tag{1}
$$
On its own local path at $Y$, each role must be able to describe, in $b_s$ bits, **which parameters** $y$ pass its tests on $W(y)$. The client knows the simulated tapes and maps but does not know $X$. A server may instead signal failure. Let $\nu$ be the mean probability either role fails, at independent uniform actual $X$, uniform target and the indicated random choices. One extra flag bit per role suffices. No dependence on the partner or separate knowledge of $i$ is allowed at a server.

**Theorem.** There is a simultaneous protocol with four worst lengths in bits
$$
       (u_A,u_B,b_A+1,b_B+1),\qquad
       u_s=U_s+\mathbf1_{\{\text{private coins at }s\}}V_s ,        \tag{2}
$$
whole-view TVs at most $\zeta_s$, and average error at most
$$
                       \epsilon+\nu+32(B+1)/t .                    \tag{3}
$$
Equations (2)–(3) use no extra common tape. If such a tape is present use the public list version in §4 or fix an appropriate value when conditional privacy holds. The conclusions do not assume privacy conditional on unobserved correlated tapes. For worst-input versions see §4. Exact zero-error transfer under binary polynomial certificates, with **no** error increase at all, is in [CERTIFY](CERTIFY.md).

For $g=1-2\epsilon-\zeta_A-\zeta_B>0$, take $t\ge 256(B+1)/g$, $\nu\le g/8$. The surviving advantage after subtracting both TVs is at least $g/2$. Thus [SIMULTANEOUS](SIMULTANEOUS.md) gives simultaneous perfect privacy and correctness for every finite fair seed. With $n=\lceil\log_2N\rceil,\ u=\min(u_A,u_B)$, the four costs are
$$
 O(n(u+n)/g^2),\quad O(n(u+n)/g^2),\quad
 O(n(b_A+1)/g^2),\quad O(n(b_B+1)/g^2).                          \tag{4}
$$
Any public-list length overhead in §4 goes into $u$. This is useful even for $\log_2(1/g)=o((\log_2 n)^2)$. The compiler is about communication. It may enumerate $2^t$ points and use very large tables. It imports no computational assumption, server cooperation, replication beyond two copies, or database-dependent client advice.

## 2. Relative error on small sets with two positions per bit

The one-position restriction and its noise calculation are from [Amireddy et al., Definition 5, Theorem 2.3 and Lemma 2.4](https://arxiv.org/pdf/2403.20305). That sampling lemma asks for additive error. We need to normalize by the probability of a particular history. The use of **two** positions in (1) both preserves bounded degree over arbitrary fields and changes the sampling cost on exponentially small sets.

Fix any actual $X$. For any $E\subseteq F$, let $p=p_F>0$, $p_E=|E|/2^N$ and $A_E=2^{-t}\sum_y\mathbf1[W(y)\in E]$. **Count parameters with multiplicity**, even if some variables are unused or the map is noninjective. Each $W(y)$ is uniform, so $\mathbb E A_E=p_E$. For independently uniform $y,y'$ put $R=t^{-1}\sum_j(-1)^{y_j+y'_j}$ with the sum over the $t$ parameter positions. At fixed $y,y'$, averaging the two hashes and $r$, the pair of words is a uniform binary noise pair of correlation $\rho=R^2$ independently coordinate by coordinate. The product arises from independent choices with replacement. The random mask makes the first word uniform independently of the difference. By the [small-set expansion inequality, §9.5](https://arxiv.org/pdf/2105.10386),
$$
              \mathbb E A_E^2\le \mathbb E_R p_E^{\,2/(1+R^2)} .
$$
Set $\lambda=\ln(1/p)$. For $0\le\rho\le1$, by $1-e^{-b}\le b$ and $v\ln(1/v)\le1/\mathrm e$ with $v=p_E/p$,
$$
  \frac{p_E^{2/(1+\rho)}-p_E^2}{p^2}
      \le 2\rho\, e^{2\lambda\rho}(\lambda+1).
$$
This includes the empty event by continuity. Assume $\lambda\le t/8$. Expanding the even powers of the sign sum gives
$\mathbb E R^{2j}\le(2j-1)!!/t^j$ by counting pairings. Therefore
$$
 \mathbb E[R^2 e^{2\lambda R^2}]
          \le \frac{1}{t}(1-4\lambda/t)^{-3/2}\le 3/t .              \tag{5}
$$
For $E=F$ and also for any subset $E$, this proves $\mathrm{Var}(A_E/p)\le 6(\lambda+1)/t$ when $\lambda\le t/8$.

After the hashes and mask are chosen, select a uniform parameter passing the two local tests. Use any default on a miss. For any event $E$ inside $F$ write $L=A_F/p$, $J=A_E/p$, and $Q=J/L$ on $L>0$, with $Q$ set in $[0,1]$ arbitrarily on a miss. Since $J=LQ$,
$$
       \mathbb E Q-\frac{p_E}{p}
               =-\operatorname{Cov}(J,L)+\mathbb E[Q(1-L)^2].
$$
Cauchy–Schwarz and (5) bound the absolute difference by $12(\lambda+1)/t$. When $\lambda>t/8$ even the bound one costs at most $8\lambda/t$. In particular **including misses as failures**, the error when using any fixed binary prediction on this cell is at most its conditional error under the uniform word plus $32(\lambda+1)/t$. The slightly looser constant allows rounding. Uniform selection here may use a finite non-dyadic probability space. It may instead use a public random ordering of the parameter cube, fixed off line as in §4. The final protocol in (4) uses finite fair seeds.

**Two useful comparisons.** With one hash per bit, a cell fixing $v$ coordinates has density $2^{-v}$. If only $d$ distinct buckets occur among them, its probability of being hit is $2^{d-v}$. For $t=O(v)$ this tends to zero with $v$. A uniform bound follows by splitting according to whether the total number of collisions $v-d$ exceeds $v/4$. On its complement every one of the last $\lfloor v/2\rfloor$ throws has at least $v/4-1$ old buckets available. The probability of avoiding a conflicting sign at each such step is at most $1-(v/4-1)/(2t)$. Thus the total hit chance is at most
$$
         2^{-v/4}+\left(1-(v/4-1)/(2t)\right)^{\lfloor v/2\rfloor}
$$
when $t\ge v/4$. For $t<v/4$ use $2^{t-v}$. This shows the obstruction also for $t=o(v^2)$. It is about this particular one-position sampler. With **dense uniformly random linear forms** in place of the two positions, the words at distinct parameters are pairwise independent, giving exponential precision in $t-\log_2(1/p)$. In odd characteristic, representing the XOR of $t$ distinct parameters by the native multilinear polynomial can have degree $t$.

## 3. From local scripts to simultaneous queries

First allow public independent choices for the proof. Independently simulate the original client and both servers with all their coins at $Y$. Give each server only its own incoming script. If it has private coins, also give it its own recorded answers on $Y$. These records cost (2). The simulated client knows every record. All maps in (1) are independent of the simulated interaction.

If server coins are present, the client and servers will use **replacement** tapes. Conditional on the simulated client tape, both external records and $Y$, the possible server tapes are exactly the Cartesian product of the two local sets that give the specified answers on $Y$ under the incoming script. This is proved by running the execution in order. The conditional law factors as the two local conditional laws by independence of the original tapes. Draw in advance a public choice at each possible local record from that local law, independently for the two roles. It can be computed without the partner's record or the target. Use the selected tapes at the two visited records. Before fixing the public choices this preserves the entire joint law, including the internal branches when recomputed on $Y$. If a common tape is present, first fix its value and perform the local step conditionally.

Each replica uses its actual word $X$, own recorded requests and public choices to send its local description. The client obtains the common set of passing parameters by intersection. For one selected passing $y$, replay on $W(y)$ follows the recorded history with the same client tape and replacement server tapes by induction. If the recorded client output is $b$, the new client outputs $b\oplus Z_i(y)$. It needs neither individual bits of $X$ nor the partner's hypothetical database. When there is a miss or a failure flag the client may guess.

Fix target and full tapes *after* the distribution-preserving replacement, before partitioning the uniform $Y$. The chosen cell then has exactly probability $p_F$. Within $F$ the error event for the recorded decision is a fixed subset. Apply §2 ignoring description failures, average over cells and tapes, and finally charge $\nu$ directly. This proves (3), since the average of $\lambda$ equals $B$. No database need have high probability on every path, and there is no privacy claim after conditioning on acceptance or on a particular route.

## 4. Public choices and costs

Without a common tape, the choices of $Y,r,h_1,h_2$, the lookup tables of replacement tapes and a uniform ordering for selecting the first qualifying parameter can be fixed jointly by averaging for (3). At **every** fixed choice, each role sees the projection of a genuine local view on the public $Y$, including its own replies when required. The new response at fixed $X$ is deterministic local processing. Hence the original worst TV bounds hold. This includes exact privacy even if looking at a specific old transcript would reveal the target. No trial is repeated in the final simultaneous execution.

Alternatively, for every target use its own uniform-word error and mean description failure, with corresponding path entropy. If the description works for all words, the error bound before public fixing holds on *each* actual $X$ by §2. More generally charge failure at that fixed $X$. To obtain worst-case versions add $\delta$ to the error and use a uniform index of a public list of independent choices of size a power of two $O((N+\log N)/\delta^2)$, sent to both replicas. The existence follows by Hoeffding over the choices for all $N2^N$ inputs. Additional upload is $O(n+\log(1/\delta))$ bits per role. For a common tape include its value in the list entry and also require the empirical mean of the conditional marginal TVs for each target pair and role to be at most $\zeta_s+\delta$. Their true means satisfy the original TV bounds because the common tape is visible to both and independent of the target. Add the corresponding union bound. If $\zeta_s=0$ the conditional TVs at all positive atoms are zero. Private correlated tapes **not** known to both need not satisfy the conditional product step.

If desired the worst-case version with an error slack can use only finite fair client bits. For each target and fixed public entry the input-independent simulated transcript and output have finite support, so approximate the joint distribution within $\delta$ in TV by dyadic tickets. This adds at most $\delta$ to worst error and $2\delta$ to each TV. This rounding step is unnecessary for (4) and is not used to claim exact privacy. For a fair-tape original protocol and public list selected with a power-of-two size no rounding step is needed.

## 5. Subclasses for which the descriptions are short

Suppose each local reply, after fixing the previous local transcript, tape and current request, can be computed from a list of measurements. The dependence on these values may be arbitrary. It suffices that for histories actually feasible at that site, the functions so described are extensions of the actual conditional replies. In fact one may use an adaptive local decision tree of measurements. Record the visited measurement **values** as part of the refined cell and test only this branch. The total path budgets $l_s$ below are the worst sums of the log sizes of the measurement alphabets in bits, using the full coefficient group for group-valued measurements and rounding each up. The client does not request the value of any measurement separately. The path entropy satisfies $B\le(l_A+l_B)\ln 2$ when the values determine the replies and internal route. Indeed, at each node the entropy of the next value is at most the logarithm of the alphabet there, and sum the chain rule over the actual tree. For fixed lists without refinement one can instead use the answer lengths for $B$.

* A measurement is any sum of squarefree bit monomials of degree at most $d$ with coefficients in a finite abelian group. The coefficient group can change even between steps on one path. Under (1) each old bit is $y_u+y_v-2y_uy_v$ or its complement over the integers. Thus the new function has degree at most $2d$ on the Boolean parameters. Send its coefficients in the specified group. This uses at most
$$
          b_s\le l_s\sum_{j=0}^{\min(2d,t)}\binom tj                  \tag{6}
$$
bits for per-measurement rounded costs, without any assumption on the magnitude of the original support. There is no division by a factorial. The new coefficients are themselves degree at most $d$ in $X$ over the coefficient group. In exponent two the parameter substitution is affine and the degree-$d$ part is independent of $X$, so one can use only $j<d$ in (6). For a constant measurement this part is empty. Conditional on the dummy script all measurement functions are known to the client.
* One can instead use arbitrary real polynomial threshold tests of degree $d$. On the $t$ parameters the dimension of the real feature list is $K=\sum_{j\le 2d}\binom tj$. Send the index of the induced truth table among all threshold functions on these $2^t$ points. Sauer's inequality for homogeneous linear threshold rules with a constant feature bounds the cost by $O((t+1)K)$ bits per test. A tie convention is absorbed by a small change to the constant. No bit complexity bound on real weights is needed. Only the finite function index is sent. More generally the log cardinality of any dictionary of restricted local predicates is the relevant quantity.
* For a constant gap $g$ and fixed $d$, (2) and (6) are polynomial in the old traffic and the number of charged measurement bits. If the old traffic, the total local measurement budget and $1/g$ all have logarithm $o((\log_2\log_2N)^2)$, the target order is preserved. For growing degree require in addition $\log_2\sum_{j\le2d}\binom tj=o((\log_2\log_2N)^2)$. The general test does not require polynomial measurements if the subsets of the cube can otherwise be described succinctly.

Thus a superpolynomial **order advantage** from feedback in these families would require a failure of short descriptions of the local acceptance predicates, not just large sensitivity to the real database or hard-to-predict partner names. This is a sufficient elimination criterion, not a general PIR communication lower bound. Even a one-bit arbitrary predicate can induce all $2^{2^{t-1}}$ possible tables on an injectively parameterized $(t-1)$-dimensional image when the function class is unrestricted. The criterion is about describing *translations of the fixed functions* with the recorded scripts known. See [CERTIFY](CERTIFY.md) for an explicit limitation.

### Exact checks

Run `python3 -B cubes_check.py | diff -u cubes.log -`. The two-hash test at three data bits and three parameters uses all 5,832 maps. It checks every pair probability, all 255 nonempty cells and 6,560 choices of a cell and a subset of errors. In the private-tape test the client uses a uniform three-bit mask and its translate by $e_i$. The first answer at A masks the request to B using a fresh bit. An answer from B then masks the final request to A, also with a fresh bit. Exhaustive computation on the 12,288 input and tape combinations checks the conditional product rule for the two posterior tape sets and full TV zero. At $t=3$ replay counting misses as errors has error $61739/93312$ even though the initial mean error was $3/8$. Thus searching a tiny cube without accounting for its dimension is unsafe. At $t=16384$ the error is within $0.0001$ of the original using the exact distribution of equality patterns of six draws. The group calculation shows a fourth-degree parameter monomial from a quadratic measurement over $\mathbb F_3$ or $\mathbb F_5$, which disappears over $\mathbb F_2$.

For 128 fixed bits and 1,024 parameters the exact one-position occupancy recursion gives hit probability below $0.019$. With two positions, the probability is at least $0.8663$ by Cauchy–Schwarz and the *exact* relative second moment $\mathbb E(1+R^2)^{128}$ for this coordinate cell. This checks the sampling mechanism. The degree and entropy bounds above apply to arbitrary cells and do not use this example.
