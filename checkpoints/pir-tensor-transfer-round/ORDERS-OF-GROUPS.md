# A lower bound with growing, mixed, and path-dependent group orders

In the [cyclic reduction](TORUS.md) we extracted a character on the sum of local sketches. We can use it in a second way. Charge an inverse-square loss in the **number of targets** instead of a square loss in the number of response generators. The orders can grow as fixed powers of $N$ and the chosen prime can change on every edge.

### Two simultaneous roles measuring group sums

Use the bit model, $g>0$ and the independence conditions of [TORUS §1](TORUS.md). This is a lower bound on the original communication with arbitrary postprocessing, not on a rewritten packet scheme. Each endpoint measures group sums in a tree local to its own query and tape. Each measurement may adapt to earlier outcomes. Include an optional terminal list of real sign tests per leaf as in [THRESHOLDS](THRESHOLDS.md). Define the following quantities.

* Along any pair of real paths on the same database, on a genuine target edge, the product of all group alphabets on the paths has exponent at most $M$. The exponent of a product is the least common multiple of the exponents, so a common modulus $M$ suffices regardless of the number of measurements. No common modulus is required. Only the numerical upper bound matters. Virtual integer shifts used to obtain certificates need not have exponent $\le M$.
* The sum of the two separate worst path log-order budgets, rounded up per measured group, is at most $H$. For each server the direct product on any one path has at most $b$ nontrivial cyclic factors in an invariant-factor decomposition. One can take $b=H$, often much less. This is a bound on available information and structure, not on the number of bits sent. Postprocessing and the client decoder are arbitrary.
* $D$ bounds the sum of the two roles' worst terminal sign degree budgets. Put
$$
 q=\max(1,\lceil(64D/g)^2\rceil),\quad m=\lfloor N/q\rfloor,\quad
 R=H+\lceil\log_2(64/g)\rceil .
$$
Assume $m\ge1$. Let $u_A,u_B$ be the actual uploads in bits. Set $P=\max(1,b)$.

**Bound.** For either $u=u_A$ or $u=u_B$, and every positive integer $k$,
$$
     \frac{g m}{4(1+2RM^2)}
       \ \le\ 2HP + 12\, H\, 2^{u/k}(P+k)^3\binom{P+k}k .           \tag{1}
$$
For $H=0$ the left side is positive, so no such protocol exists. The factor $H$ on the right can be replaced by the maximum number of distinct prime divisors of a single path order, counting over the two roles and setting the maximum to at least one. For simplicity $H\ge1$ in the proof.

For example, for fixed $g,\eta>0$, $H$ polylogarithmic and
$$
                 (1+D) M\le N^{1/2-\eta},                           \tag{2}
$$
both uploads are $\Omega_{g,\eta}(\log^2N/\log\log N)$, with constants also depending on the fixed polylog exponent. If $b\le c\log N$ both are $\Omega_{g,\eta,c}(\log^2 N)$. If $b$ is constant, each is a **positive power** of $N$. In the last two conclusions $H=N^{o(1)}$ also suffices. For $H=N^{o(1)}$ in general (2) implies $\omega(\log N)$ per upload. To see these bounds use $k$ a sufficiently small multiple of $\log N/\log(2+P/\log N)$, rounded down, and $\log\binom{P+k}k\le k\log(\mathrm e(1+P/k))$ with binary logs. For constant $P$ use $k=\max(1,u)$, giving a polynomial in $u+1$ on the right apart from $H$. In particular a **constant number of cyclic measurements of order up to $N^{.49}$ with that same joint exponent bound**, even with adaptive choices, does not supply a short protocol. Millions of distinct moduli over the name dictionary would not by themselves avoid the estimate. The assertion is about the exponent on a pair, not the maximum of the two separate exponents.

### Proof of (1)

As in [the switch proof](THRESHOLDS.md), trim client seeds, use the same disjoint blocks and random outside bits, and replace each terminal readout on the chosen block by the conditional mode at its own path. Do so separately at each role and add the two error bounds under the respective dominating query marginal. Fix the block, outside and the pair of tapes with signed score at least $3g/4$ for a uniform target in the block and a uniform new database. If there are no signs use the entire database. For a fixed test (target, queries and decoder) the two trees in sequence are a single tree of budget $\le H$. The score from a decoder is at most the mean absolute posterior bias. Apply [TORUS (2)](TORUS.md). On average at least $5g/8$ of the **unnormalized** retained mass has a character of target distance at least $g/64$ with sum of squared off-target distances at most $R$. There is one shared virtual binary database at which this much mass has that property. At each vertex keep only the product of group tests on its actual path there. These paths each depend on only the local query and fixed data. On each edge they are real paths even though later we will use just their linear coefficients.

Fix one witnessing character per such edge. Its values on the columns have denominators dividing the exponent on that edge, so each nonzero phase has distance at least $1/M$ from zero. At most $RM^2$ other columns are nonzero. Include each of the $m$ targets independently in a *single* set $I$ with probability $1/(1+2RM^2)$. For a witnessed edge the probability its target is included and all its other nonzero columns excluded is at least $1/[2(1+2RM^2)]$ by a union bound. Fix a realization retaining total mass, **summed** over targets, at least the left hand side of (1). This is where we pay for the order and why we do not multiply the dimension by $M^2$. Zero the columns outside $I$ in all local lists. No conditional privacy on the selected edges is needed.

Represent each cyclic factor of order $d$ by a rational row of its integer columns divided by $d$. On any retained edge there is a sum $z=z_A+z_B$ of integer linear combinations of the two local lists with
$$
                    z_j\in\mathbb Z\quad(j\ne i),
        \qquad z_i\in\mathbb Q\setminus\mathbb Z.
$$
This follows just from the chosen character, **not** from any particular form of the original decoder. Select a prime $p$ dividing the reduced denominator of $z_i$. Now
$$
                     z_A/z_i+z_B/z_i-e_i\in\mathfrak m_p^m,        \tag{3}
$$
where $\mathfrak m_p$ denotes the rational numbers of positive $p$-adic valuation, including zero. The two terms individually may have poles. There need not be one prime that works on all edges.

If $p$ does not divide the path order at one endpoint, its entire contribution divided by $z_i$ has strictly positive valuation. The other endpoint's rational span then has a vector of residue $e_i$ with $p$-integral entries. For fixed name and prime there are at most $P$ such distinct targets, since distinct residue units are independent already over the rationals. Each endpoint permits at most $H$ primes. By marginal domination the total cost of these one-sided edges is at most $2HP$.

For all other edges, group the retained mass by the selected prime $p$. Let
$$
   w_{s,p}=\sum_{q_s:\ p\mid\operatorname{ord}(q_s)}\pi_s(q_s),
$$
where $\operatorname{ord}(q_s)$ is the order of the product group stored on that path. The two marginals in class $p$ are now dominated by measures of masses $w_{A,p},w_{B,p}$. Use [the valued curve argument, (1)–(2)](../pir-galactic-boolean-round/VALUED.md) with (3) and the local rational spans. For clarity on its application, $L=\binom{P+k}k$ bounds their degree-$k$ Hilbert functions, and $d=\lceil 2\cdot 2^{u/k}(P+k)\rceil$ gives $\binom dk>2^uL$ by comparing factors. The derivative transition at each step accounts for at most $(2dk+1)L$ target indices **per destination name**. The proof there permits poles on both sides by taking maximal norms over all derivatives and using new independent direction variables at each step. For fixed $p$, normalize the two dominating measures by the larger of their masses, after dividing the edge mass by that same number and filling any unused capacity. Skip empty classes. Thus the target-summed mass for this prime is at most
$$
                 \max(w_{A,p},w_{B,p})\,k(2dk+1)L .
$$
Summing the maxima costs at most $2H$, irrespective of the total number of distinct primes. Since $P,k\ge1$ we have $k(2dk+1)\le6\cdot2^{u/k}(P+k)^3$. This proves (1). In this proof the factors of $H$ on the right count local primes, as claimed.

### One role unrestricted

Keep B as in [TORUS](TORUS.md), including optional signs. A now returns $v_A$ arbitrary bits. Assume that each B request has a public class $c$ in a finite set $\mathcal C$. On every possible path for that request the exponent divides a fixed integer $M_c\ge1$, the same for the whole class. There need not be such an integer of modest size *across* classes. Allocate the B tree a path budget $h$. Use the same $m$ with only the B sign budget, and set
$$
 L=\max(1,\lceil128\ln(2)v_A/g^2\rceil),\quad H=L(h+1),\quad
 R=H+\lceil\log_2(64/g)\rceil,\quad P=H .
$$
Then for **either original upload** $u$,
$$
  \frac{3g^2m}{8}
     \le
     \sum_{c\in\mathcal C} 2(1+8RM_c^2)
       \left(2HP+12H\, 2^{u/k}(P+k)^3\binom{P+k}k\right).            \tag{4}
$$

Indeed in [TORUS §3](TORUS.md), draw the prior tests conditional on both the A name **and the B class of the current test**, leaving the full distribution of tests within that class. Averaged over this initial pair of conditions the same conditional-information proof still works; the class came from the request, not from the database being probed. The prior list for A can now vary with class, which is legitimate only for a proof **separately for each class**. Sample the one virtual database and one set of prior tests and times per such pair of conditions. As before at least $3g^2m/8$ of target-summed original mass has a character witness in some class. A path used in a given class has exponent dividing $2M_c$, including the earlier target-bit measurements. For each class independently use the support deletion just proved. Some choice of restriction retains at least $1/[2(1+8RM_c^2)]$ of its witness mass. Apply the proof of (1) from (3) on, using the original common upper marginals in each class. This counts all $u$-bit names afresh per class; it does not assume giving the B class to A in the actual protocol preserves its privacy. Summing proves (4).

Hence for $g$ constant and $h,v_A$ polylogarithmic both uploads have the square-log-over-loglog lower bound whenever
$$
               (1+D)^2\sum_c M_c^2\le N^{1-\eta}
$$
for fixed $\eta>0$. If $v_A$ need not be polylogarithmic, the stated **total** lower bound still holds for polylogarithmic $h$, by separating $v_A\ge\log^2 N$. Examples at $D=0$ are an exponent dividing a common $M\le N^{1/2-\eta}$ for all B tests, or a B modulus that is an **arbitrary function of the name** of size at most $N^{1/3-\eta}$, by using one class per modulus. The latter may vary even among different large primes. With subpolynomial $h,v_A$, the same fixed exponent gaps give a superlogarithmic bound. These claims do not require the actual B output to be a linear sketch transmitted uncoded.

### Where the order hypothesis stops being free

Let a single integer observation modulo $2t$ be
$$
                      t x_1+\sum_{j=2}^N x_j .
$$
For $t\ge4\sqrt N$ one can centre the sum by its mean and choose whichever of the two possible centres modulo $2t$ is closer. The uniform-input error is at most $(N-1)/t^2$ by Chebyshev. Every character that distinguishes the target uses an odd multiplier. On all other positions its phase is nonzero, of distance at least $1/(2t)$, and the multiplier one attains this simultaneously. Thus the $RM^2$ support argument cannot simply ignore a square-root-sized modulus. This is one observation, not a private protocol or a barrier to rewriting it. At the other end, even a low-communication full protocol may realize approximate phase recovery with the **wrong** leading residues at every seed, by [the sparse-residue counterexample with dense initial forms](TORUS.md). Both observations help separate the target problem from the scope of (1) and (4).
