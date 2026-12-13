
# Deleting many conditional threshold tests from one answer

The comparison is [Ragavan v2 Remark 11.10](https://hexagonmath.org/pdf/2612.01006v2#page=121), [the posterior extraction](../pir-galactic-boolean-round/POSTERIOR.md) and [the one-sided odd-field measurement bound](../pir-galactic-boolean-round/ONEQUAD.md). The new step is a **shared choice of a subdatabase** on which whole lists of sign tests, selected after seeing the results of other measurements, can be discarded. There is no union bound over the selection. The conclusion is a lower bound and, for a class allowing growing alphabets, a reduction to simultaneous linear PIR on a polynomially smaller database. The original two servers do not have to use linear reconstruction.

## 1. Model and consequences

Let $X\in\{0,1\}^N$, with one desired bit. Assume simultaneous queries and two noncolluding replicated servers. Use fixed lengths $(u_A,u_B,v_A,v_B)$ in bits, with all names and randomness finite. There is no database-related advice to the user. Computation and local preprocessing can be unbounded. Private coins of the servers can be correlated with each other but are independent of the user and the database. Assume worst-database, worst-index bit error $\epsilon$ and worst-pair TV at the two servers $\zeta_A,\zeta_B$ on their full views at a fixed database. It suffices to have these error bounds on a uniform independent database and target, and TV from each query law to one target-independent law averaged over targets. Write
$$
        g=1-2\epsilon-\zeta_A-\zeta_B>0 .
$$
The client decoder is arbitrary. A has **no restriction on its answer**. At B, for each request and server tape:

1. Read at most $r$ linear measurements of the database bits over a common prime field $\mathbb F_p$, choosing each from the outcomes of the preceding ones. Each measurement can use the entire database. More generally, use any partition whose cells are defined by at most $r$ simultaneous affine equalities, with equations chosen separately for each cell. They need not arise from a tree.
2. Depending on this cell, read any list of signs of real polynomials on the bits, with sum of degrees at most $D$. Take the sign at zero to be $+1$, or use a sufficiently small perturbation on the finite cube. Terms, coefficients and even which positions are used can depend on every preceding measurement.
3. The actual $v_B$ bits may be **any joint function** of the cell and signs. The parameters $r,D$ count available tests, not necessarily transmitted bits. There is no restriction on the size of their truth tables. The second stage is a list. A branching sign computation also works if its entire relevant list of tests fits that budget.

Take
$$
 q=\max(1,\lceil(64D/g)^2\rceil),\qquad m=\lfloor N/q\rfloor ,
$$
and assume $q\le N$. The following conclusions hold for fixed $g>0$.

* With $r=0$ one necessarily has $v_A=\Omega_g(m)$. In particular if each actual B bit is one sign of degree at most $d\ge1$, then $v_A(1+dv_B)^2=\Omega_g(N)$. If both sides are such signs, the simpler flip test at the end gives a stronger result.
* Let $r>0$. Put $H=1+(r+1)(1+v_A)$ and $W=p^2 H^2\log(2p)$. When $\log(2+W)\le c_g\log m$ for a sufficiently small constant $c_g$, **both uploads**, separately, satisfy
$$
                 \min(u_A,u_B)
       \ge\Omega_g\left(\frac{\log^2 m}{\log(2+W/\log m)}\right).       \tag{1}
$$
  For binary affine measurements one can take $W=H$. For arbitrary partitions beyond measurement trees at odd primes use $W=p^3 H^2$ instead. More generally low *surprisal* of a cell on the chosen block can substitute for its number of defining equations in one step of the proof.
* Thus $D\le N^{1/2-\alpha}$ for any fixed $\alpha>0$, $r,p$ polylogarithmic, and arbitrary answers at A imply total bit communication $\Omega_{g,\alpha}(\log^2 N/\log\log N)$, by separating $v_A\ge\log^2N$ first. With $r,p=N^{o(1)}$ the bound is superlogarithmic. If $p,r$ and the original total communication are all $2^{o((\log\log N)^2)}$, one obtains simultaneous linear PIR over $\mathbb F_p$ with $\log C=o((\log\log N')^2)$ on $N'=\Omega_g(m)$ bits, perfect privacy and error at most $(N')^{-s}$ for any fixed $s>0$. In a family with the stated gap $\alpha$, padding gives this asymptotic conclusion at every size. This is a conditional reduction, **not** an upper bound of that order.

The threshold budget can be polynomial in $N$ even for the reduction to a short linear scheme. A parity or a wildly oscillating function of many parities may occur as the conditioning measurement or as postprocessing. A cost for all $p^r$ possible trees, or even a bound requiring all their tests together to have degree sum $D$, would give a different statement. Even for one preselected list of signs, a low real threshold degree does not in general imply exact low polynomial degree over a field.

## 2. Conditional resampling inside disjoint blocks

Fix *any* disjoint blocks $J_1,\ldots,J_q$ of $m$ bits each, ignoring surplus positions. The public block in the reduction will be a single one of these. For a local B name, tape and its actual cell $C$, independently resample the bits in $J_j$ uniformly conditional on $C$ and the unchanged outside bits. Call the resulting input $X^{(j)}$. If $X$ is uniform then for the B answer $Y$,
$$
       \frac1q\sum_{j=1}^q\Pr[Y(X^{(j)})\ne Y(X)]
                       \le 8D/\sqrt q .                              \tag{2}
$$

Here is the key conditioning argument. Given $C$ and the $X$ outside the union, also condition on the separate contributions of **every block** to the equations of $C$. These contributions are not extra messages. They define a Cartesian product of sets of binary blocks, and the conditional law on that product is uniform. Given all other bits and $C$, the admissible replacements in a single block are exactly its factor of this product. Thus the experiment can equivalently take two independent versions of each block from the corresponding factor, a fair switch for each pair, and then reverse switch $j$ to get $X^{(j)}$. All switch combinations stay in $C$. There is no need for the factors to be vector spaces. This also works for cells which are fibres of sums in a finite abelian group, even if the group and functions vary between the cells, provided a sum of contributions over the given blocks plus the fixed outside term defines each cell.

Given these versions, each physical bit is an affine real function of **one** switch, so every tested polynomial still has degree at most its original degree on the switch cube after multilinearization. By [OpenAI, Average sensitivity of polynomial threshold functions, Theorem 1](https://github.com/openai/math/blob/main/preprints/Average-Sensitivity-of-Polynomial-Threshold-Functions-September-25-2026/main.pdf), a sign of degree $d$ has total influence at most $8d\sqrt q$ on that cube. This includes $d>q$ by the trivial bound. Sum over the tests of this particular cell and average, proving (2). A prior bound on influence on the *unconditioned* original cube is not the step used here. The proof extends to any cellwise computation for which one can bound the total influence of changing the **whole symbol** under all these pair restrictions.

For a fixed block $J$, outside database $x$ and cell, take the most likely B reply under a uniform completion inside the block. Its conditional error is at most the collision disagreement in (2), since $\sum p_y^2\le\max_y p_y$. The resulting B response is a function of the cell alone, using that cell's equations restricted to $J$. A simply uses the original answer on the padded input. An arbitrary decoder may rely on every bit of the B reply. We discarded a response only by bounding disagreement of the **entire string**.

Choose fixed reference query laws. Trim each target's honest seeds by deleting the excess over the A reference and then over the B reference, proportionally inside each name. Marginals of retained mass are dominated by the original references; the total lost mass is at most $\zeta_A+\zeta_B$ on average. Give a correct result score $+1$, an error score $-1$, and a discarded seed zero. Before restricting we have score at least $g$. With surplus positions ignored, simply choose the omitted positions uniformly first so this average is unchanged. Now take a uniform block, a uniform target in it and a uniform outside string, and draw the server tapes independently of the client as in the original experiment. Conditional on the block partition, the **upper** bound on disagreement for a given block can use the same B reference for all its targets, because it is nonnegative and depends on B's name, its tape, the block and the database, not further on the target. By (2) the loss of signed score is at most $16D/\sqrt q\le g/4$.

There is a fixed block, outside string and fixed pair of server tapes with signed score at least $3g/4$. The tapes can be sampled once for all queries in the proof since only one pair is used at a time. Neither the change of answer nor this averaging forces a change in the two query distributions. In particular no conditional privacy on the retained seeds was asserted. One may discard any chosen exceptional branches, charging their original mass against the score. For $r=0$, the replacement B response is constant in the block. Even revealing the entire seed in the decoder, each target still requires its bit to be predicted from the A response. More explicitly, with $A_a$ denoting the response on a uniform restricted database $x$, the retained score is at most
$$
   \frac1m\sum_i\sum_a \pi_A(a)
     \mathbb E|\mathbb E[(-1)^{x_i}\mid A_a]|
          \le\sqrt{2\ln(2)\,v_A/m}.
$$
Use binary Pinsker, Jensen and $\sum_i I(x_i; A_a)\le H(A_a)$ by independence. This proves the first claim. The expression holds with $m$ real target positions indexed anew by $[m]$.

## 3. The equations of an adaptive cell suffice, even at odd primes

Here is a self-contained version of the needed extraction with a random starting database. One cannot just fix the parity outcomes or assume that a nonempty system of $r$ equations modulo an odd prime has binary density at least $p^{-r}$. For example over a prime greater than $m$ the zero sum of $m$ bits has density $2^{-m}$.

Let $a,b$ be the two names and $i$ the target. Normalize the surviving seeds on the block to a probability distribution, without a privacy claim. For one A name $a$, sample $L$ independent tests from this law conditional on $a$. Each test specifies a target, B name and decoder, independently of one uniform *virtual* database $x$ on the block. Put $M=A_a(x)$, $H_0$ empty. At step $t$ include in the history $H_t$ the new test $E_t$, B cell $C_t$ at $x$ and target bit $x_{i_t}$. For $t$ uniform on $[L]$, the chain rule gives
$$
  \mathbb E_t I(M;x_{i_t}\mid H_{t-1},E_t,C_t)\le v_A/L .
$$
The absolute change in the conditional mean of the target sign on learning $M$ is on average at most $\sqrt{2\ln(2)\,v_A/L}$ by Pinsker. Without $M$ the posterior is uniform on the binary solutions of a list of at most
$$
                      h=L(r+1)
$$
affine equations: the cells seen so far and all target bits strictly before the current step. The randomized choice of tests depends only on $a$. Given the complete marked history up to this point, it does not reweight different solutions. Write $d$ for minus the binary log of the density of this set inside the block. For a measurement tree its mean is at most $L(r\log_2 p+1)$. Indeed for fixed test names and decoder choices the branch variable determines a partition. For each B test there are at most $p^r$ leaves of a measurement tree. For an arbitrary partition into such cells, there can be more leaves on bit inputs; the needed bound in that case is addressed just below.

Choose $L=\max(1,\lceil128\ln(2)\,v_A/g^2\rceil)$. In the test experiment averaged also over $a$, the best prediction given the history and B cell **without** $M$ has mean absolute bias at least $3g/4-g/8$. This follows since adding $M$ permits the modified original decoder, and the use of a probability law rather than a subprobability only increases its positive average score. Thus on at least $3g/8$ of this law the bias is at least $g/4$. By Markov, after additionally requiring $d\le d_0$ with $d_0$ at least $8/g$ times an upper bound on the mean, at least $g/4$ of this law remains. In the binary case no density test is needed.

**Cell count for a general partition.** Over $\mathbb F_2$ a nonempty cell has density at least $2^{-r}$. For odd $p$ the claim $|\{\text{nonempty cells}\}|\le p^r$ is unnecessary and is not used for a general partition. Over $\mathbb F_p$ form the product of the equality indicators $1-\ell(x)^{p-1}$, including affine shifts, for the whole system defining the posterior. Its restriction to bits is a nonzero polynomial of degree at most $h(p-1)$. Such a polynomial is supported on at least a fraction $2^{-h(p-1)}$ of the cube, by conditioning outside a top monomial. Thus $d\le h(p-1)$ deterministically. One cannot use the tree's leaf count here: each singleton in a cube of $p-1$ bits can be defined by the one affine equation that its Hamming distance to the specified point is zero modulo $p$. This gives $2^{p-1}$ disjoint cells.

**Sparse row.** For $p=2$ the nonzero bias already puts $e_{i_t}$ in the span of the current equation list. Otherwise that coordinate is balanced on the nonempty affine posterior. For odd $p$ write the current equations as $Mx=c$ with at most $h$ rows. Normalized character expansion of their joint indicator has coefficient sum in absolute values at most one. Since its correlation with $(-1)^{x_{i_t}}$ has absolute value at least $2^{-d_0}g/4$, there is a $z$ in the row span over $\mathbb F_p$ with
$$
  2^{-d_0}g/4\ \le\
  \left|\mathbb E_x(-1)^{x_{i_t}}\exp(2\pi\mathrm i z\cdot x/p)\right|.
$$
This expectation is over the *whole* uniform binary cube. The target entry is nonzero, while each other nonzero position contributes a factor at most $\cos(\pi/p)\le\exp(-1/p^2)$. Hence one can take
$$
   |\operatorname{supp}z|\le S=
       1+\left\lceil p^2\big(d_0\ln 2+\ln(4/g)\big)\right\rceil .
$$
Use $S=1$ at $p=2$.

At each A name make the preceding history **without the current test** into a public list of at most $(L-1)(r+1)$ rows. At each B name use the rows of its cell at the **same** virtual $x$, at most $r$. More explicitly, sample $x$ once, sample the stopping times and previous tests independently for each A name, and form both tables. Then select a fresh real test from the normalized trimmed law. Given its A name and $x$, its joint distribution with the public choices on that name and the B cell used by this test is exactly the one in the proof. Scaled back to the original distribution, sparse row coverage has expectation at least $3g^2/16$. Fix a public realization retaining at least this much. Zero-mass names can have empty lists. The B cell used for a name is never chosen by its partner.

For completeness, take $p^e\ge m$, $e=\max(1,\lceil\log_p m\rceil)$. Form an $S$ by $m$ Vandermonde matrix over $\mathbb F_{p^e}$ on distinct points, with exponents $0$ to $S-1$. Expand its rows in prime-field coordinates. Replace each local row $R$ by all coordinatewise products $R\odot V$ with these expanded rows. Any at most $S$ columns of the expanded matrix are independent over $\mathbb F_p$ since a prime-field relation would hold before expansion. Thus a public vector in their row span makes $z$ into $e_i$ by pointwise multiplication: give it value $1/z_i$ at $i$ and zero on the other positions in the support. For a lower bound **one can avoid the factor $e$**. Instead use $S+2$ independent uniform prime-field multiplier rows, with rank failure probability at most $p^{-2}$ on any specified support by a union bound over linear relations. Fix one choice preserving at least three quarters of the mass, without requiring simultaneous success on every selected support. For $S=1$ simply use the all-ones row. Thus the final two linear widths are at most
$$
   R_A=\max(0,(L-1)(r+1))\,j,\qquad R_B=rj,\qquad
   j=\begin{cases}1&p=2,\\ S+2&p>2.\end{cases}
$$
Their maximum is $O_g(W)$, with the advertised distinction between partitions and trees. At least $\delta=9g^2/64$ of the original average mass now has an exact linear certificate, with marginals dominated by target-independent laws.

## 4. What this buys and how it is charged

[The polynomial argument, (5)](../pir-tensor-round/LOWER.md), following [Ragavan, Lemmas 11.3 and 11.6](https://hexagonmath.org/pdf/2612.01006v2#page=117), applies directly to these certified edges. With $R=\max(1,R_A,R_B)$ and either upload $u$ it implies
$$
 \log_2(\delta m)\le u/k+\log_2\binom{R+k}{k}+7\log_2(R+k),
                 \qquad k\ge1.
$$
Indeed the vanishing polynomial is chosen on all names on the selected side, and each retained edge contributes one derivative transition. Use the dominating marginal for its mass. Taking $k$ a sufficiently small constant times $\log_2 m/\log_2(2+R/\log_2 m)$ rounded down (and the constant in the size condition sufficiently small) gives (1), since $\log_2\binom{R+k}{k}\le k\log_2(e(1+R/k))$.

For the reduction keep the targets with at least $\delta/2$ trimmed certified mass. There are at least $\delta m/2$ of them. Pad the other block positions by zeros and retain their original labels in the coefficient tables. At each kept target fill the two unused marginal deficits, of the **same** mass, by their normalized product times this mass. The client marks these extra seeds as dummy. It now sends the two original-length names at target-independent marginals. The server replies are fixed linear functions on the new database. The user checks the mark and the two row spans. Any certified decode is exact in $\mathbb F_p$, and all input bits embed distinctly. A single repetition has costs
$$
       (u_A,\ u_B,\ R_A\lceil\log_2 p\rceil,\ R_B\lceil\log_2 p\rceil)
$$
in bits. For $s>0$ take $\lceil(2s/\delta)\ln N'\rceil$ independent parallel repetitions (at least one), charging all four costs every time. Each full server view at a fixed database has TV zero. Failure is an erasure of probability at most $(N')^{-s}$ for every database and every kept target. It is not zero error. For an all-size family with $m=\Omega_g(N^{2\alpha})$, starting on a sufficiently large polynomial power of the intended size allows zero padding, and $\log\log N$ differs by at most a constant from the new scale. The reduction preserves a putative strict order improvement at this scale, not the leading coefficient.

All choices in this reduction can be nonuniform. With finite rational data one can enumerate blocks, outside tables, branches, equations, decoder outcomes, histories and virtual inputs. Even varying the outside database may cost $2^N$ trials. A full answer table over the original database is *not* distributed to the user. The public per-name coefficient tables may be exponential in original uploads, with at most $2^{u_s}R_s m$ field entries per role, plus the query laws and decoding information. A server can compute its new inner products in $O(R_s m)$ field operations per repetition. Decoding uses finite-field elimination and sampling uses only public laws. Exact rational sampling can use rejection with finite expected time and no communication tail. This is an information-theoretic reduction without a claim of efficient uniform compilation.

## 5. Where nonlinearity still matters

* If both roles only send signs of real polynomials (or postprocess lists), let their total degrees be $D_A,D_B$. Compare a random database and the same database with the requested bit flipped, using the same tapes. The success assumptions require some answer change with probability at least $1-2\epsilon$. A union bound under the reference marginals, using Theorem 1 again, gives $8(D_A+D_B)/\sqrt N\ge g$. This argument by itself fails even with just one parity of all database bits, and does not prove (1).
* The two types of bit operations in §1 have an order. A binary search using $O(\log N)$ **adaptive** linear thresholds recovers Hamming weight and therefore parity. Summing only the degrees along its realized threshold path in (2) would give a false bound even with no affine cells. Postprocessing a fixed nonlinear list after adaptive parity selection does not have this problem.
* Simultaneity matters in the estimate on the B request. An A answer could reveal a threshold centered on the actual database, so fixing the B name may heavily reweight that database. This proof does not condition on such an adaptive request.
* The sign-test step and the affine-cell step have separate costs. For example on a cube of odd size $t$ a monochromatic affine subspace for majority has dimension at most $\lfloor t/2\rfloor$. A dimension-$j$ affine subspace projects bijectively onto some $j$ independent coordinates. Setting all those coordinates to zero or all to one proves the assertion. A positive sum of indicators supported on a single sign fibre therefore needs high codimension even for a single degree-one threshold. Multiple independent majorities also need not be nearly determined in entropy by fixed short parity lists. On an odd $t$-bit block the mean square of the conditional sign prediction from $r$ parity tests is the Fourier weight in their span. At any level $1\le j\le t-1$, choose systematic coordinates for the span. At most $\sum_{l\le j}\binom rl$ vectors have weight $j$, by injection onto these coordinates, and the analogous bound with $t-j$ holds by counting zeros there. For $j\le r$ their fraction of the level is at most $(j+1)(er/t)^j$ for $r\le t/4$ using the usual binomial upper bound for the sum, and likewise near $t$. For $r<j<t-r$ use $2^r/\binom t{r+1}$. The top coefficient in absolute value is $\binom{t-1}{(t-1)/2}/2^{t-1}=O(t^{-1/2})$ by the alternating binomial sum. By symmetry within each level and balance, the total predicted squared bias is $o(1)$ at $r=\operatorname{polylog}(t)$. For **two** disjoint equal blocks, condition on all bits in the other block for each conditional entropy in the chain rule. Thus the pair retains $2-o(1)$ bits after any such parity sketch, beyond the $1-\gamma$ premise of Remark 11.10. A finite check of the squared-bias identity is included in [the checks](thresholds_check.py).
* The argument imposes no degree restriction on A and no restriction on how its bits and B's actual bits are decoded. It does impose structure on the availability of information at B. It does not prove that every bit PIR admits such an implementation or that the $o((\log\log N)^2)$ target is impossible.
