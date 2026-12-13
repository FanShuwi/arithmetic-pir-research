# What must remain shared, even after learning from the database?

The previous comparison test required few intervals per section. Here a section may oscillate arbitrarily. This test uses the **number of row patterns in collections of tests**. The two encoders remain arbitrary and the query graph need not be a matching. There is a communication bound and a different conclusion about honest executions. Even if the two answers have a great many bits, low pattern growth forces a large *residual* concentration of their joint law on the same database relative to their two separate laws.

## 1. Setup and result

Use the ordinary simultaneous PIR model of [READINGS §1](READINGS.md), with average bit error $\epsilon$ and pairwise full-view TVs $\zeta_A,\zeta_B$ on every word. Put $g=1-2\epsilon-\zeta_A-\zeta_B>0$. Write $U_s,V_s$ for upload and download bit widths, $C$ for their sum and $H=\max V_s$, $h=\min V_s$, $u=\min U_s$. Take the database $X$ uniform in $\{0,1\}^N$, target $i$ uniform, independent client tape and requests $a,b$. Start with deterministic servers. One may condition on joint server tapes independent of the word and client throughout, averaging costs and gain. The query laws then do not change. All results requiring a structural assumption must satisfy it on those tapes. Use only private client randomness independent of the servers.

For each A site $a$ take one matrix of signs. Rows are answer letters $\alpha$ at this name. Columns are **all** contexts consisting of target $i$, opposite name $b$, opposite letter $\beta$ and client tape giving these names. The entry is the returned sign. Form the corresponding matrix at each B name. Use the same table on each tape in the two orientations. One may complete impossible pairs at will. Suppose that at each site restriction to any $t\ge1$ columns yields at most $D t^r$ distinct rows, $D,r\ge1$ fixed. This is a hypothesis across the whole menu at one name. In particular a sign representation of dimension three with a single point for each local letter and arbitrary homogeneous tests has $r=2$. In the strict sign convention the number of cells of $t$ central planes in three dimensions is at most $2+t(t-1)$ by inserting them successively. Allowing a fixed tie rule adds only $O(t^2)$ lower dimensional faces.

Take any analytical record $Z$ from $X$ alone by a randomized channel independent of the execution given $X$, with $b_0=I(X;Z)$ **nats**. In the random-server version append the joint tapes to $Z$ and price only the information about $X$. For fixed $a,b,z$ use the two individual answer laws $P_a,Q_b$ and their same-word joint law $T_{ab}$, all conditional on $Z=z$. The word law is unchanged by receiving these requests after conditioning on $z$. On an **unthinned honest execution** let
$$
                    L=\frac{T_{ab}(\alpha,\beta)}{P_a(\alpha)Q_b(\beta)}.
$$
The following condition holds for every such record and every $0<\eta,\gamma<1$, $T\ge1$. Write $\Lambda=(N+1)2^{\min_s(U_s+V_s)}$, $J_\eta=\ln(2\Lambda/\eta)+1+2(b_0+1/\mathrm e)/\eta$, and
$$
        \Phi_r(t)=
         \begin{cases}
          t^{r-1}&r>1,\\
          (1+\ln t)^2&r=1.
         \end{cases}
$$
There is a constant $c_{D,r}$ such that
$$
 N\eta^2>c_{D,r}\Phi_r(T/\gamma)\,J_\eta
 \quad\Longrightarrow\quad
     \boxed{\Pr[L>T]\ \ge\ (g-8\gamma-\eta)/2.}                    \tag{1}
$$

For example, for $r>1$, $g$ bounded below and $C+1+b_0\le N^{\alpha_0+o(1)}$ for a fixed $0\le\alpha_0<1$, we have
$$
 \Pr\!\left[L>N^{(1-\alpha_0)/(r-1)-o(1)}\right]\ge g/2-o(1),\qquad
 I(A;B\mid i,a,b,Z)
 \ge \left(\frac{g(1-\alpha_0)}{2(r-1)}-o(1)\right)\log_2 N
                 \quad\text{bits}.                                \tag{2}
$$
Here $A,B$ denote the two **answers**, not the transcripts. Take $\eta=\gamma=1/\ln N$ and
$T=\gamma(N/(J_\eta\ln^3 N))^{1/(r-1)}$. For the information statement use $\mathbb E\log_2 L$, bounding its negative part by $1/(\mathrm e\ln 2)$ under the actual law by integrating against the product law. In particular a cheap common key or common copy appended to otherwise independent answers cannot by itself supply the dependence. The record may reveal the whole key.

If $r=1$ and $C=N^{o(1)}$, even the empty record makes (1) impossible, since $\Pr[L>T]\le 2^h/T$ by summing $T_{ab}^2/(P_aQ_b)$ over letters. A quantitative communication bound, also for $r>1$, is in §4.

## 2. A local packing and a weighted projection

Fix $z$ and thin the pair probabilities to $\nu_i(a,b)$ with marginals dominated by $p_a,q_b$ as in [READINGS (1)](READINGS.md). The thinning is independent of the database and need not use $z$. At $a$ give columns weight
$$
 \frac{\nu_i(a,b)}{Np_a}\,Q_b(\beta)
   \Pr[\text{client tape}\mid i,a,b].
$$
Sum over the opposite letters, targets, names and tapes. The mass is at most one. The distance between two rows is the weight of disagreements. The same definition at $b$ uses $P_a$. Zero masses can be dropped. All laws can be treated as finite, since even an infinite client tape induces only finitely many possible decision tables at the given widths.

For $0<\delta\le1$ there is a partition of the rows into at most $A_{D,r}\delta^{-r}$ clusters, each with a representative within distance $\delta$ of all its members. Here is the packing proof, following [Haussler's argument via Mustafa, Lemma 1.1](https://arxiv.org/pdf/1509.04020#page=1). Add a constant column for missing mass. A maximal $\delta$-separated family of $m$ rows has VC dimension at most $d=\max\{j\ge1:2^j\le D j^r\}$, taking $d=1$ if necessary. Draw $s=\lceil4d/\delta\rceil$ columns independently, and give each observed trace a weight equal to its multiplicity among the $m$ rows. Sum the smaller endpoint weight over edges between traces differing at one coordinate. This is at most $dm$. Indeed any family of traces of VC dimension at most $d$ has at most $d$ times its cardinality in such edges. Split by the last coordinate. The union on the earlier coordinates has dimension at most $d$, the intersection at most $d-1$, and the number of crossing edges equals the size of the intersection. Induct on length (dimension zero has no edges), then sum the unweighted estimate over integral levels of the weights.

Instead delete one drawn coordinate. Each resulting class of size $m'$ splits at the deleted coordinate into sizes $u,v$. Its contribution has expectation at least $\mathbb E[uv]/m'\ge\delta(m'-1)/2$ by separation. Summing over the $s$ choices of coordinate gives $dm\ge s\delta(m-D(s-1)^r)/2$. Hence $m\le2D(4d/\delta)^r$. Assign every other row to a nearest representative.

Now take the local matrix $E_a$ in [READINGS (6)](READINGS.md) with answer probabilities conditional on $z$, averaging the scores over the tapes given $i,a,b$. Write $\Pi_a$ for orthogonal projection onto the span of the vectors $(\sqrt{P_a(\alpha)}\,1_{\alpha\in C})_\alpha$ over these clusters $C$. Using the representative row on its cluster before averaging over the tapes costs at most $4\delta$ in **squared** weighted error. Jensen and best approximation give
$$
   \|(1-\Pi_a)E_a\|_F^2\le4\delta,\qquad
   \operatorname{rank}\Pi_a\le A_{D,r}\delta^{-r}.                 \tag{3}
$$
Here $\|\cdot\|_F$ is the Frobenius norm. The same holds at each B name.

Take such projections $\Pi_{a,j}$ at scales $\delta_j=2^{-j}$. They need not be nested. The trace norm at scale $j$ obeys
$$
             \|\Pi_{a,j} E_a\|_*^2\le c'_{D,r}\Phi_r(2^j).          \tag{4}
$$
Indeed, telescope from $\Pi_{a,0}E_a$ to $\Pi_{a,j}E_a$. At step $l$ the difference has rank at most $2A_{D,r}2^{rl}$ and Frobenius norm at most $2(1+\sqrt2)2^{-l/2}$ by (3). Its trace norm is at most the product of the square root of the rank and the Frobenius norm. Sum the geometric series for $r>1$, or $j+1$ bounded terms for $r=1$. This step replaces $r$ by $r-1$ in the power. Using the size of a single net as a rank bound loses it.

## 3. One test, two approximations, one real execution

At **both** ends take $j=\lceil\log_2(T/\gamma)\rceil$. Replace the decoder score on each pair of clusters by its conditional mean using $P_a\times Q_b$ on that rectangle, with the original conditional tape law. This is an analytical approximation dependent on $z$. It need not be implemented by the real client. The new local matrix is
$$
              \Pi_{a,j}\,E_a\,\left(\bigoplus_{i,b}\Pi_{b,j}\right)
$$
at A, with the roles exchanged at B. The right projection is a contraction. This is why the two bounds (4) apply **on the same completed table**. Averaged over sites and edges, the absolute change in score under the product measures is at most $8\delta_j$. In one direction, two letters in a common cluster have distance at most $2\delta_j$, so a signed score changes by at most $4\delta_j$ in mean. For two directions use the triangle inequality and contraction of conditional expectation in product $L^1$. Resampling a letter from its cluster preserves its marginal. These arguments use the full family of tests including any tape averaging.

On actual edges where $L\le T$ the error now costs at most $8T\delta_j$. Where $L>T$ bound the signed error by two and bound the retained event probability by its original, unthinned probability. Thus the new signed gain is at least $g-8\gamma-2\Pr[L>T]$. For each fixed $z$ the two trace norms of the crossed matrices are bounded by (4) and [READINGS (7)](READINGS.md). The latter proof uses normalized indicators of answer letters under the conditionally weighted word law, precisely as in [SCRIPT §2](SCRIPT.md). The rank bound $\Lambda$ still holds since the score is a function of the two local answers at fixed names and $z$. The diagonal scores have modulus at most one. If the new gain is at least $\eta$, [SCRIPT (2)](SCRIPT.md) contradicts the strict left-hand inequality of (1), for a sufficiently large constant. This proves (1). There is no hypothesis that $X$ is uniform after learning the record.

## 4. Communication and an execution-level check

Apply (4) now at $j=\lceil V_s/r\rceil$ at each site of role $s$ with **no** conditioning or completion changes. For the original matrix, add back the residual with trace norm at most $2\sqrt{2^{V_s}2^{-j}}$. Thus for constant $g$, with constants depending only on $D,r,g$,
$$
       \frac{N}{\ln(2N)+C}\ \lesssim\
       \begin{cases}
          2^{(1-1/r)H}&r>1,\\
          (H+1)^2&r=1 .
       \end{cases}                                                \tag{5}
$$
This uses only [READINGS (4) and (7)](READINGS.md). For random answers the no-record conclusion follows by fixing both server tapes for mean success. In particular the linear shatter bound forces $C=\Omega(N^{1/3})$, without ordering the tests. It is only a sufficient test for a lower bound.

For $r>1$, set $\theta=1-1/r$. [Welzl's order theorem, Alon–Moran–Yehudayoff Lemma 19](https://proceedings.mlr.press/v49/alon16.pdf#page=24) and [ORDINAL §1](ORDINAL.md) give at the shorter reply side a factorization of price $s=O_{D,r}((h+1)^2 2^{\theta h})$ in [UNSAMPLED (5)](UNSAMPLED.md). Indeed one order works for every column, with $O_{D,r}(2^{\theta h})$ changes. Set $n=\log_2 N$. If $C=O(n)$ then [UNSAMPLED (6)](UNSAMPLED.md) and (5) yield
$$
 u\ge2n-O(\log n),\qquad
 u+2\theta h\ge3n-O(\log n),\qquad
 H\ge n/\theta-O(\log n).                                          \tag{6}
$$
For a common three-dimensional strict sign representation on each side, $\theta=1/2$. Thus $2u+h+H\ge7n-O(\log n)$, and if both replies are of equal width this becomes $8n-O(\log n)$. These last total cost bounds hold without the assumption $C=O(n)$ by first separating $C>8n$. They apply to fixed message widths. In particular a three-dimensional sign representation **at each site** has a communication consequence even though it need not have a cheap exact inner-product factorization. This involves a restriction on all contexts of a site, not a sign-rank restriction on one two-letter table at a time.

There is also a joint constraint that does not follow just by adding independent expectations. Take deterministic servers for simplicity. At an actual pair let $s_A=-\log_2 P_a(\alpha)$, $s_B=-\log_2 Q_b(\beta)$. In [PREDICT (2)–(3)](../pir-galactic-boolean-round/PREDICT.md) predict the opposite name by its true conditional law given this name and $i$, and its answer by the posterior given these two names, $Z$ and this answer. Then the log likelihood ratio of that test equals
$$
           s_A+s_B-2\log_2 L
              =-\log_2\big(\Pr[\beta\mid\alpha]\Pr[\alpha\mid\beta]\big) .  \tag{7}
$$
Both conditionals on the right include the fixed pair and record. Indeed, in the numerator of the prediction test, knowing the database determines the answer after choosing the opposite name, and the two name probabilities cancel. Thus if $\epsilon,\zeta_A,\zeta_B=o(1)$ and $C+1+b_0\le N^{\alpha_0+o(1)}$, (7) is at least $(1-\alpha_0-o(1))\log_2 N$ with probability $1-o(1)$ by that tail bound. Intersect with (2). For $r>1$ on at least $1/2-o(1)$ of **the same honest executions**,
$$
 \begin{split}
 \log_2 L&\ge ((1-\alpha_0)/(r-1)-o(1))\log_2 N,\\
 s_A+s_B&\ge ((1-\alpha_0)(1+2/(r-1))-o(1))\log_2 N .
 \end{split}                                                       \tag{8}
$$
Each individual surprise is at least $\log_2 L$ as well. For example, at $r=2$ with $C=N^{o(1)}$ even after revealing any $N^{o(1)}$ bits of information the two answers must on that fraction share a likelihood factor of at least $N^{1-o(1)}$ while their **private** combined uncertainty is still at least $(1-o(1))\log_2 N$. Since $s_s>V_s+t$ has probability at most $2^{-t}$, these are constraints on actual widths. No independence is assumed between the two events.

For binary linear answers on a uniform word, $L=2^{\dim(U_a\cap V_b)}$ on every possible pair of letters, for the two answer row spaces. This follows by counting fibres of the two maps and their stack. If $Z$ reveals fixed linear checks, take the intersection of the images of the two row spaces in the quotient by the checks. In particular a proof that the two answers are typically independent even after re-encoding would rule out bounded shatter growth on **both** sides at short communication. An argument just for one choice of two answer tables does not rule out other encodings on the same graph.

## 5. Scope

The passage from independent letters to actual pairs in (1) and the reverse prediction constraint (7) are different steps. A public key shared by all answers can make the unconditional dependence enormous without helping the protocol at all. Condition it away in (1). Conversely a short PIR may use a library of functions growing exponentially in the number of sampled tests, even if a single pair of names needs only parity decoding. None of (1), (5) or (8) turns the shatter hypothesis into a consequence of short upload. [The exact calibration](shatter.log) checks these distinctions and the double projections.

## 6. Selecting truthful edges and lifting the restriction to growing answer spaces

One can localize the likelihood test further. Assume for this paragraph $\epsilon+\zeta_A+\zeta_B=o(1)$, and $r>1$ and the asymptotic regime of (2). Fix a sequence
$$
        T=\frac{(N/(\ln(2N)+C+b_0))^{1/(r-1)}}{(\ln N)^{1+5/(r-1)}}.
$$
Then in fact
$$
 \mathbb E_{i,a,b,Z}
 \left(1-2\Pr[L>T\mid i,a,b,Z]\right)_+=o(1).                    \tag{9}
$$
Include the server tapes in $Z$ if necessary. Keep only the target, request and advice triples for which the inner difference is positive. At each $z$ this only thins the measure and all conditional trace bounds remain valid. It does not select using the actual word within a conditional slice. The unnormalized mass retained minus twice its bad-event mass is the left side up to the marginal trimming loss. Diagonal gain differs from that mass lower bound by at most another $2\epsilon+8/\ln N$ after the approximation. With $\eta=\gamma=1/\ln N$ the left-hand condition of (1) holds, so any constant surviving gain is impossible. This proves (9). The use of the same dominating $p,q$ at every $z$ suffices.

In the binary linear example with a fixed linear record of $N^{o(1)}$ bits and communication $N^{o(1)}$, the inner probability is **zero or one**, because the conditional joint law is uniform on an affine space with constant likelihood ratio on its support. Therefore on $1-o(1)$ of actual request pairs the quotient intersections have dimension at least
$$
                          (1/(r-1)-o(1))\log_2 N .
$$
Furthermore (7) is exactly the sum of the two dimensions exclusive of that intersection, so those dimensions together are at least $(1-o(1))\log_2 N$ on the very same $1-o(1)$ fraction. Both statements apply for each prechosen record, not necessarily for all records on one common good set of edges. In fact (9) only needs that the likelihood depends on the edge and record alone for this last step from half to almost all. The linearity example is a corollary, not a hypothesis in (9).

An even cheaper test is available when a local collection has many combinatorial patterns on hypothetical columns but few distinguishable rows for its **own marginal** test distribution. Let $m_{s,z}(j)$ be an upper bound over the sites of one role on the number of radius $2^{-j}$ balls needed for the distributions in §2, allowing centers among the rows. In this form no shatter assumption is required. At a finite scale $J$, substitute
$$
 R_{s,z}\ \le\ c\sum_{j=0}^J\sqrt{2^{-j}m_{s,z}(j)}
$$
in the compressed test, using nondecreasing bounds and an absolute $c$. This is the same telescoping proof. Row and column partitions may be chosen independently, since their action on the same matrix still commutes. For the full trace add back $2\sqrt{2^{V_s-J}}$. This criterion depends on the weighted decision tables. Counting only comparisons or measured bits on an individual edge gives no such upper bound.
