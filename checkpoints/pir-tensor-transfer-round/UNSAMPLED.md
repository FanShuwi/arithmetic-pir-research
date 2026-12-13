# Asymmetric bit PIR via an unsampled server

Let $X$ be a uniform $N$-bit database, and let $i$ be an independent uniform target. Two servers holding the entire same database receive their queries simultaneously. They do not communicate. The client has no database-dependent setup and its tape is independent of all server randomness. We count classical bits. Local computation and storage may be arbitrary. Queries can be nonuniform and correlated. Both replies and the decoder can be nonlinear.

Write $U_A,U_B$ for the two query lengths and $V_A,V_B$ for the two reply lengths, initially fixed, all potentially different. Put $C=U_A+U_B+V_A+V_B$, $L=N/(1+C)$, $u=\min(U_A,U_B)$ and $h=\min(V_A,V_B)$. For fixed $g>0$ assume
$$
            1-2\epsilon-\zeta_A-\zeta_B\ge g,                         \tag{1}
$$
where $\epsilon$ is average bit error, and each $\zeta$ bounds pairwise TV of the complete view of that server between targets at every fixed database. All logarithms here are binary.

**Claim.** In addition to $u\ge 2\log L-O_g(1)$ and $\max(V_A,V_B)\ge\log L-O_g(1)$, one has
$$
                 \boxed{u+2h\ge 3\log L-O_g(1).}                    \tag{2}
$$
Consequently
$$
  C\ge 5\log L+h+2(\log L-2h)_+-O_g(1)
   \ge \tfrac{11}{2}\log N-\tfrac{11}{2}\log\log N-O_g(1).          \tag{3}
$$
In the second inequality use $C\le 8\log N$ or finish immediately. If one answer has $o(\log N)$ bits the total is at least $(7-o(1))\log N$. Moreover, if also $C=N^{o(1)}$ then **both** requests need at least $(3-o(1))\log N$ bits. The general $(11/2-o(1))\log N$ statement survives variable-length messages charged by the maximum sum on a real execution.

This concerns **unequal** lengths. For common query and answer widths, [Lee, Theorems 4 and 8](https://opencryptology.org/2026/1959.pdf) give the leading constant six. The max alphabet test alone does not force a second answer near $\log N$. Here the smaller answer can grow. Neither a linear sketch of the database nor a bounded number of its measurements is assumed. This does not establish $\omega(\log N)$ in [Ragavan §12](https://hexagonmath.org/pdf/2612.01006v2#page=123). See [PRIOR](PRIOR.md) for the original statements being compared.

### Idea

When A answers a single bit, two uses of this same A query can give a constraint on a *pair* of target bits using the two B answers. With more possible A answers there need not be a single parity determined by any such pair. Instead store a random sample of B queries with their answers and use **all hypothetical A answer values** when crossing the sample with an independent one. A positive matrix on the target coordinates has a useful low-dimensional image. The estimate from the record need not converge in operator norm. One variance bound on a fixed but unknown witness vector, together with a separate bound on the sum of the squares of all entries, suffices. In particular the record never has to tell us the true answers to the A queries.

## 1. A weighted statement

Fix server tapes achieving at most the average bit error. This is allowed here since the client picks both queries before the replies, so **the query laws do not change at all**. It also allows correlated server randomness independent of the database and client. Any local randomized preprocessing can use tapes independent before applying it to the database. No such fixing is inferred for a dialogue with feedback.

Write $p,q$ for the two public query marginals averaged over indices. Thin each joint law to a submeasure $\nu_i$ whose A and B marginals are respectively bounded by $p$ and $q$. Remove excess marginal weights one side after the other. Total mass lost on average is at most $\zeta_A+\zeta_B$. The decoder sign given the query pair is a fixed public function of the two answers, averaged over the remaining client randomness conditional on the pair. The thinning only uses the pair and the index. For $x_i=(-1)^{X_i}$ one gets
$$
      \mathbb E_{X,i}\sum_{a,b}\nu_i(a,b)\, x_i\,
                          f_{iab}(\alpha_a(X),\beta_b(X))\ge g.      \tag{4}
$$
Here $a,b$ are query names, $\alpha_a,\beta_b$ their answers, and $|f_{iab}|\le1$ on the whole product alphabet. We now allow submeasures satisfying these marginal inequalities and replace $g$ on the right by $0<\delta\le1$. The laws $p,q$ may have mass outside the two name sets being used. Let $M$ be the **smaller** of their two active name counts. Allow unused names in the bounds and set $J\ge1$ to be an upper bound on the bits needed for a name and its answer together on either side, including any necessary delimiters.

Allow a general real factorization at A
$$
             f_{iab}(\alpha,\beta)=
                       \langle u_a(\alpha),v_{iab}(\beta)\rangle,
       \qquad \|u_a(\alpha)\|\le1,\quad \|v_{iab}(\beta)\|\le\sqrt{s}.   \tag{5}
$$
The map $u_a$ is fixed at the name, and $s\ge1$. No hypothesis on dimension is needed. For arbitrary answers of $h$ bits just use standard basis vectors and $s=2^h$. One can exchange the roles. The bound we prove for (4) with right side $\delta$ is
$$
              M\ \gtrsim\ \delta^{7} N^2/J^2,\qquad
        \boxed{M s^2\ \gtrsim\ \delta^{15} N^3/J^3.}                \tag{6}
$$
All constants in (6) are absolute. No uniformity or matching assumption on the query pairs is made.

Trim names with $p_a<\delta/(8M_A)$ or $q_b<\delta/(8M_B)$, where $M_A,M_B$ are the respective name bounds. This loses at most $\delta/4$. Discard also every $i,a,b$ whose signed expectation over $X$ is less than $\delta/4$. This costs at most $\delta/4$ in (4). Keep the notation $\nu_i$ for the remainder. At each fixed $(a,b)$ there are now at most
$$
                       T=O(J/\delta^2)                               \tag{7}
$$
indices of positive weight. Indeed for each such $i$ the transcript of the two answers predicts the independent sign $x_i$ with correlation at least $\delta/4$. For a record of at most $m$ bits the sum of squared best prediction biases is at most $2\ln(2)m$. This follows by conditional entropy subadditivity and $1-h_2((1+z)/2)\ge z^2/(2\ln 2)$. One can use $m=2J$ with fixed encodings. The test in (7) is public, possibly inefficient. It uses no advice about the actual draw of $X$.

### A preliminary bound on the smaller name set

Sample $K$ independent A names from $p$ and $K$ independent B names from $q$, storing each name and actual answer. Missing names can use a dummy. For each $i$ average
$$
       \frac{\nu_i(a,b)}{p_a q_b} f_{iab}(\alpha_a,\beta_b)
$$
over all $K^2$ pairs. The mean is the sum in (4) without $x_i$. At fixed $X$ the variance is at most $8M/(\delta K^2)+2/K$. Indeed, the ratio is at most $8M/\delta$ by trimming and both marginals. The mean absolute value even after fixing either one of the two names is at most one. Terms with disjoint sample positions are independent, as in [DIALOGUE](DIALOGUE.md). Clip the result to $[-1,1]$, which cannot increase distance to the mean. With $K=\lfloor c\,\delta^2 N/J\rfloor$ for a sufficiently small absolute $c$, the record of $2KJ$ bits has average correlation less than $\delta/4$ by the preceding entropy bound. Hence the standard deviation bound must be at least $\delta/4$. If $\delta^4 N/J$ is larger than a sufficiently large constant, $2/K$ contributes less than $\delta^2/32$, proving the first part of (6). For smaller $\delta^4 N/J$, one must still justify the claimed dependence on $\delta$. We do so next.

For each fixed name $a$ and each $i$, the B marginal bound implies that the retained mass out of $a$ is charged to B names, but an even simpler bound suffices. Give a record of the A answers at **all** its active names and one random B name with its answer. Conditional on that B name, the entire contribution from the $a$'s for $i$, with weights $\nu_i(a,b)/q_b$, lies in $[-1,1]$. Its mean gives (4) after trimming. Swapping the sides if necessary gives $MJ+J\gtrsim\delta^2 N$. This implies $M\gtrsim\delta^7 N^2/J^2$ whenever $\delta^4 N/J=O(1)$. This also deals with rounding $K$ to zero.

## 2. The matrix and a witness that need not be known

For fixed $X$ let $x=(x_i)_i/\sqrt N$. For a sample $b\sim q$, define a matrix $F_b$ with columns indexed by $i$ and a vector block of rows for each $a$, by
$$
               (F_b)_{a,i}=
              \frac{\nu_i(a,b)}{q_b\sqrt{N p_a}}v_{iab}(\beta_b).
$$
Zero weights mean zero entries. The whole matrix is known from the **one** stored B name and reply. Let
$$
   F=\mathbb E_b F_b,\quad G=F^\top F,\quad
   u=\bigoplus_a\sqrt{p_a}\,u_a(\alpha_a),\quad t=F^\top u .
$$
By marginal domination, $\|F\|_F^2=\operatorname{tr}G\le s$. Since the readouts are bounded, $|t_i|\le1/\sqrt N$, and (4) after trimming gives $\mathbb E_X\langle x,t\rangle\ge\delta/2$. In particular $\|t\|\le1$. The unsampled answers appear in $u$.

For every $\tau>0$ there is a vector $v=v(X)$ with
$$
                  \|v\|\le1/(2\tau),\qquad
                  \|Gv-t\|\le\tau/2 .                              \tag{8}
$$
Take $v=(G+\tau^2 I)^{-1}F^\top u$. The singular values relevant to these two estimates are $\lambda/(\lambda^2+\tau^2)$ and $\tau^2\lambda/(\lambda^2+\tau^2)$ with $\lambda$ a singular value of $F$, and $\|u\|\le1$. The vector is independent of the B samples conditional on $X$.

## 3. A second moment from two samples of the same role

Take two independent lists of $K$ independent B names. Compute
$$
      \widehat G=\frac1{K^2}\sum_{b,c} F_b^\top F_c ,
$$
where the sum is over positions in the first and second lists respectively. It need not be symmetric. Put $H=8TM/\delta$. The estimates needed at fixed $X$ are
$$
\begin{split}
  \mathbb E\|(\widehat G-G)v\|^2&\le \Delta\,\|v\|^2
                         &&\text{for each fixed vector }v,\\
  \mathbb E\|\widehat G-G\|_F^2&\le N\Delta,\qquad
       \Delta=s^2\left(\frac2K+\frac{H}{NK^2}\right).              \tag{9}
\end{split}
$$
To see this, for a pair $(b,c)$ put
$$
     W_{ij}=\sum_a\frac{\nu_i(a,b)\nu_j(a,c)}{p_a q_b q_c}.
$$
The absolute entries of $F_b^\top F_c$ are at most $sW_{ij}/N$. The following are simultaneous facts about $W$:

1. The sum of each row and each column is at most $H$. For a fixed row $i$, use $\sum_j\nu_j(a,c)\le T\min(p_a,q_c)$ by (7), then $\min(p_a,q_c)/(p_a q_c)\le8M/\delta$ for retained entries. Finally $\sum_a\nu_i(a,b)\le q_b$. Transpose to bound a column.
2. The conditional expectation of each entry, fixing either $b$ or $c$, is at most one. For instance summing out $c$ uses $\sum_c\nu_j(a,c)\le p_a$.

For $D=F_b^\top F_c$, row Cauchy–Schwarz now gives
$$
 \mathbb E\|Dv\|^2
   \le (s/N)^2 H\sum_{ij}\mathbb E W_{ij}\,v_j^2
   \le (s^2 H/N)\|v\|^2 .
$$
Either conditional mean matrix has entries bounded by $s/N$, hence operator norm at most $s$. On expanding the variance of the two-list average acting on $v$, disjoint pairs have zero covariance. A shared sample charges at most $s^2\|v\|^2$ by conditional independence, and a fully repeated pair uses the preceding bound. This proves (9), with the second estimate following by summing over coordinate vectors. This argument uses neither an operator-norm concentration theorem nor independence of all $K^2$ summands.

## 4. A public subspace estimated from just B

It remains to prove the second bound of (6). Otherwise along a violating sequence
$$
                   M s^2=o(\delta^{15}N^3/J^3).
$$
By the first part of (6), $s^2=o(\delta^8 N/J)$, so $K=\lfloor c\delta^2 N/J\rfloor$ tends to infinity. For any fixed $c>0$, (7) and (9) imply $\Delta=o(\delta^6)$. Take $\tau=\delta/8$ and $\lambda_0=\delta^2/128$. By (8)–(9),
$$
           \mathbb E\|\widehat Gv-t\|\le\tau/2+
                     \sqrt{\Delta}/(2\tau)=\delta/16+o(\delta).
$$
Let $P$ project onto the **left** singular space of $\widehat G$ with singular values above $\lambda_0$. This $P$ is known from the two lists without $X$ or $v$. Then
$$
 \mathbb E\|(I-P)t\|\le\delta/16+o(\delta)+\lambda_0/(2\tau)
                         \le\delta/8
$$
for sufficiently large members of the sequence. Therefore $\mathbb E\|P x\|\ge3\delta/8$ by $\|t\|\le1$. But
$$
           \mathbb E\operatorname{rank}P
       \le \frac{2s}{\lambda_0}+\frac{4N\Delta}{\lambda_0^2}.        \tag{10}
$$
Indeed $G$ has at most $2s/\lambda_0$ eigenvalues above $\lambda_0/2$. Intersect the large **right** singular space of $\widehat G$ with the orthogonal complement of those eigenvectors. On the intersection $\|(\widehat G-G)z\|\ge\lambda_0\|z\|/2$. Sum over an orthonormal basis and use (9).

Thus the right side of (10) is $o(\delta^2 N)$, using $s=o(\delta^4\sqrt{N/J})$. For a fixed orthogonal projector $P_0$ of rank $r$,
$$
                \mathbb E_X\exp(N\|P_0 x\|^2/4)\le 2^{r/2}.
$$
Indeed, take a standard normal $Z$ in its range, insert $\mathbb E_Z\exp(\sqrt{N/2}\langle Z,x\rangle)$, use $\cosh z\le e^{z^2/2}$ over the independent signs, and integrate $\exp(\|Z\|^2/4)$. For a projector selected by any $R$-bit record, sum this exponential inequality divided by $2^{r/2}$ over all record values, and use Jensen:
$$
        \mathbb E\|P x\|^2\le
           \frac{4\ln2}{N}\left(R+\tfrac12\mathbb E\operatorname{rank}P\right).
$$
Here $R=2KJ\le2c\delta^2 N$, contradicting $\mathbb E\|Px\|\ge3\delta/8$ for small fixed $c$. This proves (6). The estimator need not produce $v$, a short description of $v$, or a useful bound for vectors selected *after* seeing the two lists.

## 5. Prices and limitations

With fixed widths take $J=1+C$, $\delta=g$, $M\le2^u$, $s=2^h$. This gives (2). For clarity about the larger answer, there is a direct check using [Lee's second-moment method](https://opencryptology.org/2026/1959.pdf). Use the state
$$
 2^{-1/2}\left(\sum_a\sqrt{p_a}|A,a,\alpha_a\rangle+
                  \sum_b\sqrt{q_b}|B,b,\beta_b\rangle\right).
$$
In the symmetric observable set the off-diagonal entry to
$\nu_i(a,b) f_{iab}(\alpha,\beta)/\sqrt{p_a q_b}$, zero elsewhere. Its mean is the desired signed readout before multiplying by $x_i$. By marginal domination each possible output label at $a$ contributes at most $p_a/2$ to the squared norm, and similarly at $b$. The second moment is at most $(2^{V_A}+2^{V_B})/2$. [DIALOGUE (16)](DIALOGUE.md) with log dimension at most $J+1$ gives
$$
           \delta^2 N\ \lesssim\ (1+J)\max(2^{V_A},2^{V_B}).
$$
One may use (4) before the auxiliary trimming. This combines with (6) to prove (3). The quantum state appears only in the proof of the max-answer estimate. The stronger relation of the **smaller** answer to the uploads is classical.

**Variable lengths.** Let $C$ be the worst sum on any execution. Count framing and length information, with no free silence or timing channel. It suffices that the four classical messages at any specified lengths have at most the corresponding binary alphabet sizes. After fixing tapes and thinning as in §1, break (4) into at most $(1+C)^4$ choices of lengths $(u_A,u_B,v_A,v_B)$ with sum at most $C$. Lengths of replies may depend on the database. For a tuple, keep only queries of the specified lengths. Map any wrong-length reply at that name to one extra outcome and set the score to zero if either is extra. Thus the public query masses need not be conditioned on the event of observing a particular reply length. One tuple has signed contribution $\delta\ge g/(1+C)^4$. Take $J=O(1+C)$, using one sentinel where necessary. The three bounds give for that tuple
$$
\begin{split}
   \min(u_A,u_B)&\ge 2\log N-O_g(\log(C+2)),\\
   \min(u_A,u_B)+2\min(v_A,v_B)&\ge 3\log N-O_g(\log(C+2)),\\
   \max(v_A,v_B)&\ge\log N-O_g(\log(C+2)).
\end{split}
$$
Therefore $C\ge(11/2)\log N-O_g(\log\log N)$. This conclusion does not add maxima attained on different runs.

**Why the dependence on the smaller alphabet?** In (9) an inner product of counterfactual decoder vectors can be of order $s$ even when the true answer is a single distinguished symbol. For example, change all but one coordinate of both vectors to the same common sign. Their dot product is at least $s-2$ regardless of agreement at the distinguished symbol. Nothing in that estimate yields an $O(s)$ bound on its **square**. This local obstruction is not an optimality theorem for (2). In particular another basis as in (5), or a different estimator, might save more.

The proof permits arbitrary database preprocessing, but no database-dependent client advice. In a dialogue it cannot freeze both server tapes and use a public table of query-pair probabilities. For two simultaneous requests it imposes no assumption about translations, masks, degree, answer linearity, or a database-independent choice of when an answer suffices for decoding.
