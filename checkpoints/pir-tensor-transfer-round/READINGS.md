# A trace test on the two *actual* collections of readings

The two servers can both change their encodings. The pair law need not be a matching, a translation, or random over graphs. In contrast to [a low-rank test](../pir-galactic-boolean-round/READOUT.md), a single nonzero readout table can have full rank, read every bit of both answers, and have exponentially many nonzero entries in a row. A useful case is an arbitrary collection of comparisons, with the choice of which scalar to compare on each side even allowed to depend on the opposite reply. See [ORDINAL](ORDINAL.md).

We prove two bounds. First assemble the **whole decoded function with the two input copies varied separately**. It has to be large in a particular pair of trace norms, even if some terms from different pairs cancel. Second, the norms have a useful upper bound by *local* norms at the servers. This allows a direct test on the single-role menus and recovers a bound without assembling the two-input function. No bound for arbitrary post-hoc lookup rules follows just from short message lengths.

## 1. Experiment and the two distinct input copies

Two classical servers have the same $N$-bit database. The client has no prior information about its contents, sends one simultaneous pair of requests using randomness independent of the database and server tapes, and uses both replies and its full tape. Let the fixed worst-case lengths be $U_A,U_B,V_A,V_B$ bits, $C=U_A+U_B+V_A+V_B$. Fixed end markers or the extra bit for a shorter binary string can be included. Server randomness, even shared independently of the user, can be fixed jointly at no worse than mean error. This leaves the laws of the requests unchanged. The theorem applies to the resulting deterministic reply functions $A_a(X),B_b(X)$ at names $a,b$. A hypothesis about possible readouts may for instance be imposed for every fixing. No computational or storage assumptions are made. Feedback is not modeled in the proof.

Let $x_i=(-1)^{X_i}$ and take $X,i$ uniform and independent. If mean bit error is $\epsilon$ and pairwise TV distances for the full view of each server at every fixed database are bounded by $\zeta_A,\zeta_B$, put
$$
                        g=1-2\epsilon-\zeta_A-\zeta_B>0 .
$$
Use the thinned measures $\nu_i(a,b)$ and dominating probabilities $p_a,q_b$ from [UNSAMPLED](UNSAMPLED.md). Namely, use the request marginals for a reference target and delete excess marginal masses from the true pair law, first at A then at B. Total mass lost at any colour is at most $\zeta_A+\zeta_B$. The average decoder with its private coins conditional on the pair gives $f_{iab}$ in $[-1,1]$. Thus
$$
 \sum_b\nu_i(a,b)\le p_a,\quad \sum_a\nu_i(a,b)\le q_b,\qquad
 \mathbb E_{X,i} x_i\sum_{a,b}\nu_i(a,b)f_{iab}(A_a(X),B_b(X))\ge g.  \tag{1}
$$
We can also start at (1). Any changes to entries on pairs that are impossible for a common database leave (1) intact. They may be arbitrary **real** entries if all scores on actual pairs are still in $[-1,1]$. In particular zero-filling is available. Replacing a score by a candidate having mean absolute error $\xi$ on actual pairs costs at most $\xi$ in (1), provided the new scores are bounded on actual pairs.

Let $L=2^N$. Form the $L$-by-$L$ real matrices
$$
          K_i(X,Y)=\frac1L\sum_{a,b}\nu_i(a,b)
                               f_{iab}(A_a(X),B_b(Y)).              \tag{2}
$$
Different inputs are purely a proof device. No correctness or privacy is asserted for servers holding different databases. In fact it suffices for the first part that $|L K_i(X,X)|\le1$ and $\mathbb E_{X,i}x_i L K_i(X,X)\ge g$.

Write $K=[K_i]_i$ for horizontal concatenation. Define
$$
 R_A=\|[K_i/\sqrt N]_i\|_*,\qquad
 R_B=\|[K_i^\top/\sqrt N]_i\|_*,
 \qquad
 D_A=\operatorname{rank}K,\quad D_B=\operatorname{rank}[K_i^\top]_i , \tag{3}
$$
where $\|\cdot\|_*$ is the sum of singular values. We will use
$$
 \Lambda=D_A+D_B\le (N+1)\min(2^{U_A+V_A},2^{U_B+V_B}).
$$
Indeed, columns on A live in the span of the local answer indicators on A. The total rank on B is at most the sum of the $N$ individual ranks, each bounded by $D_A$. Exchange the roles for the other bound.

**Theorem.** In natural logs,
$$
              Ng^2\ \le\ 4(R_A^2+R_B^2)
                               \big(\ln(2\Lambda/g)+1\big).         \tag{4}
$$
Section 3 below bounds $R_A,R_B$ using **separate** matrices of local sections. It is not necessary to impose any hypothesis about regularity of the uploads or the size of their supports beyond (1).

## 2. Proof by simultaneous factorization and changing the word law

Take compact singular value decompositions of the two concatenations in (3), writing their left singular frames as $U,V$ and positive diagonal singular value matrices as $S,T$. Put
$$
 P=U(S/R_A)^{1/2},\qquad Q=V(T/R_B)^{1/2}.
$$
Both squared Frobenius norms equal one. With the Moore–Penrose inverse define $M_i=P^\dagger K_i (Q^\dagger)^\top$. Since both column spaces were retained, $P M_i Q^\top=K_i$. Use
$$
             l_X=\sqrt L\,P_{X,:}^\top,\qquad r_X=\sqrt L\,Q_{X,:}^\top.
$$
Their mean squared lengths are one. The second moments in the two directions are
$$
 \mathbb E_{i,Y}\|M_i r_Y\|^2=R_A^2,\qquad
 \mathbb E_{i,X}\|M_i^\top l_X\|^2=R_B^2.                            \tag{5}
$$
For example $M_iQ^\top=P^\dagger K_i$, and the squared Frobenius norm of $P^\dagger[K_i/\sqrt N]_i$ is $R_A\operatorname{tr} S$. This is the optimal mean-square price in the first direction with $\|P\|_F=1$, by the trace-norm bound for a product of two Hilbert–Schmidt matrices. Simultaneously the opposite price is optimal. An operator norm bound on $M_i$ is unnecessary.

The vector $w_X=(l_X,r_X)/\sqrt2$ has squared norm $m_X$ of mean one. With symmetric off-diagonal blocks $M_i,M_i^\top$ the unnormalized vector gives mean $L K_i(X,X)$ and average second moment $(R_A^2+R_B^2)/2$. Simply normalizing it for each word could erase the very correlations being tested.

Keep words with $0<m_X\le 2/g$ and put $\tau=\mathbb E_U m_X1_{\rm keep}$ where $U$ is the uniform word law. A word with zero norm contributes zero and the upper cutoff loses at most $g/2$ of correlation by Markov and the true diagonal bound. Thus $\tau>0$. Draw a word instead from
$$
                  \omega(X)=U(X)m_X1_{\rm keep}/\tau .
$$
Encode it by the normalized vector $w_X/\sqrt{m_X}$ in dimension $\Lambda$. Measure the above symmetric observable selected by the target and write $Z_i$ for its real outcome. Then
$$
 \mathbb E_{\omega,i} x_i Z_i\ge g/(2\tau),\qquad
 \mathbb E_{\omega,i} Z_i^2\le (R_A^2+R_B^2)/(2\tau).
$$

For clarity, the random access estimate needed here does not assume fair or independent coordinates under $\omega$. Write $h_i=\mathbb E_\omega[x_i\mid Z_i,X_{<i}]$. Using nats, the binary entropy deficit inequality, chain rule and [Holevo's inequality](https://arxiv.org/pdf/quant-ph/9904093#page=5) give
$$
   \frac12\sum_i\mathbb E_\omega h_i^2
       \le D(\omega\|U)+\sum_i I_\omega(X_i;Z_i\mid X_{<i})
       \le \ln(2/(g\tau))+\ln\Lambda .
$$
Indeed, the sum of the prior conditional entropy deficits is exactly the divergence. The Holevo bounds conditional on prefixes telescope, and the divergence is at most the logarithm of the maximum density ratio. Apply Cauchy–Schwarz to $\mathbb E h_i Z_i$ over targets, words and measurements. This gives the right side of (4) with $\tau\ln(2\Lambda/(g\tau))$ in place of the parentheses. Use $\tau\le1$ and $\tau\ln(1/\tau)\le1$. This finishes the first proof. The quantum state is used only in a lower bound on a classical scheme.

## 3. A test with one local matrix at each query name

Let $P_a(\alpha)=\Pr[A_a(X)=\alpha]$ and $Q_b(\beta)=\Pr[B_b(X)=\beta]$ for uniform $X$. Omit zero-mass letters, names and triples. Form
$$
 \begin{split}
 E_a[\alpha;(i,b,\beta)]&=
     \sqrt{P_a(\alpha)\frac{\nu_i(a,b)}{Np_a}Q_b(\beta)}
                      \ f_{iab}(\alpha,\beta),\\
 E_b[\beta;(i,a,\alpha)]&=
     \sqrt{Q_b(\beta)\frac{\nu_i(a,b)}{Nq_b}P_a(\alpha)}
                      \ f_{iab}(\alpha,\beta).
 \end{split}                                                       \tag{6}
$$
The two local alphabets in this formula are weighted **independently**. These measures are known from the individual reply functions; the true joint distribution on an edge may be singular. Use of arbitrary completions in (6) requires the **same completed table** in both directions. The columns use all opposite replies, not only the actual decoder given one target.

Then
$$
          R_A\le \sum_a p_a\|E_a\|_*,\qquad
          R_B\le \sum_b q_b\|E_b\|_* .                              \tag{7}
$$

To see the first bound, let $J_a$ have orthonormal columns $1[A_a(X)=\alpha]/\sqrt{L P_a(\alpha)}$ as functions of $X$, and use the analogous $J_b$. For fixed $a$ define the matrix $W_a$ from $(i,Y)$ to $(i,b,\beta)$ by blocks $\sqrt{\nu_i(a,b)/p_a}\,J_b^\top$, with no mixing of $i$. This is an operator of norm at most one by marginal domination. Direct multiplication gives
$$
           [K_i/\sqrt N]_i=\sum_a p_a J_a E_a W_a .
$$
Contraction and the triangle inequality prove (7). For bounded full tables the local Frobenius norms are at most one. This recovers the usual square-root of the local **dimension** bound on nuclear norm. It also permits a large number of tiny singular values, or a costly subset of names of small mass. The expression from (3) can be smaller still.

For a common dictionary bound, suppose every A name has vectors $u_{a,\alpha}$ of length at most one such that
$$
              f_{iab}(\alpha,\beta)
                      =\langle u_{a,\alpha},h_{iab,\beta}\rangle
                 \quad\text{for all }\alpha .
$$
The other factor may vary arbitrarily with the target, the opposite name, the entire opposite reply and this A name. Factoring (6) through these vectors yields
$$
 \|E_a\|_*^2\le
       \sum_{i,b,\beta}\frac{\nu_i(a,b)}{Np_a} Q_b(\beta)\|h_{iab,\beta}\|^2 .       \tag{8}
$$
The same holds at B with the roles reversed. In particular if the two collections of local section matrices have factorization norms $\gamma_2$ bounded by $G_A,G_B$, then $R_A\le G_A$, $R_B\le G_B$. Here $\gamma_2$ is the infimum of the maximum column-vector norm in such factorizations with the row vectors normalized as above. Arbitrarily many dimensions are allowed. One need not transmit the embeddings, the signed sections, their orders, or any real numbers.

If using the uniform bounds $G_A,G_B$, one can also apply the proof of (5) with the separate normalized local feature matrices and their left inverses on the images. The global trace test records something stronger. It can handle an input-dependent multiplicative weight on a feature vector and cancellations after averaging the entire query law. In particular $(4)$ is also a constraint on any crossed kernel that agrees with the true decoding objective on the diagonal, **without** requiring the altered kernel itself to have a short distributed implementation. Use its true rank parameters if it is changed outside (2).

## 4. Remove the two separate reads

There is an optional further test. Center $K_i$ in each argument, that is, multiply on both sides by the projection $I-\mathbf 1\mathbf 1^\top/L$. For bounded *full* tables in (1),
$$
     \mathbb E_{X,i} x_i L\, K_i^{\rm centered}(X,X)
          \ \ge\ g-\sqrt{2V_A/N}-\sqrt{2V_B/N}.
$$
Indeed, the part with the B input independently averaged is a test of the A name and its actual reply alone, with marginal domination by $p$. Its mean correlation is at most $\sqrt{2V_A/N}$ by [LIFTS (3)](LIFTS.md), even for completely nonlinear tests. Interchange roles, and the constant term has zero correlation. Centering never increases either concatenated trace norm, since it multiplies the two concatenations by contractions. Divide the centered tables by four to restore the diagonal bound. Thus, with both replies $o(N)$ and constant advantage, (4) must still hold up to constants for the genuinely two-input parts. This argument need not hold for an unbounded completion with only its true scores bounded.

## 5. Limitations

* Taking just one of $R_A,R_B$ small is insufficient. One server can send nothing and the other can send all $N$ bits. For $K_i(X,Y)=(-1)^{Y_i}/L$ the two trace costs are $1$ and $\sqrt N$, with perfect correctness and no uploads. Even at subpolynomial communication [BPP Theorem 28](https://arxiv.org/pdf/2612.15483v1#page=31) has a one-bit reply on one side. The one-sided request lower bound in [UNSAMPLED (5)–(6)](UNSAMPLED.md) is a separate, weaker kind of restriction.
* Ordinary rank of one completed table, even sign-rank one per edge, does not imply a small norm for the collection of local sections across partners. The converse distinction is also substantial. A single ordered comparison on $2^b$ possible strings can have full rank while (8) costs only $O(b^2)$ on that side.
* Equation (4) is a **necessary** condition and may hold with room to spare for an invalid protocol. In particular there is no implication in the reverse direction just from two large norms.
