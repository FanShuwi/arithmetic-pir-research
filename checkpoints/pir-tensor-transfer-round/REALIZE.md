# A linear price for choosing any compatible pair of original paths

A graph shared by many adaptive executions is a plausible shortcut. Use **any** new simultaneous pair of requests. At the actual word, each server nominates an original local request stream. If the two nominees together are a legal path at the target, use their original answers and an arbitrary compatible user tape. The new path does not have to be distributed as in the original protocol, or even close to it. Maps from new names to old requests may identify arbitrarily many names. One may also send several nominees and let the client choose the compatible pair.

Here is a sharp counterexample to this shortcut. Both new uploads must be linear for constant success and a single nominee, even if downloads are unlimited. It is stronger than a traffic-ratio obstruction. But it has **no such implication for free replacement of the responses**, or for a client synthesizing an old answer without using any nominated stream. In fact, the constructed instance admits such an inexpensive replacement.

## 1. Real interaction, real paths

Take $m=q=2^k$, $N=mk$ independent database **bits** in $m$ records $X_a\in\mathbb F_q$. Query bit $j$ of record $d$. Run [VOLTAGE §§1–2](VOLTAGE.md) with anchors equal to field elements instead of triples of blocks, $\beta(a)=a$, $o=0$ and $c=1$. Use any correct perfectly private simultaneous permutation protocol with slots $u\in[V]$ for the $(m-1)k$ residual bits $Y_d=X_d+d X_1$ at $d\ne1$, and use an arbitrary dummy target at $d=1$. The honest user chooses uniform $a,z,u$ and sends the following requests:
$$
\begin{array}{c|cc}
  &A&B\\ \hline
  1 &a& b=a+d\\
  2 &(z,u)&(t=z+bD_a,\ \pi_{d,j}(u)).
\end{array}
$$
Here $D_a=X_a$ if nonzero, $D_a=1$ otherwise. A gives $X_a$ in the first round. In the second round each returns the corresponding base answer, together with $(z+aD_a)X_1+X_0$ at A and $tX_1+X_0$ at B. Their field sum is $dD_aX_1$, so divide by $D_a$ and use the requested bit. This works on every seed. Each local request stream is uniform on its triples at every fixed word and target. The full local view includes deterministic replies, so has TV zero. The four totals are
$$
                 2k+\log_2 V,\quad 2k+\log_2 V,\quad
                 2k+L_A,\quad k+L_B                                 \tag{1}
$$
bits, where $L_A,L_B$ are the two base downloads. For example use the earlier [shared-stage protocol](../pir-shared-stage-round/UPPER.md) with power-of-two slots. Added computation takes polynomial time in $N$. No setup, private-key resource or computational assumption is used.

It will suffice to require only
$$
                   b=a+d,\qquad t=z+bD_a.                          \tag{2}
$$
Every legal pair must satisfy these equations regardless of the remaining masks or outputs. Throughout this proof only the original full path law needs to realize (2), and the new nominations can ignore every other test.

## 2. Lower bound

Here is a version allowing unequal target probabilities. Use $r$ different record names $d$ in a binary vector group $G$ with a fixed injection $\beta:G\to\mathbb F_q$ and $q$ a power of two. In (2) use $b=a+d$ in $G$ and $t=z+\beta(b)D_a$ in $\mathbb F_q$. Suppose $D_a$ are independent under a random word, each with point probabilities at most $2/q$. The preceding protocol meets this assumption on uniform words. Independently sample the target $i$ from any prior, allowing subindices, and write
$$
        \mu_d=\Pr[\text{record}=d],\quad
        \ell=\sum_d\mu_d^2,\quad m=|G|,\quad q\ge m.
$$

Let $P_i$ be the actual new simultaneous request law on $M_A,M_B$ names. Let $\zeta_A,\zeta_B$ bound the two marginal TVs to reference laws $p_s,r_v$ (right sites indexed by $v$). Averaged TVs under the target prior suffice. A and B may each assign **any** pair of symbols in $G\times\mathbb F_q$ to each of their names after seeing the entire word. The assignments may use shared or private randomness independent of the requests and target. Let $\eta$ denote their mean probability of (2), allowing different mistakes for every word. Put
$$
 \gamma=(\eta-\zeta_A-\zeta_B)_+,\quad
 B_* = m(q-1)\min(M_B,m M_A),\quad
 L=\frac{\ln(2+B_*)}{\ln\ln(8+B_*)}.
$$
Then for a numerical $K$,
$$
            \boxed{\qquad \gamma^2\le 1/q+K\sqrt{\ell L} .\qquad}   \tag{3}
$$
The dimension is charged to **the shorter upload** up to an additive anchor logarithm. The bound counts actual strings, regardless of how the two answers are implemented.

For (1) at uniform positions, $\ell=1/m$. If $\gamma=N^{-o(1)}$, then (3) forces $\ln B_*=\Omega(\gamma^4 m\ln m)$, since $L\gtrsim\gamma^4 m=m^{1-o(1)}$ implies $\ln\ln(8+B_*)=\Omega(\ln m)$. Thus **each upload** needs $\Omega(\gamma^4 N)$ bits, up to the one-bit adjustment for strings of variable length. If A and B can independently list at most $t_A,t_B$ candidates, and a legal pair exists with probability $\eta_0$, independently nominating one uniform slot per list after padding gives $\eta\ge\eta_0/(t_A t_B)$. In particular, $N^{o(1)}$ candidates per side, $N^{-o(1)}$ joint success and inverse polynomial TV still force $N^{1-o(1)}$ bits in each upload. This includes client choices that use both lists, all replies and the target. The fixed sites cannot be indexed in advance by the target. A word-independent public random tape visible to both servers can also be handled by conditioning, using the conditional reference laws and then averaging the bound (3). The average marginal TVs are bounded by the full-view TVs including the tape.

## 3. Fix one successful reference, then compare all assignments

Trim the request law for each target to have marginals dominated by $p_s,r_v$. The mass lost, averaged over the target, is at most $\zeta_A+\zeta_B$, by removing each marginal excess in turn. Freeze any independent server coins for mean performance, or choose optimal deterministic nominations at every word. At each weighted query edge $(i,s,v)$ take the fraction of words on which the chosen nominations pass. By Cauchy–Schwarz the mean weight of edges passing on two independent words is at least $\gamma^2$, since the trimmed law has mass at most one. Fix a reference word maximizing the mean common weight against a fresh independent word. **This fixes the first set of labels before the fresh lookup values are drawn.** Remove all edges that fail on that reference.

Group the remaining left sites by reference anchor $a$ and right sites by reference anchor $b$. For a pair of sites the record must be $d=a+b$ on every retained edge. Make the matrix $K_{ab}$ on these two blocks with entries
$$
 (K_{ab})_{s,v}=
 \frac{\Pr_{\rm trimmed}[s,v,\text{retained}]}{\sqrt{p_s r_v}},
$$
dropping zero marginal sites. The numerator already sums over targets. Its row and column sums within this block are at most $\mu_{a+b}p_s,\mu_{a+b}r_v$ respectively. Hence $\|K_{ab}\|\le\mu_{a+b}$ by weighted Cauchy–Schwarz, and the full matrix $K$ is a contraction by the same argument with bound one. Norms are Euclidean operator norms.

On the new word, subtract the reference anchor separately at each vertex. On every doubly passing edge the offsets agree, say they both equal $h\in G$. No injectivity, mass bound or prior distribution on these offsets is needed. At a nontrivial additive character $\chi$ of the field, form the block matrix
$$
                P_{\chi,h}[a,b]
                       =\chi(\beta(b+h)D_{a+h})K_{ab}.              \tag{4}
$$
The relevant characters have values $1,-1$. Partition left and right vectors by the offsets. For each $h$ put a coordinate $\sqrt{p_s}\chi(z_s)$ at a left site with that offset and zero elsewhere. Use $\sqrt{r_v}\chi(t_v)$ at right sites in the same way, using the **new** field values. The squared norms sum to at most one per side across offsets. By additive character orthogonality, the doubly passing weight is the average over all characters of the corresponding sum of bilinear forms restricted to equal offsets. The trivial character contributes at most $1/q$. For each other character the sum in absolute value is bounded by $\max_h\|P_{\chi,h}\|$, by Cauchy–Schwarz across the offsets. In particular the weight is at most
$$
                      1/q+\max_{\chi\ne1,h}\|P_{\chi,h}\|.         \tag{5}
$$
The new labels can depend arbitrarily on the fresh lookup table, even in a way optimized against the reference word. A bound for fixed label values alone would be insufficient.

## 4. Concentration despite repeating the same lookup on many edges

For fixed $\chi\ne1,h$, let $R_a$ be block row $a$ of (4). These block rows are independent. Every block in the row may be repeated across arbitrarily many edges with the same scalar multiplier. Set $H_a=R_a^*R_a$. Then
$$
     0\le H_a\le \ell\,\mathrm{Id},\qquad
     \mathbb E H_a\le 2\bigoplus_b K_{ab}^*K_{ab},\qquad
     \left\|\sum_a\mathbb E H_a\right\|\le 2\ell.                   \tag{6}
$$
The first bound follows by summing the squared block norm bounds over $b$. For the second, a uniform field value in place of $D_{a+h}$ gives precisely the indicated direct sum without the two, since $\beta$ is injective and the character is nontrivial. Each possible value has probability at most twice the uniform probability, and the matrices are positive semidefinite. For the last step use the squared block norm bounds summed over $a$ for each $b$.

One can use the span of all rows of the separate $K_{ab}$, supported on their individual right blocks, instead of the whole right space. All $H_a$ are supported there and its dimension is at most $\min(M_B,m M_A)$. Apply [matrix Chernoff, Tropp Theorem 1.1](https://arxiv.org/pdf/1004.4389#page=3) to $H_a/\ell$ and take a union over $\chi,h$. For $y\ge2$,
$$
 \Pr[\max_{\chi\ne1,h}\|P_{\chi,h}\|^2\ge y\ell]
                  \le \min(1,B_*(2\mathrm e/y)^y).                 \tag{7}
$$
The union does not use independence across offsets or characters. Integrating gives expected squared norm $O(\ell L)$. For example take $y_0$ a sufficiently large constant times $L$, so $y_0\ge 2\mathrm e^2$ and $y_0\ln(y_0/(2\mathrm e))\ge 2\ln(2+B_*)$. Above $y_0$ the tail is bounded by $\exp(-(y-y_0))$. Combine (5), Jensen and the choice of reference to obtain (3). Using only matrix Hoeffding on the unsquared adjacency would lose the far-tail logarithm.

## 5. Matching upper bound and scope

There really is a universal assignment with linear cost in the concrete case of §1. Send the anchors $a,b=a+d$ as before, but now sample a uniform vector $R\in\mathbb F_q^m$ and send
$$
          (a,R,u),\qquad (b,R+b e_a,\pi_{d,j}(u)).
$$
Both individual views are perfectly private for every fixed word. A and B independently use the inner product of their respective vector with $(D_j)_{j\in\mathbb F_q}$ to generate their field masks $z,t$. Equation (2) holds on every edge, and $z$ is exactly uniform at fixed $a$ and database since the multiplier vector is nonzero. The old answers on the nominated streams give correct recovery on every seed. The four lengths in bits are
$$
        k+N+\log_2 V,\qquad k+N+\log_2 V,\qquad
                 2k+L_A,\qquad k+L_B.                              \tag{8}
$$
For a subpolynomial base the upload bound for this simulation problem is tight up to constants. Evaluation outside the base costs polynomial time, and needs no table of all databases.

The distinction from ordinary PIR is substantive. For instance, send the base requests alone for the residual word, with one server returning $X_1$ as well. This now works in one round without computing the adaptive field masks, using $\log_2 V$ bits each way up and $L_A+k,L_B$ down. Every user seed is still correct and each view is perfectly private. In particular, allowing the client to **synthesize** a selected original response using both incoming messages rather than pick a path from two short menus does not satisfy the hypotheses of (3). The large cost in (8) is an avoidable simulation cost. The conclusion rules out flattening arbitrary interactions by finding short approximate common covers of their request graphs. It is not a lower bound for the original retrieval task.

### Exact checks

Run `python3 -B realize_check.py | diff -u realize.log -` with NumPy and SymPy. The check isolates the necessary field equations (2) for $q=m=4$. It tests all 1,048,576 word, anchor, record and vector cases of (8). On the fixed simultaneous four-name graph $s\mapsto s+d$ it considers **all** nominations including noninjective maps. Translation sets the first left mask to zero, leaving 16,384 left assignments. Each right site can separately choose a most frequent required pair. The resulting maxima on the 16 anchor edges are 10, 13, 16 on 150, 88, 18 of the 256 words, respectively. The exact mean is $733/1024$. The code checks character orthogonality on all 6,561 pairs of optimized assignments for distinct multiplier tables or identical ones. A separate nonuniform test checks the repeated-anchor Gram bounds with exact positive-semidefinite calculations. The asymptotic lower bound and its probability quantifiers come from Sections 2–4.
