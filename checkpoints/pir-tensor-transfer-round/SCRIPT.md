# The two-input test for genuine adaptive clients

The kernel step of [READINGS](READINGS.md) does not use simultaneity. This gives a lower bound on **what the user must be able to do jointly with either one of the servers**. In particular take fresh uniform matched pads in many rounds. The permutation in each later round may be entirely new and depend on the target and the full past. If each side of the resulting computation only needs a few comparisons after the past is fixed in the sense of §4, the worst-case communication is polynomial in $N$. A restriction only on the very last decision of the user would be insufficient.

## 1. Kernel and a record for analysis

For now take a public padded schedule and independent finite tapes at the client and the two servers, no client setup. Timing, framing and all contacts must be counted. For each role $s$ sum **all** incoming widths to get $U_s$ and all outgoing widths to get $V_s$, in bits. Let $C=U_A+U_B+V_A+V_B$. Time and memory are unrestricted. Independent nonuniform tapes do not cause any change.

Write $D_i(X,Y)$ for the expected output sign when A has $X$ and B has $Y$. Set $g=1-2\epsilon>0$ using the actual error averaged over uniform $X$, uniform $i$ and all coins when the two copies are the same. We only use $|D_i(X,X)|\le1$ and the diagonal correlation $g$. No correctness or privacy is hypothesized for different copies. This argument does not charge privacy at all. The locality of the crossed computation and the actual growth of the resulting two matrices take its place. A nonprivate client who simply asks for $i$ will incur a large charge below.

Allow an optional finite analytical random variable $Z$ carrying information about $X$, independent of $i$ and protocol coins given $X$. In nats write $b=I(X;Z)$. This record is never sent. For a value $z$, let $\lambda$ denote the conditional law of $X$ and make matrices on its positive support
$$
            K_i^z(X,Y)=\sqrt{\lambda(X)\lambda(Y)}\,D_i(X,Y).
$$
Use the two traces $R_{A,z},R_{B,z}$ of [READINGS (3)](READINGS.md) for these matrices. Let $\Lambda$ bound the sum of the two concatenated ranks for every $z$, taking at least one. The actual scripts in §3 give
$$
           \Lambda\le (N+1) 2^{\min_s(U_s+V_s)}.                   \tag{1}
$$

**Necessary condition.**
$$
 Ng^2\ \le\ 4\mathbb E_Z(R_{A,Z}^2+R_{B,Z}^2)
           \left(\ln(2\Lambda/g)+1+\frac2g(b+1/\mathrm e)\right).  \tag{2}
$$
For no record the term involving $b+1/\mathrm e$ may be dropped. In particular, averaging a very complicated sequence of requests and replies down to two cheap *crossed input kernels* is incompatible with recovery. An arbitrary family of matrices satisfying the diagonal bound and correlation on $(Z,X)$ also obeys (2), using its true ranks. This includes completions varying with $z$. The same matrix must be used in both traces.

## 2. Verification of (2)

For each $z$ repeat the decomposition in [READINGS §2](READINGS.md) using $P_{X,:}^\top/\sqrt{\lambda(X)}$ and $Q_{X,:}^\top/\sqrt{\lambda(X)}$ as the two halves before their common $1/\sqrt2$ factor. Take the zero vector and zero measurement when the concatenations vanish. At fixed $z$ the mean squared state length $m=m(z,X)$ is at most one, and the average unnormalized second moment is exactly $(R_{A,z}^2+R_{B,z}^2)/2$. The first moment at each input is $D_i(X,X)$.

Keep $0<m\le 2/g$ and tilt the actual joint law of $Z,X$ by $m1_{\rm keep}/\tau$ with **one common** normalizer $\tau$. The retained gain before dividing by $\tau$ is at least $g/2$. Denote the new law by $\omega$, and the original $Z$ marginal by $p$. For the uniform word law $U$,
$$
 \begin{split}
 D(\omega\|p\times U)&\le \ln(2/(g\tau))+
                \frac2{g\tau}\mathbb E_{Z,X}\big(\ln(\lambda(X)/U(X))\big)_+\\
             &\le \ln(2/(g\tau))+\frac{2}{g\tau}(b+1/\mathrm e).
 \end{split}
$$
Here the last expectation uses the original law. Integrate the negative part against $p\times U$ and use $\max_{0\le u\le1}(-u\ln u)=1/\mathrm e$. The prior conditional bit entropy deficits given $Z$ under $\omega$ sum to at most the divergence on the left. Use the normalized state in dimension $\Lambda$ with $Z$ known to the analytic decoder. Holevo applied separately at each $z$ and the true prefixes costs at most $\ln\Lambda$ in total. The same Cauchy–Schwarz step as in READINGS followed by $\tau\ln(1/\tau)\le1$ proves (2). No individual conditional slice is required to be private or correct. If there is an extra finite correlated tape independent of the user and inputs, one may include it in the analytical record by conditioning on it from the start, using the corresponding conditional $D_i$. This costs zero additional information for a record originally drawn just from $X$. Correctness still enters only on average. No privacy conditional on a fixed tape is inferred.

## 3. Inspecting each role by itself

Here is a direct way to bound the **same** $R_{A,z}$ and $R_{B,z}$ by separate experiments. To analyze A, split its complete local transcript into incoming bits $q$ and outgoing bits $\alpha$ (including any padding). Define
$$
 \begin{split}
 P_{q,\alpha}(X)&=\Pr[\text{A on }X\text{ fed }q\text{ emits }\alpha],\\
 m_{i,q,Y}(\alpha)&=\Pr[\text{user and B on }i,Y\text{ fed }\alpha\text{ send }q\text{ to A}],\\
 w_{i,q,Y}(\alpha)&=\mathbb E[1_{\{\text{send }q\}}\cdot
                         \text{user sign in that same simulation}].
 \end{split}                                                       \tag{3}
$$
A tape is sampled from its original law for each expectation. In the last two lines only the user and B run, playing out their entire interaction. Thus $|w|\le m$, and for each fixed $\alpha$ we have $\sum_q m=1$. In general $\sum_q \max_\alpha m$ need not be one. Products of the two independent simulation probabilities give actual paths by causal consistency, so
$$
                D_i(X,Y)=\sum_{q,\alpha}P_{q,\alpha}(X)w_{i,q,Y}(\alpha).
                                                                    \tag{4}
$$
The same reasoning uses B's transcript with A played on the second argument when bounding $R_{B,z}$ for the transposes. Formula (4) proves (1) by counting columns of the two local evaluation matrices.

One may even reindex the $q$'s by a causal choice of permutations. At each reception, bijectively translate the next incoming message using just the past local transcript, a public rule and, in this analysis, the fixed value of $z$. Each role can be treated separately. The first experiment given an index stream inverts the bijections successively using the live local history. The other experiment records the same indices as a function of its forced replies and actual transmitted messages. Their product again gives (4) with the very same $D_i$. This can remove requests that only echo earlier replies of that very server.

Write $\rho_q(\alpha)=\mathbb E_{\lambda}P_{q,\alpha}(X)$ and
$$
       E_{q,z}[\alpha;(i,Y)]=\sqrt{\rho_q(\alpha)\lambda(Y)/N}\,
                                             w_{i,q,Y}(\alpha).
$$
Then
$$
                         R_{A,z}\le\sum_q\|E_{q,z}\|_* .            \tag{5}
$$
Indeed, multiply $E_{q,z}$ by the matrix whose $(X,\alpha)$ entry is $\sqrt{\lambda(X)}P_{q,\alpha}(X)/\sqrt{\rho_q(\alpha)}$, omitting null letters. This is a contraction by Jensen because each $P_{q,:}(X)$ sums to one. Sum over $q$ to obtain the concatenation. This is a one-sided calculation and does not require any joint coupling of the two forced streams or conditional privacy on them.

Suppose that at each $q$ the signed function $w_{i,q,Y}$ as a function of $\alpha$ is constant on at most $k_A$ intervals in one of $t_A$ public orders of the possible local replies. The order can be selected using $i,Y$ but the list at $q,z$ is fixed. The same requirement can hold for mixtures by bounding the resulting dual-vector norm. Put
$$
 B_{A,z}=\sum_q\sqrt{\mathbb E_{i,Y\sim\lambda}
                                  \max_{\alpha:\rho_q(\alpha)>0}
                                          m_{i,q,Y}(\alpha)^2}
$$
with $i$ independently uniform. For this interval condition the proof of [ORDINAL](ORDINAL.md) gives
$$
               R_{A,z}\le \sqrt{2t_A k_A}\,(V_A+1)\,B_{A,z}.       \tag{6}
$$
The maximum size of the section is at most the displayed maximum of $m$. Apply the interval representation, the Hilbert–Schmidt product inequality and then (5). If $m_{i,q,Y}(\alpha)\le B p_q$ for a probability $p$ independent of $i,Y,\alpha$, then $B_{A,z}\le B$. A weaker sufficient condition is $\mathbb E_{i,Y}\sum_q\max_\alpha m_{i,q,Y}(\alpha)^2/p_q\le B^2$, by Cauchy–Schwarz. Repeat on B, possibly with a completely different list size and bound. These are tests of a mechanism, **not** consequences of transcript privacy. For example a request can reveal a database-dependent string obtained from the other role even at exact privacy.

## 4. A genuinely adaptive family with $B_{A,z}=B_{B,z}=1$

At each of $T$ stages the client selects a bijection $\pi_{t,i,h}$ of $2^{u_t}$ possible masks using the target and the whole earlier history $h$ of both links. This choice can also use a private tape drawn in advance independently of the fresh masks. The client now draws an independent uniform $u_t$-bit string $s_t$ and sends $s_t,\pi_{t,i,h}(s_t)$ to the respective servers. Replies are arbitrary functions of local history, tape and the whole database. The next stage may use **both** replies to change the permutation. The four lengths are
$$
           \sum_t u_t,\quad\sum_t u_t,\quad \sum_t v_{A,t},\quad\sum_t v_{B,t}.
$$
The query to either side is uniform at each stage conditional on every earlier history and tapes. Thus each complete local view is perfectly private, since all its local actions are functions of that tape, the word and its incoming stream. The **same induction in the forced experiment**, with either outgoing stream supplied externally, shows that $m_{i,q,Y}(\alpha)=2^{-\sum_t u_t}$ pointwise on either side.

For a given incoming stream $q$ in one forced experiment, take an arbitrary fixed opposite tape, the auxiliary client tape and opposite input $Y$. Simulate the joint computation, setting the fresh uniform mask at each stage to the unique value consistent with the indicated incoming message. For the B-side experiment this uses the inverse of the just selected permutation. Earlier fresh masks can be used again by the user. Causality makes the entire simulation unique. Conditional on $q$ the other tapes retain their exact original law under this experiment. Consequently $2^{\sum_t u_t}w_{i,q,Y}$ is a mixture of these simulated signed functions of $\alpha$.

If for either simulation the functions in the mixture have $k_s$ pieces in one of $t_s$ orders for that local stream, (6) follows with $B_{s,z}=1$ by averaging the representations. In particular, at constant advantage, with no advice and both roles meeting this hypothesis,
$$
                 C+1\ \gtrsim_g\
                     (N/(t_A k_A+t_B k_B))^{1/3}.                  \tag{7}
$$
Here use $\Lambda\le 2^{U_A+V_A}+2^{U_B+V_B}\le 2^{C+1}$ rather than the rank bound with an extra $N+1$. This is uniform over the number of stages, encoder complexity, adaptive permutation family and computation times. There is no perfect-correctness assumption. The interval requirement includes the **effect of reply changes on subsequent requests and their replies**. It is not satisfied merely by using a final comparison.

For example take one fixed order of the concatenated outgoing bits at each stream, say chronological lexicographic order. Suppose in the simulation the only dependence on the forced stream consists of $h_s$ adaptive threshold tests in this order. Tests on an already available prefix in that same lexicographic order qualify. Every decision leaf is an interval, so $k_s\le 2^{h_s}$. With $C=N^{o(1)}$ and $g=N^{-o(1)}$ at least one of these two simulated computations must have depth at least $(1-o(1))\log_2 N$. For at most $m_s$ possible cutpoints in the **entire** simulation at fixed $q,Y,i$ and tapes, $k_s\le m_s+1$ even with unlimited depth and forgetting of the past. This forces at least $N^{1-o(1)}$ possible cutpoints on some ordered stream. Distinct cutpoints in different simulations do not have to be pooled. With many different scalar orders and adaptive choices of scalar within the simulation, the last decision-tree estimate in [ORDINAL §2](ORDINAL.md) also applies.


## 5. Calibration and the boundary of the test

A simple adaptive example on $N\ge2$ bits illustrates exactly what is conditioned on. Number coordinates starting at zero. In stage one send a uniform bit $s$ and $s\oplus1$. Both servers return the bit at that position, giving $d_A,d_B$. Set $d=d_A\oplus d_B$, and $u=e_0+e_1$. Send a fresh uniform $N$-bit vector $r$ to A and
$$
                     r+e_i+d\,u
$$
to B. Each returns the parity at its received mask. The user XORs both parities and $d$. On the common word $d=u\cdot X$, so the output is $X_i+d^2+d=X_i$ for **every** tape. The selection does change with both replies. The projected streams are uniform as proved above. The widths are $(N+1,N+1,2,2)$, computation is linear time and there is no client advice. This checks the adaptive example of (7) with at most four pieces, without purporting to improve that cost.

Keep $s$ a random bit but instead let A send the entire word as its first answer. If the user then sends this answer verbatim to B, B gets a point mass depending on the database and the query is still perfectly private at every fixed database. With uniform words, $B_{B,z}$ in (6) can be $2^{N/2}$ when there is no advice. This is a calibration of the **forced quantity**, not a lower bound on all ways to represent the same problem. Conditioning on the whole word in (2) would fix the point mass but cost $N$ bits. Real transcript privacy alone cannot supply the uniform forced quantity.

Finally, even with fresh uniform masks one can let an earlier reply select one of many translations in a manner not organized in a few intervals. There is no conclusion of polynomial cost from fresh permutations alone. A one-round protocol with a single pair of permutations already belongs to the fresh-mask family, and arbitrary nonlinear processing conditioned on the other reply is not an ordered test by definition.
