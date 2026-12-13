# A lower bound for all interleavings of the two servers

All logs are binary. Two noncommunicating classical servers have the same arbitrary $N$-bit database. There is no setup with the client. Inputs, requests, replies, stopping rules and reconstruction may be nonlinear. Local precomputation is unrestricted. Private tapes are independent. The fixed-width theorem also allows extra common randomness known to both servers, independent of the database and the client.

Let $U_s,V_s$ be the total request and reply bit budgets on link $s=A,B$ across **all** contacts. First use a public padded schedule, with
$$
                    C=U_A+U_B+V_A+V_B,\qquad L=N/(C+1).
$$
Write $\epsilon$ for the average bit error at an independent uniform database and uniform desired position, and $\zeta_s$ for an upper bound on the TV distance of server $s$'s **entire view** between any two positions at any fixed database. A positive fixed margin $1-2\epsilon-\zeta_A-\zeta_B\ge g>0$ suffices.

**Result.** For fixed $g$,
$$
 \boxed{\quad V_A+V_B\ \ge\ \log L+
                  \sum_{s=A,B}(2\log L-U_s)_+ - O_g(1).\quad}       \tag{1}
$$
In particular, without a bound on the rounds, and regardless of asymmetry,
$$
           C\ \ge\ 5\log L-O_g(1)\quad\Longrightarrow\quad C\ \ge\ 5\log N-5\log\log N-O_g(1)                  \tag{2}
$$
where the second asymptotic conclusion for $C$ uses the trivial case split $C>6\log N$ or $C\le6\log N$. For a protocol with no requests to A, at least $3\log L-O_g(1)$ bits must be sent **by** the servers. Deterministic servers require $U_s\ge2\log L-O_g(1)$ each. We also give a pathwise version and a variant for variable lengths below.

The comparison is with [Lee, Theorems 4 and 8](https://opencryptology.org/2026/1959.pdf), which give the stronger constant **six** for simultaneous, equal-width schemes. There is no improvement on that case. Here even the request stream at a server can depend on the other server's database-dependent answers, the server tapes can supply randomness, and statistical privacy is only for the real views. This is a logarithmic lower bound and does not settle [Ragavan v2 §12](https://hexagonmath.org/pdf/2612.01006v2#page=123). See [PRIOR](PRIOR.md) for comparisons.

## 1. Force the incoming streams, one machine at a time

Temporarily fix the database $X$. Let $a,b$ be complete local transcripts including both directions of traffic, without the tapes. Define

* $t_A(a)$ as the probability over A's tape that feeding A its recorded incoming stream reproduces all its recorded replies, and similarly $t_B(b)$.
* $r_i(a,b)$ as the probability over the **client's** tape that feeding it both recorded reply streams, on target $i$, reproduces both recorded request streams. Let $\sigma_i(a,b)\in[-1,1]$ be the expected client output sign conditional on this last test, and zero for an impossible test.

These kernels use hypothetical histories. Only $r_i,\sigma_i$ are public. By independence and causal consistency, the actual law and the mean output sign on that path are
$$
              p_i(a,b)=t_A(a)t_B(b)r_i(a,b),\qquad \sigma_i(a,b).     \tag{3}
$$
In particular evaluating $\sigma_i$ does not require checking the missing machine tapes. Put $m_{A,i}(a)=\sum_b r_i(a,b)t_B(b)$ and define $m_{B,i}$ symmetrically. An overbar means average over targets. Write $p_{s,i}$ for a marginal, $\mu_s=\overline{p_{s,i}}=t_s\bar m_s$. Thus $\mathrm{TV}(p_{s,i},\mu_s)\le\zeta_s$. It is enough that these distances have the stated bounds **on average** in $X,i$.

The following facts hold including for histories at which the local server would not produce the recorded replies:
$$
\begin{split}
 &0\le m_{s,i}\le1,\quad
   \sum_{a}t_A(a)=2^{U_A},\quad \sum_{a}m_{A,i}(a)=2^{V_A},\\
 &q_{A,i}(a)=2^{-V_B}\sum_b r_i(a,b),\qquad
    \sum_a t_A(a) q_{A,i}(a)=1.                                     \tag{4}
\end{split}
$$
Indeed fix A's entire reply stream and run the client with the true B. This realizes at most one A transcript for each choice of tapes and gives the first and third assertions after summing over the forced streams. Conversely fix an incoming stream to A for the second. For the last, force B to give **independent uniform replies**, keeping the genuine interaction with A. Interchange the roles for the other identities. No privacy or correctness is asserted on any forced experiment. In particular $m_{A,i}$ need not equal $\bar m_A$ at an impossible A history, even with perfect privacy.

## 2. A statement about individual runs

Fix any small constant $\delta>0$. The following bounds hold simultaneously with probability at least
$$
                1-2\epsilon-\zeta_A-\zeta_B-\delta                  \tag{5}
$$
in the actual uniform experiment. The constants below depend only on $\delta$, not on the round count. Write $d_s=-\log t_s$ on the local transcript. Then
$$
\begin{split}
 -\log\mu_s &\ge 2\log L-O_\delta(1),\\
 U_s+d_s &\ge 2\log L-O_\delta(1) \quad (s=A,B),\\
 V_A+V_B-d_A-d_B &\ge \log L-O_\delta(1).                            \tag{6}
\end{split}
$$
The first constraint refers to the probability of a *whole* local transcript at the fixed database, averaged over the target. The second prices a short upload by the amount of randomness the server must then place in its own replies. The third charges only the remainder of the two downloads after removing this same randomness. They are statements on the **same runs**. With $\delta<g$, (1) follows immediately by $d_s\ge0$. For extra shared randomness known to both servers include it in the initial conditioning. Conditional marginal TVs averaged over the common tape are bounded by the original full-view TVs, since the tape is in each view. The argument averages over that tape, with $t_s,\mu_s$ in (6) computed conditionally. It does not apply automatically to an arbitrary hidden correlation of private tapes from an external setup.

Here and below $L$ can be assumed larger than any fixed constant depending on $\delta$ needed for rounding sample sizes. For bounded $L$, (6) follows with adjusted constants since $\Pr[d_s>V_s+k]\le 2^{-k}$ by (4).

## 3. The part visible to a small classical record

Set $h>0$ small, $B>1$ large, depending on $\delta$, and call a local transcript good for $i$ if
$$
 p_{s,i}\le B\mu_s,\qquad
 \bar m_s\ge h\,2^{-U_s},\qquad t_s\ge h\,2^{-V_s},\qquad
 \bar m_s\ge h\,q_{s,i}.                                             \tag{7}
$$
For either side its bad mass under $p_{s,i}$ is at most $\mathrm{TV}(p_{s,i},\mu_s)+1/B+3h$. This uses (4) to estimate the union **first under $\mu_s$**, then one change of measure. Call the intersection of the two good conditions $G$.

Choose $s_0=\lfloor \alpha L\rfloor$ for a small constant $\alpha>0$, and $K=\kappa s_0^2$ with $\kappa>0$ small. Let $H$ denote the event $\mu_A\ge B/K$ or $\mu_B\ge B/K$. On $G\cap H$,
$$
             w_i(a,b)=\frac{p_i(a,b)}{\mu_A(a)\mu_B(b)}
                =\frac{r_i(a,b)}{\bar m_A(a)\bar m_B(b)}
                  \le K,                                            \tag{8}
$$
because $p_i(a,b)$ is at most either marginal. The ratios here are used only on positive product mass.

The encoder, used solely in a lower-bound proof, takes independent samples of $s_0$ transcripts from $\mu_A$ and $s_0$ from $\mu_B$. For each store the transcript, a bit for the local heavy test in $H$, a flag for $\bar m_s<h\,2^{-U_s}$ and otherwise $\widehat m_s$, the upper rounding of $\bar m_s$ in powers of $1+h$. This costs $O_h(s_0(C+1))$ bits, including the bin numbers. There is **no table of likelihoods indexed by the target** in the record.

For a request $i$ form the average over the $s_0^2$ pairs of the recorded entries
$$
 {\bf1}_H\,\sigma_i(a,b)
      \min\{K,r_i(a,b)/(\widehat m_A\widehat m_B)\},                  \tag{9}
$$
zeroing any pair carrying a small-$\bar m$ flag. Clip the final average to $[-1,1]$. This is a function of just $i$ and the record. It cannot test all of (7).

For the analysis only, zero out pairs outside $G$ too. The absolute conditional mean at a fixed first or second sample is at most $B$, since the weight is bounded by $w_i$ and good marginals satisfy (7). The second moment of one entry is at most $K$ since its magnitude is at most $K$ and its expected absolute value is at most one. Disjoint pairs are independent. Counting the pairs sharing one sample gives the variance bound
$$
                           K/s_0^2+2B^2/s_0 .                        \tag{10}
$$
The good mean differs from $\mathbb E_{p_i}[{\bf1}_{G\cap H}\sigma_i]$ by at most $2h$, by (8). Write $z_X=(-1)^{X_i}$, and let $W$ denote the actually computed clipped output. We get
$$
 \mathbb E_{p_i}[{\bf1}_H z_X\sigma_i]\ \le\
  \mathbb E[z_X W]+2h+\sqrt{K/s_0^2+2B^2/s_0}+\Pr_{p_i}(H\setminus G).       \tag{11}
$$
To see the coefficient **one** of the bad mass, sign everything by $z_X$. Before adding bad terms the good mean is in $[-1,1]$, so clipping costs at most the absolute deviation. Positive bad terms cannot lower the clipped answer. Negative ones lower it by at most their absolute sum with the prescribed averaging. The expected latter cost is at most the negative part of the true signed contribution on $H\setminus G$, since (9) uses weights no larger than $w_i$. Adding back the true signed contribution then costs only its positive part.

An $s$-bit record of a uniform $N$-bit string has average correlation with a uniform requested sign at most $\sqrt{2\ln(2)s/N}$. Indeed the best conditional correlation is absolute posterior bias and $1-h_2((1+x)/2)\ge x^2/(2\ln2)$. Sum the information over independent bits and apply Cauchy–Schwarz. Hence the average first term of (11) is at most $O_h(\sqrt\alpha)$. Nothing requires the sampled paths themselves to preserve privacy after conditioning.

## 4. Testing the rest without a public marginal

For each local transcript with $\mu_s>0$ and both middle inequalities of (7), form dyadic *upper* roundings $m_s^*,t_s^*$ of $\bar m_s,t_s$. Attach these bin indices and the heavy flag to the transcript. At its basis label put the real amplitude
$$
                    \frac{t_s\sqrt{m_s^*}}{2\sqrt{t_s^*}}.            \tag{12}
$$
Use disjoint basis vectors for the two sides and add a dummy dimension to complete a unit vector $\psi_X$. The squared norm per side is at most $\sum t_s\bar m_s/2=1/2$. There are only $O_h(C+1)$ choices of each bin, so the log dimension is at most $O_h(C+1)$. This is a quantum random access code for the proof, not a capability of the PIR system.

Let $D=\theta L$ with $\theta>0$ small. For target $i$ use a real symmetric observable with the only nonzero entries in the opposite-role blocks. Between labelled transcripts take
$$
   2\sqrt{t_A^*t_B^*}\,
             \frac{r_i(a,b)\sigma_i(a,b)}{\sqrt{m_A^*m_B^*}}          \tag{13}
$$
only where both flags are light, both $m_s^*\ge h q_{s,i}$, and
$$
                        2^{V_A+V_B}t_A^*t_B^*\le D.                  \tag{14}
$$
Every test on a potential matrix entry uses only the two basis names and public information. Let $R_i$ denote the event that the two actual transcripts have labels and pass these tests. The two off-diagonal blocks contribute equally. The mean of the measurement on (12) is **exactly**
$$
                         \mathbb E_{p_i}[\mathbf1_{R_i}\sigma_i].
$$
In particular $R_i$ is disjoint from $H$ and contains $G\setminus H$ whenever $2^{V_A+V_B}t_A t_B\le D/4$.

Here is the necessary second-moment check. A row of the A block in the vector $M_i\psi_X$ has squared magnitude at most
$$
              \frac{t_A^*}{m_A^*}
                  \left(\sum_{b:\ \mathrm{kept}}r_i(a,b)t_B(b)\right)^2 .
$$
The sum has at most **one** actual input label per $b$, but the output row can carry arbitrary bin labels and need not be reachable. By Cauchy–Schwarz the square is at most
$$
              q_{A,i}(a)\sum_{b:\ \mathrm{kept}}2^{V_B}r_i(a,b)t_B(b)^2 .
$$
Using (14) and $t_B\le t_B^*$, the row bound becomes
$$
            \frac{q_{A,i}(a)}{m_A^*}
                      \sum_{b:\ \mathrm{kept}} D\,2^{-V_A}r_i(a,b)t_B(b).
$$
For fixed $a,b$ and its actual B label, the sum of $1/m_A^*$ over allowed dyadic bins is at most $2/(h q_{A,i}(a))$ if $q_{A,i}(a)>0$. If zero, this row contributes nothing. The remaining sum over the **hypothetical** $t_A^*$ costs at most $O_h(C+1)$ bins. In fact it costs a constant: retain $2^{V_A+V_B}t_A^*t_B^*$ in place of $D$ inside the last display and sum the geometric series over allowed bins to get at most $2D$. Finally $\sum_{a,b}2^{-V_A}r_i(a,b)t_B(b)=1$ by (4). Including both orientations,
$$
                             \|M_i\psi_X\|^2\le 8D/h.                 \tag{15}
$$
The important point is the **forced** probability $q_{s,i}$ in (13)'s eligibility test. Bounding the norm just on the occupied basis labels would not suffice.

For completeness, if the encoding has log dimension $d$ and the outcome of the $i$th observable is $Z_i$, then
$$
 \left|\mathbb E_{X,i}(-1)^{X_i}\mathbb E[Z_i\mid X]\right|
      \le \sqrt{\frac{2\ln(2)d}{N}\ \mathbb E_{X,i} Z_i^2}.            \tag{16}
$$
Condition each measurement on the already revealed prefix $X_{<i}$. The conditional bit is fair. Its information in the outcome controls the mean squared posterior bias by the same binary inequality as before. The sum of conditional informations is at most $d$ by [Holevo's inequality as in Nayak, Theorem 4.2](https://arxiv.org/pdf/quant-ph/9904093#page=5), telescoping the drops in entropy of the prefix-averaged states. Multiply the posterior bias by $Z_i$ and apply Cauchy–Schwarz over all prefixes, measurements and $i$. This proves (16) without a uniform success guarantee on a postselected subset. Equations (15)–(16) bound the average signed contribution on $R_i$ in absolute value by $O_h(\sqrt\theta)$.

## 5. Combining the tests

The full mean signed contribution is $1-2\epsilon$. Subtract (11) and the quantum contribution above. The charge for $H\setminus G$ in (11) and the mass outside $H\cup R_i\cup G$ are disjoint and together cost at most $\zeta_A+\zeta_B+2/B+6h$. Thus with probability at least
$$
        1-2\epsilon-\zeta_A-\zeta_B
         -2/B-8h-O_h(\sqrt\alpha+\sqrt\theta)
         -\sqrt{\kappa+2B^2/s_0}
$$
one is in $G$, outside $H$, with $2^{V_A+V_B}t_At_B>D/4$. Choose $B$ large, $h$ small, then $\alpha,\theta,\kappa$ small and $L$ sufficiently large. On this event $\mu_s<B/K=O_\delta(L^{-2})$ and $\mu_s=t_s\bar m_s\ge h\,t_s2^{-U_s}$. This proves (5)–(6). The protocol need not actually send any of the probability bins.

A quantitative variant for vanishing losses uses $\delta$ tending to zero. The log factors in the bit budgets of the auxiliary records are harmless, for example for $\delta=1/\log N$ and $C=O(\log N)$ one can take $B=100/\delta,\ h=\delta/100,\ \alpha=\theta=\kappa=(\delta/100)^6$. The number of bits per recorded local transcript with rounding in powers of $1+h$ is $O(C+\log(1/\delta)+1)$. The log dimension of (12) is at most the same order. The two correlation costs and the square-root term are $o(\delta)$. Thus with probability $1-2\epsilon-\zeta_A-\zeta_B-o(1)$ the three lower estimates on runs hold with $O(\log\log N)$ losses when $C=O(\log N)$.

## 6. Charging actual worst-case total rather than padded maxima

Suppose $C$ bounds only the sum on every real execution. Let $u_s,v_s$ be the individual transcript lengths, now allowed to vary. One clean model has self-delimiting streams. All signaling is counted. For a fixed local tape, the incoming bits uniquely determine the local transcript whenever complete. For fixed client tape and target the two streams of answers uniquely determine both request streams whenever complete. The local histories have binary descriptions of length $O(C+1)$, e.g. a list of messages carrying bits along with their directions and delimiters. No information can be conveyed for free by timing or silence. Use these standard causal properties also on forced runs, discarding incomplete runs or pairs whose total exceeds $C$. The estimates need the following weak counting conventions, which suffice independently of how the schedule is described. With $J=C+1$,
$$
 \sum_a 2^{-u_A}t_A(a)\le J,\quad
 \sum_a 2^{-v_A}m_{A,i}(a)\le J,\quad
 q_{A,i}(a)=\sum_b 2^{-v_B}r_i(a,b),\quad
 \sum_a t_A(a)q_{A,i}(a)\le J.
$$
They follow by fixing each string of a given length just as in (4), then summing over possible lengths. Also $m_{A,i}(a)\le1$. Interchange the roles for B. If the respective sets of completed streams are prefix-free in the forced experiments one can use $J=1$ for these counts by Kraft.

Replace the last three thresholds in (7) by $h2^{-u_s}/J,h2^{-v_s}/J,hq_{s,i}/J$. Use $2^{v_A+v_B}$ in (14), with $D=\theta L/J^2$. In the norm calculation the term $2^{-v_A}$ stays inside the sum. Two factors $J$ appear, one from the threshold and the other from the last summation over forced A streams, giving $8J^2D/h$. All other estimates are unchanged. Now the second bound of (6) loses $\log J$ and the third loses $2\log J$, both using the actual lengths on one run. Hence
$$
       C\ \ge\ 5\log L-4\log J-O_g(1)\quad\Longrightarrow\quad C\ \ge\ 5\log N-O_g(\log\log N)
$$
in the same case-split sense as (2). This conclusion does not require separately maximizing the four streams on four different runs.

### Limits

There is no charge for setup local to a server using its own copy of the database. A prior database-dependent hint at the user, an uncharged side channel, computational privacy alone, and arbitrary correlated setup are outside this result. Even with perfect guarantees it does not force a square logarithm. The classical record is a proof by information, and the observable may be exponentially large. No implementation of a fast decoder for sampled records is assumed.

An [exact check](dialogue_check.py) exercises variable likelihoods and counterfactual paths. The calculation of the probability and squared-norm bounds here is the general argument.
