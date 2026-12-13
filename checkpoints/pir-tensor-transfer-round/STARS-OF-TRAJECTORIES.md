# What the other paths must disclose when one transcript is shared

## 1. A necessary condition on any useful distribution of paths

Let $X$ be $N$ independent uniform bits and $I$ an independent uniform position. All logarithms are binary. The servers are honest noncommunicating replicas. There is no setup at the client. Take any fixed schedule of *arbitrarily interleaved* messages with worst bit budgets $(U_A,U_B,V_A,V_B)$, in the order of the two uploads and two downloads, summed over all contacts. Set $c_A=U_A+V_A$, $w=V_A+V_B$, $C=U_A+U_B+w$. Algorithms, memory, data encodings and the client's decoding can be arbitrary. Allow independent private tapes and an additional common tape $R$ observed by both servers, independent of client and inputs. Let $\epsilon<1/2$ be the average probability of error. Write $\zeta_A$ for the greatest pairwise TV at A between the **whole views** at a fixed word for two targets. An average over uniform words and pairs works too. B has its own such parameter $\zeta_B$.

Use only the actual single-execution law. At fixed $X,R$ let $A,B$ be the two complete local message transcripts, including both directions, without the tapes. Let
$$
     K_{X,R,a}=\mathcal L(B\mid X,R,A=a)
$$
for the ordinary uniform request. This law has forgotten the label $I$. For an integer $t\ge1$:

1. Draw $X,R,A$ as usual.
2. At this same $X,R,A$ draw $t$ conditionally independent pairs $(I_j,B_j)$ with their ordinary conditional law.

Each arm is a **genuine** execution in distribution. No message is added to any protocol, and privacy is required only for *one* use. With perfect privacy at A, conditional on $X,R,A$ the $I_j$ are independent uniforms. There is generally no privacy promise about the list of $B_j$ together. Call $Y=(B_1,\ldots,B_t)$. For a hidden target in a specified arm, define
$$
 P_t(k)=\max_L\Pr\{I_1\in L(X,R,Y)\},\qquad |L|\le k.
$$
The list functions have unlimited computation. They see neither $A$ nor *any* labels, even the ones in positions 2 through $t$.

**Theorem.** Let $h_2$ denote binary entropy and
$$
       d_\theta=1-h_2(2^{-\theta})>0,\quad 0<\theta<1,\qquad
       b=I(X;A\mid R,Y),\quad W=I(X;Y\mid R).
$$
Then $b\le c_A$, $W\le tw$, and for $0\le k\le N$
$$
 \boxed{\quad P_t(k)\ \ge\
 1-\zeta_A-\frac{t-1}{2N}
 -\frac{b/t+h_2(\epsilon)}{\theta}
 -\frac{W}{(k+1)d_\theta}.\quad}                                  \tag{1}
$$
One can replace the last term by the following random-size convention. There is **one list for all the arms** with expected length at most $W/d_\theta$ and expected fraction of hits at least the displayed bound without its last term.

In particular in a candidate with $C=N^{o(1)}$, $\epsilon,\zeta_A=o(1)$, take
$$
 t=\lceil (1+c_A)\log(2N)\rceil,\qquad
 k=\min\{N,\lceil t(1+w)\log(2N)\rceil\},\qquad \theta=1/2.
$$
Then $P_t(k)=1-o(1)$. **The other paths must almost identify a random hidden target, to a list of $N^{o(1)}$ possibilities.** Each $B_j$ alone has list success at most $k/N+\zeta_B$. The effect must come from correlations. Subpolynomial here includes the sought cost $2^{o((\log\log N)^2)}$ as well as the current upper bounds. For a sufficiently small constant error and leakage one still gets a positive constant fraction of hits. The conclusion is symmetric in the roles.

This gives a test of a whole class of random query representations, even when the two servers can recode everything and even for actual adaptive histories. Section 4 gives a square-root communication consequence. [BATCH](BATCH.md) gives the stronger, entirely database-independent test for simultaneous requests. No general square-root PIR lower bound follows.

## 2. Proof of the information bounds

Condition on $R$. For one execution use the compatibility factorization from [DIALOGUE §1](DIALOGUE.md):
$$
      \Pr(I=i,A=a,B=b'\mid X=x,R)
        = N^{-1} t_A(a;x,R)t_B(b';x,R) r_i(a,b').
$$
Each $t_s$ is the mass of the server tapes reproducing that transcript's replies on its recorded incoming stream. The kernel $r_i$ tests only the client's actions, given the recorded replies. Neither it nor the conditional law of the client's result given $i,a,b'$ uses $x$. Independence of the tapes and induction through the schedule give the product. The assertions concern only positive-probability histories.

For each arm the posterior of its target given $X,R,A,B_j$ is proportional to $r_i(A,B_j)$ over $i$. Multiplying these normalized laws shows that
$$
             X\ \perp\ (I_1,\dots,I_t)\mid R,A,Y.                  \tag{2}
$$
This step survives adaptive queries. Conditional independence given $R,Y$ alone would generally be false.

Write $T=(I_1,\ldots,I_t)$ and $S$ for its distinct labels. The bits in $X_S$ are listed in increasing position order. By binary Fano and subadditivity, using the conditional client decoders on the individual arms,
$$
             H(X_S\mid T,R,A,Y)\le t h_2(\epsilon).
$$
One can use the ordered list with repetitions first and then remove repetitions. By (2), the chain rule and data processing,
$$
\begin{aligned}
 H(X_S\mid T,R,Y)+I(X;T\mid R,Y)
 &\le t h_2(\epsilon)+I(X;A\mid T,R,Y)+I(X;T\mid R,Y)\\
 &= t h_2(\epsilon)+b.                                             \tag{3}
\end{aligned}
$$
Thus selecting the requested positions according to the database after seeing the $B$ histories has a price in *the very same budget* as the bits still missing. One should not drop the second term on the left when using adaptive queries.

Clearly $b\le c_A$. For $W$, a single $A,B$ pair has mutual information at most $w$ with $X$ conditional on $R$. Reveal the independent user tape and index first. The two request streams are then determined by the reply streams in order, which proves this assertion even if the server coins are private. Given $X,R,A$ the $B_j$ are independent. Hence
$$
  b+W=I(X;A,Y\mid R)
   \le I(X;A\mid R)+t I(X;B\mid A,R)\le tw.                        \tag{4}
$$
This charges the *downloads*, not the number of possible prefixes in the interactive protocols. One can additionally use $W\le t(U_B+V_B)$.

## 3. From information to prediction on the true word

Let $p_i$ be the conditional probability assigned to the **actual value** of $X_i$ given $R,Y,X_1,\ldots,X_{i-1}$. It is a function of $X,R,Y$. Put $\ell_i=-\log p_i$. An inequality that avoids any independence of $T$ and $X$ given $R,Y$ is
$$
       \mathbb E\sum_{i\in S}\ell_i
       \ \le\ H(X_S\mid T,R,Y)+ I(X;T\mid R,Y).                    \tag{5}
$$
Indeed condition also on $T$. The expected loss of the old predictive law for bit $i$ given its prefix equals the entropy under the new law plus its relative entropy with respect to the old law. Sum over $i\in S$. For each fixed $T$ the first sum is at most the chain entropy of $X_S$, since it conditions on at least the earlier selected bits. Enlarge the sum of the nonnegative relative entropies to all $i$. It is exactly the conditional information in (5), by the chain rule for relative entropy. This also proves (5) with zero-probability assignments omitted.

Use the list $L_0=\{i:\ell_i<\theta\}$. For each position on this list the old conditional binary law has entropy at most $h_2(2^{-\theta})$. The chain rule for $H(X\mid R,Y)$ gives
$$
          \mathbb E|L_0|\le W/d_\theta.
$$
By (3)–(5), the expected number of distinct requested positions omitted from it is at most $(b+t h_2(\epsilon))/\theta$.

At a given $X,R,A$ the conditional target law can differ from uniform. Its mean TV from uniform is at most $\zeta_A$ by Bayes' formula, the triangle inequality to the average law and the fact that the common tape is in the view. Couple the $t$ labels conditionally to $t$ independent uniforms, with expected number changed at most $t\zeta_A$. Changing one entry loses at most one distinct label. The expected number of repetitions in the latter sample is at most $\binom t2/N$. These bounds prove the random-length version by exchangeability of the arms. To get a fixed length, keep the list if its length is at most $k$ and otherwise use the empty list. Markov's inequality gives (1). Equivalently the list of the $k$ largest posterior target probabilities does at least as well on average. No efficient list algorithm is assumed.

## 4. A communication consequence for ambiguous rows

Here is a way to price the obstruction without requiring the actual protocol to answer repeated queries. Suppose a statistic $Z=Z(X,R,A)$ and public distributions $\widetilde K_{X,R,Z}$ satisfy
$$
 \mathbb E\,{\rm TV}(K_{X,R,A},\widetilde K_{X,R,Z})\le\eta,\qquad
 \mathbb E\max_j\Pr(I=j\mid X,R,Z,B)\le \lambda/N .                \tag{6}
$$
The second experiment is a single ordinary retrieval. The first condition asks for approximate agreement of **unlabelled** rows, not agreement of query pairs for each target. The statistic can have arbitrary size. For instance it can group identical rows exactly. Given $Z,X,R,B_1$, sample all the other arms' B transcripts independently from $\widetilde K$. This loses at most $(t-1)\eta$ from the true joint law. Their simulated values now convey no further information on $I_1$. Consequently
$$
             P_t(k)\le k\lambda/N+(t-1)\eta .                      \tag{7}
$$
Even the random-length list works directly when $\eta=0$ and the posterior bound is pointwise. From (1) and (7), for $1-\zeta_A-h_2(\epsilon)\ge\delta>0$, there are constants $c_\delta,c'_\delta>0$ such that
$$
 \eta\le c_\delta/(1+c_A)\quad\Longrightarrow\quad
      (1+c_A)(1+w)\ge c'_\delta\,N/\lambda.                        \tag{8}
$$
To see this, fix $\theta$ sufficiently close to one to lose at most $\delta/8$ in the entropy term, take $t=\lceil 8(1+c_A)/(\delta\theta)\rceil$, and $k=\lceil 8t(1+w)/(\delta d_\theta)\rceil$. If either $t$ or $k$ already exceeds $\delta N/4$ the result follows with adjusted constants. Otherwise the remaining constant gap in (1) must be paid for by (7). One may replace $k\lambda/N$ in (7) by the mean mass on the best list for the given statistic. This is useful with statistical privacy at B. A constant statistic then has bound $k/N+\zeta_B$.

Thus it is not enough for a single true pair of histories to determine the target. Unlabelled correlations across the two servers must themselves carry nearly all the information on **which bit** if short communication is sought. For example, with $Z$ the exact probability row and vanishing leakage and error at subpolynomial cost, the target has conditional entropy $o(\log N)$ given $X,R,Z,B$, by (1), simulation and the list version of Fano (split on success, charging one bit and using $\log k$ on success and $\log N$ on failure). The power of (1) beyond this consequence is that only $t-1$ samples from the row, not a real-valued probability table, are needed.

Taking perfect secrecy of this entire $t$-tuple as an assumption would be a different and stronger privacy problem. Neither (6) nor such secrecy is automatic from the PIR definition. In particular (8) is **not** an unconditional asymptotic improvement.

## 5. Exactly what is new in the test

The information barrier for a **jointly private** batch with a private hint is closely related to [Ishai–Shi–Wichs, §5.1](https://opencryptology.org/2024/976.pdf#page=20). The need for the term $I(X;T\mid R,Y)$ and the log loss in (5) comes from testing arbitrary *nonprivate, data-dependent* tuples via true private single uses. The privacy of a whole batch would have made a random-chunk argument possible. See [PRIOR](PRIOR.md). The list is available to a server with the word. In the adaptive case deleting $X$ from its inputs is generally false, as the example in [BATCH](BATCH.md) shows.

## 6. A sharp test requiring only one-coordinate privacy inside the tuple

Here is a second form that avoids the constants of the list cutoff. It lets us compare directly to a communication bound with a short hidden packet. Let
$$
 \pi_i=\Pr(i\in S\mid X,R,Y),\qquad
 \Delta=\frac1t\mathbb E\sum_{i=1}^N (t/N-\pi_i)_+ .
$$
For the star experiment, if the posterior of one specified arm given $X,R,Y$ has mean TV $\eta$ from uniform, then $\Delta\le\eta+\zeta_A+(t-1)/(2N)$ by exchangeability and the earlier repetition estimate. For any $t$ **distinct** demands and any distribution of them, $\Delta$ is just the mean TV of a uniformly selected member of their set from uniform conditional on the visible record and word. They need not be independent of one another.

For $\psi(d)=d\log(2/d)$ on $0<d\le1$ and $\psi(0)=0$, one has
$$
          1\le b/t+W/N+h_2(\epsilon)+\psi(\Delta).                 \tag{9}
$$
Use the actual $\Delta$, or take a supremum over possible smaller deficits when substituting an upper bound (the function is not monotone near one). To prove it take a fresh independent uniform $J$. The weight $D_J=(1-N\pi_J/t)_+$ belongs to $[0,1]$ and has expectation $\Delta$. Before including this weight, $\mathbb E\,\ell_J=1-W/N$ and $\mathbb E\, 2^{\ell_J}\le2$, the latter by counting positive outcomes of a binary law. Weighted Jensen gives
$$
          \mathbb E\, D_J\ell_J\le
          \Delta\log\big(\mathbb E D_J2^{\ell_J}/\Delta\big)
          \le\psi(\Delta).
$$
The zero case is immediate. The left side of (5) divided by $t$ is at least $1-W/N-\psi(\Delta)$. This proves (9). In particular the entropy bound degrades continuously with *individual* leakage and makes no assumption of a private joint law.

A useful special case on the two-server side is a hidden initial A answer of $v$ bits on a **database-independent** request. Reuse it for $t$ distinct targets; allow fully interactive subsequent use of B on each one, with any coupling of user strategies independent of the data and of the servers' tapes. Choose or internally couple client tapes before the hidden answer, so it can be used with the actual instructions. Suppose no more contacts with A are needed. Charge $d$ total download from B through the batch, for example $d=tV_B$. For this experiment
$$
      \boxed{\qquad \frac vt+\frac dN+h_2(\epsilon)+\psi(\Delta)\ \ge\ 1 .\qquad}          \tag{10}
$$
Here $Y$ is B's entire transcript, and $\Delta$ uses that transcript with the word. The hidden A request can be arbitrarily long. The per-arm privacy guarantee alone does **not** impose $\Delta=0$. If B's usage is simultaneous, [BATCH](BATCH.md) needs just the names.

Proof of (10) in slightly more generality. Let $U$ be all initial client data and coins together with the distinct target tuple, before using B. Let $V$ be the server data including the full word and tapes. Assume $I(V;U\mid R)\le v$ initially. This holds since all client inputs other than the hidden answer were independent of $V$ conditional on $R$, and the answer has length $v$. Run any deterministic-after-tapes interaction with B. Each next bit is a deterministic function of one side's input, public data and the past. The chain rule, dropping that nonnegative bit of shared information at each step, gives
$$
 b'=I(X;U\mid R,Y)\le I(V;U\mid R,Y)\le v,\qquad
 b'+W= I(X;U,Y\mid R)\le v+d .
$$
For the second bound fix the client side first. The server's $d$ bits then determine the whole transcript. Since $T$ is in $U$ and the demanded bits can be estimated using $U,R,Y$, (3) holds with $b'$ replacing $b$. Apply (5) and (9). For $t\le N$, $b'/t+W/N\le v/t+d/N$ by the two bounds together. This proof also explains why adding $v$ to the numerator of the second term of (10) is unnecessary.

The same calculation covers a client who received a short correlated hint and then contacts only one server. In contrast to the information-theoretic comparison in [Ishai–Shi–Wichs, Theorems 5.1–5.2](https://opencryptology.org/2024/976.pdf#page=21), (10) uses only the inclusion chances for each position, allows bitwise error, and counts the **download** in the second term. The application here is the test of a single two-server protocol by reusing a hidden answer. It is not a claim about the storage or time of preprocessing nor a computational lower bound. With $v=d=0$ the absence of leakage alone does not give correctness. With trivial copying, $t=N$, a hidden answer containing the first $v$ bits and B sending the other $N-v$ bits attain equality for a uniformly permuted tuple, every seed correct. Thus the coefficients of the short initial answer and the download in (10) cannot be uniformly reduced.
