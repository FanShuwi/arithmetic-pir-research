# A download versus probes bound with arbitrary server preprocessing

All logarithms are binary. Write $X\sim\mathrm{Unif}(\{0,1\}^n)$. The client has no database advice. In one round it sends two queries, using coins independent of $X$, and receives two local answers. The left server is unrestricted apart from a fixed-width answer of at most $b$ bits. The right server knows the database only through a string of length $S=n+r$, $r\ge0$. It can compute anything on the query, and probe that string **adaptively**. There is no linearity, invertibility, time, upload or right download condition. Independent server coins and even server-side correlated preprocessing and answering coins independent of client and data can be exposed as an auxiliary variable $C$ in the proof. No hidden database-dependent advice is free. Programs and all public parameters are fixed independently of the data. Preprocessing is server-side only. We take the client's randomness independent of server coins. Each site's full query has pairwise TV at most $\eta_L,\eta_R$ across indices. The mean error on the uniform database at each index is at most $\epsilon\le1/2$.

Let $K$ bound the expected number of distinct **bit positions** read on the right under the uniform database and one fixed reference target. For any integer $0\le m\le S$ set
$$
           \gamma=\max(0,1-mK/S-\eta_L-\eta_R).
$$
Then
$$
\boxed{\quad b+n h_2(\epsilon)
      \ \ge\ \gamma\,[m-r+\log_2\gamma]_+ .\quad}                 \tag{1}
$$
Use zero if $\gamma=0$. For a worst-case probe budget $K$ one can replace $1-mK/S$ by $\binom{S-K}{m}/\binom S m$. With fixed-width $w$-bit cells the statement also holds with $S$ in cells in the probability expression, and $mw-(wS-n)$ in place of $m-r$. In a word RAM, a single $O(\log n)$-bit read costs at most $O(\log n)$ bit probes. For variable length strings of maximum length $b$, $b+1$ is sufficient on the left.

This proof is inspired by cell sampling and random access coding. The point is to add conditional information demands against **the same** answer, including when the set of available decoders depends on the stored data.

## 1. Expose the right table except for an erasure

Draw a uniform $m$-set $J$ of right bit positions independently. At the reference target the chance of missing $J$ is at least $1-mK/S$ by the union bound over the actual path, including paths selected adaptively. With a worst-case integer cap $K\le S$, count the sets disjoint from that path instead. Fix one $J$ attaining at least the average. Put $Z$ equal to all $S-m$ other bits, and $V=(C,Z)$. Given $V$ and a right query, one can simulate the entire right computation until the first probe to $J$. Whether it misses $J$ is determined by $V$ and the query. If it misses, the exact reply is known. Write $p(v)$ for its reference miss probability at $V=v$.

Couple the client tapes for all $n$ targets to a common left query $Q^*$ with the reference law. For each target $i$ couple its left query maximally to $Q^*$ and draw its full tape conditionally on its left query. These couplings can be glued by drawing independently given $Q^*$. Let $T$ contain the whole collection and $Q^*$. It is independent of $(X,V)$. Every individual tape still has its genuine distribution. All client coins, including any decoding coins, may be sampled on the tape. A left match fails with probability at most $\eta_L$. Put
$$
 G_i=\{Q_L^i=Q^*\text{ and the right path on }Q_R^i\text{ misses }J\}.
$$
This event is determined by $V,T$. Because right TV controls every set of right query names, including the miss set at each fixed $v$,
$$
 g_i(v):=\Pr_T(G_i\mid V=v)\ge p(v)-\eta_R-\eta_L.
$$
This uses privacy of the original marginals. It never assumes that the right query is private **conditioned on the left query**. For $g(v)=\min_i g_i(v)$ we have $\bar g=\mathbb E g(V)\ge\gamma$. This is a minimum of probabilities. There need not be a single choice of tapes on which all $G_i$ occur.

## 2. Add the demands on the common left reply

Give the analyst the answer $A$ to $Q^*$, using the same left coins for each hypothetical target. Define $h_i(v)=H(X_i\mid X_{<i},V=v)$, averaged over the prefix at $v$. By the chain rule and nonnegativity applied at each fixed $v,t$,
$$
\begin{aligned}
 b&\ge I(X;A\mid V,T)\\
 &\ge\sum_i\mathbb E_{v,t}\,\mathbf1_{G_i(v,t)}
 \bigl(h_i(v)-H(X_i\mid A,X_{<i},V=v,T=t)\bigr)\\
 &\ge\mathbb E_v\,g(v)H(X\mid V=v)-n h_2(\epsilon).             \tag{2}
\end{aligned}
$$
On $G_i$, the true client decoder can be run with $A$ and the simulated right answer. If $E_i$ is the bit error of that individual **honest** execution everywhere, then the subtracted entropy on $G_i$ is at most $H(E_i\mid V=v,T=t)$, since the bit is the estimate XOR the error. Dropping the indicator from this error entropy and averaging costs at most $H(E_i)\le h_2(\epsilon)$ per index. This also explains why neither adaptivity nor correlations among the simulated tapes require independence of the bits after revealing $Z$.

## 3. The weighted entropy cannot concentrate on exceptional tables

Thin with an independent coin, keeping $v$ with probability $g(v)$, and write $G$ for acceptance. For $\bar g>0$,
$$
 \mathbb E_{v\sim V}\big[g(v)H(X\mid V=v)\big]=\bar g H(X\mid C,Z,G=1).
$$
For each fixed $c$ with positive acceptance probability $p_c$, no database has conditional probability above $2^{-n}/p_c$ given $c,G=1$. Thus
$$
 \bar g H(X\mid C,Z,G=1)
 \ \ge\ \bar g(n-(S-m))+\mathbb E_C\,p_C\log p_C
 \ \ge\ \bar g(m-r+\log \bar g).
$$
The first step charges all unrevealed information in $X$ after subtracting at most $S-m$ bits **for the revealed string**. The second uses convexity, with $0\log0=0$. The positive part multiplied by its probability is monotone on $[0,1]$. Together with (2) this proves (1). Replacing the weighted entropy by the product of two expectations without this argument would be invalid for irregular nonlinear storage.

## 4. Consequences

With perfect privacy put $k=\max(1,K)$ and $m=\lfloor S/(2k)\rfloor$. Then
$$
                  k\,(2b+2n h_2(\epsilon)+r+2)\ge S/2.            \tag{3}
$$
For TV sum at most $1-c$ for a fixed $c>0$, $m=\lfloor cS/(2k)\rfloor$ yields the same order with constants depending on $c$. In particular, with negligible error and $r=n^{o(1)}$, a subpolynomial opposite download requires $K\ge n^{1-o(1)}$. This excludes two servers at $n+1$ bits per server with **both** $n^{o(1)}$ total communication and $n^{1-\Omega(1)}$ worst online time, even if the two tables, the queries and both answer algorithms are redesigned. For $r=O(1)$ and maximum online RAM work $T$ including writing both answers, $(T+1)^2\log^2 n=\Omega(n)$ for negligible error. The square-root barrier here allows logarithmic factors in word operations. It is not a bound at arbitrary $n^{1+o(1)}$ storage.

The proof also applies to $s\ge2$ servers private against every $s-1$ by grouping the other $s-1$ into the left site. Charge the sum of their answer lengths and their **joint** query TV. Separate one-site privacy is insufficient for this grouping. The three-site short-communication protocol in [the report](../RESULT.md) deliberately only protects one site. Its two-collusion precursor sends polynomially many bits.

For $n$ independent uniform $q$-ary records replace the proof's $n$ bits of initial entropy by $n\log q$ and the total Fano charge by $n(h_2(\epsilon)+\epsilon\log(q-1))$ for $\epsilon\le1-1/q$. If storage is counted in $q$-ary cells, revealing $S-m$ of them costs $(S-m)\log q$ bits even for a non-power-of-two alphabet. This is a native-alphabet tradeoff with a storage and probe hypothesis. Unrestricted replicated PIR can read the entire database.

## 5. A bounded-error variant

Here take deterministic tables and servers and error at most $\epsilon$ for each **individual** database and target. The same argument allows fresh online coins in each repetition if the worst-case error bound holds after freezing any preprocessing coins. Put $\delta=1-\eta_L-\eta_R-2\epsilon>0$ and take $m=\lfloor\delta S/(4k)\rfloor$. For the chosen erasure, at least half the mass has $p(v)\ge1-\delta/2$. At such a database, for each $i$ score a matched miss by $+1$ for a correct estimate and $-1$ for a wrong one, and other events by zero. The conditional mean is at least $\delta/2$, by the worst-case error bound on the genuine tape, without conditioning the error on the miss. With
$$
 L=\left\lceil 8\ln(4n)/\delta^2\right\rceil
$$
independent coupled experiments, Hoeffding and a union bound make all $n$ scores positive with probability at least $3/4$. The analyst can use the majority of the available estimates without knowing which scores were negative.

Freeze the coupled tapes so that at least $3/8$ of all databases are reconstructed from $Z$ and those $L$ common left answers. Thus $Lb+S-m\ge n+\log_2(3/8)$. In particular $k(Lb+r+3)\ge\delta S/4$. This is a proof by an auxiliary code, with no repetition or change to the PIR being bounded.

For a deterministic **binary linear** right encoding one can avoid the logarithmic repetition loss. Choose $n-\operatorname{rank}(\mathrm{Enc}_{\bar J})\ge m-r$ fixed coordinates forming an information set of the kernel. Conditional on any revealed string they are independent fair bits. If $m>r$, take exactly $m-r$ of them. Thin each available decoder to probability $g(v)$ given $v$, independently of the database given $v,T$. The event can be included in the conditioning in (2). The error mass on this event for one bit is at most $\epsilon$ in total. Concavity bounds its entropy charge by $\bar g\,h_2(\epsilon/\bar g)$ for $\bar g>2\epsilon$. Hence if $\gamma>2\epsilon$,
$$
 b\ge (m-r)\gamma(1-h_2(\epsilon/\gamma)).
$$
This last improvement needs the information set. Equations (1) and (3) and the deterministic bounded-error code do not.
