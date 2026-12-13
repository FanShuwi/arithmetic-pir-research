# Truncating the actual pad tree by the *sum* of digit positions

This is a statistical-privacy variant of the ordinary bit PIR in [Ball, Podolskii and Prior, Sections 3.1–3.2 and 6, Theorems 11 and 22](https://arxiv.org/html/2612.15483v1#S3.SS2) (BPP). Its two downloads are unchanged. The saving is on the actual number of **transmitted** query words. It is significant for their long prime encodings but does not improve the order of log communication or approach the best constants in this repository. [PAD-WORDS](PAD-WORDS.md) explains why even arbitrary implicit generation of essentially the same two trees cannot go much further.

## 1. Interface and parameters

Take a bit database on $N=2^n$ points, padding with zeros to the next power as necessary, $a=\log_2 n$. Two noncommunicating servers each hold the whole database. All four widths below are worst-case bit counts for one simultaneous round. Use the original BPP odd prime $4n<p\le2^n$, $w=\lceil\log_2p\rceil$, $R=\lceil128\ln n\rceil$ and $t_*=128(\lceil\log_2 n\rceil+2)$. We only use sufficiently large $n$, so $R<n$. The original exact identity is
$$
        X(x)=a_X(\tau)+\langle c_X(\rho),\chi(u)\rangle
                    \quad\text{in }\mathbb F_p                       \tag{1}
$$
for **every** $x$ and seed $\rho$. Its two message names are the prefix $\tau=(u,V)$ on the left and seed $\rho=(\alpha,B)$ on the right. Here $\alpha$ consists of $n$ uniform bits and $u=x\oplus\alpha$. The full tables are organized in a rooted forest.

* Each initial bit $\alpha_j$ is a root. At each stage each existing bit label gets $n$ new word nodes, one per player $i$, with seed value $B_v\in\mathbb F_p$ and prefix value $V_v=B_v+(-1)^{u_i}\gamma_v$. The incoming bit $\gamma_v$ is either the root or a selected bit of the **parent's true seed value** in its ordinary $w$-bit encoding (not a bit of the prefix).
* Each new word creates $w$ bit labels retained along with the old labels. A path to a word of depth $d$ chooses $d$ increasing stages, a root, $d$ players with repetition, and $d-1$ digit indices $k_1,\dots,k_{d-1}$, least significant first, starting at 0. Its cost for the truncation test is $S=\sum k_j$. The full number of words is
$$
               L=n^2\sum_{j=0}^{R-1}(1+nw)^j.
$$

Without truncation the two uploads have $n+Lw$ bits each. Write $D=\sum_{j<t_*}\binom nj$. The stated BPP downloads have $w$ and $Dw$ bits. No hypothesis on termwise behavior of the coefficients of the replies will be used. The only property of the downloaded expressions required here is (1). In particular the new shorter queries do not assume that (1) is a formal identity on arbitrary inputs to the hidden monomials.

## 2. The retained tree and its two local completions

Fix any positive integer $c$. Use
$$
      T=cn+\lceil\log_2(8L)\rceil+2R,\qquad
      \mathcal P=\{v:S(v)\le T\},\qquad K=|\mathcal P| .
$$
This is a public prefix-closed forest including every first-generation word. Choose the $B_v$ on $\mathcal P$ independently uniformly, and use **zero** on every omitted node, including all descendants of omitted nodes. Form $V$ by the original formula. Send $\alpha,B|_{\mathcal P}$ to the right and $u,V|_{\mathcal P}$ to the left.

The right completes its own tree exactly by zeros. To complete the left tree, *pretend the root bits are all zero*. Starting from the transmitted $u,V|_{\mathcal P}$, invert the triangular rule on this forest with those roots. It yields pads $\widehat B$ there. Use zero pads elsewhere. Compute the omitted prefix words from $u$, these pads and the same zero roots. The left can do this with no additional information. This prescription may give the wrong omitted prefix. In particular merely dropping the remaining coordinates and declaring both sides zero would be unjustified.

An exact-correctness option uses $n+1$ further fixed upload bits on the left. The client runs the very same local completion and compares it with $V$. On a mismatch send a flag 1 and the target in the additional slots. In that case the left returns $X(x)$ padded to $w$ bits, and the client ignores the other answer. Otherwise send $0^{n+1}$ and use (1). The right is never told the flag. Without this option use (1) directly on the two completions, returning the bit by a fixed map that preserves 0 and 1. All other computations of the answers are exactly the original BPP routines.

## 3. Failure probability and full views

Fix a target and condition on $\alpha$, hence on $u$. At each retained node the discrepancy of the two pad reconstructions is
$$
              \widehat B_v-B_v=(-1)^{u_i}(\gamma_v-\widehat\gamma_v).
$$
The shift is determined by earlier nodes, independently of the uniform $B_v$. If it is zero all digit differences at this node vanish. For a shift of either sign by one modulo $p$, digit $k$ changes on at most $\lfloor(p-1)/2^k\rfloor+1$ words by counting transitions and the wrap around the prime. Its probability is at most $2\cdot 2^{-k}$ since $2^k<p$. Thus the probability of a difference of incoming bits at a first omitted word at depth $d$ is at most
$$
                            2^{d-1-S(v)} .
$$
Multiply the bounds using successive conditioning **on that single path**. There is no independence claim between paths, siblings or digits. If every first omitted word receives the right incoming bit, then all omitted prefixes agree, since below the boundary both completions use zero seed values. A union bound gives
$$
                      \eta\le L\,2^{R-T}\le 2^{-cn}/8.          \tag{2}
$$
This holds for each target without any restriction on the database.

With exact uniform prime sampling the right query does not depend on the target. The left core $(u,V|_{\mathcal P})$ is uniform by triangular inversion for each target, even though the full completed table need not be uniform. Without the flag the TVs of both servers are 0 and the per-target per-database error is at most $\eta$. With the flag every seed is correct, and the left view is within $\eta$ of the common experiment always appending zeros to the uniform core. Pairwise left TV is at most $2\eta$, right TV zero. These are full-view estimates at fixed database, since both servers' local procedures are deterministic. Timing is fixed or padded. The exceptional index is explicitly paid for and its disclosure is included in the TV.

Exact uniform prime sampling uses expected finite fair-bit time. A bounded-time version samples the entire $K$-word tuple as one integer modulo $p^K$ from $\lceil K\log_2 p\rceil+cn+4$ independent fair bits, with independent uniform $\alpha$. Its distance to the ideal sample is $\nu\le2^{-cn}/16$ by counting preimages. The ceiling can be computed by the bit length of $p^K-1$. The right view is still independent of the target. For the left add at most $2\nu$ to the pairwise TV. Add at most $\nu$ to the error without fallback. With fallback the error remains zero. All four estimates meet the specified inverse-power goals. For arbitrary $N$, using $n=\lceil\log_2 N\rceil$ makes $2^{-cn}\le N^{-c}$.

## 4. Four physical messages and size estimate

Let $b_0$ be $0$ or $n+1$ according to the choice of fallback. In order left upload, right upload, left reply, right reply the sizes are
$$
               n+Kw+b_0,\quad n+Kw,\quad w,\quad Dw.               \tag{3}
$$
A finite sum for $K$ is
$$
    K=\sum_{d=1}^R n^{d+1}\binom Rd
       [z^{\le T}](1+z+\cdots+z^{w-1})^{d-1}.
$$
Here $[z^{\le T}]$ sums the coefficients through degree $T$. By stars and bars the last factor is bounded above by both $w^{d-1}$ and $\binom{T+d-1}{d-1}$. For $d=R$ it is bounded below by $\min(w,1+\lfloor T/(R-1)\rfloor)^{R-1}$ just by a cube. In the upper bound use $\binom{T+d-1}{d-1}\le\binom{T+R-1}{R-1}$, $n^{d+1}\le n^{R+1}$ and $\sum\binom Rd\le2^R$. As $T=cn+O(a^2)$, for fixed $c$ this gives
$$
        \log_2 K=(R+1)a+(R-1)\log_2\min(w,n/R)+O_c(R).            \tag{4}
$$
In contrast $\log_2 L=(R+1)a+(R-1)\log_2 w+o(1)$. In the long-prime regime $w=\Theta(n)$,
$$
   \log_2 K=2Ra-(R-1)\log_2 R+O_c(R),\qquad
   \log_2 D=128a^2-128a\log_2 a+O(a).
$$
Since $2R/a\to256\ln2>128$, uploads dominate both totals. Thus the total bit bill in this comparison falls by a factor $2^{R\log_2 R+O_c(R)}$. This is a comparison to the literal BPP implementation **at the same long prime**. Such primes are available, for instance by [their proof of Lemma 5 and Remark 20](https://arxiv.org/html/2612.15483v1#S4) excluding fewer than $2^{n/2+1}$ bad primes among $4n<p\le 2^n$ while at least $2^n/(2n)-4n$ primes are in the interval. Excluding also $p\le2^{3n/4}$ still leaves a good prime for all large $n$. No assertion about the first good prime or its optimality is needed. For shorter primes there may be no saving at all, and the earlier [shared-stage protocol](../pir-shared-stage-round/RESULT.md) is much better asymptotically even in its main constant. Formula (4) is still quadratic in $a$ on the log scale.

Both sides can expand the original tables for local computation. BPP Section 6 supplies $2^{O(n)}$ generation and server time. One may enumerate additional primes through $2^n$ in the same polynomial-in-$N$ budget. The client needs at most $2^{O(a^2)}$ online bit operations and workspace including naive manipulation of the whole tape, verification of the omitted boundary and initial unranking, with public parameters available. The upper time and space bounds may also simply be taken as polynomial in $N$ for all parties including public generation. No database preprocessing, computational assumption, extra server, amortization across users or free exchange of messages is used.
