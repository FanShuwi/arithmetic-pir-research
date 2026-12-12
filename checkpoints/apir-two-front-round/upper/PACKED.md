# From a wide logical address to a short native message

## Statement

Write $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$. Let $P=P(n)\ge2$ be a uniformly polynomial-time computable integer with $\log P=o(a)$, including fixed choices. Consider the promise
$$
 F=\mathbb F_{p^e},\qquad p\le N,\qquad e\ge \lceil 2^{n/P}\rceil .
$$
Neither $p$, $e$ nor a basis is handed to the circuit. There are uniform polynomial-size one-round two-server protocols with one common deterministic answer circuit, arbitrary native records, and
$$
       \log_2 C = O(a\log(2P)).
$$
All four lengths are worst-case native field elements. Up to a finite initial segment the following two modes are available. Here $W\le 2^{O(a\log(2P))}$ is specified below.

| Mode | Left upload | Right upload | Left reply | Right reply | Maximum error per database and index | TV of left query | TV of right query |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hidden failure | 2 | 2 | $W$ | $W$ | $2^{-N}$ or less | 0 | 0 |
| Exposed index on failure | $n+1$ | $n+1$ | $W$ | $W$ | 0 on every seed | $2^{-N}$ or less | 0 |

One may swap roles. The second mode has statistical privacy. It does not give zero error and perfect privacy together. A finite initial segment can send constant queries and return both database copies. Fixing $P$ gives polylogarithmic total communication even at extension degree about $N^{1/P}$. Taking $P=a^2$ gives log communication $O(a\log a)$, with degree at least $2^{n/a^2}$. In either case $\log C=o(a^2)$ on this promise. There is no improved worst-field bound here.

Compare the [full relaxed protocol](../../apir-relaxed-ais-round/RESULT.md) and the [small-extension exception](../../apir-zero-joint-round/RESULT.md). Packing the direct length-$N$ bit mask into one element needs degree of order $N$. The new point is the **logical upload versus answer tradeoff** prior to packing. We use the same Moore idea on a much shorter, still quite wide, bit string. There is no gain claimed in the region where the direct packed protocol already costs a constant. The proof is for the full gate set of [AIS, Definitions 2.2–2.3](https://opencryptology.org/2026/1224.pdf#page=9). It charges neither a field basis nor an unbounded search as a free primitive.

## The logical tradeoff

Set $L=\max(P,L_0)$ for an absolute sufficiently large constant and $\ell=\lceil\log_2(2L)\rceil$. We first work over every $p\le N$ with no promise on $e$, with ideal independent uniform prime symbols available for describing the query law. Below we implement the law conditionally using bounded fair bits. For each prime the **entire** transmitted logical bit string of either party, including its role, has length $q$ satisfying
$$
        \log_2 q \ \le\ O(n\ell/L^2)+n^{o(1)}
        \ \le\ n/(2P).                                      \tag{1}
$$
The two answer lengths are bounded by
$$
 T_0=\left\lceil\log_2(L^{13}+1)\right\rceil,\qquad
 W=\sum_{0\le h<T_0}2^h\binom nh .                           \tag{2}
$$
The asymptotic constant in the first term of (1) is absolute. Increasing $L_0$ once works for every $P$. Unused slots are zero. The construction has perfect single-site privacy under this logical law and is correct at every logical seed. The data are never decomposed into base-field coordinates.

The two ingredients in the [local proof](LOCAL.md) are as follows.

* At large support we use a power-sum cancellation with a positive test degree. For odd characteristic this is the uniform-prefix and correction approach of [Ball–Podolskii–Prior, Sections 3–5](https://arxiv.org/html/2612.15483v1#S3). For $p>L^3$ we use the already proved [periodic version](../../apir-bpp-revision/PERIODIC.md). At odd $p\le L^3$ we combine a digit-gap flat extension with Walsh masks and use Frobenius on prime-valued hidden labels. At $p=2$ we use additive matching tables. The gap uses the flag argument of [Ragavan, Section 6](https://hexagonmath.org/2612.01006v2) as in the [native ternary construction](../../apir-char3-round/codes/TERNARY.md).
* At **every** later scale we use a zero-test-degree correction. Here the term refers to testing only the constant Walsh character. No division by a hidden bit is involved. It deletes at least one active block while never increasing the length of a hidden word. A large number of passes costs logical upload but does not enlarge the terminal answer exponent. The switch takes place after $O(\ell)$ splitting epochs, even if $a$ is arbitrarily large compared with $L$.

### Schedule and induction

A term has a physical set, intersecting $t$ nonempty blocks of the current partition, and a word of $H$ hidden letters, counted with repetition. Use a public grid of initial block width
$$
 b_0=2^{\lceil\log_2(n/L^c)\rceil},\quad
 c=2\ (p>L^3),\qquad c=8\ (p\le L^3).
$$
Ignore empty intersections. Write $V_0=\lceil n/b_0\rceil\le L^c+1$. Initially $H\le V_0$. Widths halve down to one. A split never changes a hidden word, and at most doubles the number of active blocks.

For the first $E=\lceil\log_2(V_0+1)\rceil+1$ widths use the following rule. There are enough widths for large $n$ since $\ell=o(a)$. A public threshold $T$ is a sufficiently large absolute multiple of $\ell$ in the large-prime case and of $p\ell$ in the small-prime case. Treat a count $t\ge T$ as active. One pass reduces the count on every surviving child by at least $t/8192$ in the large case, and at least $t/(512p)$ in the small case. It increases $H$ by at most $C t$ for an absolute $C$. Inactive terms are copied. Use $J=32768$ passes per width in the large case and $J=2048p$ in the small case. Thus at the start of consecutive widths,
$$
 V_{j+1}\le 2\max(V_j/4,T),\qquad V_j\le 2^{-j}V_0+ 4T.
$$
At the switch $t\le 5T$. On any path the sum of the counts during these passes is $O(J(V_0+E T))$. Thus the old and proposed hidden lengths, even counting a public evaluation with no retained child, are $O(L^2)$ in the large case and $O(L^{11}+L^7\ell^2)<L^{13}$ in the small case. These bounds close inductively, since the local lemmas need only these same caps on previous lengths. Constants in the large case can be fixed in advance using the count bound. A local computation is only applied when its hypotheses hold.

During the remaining widths including width one, switch to the second rule. At $t\ge T_0$ decrease $t$ by at least one with no increase of $H$. For instance $6(T+T_0)$ passes per width suffice, with integer thresholds. All terms end each such epoch with $t<T_0$, so the next starts with $t<2T_0$. At the last width only sets of fewer than $T_0$ individual positions remain. This proves (2) by the output rules in the local proof. In particular we do not stop at $O(p\ell)$ remaining positions.

### Logical bit and gate counts

The total number of simultaneous passes is $D=O((a+1)(J+T+T_0))=n^{o(1)}$, and the sum of the widths counted once per pass is
$$
  O((J+T+T_0)b_0)
  =\begin{cases}
      O(n\ell/L^2)&p>L^3,\\
      O(n\ell/L^5)&p\le L^3 .
    \end{cases}
$$
For odd $p$ the initial hidden label count is at most $n2^{b_0}$. At width $b$, every old label acquires at most $(1+n2^b)\lceil\log_2 p\rceil$ new bit labels for masks and itself survives. The sum of the bits for the masks over all passes is bounded by the final label count. The query also sends its $n$ input bits and its role. Log length is bounded by $O(b_0+\sum b+D(a+1))$. For the binary additive tables a query set is built by adjoining at most one current block per pass. There are at most $(1+n)^D$ such names, each table has at most $2^{\sum b}$ entries. These estimates prove (1). In particular a name's actual width is charged on every pass when bounding the upload.

Here and below, $L^{O(1)}a^{O(1)}=n^{o(1)}$. On one frequency and one old monomial, auxiliary tables, expansion of projected coefficients and branches of the local recursion cost at most $2^{n^{o(1)}}$ operations and produce this many children. This includes selecting actual positions, which costs at most $n^{O(H+t+1)}$ choices per local expansion in addition to the local tables. We do **not** raise the set of all possible hidden names to the power $H$. At a step one starts from the specific letters of the parent and only uses masks at the selected active blocks. The product of the local branching bounds across $D$ passes is still $2^{n^{o(1)}}$. Repeating for the $2^n$ initial frequencies, initial hidden expansion, database columns, all $p\le N$, and polynomial-time arithmetic on explicitly listed bits is polynomial in $N$. Enumeration from the root with no sharing suffices. The logical circuit may likewise generate all endpoint lookup operations in polynomial time. This step would fail for some much smaller block choices with $H$ growing as a fixed power of $n$.

### Compiling to native messages

Trial division up to $N$ and zero tests on the public integers $p\cdot1$ select the characteristic. All branch lengths, prime-field tables and guarded operations are generated from $1^N$. Take $Q=\max q$ over the finite prime list and both roles, padding each to exactly $Q$ bits, with $Q\ge2$. The generator can also check its integer size preconditions before building the large circuits. It can use the literal protocol in a finite exceptional prefix. For example bound $Q$ by $2^{\lfloor n/(2P)\rfloor}$ at generation and use the literal protocol if this stronger rounded test or a local feasibility test fails. There is ample slack in (1) for the rounding. The proof only needs existence of sufficiently large absolute constants, and local tables can be verified when generated.

Independently sample each requested uniform prime symbol by selecting the first valid integer in $[0,p)$ from $N+3+\lceil\log_2(S+1)\rceil$ independent $\lceil\log_2 p\rceil$-bit proposals, where $S$ is the number of symbols. Mark failure if any list is empty of valid proposals. This costs at most $2^{-N-3}$ in probability by a union bound. Conditional on success the whole tuple is exactly product uniform, including independence from fair-bit inputs used elsewhere. This is a fixed-size circuit, independent of the target.

Independently draw $N+3$ uniform native elements and choose the first $g$ satisfying $g^{p^j}\ne g$ for every $1\le j<Q$. Its degree over the prime field is at least $Q$. Each draw fails with probability at most
$$
 p^{-e}\sum_{j=1}^{Q-1}p^j\le p^{Q-e}/(p-1)\le1/2
$$
for large parameters on the promise. Mark failure if all draws fail. Compute the powers by successive $p$-th powering. Both failure flags are computed in advance independently of the index. On success transmit to each site
$$
                  (g,\ \sum_{j=0}^{Q-1} b_jg^j)
$$
for its own padded logical bits, including the role. These are **known bits**. The server recovers them by taking the first $Q$ Frobenius iterates of the packed value and solving the Moore system on $1,g,\ldots,g^{Q-1}$. A singular matrix would give a nonzero linearized polynomial of degree at most $p^{Q-1}$ vanishing on at least $p^Q$ points, impossible. Valid successful queries have $g\ne0$. This costs polynomial time and gates by pivoted elimination with zero tests and safe denominators. In all compiled subcircuits, even masked-out divisions can first replace a zero denominator by one. Nothing decodes the representation of an arbitrary record. The one common answer program reads the recovered role and selectors, carrying out the local database-linear computation.

On failure the hidden-failure mode sends $(0,0)$ to each server, with fixed replies and a default output. The exposed-index mode always pads both queries to $n+1$. On failure it sends $0$ followed by the index bits to the left and $0$ followed by zeros to the right. The same deterministic fail routine returns the indexed record in slot one. The client uses only the left reply in this case. This includes the all-zero field-random tape and every collection of rejected integer proposals.

The bit law at either site is index-independent conditional on success by the local prefix proof. The selected $g$ is independent of that logical law. The complete packed successful query, with all padding, therefore has TV zero separately at each server. The marker is disjoint from the successful support. Its event has probability $\delta\le2^{-N-2}$. Sending a fixed word there keeps both TVs zero and bounds the error for each fixed database and index by $\delta$. Sending the index there gives complete-query TV $\delta$ on the left for any two different targets, zero on the right, and correctness on every seed. All computations are unrolled, with worst-case lengths independent of the seeds.
