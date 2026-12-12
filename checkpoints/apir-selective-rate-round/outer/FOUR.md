# Four physical servers with the two-role Fourier lists

There is a faster application of exactly the same [short-response evaluator](../inner/EVALUATOR.md) if four physical sites are allowed. It keeps the server exponent of the **two-role** construction of [Henzinger and Ragavan, Section 6, Figure 4 and (15)](https://arxiv.org/pdf/2611.11859#page=23) up to $o(1)$ while reducing the traffic to $2^{O((\log\log n)^2)}$ bits. Pay for two copies of each logical site, at most $n+1$ stored bits on each of four physical sites. Privacy is against **one** physical server. There is no cryptographic assumption. All computation here is ordinary bit computation.

We give the details because the source takes a prime $p>d$ and sends the actual list. A composite ring with a fixed-length input packing, and generation of the compressed weights by a short client, need justification.

## 1. A dyadic identity

Take $d=4l+2$, $D=2^d$, and use binary vectors of length $d$ added by XOR. Let $|x|$ be weight, $\pi(x)=|x|\bmod2$, $Q(x)=|x|(|x|+1)/2\bmod2$ and $B_*(x)=x+\pi(x)\mathbf 1$. Then $Q(x+y)=Q(x)+Q(y)+B_*(x)\cdot y$ over $\mathbb F_2$. The map $B_*$ is self-adjoint and squares to the identity since $d$ is even. Write $\chi_w(x)=(-1)^{w\cdot x}$.

Define
$$
 G(x)=\prod_{j=1}^l\left(1-\frac{|x|+\pi(x)}{4j}\right)
     =(-1)^l\binom{(|x|+\pi(x))/4-1}{l},\qquad
 c_w=2^{-d}\sum_x G(x)\chi_w(x).
$$
These expressions in $\mathbb Q$ are all dyadic. For an integral upper argument this is ordinary integrality, including negative integers. For a half-integer, the numerator after clearing $2^l$ is a product of $l$ consecutive terms with step two. For every odd prime power $p^e$ at least $\lfloor l/p^e\rfloor$ terms are divisible by it, so the whole odd part of $l!$ cancels. Thus each $G$ has denominator dividing $2^{2l}$ and each $c_w$ denominator dividing $2^{d+2l}$. The weights have polynomial bit length in $d$. In particular the rational identities below hold in the ring $R=\mathbb Z/(2^B+1)$ of [the storage note](../storage/STORAGE.md) by reducing only **after** that cancellation, with $B=4\lceil\log_2(n+2)\rceil$.

There are at most $d+1$ different $c_w$, computable in $\operatorname{poly}(d)$ bit time. If $|w|=h$, the sign sum over words of weight $j$ is
$$
    \sum_s(-1)^s\binom hs\binom{d-h}{j-s}.
$$
Use $G$ at weight $j$ and sum over $j$. The client never generates $D$ coefficients.

The Fourier support is contained in
$$
      \mathcal W=\{w: |w|\le l\text{ or }|w|\ge d-l+1\}.
$$
Indeed $|x|+\pi(x)$ is affine in the single-bit signs and the sign of the full parity. A product of at most $l$ such signs gives a weight at most $l$, or the complement of a weight at most $l-1$. Thus $|\mathcal W|=\sum_{j\le l}\binom{d+1}j=2^{(h_2(1/4)+o(1))d}$. List the two tails directly. If $Q(x)=0$ and $x\ne0$, then $|x|$ is $0$ or $3$ modulo 4. In the odd case the complement still has positive weight $3$ modulo 4. In either case $G(B_*(x))=0$, whereas $G(0)=1$. This proves
$$
        \sum_{w\in\mathcal W}c_w\chi_{B_*(w)}(x)=[x=0]
                  \quad\text{if } Q(x)=0.                     \tag{1}
$$

## 2. Two sites per logical list

Use tables
$$
        T_t[z]=\sum_v X_v(-1)^{Q(z+v)+tQ(v)}\quad(t=0,1).
$$
A signed Walsh transform with permuted rows computes each table in $O(dD)$ ring operations by polarization. Choose $q_0$ uniformly with fair bits and $q_1=q_0+i$. The uncompressed rule is
$$
  X_i=\tfrac12\sum_{t=0}^1\sum_{w\in\mathcal W}
                  c_w(-1)^{Q(q_{1-t}+w)+tQ(i)}T_t[q_t+w].      \tag{2}
$$
To check it, fix $x=v+i$. The two signs multiplying $X_v$ differ by a factor $(-1)^{Q(x)}$ by polarization. If $Q(x)=0$, the sign at $t=0$ is $(-1)^{Q(q_0+v)+Q(q_1)}\chi_{B_*(w)}(x)$. Now use (1). At $v=i$ the outside sign equals 1.

Assign $t=0,1$ to two **disjoint** pairs. Reveal $q_t$ to its own pair. In (2) the sign factors as
$$
     (-1)^{Q(q_{1-t})+tQ(i)}\ (-1)^{Q(w)}\ \chi_{B_*(w)}(q_{1-t}).
$$
The client retains the first factor. For every successive block of $\lceil\log_2(d+2)\rceil$ bits, including the possibly short last block, it prepares the parities of $q_{1-t}$ with all local masks. There are polynomially many in $d$. The character is the product of at most $\lceil d/\lceil\log_2(d+2)\rceil\rceil$ such parity signs, one per block. Its support as a character of that bit dictionary is determined by $w$, independent of the private string.

The pair now evaluates
$$
     \sum_{w\in\mathcal W} [c_w]_R\,(-1)^{Q(w)}\,
                \chi_{B_*(w)}(q_{1-t})\,[T_t[q_t+w]]_R,
$$
with brackets denoting canonical representatives in $[0,2^B]$. Its absolute value is at most $2^d 2^{2B}$. Use the inner evaluator with its bound parameter set to $2B$, lift to the centered integer, then reduce into $R$ and finish (2). One term per listed $w$ suffices. Each physical site sees a uniform $q_t$ and one complete private evaluation name of conditional law independent of $q_{1-t}$. Fresh randomness is used. Correctness is exact for each seed. A server in each of the two pairs together could recover $i$.

## 3. Accounting

Partition the $B$-bit cells greedily into chunks with sizes $2^{4l+2}$, using at most 15 of each and fewer than four residual cells. Process chunks with $D\ge\sqrt n$ by (2). Store the $O(B\sqrt n)$ leftover bits literally on each site and use **one separate short evaluation in a designated pair** to retrieve one such bit, using the equality-selector rule in [the storage note, Section 4](../storage/STORAGE.md). For the dictionary one can always use $\lceil\log_2(n+1)\rceil$ bits of index with implicit zero padding. Omit this call for an empty tail. Query all chunks and the tail with dummy indices as necessary. This costs at most $n^{1/2+o(1)}$ tail work by streaming only actual records, and keeps the entire query at every server target-independent.

The single-table storage encoding in [Section 1](../storage/STORAGE.md) needs at most $n+1$ bits on each physical site including the literal leftovers. The preprocessing time summed over all four is $n\operatorname{polylog} n$. There are $O(\log n)$ chunks. For an inner pair with widths $(U^+,U^-,V^+,V^-)$ in bits, on its main chunk the two sites send and receive respectively $(d+U^+,V^+)$ and $(d+U^-,V^-)$. The tail omits the $d$ public bits. All lengths are fixed. Thus the four uploads, four answers and client work together are $2^{O((\log\log n)^2)}$ bits or bit operations. The summed online server work is at most $n^{h_2(1/4)+o(1)}$, where $h_2(1/4)=0.811278\ldots$. This is a communication tradeoff. The cited four-server result has a better server-time exponent with polynomial communication.
