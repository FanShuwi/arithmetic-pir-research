# Accessing two tables and paying for the extra bits

This note gives explicit storage and time bounds for [the triangular assignment](../outer/TRIANGLE.md). We count the entire persistent data structure at each physical server. No public parameter table depending on the database is free. Online computation uses a word RAM with $O(\log n)$-bit words. All bounds below allow polynomial factors in $\log n$ for multiword arithmetic. No computational assumption is made.

Write $n$ for the length of the bit database, $B=4\lceil\log_2(n+2)\rceil$, and $R=\mathbb Z/(2^B+1)$. Use $B$ bits per input cell, by embedding $[0,2^B)$ in $R$. Elements of $R$ can be sent in $B+1$ bits and 2 is invertible. This choice avoids any search for primes. Write $D=4^d$ for the cell count of a given chunk.

## 1. Direct three-server, two-private precursor

Partition $\lfloor n/B\rfloor$ cells into chunks of sizes $4^d$ with at most three per size, using base 4. Each server holds its one prescribed table on each chunk. The optional final fewer than $B$ bits are stored and sent in the clear for every query. Query one record in every chunk, using a fixed dummy target when unused and independent tapes everywhere. Indices within the final bits or the recovered $B$-bit record are never sent. The direct protocol uses $O(\log^2 n)$ bits per upload and $n^{\eta+o(1)}$ bits per answer and online work, including the client's reconstruction. Here $\eta=(h_2(1/3)+(2/3)\log_2 3)/2$. Pair privacy follows for entire queries by independence across chunks.

For completeness, the concatenation of all tables at a server needs at most $n+1$ bits with elementary local decoding. Suppose it has $m$ cells over $R$. If no value equals $2^B$, use a zero tag and store all cells in $B$ bits each. Otherwise pick a position $j$ of such a value, find one missing small value $c\in[0,m]$, and write a one tag. Omit position $j$, replace every remaining occurrence of $2^B$ by $c$, and put $(j,c)$ in a single $B$-bit header cell before the $m-1$ cells. Both integers fit by the choice of $B$. The decoder knows which position was omitted, and no original small cell equals $c$. This costs $1+mB$ bits and permits random access in $\operatorname{polylog}(n)$ time. It can be built by one scan and an occurrence array in $n\operatorname{polylog}(n)$ time. The same $n+1$ storage bound includes the trailing literal bits.

## 2. A structured simultaneous data structure

If both tables are needed at one physical server, copying them would pay twice for that chunk. We show that one can retain the original cells and add only $O(D^{1-\rho}\operatorname{polylog} n)$ bits, with explicit constant $\rho>0$. This first yields $n+o(n)$ storage. Section 4 removes the excess with a small separately served part of the input.

For $a,b\in\mathbb F_2^2$ put $Q(a)=a_1+a_2+a_1a_2$ over $\mathbb F_2$. Then
$$
 W[a,b]=-\tfrac12 (-1)^{Q(a+b)}
       =-\tfrac12 (-1)^{Q(a)+Q(b)}(-1)^{a_1 b_2+a_2 b_1}.
$$
Therefore any requested cell of $W^{\otimes d}X$ reduces to a cell of the $2d$-bit Walsh matrix times the input with column signs, by a public permutation of row bits and a known unit scale. The raw $B$-bit input cells remain accessible.

We use the typical-weight interpolation method of [Alman and Williams, *Probabilistic Rank and Matrix Rigidity*](https://arxiv.org/abs/1611.05558). We give the factorization and data structure explicitly to account for **both** preprocessing time and query work over the actual ring. Define
$$
 \tau=2^{-14},\quad \alpha=h_2(6\tau),\quad
 \beta=1-h_2(1/2-\tau),\qquad s=256 .
$$
For a $u$-bit Walsh matrix $H$ of size $L=2^u$, call a word typical if its weight is between $(1/2-\tau)u$ and $(1/2+\tau)u$, inclusively. Let
$$
          k=\lceil 2\tau u\rceil,\qquad t=\lfloor(1/2+\tau)u\rfloor .
$$
For sufficiently large $u$, take
$$
        P(z)=(-1)^k\sum_{j=0}^{t-k}(-2)^j\binom{z-k}{j}
             =\sum_{j=0}^{t-k}c_j\binom zj .
$$
The first formula agrees with $(-1)^z$ for every integer $k\le z\le t$. The binomial coefficients at negative integers are integers, e.g. $\binom{-m}j=(-1)^j\binom{m+j-1}j$ for $m>0$. The second expansion follows by finite differences at zero and has integral coefficients. The public computation takes polynomial time in $u$, and one reduces integer values into $R$ without dividing there by any factorial.

Write
$$
                          H=S+UV.
$$
Off the typical-by-typical rectangle let $UV$ equal $H$. This uses one channel per atypical output row, computed by a full transform followed by selection, and one channel per atypical input column, read directly and used only at typical rows. In the remaining rectangle put $UV[x,y]=P(|x\cap y|)$. Each subset $A$ of size at most $t-k$ supplies one channel
$$
 c_{|A|}[x\text{ typical}][A\subseteq x]\cdot
            [y\text{ typical}][A\subseteq y].
$$
This is an actual factorization, even over $R$. The total number of channels is at most $5 L^{1-\beta}$ by the two binomial tails for each side and the one low-degree tail. The map $V$ can be applied in $L\operatorname{poly}(u)$ ring operations by the Walsh transform, direct access, and subset zeta sums on typical inputs. All entries of $U$ are locally computable.

Any discrepancy $S[x,y]\ne0$ must have both words typical and $|x\cap y|<2\tau u$. Then
$$
       |y+\overline{x}|=u-|x|-|y|+2|x\cap y|<6\tau u .
$$
The addition inside the weight is XOR. A row of $S$ has at most $L^\alpha$ entries. They can be listed by a Hamming ball search with local tests, or even by a scan of all $L$ words in a **single block**. To apply $S$ to an entire vector one can subtract $UV$ from $H$ in near-linear time. Apply the transpose zeta operation to the weighted subset channels, a full transform of the atypical input part, and the atypical row outputs, respecting the same row masks.

## 3. Why a requested cell is cheap

Split the $2d$ Walsh coordinates into $s$ blocks with lengths differing by at most one. Use the preceding factorization for each. There is a telescoping identity
$$
 \bigotimes_{h=1}^{s} H_h
 =\bigotimes_{h=1}^{s} S_h+
 \sum_{j=1}^s
   \left(\bigotimes_{h<j} S_h\right)\otimes(U_j V_j)
                        \otimes\left(\bigotimes_{h>j} H_h\right).
$$
Alongside the raw data, store the following $s$ auxiliary arrays on the column-signed input $X'$:
$$
           Z_j=(I_{<j}\otimes V_j\otimes H_{>j})X'.
$$
Their total length is $O(D^{1-\beta/s})$ cells. Compute the arrays by ordinary one-axis operations on all fibers using the algorithms above, in $D\operatorname{polylog}(n)$ time for the fixed $s$. No dense factor multiplication is required. The already transformed suffix in $Z_j$ matters.

For a specified output row in the $j$-th summand, the suffix coordinates of $Z_j$ are fixed to the requested suffix. Enumerate a product of sparse prefix row supports and a single row of $U_j$. This costs at most $O(D^\alpha D^{1/s})$ cell operations for that summand. The all-$S$ tensor costs at most $D^\alpha$ operations using the raw signed data. Even scanning the $s$ separate local matrices' requested rows once to build lists is within this bound. Thus the cost per requested cell is $O(D^{\alpha+1/s}\operatorname{polylog}n)$ including arithmetic and local listing. Unbalanced small dimensions can be treated directly, and all bounds are asymptotic.

For clarity, $\eta<0.988$, $\alpha<0.0048$ and $1/s<0.004$. Hence
$$
           \eta+\alpha+1/s<0.997,\qquad \rho=\beta/s>2^{-35}.
$$
For example $\beta\ge2\tau^2/\ln 2$ follows by the second derivative of binary entropy, and the two upper estimates follow by substitution or by [the rational log brackets](bounds.py). Constants here are deliberately conservative. The extra data structure is useful because the **sum** of the list exponent and the per-cell exponent is less than one. A small factorization rank alone would not prove this.

## 4. A short stripe of the database pays for the redundancy

Set $\zeta=2^{-40}$, $r=\lceil n^{1-\zeta}\rceil$. Use the first $B\lfloor(n-r)/B\rfloor$ bits as candidate main cells, split the count in base 4, and retain chunks with $D\ge\sqrt n$. Put every leftover bit in the tail. There are $O(\log n)$ main chunks, each has $d=\Theta(\log n)$, and the tail length is
$$
           r'=r+O(B\sqrt n)=n^{1-\zeta}(1+o(1)).
$$
Ceilings of the fixed rational power can be computed by integer comparison in $\operatorname{polylog}(n)$ time with a very large absolute constant. A dyadic upper rounding with the same order also works. Any bounded prefix can use the literal database at all servers, constant queries and full download.

Run the [pair assignment](../outer/TRIANGLE.md) on each main chunk. Each server can store the raw main bits and auxiliary arrays of Section 3, using at most $n-r'+O(n^{1-\rho}\operatorname{polylog} n)$ bits total. Only $B,C$ in that assignment need both views. The bound also works for the server called $A$. The letter $B$ for a server in that assignment is unrelated to the input cell width.

Split the tail into three pieces of sizes differing by at most one. Replicate one on each of the three pairs. Each server holds at most $2r'/3+2$ additional bits. Since $\rho>\zeta$, the total persistent storage at any one server is bounded by
$$
       n-r'/3+O(n^{1-\rho}\operatorname{polylog}n)+2
                      \ \le\ n-r'/4\ < n
$$
eventually. The layout is public and client independent. All data-dependent information has been charged. This uses the preprocessing model in which the old input can be discarded and server tables can differ.

For each tail pair run the [same two-site evaluator](../inner/EVALUATOR.md) on its raw bits. To spell this out, pad the bit index of a piece of length $L$ to $d=\lceil\log_2(L+1)\rceil$ bits. Split the index into $m=\lceil d/\lceil\log_2(d+2)\rceil\rceil$ successive blocks. The client makes one bit $[v_j=w]$ per index block $j$ and all its possible values $w$. This dictionary has polynomial size in $d$. For every database bit its equality selector is the product of its $m$ indicated local bits. Expand the product into at most $2^m$ Walsh characters. Evaluating the weighted sum recovers the requested bit as the integer 0 or 1. The time per stored bit is $2^{o(d)}$ and no precomputed tail tables are required. The total tail cost is $n^{1-\zeta+o(1)}$ and each tail query and reply needs $2^{O((\log\log n)^2)}$ bits. This direct argument avoids substituting a constant-exponent overhead that could be larger than $\zeta$.

Independently query all chunks and all three tail pieces with a fixed valid dummy index when unused. The real logical choice of a chunk, a record and a bit is local to the client. Each call is made with its full fixed lengths. The joint distribution at any one server is a product of target-independent laws. All calls are exact for every fair tape. One exchange suffices. The maximum storage above is for persistent data, as in [Henzinger and Ragavan, Section 4.1](https://arxiv.org/pdf/2611.11859#page=18). The online algorithms may use temporary work space. For example single-cell evaluation can stream sparse prefixes one tuple at a time, the Walsh compiler can traverse one recursion path at a time and the tiny tail uses no online array of its own length.

## 5. Explicit accounting

For one main chunk let $(U_t^+,U_t^-,V_t^+,V_t^-)$ be the two queries and two answers of its inner call, with $+$ translated and $-$ raw, measured in bits as in [Section 5 of the evaluator](../inner/EVALUATOR.md). The global parameters, all $q_t$ lengths $2d$, the dictionaries and the trial cuts' list sizes are fixed before query generation. Orient each physical pair in the displayed order. Then the two message lengths of a physical server $P$ on that chunk are
$$
  \sum_{t:P\in t}(2d+U_t^{\operatorname{role}(P,t)}),
  \qquad
  \sum_{t:P\in t} V_t^{\operatorname{role}(P,t)} .
$$
Here $P\in t$ denotes membership of that server in the pair assigned to role $t$. Sum over all chunks and add the same expressions for the two incident tail calls, omitting $2d$ there. Neither a cut choice nor a request-dependent list name is uploaded later. The result bounds each of the three uploads, each of the three replies, their sum and the client computation by $2^{O((\log\log n)^2)}$. There are no uncounted private keys or client hints.

The main online work is at most $n^{\eta+\alpha+1/s+o(1)}$. The tail dominates the proved worst bound, $n^{1-\zeta+o(1)}=n^{1-\Omega(1)}$, including the cost of all communications. Equivalently the larger, simpler storage option (both views on the servers requiring them) has work $n^{\eta+o(1)}$ and at most $2n+O(1)$ persistent bits per server. Preprocessing takes $n\operatorname{polylog}(n)$ deterministic time. The constants are very large. This is an asymptotic separation, with no practical-size claim.
