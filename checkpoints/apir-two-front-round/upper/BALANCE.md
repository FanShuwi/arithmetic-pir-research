# Exact correction by the degree of one native sample

This is an additional result for the full AIS gate set. The extension degree can be unknown to every party. The proof treats **actual query names**, including the joint distribution of tags and packed strings.

## The compiler

Let $n=\lceil\log_2 N\rceil$, $N\ge2$. Suppose the client can construct a logical protocol with the following features.

1. Its complete site strings have Boolean spellings of length at most $Q$, including any role, with $Q\ge16n$ and $Q=\mathrm{poly}(N)$. Its common padded answer bound is $W\ge1$. On target-independent successful fair tapes the logical marginal law at each site is index-independent. On each such tape the client recovers the native record. No representation of database elements is used.
2. Success is decidable by the client, the number of all and of successful tapes, $F_0,A$, is computable as integers of polynomial bit length, and $1-A/F_0\le2^{-N-16n}$. The event and its probability are independent of the native samples used below. A truly exact logical bit sampler has $F_0=A$. The [unbalanced construction](PACKED.md) satisfies this requirement by increasing its rejection cap to $N+16n+2+\lceil\log_2(S+1)\rceil$. With $S$ masks each having $k$ proposals of $b=\lceil\log_2 p\rceil$ bits, the valid count per mask is $2^{bk}-(2^b-p)^k$. Unrestricted bits multiply both counts equally.
3. The logical computation uses the base characteristic $p\le N$ and works in every designated extension. Its circuits and generation are polynomial in $N$.

Fix a public polynomial bound $E\ge\max(Q,4N)$. The new four fixed widths can be taken as
$$
                       (n+3,\ n+3,\ W+1,\ W+1).                    \tag{1}
$$
For **every** extension of degree $e$ between $Q$ and $E$, the protocol has both perfect complete-query privacy separately at each site and every-seed zero error. It needs neither the number $e$ nor a representation of the extension. The same circuit is zero-error also outside this degree interval and has statistical distances at most $2^{-N}$ for $e>E$. Below $Q$ there is no privacy guarantee. We only claim the result on the promised characteristics.

### Two visible types of queries

Sample one independent uniform $g$ in the native field. A *packed* query contains $g\ne0$, the logical word packed in base $g$ as in [PACKED.md](PACKED.md), and an additional tag in $\{\bot\}\cup[N]$ spelled in $n+1$ bits. The common server returns the logical answer plus one slot giving $X_j$ at tag $j$ and zero at tag $\bot$. An *explicit* query instead has two zeros and a visible tag from the same list. It supplies only that extra slot and zeros elsewhere. The marker and all padding are charged in (1). On a pair of packed queries the client uses ordinary logical recovery. On every other pair at least one explicit or extra slot will give its target, and the client knows which. This includes the entire all-zero native random tape.

Write $M_d$ for the number of elements of exact degree $d$ in $\mathbb F_{p^d}$. Compute them recursively by
$$
              \sum_{d\mid j} M_d=p^j .
$$
In extension degree $e$, the number of elements of exact degree $d$ is precisely $M_d$ when $d\mid e$ and zero otherwise, by the subfield lattice. Say the tape fails if either the fair sampler fails or $\deg(g)<Q$. The number of failing pairs of $g$ and fair tapes in degree $j$ is
$$
 B_j=\sum_{d\mid j,\ d<Q}M_d,\qquad
 R_j=F_0 B_j+(F_0-A)(p^j-B_j).
$$
For $1\le d\le E$ define signed integers $s_d$ by the triangular equations
$$
            \sum_{d\mid j}s_d=[j\ge Q]R_j \qquad (1\le j\le E).
                                                                    \tag{2}
$$
In particular $s_d=0$ for $d<Q$. The right side uses would-be ambient degrees $j$ in the **generator**. At run time the client only learns the degree of the sample up to the cutoff $E$, by testing $g^{p^j}=g$ for $1\le j\le E$, with one class for larger degrees.

Draw independently one uniform integer slot in $[0,H)$ for a power of two $H$. Choose
$$
 G=\prod_{Q\le d\le E}(A M_d),\quad
 H=2^{\lceil\log_2(2G)\rceil},\quad
 c=G\left\lceil H/(2G)\right\rceil .
$$
Then $H/2\le c\le H$ and $u_d=c|s_d|/(A M_d)$ is integral for every $d$ under consideration. The number $G$ is only used through its bits. A common larger power of two for all prime branches also works, recalculating $c$ per branch.

### Exact scheduling of the slots

Use a deterministic public order of the indicated choices for each $i$.

* On failure send two explicit queries. Use $2c-H$ slots for tags $(i,i)$, $H-c$ for $(i,\bot)$, and $H-c$ for $(\bot,i)$. Each endpoint thus has exactly $c$ copies of the visible requested tag. Splitting exposure this way is useful because $H$ itself need not contain the odd factors of $M_d$.
* On success with degree $d>E$ or $s_d=0$, send the two packed queries with tags $(\bot,\bot)$.
* On success with $s_d<0$, use $u_d$ slots for two explicit queries tagged $(i,i)$. The remainder are paired packed queries tagged $(\bot,\bot)$.
* On success with $s_d>0$, for each $j\ne i$ allocate $u_d$ slots with explicit left tag $j$ and packed right tag $i$, and $u_d$ slots with packed left tag $i$ and explicit right tag $j$. Put $r_d=(N-1)u_d$. For each $j\ne i$ allocate $r_d$ slots for two packed queries both tagged $j$. All remaining slots are paired packed queries with both tags $\bot$.

This last case spends $(N^2-1)u_d$ slots. Even a packed role whose partner is explicit uses its **ordinary logical query** from the successful tape. Replacing that string by an ad hoc dummy could disclose the target.

### Capacity, marginals and correctness

For $d\ge Q$ the proper divisor sums of $p^j$ are bounded by $2p^{d/2}$. Thus $M_d\ge p^d/2$, $B_d\le 2p^{d/2}$, and by Möbius inversion in (2),
$$
 |s_d|\le F_0(4p^{d/2}+2^{-N-16n}p^d),\qquad
 \frac{|s_d|}{A M_d}\le 4(4p^{-d/2}+2^{-N-16n})\le 2^{-2n}.
$$
The bound for proper divisors in the first inequality uses just $R_j\le F_0 p^j$. This proves the slot allocations fit even at the endpoint $e=Q$.

Fix an individual good value of $g$, a role and a packed tag. In the positive case there are $r_d$ slots with that role packed and tagged $i$, and exactly $r_d$ with it packed and tagged each $j\ne i$. The number with packed dummy tag is also index-independent. In the other cases only the packed dummy occurs, with index-independent multiplicity. Conditional on a valid fair tape, the logical marginal is private. Slot selection on success is independent of the fair tape contents. Hence the entire packed part of the query law, **including $g$, the tag and the packed word**, is private even before summing over $g$. The explicit dummy mass is index-independent.

For an actual ambient degree $e$, compare at either role the number of explicit copies of tag $i$ with the number of explicit copies of any one $j\ne i$. The difference is exactly
$$
 cR_e-\sum_{Q\le d\le E,\ d\mid e}\operatorname{sgn}(s_d) A M_d u_d
       =c\left(R_e-\sum_{d\mid e,\ d\le E}s_d\right).            \tag{3}
$$
All other tags besides $i$ have equal counts. Dividing the absolute value of (3) by $p^e F_0 H$ gives precisely the total variation at either role between any distinct targets. For $Q\le e\le E$ it is zero. For $e>E$, every divisor in the sum is proper. Its absolute contribution before the factor $c$ is at most $2 F_0p^{e/2}$ using $|s_d|\le F_0p^d$. Thus each TV is at most $4p^{-e/2}+2^{-N-16n}\le2^{-N}$. The explicit cases always reveal the desired symbol to the decoder. Otherwise both logical messages are present and the tape is valid. There is no error event.

All tests, recurrences, products and slot boundaries need polynomial bit length. For example $\log G\le E\log A+O(E^2\log p)$. The slot assignment uses comparisons with at most $O(N)$ subintervals per degree, never a loop of length $H$. The generator can implement all prime and degree branches, bit operations and guarded inversions in polynomial time and size. A common circuit handles both roles. This is an actual use of the permitted uniform native randomness. It does not assume that some sample is always of high degree.

## Two applications

* In [PACKED.md](PACKED.md) increase the payload length to at least $16n$ and the rejection cap as indicated above. For all $p\le N$ and **all unknown degrees** $\lceil2^{n/P}\rceil\le e\le E$ one now has $\log C=O(a\log(2P))$ with **both** exact properties. Any fixed polynomial upper bound on the degree is allowed by increasing $E$. This fills an interval that may start far below $N$. In particular for any constant $\epsilon>0$, on $N^\epsilon\le e\le N^k$ with $k$ fixed the total is polylogarithmic, by choosing fixed $1/P<\epsilon$.
* For $e\ge N$ and $e\le E$, with $N$ sufficiently large, take the logical mask $r\in\{0,1\}^N$ uniform and flip its requested bit for the other query. Both logical replies are one native dot product. The difference has coefficient $1$ or $-1$, corrected by the client. No role bit is necessary. Here $Q=N,W=1$, so the four widths are $n+3,n+3,2,2$, with zero error and perfect privacy. On a promise including a binary extension, this total has the best **order** for zero error. Set all native and fair randomness to zero and restrict the database to the prime field. Every intermediate value remains binary under the standard base-field operations, including zero tests and safe division. A query pair serving $k$ different indices must return at least $k$ bits jointly. Hence $N\le 2^{t_L+t_R}(b_L+b_R)$ at this seed and $C=\Omega(\log N)$. This particular lower bound uses no privacy.

## Why removing the degree ceiling for both exact properties is a separate issue

Fix one $p,N$ and a circuit over the prime constants with a fixed finite number of native and bit samples. If it is perfectly private and every-seed correct on all sufficiently high extensions, it has these properties on **every** extension of this characteristic. More generally, to descend to degree $h$ it suffices that the two requirements hold at degrees $h r$ for infinitely many distinct primes $r$.

Indeed all gates commute with the $p^h$-power Frobenius, including zero tests and protected inverses. Fix any named single-site query over $\mathbb F_{p^h}$. Count the preimages of that exact query on all tapes over $\mathbb F_{p^{hr}}$, retaining the fair tape as part of each count. Nonfixed native tapes occur in orbits of size $r$. The fixed tapes give exactly the smaller-field preimage count. Privacy upstairs implies equality of the two integer counts downstairs modulo $r$ for every such prime, hence equality over the integers. Apply this to every name and both roles. Correctness restricts to the subfield on every tape. This argument involves no conditioning of privacy on rare seeds. The same congruence applies if one first pads an arithmetic circuit's unused random slots.

Therefore a bound for a whole cofinal degree interval with both exact properties would automatically hold even over the prime field. Neither a finite polynomial interval nor the tiny positive TV on the unbounded tail implies that stronger conclusion. This descent alone gives no general superlogarithmic communication lower bound.
