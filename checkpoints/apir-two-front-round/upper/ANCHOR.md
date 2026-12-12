# Saving the record slots when one raw address needs no answer

The terminal protocol in [RESOLVENT.md](RESOLVENT.md) has a useful additional property. With every raw mask from **the final pass** zero, its right polynomial vanishes identically for each summand. On this one raw address (we may take the entire raw string to be zero) the left scalar already gives the target. It is irrelevant whether that address was likely. There is a publicly identified ordinal for the address and it is independent of the target. This gives the slightly sharper exact rows below. The property goes beyond the hypotheses of the general [balancing compiler](BALANCE.md).

## A fair-bit implementation with no additional answer coordinate

Suppose the ideal tape is uniform on $M_0$ ordinals with an efficient bijection to its domain. Suppose at ordinal 0 the right query is fixed, and the client needs only the left answer on this edge. Let $H$ be a power of two at least $2N M_0^2$, with $H=K M_0+D$, $0\le D<M_0$. Draw one uniform slot. On the $K$ copies of each ordinal use the true query pair. On $(N-1)D$ of the copies of ordinal 0, replace the right query with an explicit record request for $j\ne i$, $D$ copies per $j$. Use the left answer for recovery. On the $D$ excess slots send a fixed left dummy and an explicit request for $i$ to the right. Use the right answer then. All counts fit by the choice of $H$.

The left ordinary distribution is unchanged on the $K M_0$ slots, and the dummy is fixed. The right ordinary measure loses the same number of copies of a fixed address for each target, and every explicit name occurs $D$ times. The messages can have lengths $\max(U_s,n)+1$ at upload and $\max(W_s,1)$ at reply with a type bit and a fixed dummy convention. A common role bit may be included as needed. Only the ordinary stored bit spellings and the explicit requests are used. Sampling and selection use bit operations on $O(n+\log M_0)$ bits. No failure remains. Keep a specific untouched ordinal-0 copy as an identifiable anchor in the resulting exact sampler. This also works conditional on any fixed usable public $g$ since the logical message generation in the application ignores $g$.

## Either degree promise, no extra answer coordinates

For [RESOLVENT.md](RESOLVENT.md) the third and fourth row can **both** be implemented with
$$
                  (n+2,\ n+2,\ W,\ W)
$$
using a single additional orientation coin. The first two modes of that report need no change. We explain all counts, since changing the side of the correction without also changing the sampling law can invalidate privacy.

Compile the inner tape exactly by the preceding method. Let $F_0$ be the resulting power-of-two number of tapes. For every target choose the same one unmodified anchor slot. We have $\log F_0=O(n+\log M_0)\le O(n+Q)$ with $Q$ the padded bit bound including both roles. Put
$$
        Q'=\max\{Q,\ 16(n+\lceil\log_2 F_0\rceil+1)\}.
$$
For large parameters $Q'\le \lceil2^{n/P}\rceil$ by the slack in the bit bound. Pad a successful packed logical query to $Q'$ bits before encoding. The circuit distinguishes two types of **physical** queries.

* ordinary $(g,\mathrm{packed},0,\ldots,0)$, $g\ne0$, with role read from the logical word,
* marker $(0,\mathrm{code})$ with $n+1$ code bits for one of the $N$ tags or a dummy. The server returns that record or zero in its first reply position.

Draw one native $g$, the exact inner tape, a coin choosing which physical site acts as the raw right role, and an independent uniform slot out of $H'$, a power of two to be specified. The logical success condition is now just $\deg g\ge Q'$. Write $M_j$ for the number of elements of exact degree $j$ and $B_j=\sum_{l\mid j,l<Q'} M_l$.

In the bounded-degree version take $s_d$ from
$$
        \sum_{d\mid j}s_d=[j\ge Q'] B_j\qquad (j\le E),
$$
and set all others to zero. In the multiples version take $s_d=\sum_{j<Q',\,\mathrm{lcm}(j,r)=d}M_j$. On its respective promise each choice gives exactly $B_e=\sum_{d\mid e}s_d$. In either case $s_d=0$ below $Q'$, and $|s_d|\le 4p^{d/2}$ on the finite correction list, by the proofs in [BALANCE.md](BALANCE.md) and [FAIR.md](FAIR.md).

Let $G=\prod_{d:s_d\ne0} M_d$, $H'$ the least power of two at least $2G$, and $c=G\lceil H'/(2G)\rceil$. Thus $H'/2\le c\le H'$. On failure use **two marker queries** with physical tag pairs $(i,i),(i,\bot),(\bot,i)$ in $2c-H',H'-c,H'-c$ slots respectively. This part ignores the orientation and the inner tape. Use any non-dummy answer. Each physical site sees $c$ copies of the index for each orientation, inner tape and bad sample.

On success keep both ordinary queries, except on the distinguished anchor of the inner sampler. For that anchor and a sample of degree $d$ with $s_d\ne0$ set
$$
                   u_d=2 c F_0 |s_d|/M_d .
$$
This is an integer. If $s_d>0$, replace the raw role's query by the marker $j$ on $u_d$ slots per $j\ne i$. If $s_d<0$, replace it by the marker $i$ on $u_d$ slots. In either case use the other ordinary role's answer alone. Each allocation fits since $M_d\ge p^d/2$ gives
$$
                 (N-1)u_d/H'\le16 N F_0\,p^{-d/2}\le1 .
$$
The anchor is a real honest ideal edge, so recovery uses no dummy in place of any necessary message.

For fixed successful $g$, orientation and physical site, the only ordinary name removed is fixed independently of the target, in a target-independent amount. The **other** ordinary name may depend on the target at this slot. It is never changed or removed. Hence the entire ordinary marginal is private at each physical site. The marker dummy counts are also independent. At each site the excess of the marker $i$ over any one other record tag is
$$
             2cF_0 B_e-\sum_{d\mid e}\operatorname{sgn}(s_d)M_d u_d
             =2cF_0(B_e-\sum_{d\mid e}s_d).
$$
The factor 2 on the failure term counts both orientations. A site loses ordinary names in only one orientation. This is zero on the respective promise. Outside the bounded interval the same absolute-value estimate for TV as in [BALANCE.md](BALANCE.md) applies after dividing by $2F_0H'p^e$. All counts have polynomial bit length and the largest inspected degree is at most $\max(E,rQ')$ for the relevant version. The two physical servers use one answer circuit. The improvement is in the interface constants, with the same asymptotic order. It also gives a separate use of an actual zero-reply address to eliminate a sampling denominator.

See [anchor.py](anchor.py) and [anchor.log](anchor.log) for exact small checks. The scalar mask example is only a test of this sampling principle.
