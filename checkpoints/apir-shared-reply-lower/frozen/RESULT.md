# One endpoint against the published opposite replies

Use the graph and server formulas of [the public v0.1.5 TeX at its release commit](https://github.com/FanShuwi/arithmetic-pir/blob/41ac760756267cd94946c11ef7d451a36cd991b7/Arithmetic_PIR.tex). All tests in this directory use the native field F2. The endpoint under test may send **any deterministic function of its local query and the entire database**, with a new nonlinear decoder. At the opposite endpoints the peer may either send the published reply or an arbitrary query-dependent function of that reply. The same server must use the same endpoint answer across the different honest edges considered. A simultaneous redesign of both replies that accesses additional database information falls outside this hypothesis.

## Finite actual edges in the small-prime bit-reply protocol

Fix a complete nonzero endpoint u. For each of k selected labels i, fix one honest edge (u,v_i). Stack the peer's actual coefficient matrices at v_i into a binary matrix B, and let E have rows e_i for the selected labels. If rank([B;E])-rank(B)=k, then the projection of ker(B) onto those k database bits is surjective. This follows from rank-nullity applied to E restricted to ker(B). On that subspace **every** peer answer is constant. The same answer at u must therefore distinguish all 2^k target patterns across the incident edges. Its width is at least k, including for nonlinear recoding. No sampling of multiple partners at a fixed target is needed.

Fix the binary and ternary fair slots to (23,303), respectively. The release parameter rule selects p=2, q=3 for these database sizes; all labels are five-subsets and the database contains the full layer. The local packed upload can be unpacked injectively. The replay implements the published two-state and ternary fair-slot translations forward, or backwards for a common receiving endpoint. It computes every physical peer row: binary bit times all containment rows of degrees 0,1,2, and the two ternary bits times containment rows of degrees 0,1. The following ranks use those peer rows before compression.

| m | N | orientation | true labels (zero-based release order) | rank B | rank([B;E]) | bits at u |
|---:|---:|---|---|---:|---:|---:|
| 10 | 252 | forward | 3,12,15,18,21 | 193 | 198 | 5 |
| 10 | 252 | backward | 0,3,12,18,21 | 195 | 200 | 5 |
| 12 | 792 | forward | 20,30,40,50,70,100,130,300 | 392 | 400 | 8 |

At N=252 the upper bound on the maximal bare-table density in the previous report is (1+252^(1/3))/2<4, so all the bare-table inequalities allow widths (4,4). Compressing both published replies by arbitrary per-query operations must use at least (5,5). At N=792 bare tables allow (6,6), and the fixed-peer test forces at least eight bits on the tested side. These additional conclusions exploit the functions of the peer, beyond the locations of the witnesses.

## A growing family in the three-valued version

Let p<q be the two address primes, p>=101, L=pq-1. Once m>=2L the release's first N lexicographic L-subsets include every L-set containing the first symbol. Indeed the minimal admissible m satisfies N>binom(m-1,L)>=binom(m-1,L-1), and these latter sets come first. Fix a (p-1)-set C containing the first symbol and form disjoint p-sets outside it. There are b=floor((m-p+1)/p) such blocks. Take all labels consisting of C and q-1 of the blocks. Denote this family by T, of size binom(b,q-1). On T intersections have size p-1+ph, 0<=h<=q-1. The p-branch gate is one on every pair. The q-branch gate can be one only on the diagonal: both congruences together force intersection size L. These are the actual address inner products by the paper's Lucas identity.

In the chosen common endpoint set the p-address to the unit vector at incidence coordinate C and the q-address to zero. All target colors on T are 10, since every label contains C. This named address has positive marginal probability for **every** target. In the paper's nine-cycle, the only neighbors of color 10 are 02 and 22. Thus at every honest opposite endpoint for a target i in T, both target weights vanish in the native field F2. Crucially, both peer weights also vanish on *every other* column j in T. The p-bucket was one at every j and moves by exactly the same scalar as the target bucket, so its new color equals the target's even first component throughout T. The q-bucket on j!=i stays at zero by its gate, and at i it has even color two. Consequently every published peer reply is zero whenever the database is supported on T. This is independent of the representative slots, of the choice among possible true partners, and of the tie-breaking in the published perfect matching. It works in either orientation, since adjacency on the cycle is symmetric and the marginal gives every named endpoint positive mass on both sides.

As the database ranges over F2^T, the same local answer across all these labels must supply all |T| bits. With the opposite reply frozen it may be arbitrarily redesigned, but it still needs

    ell_endpoint >= binom(floor((m-p+1)/p),q-1).

If both servers independently recode their original published replies, the same bound applies separately to each. This proves an asymptotic distinction even on the query graph on which the maximal bare-table density tends to one. For the public growing parameters write n=log_2 N. Since N<=binom(m,L)<=(e m/L)^L and L=Theta(n/log n), we have log(m/L)=Omega(log n) and eventually m>=2L. The elementary estimate binom(b,q-1)>=(b/(q-1))^(q-1), with b/(q-1)>=c m/L, now gives

    log_2 ell_endpoint = Omega(q log(m/L)) = Omega(sqrt(n log n)).

It matches the *logarithmic order* of the original three-valued download. It does not prove that the published number of coordinates is optimal within a multiplicative factor. Nor does it rule out short arbitrary simultaneous replacements: such a peer need not vanish on T. Even a completely new all-field answer family is only constrained by this argument when its native F2 peer factors through the published F2 answers.

The large-parameter replay selects log2 N=183617, giving p=101,q=103 and minimal m=788613315 by exact binomials. The resulting family size is binom(7808051,102), an integer of bitlength 1798. It checks all 103 relevant overlap levels for all 2278 signed target displacements *permitted by the neighboring colors*. Possible false positives in this superset only strengthen this arithmetic check. The existence of honest partners uses full support and the published matching. The small-prime script tests literal fair-slot edges; the large script does not enumerate the astronomically large query encodings or run the matching.

## Dot-product control for erasing a query bit

In the genuine binary dot-product PIR use queries r and s=r+e_i over F2^N and the two dot-product replies. A local fair bit independent of this protocol and ignored by the answer circuit can be dropped: the two named endpoints at fixed r give exactly the same function for every database. Dropping the actually used coordinate k of the left query merges different functions. Even if the merged endpoint is allowed any new one-bit answer and the client knows its full seed, leaving the right dot answer intact makes this impossible for N>=2. Fix j different from k. The seed r=e_j, target j, has right query zero. The one-bit left answer must determine X_j for every X and hence equals X_j or its complement. The seed r=e_j+e_k, target k, has exactly the same left projection and sends e_j on the right. Both answers then depend only on X_j and cannot recover X_k.

There is an important positive control on the quantifiers. If *both* answers may be redesigned, one coordinate may in fact be omitted by both queries at widths (1,1). On the remaining coordinates send the two native parities sum r_h(X_h+X_k) and X_k+sum s_h(X_h+X_k), where both sums omit h=k. Their XOR equals X_i for each target, including k. Each marginal after projection is uniform. These replacement answers use their named roles. For the strict identical-server-circuit interface, retain an existing fixed role tag or add one bit per query; a tag can occupy the coordinate freed by projecting k. At target k the two projected queries coincide, so the replacement without a role distinction would not implement these formulas. A failure of response-preserving identification alone is insufficient to prove impossibility under joint redesign.

Run python3 -B check.py and python3 -B large.py. Their outputs are in exact.log and large.log. The asymptotic result is independent of the finite ranks.

## A diagnostic for simultaneous replacements

Fix the same nonzero endpoint and the family T above. For each requested i in T choose one true peer; keep one copy of each distinct peer in the resulting list. On a uniform database supported on T, call the new common reply Y and the vector of all new peer replies Z. The client can recover X_T from (Y,Z), so in bits

    length(Y) + H(Z) >= |T|.

For linear new peer replies the entropy on this cube is their stacked restricted row rank. The published peers have rank zero here. Any simultaneous redesign claiming width w at the common endpoint must therefore supply at least |T|-w independent bits in the collection of its new peer functions on this very subspace. This statement does not bound the width of any one new peer without another sharing relation. It gives a concrete necessary condition when comparing new constructions with the published reply.

The dot-product quotient with one frozen peer generalizes to any proper subset of dropped coordinates as shown in [the controls](../controls/RESULT.md).

The zero-peer subdatabase proof extends from F2 to every finite field of characteristic two: both relevant integer weights reduce to zero, and all entries on T may vary independently over the native field. The measured small-instance binary row ranks are also preserved under scalar extension.
