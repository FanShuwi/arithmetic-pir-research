# A bad-prime download bound from shared query randomness

This submodel concerns the *query generator*. Conditional on the fair-bit branch b (B bits) and target i, require the two complete queries to be an affine function of the same uniform field wires r. The matrices, offsets and ranks may depend on the target, branch, side and characteristic via reduction of integer coefficients. Arbitrarily many native wires, arbitrary local computations on the databases, and seed-dependent decoding are allowed. It suffices that the queries have this form in the characteristic p being tested and that privacy holds on its finite extensions. In particular the theorem does not impose linear database answers.

**Exact extraction of the address spaces.** For side s let V_s(i,b) be the affine flat obtained as the image at the base field F_p. The *multiset of flats* including multiplicities over b is independent of i. To see this, pick any occurring F_p-affine flat H and test whether the query lies in its scalar extension to F_q, q=p^e. A branch flat contained in H passes always; any other passes with probability at most 1/q. Indeed each affine image is exactly uniform on its extension, and an affine subspace of codimension at least one has density at most 1/q. From privacy of the named complete query, the pass probability is the same for every i. Multiply it by 2^B and take the floor: for q>2^B this is exactly the number of contained branches, since the total unnormalized leakage is smaller than 1. Induction on inclusion of flats recovers each multiplicity. Thus each physical role uses a common list of m_s≤2^B flats. The proof allows intersecting, nested and repeated flats. It never fixes a field wire while claiming that privacy persists.

**Joint rank defect.** At this p and branch let U,V be the two marginal flats and J their affine joint image. This is a regular relation in U×V: the fraction of all independent uniform pairs that belong to J is p^(−c), where

    c=dim U+dim V−dim J.

Every left point and every right point has the same fraction p^(−c) of partners. All pairs in J are honest, with a genuine preimage over F_p, including for maps whose integer lifts degenerate at p.

For a set T of independent targets, select one fair-bit branch per target and denote its c by c_i; it need not be a likely branch. Choose independently a positive integer number s of uniform representatives per left flat and t per right flat, with replacement. For target i inspect all st combinations from its chosen pair of flats. The edge indicators are pairwise independent for different index pairs: for pairs sharing one index condition on its point, and use the constant conditional hit probability. This also covers repeated sampled values. With Z_i the hit count, its first two moments and Cauchy–Schwarz give

    Pr[Z_i>0] ≥ (EZ_i)^2/EZ_i² = 1 / (1+(p^{c_i}−1)/(st)).

For any realized table collect all the physical replies once per chosen representative (duplicate addresses can be merged). The collected replies determine every caught target, as for each one we can fix some actual preimage seed of one of the included valid pairs, independent of the database. The N native records can be chosen independently. By counting transcripts over F_p we obtain for all s,t≥1

    Σ_{i∈T} 1/(1+(p^{c_i}−1)/(st)) ≤ s m_L ℓ_L + t m_R ℓ_R.        (A)

Under the finite-degree Jacobian reduction each cost term can also be replaced by the sum of the expected local ranks over these flats times its sampling multiplier, by dimension of the gathered banks. Formula (A) alone allows arbitrary nonlinear answers on F_p. All-field hypotheses let us run it for *every* p, choosing p after reading the generator. For c_i≤c take s=t=ceil(p^{c/2}); this gives ℓ_L+ℓ_R ≥ |T|/(2^{B+1}ceil(p^{c/2})). In particular pure field randomness with c=O(log_p log N) on at least one branch for each target (or additionally B=O(log log N)) forces N/polylog(N) downloads regardless of query lengths. As p varies the common flats and ranks are re-evaluated, not assumed to be reductions in good position. A decrease of joint rank alone can increase c and can weaken the bound. The decisive object is coverage of distinct *target labels* by actual pairs.

**A growing example with both uploads random at the bad characteristic.** Take h=3^k, d=h²=3^{2k}, N=d², and view the data as a d×d matrix. Label row j by its vector w_j of 2k base-three digits. Requesting a cell of row j, with independent uniform r,u,v in F^d and z in F^{2k}, send

    left (3r,u,z),                 right (r+e_j,v,z+w_j).

Both marginals are target-independent over every finite field, even in characteristic three. Each upload has 2d+2k native coordinates. Over each fixed characteristic other than 3, return d masked column sums per site on the first d entries; subtract one third of the left vector from the right, then read the desired column. The factor 1/3 here may be supplied as an integer chosen for that characteristic. This fieldwise read does not supply an all-characteristic decoder.

Over F₃, c=2k, even though both site marginals have at least 3^d points. The left first vector is zero; for any included left-right auxiliary pair one can realize the other components at zero by taking r=−e_j, u=v=0. Use the h fixed z-values (a,0) on the left and h fixed z-values (0,b) on the right, with a,b in F₃^k. For each row j, w_j=(−a,b) for one pair, and that *same* true pair serves all d independent column demands. All N targets thus occur with h queries per site. Their united transcripts determine all N independent values, so

    ℓ_L+ℓ_R ≥ N/h = N^{3/4}   (at characteristic three).

No single pair of queries belongs to more than d=√N target labels, because the shift z'−z identifies the row uniquely. Thus a single-pair collision undercounts the obstruction by a growing factor. Relative to four messages of order √N in every other fixed characteristic, a strictly stronger cost is required at 3 on these same queries, *even if both servers completely redesign their answers*. In the finite-degree model, if the lengths violate this bound, the entire collection of F₃ Jacobian rows has dimension <N; some e_i lies outside even the sum of all collected banks, hence outside the two joint banks for its genuine chosen seed. For arbitrary nonlinear mathematical replies, the counting argument gives failure on some database without using the derivative assertion.

All indexing, independent field samples and address additions in this example are uniformly computable with polynomial-size circuits. The client can compute e_j and the base-three digits by arithmetic on known Boolean wires. The dummy u,v only illustrate that large local support cannot avoid the conclusion; omitting both gives the same obstruction. There is no lower bound here on protocols using another generator, or on unrestricted nonlinear field-seed maps. A wrapped shift can have c of the order of its entire upload; (A) then need not improve any existing lower bound.

## Choosing a characteristic from the circuit description

There is also a characteristic-zero input criterion. In the branch-affine integer model let t₀=u_L+u_R be the transmitted address dimension, let H≥1 bound the absolute values of the **slope coefficients** of the affine seed maps, and let M_s be the number of distinct marginal rational affine flats at role s. By the multiset theorem in [GEOMETRY.md](../geometry/GEOMETRY.md), these names (including their multiplicities) are target-independent. Suppose each i in a set T has at least one branch of rational joint codimension ≤c in the product of its marginals. No lower bound on those branches' probabilities is required.

Fix one such branch per i. Choose a nonzero maximal minor each of the left slope matrix, right slope matrix and joint slope matrix, using minor 1 for rank zero. The product D_i has log₂ absolute value at most

    H_* = 3 t₀ log₂((H+1) sqrt(t₀+1)).

This only uses the rank upper bound and Hadamard's inequality; offsets have no height restriction. Some prime p≤P=O(1+H_*) preserves the three ranks on at least half these targets simultaneously. Indeed sample primes up to P with probabilities proportional to log₂ p. For each i the excluded mass is at most H_*/θ(P) where θ(P)=Σ_{p≤P}log₂ p. The elementary bound θ(P)≥c₀P for large P follows by bounding the central binomial coefficient below by 2^(2m)/(2m+1) for 2m≤P, and its exponent at each p by floor(log_p(2m)). The contribution of powers beyond their first is at most sqrt(P)log₂ P, since only p≤sqrt(P) admit them. Choose P so θ(P)>2H_* and average; no common minor for all targets is needed.

Every good branch which had rational marginal flat V=c₀+W reduces onto the *same* finite affine flat attached to V. Indeed the saturated integer lattice W∩Z^{u_s} is a direct summand of rank dim W. Differences of any of the integral offsets representing that rational flat lie in this lattice. All reduced slope columns belong to its reduction and the preserved dimension proves surjectivity. The same assertion for the preserved joint rank shows the codimension on the native branch equals its rational value. Thus only M_L and M_R lists of representatives are needed for the good targets, irrespective of the bad branches. Applying (A) to this half of T with s=t=ceil(P^{c/2}) yields

    |T| ≤ 4 ceil(P^{c/2}) ( M_L ℓ_L + M_R ℓ_R ).                  (B)

If (B) would be violated every choice of reply functions with those widths fails on a true edge in a prime field with p=O(1+H_*). For zero-error all-field polynomial correctness, one can instead use the same count of caught labels and the dimensions of the stacked binary or p-ary Jacobian rows: exceeding their total number forces some e_i outside the combined rows of both endpoints on a real seed. Rank specialization of the answer alone was never used to infer loss of the target.

For an example of the resulting four-message tradeoff, assume bounded slope coefficients, one rational geometric query name per role, and c fixed on at least a constant fraction of targets. Writing C=t₀+ℓ_L+ℓ_R for actual native communication, (B) gives for c≥1

    C = Ω_c( N^{2/(c+2)} / (log N)^{c/(c+2)} ).

This follows from N=O_c(C·(C log(2+C))^{c/2}); when C>N the claimed bound is immediate. In particular at c=1, C=Ω((N²/log N)^{1/3}). Constants may depend on the slope bound and target fraction. This submodel allows different, target-dependent affine joint relations and arbitrary nonlinear replies without imposing invariance on the answers. The upper bound on the *values* of the integer slopes is a real additional hypothesis for this prime-selection estimate: polynomial-size arithmetic circuits can represent much larger coefficients by repeated squaring. The direct native bound (A) has no such height assumption. For c=0 the generic product result already applies without heights, and gives the sharper exact bound in the linked proof.
