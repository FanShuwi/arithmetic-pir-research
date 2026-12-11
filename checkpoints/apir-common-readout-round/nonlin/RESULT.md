# One shared integer syndrome for overlapping error sets

## The architecture and cost before choosing geometry

Write b_q(z) in {0,1} for a locally computed Boolean function of a database label z at a complete query q. Along a true edge q,r for target i suppose b_q(i) and b_r(i) differ. Suppose every difference on this edge is supported on a publicly specified set S of size at most t, known by the client from its seed. The sites need not know S. All the sets can overlap. If the public list contains M sets and can be enumerated in polynomial time, the following common integer measurement works with four native field lengths

    U_L, U_R, 2t+ceil(log_2 M), 2t+ceil(log_2 M).

Here U_s are the actual bit uploads of the query generator, and equal-length padding or role bits are required only for distinct logical interfaces. Both servers run exactly the same answer circuit when their weights have the same form. The single response at a site is C diag(b_q)X. Its rows are the same for every fragment and target. On subtraction the client gets C[:,S]y with y_z=(b_r(z)-b_q(z))X_z. It obtains every y_z on S by an integral left inverse and multiplies y_i by its known sign. No client-dependent column sorting or separate syndrome per fragment is sent. This includes arbitrary finite extensions in characteristic two or three with no field test.

Here is a deterministic construction of C, with columns indexed by j=0,...,N-1. Its first t rows are j^h, 0<=h<t including the constant row. For each prime p<N construct r=t+ceil(log_2 M) rows over F_p. Every supported set is required to have independent columns. Process columns in order. At a new label, the forbidden subspaces are the spans of the earlier columns in each set containing that label. At most M such spaces, each of dimension at most t-1, cover at most M p^(t-1)<p^r vectors counting overlaps. Pick a vector outside by fixing its coordinates one at a time: compute the sum, over the forbidden spaces, of their numbers of elements extending the trial prefix, and choose the digit minimizing this sum. Each of the p extensions partitions the completions, so the strict bound by the number of completions persists. Each count follows by solving linear equations on that prefix over F_p. Thus this takes polynomial bit time in N and the size of the explicit lists, not a search over p^r vectors. Each support remains independent by induction.

Use coefficientwise CRT on each entry of those r rows over all primes below N, in advance and independently of the native field. Its integer bit size is O(N log N). For p>=N the Vandermonde block already has full column rank on every S since the identifiers are distinct modulo p. The stacked C is full column rank on S over every prime. Explicitly, the Vandermonde determinant on S uses rows of degrees 0 through |S|-1. All its prime divisors are <N. For each such prime pick a row minor of the new block invertible modulo that prime. The gcd of the Vandermonde determinant and the chosen minor determinants is one. Combining their adjugates using integer Bezout coefficients constructs the desired left inverse on S. All matrix sizes, coefficient bit lengths and deterministic preprocessing are polynomial in N,M. The listed subfamily and its decoder can be selected by usual arithmeticized Boolean multiplexing on the client's known bits. The terms in the integer inverse do not depend on the database.

## Trial on points and lines: overlapping from the start

For q=2^h let the N=q^2+q+1 records be the points of PG(2,q). Normalize nonzero three-coordinate representatives at their first nonzero coordinate to one, on both the point and line sides. Incidence is a·z=0. The incidence graph is balanced (q+1)-regular, so a perfect matching exists by counting incident edges on either side of Hall's condition. Generate it by a deterministic bipartite matching algorithm, which assigns a different incident line a to each target i. Thus every line is used. Every two points lie on a common used line; a single public coloring injective on each used line would require N colors. Our syndrome has only 2(q+1)+ceil(log_2 N) rows and mixes points across all lines.

For a word c in {0,1,2}^h put m_c(z)=product_{b=0}^{h-1} z_{c_b}^{2^b} in F_q. Since q-1 is the sum of these powers of two, Frobenius gives

    [a·z=0] = 1+(a·z)^(q-1)
             = 1+sum_c m_c(a) m_c(z)      in F_q.

Take a fixed binary linear functional pi on F_q with pi(1)=1, e.g. the constant-coordinate map in a polynomial basis. A complete query consists of one bit f and 3^h elements r_c of F_q, encoded in a public h-bit basis. Draw all right query bits independently and fairly. The left query is (f+1,(r_c+m_c(a))_c). This addition is a permutation of the entire binary tape for every target, including all simultaneous coefficient coordinates; each complete marginal is uniform. Each server locally computes

    b_r(z)=f+pi(sum_c r_c m_c(z)) in F_2.

Across an honest edge its difference as a bit is supported exactly on a, and at every point of a the integer difference is +1 or -1. Taking M=N,t=q+1 in the previous construction works on every honest seed. The public finite field here only generates binary gates and sample permutations. Binary logic compiles to a common native arithmetic circuit using AND (xy) and NOT (1-x). The row weights and native database sums are already integral. An irreducible binary polynomial of degree h can be found by exhaustive polynomial trial in poly(q) time. The rest of the circuit construction is polynomial in N, and left inverses can simply be tabulated for all N lines.

The actual lengths are 1+h 3^h, 1+h 3^h, 2(q+1)+ceil(log_2 N), 2(q+1)+ceil(log_2 N). At arbitrary database sizes pad to the next plane, with constant-factor growth. Upload log is (log_2 3/2)log_2 N+O(log log N); download log is half log_2 N+O(1). This stopped well before the target log budget O((log log N)^2 log log log N). A global integral code can truly pool heavily overlapping lines but the requirement of sparse exceptions, even with much smarter query generation, is an obstacle.

## Robust cost check, even for defect sets that change on every edge

We give a bound on an extension of the proposed readout, including arbitrary query-dependent rebasings and dense interfering rows. It is enough to specialize the sought all-field protocol to F2. At a queried endpoint let U,V be the row spaces of *all actually transmitted linear functions* of the binary database. Allow arbitrary query/seed-dependent joint decoding. On a true edge for target i, e_i belongs to U+V: a point in the common kernel with target one would have the same pair of replies as the zero database. Let

    gap(U,V) = dim(U+V)-min(dim U,dim V).

Suppose per-role upload and download widths are at most u and w, respectively. The next bound works more precisely with K=1+(H(local query_L)+H(local query_R)+E dim U+E dim V)/2 in bits; K<=1+u+w.

Draw a uniformly random row from each endpoint's space after sampling that local query from its true private marginal. Call their distributions P_L,P_R on binary row vectors and put P=(P_L+P_R)/2. For every target i on an honest edge, the intersection U with V+e_i has size 2^dim(U intersect V). The two conditional uniform distributions, the second shifted by e_i, have common mass 2^-gap(U,V) (common mass is the sum of the pointwise minima). Mixture over the actual joint queries yields common mass at least E[2^-gap(U,V)|i] for P_L and the translate of P_R. Symmetrizing gives the same lower bound on the common mass of P and P+e_i. Here private marginals ensure that P does not depend on i. For Z~P, H(Z_i | Z_{other}) bounds this last common mass from above because the binary entropy h(s)>=2 min(s,1-s) in each two-point fiber. Entropy chain rule plus conditioning give H(Z)>=sum_i H(Z_i|Z_{other}). Also H(Z)<=K, by sampling the role, query and uniform row. Consequently

    sum_i E[2^-gap(U,V)|i] <= K.                                (1)

This elementary version only addresses F2-linear native replies. It parallels the older true-edge entropy readout. Its application to random restrictions is what tests the new design.

Suppose on a fraction theta of the pairs drawn as uniform target i and then its true query couple there are at most b *other* exceptional database positions B, such that, on deleting both i and B, the two physical row spaces have gap at most c. The set and all row-space identifications may depend on the full edge. Exact equality up to invertible changes of basis has c=0. This is also the intended sparse-defect architecture: on an edge the raw local color functions and thus their weighted rows coincide away from the exceptional positions.

Independently retain each database coordinate with probability p and set the others to zero. For each fixed retained set J, the same private queries and reply widths must still decode all i in J, with row spaces projected onto J. Apply (1) there. On any good edge, the event that i is retained and B is disjoint from J has probability at least p(1-p)^b. Projection cannot increase gap, since the induced maps (U+V)/U and (U+V)/V onto their projected analogues are onto. Restoring at most one removed coordinate i raises the gap by at most one, since the dimension of the sum can grow by at most one and neither individual dimension decreases. Thus averaging the restricted inequalities proves

    theta N p(1-p)^b <= 2^(c+1) K.

For b>=1 use p=1/(b+1) and (1+1/b)^b<e. For b=0 use p=1 directly. In particular

    theta N <= 2e (b+1) 2^c (1+u+w).                            (2)

Hence any subpolynomial-width scheme based on almost complete agreement of both banks on all but N^(1-delta) coordinates for fixed delta>0 fails if the remaining row-space discrepancy is o(log N) on a constant fraction of honest edges. Equivalently, even private changes of basis, per-edge exception sets, and some unaligned directions do not save this architecture. This leaves open high-dimensional interference cancellation by a single jointly selected functional among very different row spaces. It is not a bound on general arithmetic PIR. The factor b is necessary in scale: on an a-by-t array a standard masked row-sum per column has widths a,a,t,t, and outside the requested row every local vector agrees with its counterpart. For t<=a, (b+1)(u+w) is of order N.

In the projective-line construction, each edge has exactly t=q+1 affected labels and the globally mixed physical rows agree everywhere else. Bound (2) rules out balancing the upload, syndrome width and size of the exceptional sets all at N^o(1), even if a different query generator were to replace the projective incidence matrix.

Run python3 -B check.py and compare stdout with exact.log. The harness checks the actual physical global matrix in two finite planes, reconstructs one integer decoder per target using explicit row minors, and tests all true query seeds at q=2 plus nonzero seed representatives at q=4. The growing claims and every-seed results follow from the displayed identities. No exhaustive large-query search is being used.

Run `python3 -B restriction.py` and compare with `restriction.log` for an independent binary truncation of the same physical matrices. It tests all 128 projections of the seven database coordinates, all fair masks, and every incident point/line assignment: 21,504 restricted honest edges with target retained, 5,376 projections retaining only the target of its line, and 1,344 exact rational mixture-overlap inequalities.

## Sharper stopping test for the actual query family: uploads alone

The local colors can belong to any common finite alphabet. Let X,Y be the two vectors of colors of all database positions, each local vector entirely determined by the site's query. Write d(X,Y) for their Hamming distance. Interpret a zero numerator at d=0 as zero. For an arbitrary perfectly private per-target true query coupling,

    sum_i E[ 1[X_i != Y_i]/d(X,Y) | i ] <= H(P) <= 1+(H(Q_L)+H(Q_R))/2,       (3)

where P is the mean of the marginal laws of the two full color vectors. This does not use the answer widths, linearity, or a particular syndrome. To prove it, fix an exposure order of positions and sample a true edge for target i. Let A_i be the event that the two colors differ at i but the vectors agree on every preceding position. Write Z for a vector with mixture law P. For each previous prefix s of positive P-probability select a most frequent next color with conditional probability m. On A_i at least one endpoint has a nonmodal color after s. Also the mass of a pair sharing prefix s is at most the minimum of the two marginal prefix masses. Hence

    Pr[A_i and prefix s] <= P(s) min(1, 2(1-m)).

The entropy of the conditional color distribution is at least that last minimum: for m<=1/2 use min-entropy >=1, and for m>=1/2 merge nonmodal outcomes and use binary entropy h(m)>=2(1-m). Summing over prefixes bounds Pr[A_i] by H(Z_i|Z_preceding). The chain rule now bounds the sum over targets by H(P) for every fixed order. Average over a uniform random order: on any edge with different target colors, A_i occurs exactly if i is the first differing coordinate, with probability 1/d(X,Y). This proves (3).

In particular if a fraction theta of honest edges have a differing target and at most t total differing labels, the average upload entropy alone is at least theta N/t-1, irrespective of all native replies. If all edges have this property, the shared-syndrome design with its displayed 2t+ceil(log M) physical rows therefore has total width Omega(sqrt(N)); a general answer code need not have width proportional to t unless independently proved. For the projective-plane query family (3) gives an independent Omega(q) upload requirement even though the explicit map is longer.

The original restricted row-space estimate also strengthens by this argument. Fix a reveal order, project the rows to the prefix ending at i and on each true edge maximally couple the two projected uniform laws after shifting one by e_i. With probability 2^-gap in that prefix the unshifted rows agree before i and differ at i. Apply the same conditional-entropy proof to the target-independent mixture of full uniform local rows. On a good edge, i precedes every one of its at most b exceptional coordinates with probability at least 1/(b+1), and in that event the projected gap is <=c+1 as above. Taking expectations in the chain bound proves

    theta N <= 2^(c+1)(b+1) K.                                      (4)

Equation (4) still needs F2-linear physical replies, unlike the color-vector query obstruction (3).

An edge-dependent decoder may choose its witness from a menu. Suppose each endpoint locally generates B full coloring vectors and on a fraction theta of honest edges some pair of menu positions differs at the target and on at most t positions in total. Pick uniform local menu indices. For each true edge, couple the indices by a permutation mapping its witness on the left to its witness on the right; the augmented local marginals are target-independent and the witness is hit with probability 1/B. Equation (3) now gives theta N <= t B (1+average upload entropy+log_2 B). If k disjoint pairs of menu entries witness the property on an edge, extend that partial matching to a permutation and replace 1/B by k/B there. A polynomial-width response can offer exponentially many linear combinations, so this menu bound specifically tests limited lists of candidate global probes.

## A growing common cut readout attaining the architectural square-root scale

There is a denser shared-signal family than the projective construction with a smaller upload. Use N=binom(m,2) records indexed by the unordered pairs of m vertices, m>=4. For a pair T of vertices, the database positions in the cut delta(T) are the unordered pairs having exactly one vertex in T. There are t=2(m-2) of them. Assign each target i to an incident cut delta(T), bijectively: the bipartite graph on all record pairs and all two-vertex choices T is t-regular on both sides. Hall's condition follows by counting edges from any set of left vertices. The matching is deterministic public preprocessing. Every T is used. Every two records co-occur in some used cut: for disjoint record pairs select one endpoint of each, and for pairs meeting in one vertex select their two nonshared endpoints. A data-independent identifier coloring injective on every used cut would need N distinct identifiers.

Sample an m-bit uniform right mask r. Give the other site r XOR 1_T. At either site the mask bit of record {x,y} is the parity of its vertex bits r_x,r_y. Thus for every seed the color difference is exactly the cut indicator mod 2, and is +1 or -1 over the integers on every affected record. Each complete query is a uniform m-bit string. The sites share exactly the same physical projection C described above. Take M=N, listing all cuts, and recover the signed target by the integral decoder. In particular characteristic 2 and odd characteristics use the same generated circuit, with no characteristic-specific inverse. Padding to the next triangular number covers all database sizes.

The four lengths for this protocol are m, m, 4(m-2)+ceil(log_2 N), 4(m-2)+ceil(log_2 N). Their sum is Theta(sqrt(N)). No site receives a list of fragments or sends a row range reserved for some cut. The lower bound (3) gives an Omega(N/t)=Omega(m) upload in this class even with arbitrary answers; the global syndrome has O(m) physically shared rows. This example thus reaches the square-root floor of the particular sparse-difference plus full-erasure-syndrome strategy. Its logarithmic cost remains of order log N. In particular it does not improve the all-field baseline.

Run `python3 -B cuts.py` and compare with `cuts.log`. It builds the actual common integer matrices, checks integral recovering minors, all target/seed pairings on 4,5,6,7 vertices, exact support equality and full query permutations.

## A fixed common bank with affine binary colors has an exact rank obstruction

The two growing examples permit a stronger decision than (3). Consider any private protocol whose sites both answer with the fixed bank C times diag(b_q) applied to the database, with b_q(z)=g(z)+<q,f(z)> over F2. Let u be the complete binary upload width and w the number of bank rows. Native F2 is enough for an obstruction. Fix any common right query r of positive probability for all targets, using privacy, and choose a true left partner q_i for each target. Even with arbitrary joint decoders the unit e_i lies in the sum of the two row spaces. Thus there exist rows a_i,c_i in row(C) giving

    e_i = a_i hadamard (b_{q_i}-b_r) + c_i hadamard b_r.

Stack over all i. The matrix of the first bank factors a_i has rank at most w. The matrix with rows b_{q_i}-b_r has rank at most u since its (i,z) entry is <q_i-r,f(z)>. The entrywise product of matrices of ranks k and l has rank at most kl by expanding both in rank-one terms. The last unrelated correction matrix is C-precomposed on the left and multiplied by a fixed diagonal on the right, hence has rank at most w. It follows that N <= (u+1) w. If the all-zero quiescent color query is in the private common support, take b_r=0 to give N <= u w. Both positive instances have such a right query. This proves a square-root lower bound on the four-message sum for the whole affine-color common-bank architecture even if one dispenses with full erasure recovery, jointly redecodes all physical answers, or uses all possible linear combinations. The K_m construction obtains its order. Arbitrarily different native banks at two sites with the same stipulated form give the same argument up to one additional w term if the difference term cannot be merged.

More generally one can replace u by any upper bound on the binary row rank of the matrix of genuine color shifts at the fixed endpoint. For instance degree at most k in the u upload bits gives at most sum_{j=1}^k binom(u,j) by expansion in squarefree monomials and subtracting the common row. This statement does not constrain masks of high binary degree or unrestricted query-dependent readout matrices.
