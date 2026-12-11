# Independent labels force a common rectangle for factorwise pairings

Let the data consist of the independent native-field entries X[i,j], with I first labels and J second labels. Assume that the addresses have two public projections and that every true edge for (i,j) above a left projected site (u,v) ends above (s_i(u),t_j(v)), where each s_i and t_j is a bijection of the corresponding role's address sets. The projected seeds can be correlated, nonuniform, or supported on a strict subset. The *whole* left distribution and the *whole* right distribution are each independent of the target. Replies and edge decoders need not be linear.

**Exact rectangle.** First suppose the projected addresses are the whole queries. Fix any (u0,v0) in the common left support and one target i0 of the first child. Put a=s_i0(u0). Then

    L_i=(s_i^{-1}(a),v0),       R_j=(a,t_j(v0)).

Every R_j occurs under (i0,j), so occurs under (i,j) by right privacy. Its unique predecessor at (i,j) is L_i. That true edge occurs with positive probability. For every i,j the decoder for one seed on that edge can be fixed publicly for the proof. Reading I left and J right responses now determines all I J independent entries of X. Therefore

    I b_L + J b_R >= I J

in fixed-width native field elements. Counting at the native field itself suffices. For J=I=M at least one download is M/2, where M=sqrt(N). This remains true under any changes to either server's answer or client decoder. This proof uses the intact pair of query marginals, the projected product of bijections, and correctness on every supported edge. Perfect privacy does not allow a correlated joint seed to remove this rectangle while retaining those pairings.

This covers a tempting relabeling of the demand. If public permutations form a one-factorization, write j=pi_d(i), with d unique for each pair. The map from (i,d) to (i,j) is bijective. Separately privatizing i and the offset d (e.g. d=j−i), even if the second map now appears mixed in the old label coordinates, produces the same rectangle on the relabeled independent data X[i,pi_d(i)].

**Which new comparisons have to pay.** For an exact tensor-based child, at these L_i endpoints every old same-end linear tensor is in E1 tensor U2(v0), where E1 is the full first label space; similarly every old right tensor lies in V1(a) tensor E2. Initially give all these old scalar functionals for free. The subspace of databases V1(a)^perp tensor U2(v0)^perp makes every such old value zero. The two orthogonal complements admit information sets P,Q of sizes p=I-dim V1(a) and q=J-dim U2(v0). Restriction to P times Q on this database subspace gives p q arbitrary independent entries: choose bases systematic on P and Q and take their tensor products. Running the previous argument only for these p q targets proves

    p c_L + q c_R >= p q,

where c_L,c_R count only the paid additional responses. They can be nonlinear and depend arbitrarily on the full address. This result concerns the specified old tensor banks; the width result without free rows has no such assumption.

**Cross-dependent auxiliary states, including arbitrary stochastic coupling.** Keep the projected child pairing but allow the two actual queries to have hidden refinements of each projected site. Suppose every left fiber has at most K states. No corresponding bound is needed on the right. The analogous result holds with roles interchanged. Fix the preceding projected rectangle. For each L_i independently take k=ceil(sqrt(K)) samples from the conditional left query law there; for each R_j take k independent samples from its conditional right law. Exact whole-query privacy defines these laws without using the partner. Conditional on the projected edge, the original scheme for (i,j) couples exactly those two marginals: uniqueness of the projected successor and predecessor is used on both sides.

For fixed i,j, give the right samples independent virtual left partners according to this actual coupling. Their marginal is k independent draws from the same law mu_i as the actual left samples; the two lists are independent. A common state in both lists guarantees at least one true physical edge between the sampled tables. To verify the probability, set S_d=sum_x mu_i(x)^d and let Z be the number of cross-list equality pairs. Then v=E Z=k² S_2>=1 and

    E Z² <= v²+2 k³ S_3+v <= v²+2 v^(3/2)+v <=4 v².

The first inequality counts the two ways to share one sample index, and S_3<=S_2^(3/2). Cauchy-Schwarz gives Pr(Z>0)>=1/4. Virtual partners may be coupled afresh in this proof for each individual (i,j); they are not part of the common sampled tables. By linearity one deterministic choice of common tables contains actual edges for at least IJ/4 different targets. Hence

    k(I b_L+J b_R) >= IJ/4 .

The free-row variant is k(p c_L+q c_R)>=pq/4 by sampling just P,Q, assuming all free old rows over a lifted endpoint still lie in the stated old tensor spaces. File lengths and query widths do not enter this counting proof. With M by M labels and desired width at most 2^{O(a²)}, a refinement preserving a factorwise projection needs a maximum fiber of cardinality at least M²/2^{O(a²)} on BOTH roles. This is a bound on the number of possible refined queries per projected site, not on the number of additional uploaded field elements. Even O(log M) additional bits may permit such a cardinality.

**Actual additive direction test.** For a translation graph with direction d_ij in a finite abelian group G, form gamma_ij=d_ij-d_i0-d_0j+d_00 and D=<gamma_ij>. In G/D the directions decompose as a_i+b_j. The earlier rectangle argument also applies directly to these sums when they live in one group: starting at any supported u0 under the baseline row i=0 take L_i=u0-(a_i-a_0), R_j=u0+a_0+b_j. The uniqueness of the predecessor gives a true projected edge. Each lift has at most |D| hidden states. The preceding bound follows with K=|D|. In particular, appending any number of homomorphic encodings of j−i to a separable translation still has D=0 (trivial group, cardinality one). A single genuinely mixed register with only M possible values still forces width Omega(sqrt(M)) in the balanced case.

For the actual Boolean moment direction modulo m, partition a fully free face between independent sets of physical label bits A,B and set all other bits to zero. Anchor both variable groups at their zero vectors. The projected mixed differences gamma are exactly the monomials whose true names on this face use a variable from both A and B; all other coordinates are zero. If there are u such names, D is precisely (Z/m)^u, embedded in the indicated coordinates. To see the span, evaluate at Boolean labels whose one sets are these u names and order by size. The restriction/containment matrix is triangular with ones on the diagonal and is invertible even at composite m. Thus the test tracks the actual mixed part of the dictionary. When u is already large the estimate can be vacuous. No claim that the entire archived growing dictionary has a sparse balanced cut follows from this argument.

Run check.py for exact projected and lifted support and birthday counts on a correlated nonuniform child-query example, plus the mixed-direction unit minor. No private data or numerical statistics are required for the proofs.

## Arbitrary joint permutations and the size of a true rectangular defect

The same stop test has an intrinsic version for a change of queries. Suppose every ordered target (i,j) has a deterministic bijection F_ij from the common left support to the common right support, with no product structure at all. Fix any row 0 and column 0; define

    A_i=F_i0,      B_j=F_0j F_00^{-1},
    D_ij=B_j^{-1} F_ij A_i^{-1} on the right support.

Then F_ij=B_j D_ij A_i. The D's are genuine permutations of the supported physical queries. In the nonuniform case they even preserve the right marginal, although the combinatorial proof needs only its support. Let O be ANY orbit of the group they generate and K=|O|. Choose two independent uniform k-subsets U,V of O, k=ceil(sqrt(K)). The public left address lists (for the proof) are A_i^{-1}(U), and the right lists B_j(V). A pair for target (i,j) is present if D_ij(U) intersects V. The image is a k-set, and

    Pr(hit) = 1-binom(K-k,k)/binom(K,k) >= 1-exp(-k²/K)

with zero numerator if K-k<k. One common selection therefore gives k(I b_L+J b_R)>=(1-exp(-1))IJ. A singleton orbit gives the full exact rectangle. Thus even if each label-dependent bijection acts densely across the entire joint query, a separable ordered composition A_i then B_j, or one whose remaining defects all act in a common short orbit, cannot solve the independent problem at short width. For balanced labels every orbit, for every anchor and on each applicable target rectangle, must have K>=M²/2^{O(a²)} to reach the desired download. This is only a necessary condition. In the additive case O is precisely a coset of the centered mixed-difference group. No commutation of the original permutations is being assumed.

The final test in check.py uses S_3 as the true query space. Two noncommuting three-way role permutations surround nontrivial joint target defects, which generate two-element right-support orbits. Its two-vertex lists cover all nine independent labels. It constructs true queries using the full (non-factorwise) permutation on S_3.

## Joint selection among several child pairings

This extension does not assume a unique projected predecessor. It also works when the commonly anchored full rectangle used above does not exist. Let the two native response widths be w_L and w_R. Suppose every honest edge of (i,j) has a publicly definable intermediate label h, with its actual left site in a set L_i(h) and right site in R_j(h). No fixed distribution of h is imposed; a choice of one h for each honest edge suffices. Let mu,nu denote the two complete query marginals, and put

    r_i(h)=mu(L_i(h)),      c_j(h)=nu(R_j(h)).

If the honest coupling for target (i,j) assigns mass p_ij(h) to h, one has p_ij(h)<=min(r_i(h),c_j(h)) and sum_h p_ij(h)=1. For fixed h and threshold t>0 take the i with r_i(h)>=t and the j with c_j(h)>=t. For every cell with p_ij(h)>0 amongst these labels, an actual supported edge exists in the union of the corresponding L and R lists. Independent-cell recovery by this pair of address lists gives

    number of these cells <= w_L sum_{i:r_i(h)>=t}|L_i(h)|
                             + w_R sum_{j:c_j(h)>=t}|R_j(h)|.

Integrate in t and sum over h. Each counted cell receives weight min(r_i,c_j)>=p_ij. The exact consequence is

    IJ <= w_L sum_{i,h}|L_i(h)| mu(L_i(h))
        + w_R sum_{j,h}|R_j(h)| nu(R_j(h)).

This weighted conclusion can improve on each maximum-degree bound. Finite sums suffice: order the finitely many probability levels and telescope. It allows probabilities or the coupling to depend on all of (i,j) as long as the *two full marginals* are the target-independent mu and nu.

For the concrete choice h=(first child's right site, second child's left site), suppose the first child's allowed i-relation has outdegree at most d1 and indegree at most e1. The second child's j-relation has outdegree at most d2 and indegree at most e2. These are upper bounds on all options, including options whose selection uses the other label and the complete seed. There need not be any fixed choice of orientation, a chosen channel may be used rarely, and an individual allowed pair need never occur. For h=(a,b), L_i(h) consists of up to e1 ordered left sites (u,b); a left site lies in at most d1 lists for its i. Similarly |R_j(h)|<=d2, and a right site lies in at most e2 lists for its j. Thus

    IJ <= (d1 e1) I w_L + (d2 e2) J w_R.

In particular if both children allow at most D bijections per label, this gives w_L+w_R>=M/D² for the balanced M by M database. The derivative formula allowing different lists at every base site only needs the actual indegree/outdegree, not a globally named list of D permutations. Even D=2^{O(a²)} on both children is insufficient. This is a lower bound on arbitrary native replies; no decomposition of local effective rows is hypothesized here. Introducing genuinely many possible projected child transitions, giving one component access to the opposite label beyond those lists, or losing the stated local intermediate-label relation requires new analysis.

The optional-pairing test makes the low bits of the two shifted child addresses swap on a private true permutation. Only one parity of target columns ever uses any fixed midpoint, so no midpoint carries all colors. It verifies the exact weighted inequality by rational finite sums, for D=2 and 16 independent demands.

One can count only *new* comparisons in this bounded-choice theorem as well. Fix h=(a,b) and a threshold with sets I',J' as above. Restrict the independent database support to the active cells of I' times J' at this h. All free same-end product rows together lie inside the ambient space E1 tensor U2(b) plus V1(a) tensor E2: even if every conceivable such row is free, their restrictions to these active cells have total rank at most |I'| dim U2(b)+|J'| dim V1(a). Restrict first to the full grid I' times J', then to its active cells to see the bound. Thus in the threshold inequality add these two terms to the paid row cost and replace w_L,w_R by the additional widths c_L,c_R. Integrating gives, for uniform local dimension bounds u2,v1,

    IJ <= I(d1 e1 c_L + d1 u2) + J(d2 e2 c_R + e2 v1).

This last step permits a different data restriction at every midpoint and threshold: only the resulting numerical inequalities are summed. It does not impose an unverified global choice of information coordinates.
