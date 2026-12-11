# One common readout of a privately multiplied database polynomial

This tests a more aggressive compression than sending complete interpolation residues. The local query multiplies a **single global database polynomial** by a full mask polynomial; each server transmits only a public set of linear readouts of the result. A high coefficient combines data from many positions. There are no per-shard query or answer banks. The actual coefficient rows may be nonlinear functions of all the upload bits.

## Candidate and four widths

Let A_F=F[T]/(T^N) and encode the N records as f=sum_{i=0}^{N-1} X_i T^i. Let h=ceil(log2 N), r=h+1, and v_i=(1, the h binary digits of i). From N independent fair bits beta_j form the **integer** query q=sum_j beta_j v_j, and send q to one server. Send q' obtained by replacing beta_i with 1-beta_i to the other. Encode each nonnegative exponent in w=ceil(log2(N+1)) bits. Both entire query laws (apart from a fixed role bit if used) are exactly the pushforward of the same fair law under beta -> sum beta_j v_j: toggling i is a bijection on the full seed space. The law of the possibly correlated exponents need not be uniform. The servers never receive beta itself.

Use U_0=1+T and U_{j+1}=1+T^{j+2} for j=0,...,h-1 in the truncated algebra. The server computes

    G(q)=product_j U_j^(q_j),       R_i=product_j U_j^(v_i,j).

Each target unit has constant coefficient one and linear coefficient one. The listed units can coincide for some boundary parameters; the privacy, recovery and rank arguments do not assume distinct units. On every honest edge G(q')=G(q) R_i or G(q) R_i^-1, with sign known to the client. The initial design calls for w_L,w_R fixed public F-linear measurements of the coefficients of G(q)f and G(q')f. The measurements need not be coefficient projections or contiguous windows; linear forms of arbitrary high complexity are allowed. Their choices may differ by role. The client's decoder is unrestricted. Thus the wire counts with an identical padded role-tagged server circuit would be

    rw+1, rw+1, max(w_L,w_R), max(w_L,w_R).

The uploads are O(log^2 N) bits each. If the two output spans could be small they would serve all targets from the start. The full masked rows are genuinely coupled across data positions. The client has the original fair tape and both polynomial multipliers. Polynomial time suffices for query generation, the bounded-width bit arithmetic, masked multiplication by repeated squaring, linear measurements with uniform public coefficients and the triangular reconstruction described below. No native randomness, native equality test, or division is required by the explicit protocol.

## The simultaneous true-mask test

Write lambda_i(f)=[T^i]f and M_u for multiplication by u. Suppose that all demanded coordinates can be recovered at every honest seed over some finite field F. Each pair of packets is linear in f for that seed. Thus lambda_i belongs to their row sum even if the client decodes nonlinearly: the common linear kernel must annihilate the requested coordinate. Let W_L,W_R be the spans of the public readouts *before multiplication*. On every seed with beta_i=0 we obtain

    lambda_i M_(G^-1) in W_L + W_R M_(R_i),                 (1)

where G is the left multiplier at this seed. The right side is a single fixed space for this i, however many complete local q values arise at the left. Proving that lambda_i belongs to the sum at one special mask would miss this requirement.

Take i=N-1 and vary all the other N-1 honest bits. In particular the left side of (1) ranges over all squarefree products of the R_j^-1 applied to the top covector lambda_top. By ordinary signed inclusion-exclusion its span contains

    lambda_top M_(product_{j=0}^{k-1}(R_j^-1-1)),    0<=k<N.

Every R_j has constant term one and coefficient of T equal to one. Hence each such product has lowest nonzero power exactly T^k with coefficient (-1)^k, a unit in all characteristics. The corresponding row vanishes on data coordinates above N-1-k and has a unit at position N-1-k. These N rows form an integral triangular basis. Consequently w_L+w_R >= N, in particular also in characteristics 2 and 3. The common query can be exponentially more compact than a list of all N independent flips; its valid rows on a whole family of honest masks are what make the proposed readout wide.

The bound is tight at the level of these actual widths. Set k=ceil(N/2). One site sends coefficients 0,...,k-1 of its masked product; the other sends coefficients k,...,N-1 of its own, padding as necessary. Because both multipliers have constant term one, the client recovers f coefficient by coefficient in increasing order, using the left mask for the prefix and the right for the suffix. This reconstructs the entire database on every seed and works over the integers before any specialization. The costs are rw+1,rw+1,k,k, with two servers, one round, full-query privacy and uniform polynomial generation. Their total logarithm is Theta(log N), much larger than the baseline O((log log N)^2 log log log N). This is a deliberate stopping test, not an improved PIR rate.

## Changing all of the generators does not fix this polynomial template

Take **arbitrary units** R_0,...,R_{N-1} of A_F, still use the honest product G=product_j R_j^beta_j and toggle the target bit. One need not assume the particular compressed exponent implementation, uniform distribution on G, a low valuation, or a known efficient representation of these new units. Write W=w_L+w_R. We obtain an input-independent obstruction

    N <= w_L + w_R (W+1).

Indeed the map u -> lambda_top M_u is a vector-space isomorphism A_F -> A_F^*: it reverses the coefficient vector in the monomial basis. Condition (1) implies that the span of all squarefree inverse products of j != top in A_F has dimension at most W. Multiplying by the unit product of all these R_j takes inverse squarefree products bijectively to forward squarefree products via complementation. Thus dim span{1,R_j: j != top} <= W. Adjoining the exceptional R_top raises this dimension by at most one. At the zero seed, for *every* i, lambda_i lies in W_L+W_R M_(R_i). The common span over these i has dimension at most w_L + w_R times dim span{R_j: all j} by bilinearity in the public readout and multiplier. The N demanded covectors are independent. This proves the displayed inequality and forces W=Omega(sqrt(N)) even with free uploads and arbitrary joint decoding.

The obstruction survives arbitrary invertible linear mixing of the N input records into this single polynomial. Any basis of requested functionals on A_F has a functional lambda with lambda(T^(N-1)) nonzero. The map u -> lambda M_u is then an isomorphism: for u nonzero of valuation d, evaluate the map on T^(N-1-d) to get the leading coefficient of u times lambda(T^(N-1)). Pick its target i in the proof above in place of top. For the particular units with linear coefficient one the triangular argument also survives: products of the first k directions omitting i have valuation k, giving an algebra basis, and the isomorphism transfers it to the readout rows.

A limited number of parallel polynomial components does not fix the problem either. Suppose A is a product of m truncated univariate algebras with total dimension N; a packet row may mix all m components arbitrarily before transmission. From any basis of demanded functionals choose a set J of at most m functionals jointly separating multiplication, by choosing one nonzero on the top monomial in each component. To verify separation, apply an unknown multiplier u to a test input supported on a component where u is nonzero and use the preceding valuation argument there. On honest seeds fixing every target bit in J to zero, the common inverse squarefree product space generated outside J has dimension at most |J|W: its injective joint image has each marginal in the corresponding right side of (1). Complementation outside J and then adjoining its |J| omitted generators gives dim span{R_i} <= |J|(W+1). The simultaneous zero-seed argument proves

    N <= w_L + m w_R (W+1).

This proof holds for any commutative unital algebra and any such set of m jointly separating targets. For a product of local components, it applies even if a server mixes every component into every row, with arbitrary invertible recoding of all records. A putative subpolynomial W in this template must use at least N^(1-o(1)) components. The argument leaves that many components, noncommuting masks, and additional local-query-dependent subspaces beyond a fixed common multiplier open. None is a constraint on arithmetic PIR in general.

Run python3 -B check.py. For N=3,5,7 it computes the actual bitpushforward multiplicities for every target, performs the two role-specific integer reads on every honest seed and every unit database plus a signed database, verifies the complete common top-target orbit ranks in five characteristics, and checks the signed triangular pivots in the integer truncated algebra. The growth and all-field assertions follow from (1) and the integer triangular proof.
