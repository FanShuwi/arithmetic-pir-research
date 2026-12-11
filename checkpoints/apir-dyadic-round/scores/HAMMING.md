# A common database summary for candidate dense score replies

Take the genuine dyadic query x and y=x+v(i) in (Z/m)^r on labels z in {0,1}^n. There are N=2^n independent native records. The coordinate v_A(i) is the Boolean monomial on A, with A in the downward-closed dictionary Δ. The modulus is the least power of two above r, so m>n when all singletons are present. The following discussion tests a candidate reply, and keeps this entire query pair unchanged.

## The stationary Hamming candidate

Let c_j be arbitrary public weights in a finite group K=(Z/m)^b. A bank can form the joint score

    S_x(z)=x_empty sum_j c_j z_j + sum_j c_j (1−2z_j) x_j.

The displacement is exactly sum_{j:z_j != i_j} c_j. If one component of every c_j equals one, the target is the unique stationary column, since 0≤distance≤n<m. Give each endpoint the entire vector of sums of the database in its score buckets, allowing an additional arbitrary public column hash h(z) valued in a set of size H. Each bucket can also be multiplied by any weight in a fixed u-dimensional space W of column functions over the native database field. W may contain completely dense, high-degree functions. Coefficients may be chosen after seeing the entire local query and the bucket. Any postprocessing of these summaries or any joint client decoder is allowed.

Split the physical bits into L and R. For *every target* i choose the legal left query x_empty=0, x_j=0 on L and x_j=−i_j on R, with any higher coordinates (zero suffices). Thus y_empty=1, y_j=0 on R. The left score is a function of z_R alone; the right score is a function of z_L and the single public value T_R(z_R)=sum_{j in R} c_j z_j. Across all targets a common, stronger transcript therefore consists of all W-weighted cell sums in the two fixed partitions

    (z_R,h(z)),          (z_L,T_R(z_R),h(z)).

It recovers all legitimate endpoint summaries on the selected seed for every i, even if the individual weight coefficients use all higher moments. If the protocol is zero-error, this fixed transcript must determine all N independent database coordinates. Its number of native elements gives

    N ≤ H u (2^{|R|} + |K| 2^{|L|}).

Choosing |R| within one half of (n+log₂|K|)/2 yields Hu=Ω(sqrt(N/|K|)) when |K|≤N. If W consists of label polynomials of total degree ≤D, absorb factors on the frozen side into the cell weights to obtain

    N ≤ H [2^{|R|} V(|L|,D) + |K| 2^{|L|} V(|R|,D)],
    V(t,D)=sum_{j≤min(D,t)} binom(t,j).

At a balanced cut, log₂(|K|H)=o(n) therefore excludes every D≤(1/4−eps)n for fixed eps>0. The same fixed summary rank bounds how many independent target coordinates remain recoverable on these seeds over each given field. The counting argument is valid for any finite native field and arbitrary postprocessing of the prescribed measurements.

## Why genuinely mixed moment scores would be needed

More generally let K be any finite abelian group and suppose a score S_x(z) has displacement S_{x+v(i)}(z)−S_x(z) independent of x for every i,z. For fixed z, the vectors v(1_B), B in Δ, form a basis over Z/m: the Boolean subset zeta matrix is triangular with unit diagonal. Telescoping increments along these generators therefore makes S_x(z)−S_0(z) a group homomorphism of x (all relations are respected by the assumed existence of S). In particular S_x(z)=b(z)+sum_A x_A f_A(z) with m f_A=0. This also shows that a different implementation with exactly the same Hamming increments differs from the explicit formula only by b(z), which may be included in the public hash at a factor ≤|K|.

For an arbitrary such score split the index bits into L,R. Partition moment names into L-only (including empty), nonempty R-only, and mixed. Choose x_A=−v_A(i) on L-only names and zero otherwise. The left scores give at most 2^{|L|} sets of bucket functions across all i. Write M_i(z)=sum_{A mixed}v_A(i)f_A(z). Let s_F be the dimension, in the chosen data field F, of the span over every i and t∈K of the *actual* indicators [M_i(z)=t]. The right score is a function P_{i_R}(z) plus M_i(z), with b(z) absorbed into P. Its bucket indicator at a decomposes as sum_{t∈K}[P_{i_R}(z)=t] [M_i(z)=a−t]. It follows that all possible right bucket rows lie in dimension at most |K| 2^{|R|} s_F. Multiplying by the fixed hash indicators and W basis gives the necessary condition

    N ≤ Hu |K| (2^{|L|} + 2^{|R|} s_F).

This is one common linear measurement space for *all* target-dependent selected query pairs. A demand outside it is distinguished by no decoder operating on the allowed summaries. In the short-width regime every balanced cut must therefore give s_F≥2^{n/2−O(a²)} in each tested native field. The unsliced mixed score's ordinary rank is insufficient to infer the indicator rank. Neither sufficient recovery nor integer decoder coefficients follow from passing this filter. Allowing genuinely query-dependent column features outside W or changing the reply architecture requires another argument.

## A hereditary one-sided version on the full overlapping dictionary

The right-hand score test survives an entirely unrestricted left bank. Freeze any subset of physical index bits to 0 or 1 on a public face of dimension t and restrict the database to that face. Partition its free bits into L,R. Classify actual names A by their intersection with the free bits: put all names whose free part is contained in L, including empty free parts, on the left; put the nonempty R-only parts on the right; all remaining names are mixed. Coordinates containing a frozen zero simply have displacement zero. Take x_A=−v_A(i) on the left class and zero elsewhere. These are real full torus addresses, with at most 2^|L| distinct left sites over all targets in the face. Collect their actual left answers, at most 2^|L| w_L field elements in all. This step even permits nonlinear left answers of fixed width.

On the right the previous mixed-indicator factorization still works with the fixed bits substituted; compute s_F on the actual restricted columns and targets. Collect one set of basis measurements for all necessary right rows. The two collections jointly recover every independent coordinate of the restricted database on its selected honest edge. Counting all possible restricted databases and complete collected outputs gives

    2^t ≤ 2^|L| w_L + 2^|R| |K| H u s_F.

This argument allows each right query to choose its own coefficients and its own postprocessing from the stipulated score/feature summaries. In particular if setting a few physical index bits to zero kills every mixed coefficient on some balanced split of the rest, then s_F=1 there. Fixed short |K|,H,u,w_L with logarithms O(a²) cannot accommodate such a face with t=ω(a²). This strengthens a test on a single split of the full cube: high mixed-indicator rank obtained only by switching on a few special physical bits does not suffice. The theorem targets scores with query-independent additive displacements and a fixed column-feature span; it is not a bound on general dense right rows. For the weighted Hamming example there are no mixed score coefficients at all.

A comparison shows why the hereditary qualification matters. Suppose a dictionary contains all pair names {c,j} at one pivot c (only for this comparison). Append to the stationary Hamming score a second score Σ_{j≠c} x_{cj} z_j mod m. On every balanced full-cube split the mixed increments in the second score contain i_c Σ_{j opposite c} i_j z_j; on fixing i_c=1 the zero bucket is the disjointness matrix on the opposite side. It has full rank over every field, since complementing one subset index gives the unit-triangular Boolean containment matrix. The first Hamming component has zero mixed increments and is uniquely stationary at the target. Nevertheless on the common face i_c=z_c=0 every mixed shift vanishes. The one-sided bound excludes short recovery there. This is a template diagnosis and does not assume all these pairs occur in the archived compiler.

## A single signed integer certificate on a real edge

For additive public hashes h(z)=sum_j d_j z_j in a group of cardinality H and polynomial weights of degree ≤D, there is also one explicit target/cohort yielding a unit-coefficient witness simultaneously in every finite field. Write g_L=floor(log₂H)+1 and g_R=floor(log₂(H|K|))+1. If n≥(D+1)(g_L+g_R), choose disjoint D+1 left blocks of g_L indices each and D+1 right blocks of g_R indices each. On each left block pick two different subsets with equal sum of their d_j's by pigeonhole. On each right block do the same for the pairs (c_j,d_j). Take the first option in every block as the common target i. Use the preceding choice of x so that the left score is blind to left switches and the right score is blind to the right switches (which preserve T_R). The public hash is unchanged throughout. Take the product of the signed two-point differences. Its coefficient at i is exactly one; each degree-D monomial omits an entire left block and an entire right block. In a left bucket sum its two terms across that left block cancel, and similarly at the right. This gives identical full summaries for the zero database and the signed witness, in every native characteristic. The dense-box transfer supplies a genuine integer-count seed as well whenever the score uses the moments modulo m: lift x to the stipulated box, prescribe the target bit absent and insert it.

Run 'python -B check.py'. The 8-bit example uses the empty and singleton dictionary (r=9,m=16), two score channels including true Hamming distance, and a separate two-component public hash. Four disjoint physical pair-switches give the 16-column signed witness for D=1. The program verifies the actual two queries, every live role/bucket/hash/monomial sum, and the target coefficient one. exact.log records its output. The derivations above are paper proofs. The example exercises the genuine formula on all of its witness support; it is not extrapolated to give the asymptotic bound.
