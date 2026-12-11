# Sharp endpoint cuts on two genuine protocols

Write H(A,B) for the number of distinct targets for which some actually supported ordered query pair lies in A×B. A transcript containing the replies at all these physical endpoints recovers each caught target: use one preimage seed of its chosen edge, publicly fixed independently of the database. Therefore H(A,B) ≤ |A| ℓ_L+|B| ℓ_R over a native field, even for nonlinear arbitrary reply and decoding functions. None of the address sets below is assumed to be the support of a private subprotocol. Privacy concerns the unchanged honest experiment.

## AIS §5.2: nearly the whole gradient width is forced by the queries

Use the physical query generator in Applebaum–Ishai–Shechter, [§5.2, “PIR on the Line”](https://opencryptology.org/2026/1224.pdf). There are N distinct triples S⊆[m] (possibly only part of the layer). The line through e_S, its 0/1 indicator, is evaluated at distinct nonzero λ₁,λ₂ in F. The queries q₁=e_S+λ₁v and q₂=e_S+λ₂v with uniform v∈F^m are individually exactly uniform. We study this precise main protocol over |F|>2; characteristic three itself gives a worst-field test. No step needs the paper's separate small-field workaround.

Set κ=λ₂/λ₁. The complete support condition is q₂=κ q₁+(1−κ)e_S. Let G be a D-regular simple graph on [m], 1≤D≤m−1, mD even (any even such D is realized by a circulant). On the left table put m singleton addresses q₁=−(1−κ)e_a/κ. On the right put one address q₂=(1−κ)(e_b+e_c) per graph edge {b,c}. For any a outside that graph edge this exact pair occurs for S={a,b,c}, with the honest mask v=(q₁−e_S)/λ₁. Multiplying e_a or the pair indicators by the displayed nonzero scalars does not merge any named addresses. The reverse orientation works with κ replaced by its inverse and the two roles exchanged.

Count distinct caught triples before imposing the N-record restriction. There are |E(G)|(m−2) incidences of an edge of G with a containing triple S. A triple containing h≥1 chosen graph edges is counted h times and only h−1 duplicates need to be removed. Since h−1 ≤ binom(h,2), all duplicates are charged to pairs of incident graph edges, whose total is m binom(D,2). Thus at least |E(G)|(m−D−1) distinct triples are caught. Let θ=N/binom(m,3). Permuting the ground coordinates of G uniformly puts any fixed triple in this captured family at the same probability; for some fixed permutation at least θ |E(G)|(m−D−1) *physical* targets are caught. No demand set or seed is privately resampled. Consequently

    ℓ_R ≥ θ(m−D−1) − 2ℓ_L/D,
    ℓ_L ≥ θ(m−D−1) − 2ℓ_R/D.

These are download tradeoffs on every field admitting the two nonzero evaluation nodes. Taking m minimal gives θ>(m−3)/m (at the full layer θ=1). If the opposite download is O(m), selecting D nearest an allowed even integer to √m gives ℓ_s≥m−O(√m) individually. If the opposite download is merely o(m²), choose an even D=o(m) with ℓ_other/(m D)→0 to get ℓ_s≥(1−o(1))m. In equal-width interfaces this gives ℓ≥m−O(√m) without a prior download upper bound (if ℓ>m this conclusion is already true). The actual two answers have m+1 coordinates each, so the endpoint constraints alone give their leading-order optimum for the fixed query graph. Each upload is exactly m native symbols. Thus the total with these actual addresses is bounded below by 4m−O(√m) when both downloads are O(m), and for the optimal equal-width interface this compares with 4m+2. If roles are allowed to be unequal, the same leading sum lower bound holds globally: if either width exceeds 2m the sum bound already holds, otherwise apply both tradeoffs.

For this example the two native marginal affine spaces have dimension m and the joint affine image also has dimension m. The previous independent-representative test pays the factor |F|^(m/2) and does not explain this bound. The new tables instead exploit the actual target directions. These fixed-query limits do not lower-bound arbitrary AIS protocols.

## The full-matrix bit-mask graph: exact optimum in every characteristic

Take N=hk independent native records X_{r,c} (h≥1 rows and k≥1 columns). Draw h unbiased bits v and send v to the left and v XOR e_r to the right for target (r,c). Each full message is uniform, i.e. exactly private for all targets. Each endpoint returns the k masked column sums Σ_j v_j X_{j,c}. The target is the signed right-minus-left difference at its column, multiplying by 1−2v_r. This uses only integer polynomial operations, yielding the unit over every finite field for every seed. Both roles use the same answer circuit, both uploads comprise h bit-valued native field elements and both downloads k native symbols. This query is the familiar masked row scheme, also used as the base in [the previous checkpoint](../../apir-cross-field-lower-round/bad/LATTICE.md).

Let A,B be nonempty sets of actual bit-addresses. A row r contributes either k targets or none. Pick exactly one honest edge for each of the t caught rows, respecting the named endpoint role even if one bit string is used on both sides. The resulting bipartite graph is acyclic. Along any simple cycle the XOR of its edge directions is zero by cancellation of vertex names, but the chosen directions are distinct standard basis vectors. Hence t≤min(h,|A|+|B|−1). This proves the exact cover density

    max H(A,B)/(|A|+|B|) = hk/(h+1).

The upper bound follows by allowing |A|+|B| to vary in the preceding inequality. It is attained with A={0}, B={e₁,...,e_h}, and also by swapping roles. In particular ℓ_L+hℓ_R≥hk and hℓ_L+ℓ_R≥hk for arbitrary replies. At h=k=m, the optimal common fixed width is exactly m because ceil(m²/(m+1))=m; the transmitted column sums achieve it. This gives an all-finite-field, purely fair-bit benchmark at which no choice of characteristic can improve the actual maximum density, while the density does capture the optimal download width after integer rounding. More generally, every generator transmitting literal bit strings has identical labeled support at every characteristic, since distinct 0 and 1 remain distinct over every field. Fair coins alone do not imply this when the transmitted coordinates are arbitrary encoded integers.

## Reproduction

Run python3 -B check.py and compare with exact.log. This is a tiny check of the endpoint equations and the distinction between labels and edges. The asymptotics above are proved on paper.
