# A sharp interaction threshold on the actual complemented-mask edges

Let the independent native data be indexed by z in [m]^d. In the untagged, genuine axis queries, R is a uniformly random d-by-m bit table and the left table for i is L_t(u)=R_t(u) XOR [u differs from i_t]. The per-site physical pattern of a record is the vector of d looked-up bits. At each fixed complete local mask and each fixed pattern cell, define order k to mean that a transmitted linear weight is a sum of functions of at most k coordinate symbols of z. Scales, coefficients, lookup functions and which axes to use may depend arbitrarily on the entire local query and cell. Multilinear symbols are not assumed; a function of the selected symbols is arbitrary. One may postprocess all these measurements nonlinearly. The class includes returning an arbitrarily large list of all such measurements. The stronger one-sided bound below even lets the other site send any function of its entire database and local query.

**Threshold.** With allowed orders k_R,k_L the full cube has an integer, every-seed protocol when d≤k_R+k_L+1. If d≥k_R+k_L+2 and m≥4 there is one honest right query at which every target has a pair of indistinguishable databases for those orders. For fixed d at the threshold, the separate worst-case download exponents in m are individually tight.

## Constructive joint decoder

At target i each party's query has the same bits at its target symbols; the client knows these bits. For a column z let A,B count axes at which the right, respectively left, projected pattern differs from the target pattern. Each matching symbol belongs to neither set and each mismatching symbol belongs to exactly one. Therefore A+B is precisely the Hamming distance. No server is sent the target pattern or a choice of role-dependent coefficients.

Set g(b)=Σ_{j=0}^{k_R} (−1)^j binom(b,j), with out-of-range binomials zero. It equals one at zero and vanishes on 1,...,k_R. The effective contractions on a true edge are

    right:  1[A=0] g(B);
    left:  −1[B>k_R] g(B) 1[A=0].

On the right, only the target bit-pattern cell contributes. There A=0, so B counts mismatching symbols. Each binomial is an elementary symmetric function in mismatch indicators, consequently an integral sum of functions of at most k_R symbols. On the left, B and the B differing axes are known *from the cell label* to the client. To decide A=0 it suffices to test the actual symbols against the target on the d−B remaining axes: on that complement every mismatching symbol is detected on the right. When B>k_R, d−B≤k_L. Thus the indicated left contraction is locally realizable from the prescribed data measurements. Summing the contractions leaves 1[A=0]1[B≤k_R]g(B)=[z=i]. At d=5,k_L=k_R=2, some honest wrong columns have contributions +1 and −1. The result is the integer unit on all seeds, including those for which one symbol color class is empty.

## Physical answers, common query privacy and four lengths

Here is a fixed-length implementation which uses the complete local mask to pick an integer basis of functions *separately in each pattern cell*. In cell C=∏_t C_t, take the least symbol of each nonempty C_t as its baseline b_t. Each transmitted row is indexed by a subset J of at most k axes and one nonbaseline symbol on each of those axes. It sums X_z in C with those specific J symbols. Constants are included. Any integer function of ≤k axes in this cell is an integer linear combination of these rows. Indeed, one-coordinate indicators for the baseline equal one minus the sum of the nonbaseline indicators. Equivalently the coefficients are the anchored successive differences used by check.py. Rows are packed in a public order computed from the complete local query and padded by zeros to the worst-case width.

Let ν_t count nonempty bit classes on axis t. The exact number of coordinate slots before padding is the sum of coefficients of x^0,...,x^k in

    ∏_t (ν_t+(m−ν_t)x).

This follows by distributing the nonbaseline and baseline choices over the cells. Increasing a single ν_t by one changes this partial sum by the x^k coefficient of the product on the other axes, which is nonnegative. All ν_t=2 are jointly attainable in the raw interface when m≥2. Thus the physical padded width is

    B_k(d,m)=Σ_{j≤k} binom(d,j) 2^(d−j) (m−2)^j.

With separate widths the four messages are dm,dm,B_(k_L),B_(k_R) (uploads carry literal bit-valued native coordinates). With identical AIS answer interfaces let both servers emit the same B_max(k_L,k_R) menu. Each endpoint's lookup table is a uniform string since the shift is XOR by a target-dependent constant. The complete joint law across two sites is not required to hide the target. The database enters only through linear sums; integer contractions and cancellation specialize to every finite field. Dynamic indexing and packing can be implemented by enumerating all pattern names and candidates, computing their valid ranks using Boolean circuits, and testing equality on those known rank bits. Direct enumeration is polynomial in N=m^d (2^d≤N and (m+2)^d≤N² for m≥2); binomial coefficients have O(d) bits. The generator and the decoder can use the same enumeration, including on zero-padded target inputs. No native zero test or division is used. The unrestricted raw-mask protocol is stated here; any tagged orbit revision also has to specify its role bank and charge its actual tape.

## A width bound even with an unrestricted opposite reply

Assume the left measurements have order k_L<d. Fix one actual complete right mask, fixed target symbols on a set J of k_L+1 axes, and one alternative with *opposite right bit* on each of those axes. A binary raw mask with both colors present there suffices. Let i vary over every tuple on the remaining axes, holding its J symbols fixed. Use one fixed linear database restriction, independent of those target choices: on J take the tensor product of (point mass at the target symbol minus point mass at the chosen alternative), and tensor that signed face with an arbitrary native database Y on the remaining d−k_L−1 axes. All other entries are zero. For every such i the genuine left mask is constant on each selected pair: the alternative was complemented but the target was not.

Fix the remaining symbols of a data column. The entire J-face now has one left pattern, on one fixed left query. Every ≤k_L-coordinate summand misses at least one of the k_L+1 signed axes. Summing over that axis kills it, for **each** local weight function on that query, over every field. The left reply on this restriction is therefore the same as on zero for all the chosen targets. Their left queries may differ. They all share the *same right query*, and the client must be able to read every Y coordinate. By counting distinguishable native tuples, the right reply satisfies

    ℓ_R ≥ m^(d−k_L−1).

The swapped inequality ℓ_L≥m^(d−k_R−1) follows by fixing any feasible left query with the requisite opposite-bit pairs and solving the involutive shift for each right query. No condition on the unrestricted endpoint's interaction order, rank, or decoder is used in each separate bound. At d=k_L+k_R+1 the powers are k_R,k_L respectively, matching the constructive download exponents for fixed d and growing m. If k_R+k_L=d−1 and d≥3, at least one of the two downloads has length ≥N^(1/3). In particular, nearly full order at *both* sites is necessary for subpolynomial communication on growing-dimensional cubes within this class (when d→∞, both k/d must tend to one, or already equal/exceed one). Near-full order alone gives no protocol.

When both orders are bounded and d≥k_R+k_L+2, there is a sharper failure independent of widths. In a common right mask with two symbols of each bit on each axis, choose k_L+1 opposite-bit alternatives as above, and on a disjoint k_R+1 axes choose different alternatives with the *same* right bit as the target. The full signed face kills all left rows by the first group and all right rows by the second. The target value is one. The choice works for every target at that same right mask, with a possibly different witness database. See [the independent cut audit](../cuts/AUDIT.md) for the underlying four-axis calibration and density of such right masks. The obstruction is on column interactions within cells, even after reading the entire mask. It leaves genuinely higher-order interactions and other queries open.

The replay constructs and contracts the actual packed rows, not only the formal two terms. It checks three interaction budgets, the +1/−1 example, and the common-right lower-bound restriction for every one of nine independent free inputs and every one of nine targets. All asymptotic statements use the proofs.
