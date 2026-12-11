# A recursively pooled pair of coprime scales, with a three-axis leaf

Let the leaf have three symbols in [m], m>=2. Each additional level is indexed by all seven-element subsets of [s], s>=14. Use 2t outer levels in t pairs, t>=1. Thus there are N=m^3 binom(s,7)^(2t) records. All weights below are integers. The honest binary and ternary masks are independent, and the same arithmetic answer circuit runs on either server in every finite field.

## One pair of levels

For two seven-sets let j be the size of their intersection and let C(j,d) be the ordinary binomial coefficient. The entries H are computed in the indicated mask field. W is a static integer matrix on the same pair of labels.

| mask prime and level | H | W | target weight |
|---|---|---|---:|
| 2, first | j mod 2 | 2C(j,3)-4C(j,2)+5j-5 | 16 |
| 2, second | C(j,3) mod 2 | j-3 | 4 |
| 3, either | j+C(j,2) mod 3 | C(j,2)-2j+2 | 9 |

The first H is active at 1,3,5,7. Its W is (j-1)(j-3)(j-5)/3. The second H is active at 3,7, since C(j,3) is odd precisely when the two low binary digits of j are one. The ternary H is one precisely at 1,4,7 and zero elsewhere on this range, since it is 1-(j-1)^2 mod 3. Its W is (j-1)(j-4)/2. Consequently on each level a wrong active label has **integer weight zero**. On inactive labels the two local queries coincide; their weights may be nonzero. All quotients in these descriptions are already expanded in the integral binomial basis in the table.

The public features for C(j,d) are the incidences [S subset x] and [S subset z] for |S|=d, since their dot product counts exactly the d-subsets of the intersection. Put V_d=sum_{i=0}^d binom(s,i). Factor H(x,z)=E_x D_z and W(x,z)=C_x T_z. Put each binomial coefficient's signed multiplier on the target side; the label side consists of plain incidences. Use only degrees present in the table. Across all levels use tensor products of the source and weight features. If D_p and B_p denote their respective widths after t pairs, the recurrence starts at (1,1) and multiplies by the following entries on every pair.

| branch | multiplier for D_p | multiplier for B_p |
|---|---:|---:|
| binary | s binom(s,3) | V_3 V_1 |
| ternary | (s+binom(s,2))^2 | V_2^2 |

In particular E_x D_z is now a zero/one gate for the whole outer word. The product W(x,z)=C_x T_z, interpreted over the integers, is zero at every wrong outer label for which this gate is one. Its diagonal value is 64^t in the binary branch and 81^t in the ternary branch. This is how a weight bank is shared over many outer labels. The server accumulates contributions directly in rows indexed by weight features, without sending one row per outer label. It can scan all labels in local computation.

## Binary leaf, including its physical bucket packing

The three-axis histogram and the eight cut masks are those in the preceding checkpoint, [cuts](../../apir-joint-edge-upper/cuts/RESULT.md). On the three-axis word y the vector w_y contains a tag bit one followed by the three tables 1+e_(y_i) over F_2. Its span V has dimension 3m-2: differences in each axis generate its even-weight subspace and one vector adds the tag. Use a fixed basis of V. The right server receives D_2 independent vectors uniform on V in that basis; the left receives their translation by E_x tensor w_y for target (x,y). For each outer label z, contracting its source features D_z with this table yields a single tagged state on each server. Their difference is H(x,z)w_y. The client computes the states of the target block from its seed.

At each label, the server runs the three-axis child on its local state. It deposits its whole packet in bank tag 0 or 1, accumulating the packets between labels with weights T_z. Each of the B_2 weight rows therefore has two banks of 4m actual coordinates. Children use their own query-dependent order within the 4m slots. The client contracts by C_x and differences the two servers separately in the two banks. If H=0, the child states and physical slot orders coincide, hence all differences vanish. If H=1 at a wrong outer label, W=0. Only the true block remains and its tags differ. The client now has its two complete original child packets, separately, each with the known sign and the common scale 64^t. Applying the cut in their actual slot orders returns 64^t times the requested native datum. This also explains why using the same pair of child queries at all outer labels would not justify the cancellation proof.

## Ternary leaf, using the same physical addresses

For leaf words y,v let J count their matching symbols. The extra ternary gate is H_*(y,v)=J-1 mod 3; it is allowed to equal two. Use one constant and the three one-hot symbol tables, giving 1+3m source features. The extra integer weight is W_*(y,v)=2C(J,2)-J. It uses the three singleton and three pair-of-axis symbol tables, giving 3m+3m^2 weight features. If J=0 or 2, the weight vanishes. If J=1, the gate vanishes. If J=3, the gate is two and the weight is three. Tensor these features with the outer ones. On every wrong column either the total gate is zero in F_3 or the total weight is zero over the integers. At the target both are nonzero and the weight is 3*81^t.

Write E_i and D_j for the resulting target and label source vectors. The right mask is q and the left raw mask is q+epsilon E_i for one sign epsilon common to the entire table. At each physical record j a server obtains its color q D_j mod 3. For each weight feature it returns the weighted sums in colors 0 and 1. On contracting the two replies by the target weight coefficients, the client forms their differences at these two colors. It infers the difference at color 2 by subtracting both from zero, since the sum over all colors is the same weighted database at either endpoint. Select the right target color. Every wrong column cancels or has weight zero; the target has shifted by 2epsilon so its right color retains positive coefficient 3*81^t. This argument applies to every q and to both orientations.

For the exact ternary sampler let h=(1+3m)D_3 and take L=ceil(log_2(3^h)) independent fair bits. A slot s represents the base-three state s mod 3^h. Each state has one or two slots. For the three states of the line in direction E_i, list their slot groups in increasing state order with a fixed order inside each group. Rotate these slots cyclically by the largest group length. This changes state on every slot, since the distance and its complementary distance are both at least the maximum group size. For each target the rule is a permutation of all complete slots and so both endpoints receive exactly uniform L-bit strings. At most three large integers representing states are needed in the computation. The direction is nonzero by the target color change. Applying the binary and ternary target permutations independently on a single concatenated tape gives exact privacy for each **whole** query, including all outer levels, all child features and both branches.

## Accounting and growth

With every transmitted bit occupying a native field coordinate, the four actual lengths are U,U,A,A where

    U = (3m-2) D_2 + ceil(log_2(3^((1+3m)D_3)))
    A = 8m B_2 + 2(3m+3m^2) B_3.

Both servers use the same algorithm without a separate role coordinate. Fixed-length fair coins for one right query suffice to construct the left one. The two decoded multiples have coprime scales 64^t and 3*81^t. Their integer Bezout combination is the datum for every native field using one circuit. In characteristic two the ternary multiplier is odd and in characteristic three the binary multiplier is a unit. Extension fields use the same operations. The client can precompute all Bezout coefficients from public parameters. No operation divides a datum or tests its native characteristic.

All source and weight products are generated by iterating over subsets of size at most three in each outer seven-set factor. The lengths displayed above are polynomial in N uniformly for s>=14, since each per-pair multiplier is bounded by a fixed power of binom(s,7)^2 on this range. Building each bank by scanning all records and features therefore has polynomial cost. The uniform generator can index the seven-subsets, generate binomial features and compute the tagged mask basis by binary Gaussian elimination in polynomial bit time. Slot arithmetic and the scaled integers have polynomial bit length (the public scales need O(t) bits). The bit-valued parts of the circuits, including ternary state decoding, use ordinary Boolean circuits, e.g. AND and NOT compile to field multiplication and 1-x on bit wires. Native records enter only linear weighted sums, followed by the client's integral decoding. This establishes uniform polynomial generation and evaluation on the stated families and under zero padding.

For fixed m and s growing, log N=14t log s+O(t). Each of the four message logs is 4t log s+O(t), hence the total is N^(2/7+o(1)). This also holds with depth tending to infinity, for example along s=t+14. For arbitrary database lengths, pad to the next member of that sequence: successive log lengths have ratio tending to one. The comparison with independently reserving a child bank at every outer label is strict asymptotically: that would take Theta(binom(s,7)^(2t)) child banks at fixed m. The exponent 2/7 also beats the standalone three-axis packet with reoptimized m. The existing all-field logarithmic upper bound O((log log N)^2 log log log N) is much smaller. Neither of these polynomial-rate comparisons improves it.

## Exact replay

Run python3 -B check.py. The first check works over the integers for all eight possible intersection sizes and all four suffix match counts. In two nonconstant physical queries with s=14, m=2, t=1, it constructs the original packed binary slots, finds actual complete fair ternary slots on their target lines with opposite orientations, and contracts raw masks against public feature rows. For each seed it checks a representative of every pair of intersection sizes and all eight suffix words (512 pairs of integer column coefficients). It also sums the actual sparse database into shared physical rows at both servers and runs the stated decoder, including the omitted ternary color. The two decoded integers for target value 7 are 448 and 1701, with 19*448-5*1701=7. This exercise tests sign, row packing and orientation. The all-seed and all-depth conclusions use the algebraic proof. At this finite parameter the four widths are 142704,142704,517296,517296 on 94228992 records. The reoptimized single three-axis packet pads to alphabet 456 and totals 6384 elements, much less than the hybrid's 1320000 at this size.
