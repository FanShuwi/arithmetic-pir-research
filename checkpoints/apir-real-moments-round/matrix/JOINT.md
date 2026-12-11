# Joint cancellation in a projected dyadic matrix query

The starting point is the signed row difference in `checkpoints/apir-pair-round/lift/LIFT.md` at 0117d4706def9911d305b3ef94e135bd7d6a5073. Its rank argument assumed each selected gate killed every moving off-target individually. Here two results permit cancellation between the physical rows themselves. One keeps arbitrarily deep address tables. The other keeps unrestricted whole-edge choice of the decoding coefficients. The two sets of hypotheses are different.

## Deep tables with coefficients determined by the target projection

Fix a first target and restrict the physical database to its row. Let the K column labels be independent. Write R=Z/2^h, d for the fixed first-target direction including the tag, and let the full projected column queries be Qc_w and (Q+d b_j^T)c_w, with Q any matrix over R. Put B_jw=b_j^T c_w and normalize B_jj=1 in R. A physical database-linear reply can include any of g rows whose coefficient in column w is H_lw(Qc_w). These tables may differ freely with l and w. We test a readout formed by contracting the **differences of the two copies of these physical rows**. Explicitly, its coefficient at column w is

    sum_l a_jl [ H_lw(Qc_w + B_jw d) − H_lw(Qc_w) ].

The coefficients may depend on the full first and second targets and on Qc_j, equivalently also the target's other projected endpoint. More generally it suffices that they admit a common fixed value on the slices used below. For every off-target w with B_jw odd, suppose all pairs Qc_j=0, Qc_w=t d for t in R are attained. This holds if c_j,c_w are distinct mod 2 and nonzero mod 2: they are independent over F2, some 2-by-2 minor is a unit over R, and each row of Q can therefore realize both requested dot products. Independence is needed only for the off-target pairs having odd B.

Suppose the contracted differences are zero in every off-target column on every seed. At fixed Qc_j=0 choose the common coefficients a_jl and put

    F_jw(t) = sum_l a_jl H_lw(td),
    G_jw = F_jw(1) − F_jw(0).

For each odd off-target pair, varying t on the stated slice gives F_jw(t+B_jw)=F_jw(t) for every t. The translation by B_jw generates the full cyclic ring additively, so G_jw=0. On the target, G_jj is exactly its scale at the chosen target projection. Furthermore G factors as the matrix (a_jl) times the fixed matrix (H_lw(d)−H_lw(0)). Over F2, the Hadamard product of G with B mod 2 is diagonal, with rank the number of surviving targets. Its rank is at most ug for vectors b_j,c_w of length u. Hence K≤ug for a binary unit readout, even when each old physical row contributes errors which vanish only in the final contraction. High tag bits, arbitrary functions of the full projected column query, and different tables in different physical columns all belong to this result.

For independent dyadic branches with the same form and **integer** all-seed readout, let coefficients in every branch depend jointly on all target projections. Fix all those target projections to zero. Fix j,w with B_jw odd in one branch. Except for this branch's Q, hold all other branch matrices fixed. All off-target errors cancel in the total, so within this branch F_jw(t+B_jw)−F_jw(t) is independent of t. Summing on its finite cycle gives zero, and an integer constant with zero cycle sum is zero. Thus every branch's G vanishes on its own odd off-targets, even though the original assumption permitted cancellation across branches as well. The total diagonal scale is the sum of the branch diagonals. If all K total scales are odd, K≤sum_nu u_nu g_nu, covering arbitrary integral unit decoding of this form. A common finite catalog of full-matrix-dependent coefficient rules does not automatically satisfy the slice hypothesis. In particular this argument does not treat unrestricted full-edge coefficients, correlations between branch matrices, unmatched left/right contractions, even scales or an arbitrary field-specific combination of several branches.

## Whole-edge choice at full depth with sufficiently independent column projections

For one branch keep the exact same signed difference but work directly over F2. Allow the client to choose among up to H different contraction vectors after inspecting the entire matrix edge, on the slice Qc_j=0. In particular H can be 2^g for unrestricted binary coefficients. Let m=2^h. Restrict to the genuine rank-one roots Q=d q^T with q uniform subject to q^T c_j=0. For a fixed j choose a successful coefficient vector used on an event E of probability at least 1/H (fix any valid choice on each root). Its target coefficient G_jj is one. For an odd off-target w with G_jw nonzero there exists t_w for which F_jw(t_w+B_jw) differs from F_jw(t_w); otherwise odd cyclicity gives G_jw=0. Thus q^T c_w cannot equal t_w on E. Call these exceptional columns S_j.

When every triple c_j,c_w,c_v of distinct column vectors is independent modulo two, the residues q^T c_w for distinct w are pairwise independent and uniform conditional on q^T c_j=0. More precisely independence of an appropriate minor modulo two gives surjectivity over R, hence a uniform pushforward. Write e=|S_j| and count the occurrences q^T c_w=t_w for w in S_j. The count has mean e/m and variance e(m−1)/m², and it vanishes on E. Cauchy–Schwarz on its nonzero support gives probability of zero at most (m−1)/(m−1+e). Therefore e≤(m−1)(H−1).

The matrix (B mod 2) circ G still has rank at most ug and has unit diagonal. Give an undirected graph on labels an edge whenever either directed off-diagonal entry is nonzero. Its average degree is at most 2e_max. A random vertex ordering, retaining local minima, gives an independent set of size at least K/(1+2e_max) by Jensen's inequality. Restriction of the matrix to that principal set has full rank, giving

    K ≤ ug [1 + 2(m−1)(H−1)].

This excludes all four budgets m,H,u,g≤2^{O(a²)} for an axis K=2^{Theta(n)} even if the catalog choice used all matrix entries and the replies see all h binary digits. Triple independence is a property to verify on a proposed family, not automatic for every archive branch. It holds, for example, for pairwise distinct parity column vectors with a common coordinate one.

There is also a statement with no catalog-size restriction under a stronger concrete condition on the actual columns. Without any global independence hypothesis, the rank r of the exceptional parity vectors modulo the span of c_j is at most ln(H)/[-ln(1−1/m)] provided c_j is nonzero modulo 2. Indeed select r of the exceptional columns independent modulo c_j. Their r residues are jointly uniform, so E has probability at most (1−1/m)^r. Thus if **every** set of k off-target column vectors is independent together with c_j modulo 2, for an integer k>m ln H, then e<k. The same principal-rank proof yields K≤ug(2k−1). In particular choose k=floor(mg ln 2)+1 and H=2^g to allow every possible full-edge binary coefficient choice. This strong independence condition can require a large u and must be checked rather than assumed. When many columns have small joint rank this last conclusion need not apply.

## Unrestricted whole-edge coefficients at bounded projection precision

Fix the one honest left endpoint Q=0 in every dyadic branch. Fix the first target and restrict the database to its row. Left rows now form a common matrix of width W_L; for different j the client may combine them with arbitrary coefficients. In each physical right row l, allow column w to depend on a tuple of residues

    <b_j,c_lsw> mod 2^{h_ls},     1≤s≤s_l,

through **any** column-specific finite table; the same u-vector b_j is used within the tuple. Signed roles can differ. Different right rows or separate branches may use different feature vectors b_j and dimensions u_l. Known fixed initial offsets and multiples of the projected direction are absorbed into the tables. These are conditions on the restricted genuine bank, at the one root, not a description of arbitrary rank-one matrix-query answer functions which inspect the entire Q separately in every column.

Put D_l=sum_s(2^{h_ls}−1) and T_l=binom(u_l+D_l,D_l). If decoding over F2 recovers all targets on every seed, then

    K ≤ W_L + sum_l T_l.

This even permits nonlinear postprocessing of linear native replies: recovery of a unit on every binary database from a fixed edge implies the unit belongs to that edge's linear row span by kernel orthogonality. Choose any successful linear readout separately on each edge.

For the rank bound choose nonnegative lifts of b and c. The functions x↦binom(x,k) mod 2, 0≤k<2^h, span all functions on the residues: the evaluation matrix on 0,...,2^h−1 is unit lower triangular and (1+T)^{2^h}=1+T^{2^h} in characteristic two gives periodicity at degrees below 2^h. In the truncated series for (1+T)^{<b,c>}, expand factor i as

    (1+T)^{b_i c_i} = sum_e binom(b_i,e) ((1+T)^{c_i}−1)^e.

The coefficient of T^k is in the span of features product_i binom(b_i,e_i) with sum_i e_i≤k. Products of features of total formal degrees k and k' have degree at most k+k' in the same basis: digitwise modulo two, binom(b_i,e_i) is the indicator that every set bit of e_i is set in b_i, and an intersection replaces two indices by their bitwise OR, at most their sum. Thus an arbitrary table of the tuple has all columns in at most T_l common target-side features (stars and bars). Multiplication by arbitrary j-dependent client coefficients cannot increase a row's matrix rank. Add the left contribution and sum ranks. If b_j itself is Boolean on each component the sharper T_l=sum_{a≤min(u_l,D_l)} binom(u_l,a) applies.

In particular for a K=2^{Theta(n)} axis, a=Theta(log n), widths and all u_l at most 2^{O(a²)}, a working construction of this form needs max_l D_l=Omega(n/a²). Indeed T_l≤(u_l+1)^{D_l} by encoding a multiset of size at most D_l as a padded string. A bounded number of jointly used h-bit residues therefore requires h≥log_2 n−O(log a). This conclusion counts interaction in the residue of a **single physical row**, allows cancellations among all rows and both roles, and permits coefficients chosen from the full matrix edge. Full-depth residue access with arbitrary full-edge coefficients remains open.

## Valuation cost for one exact integer gate

In the original individually clean, m=2^h normalized gate, let B be the matrix of ordinary integer lifts of the dot products, and let G have a factorization into g integer features. For every w≠j, m divides B_jw or G_jw=0. For a set of J labels whose nonzero target scales have 2-adic valuation at most v, take d=floor(v/h)+1. The integral matrix A=B^{circ d} circ G on these rows and columns has off-diagonals divisible by 2^{hd}. Each diagonal has valuation at most v. Divide row j by the power of two in its diagonal. This leaves integral entries and gives an identity modulo 2, proving rank_Q A=J. On the other hand the ordinary multinomial expansion gives rank_Q A≤g binom(u+d−1,d). Thus J≤g binom(u+d−1,d), even for pure powers of two on the target, with no assumption that any diagonal is odd. The same proof with h=1 applies to the G extracted in the single-branch theorem above. Long scales are permitted by polynomial-time arithmetic, so a valuation cost alone does not exclude the separate characteristic-two fallback.

The replay in check.py validates the finite-difference collapse with dirty rows, the integer-versus-binary distinction for separated branches, the precision expansion including products of residues, and an even-scale valuation example. The general bounds above are proved algebraically.
