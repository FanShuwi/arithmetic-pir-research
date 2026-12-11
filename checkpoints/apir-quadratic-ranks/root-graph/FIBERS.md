# One honest query already tests a general database-linear bank

Fix a right query on the one-step graph, for example the identity, and its honest left partner for each requested x. The following test also applies to any query scheme admitting such a shared right query. Select one honest seed per x. Write the right coefficient vector on database column z as r_z in F^u and the full left coefficient vector at that edge as b_z(x) in F^v. No restriction is placed on how these coefficients depend on the full query. The two replies are assumed linear in the native records; query-dependent constants can be subtracted. The decoder can be an arbitrary function of the seed and the two replies.

Every-seed correctness implies e_x belongs to the stacked row space on the chosen edge. Otherwise a database in the common kernel has a nonzero x coordinate, indistinguishable from zero. Let alpha_x,beta_x be coefficients of such a row representation. Form a single matrix
$$
 M_{xz}=\langle\alpha_x,r_z\rangle+\langle\beta_x,b_z(z)\rangle .
$$
It has rank at most u+v and unit diagonal. At x different from z it vanishes whenever b_z(x)=b_z(z). Thus it suffices that for each z there be a Boolean polynomial p_z with p_z(z)=1 whose one-set is *contained in* this equality set. Its exact equality indicator need not be a low-degree function. On the support of column z of M the predicate p_z restricts to the point indicator at z. This use of the complete left coefficient vector tests all its readings simultaneously. An individual scalar from that vector would not suffice.

If deg p_z is at most D, a good affine flat of dimension D+1 containing z with the full column nonzero there is impossible by Boolean parity. The anchored-flat lemma in ../rank/FLATS.md applies directly. For D=2 it gives N<=32(u+v)^8 on the full cube. Generally, writing w=u+v and N=2^n, a sufficient condition for the forbidden flat is
$$
 N>2^{D+2^D} w^{(D+2)2^{D-1}}qquad(D\ge1).
$$
Indeed if at direction dimension k there are g_k good cosets and g_k >= 2 w^{2^k}, the density s_k=2^k g_k/N obeys s_{k+1} >= s_k^2/(2w^{2^k}) by the graph calculation. Inductively s_k >= 2^{-(2^k-1)} w^{-k2^{k-1}}, as long as the required thresholds hold. The displayed sufficient condition implies them at every step k<=D. A final graph edge suffices at k=D. Directions in this proof are only witnesses of linear-algebraic impossibility.

For a concrete genuinely matrix-valued family take the two-dimensional signed permutation representation in the preceding checkpoint. On the chosen right identity slice its left matrix on column z is J^{t_z dot x} D_0^{s_z dot x}, with two publicly specified binary masks s_z,t_z and fixed matrices J,D_0. Even if every row of the left bank is an arbitrary function of this matrix and z, the entire column vector freezes whenever the two bits agree with their values at z. The product of these two affine agreement bits gives p_z of degree two. The right bank can be any database-linear measurement at the fixed query. This rules out subpolynomial reply width for that growing class of whole-matrix encoders in any native field. Several matrices per column with k underlying linear agreement tests give degree at most k. A single matrix read can evade the argument if its column vector uses richer dependence on x. For a proposed basis one can thus inspect a complete coefficient vector on this slice *before* searching many random seeds. Passing this one-slice test alone never proves correctness at other seeds.

A next concrete feasibility target on the unprojected group is to seek small public row spaces U_g,V_h with e_x in U_g+V_{g s_x} on every edge. Permit the column action to see a growing number of independent mask coordinates (e.g. a representation with k binary shift and k binary sign coordinates). A design claimed to have log width O((log n)^2 loglog n) cannot have the above fixed-slice agreement predicates of degree below log_2 n-O(loglog n) for every column. On promising candidates a positive integer certificate would require actual row coefficients and primitive target normalization on all seeds. This condition leaves open existence of such a design.

No restriction on nonlinear-in-database answers follows from the frozen-column argument. See RESULT.md in this directory for the weaker whole-graph counting statements without database linearity.

## Order-four characters as a second whole-address trial

A full-root one-dimensional character can have order four, allowing a fourth root of unity over an odd-characteristic extension field. Its left input on the same slice is
  $$
  \chi_z(s_x)=i^{\sum_j t_{z,j}x_j}(-1)^{q_z(x)} .
  $$
  To see this, expand $s_x$ into the ordered product of $s_{e_j}^{x_j}$ and a central correction $\sum_{j<k}x_jx_k E_{jk}$. Each generator has order dividing four and each central unit dividing two. In the exponent of $i$, the low bit is linear in $x$ and the high bit has degree at most two, since the carry of a sum of bits is a sum of pairwise products. Requiring the two bits to match at $z$ therefore takes a predicate of degree at most three. Thus switching from ordinary signs to arbitrary single quaternary characters, including a two-coordinate native realization of the extension field, cannot give subpolynomial width on the full raw cube through these banks. A native realization with linear data encoding can apply the same predicate directly to its full coordinate vector.

The companion signature_check.py verifies the concrete low-degree predicates on small complete cubes.
