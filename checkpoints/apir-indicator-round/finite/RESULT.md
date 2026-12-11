# Honest endpoint indicators and the selected-color obstruction

## Exact four-index-bit replay

The reference is the actual one-step polynomial and basis in `/workspace/apir-char3-round/independent/row_check.py`. Table cells in little-endian base 3 are the empty-set cell followed by the two singleton cells for each of four bit positions. For address q, record z and target i, read the five table values belonging to z, let λ be the agreement mask of i,z, and evaluate the archived native lowering G(λ,y) in F3. This is the signed design value H_q(i,z). It equals the contraction of the original per-mask coefficient reply by Boolean Möbius inversion. All 3^9=19,683 addresses occur at both endpoints of the finite-fair-bit sampler. The fair slots need not give addresses equal multiplicities.

FLINT integer elimination gives full rational rank 16 for [H=0] on 5,184 addresses and for [H=1] on 4,860; both are full on 4,320. The stack is full on 7,092. Joint rank counts, and a representative little-endian address for each count, are in ranks.json. All 629,856 address/target/direction combinations passed the indicator unit-difference condition (encompassing the actual seed edges). At q=1 the determinants of the two indicators are 81 and −1215; both ranks therefore remain full in characteristic two. In particular an arbitrary encoding from which a server must locally compute either complete family cannot beat 16 binary symbols on this address when the database is binary.

## Allowing only the target-specific scalar recolorings that are actually used

Work over native F2, required for an all-field protocol. For fixed site q let U be the space of database-linear forms that can be recovered from that site's message alone. This definition allows nonlinear encodings of the message. Its maximum width in bits is at least dim U by counting the combined evaluations of independent forms. The model considered here uses each endpoint's locally recoverable linear form with coefficient a scalar function of H_q(i,z) for the associated target row; this function can depend on the whole edge. It subtracts the two forms to recover the target. The restriction does not include an arbitrary joint decoder that need not realize these forms separately.

For target i put c=H_q(i,i), D_i(z)=1[H_q(i,z)=c]. For each d≠c attained on its q row, suppose q is incident to the orbit neighbor on which the target has color d. This holds simultaneously whenever q is a double-slot vertex. Color d occurs at an unchanged off-target pair, so the two endpoint maps on this edge agree at d; the target unit difference therefore forces f_q(c)≠f_q(d). Distinguishing c from each of up to two other attained colors implies D_i belongs to U+span(1). In the two-color palette this follows from a single distinction. In the three-color case the space of color functions modulo constants over F2 has dimension two; its three nonzero classes are the three singleton indicators. If neither selected class is the c class, the two classes are different and span the whole quotient. The singleton palette gives a constant. For asymmetric endpoints take U to be the sum of the two role spaces at q. This gives
[
 maxoperatorname{width} geoperatorname{rank}_2([D_i]_{
m eligible};{f1})-1
]
for identical untagged responses; for distinct responses the *sum* of their widths obeys this bound.

In a three-address orbit with multiplicities m0,m1,m2 in {1,2}, the count of directed slot pairs between labels 0 and 1 in either direction equals m0+m1−m2: each vertex has total in- plus out-load twice its multiplicity, and there are no loops. In particular a double-slot vertex is incident to both neighbors. This also characterizes single-slot eligibility exactly. Using that test for every attained color other than the target, the lower bound is at least 15 on 3,643 actual addresses, including q=1. The full histogram is in selected.log.

## Growing family using the same lowering, and what it does not settle

Use exactly the four-block archived lowering but allow each of its four macroblocks to contain b≥1 record bits. Write L=2^b, M=L^4, so each block has L possible strings and M independent database entries. Use its legal address q=1: the single empty-label cell is 1; every other cell is 0. The singletons of the four-block example are now four disjoint macroblocks. No adjustment to the F9 row stencil, coefficient choice, or bit sampler is made. The two answers have 1+4L+6L² entries before any compression of the original trit-valued design. This unbounded instance is a legitimate four-block version of the genuine lowering; it does not include the growing number of macroblock refinements that gives the asymptotic quadratic-log ternary protocol.

On this honest address the colors by little-endian *matching mask* λ=0,…,15 are
[
0,2,2,0,2,2,2,1,2,2,2,1,0,1,1,1 .
]
In particular the three color fibers have sizes 4,5,7 on the binary mask set. Möbius expansion of their indicators on these four match indicators gives top coefficients +3,−3,0, respectively. Write c_S for all coefficients of one such indicator. Its matrix is exactly
[
 K=sum_{Ssubseteq[4]}c_Sigotimes_{j=1}^4
 egin{cases}I_L&jin S,\\J_L&j\notin S,end{cases}
]
with J_L the all-ones matrix. The tensor factors commute. In F2, J_L²=LJ_L=0, hence K²=(c_[4] mod 2) I_M. The first two indicators have full rank M in F2 and therefore over Q. All rows have target color 1, and all three colors occur off-target. The address has two slots since its nine-trit generalization has T=1+4L odd and 3^T+1=4 mod 8 when T is odd, which cannot be a power of two for T≥9. Thus D=1[H=1] is full, and even edge-dependent scalar recolorings as above cost ≥M−1. No arbitrary low-degree ternary function was substituted for the design value.

## A target test for the complete growing schedule

Let each actual table u be filled by a constant y_u independently of its string address. The resulting q is honest for every choice of these constants. Then H_q(i,z)=F(λ,y) depends only on i xor z. Consequently D_q(i,z)=d(i xor z) for d(w)=1[F(1−w,y)=F(1,y)]. For a full binary index cube with 2^n independent records, over native F2 one has
[
 D_q^2 = left(\sum_w d(w)\bmod2\right) I.
]
Translations in the binary cube commute and square to the identity. Thus an odd target-color fiber, together with two incident directions, suffices for an N−1 selected-color lower bound. The count uses all Boolean *agreement masks* and the actual compiled design. For the 243 distinct constant tables of the four-bit check, 90 give an odd target-color fiber and complete palette; 60 of them are double-slot vertices. For the full macroblock/refinement sequence it remains to establish a corresponding address or a weaker rank witness. A search over arbitrary ternary functions is not a substitute. In particular none of these bounds applies to the minimum rank of all possible two-endpoint representations.

## Replay

    /workspace/pir-dec03/rank-tools-v11/bin/python -B /workspace/apir-indicator-round/finite/audit.py
    python3 -B /workspace/apir-indicator-round/finite/selected.py

The first command needs python-flint and NumPy; the second only NumPy. Both import the original local finite lowering evaluator.
