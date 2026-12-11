# What a bounded prime-power precision test can detect

Here is a simultaneous two-site test of the idea that the higher integral remainders of two contracted characteristic-p replies must obstruct reuse across partners. We give an explicit repair of those remainders to any **fixed** precision. The correction costs additional answer coordinates. The model used to formulate the obstruction is a local ring test of the symbolic identity; AIS itself asks for fields. This does not construct an all-characteristic PIR or refute a lower bound at unchanged width.

## Frobenius lifting of a two-role decomposition

Fix a prime p and a positive integer t and put D=p^(t−1). Let both banks have local polynomial rows M_sh(q_s) (length N), h=1,...,b_s. For each target and fair-bit tape, suppose the contracted rows have entries
\[
A_j=\sum_h a_{Lh} M_{Lh,j}(q_L),\qquad
B_j=\sum_h a_{Rh} M_{Rh,j}(q_R),\qquad
 A_j+B_j\equiv [i=j]\pmod p .
\]
Here the expressions have integral lifts and the last congruence holds coefficientwise in all the native random wires. The contractions may depend on all the client information, including both queries. The banks depend only on the local query. A correct polynomial protocol over characteristic p on *all* finite extensions has this property after linearizing at the zero database. A correct protocol only on the prime field need not give a formal identity with unbounded native variables. Alternatively one may simulate an honest binary execution entirely by literal fair bits, with Boolean wires arithmetized and treated as discrete inputs: in that case equality at each bit tape suffices. These hypotheses are distinct.

If U=V modulo p in the integral polynomial ring, then U^D=V^D modulo p^t in the same ring. Indeed U=V+p^k W with k≥1 implies U^p=V^p modulo p^(k+1) by the binomial expansion, including p=2,k=1. Apply this t−1 times. For j≠i use U=A_j,V=−B_j. For j=i the polynomial
\[
 H=A_i^D-(-B_i)^D
\]
is 1 modulo p by the Frobenius identity in the residue polynomial ring. Multiply the row with entries A_j^D−(−B_j)^D by the client scalar 1+(1−H)+...+(1−H)^(t−1). This gives the precise unit row modulo p^t, since 1−H is a multiple of p. It holds formally in every random variable, hence on every honest start. The two individual row powers need not vanish on any nontarget.

The physical implementation never powers a data-dependent answer. A site sends sums against local rows whose j-th entries are the products of M_sh,j with exponents α_h, for |α|=D. Keep the same list of exponent vectors at every address of that role, omitting multinomial coefficients divisible by p^t. The client multiplies by the multinomial coefficients, a_s^α, the role signs +1 and −(−1)^D and the scalar above. This realizes the formal powers of the contracted *rows* before summation against the database. All these coefficients can be evaluated by the client from i and the complete seed, including H using column i only. At arbitrary fixed queries each physical reply is linear in the native data. For fixed p,t all circuitry and its generation have polynomial size/time if the source does. Zero-database circuit derivatives can be compiled by ordinary polynomial-size differentiation.

Write K(b) for the number of retained multiindices, interpreted as zero when b=0. The unchanged query lengths and the two new downloads give (u_L,u_R,K(b_L),K(b_R)); a role bit and padding to the maxima implement common interfaces if required. In particular K(b)=b(b+1)/2 when p=t=2. In general,
\[
 K(b)=O_{p,t}\!\left(b^{\,1+(p-1)(t-1)}\right).
\]
Indeed the p-valuation of the coefficient is (Σ_h s_p(α_h)−1)/(p−1), where s_p is digit sum. This follows by counting prime multiples in each factorial. For retained terms the digit sum, hence the number of used rows, is at most 1+(p−1)(t−1). Once the rows are chosen there are O_{p,t}(1) possible exponents. This is a bounded-precision estimate. Growing p or t incurs additional cost.

## Honest queries and scope of a local ring test

In characteristic p on finite fields, taking t=1 preserves the original whole-query marginal. Symbolic congruences on their own do not guarantee privacy for integer lifts of native-random queries in a ring. For a finite commutative ring R with p^t R=0 and R/pR a field, the following version also has honest privacy on R. Draw the original native seeds uniformly in R, and fair bits in their original law. Per role send the lifted query plus p times an **independent uniform ring vector of the same length**. Reduction gives exactly the original sampler in the residue field; conditionally on that residue, the added random vector makes the entire local query uniform on its coset of pR. This proves identical full named marginals across targets. The mod-p identities are unchanged even as polynomials in the added variables, so the preceding proof yields zero error for all fillers and original seeds. In a purely literal-bit graph one may instead keep the old fair-bit queries on rings where their marginal is known directly. No protocol samples a conditioned target or is assumed private after fixing the native masks.

Consequently there is a concrete price for using finitely many p-adic digits as a necessary test. For fixed p,t, any polynomially generated characteristic-p symbolic two-bank solution of width b can pass this entire formal test with polynomial-in-b width and identical upload lengths. This does not relate different residual characteristics at constant cost. It also does not rule out a sharp test comparing b with K(b).

## Exact local cost for binary parity values (a more restricted question)

Suppose a local site has the Boolean column types c∈{0,1}^b, all present, and the client wants the *ordinary bit-valued* parity on every subset S as an individual response row modulo 2^t. In the square Boolean evaluation table use monomials m_T(c)=∏_{h∈T}c_h. The table is unimodular over Z by subset zeta inversion. Expansion of ∏(1−2c_h) shows the ordinary parity is
\[
 \sum_{\varnothing\ne T\subseteq S}(-2)^{|T|-1}m_T.
\]
Another subset inversion in S isolates each scaled monomial. Over Z/(2^t) the row span thus has one cyclic summand of order 2^(t−k+1) per size-k subset, 1≤k≤min(b,t). Exactly Σ_k binom(b,k) shared linear rows are necessary and sufficient even if arbitrary local rows outside this span may be sent: its subspace annihilated by 2 has this dimension over F₂, whereas the 2-annihilated part of a module generated by d vectors over Z/(2^t) has dimension at most d by Smith form. The scaled monomials attain the bound. This auxiliary exact count requires supplying all those *individual* local readouts on the full cube. It gives no lower bound on the number needed if only the sum across two servers must recover a target.

## Replay

Run python3 -B check.py. The checks use native ring masking with a genuine two-coordinate query and an independently reconstructed homogeneous cubic encoding test over the binary residue field. The latter checks both polynomial coefficients along a nontrivial specialization and local multinomial generation. The preceding symbolic proof covers the remaining mask choices and all fixed precisions. No Lean formalization is claimed.
