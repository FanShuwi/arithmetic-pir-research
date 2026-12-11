# Integral probes from actual constant tables

Take the archived design on a complete n-bit index cube. Let y consist of one *trit per distinct table*; all its cells take that same trit. Every such physical query occurs on the first server: the archived uniform slots mod 3^T project onto every entire table vector. The second server has exactly the same distribution. On this query put f_{y,t}(λ)=1[H(λ,y)=t] over the integers. Then M_{y,t}(i,z)=f_{y,t}(1⊕i⊕z), an XOR convolution up to a permutation. Its rational rank is exactly the number s of its nonzero Walsh coefficients: Walsh characters diagonalize translation over Q.

## An exact equivalence for address-independent client spaces

For arbitrary (possibly nonconstant) actual table query q, column z reads one trit per table, forming y(z). Its column in M_{q,t} is the translate by 1⊕z of f_{y(z),t}. Conversely, for every possible local tuple y, the legitimate globally constant query realizes all translates simultaneously. Thus the common Q-linear span of *all columns over all addresses* has dimension exactly
[
 ig|igcup_y operatorname{supp}(widehat f_{y,t})ig|.
]
Indeed the linear span of the translations of one function is the direct sum of the Walsh eigenspaces on its support, by Walsh inversion. This is exactly the minimum width of a Q-linear scheme with one address-independent matrix of client reconstruction rows for this specific indicator. It is distinct from the maximum individual rank and can be larger.

If a common effective frequency superset S of size R=2^{O(a²)} is proved, there is no factor of 2 in the *native* decoding denominator. One can precompute a basis of the integral saturated lattice V∩Z^N, V=span_Q{χ:χ∈S}, by an integer kernel/Smith computation on the rows of the complementary characters. For each address q and column z the client and server can compute the indicator bits by Boolean arithmetic from q and the public polynomial (or table definition); the server computes the coordinates of the integer column in this basis using integer arithmetic on known data. It sends the R integer-weighted linear combinations of the native database entries. The client uses row i of the integer basis. Alternatively, compute column HNF directly from the actual integer indicator matrix over all pairs, which only costs polynomial time in N on honest-query bits and compresses to the individual rank. Deterministic polynomial-bit HNF algorithms give poly(N) bit lengths and bit-operation time for 0/±1 matrices; if using a fixed rational basis and independent rows without lattice saturation, their denominators need not be native units. The criteria are sufficient conditional on the respective rank bound.

## A degree witness for high rank even at constant-table queries

If f:{0,1}^n→{0,1} has ternary degree ≤d, let P be an integer multilinear lift of the degree-d representation. Let s>0 be the number of nonzero Walsh coefficients of f. For every k≥1,
[
  deg_{\mathbf Q}f>(2k-1)d \quad\Longrightarrow\quad
       3^k \le 2^{\lceil\log_2 s\rceil}.
]
To see the divisibility, let B_k(X)=sum_{j=k}^{2k−1} binom(2k−1,j) X^j(1−X)^{2k−1−j}. This is a multiple of X^k, and 1−B_k(X) is a multiple of (1−X)^k. Thus its composition with P represents f modulo 3^k pointwise. Its ordinary degree is ≤(2k−1)d, including after Boolean reduction. For any Walsh coefficient at a frequency of greater size, 2^n times that coefficient is divisible by 3^k. Independently, for a particular nonzero coefficient at χ, choose b=ceil(log₂ s) random independent rows over F2 (uniform rows, not conditioned on rank). With positive probability the corresponding linear hash separates χ from the other s−1 frequencies, by the union bound. Evaluating the Walsh character projection on the span of the hash rows isolates the coefficient. Its denominator divides 2^b and its magnitude is at most one. Combining these facts proves the inequality. In particular proving a single nonvanishing top mixed difference of order t on a genuine table state implies log s=Ω(t/d)−O(1). For indicators from the archived final design d≤2 max |A| by 1−(H−t)^2 over F3. A witness of order ω(a³) suffices to exclude the full indicator interface at the desired scale. This result does not assert such an archived asymptotic witness.

## Honest exact test and a row-adaptive obstruction

The replay imports the archived one-step F9 auxiliary arithmetic from apir-char3-round/independent/row_check.py. It covers all 243 physically realizable queries in which each of the five tables is constant. In 72 cases both integer indicator matrices at levels 0 and 1 have rational rank 16. For the query constants (0,0,2,0,2) the table is exactly H=1−|λ| mod 3 on all 16 Boolean masks. The two complete integer Walsh spectra are recorded in actual.log. These are ranks of the finite compiled four-position local construction; the asymptotic compiler's fixed dispatch for small N need not select it.

Suppose a genuine query of a growing family realizes on an m-bit matched subcube
[
 H_q(i,z)=b+\sum_j a_j [i_j=z_j]\pmod3,qquad a_j\ne0.
]
Even allowing every row i to apply its own nonconstant rational-valued function ψ_i on the trit, the real/rational rank is ≥2^{m-1}−1. In fact put C_{iz}=ω^{Σa_j[i_j=z_j]} with ω a complex primitive third root. It is a Kronecker product of matrices with diagonal ω^{a_j} and other entries 1, all nonsingular. For the antipodal permutation matrix R one has C=ω^{Σa_j}R conj(C). Expand the function including shift b in the character basis as c_i+v_iω^s+conj(v_i)ω^{-s}, v_i≠0. After subtracting a matrix of rank at most one the result is
[
  (D_{\bar v}+\omega^{\sum a_j}D_v R)\overline C .
]
The first factor splits into disjoint two-by-two antipodal blocks. Every block has nonzero diagonal entries, hence rank at least one. If only a proportion η of the rows are nonconstant the bound becomes η2^{m-1}−1. This covers arbitrary separate row-level choices of ternary encoding when required to be nonconstant. It does not bound arbitrary paired replies relying on other features. A witness with m=ω(a²) on the actual full family would be decisive. The finite example above realizes m=4. Repeated independent copies of it are not a verification of the displayed premise for the full archive.

Reproduce with python3 -B actual.py in this directory.
