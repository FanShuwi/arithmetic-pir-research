# A common endpoint encoding detects download growth on the sparse incidence graph

The quantum argument is a lower bound for a **classical** protocol. It does not give either server additional power. Lee, [ePrint 2026/1959, Lemmas 1–2 and Theorem 3](https://opencryptology.org/2026/1959.pdf), proved that any perfectly correct and private two-server PIR on N binary records with t-bit queries and equally long w-bit answers has t=Omega(N/2^w), with arbitrary answer functions. Its hypotheses compare the actual marginals; different, correlated queries at the two ends are allowed. Below is a finite distribution-sensitive variant of that encoding. It gives a numerical test and constrains the two response functions on a typical true edge, even when nominal answer widths are much larger.

## An observable on the reachable pair of answers

Take an independent uniformly random binary database X. Each endpoint has a deterministic answer F_s(q,X). The left and right queries for target i and seed e have fixed marginal laws mu_0 and mu_1. Write Q_s(i,e) for the actual query. On a particular honest seed define the bipartite graph T_e with edges (a,b) that are attained as the two answers for at least one database. Its edge label is the sign (-1)^X_i, well-defined by zero error for that seed. Write deg_l(a) for the number of possible right answers conditional on the left being a; likewise deg_r(b). Define

    v_e = E_X [deg_l(F_0(Q_0,X)) + deg_r(F_1(Q_1,X))]/2.

Both sides' probabilities in this expectation come from the same database. For differing seeds e with equal queries and equal target, the sign must agree on the attainable graph.

Use Shannon entropy in bits and write K for the entropy of the classical variable (s,q,F_s(q,X)) with a fair role s, q drawn independently of X from its role-specific marginal. Thus

    K = 1 + (H(mu_0)+H(mu_1)+E_q H(F_0(q,X))+E_q H(F_1(q,X)))/2.

The fixed-length uploads t_s and answers w_s give K <= 1+(t_0+t_1+w_0+w_1)/2 on the native binary field. Then

    sum_i E_{true e|i}[1/v_e] <= (2 ln 2) K.                         (1)

For the proof, encode a database x as the single unit vector

    |Psi_x> = sum_{s,q} sqrt(mu_s(q)/2) |s,q,F_s(q,x)>.

The vector has no target index. In particular the basis label at q cannot secretly depend on its future peer. For target i, apply the isometry sending a basis vector |s,q,a> to the superposition of |s,e,a> over seeds with Q_s(i,e)=q, with coefficients sqrt(Pr[e|i]/mu_s(q)). For a fixed s, the seed fibers for distinct q are disjoint and the normalization follows from privacy. Measure e. Its law is the original honest law and is independent of the database. The remaining state is (|0,a>+|1,b>)/sqrt(2) with the answers on that honest edge.

Put the sign on each attainable pair of the left-to-right matrix and zero elsewhere. Use that rectangle and its transpose as the off-diagonal blocks of a real symmetric observable, with zero diagonal blocks. Its outcome Z on the remaining state has conditional mean (-1)^x_i and conditional second moment (deg_l(a)+deg_r(b))/2. These follow by taking the matrix element and the squared norm of its action on the state.

Condition on the measured seed. Put B=(-1)^X_i and m(Z)=E[B|Z,e]. We have 1=E[BZ|e]=E[m(Z)Z|e], so E[m(Z)^2|e]>=1/v_e by Cauchy–Schwarz. For the unbiased bit, the binary entropy inequality 1-h_2((1+y)/2)>=y^2/(2 ln 2) (integrate its second derivative or use Pinsker) implies I(X_i;Z|e)>=1/((2 ln 2)v_e). Averaging here gives the mean **inverse** conditional alphabet. A decoder measurement may instead read the side and answer directly after measuring e. In (1) one may replace the information lower bound 1/((2 ln 2)v_e) for a seed by its maximum with (I(X_i;a|e)+I(X_i;b|e))/2.

Write Q for the single encoded state. Data processing gives I(X_i;Q)>=I(X_i;e,Z). Independence of the bits and the mutual information chain rule give sum_i I(X_i;Q)<=I(X;Q) (strong subadditivity). Each code state is pure, so the right side equals the von Neumann entropy of the average state. Dephasing in the displayed basis gives distribution (s,q,F_s(q,X)) and can only increase entropy. This proves (1) without requiring equal query or answer widths, a uniform endpoint law, a bound on the seed length, or a separate ansatz for each edge.

For binary native linear answers with row spaces U,V at this edge and r=dim(U+V), uniform X makes the two degrees constant, so

    v_e = (2^(r-dim U) + 2^(r-dim V))/2.

If d=max(dim U,dim V)-dim(U intersect V), then v_e<=2^d. In particular Pr_{i uniform,e|i}(d<=k) <= (2 ln 2) K 2^k/N. The same estimate holds with v_e<=2^k for arbitrary nonlinear replies. Thus for any subpolynomial-width reply redesign on v0.1.5, for each fixed delta>0 the honest probability of v_e<=N^(1-delta) is at most N^(-delta+o(1)). The statement does not require that the published replies be retained.

## Comparison on v0.1.5

Write U for one packed or per-digit upload and w for an equal native F_2 download length. Because v_e<=2^w, (1) gives the explicit inequality N <= (2 ln 2) 2^w (1+U+w). With unequal lengths the displayed equal-width conclusion applies to their maximum by padding; (1) itself accounts for both alphabets. Using subpolynomial U in the published growing family gives w>=log_2 N-O(sqrt(log N log log N)) (if w>log_2 N this already holds). This is a consequence on those fixed classical queries, not a logarithmic per-server bound independent of upload for arbitrary APIR. Lee's Theorem 3 supplies the analogous tradeoff directly without the additive w in the parenthesis. If a single arithmetic interface must specialize to F_2, that one field already constrains its wire counts. For fixed native F of size Q>2 one may embed floor(log_2 Q) independent bits per record and request their separate bit functions after decoding the record, replacing the number of independent bits by N floor(log_2 Q), the local alphabet by Q^w and the answer entropy by at most w log_2 Q. One native element in an arbitrarily large field does not count as a single bit.

As an explicit case with the automatic parameter choice, take N=2^511. The bit-length rule in the [public v0.1.5 source](https://github.com/FanShuwi/arithmetic-pir/blob/v0.1.5/Arithmetic_PIR.tex) gives b=512, s=7, p=7,q=11,L=76 and minimal m=3115. The per-digit upload has U=3 binom(3115,6)+4 binom(3115,10)=93453842688651879000096893902 bits. The prior honest endpoint bound gives rho<3/2 because 511<2^10-1. Hence *all* raw counting tables admit width two. Already using 2 ln 2<7/5 in (1) forces w>=415, without any assumption on the server functions. The numeric test computes exact parameters and an implication of the theorem, not the optimum w or the entire graph at that N. At the smaller automatic parameter N=15504, p=2,q=3,m=20,U=400, the same test gives w>=5.

The second part of the replay uses the [eight genuine seed witnesses from the earlier checkpoint](https://github.com/FanShuwi/arithmetic-pir-research/blob/462e6b8c25ba5cb68a48c9c80c4accfe33591123/checkpoints/apir-true-endpoint-round/incidence/exact.log). At m=8,p=2,q=3,L=5,N=56 it reconstructs each original binary and ternary label-bit answer vector over native F_2 and checks every query against the published coset/slot permutation. Each endpoint's 55 physical rows are constructed once and reused on its two incident cycle edges. The check returns both local ranks, the joint rank, whether each site alone contains the target, and v_e. For target 33 the ranks are 25,32,46, neither side alone recovers it, and v_e=(2^21+2^14)/2. The eight witnesses are not the honest sampling distribution; their statistics are reported only for those named edges. The growing-width and true-probability statements follow from (1).

Run python3 -B check.py and compare stdout with exact.log. The only non-standard mathematical inputs are the quantum mutual information inequalities in the proof. No numerical diagonalization or unverified search is used.

## A growth-parameter certificate at 2^1024

For the same actual graph, take N=2^1024, p=11, q=13, L=142, m=8000. The exact public per-digit length U=4[binom(8000,10)+binom(8000,12)] is 569140015946740942961462128779886180800 and U+895 < 2^129. At w<=894 the bound (1) would imply N<2^895 (U+895)<2^1024. Hence each equal-width reply needs at least 895 binary symbols. At these same parameters the old raw-table bound is strictly below 11/10. These checks use exact integer comparisons, including the minimality of m. A separate local script instance.py checks both bounds without constructing this enormous graph.
