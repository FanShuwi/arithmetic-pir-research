# A tighter native-characteristic terminal pass

Let the database have at most \(2^n\) entries and put \(a=\lceil\log_2(n+2)\rceil\). For any polynomial-time computable \(2\le P\le a\), the native branches for all primes \(p\le P\) can use one arithmetic circuit with the following logarithms of communication lengths, in order of the two uploads and two downloads:
\[
 O(P^3a^2),\quad O(P^3a^2),\quad
 O\!\left(\frac{Pa^2}{\log(2P)}\right),\quad
 O\!\left(\frac{Pa^2}{\log(2P)}\right).
\]
This improves the two download estimates in the independent native-characteristic audit. The leading upload estimate and the resulting total-communication window are unchanged by this pass.

Use the prior native compiler up to its singleton cutoff. Each monomial has the form \(\lambda_A\prod_{j=1}^D y_{u_j}\), where \(t=|A|\le Kpa\), and \(D\le D_* = O(pn/b_0+p^2a^2)\) with \(b_0=\Theta(P^2a^2)\). Its identity gives the unit target as a constant difference under the simultaneous native table translation. Drop terms with \(D=0\), which contribute zero difference.

Choose a disjoint core and tail of \(A\). The core has \((p-1)m\) positions, \(m=\lfloor t/(p-1)\rfloor\). Keep the remaining \(t\bmod(p-1)\) positions as one *external* factor \(\lambda_{\rm tail}\). On the core, use groups of precisely \(p-1\) positions and \(E=\mathbb F_{p^m}\). At any real equality pattern define
\[
 \alpha=\sum_B e_{g(B)}(1-\lambda_B),\quad
 \zeta_j=\sum_B e_{g(B)}(y_{u_j}-y_{u_j\cup B}),\quad Q=p^m-1 .
\]
Group sums range from 0 to \(p-1\). Thus \(\alpha^Q=1-\lambda_{\rm core}\). Translation shifts \(\zeta_j\) by \(\alpha\lambda_{u_j}\). Whenever \(Q\ge D\) one may use simply \(P(Z)=\prod_j Z_j\). Add the invariant
\[
 \lambda_{\rm tail}\alpha^{Q-D}\prod_j(\alpha y_{u_j}-\zeta_j).
\]
After expanding, its term with no \(\zeta_j\) and the original monomial combine to give \(\lambda_{\rm tail}\prod_j y_{u_j}\). If \(s\) factors use \(\zeta\), where \(1\le s\le D\le Q\), then
\[
 s_p(Q-s)=(p-1)m-s_p(s)\le(p-1)m-1 .
\]
Frobenius expansion of the remaining power of \(\alpha\) uses at most this many core positions. Multiplication by the tail leaves at most \(t-1\) positions. Every term still has at most \(D\) table factors. A table name gains at most one singleton. Project the auxiliary coefficients by a base-field-linear map fixing 1, as in the previous native reduction. These equations also hold when \(\alpha=0\); the invariant was defined without division.

Use at most \(Kpa\) additional passes. Stop a term if \(p^{\lfloor t/(p-1)\rfloor}-1<D\). If it stops with a nonempty answer name then \(t<(p-1)\lceil\log_p(D+1)\rceil\), so the terminal number of singleton positions is \(O(pa/\log(2p))\), using \(D_*\le 2^{O(a)}\) and \(p\le a\). The logical download is exactly \(B_p=\sum_{A\in\mathcal A_p}2^{|A|}\) for the new public list of distinct answer names. The standard binomial count gives \(\log_2 B_p=O(pa^2/\log(2p))\). For \(D\) unrelated entries, any polynomial representing their product on \(\mathbb F_p^D\) has ordinary degree at least \(D\), by uniqueness of the reduced representative. Thus the stopping criterion is intrinsic to this unmodified degree cap and this many full groups. Repeated actual table inputs can specialize a monomial.

The previous per-name allowance increases only by \(O(pa)\) singleton bits. The count of allowed histories still obeys \(n^{O(pa)}\), and the total physical support of any query name is \(O(pb_0+pa)\). Write \(T_p=\sum_{u\in\mathcal U_p}2^{|u|}\) for the number of addressed native cells, including a possible empty-name cell. Each upload is exactly \(\sum_{p\le P,\,p\ {\rm prime}}\lceil\log_2p\rceil T_p\) Boolean field coordinates, each reply is exactly \(\sum_{p\le P,\,p\ {\rm prime}} B_p\) native elements, and both servers use the same circuit. Queries are independently sampled complete prime-branch addresses by the prior exact fair-slot permutation on the \(p\)-point orbits. The signed or scaled difference on that orbit is undone by the known nonzero scalar, then integer CRT selectors combine the branches. This preserves complete single-server privacy and every-seed correctness over every finite extension in the claimed characteristic window. Other characteristics have no correctness guarantee. Each added step costs \(\exp(O((D_*+pa+1)a))\) work and terms per old term. Multiplying these bounds across \(O(pa)\) steps adds at most \(O(p^2 n a^2/b_0+p^3a^4)=O(n)\) to the base-two logarithm of total generation time. Generating all branches remains polynomial in the database size.

## The unavoidable factor p in digit-entry overhead

Suppose a formal polynomial \(P\) represents \(\prod_i b_i\) on \(\mathbb F_p^D\) and at each center its expansion has no monomial \(Z^\beta\) with \(0<s_p(|\beta|)<h\). Let \(W\) be its maximal entry digit weight \(\sum_i s_p(\gamma_i)\). Write \(v=\max\{j<h:s_p(j)\le D\}\). Then
\[
 W\ \ge\ D+pv-s_p(v)\ \ge\ D+(p-1)\min(D,h-1).
\]
In particular a bound \(D+O(h)\) with absolute constant cannot replace the former \(D+O(ph)\) on all growing parameters.

Replace each monomial by \(\prod_i X_i^{s_p(\gamma_i)}\), keeping its coefficient, to form a polynomial \(G\) of degree at most \(W\). This linear operation commutes with translation by \(b\in\mathbb F_p^D\): expand the digit factors \((X_i^{p^k}+b_i)^{\gamma_{ik}}\) in the original, and \((X_i+b_i)^{\gamma_{ik}}\) in the image. Chosen multiplicities never carry within a single digit in either expansion before flattening. Every nonconstant output of degree \(<h\) would come from an exponent with \(0<s_p(|\beta|)\le\sum_i s_p(\beta_i)<h\). Therefore \(G\) represents the prescribed values with all ordinary Hasse terms of orders 1 through \(h-1\) zero.

Put \(u_i=X_i^p-X_i\), \(I=(u_1,\ldots,u_D)\). The grid representation theorem and the comaximality of different grid point ideals give \(I^h=\bigcap_b\mathfrak m_b^h\). For \(p^r\ge h\), the congruence \(G\equiv\prod_i X_i^{p^r}\pmod{I^h}\) follows from their identical jets at all points. The ring is free over \(\mathbb F_p[u_1,\ldots,u_D]\) on basis \(X^\alpha\), \(0\le\alpha_i<p\). Indeed monomials \(X^\alpha u^\beta\) have distinct leading monomials \(X^{\alpha+p\beta}\), and successive monic reduction spans the ring. Passing modulo \(I^h\) simply discards \(|\beta|\ge h\). Distinct leading monomials show discarding terms cannot raise degree and adding higher-order terms cannot lower it.

Since \(X_i^{p^r}=X_i+u_i+u_i^p+\cdots+u_i^{p^{r-1}}\), possible \(u\)-exponents in the canonical residue are zero or a power of \(p\) in each coordinate. For their sum \(j\), the least number of nonzero coordinates is \(s_p(j)\) whenever this is at most \(D\). The attained maximal total degree at \(j\) is \(D+pj-s_p(j)\). This increases strictly with \(j\), giving the first bound. The simpler second bound follows directly by choosing \(\min(D,h-1)\) distinct entries \(u_i\) to the first power. The displayed first number is the exact minimum degree of the *ordinary* grid-jet interpolation problem used in the lower bound. No equality for general formal digit-gap rows or communication lower bound follows.

## A two-digit scalar row

For \(D=1\), \(1\le h\le p-1\) there is an elementary gap-\(h\) row of entry degree \(p\) and ordinary degree \(<p^2\):
\[
 \Phi(U,V)=U^p-U^{p-h}(U-V)^h,\qquad P(Z)=\Phi(Z,Z^p).
\]
For \(h=1\) this has entry degree \(p\) when evaluated as a two-digit polynomial for \(p>1\), although the weaker gap admits \(P(Z)=Z\). Upon expansion the \(U^p\) terms cancel, so each variable in \(\Phi\) has degree \(<p\). At a diagonal center \(b\), its nonconstant terms have total degree at least \(h\). Substituting the two digit places preserves the total-degree weight. The scalar construction does not establish the required high gaps for the many-variable recursion.

The script checks the new singleton pass with a nonempty peeled tail on 437,632 exact shifts for characteristics 3 and 5, as well as 129 flat-degree cases and 336 translated scalar centers. Run `python3 -B check.py` and compare with `exact.log`. These are local algebra checks. They do not implement the growing protocol end to end.
