# A rational product-lowering answer on the archived binary queries

Private supporting calculation. Write \(n=\lceil\log_2 N\rceil\), \(a=\lceil\log_2(n+2)\rceil\). Equations and lemma numbers refer to M. Ball, V. Podolskii and M. Prior, *Quasipolynomial-size Private Simultaneous Messages, Improved PIR and LDC*, [§§3–4](https://arxiv.org/html/2612.15483#S3) and [§6](https://arxiv.org/html/2612.15483#S6). Their PIR is for bit databases and a selected auxiliary prime. Here the rational formulas from that paper yield different answers on the archived queries.

## Construction and honest-seed invariant

Pad the database by zeros at indices in \(\{0,1\}^n\) beyond its length. Retain the archived queries including the full warm-up prefix and ternary branch. Use only the binary suffix with singleton probes for every old label. The original secret bits remain old labels. New labels needed below (bits of the corresponding pads and their wrap flags) are in the archived dictionary. Retain the original common cut \(c_j\) in each layer. For every honest seed,
\[
 L_{c_j}(y_{i,\gamma})=(-1)^{u_i}X_\gamma+
 \sum_{b=0}^{w-1}2^b X_{\beta_{i,\gamma}[b]}+2^wX_{\operatorname{flag}(i,\gamma)} .
\]
This equality holds over the integers. Denote the right-hand pad-and-flag form by \(L_{c_j}(\beta_{i,\gamma})\). The left server does not use its value.

Use \(R=\lceil128\ln n\rceil\) binary suffix layers (or the least integer \(R\) with \((127/128)^R(n-1)<1\), computable by integer comparisons and at most \(\lceil128\ln n\rceil\)). The archive provides \(\lceil1024a\rceil\) layers. For bounded \(n\) the direct protocol suffices. Put \(t_*=128(\lceil\log_2 n\rceil+2)\) and copy through Fourier summands of support \(<t_*\). Work over the rationals with linear database indeterminates. Begin with BPP (13). For a large parent \(T\), take the even-sized subset \(S\) of its smallest \(s=2\lfloor |T|/2\rfloor\) members and let \(d=\lfloor s/128\rfloor\). For each sign pattern \(\sigma\) on \(S\) form
\[
 y^\sigma_\gamma=\sum_{i\in S}\theta_i(-1)^{\sigma_i}L_c(y_{i,\gamma}),\qquad
 z(q)=\sum_{i\in S}\theta_i(-1)^{q_i}.
\]
At the good cut \(y^\sigma_\gamma=z(u_S\oplus\sigma)X_\gamma+B^\sigma_\gamma\), with \(B_\gamma^\sigma=\sum_i\theta_i(-1)^{\sigma_i}L_{c_j}(\beta_{i,\gamma})\) linear in right labels and independent of virtual \(u_S\). For each degree \(m\) of the previous formal polynomial \(C_T\), take \(D=m+2d\), use the flat product and rational measure in BPP (18),(23), and return the single sum \(\sum_{|T|\ge t_*}\chi_{T\setminus S}(u)\mathrm{Pub}_T(u,y;c)\) per candidate cut of this layer. No previous cut index is needed on the left. Earlier pad bits and flags are independent formal coordinates of the *definition* of \(C_T\). Equations (23),(41) evaluate this polynomial at the current vector of lifted words; they do not require previous secret label values.

At real bits, with possible repeated labels, BPP (19) states
\[
 P_m^h(z;zX+B)=z^D\prod_{k=1}^m X_k+
 \sum_{d<|\nu|\le D}g_\nu(X)B^\nu z^{D-|\nu|}.
\]
The coefficient at the top public support in \(\mathrm{Pub}_T\) equals \(C_T\). The other coefficients with \(|J|\ge s-d\) vanish on seeds. For each error term the shifted public Fourier coefficient is a sign times a multiple of the moment (8) with \(Q=\chi_{S\setminus J}\) and \(e=D-|\nu|<D-d\); the pad-and-flag form at fixed \(\sigma\) is independent of the virtual address. The remaining coefficients are defined by BPP (24) *before any Boolean reduction*. Their public supports have size at most \(|T|-d-1\) and hidden degrees at most \(\deg C_T+2d\). Thus hidden degree plus twice public degree is at most \(3n\), and the public support contracts by \(|T'|-1<(127/128)(|T|-1)\). The final \(\sum_{j<t_*}\binom nj\le(n+1)^{t_*}\) coefficients are evaluated by the second server on its actual labels. Equations (25),(27) at the actual cuts give the recovered unit row for every target and seed.

## Integral circuit, characteristic set, and four widths

BPP §4.1 and Proposition 36 find integer weights \(|\theta_i|\le 2^{d+1}\) by conditional expectations. Each trial in the conditional-expectation sum uses a probability in \(\{0,1,2^{-d-1}\}\), so the \(2^{O(n)}\) integer summands per trial and \(2^{O(n)}\) trials cost \(2^{O(n)}\) bit operations. The Gram matrices have order at most \(2^{3s/16}\), integral entries of absolute value at most \(2^{s/2}\), and nonzero determinants \(\Delta_{s,r}\). Equation (30) bounds \(\sum_{r<2^{d+1}}\log_2|\Delta_{s,r}|\le2^{s/2}\). Equations (33)–(37) and §4.4 give rational measures with common denominator dividing \(2^D D!(s/2)!\prod_{r\le D}|\Delta_{s,r}|\). Their numerators have at most \(2^{O(n)}\) bits by Hadamard's inequality for those matrices and their cofactors, the binomial factors and the finite difference formula. Exact integer elimination generates the rationals in \(2^{O(n)}\) bit operations. BPP Lemma 7 divides an explicit degree-\(2d+1\) polynomial by the monic integer polynomial \(X^2-X\) repeatedly. The resulting flat-product constants are integers of polynomial bit length (even bounding each monic division by a norm multiplier exponential in \(d\) and doing \(O(d)\) divisions suffices).

Take the explicit common integer
\[
 L=2^{5n}((4n)!)^2\prod_{\mathrm{admissible}\ s}\prod_{r<2^{d(s)+1}}|\Delta_{s,r}|.
\]
Both \(L\mu_{s,m}\) and \(L2^{-s}\mu_{s,m}\) are integral (\(D+s\le5n\)), and \(\log_2 L=O(n\log n+2^{n/2})\). Begin with \(2^n\) times the initial Fourier coefficients. Scale each single-level operation by \(L\), including the copy-through term. Layer \(j\), numbered from zero, then produces \(2^nL^{j+1}\) times its rational public answer and new residual. Multiply its public answer additionally by \(L^{R-j-1}\). The selected public answers and signed terminal rows recover \(\kappa x_i\), where \(\kappa=2^nL^R\), coefficientwise over \(\mathbb Z\). Each level is linear in the previous residual; old denominators are never raised to the flat-product degree.

For an explicit uniform native-field circuit, use BPP (40)–(42). Over any commutative algebra, adjoin \(\zeta,\varepsilon\) truncated at exponents \(3n+1,d+1\), substitute \(\zeta\widehat\varphi(z,zX+B;\varepsilon)\) for each old label, and read \([\zeta^m\varepsilon^e]\) by coefficient-vector projection. All scalar operations here descend from integers after the scaling above. A large step contributes at most \(3s\) bits of path choices \((J,\xi,\sigma)\); the sum of \(s\) along a chain is at most \(R+128n\). The root call tree of Lemma 35 has \(2^{O(n)}\) calls, each using a truncated coefficient-vector algebra of dimension at most \(((3n+1)(n+1))^{R+1}=2^{O((\log n)^2)}\). The new \(B\) adds one flag term per accessed word; the pad width \(w=O(a^4)\) is at most \(n\) asymptotically. The extra cut choices, root indices and independent evaluations of all outputs multiply the count by at most \(2^{O(n)}\). Constant generation by doubling is linear in bit length; truncated-algebra operations and coefficient extraction are generated in time polynomial in the vector dimension. This gives \(2^{O(n)}\) gate and bit-generation bounds without expanding the formal hidden monomials or computing native-field intermediate gate values as exact rationals.

The four widths are \(U+1,U+1,W,W\), with the original uploads and
\[
 W=\max\Big\{\sum_{j<R}(2p_{2,j}^{\rm suffix}+1),\ 
                    \sum_{j<t_*}\binom nj\Big\}.
\]
Here \(p_{2,j}^{\rm suffix}\) is the archived number of scalar pads in the corresponding binary layer. Both \(\log(W+1)\) and \(\log(U+1)\) are \(O(a^2)\). Role tagging gives the same answer circuit. Every query bit string and correlation remains fixed, as do the exact joint marginals to both servers individually.

For every finite field of characteristic \(p\nmid\kappa\), a final division by the field image of \(\kappa\) recovers \(x_i\) exactly. A single circuit on this family of good fields suffices when native division is admitted, as in AIS. A division-free scalar recovery across varying good characteristics does not follow. The *unnormalized* integral circuit is division free on every field, and gives \(\kappa x_i\) there. For \(p>4n\) only Gram determinant prime factors can be bad; their union has size less than \(2^{n/2+1}\) by summing (30) over even \(s\). No integer factorization is required. For \(p\mid\kappa\), the unnormalized map is zero.

## The complete moment equations rule out all primes \(p\le D\)

Let \(F\) have prime characteristic \(p\), \(d\ge1\), \(D>d\), and let \(z(q)\) be any sum of singleton functions on a Boolean cube, with an optional constant. If \(\sum_q\mu(q)Q(q)z(q)^e=0\) for every Boolean-cube polynomial \(Q\) of degree at most \(d\) and every \(0\le e<D-d\), and \(p\le D\), then \(\sum_q\mu(q)z(q)^D=0\).

For \(t=\sum_j t_j p^j\), Frobenius makes \(z^{p^j}\) a sum of singleton functions. Each singleton function is affine on its Boolean coordinate. Hence \(z^t=\prod_j(z^{p^j})^{t_j}\), evaluated on the cube, has degree at most \(\sum_j t_j\). If \(p\le d+1\), choose \(t=d+1\). At least one digit lies above the units position, so the digit sum is at most \(t-(p-1)\le d\). Otherwise choose \(t=p\), of digit sum one. In both cases \(d<t\le D\). Test \(Q=z^t\) and \(e=D-t\). Its degree and exponent meet the required zero conditions, while the integrand is \(z^D\).

Consequently each *integral normalization for these complete moment equations* must be divisible by every prime \(p\le D\), even after adapting singleton weights. Two such complete systems at growing degrees cannot have coprime normalizations. The argument holds over arbitrary field extensions. It concerns the full set of annihilators in BPP (8). A protocol using special evaluation points, fewer attainable noise terms, a different terminal representation, or carry information need not satisfy those equations.
