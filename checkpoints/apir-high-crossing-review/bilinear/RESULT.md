# Full-offset conditional settlement, with a worst-seed obstruction

This is a mathematical supplement to the high-crossing review, not a modification of the protocol manuscript. Here n is the address dimension; M=2^w, w>=2. Coefficients and Boolean wire arithmetic are evaluated before specialization to the native database field. A bit/probe label X always means its actual seed value. The argument does not replace any virtual occurrence of X in the original ordered-word circuit by an evaluated Boolean formula. For all formulas below the ordered-word compiler is called exactly as before to produce the actual integer terminal functions.

## 1. A transfer valid for every honest binary seed, on any chosen terminal table

At a chosen late layer let X be the vector of old label bits, u the initial address and β the raw singleton masks. These masks are present for every label-coordinate pair. With least nonnegative representatives define
\[
 b_{\gamma j}=y_{\gamma j}\bmod2=(\beta_{\gamma j}+X_\gamma)\bmod2,\quad
 C_{\gamma j}=\lfloor((\beta_{\gamma j}+X_\gamma)\bmod M)/2\rfloor,\quad
 D_{\gamma j}=\lfloor y_{\gamma j}/2\rfloor .
\]
The right server knows b,C,X and the left server knows b,D,u. Since
\(y_{\gamma j}=\beta_{\gamma j}+X_\gamma(1-2u_j)\pmod M\),
exactly \(D=C-Xu^\top\bmod M/2\), including wrapped endpoints. Modulo 2 it follows that on the gate \(p=\eta\cdot u=1\) one has \(D\eta=Z_\eta=C\eta+X\). Products involving η in this paragraph are over F2, independent of native characteristic.

For any integer data-linear function \(\Phi_\eta(b,Z,x)\) computable in polynomial generation time, write \(F_\eta=\Phi_\eta(b,Z_\eta,x)\). Its dependence on the encoded address bits can be nonlinear. For the actual terminal datum \(B_\eta(\rho,x)\) let \(\chi=(-1)^p\). The following is an identity at every actual seed:
\[
 \chi B_\eta
 =B_\eta+(\chi-1)(B_\eta-F_\eta)
       +(\chi-1)\Phi_\eta(b,D\eta,x).
\]
At p=0 the last two terms vanish. At p=1 the two occurrences of Φ coincide. The first server sums the last terms into one coordinate; the second returns one aggregate \(\sum B_\eta\) and each \(B_\eta-F_\eta\) for \(\eta\ne0\). This costs exactly one second coordinate per original binary frequency before further compression. If the residual rows admit a uniformly computable integer factorization of inner dimension d, the second can return d native linear statistics and the total instead. No such short factorization of the full archived band is proved.

A valid example using actual compiled B as the reference: for each nonzero η, let the old raw seed be a publicly fixed one, recomputing all earlier actual flags and old labels \(X_0\). Choose a pivot j in η, set \(C^\circ_{\gamma j}=Z_{\eta,\gamma}+X_{0,\gamma}\bmod2\) there and 0 at the other positions, then set \(\beta^\circ_{\gamma j}=(2C^\circ_{\gamma j}+b_{\gamma j}-X_{0,\gamma})\bmod M\). Complete other masks by the same fixed convention, recompute cuts and later flags. The constructed honest seed realizes b and Zη. Evaluate the original circuit for \(B_\eta\) on this reference. First and second agree whenever the gate is live and may use different references for different frequencies. A reference seed need not share all other coordinates with the actual seed.

## 2. Ternary analogue on the existing physical probes

Let \(w(g)=(1,0),(0,1),(-1,-1)\) for \(g=0,1,2\), and \(\lambda(a,b)=a-b\) modulo 3. Then \(\lambda(w(g))=1+g\pmod3\). Physical probe pairs on the same distinct coordinates i,j can be chosen with nonzero labels giving \(g_+=u_i+u_j,\ g_-=-u_i+u_j\); the archived dictionary contains all nonzero coefficient choices even on sorted pairs. Choose a public partner j distinct from each i. For each old label γ and each candidate cut c, form on the left
\[
 D_{\gamma i}(c)=2\{\lambda(L_c(y_{\gamma,+}))-\lambda(L_c(y_{\gamma,-}))\}\pmod3;
\]
form \(C_{\gamma i}\) on the right by replacing y with β and using the actual cut. The lift \(L_c(t)=t+M[t<c]\) acts on the two entries separately. At the actual cut all mask additions lift exactly, so subtraction leaves \(2X_\gamma(g_+-g_-)=4X_\gamma u_i=X_\gamma u_i\pmod3\). Thus for \(p=\eta\cdot u=d\in\{1,2\}\) the two sides compute the same value \(D(c)\eta=C\eta+dX=:Z_{\eta,d}\). This proof only performs finite ternary arithmetic on explicitly encoded queries. No division takes place in the native field; the usual integer lifts of p and d select literal gates.

Write π for the archived constant-coordinate projection and \(\omega=\omega_3\). At each η send one base term \(\pi B_\eta\) in an aggregate and set \(K_{\eta,d}=\pi((\omega^d-1)B_\eta)\). The right can send \(K_{\eta,d}-\Phi_{\eta,d}(Z_{\eta,d},x)\) for each nonzero η,d, since
\[
 \pi(\omega^p B_\eta)=\pi B_\eta+
 \sum_{d=1,2}[p=d]\big(K_{\eta,d}-\Phi_{\eta,d}(Z_{\eta,d},x)
                 +\Phi_{\eta,d}(D(c)\eta,x)\big).
\]
The left pre-sums all gated Φ terms into one scalar per candidate c. The client selects the true c with its own raw randomness. The first server never computes the cut of another party. The right has \(1+2(T_3-1)\) coordinates before compression. These formulas hold over integers for every choice of the remaining labels. Multiplying both sides by the prescribed branch Bézout coefficient and summing the two branches preserves every integer target identity, hence also every finite-field specialization. Both parties' queries remain exactly those of the triangular permutation and independent branches. For role-uniformity append/pad candidate-cut coordinates or add them to the pre-existing candidate outputs in their layer. The two uploads are U+1 each and the downloads both equal the larger logical width after padding. The displayed implementations still have \(\Theta(a^2)\), \(\Theta(a^2)\), \(\Theta(a^2v)\), \(\Theta(a^2v)\) as logarithms of the four lengths. All terminal frequencies, labels, candidate cuts and rows are of cardinality \(N^{O(1)}\). Nesting a polynomial number of calls to the uniform polynomial original evaluator preserves this bound; one must require the chosen Φ themselves uniformly computable. The only new circuit operations before native linear data weighting are polynomial-time bit operations or fixed integer additions/multiplications. This includes the finite small-parameter fallback of the earlier construction.

## 3. Concrete genuine gain on a twisted band and limit of undoing the twist

Restrict X to its initial labels α; let t range over any chosen set of binary frequencies. For an arbitrary native linear functional \(g_t(x)\), write \(p=t\cdot u,\ q=t\cdot\alpha,\ c=t^\top Ct,\ y=t^\top Dt\) modulo two. Then \(y=c+pq\bmod2\). Hence, putting \(\chi(b)=(-1)^b\), the integer identity
\[
 \chi(c)\chi(p+q)=\chi(c)\chi(q)+\chi(y)(\chi(p)-1)
\]
holds both for p=0 and p=1. The two separate right-hand sides, weighted by \(g_t(x)\) and summed over t, each cost one native scalar. In particular this is an honest all-seed implementation of a twisted band, with no restriction on |t|. For independent database coefficients \(g_t\) over F3 its raw right-target matrix at fixed second seed has rank |T| (Walsh independence); after using the indicated first readout it has residual rank 1, and u=0 shows 1 is the minimum with this prescribed first row. This calculation by itself yields a seed-dependent signal rather than the required untwisted database signal.

Indeed one cannot undo an arbitrary seed chirp using few shifted evaluations of that same twisted signal. Let t consist of a fixed anchor plus \(I\sqcup J\) in disjoint m-coordinate blocks, \(|I|,|J|\le s\). A real seed with α=0 permits any C mod2; choose matching one-way cross-block identity and all other entries zero. The inverse twist on these independent inputs is \((-1)^{|I\cap J|}\). Every frequency character arising from an address translation has I,J separation rank 1, including seed-dependent choice of translation. The required flattening is \(Z\operatorname{diag}((-2)^{|A|})Z^\top\) with \(Z_{I,A}=1[A\subseteq I]\): expand \((1-2)^{|I\cap J|}\). Its rank over F3 is \(\sum_{r\le s}\binom mr\), as Z is unitriangular. Choose m of order n and \(s=\lfloor k/2\rfloor\), placing a fixed anchor inside the genuine middle range if desired. The logarithm of this necessary number of linear translated evaluations is \(\Omega(a^2 v)\). Target- and seed-dependent weights for the translates do not help even at target zero, since equality is required at every database. Other correction functions are outside this argument.

## 4. Two-seed obstruction for componentwise conditional settlement, all bits and all stages available

Hypotheses: use the particular admissible zero-probe-row table and slot convention of §4 of the high-crossing source, in native F3. Keep the old first answers, which vanish on the anchored slice there, and add the following general *scalar* first answer in the binary high computation. On that slice its contribution has the form
\[
 A_\rho(u,x)=\sum_\eta(\chi_\eta(u)-1)F_\eta(\rho,x).
\]
Each \(F_\eta\) separately must be computable from the **entire** first query and the database when \(\eta\cdot u=1\). Allow chosen true cut indices in that statement as well. The second party sends an arbitrary string \(Z_\rho(x)\) of L native ternary elements; its client-side contribution can be any function of this string, the seed, and the target. It is added to the previous displayed first scalar. No linearity is assumed of the second encoding, its decoder or the \(F_\eta\). These hypotheses include any per-η single-gate transfer of §1. They exclude other new first channels surviving on the slice and decoders that combine the single left answer nonadditively with the second string. They concern the chosen table and do not estimate the residual rank of the archived table.

Let P be the first R+1 input positions, \(x(z)=\chi_P(z)f(z_{P^c})\), \(f\) of Walsh degree at most k. Under the zero-row hypotheses and \(u_P=\alpha_P=0\), every public active threshold on this space is zero: ancestors lie in \(P\cup T\) with \(|T|\le k\), so at most two sorted full rows touch T; all other rows have zero public logical arguments, including their empty-subword tests. The threshold needs at least \(\lceil3m/4\rceil\) distinct nonzero rows with m≥8. The old low segment vanishes by one missing anchor coordinate, and the other first channels used in the zero-row specialization are zero. The required scaled target is \(Q f(u_{P^c}+\alpha_{P^c})\), Q a fixed nonzero ternary scalar.

Choose a tail position j. Choose a single complete first query \(q_*\) with binary \(u=e_j\) and all offset coordinates \(M/2\) (in all stages/branches); choose the other initial coordinates at any allowed binary string, e.g. \(e_j\). For target \(e_j\) and then 0, separately invert the *whole* triangular query map to obtain two honest raw seeds \(\rho_0,\rho_1\). Their binary initial secrets are respectively 0 and \(e_j\). At this one query all the raw masks differ by at most one from the chosen interior, and all honest cuts equal zero. Cuts are determined by raw seeds, so remain the same within each seed's other target evaluations. This fixes all ancillary first-query data, including candidates selected by the two clients at the shared query. For each η containing j the common query has the gate on. The conditional-computability assumption therefore forces
\(F_\eta(\rho_0,x)=F_\eta(\rho_1,x)\) for every x and every such η.

Next fix each of the two seeds and vary u over the complete \(u_P=0\) slice, allowing all tail coordinates to vary uniformly for the algebraic projection. Subtract the two target identities and take the Walsh projection in the tail variable onto modes containing j. The left answers disappear: each η containing j has identical scalar coefficient in the two expressions and for every other η neither \(\chi_\eta\) nor its constant term has a tail mode containing j. Distinct η with the same restricted tail frequency cause no problem since equality held term by term. The two second strings alone now determine the projection of \(Q(f(u)-f(u+e_j))\): the observer can evaluate each second-only decoder on every u, subtract and project. The powers of 2 in Walsh inversion are nonzero in F3. On the vector space spanned by all \(\chi_S\) with \(j\in S,\ |S|\le k\) the difference is the invertible operator \(2Q\). Thus the encoding \(f\mapsto (Z_{\rho_0}(x),Z_{\rho_1}(x))\) is injective on a space of dimension
\[
 D_*=\sum_{q=0}^{k-1}\binom{n-R-2}{q},\qquad 2L\ge D_* .
\]
Since \(R=o(n)\) and \(k=\Theta(a\log a)\), \(\log_2 D_*=\Theta(a^2\log a)\). If working in the binary high subroutine only, this shows an obstruction to lowering its worst-case right width this way. For the full protocol one must retain the stipulated vanishing of all other first channels, including the earlier ternary normalization; a redesigned ternary first answer that carries extra information on this slice is outside the claim. In particular this theorem does not bound two arbitrary full-offset replies or arbitrary first subspaces in the minrank formulation. It does eliminate a class of all-seed, frequency-dependent conditional correction attempts beyond Work's one reference on shared low bits.

## Replay and verification boundary

Run “python3 confirm.py” in this directory; the verbatim output is in exact.log. The binary primitive is exhausted at n=2, M=4 over all masks and initial bits. The ternary test uses M=16, exhausts x,u_i,u_j, and exercises every four-mask tuple with entries in {0,1,7,14,15}, including wrap at either boundary and the corresponding actual locally computed forbidden cuts; it verifies the physical-probe equation directly. A small test of the two-seed projection uses synthetic functions constrained by the equality at q*, not an end-to-end execution of the archived transition compiler. No Lean or end-to-end check is claimed. All growing bounds above are proved algebraically. The full protocol's best demonstrated worst-case asymptotics stay at the archived scale.

