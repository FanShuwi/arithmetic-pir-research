# Two-ended interpolation for native randomness

This companion to [the main result](RESULT.md) uses polynomial identities before Boolean reduction. It needs no common line in *query space*, no invariant subbank, no product dominance and no prescribed derivative reply format. Derivatives below are proof vectors, never extra messages.

## The simple case — arbitrary native polynomial query maps, no fair tape

At a prime $p>D$, fix one left query $q_0$ and one right query $q_1$ in the supports of their respective marginals. Each target $i$ has native seeds $r_i^0,r_i^1$ attaining those two queries on the corresponding sides, by perfect privacy. These seeds need not coincide, and the pair of chosen queries need not be an edge. Consider the formal line

$$
 r_i(T)=(1-T)r_i^0+Tr_i^1.
$$

Assume on such a line for each index being counted there are polynomial row contributions $A_i(T),B_i(T)$ of degree at most $D$ with $A_i+B_i=e_i$, formed by polynomial multipliers of the two local Jacobians evaluated at their **own** varying queries on the line. The actual chain-rule formula from section 1 of the main report always supplies polynomial contributions, but no small degree is automatic. Only one contribution needs the degree bound, because their sum is constant. A sufficient condition for all targets is formal degree at most $D$ in the native seed of the actual contracted left row. Neither the separate multiplier nor the local Jacobian is required to have low degree. A bound for the lift over the integers suffices, with any prime $p>D$. Alternatively the line hypothesis itself can be tested on a single prime above $D$ using identities over its extensions.

For any nonnegative $h_L,h_R$ with $h_L+h_R=D$, the number of such indices is at most

$$
 d_L\binom{t_L+h_L}{h_L}+d_R\binom{t_R+h_R}{h_R}. \tag{3}
$$

To see this, $A_i'$ has degree less than $D$. Its first $h_L$ Taylor coefficients at 0 and first $h_R$ at 1 determine it, since a difference would be divisible by $T^{h_L}(T-1)^{h_R}$. At 1 use $-B_i'$ instead. Integrating the uniquely recovered polynomial term by term gives $A_i(1)-A_i(0)$, linearly in those data. This uses $p>D$ only in the proof. Now
$e_i=A_i(0)+B_i(1)+A_i(1)-A_i(0)$.
When $D=0$ the difference is zero. The required left Taylor coefficients through order $h_L$ are linear combinations of rows of the multivariate Taylor matrices of $M_L$ at $q_0$ of orders at most $h_L$, by multiplication and substitution of a query increment vanishing at 0. The right rows through order $h_R$ belong to the analogous span at $q_1$. The fixed two spaces have at most the displayed number of generators. Count the independent $e_i$.

The balanced choice yields $\Omega_D(N^{1/(1+\lceil D/2\rceil)})$ for fixed $D$ applying to all targets. In particular $D=3,4$ force at least cube-root communication. For example the integer cubic decoder in the main report has formal degree at most three in its two contributions. Its binary reduction has degree at most two. Using degree two in (3) without the large-characteristic formal hypothesis would give $N=O(m^2)$ in that example with $N=\binom m3$. The failure in characteristic two is substantive: differentiation annihilates $T^2$.

For any fixed $D\ge1$ the same squarefree construction of section 4 in the main report on **$D$-subsets**, with all orders through $\lfloor D/2\rfloor$ on both sides, gives $N=\Theta_D(m^D)$, $t=m$, $d=\Theta_D(m^{\lfloor D/2\rfloor})$. The data at both ends suffice by integer interpolation, discarding one top datum when $D$ is even. Contracted rows have formal degree at most $D$. Thus the balanced bound has the correct power in this tradeoff. This checks the upload exponent at these download sizes. Optimality for all total costs does not follow.

## Fair branches mixed with native coins

For each target and fixed fair tape let the two query image closures in characteristic zero be $V,W$. The [previous privacy lemma](../apir-cross-field-lower-round/geometry/GEOMETRY.md) shows that the two multisets of marginal closures are independent of the target, separately for each role. Briefly, for any occurring closure, evaluate equations defining it over the integers. The probability of satisfying all equations converges over growing primes to the fraction of branches contained in it: every noncontained branch has a nonzero polynomial and probability tending to zero. Privacy and subtraction in inclusion order give multiplicities. This does not assert that the two names are jointly private or that any conditional edge law is private.

Choose a generic point per closure name, over independent variables and in a common sufficiently large algebraically closed field of characteristic zero. For each branch with that image closure, this same point has a preimage: the inclusion of the closure function field into the rational function field of this branch extends to a realization of the latter over the chosen generic point, by adding transcendence generators and then algebraic roots. A finite number of these choices can coexist. Thus on a branch one can choose two seeds mapping respectively to the two named marginal points and interpolate between them **on the same fair tape**. No assertion of a simultaneous preimage is needed.

If $m_s$ is the number of different closure names on side $s$, a set of targets each having at least one branch of formal degree at most $D$ satisfies

$$
 |T|\le m_Ld_L\binom{t_L+h_L}{h_L}
       +m_Rd_R\binom{t_R+h_R}{h_R}. \tag{4}
$$

This follows by using (3)'s proof and counting the fixed Taylor rows once per name. The dependence on the physical uploads can be reduced to the generic ranks of these derivative banks when known. In particular, for a fully discrete query each name is a point, and (4) can be very weak.

If **all branches** have degree at most $D$, the argument actually gives a private linear-reconstruction scheme on the closure names with answer widths at most $w_s=d_s\binom{t_s+h_s}{h_s}$. For clarity, one common finite field suffices. Represent the generic endpoint for each name by one original parametrization on independent indeterminates. The two Taylor banks then have entries in a rational function field over $\mathbb Q$. Membership of a constant unit in their joint row space descends from any extension, by matrix rank. Solve over the rational function field, take one integer specialization avoiding the finitely many denominators, then one prime preserving all those denominators. The resulting fixed banks recover on every name edge. Select names by the original uniform fair tape, using the proved private marginal laws. This auxiliary scheme need not be efficiently generated and need not be an honest evaluation at a single original seed. It is used only for a lower bound.

Consequently by [Ragavan, Theorem 11.9(3)](https://hexagonmath.org/pdf/2612.01006v2#page=120), when $L=\log_2 N\ge c\log_2(2+w)$, $w=\max(1,w_L,w_R)$, **each** name entropy and hence the number of independent fair bits is at least $\Omega(L^2/\log_2(2+w/L))$. This strengthens the applicability of the previous closure argument beyond product-dominant branches for bounded formal contribution degree. Fair-bit entropy is not a universal lower bound on native upload. With no native coins at all, the formal degree is zero at each fixed fair tape. The large number of point names can pay for the whole estimate. That is why (4) alone does not settle the strict protocol of the submission.

## Optional intrinsic version for a common native translation

For uniform $r\in F^t$ and queries $r,r+v_i$ with integer offsets, polynomial endpoint processing can be absorbed into the local matrices. The two marginals are private in every field. Write $H$ for a generic $t$-vector and $z$ for an indeterminate. Take local row spaces at $H/z$ and $H/z+v_i$ over $\mathbb Q(H)((z))$. Suppose that for each counted target there exists **some** decomposition of $e_i$ into these spaces with each contribution of pole order at most $D$ at $z=0$. The chain-rule choice of total degree at most $D$ in the mask implies this, but one can minimize over all Laurent decompositions. This hypothesis is invariant under generic changes of basis at either endpoint.

For $r_0=\dim_{\mathbb Q}\operatorname{span}\{v_i\}$ over the counted directions, (3) holds with both upload parameters inside the binomials replaced by $r_0$. One can first subtract a common vector from all offsets by reparametrizing the right bank. The parameter here is the rank of the directions. To infer a bound in communication one must charge the transmitted mask or separately relate its direction rank to the upload.

**Proof.** Take row bases $U(z,H),V(z,H)$ at $H/z$ for each bank independently. Make each regular at $z=0$ with identity pivot columns by choosing a nonzero full-rank minor of minimal valuation on independent rows and multiplying by its inverse. All entries are regular by the minor ratios. Substitution $H\mapsto H+zv_i$ preserves regularity and those pivots; the two coefficient vectors in the chosen bases are the pivot coordinates of the two contributions. Multiplication by $z^D$ makes both vectors regular. Denote the regular coefficients by $a,b$ so that

$$
 a(z,H)U(z,H)+b(z,H)V(z,H+zv_i)=z^D e_i.
$$

Slide $H$ to $H+Tzv_i$ throughout this single identity. The two products are now $A(z,T),B(z,T)$. Modulo $z^{D+1}$ they are polynomials of degree at most $D$ in $T$: Taylor expansion of any regular series with rational-function coefficients in $H$ spends at least one power of $z$ per power of $T$. Their sum is $z^De_i$. Apply (3)'s interpolation to these products over the truncated coefficient ring, where all rational interpolation constants are units. Use nodes $0,-1$, since the right argument is now $H+(T+1)zv_i$. The interpolation is just a fixed rational linear identity and remains valid over this ring.

Use the same linear combination of **untruncated** endpoint derivatives and values, obtaining a row $z^D e_i+O(z^{D+1})$. By the product rule it belongs to the span, over the Laurent field, of derivatives in $H$ of $U,V$ at their common unshifted argument, of orders at most $h_L,h_R$ in the $r_0$ directions. Dividing these rows by $z^D$ gives $e_i+O(z)$, simultaneously independent by their identity minor at $z=0$. This proves the count without paying a separate dimension for every Laurent coefficient. No protocol operation divides by $z$. Large cancellations at infinity can require large $D$ and no bound of this kind was assumed for unrestricted samplers.
