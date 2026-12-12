# A local product correction with no scalar-power assumption

This part is separate from the large-extension theorem. It applies to the ordinary Boolean prefix in [LOCAL.md](LOCAL.md) without requiring its scalar moments. The local interpolation result holds in **every characteristic**. Its application to signed Walsh shifts below is for odd characteristics. In particular there is no hypothesis $p>H+2d$.

## A multilinear tensor interpolation lemma

Let $H\ge1,\ d\ge0,\ s\ge H+2d$. Over an arbitrary field there is a polynomial
$$
         P(Y_1,\ldots,Y_s),\qquad Y_j\in F^H,
$$
affine separately in each entire vector slot (no two entries from the same slot in any monomial), satisfying
$$
 P(x+E_1,\ldots,x+E_s)=\prod_{i=1}^H x_i+
       \sum_{\substack{J\subseteq [s]\\ |J|>d}} P_{x,J}((E_j)_{j\in J})
                                                               \tag{1}
$$
as an identity in independent formal errors at each Boolean center $x$. Each summand is linear in each error from $J$. In particular any $d$ vector slots can be changed arbitrarily. The first term may be replaced by **any** function of the $H$ bits. More strongly the slot derivatives through order $d$ at all centers can be prescribed independently. Permutation averaging could divide by zero in small characteristic. The argument below uses no such averaging.

Put $V=F^{H+1}$, $v_x=(1,x)$. For each $x$ let $B_x(s,d)\subseteq V^{\otimes s}$ be spanned by tensors having $v_x$ at every slot except at most $d$ arbitrary slots. Relative to the basis $v_x,e_1,\ldots,e_H$ it has basis those words using at most $d$ of the $e_i$'s. We show the different $B_x$'s form a direct sum.

First record ordinary jet interpolation on the Boolean grid in every characteristic. The monomials
$$
 Z^A\prod_{i=1}^H (Z_i^2-Z_i)^{j_i},\qquad
 A\subseteq[H],\quad |j|\le d
$$
where $Z^A$ is squarefree, all have degree at most $H+2d$. They span all data of the coefficients of $(Z-x)^\gamma$, $|\gamma|\le d$, independently at every $x$. Indeed correct increasing total orders $r$ in turn. At $|j|=r$ the only order-$r$ term in the product is $(Z-x)^j\prod_i(2x_i-1)^{j_i}$ with nonzero multiplier. Its coefficient can be prescribed by interpolation in the squarefree monomials on the Boolean cube. Lower orders are unchanged.

Suppose $\sum_x A_x=0,\ A_x\in B_x(s,d)$. Induct on $d$. If $d>0$, contract any two slots by any alternating bilinear form. Every summand with both slots $v_x$ dies, and the result for $x$ belongs to $B_x(s-2,d-1)$. The induction hypothesis annihilates the result for each $x$ separately. Testing all coordinate minors in all pairs shows $A_x$ is invariant under all transpositions. At $d=0$ the individual tensors are already invariant.

An invariant $A_x$ is a sum for $|j|\le d$ of multiples of **orbit sums of distinct words** with $j_i$ copies of $e_i$ and all other letters $v_x$. Pair such a sum against the pure tensor that reads a monomial $Z^\alpha$, padded with the constant coordinate to length $s$. The result is
$$
                    [T^j] (x+T)^\alpha .
$$
Each choice of changed slots occurs once, including when a factorial vanishes in the field. Ordinary jet interpolation therefore forces every coefficient of every orbit sum to vanish. This completes the induction. Dualize the direct sum by prescribing a functional on these basis words and extending linearly to the full tensor space. Evaluation on $\bigotimes_j(1,Y_j)$ proves (1).

The right inverse can even be taken integral simultaneously across all primes since the matrix with the indicated basis words as rows has full row rank modulo every prime, so its Smith factors are all one. For a prescribed characteristic, ordinary elimination suffices. The integral observation concerns the interpolation table only. The Walsh averaging below still uses odd characteristic.

## One honest pass and its cost

Select $s=H+2d$ active blocks. On the same prime-mask queries as in [LOCAL.md](LOCAL.md), write $v_j=\chi_{W_j}(u)$. For an occurrence $i$ of the current hidden word let
$$
 (Y_j)_i=v_j y_{W_j,\gamma_i}=x_{\gamma_i}+v_j\beta_{W_j,\gamma_i}.
$$
The first site sends the contribution $\chi_T(u) P(Y_1,\ldots,Y_s)$, times its public database coefficient. By (1) the leading term is exactly the desired product times $\chi_T(u)$. Every error uses a distinct set $J$ of more than $d$ signs, once per affected slot. The coefficient needs only the raw masks and old hidden labels. Multiplication by $\chi_T(u)$ removes all blocks in $J$. The second site's virtual expansion can evaluate the slot formula directly at $x+v_j\beta_j$ and compute the retained Walsh coefficients. The resulting hidden degree is at most $s$. Repeated occurrences cause no difficulty because (1) holds before identifying variables. No claim about flattening at arbitrary non-Boolean virtual centers is needed.

For $H\le t/2$, take $d=\lfloor t/4\rfloor$ with $t$ active positions. This really removes at least a quarter of them, independently of the odd characteristic. No shift guessing, expansion into $p$ field digits or factorial denominator is needed. Generating the tensor by elimination costs $(H+1)^{O(s)}2^{O(H)}$ operations. For instance this fits polynomial generation when $t=O(n/a^2)$. It can act on the actual initial frequencies at that scale by using an initial parity partition with blocks four times coarser than the mask-probe partition and treating frequencies occupying at least $2\lceil n/(4b_0)\rceil$ of the width-$b_0$ blocks. Use the exact prime-mask sampler of [FAIR.md](FAIR.md) if needed, or retain the characteristic-independent lifted cut implementation in the previous BPP checkpoint for odd fields outside a finite prime list. For the latter an integral right inverse has polynomial bit length at these sizes by polynomial-time integer linear algebra.

### Limitation under arbitrary redesign in this interface

For a single $s$-slot polynomial affine in each slot with the flatness in (1), necessarily $s\ge H+d$. Fix any $d$ slots to zero. The remaining polynomial on a common Boolean word has degree at most $s-d$, so cannot compute the $H$-bit product below that degree. If $s<d$ all slots can be frozen at once. Also $s\ge2d+1$ by intersecting Hamming balls around two distinct output values.

This first bound does not assume a particular choice of tensor. In fact even a public-sign-dependent sum of functions separately affine in those $s$ vectors on the real translations $Y_j=B_j+v_j x$ has degree at most $s$ on the independent hidden bits when the pads are fixed. Allowing any linear contractions of such outputs cannot yield the required constant Walsh coefficient for $H>s$. This last test presumes the slot interface and independent centers. The protocol may have other information, including correlated labels. In the actual first parity expansion, the full set of disjoint nonempty blocks gives independent center bits under the uniform $\alpha$.

Thus controlling the *number* of slots does not yet solve the late long-word problem. In particular carrying the worst fresh degree $H+2d$ to $t-d-1$ surviving positions can destroy the initial ratio. There is a sharper obstruction to claiming degree never increases on the **same** pass. For independent pads the coefficients of the full-slot error are the highest-degree coefficients of $P$ itself. More generally if $P$ has actual slot degree $m$, taking a monomial of that degree gives a nonzero order-$m$ error with that very coefficient on $m$ independent pad entries. When $d>0$, the same freeze argument applied to the diagonal alone gives $\deg P\ge H$, and already in characteristic $>2d$ the diagonal Hasse data force degree at least $H+2d$ as explained below.

Indeed expand the diagonal restriction in the basis $Z^A\prod_i(Z_i^2-Z_i)^{j_i}$ over **all** orders. It is a filtered basis since its leading monomials are the different $Z^{2j+1_A}$. Terms $|j|>d$ vanish through order $d$. For the one-variable step function the two formal inverse series of $w=Z^2-Z$ at the bits are $z_0(w),z_1(w)$. Their difference is the square root of $1+4w$ with constant 1. The coefficient of $Z$ in its representation as $A(w)+ZB(w)$ is $B(w)=(1+4w)^{-1/2}$, whose coefficient at $w^d$ is $(-1)^d\binom{2d}d$. The two series are interpreted formally through order $d$, where all denominators used here are units. Multiplying by the step functions on the remaining coordinates, the coefficient of $Z_1\cdots Z_H (Z_1^2-Z_1)^d$ is exactly this same nonzero number. This proves sharpness over characteristic zero and primes $>2d$. For positive $d$ the leading slot can therefore have degree strictly above the old word length even after replacing the original tensor by any other one.

See [slots.py](slots.py) for integral small checks and [LONG.md](LONG.md) for a separate long-word criterion and a pivot pitfall.
