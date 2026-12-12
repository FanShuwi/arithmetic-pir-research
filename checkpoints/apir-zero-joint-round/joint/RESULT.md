# A direct joint decoder test for Frobenius packets at the zero native seed

Fix a prime $p$ and a database length $N$. At the honest native seed $g=0$, take an actual pair of local queries produced by a particular target $i$ and fair tape. Fix other native coins to prime-field values if there are any. The same input to the decoder is available on every tower extension. The [previous deterministic fallback](../../apir-relaxed-ais-review/fallback/COVER.md) exposes a test class $\mathcal S$: record $X_j$ belongs to a subfield of prime degree $e_j>4N+3$ over $\mathbb F_p$, all these degrees are distinct, and each record has Frobenius span dimension greater than $2N$. Degrees can be arbitrarily large. Use the finite compositum as the ambient field for each tuple.

I tested a way to avoid a common dictionary. Allow each site to mix records directly into its own packets by arbitrary linearized polynomials over $\mathbb F_p$. Filters, powers and supports may depend on the entire local query and differ between the two sites. Write $\sigma(x)=x^p$, $R=\mathbb F_p[z]$. The two offers, stacked on this edge, are

$$
Y_L=A_L(\sigma)X+c_L,\quad Y_R=A_R(\sigma)X+c_R,\qquad A=\begin{bmatrix}A_L\\A_R\end{bmatrix}\in R^{w\times N}.
$$

The shifts are known constants. Local data-dependent tests are permitted in the necessity result when the resulting **generic** branch has the indicated form. Arbitrary headers can be included as further rows when they have that form. No assumption is made that either party knows the other's query. Only the client has to combine these packets.

## Exact criterion including inseparability

**Necessity.** A single finite AIS decoder working for all databases in $\mathcal S$ forces $e_i^\top$ into the polynomial row module of $A$ over $R$. This strictly tests more than the Jacobian $A(0)$ or even the row space at every scalar specialization.

The class $\mathcal S$ is Zariski dense over the algebraic closure of $\mathbb F_p$. In degree $e$, at most $\sum_{j=0}^{2N} p^{2j}$ elements have Frobenius span at most $2N$: each is killed by some monic polynomial of degree $j\le 2N$ in $\sigma$, and any such polynomial has at most $p^j$ roots. For any fixed nonzero polynomial in the database choose $N$ different prime degrees large enough that each good set has size greater than the polynomial's individual degrees. Interpolation on the product grid shows nonvanishing somewhere. This applies to products of finitely many guard and denominator polynomials.

Trace both offers and then the decoder on an indeterminate database. Freeze every equality on the actual composed image. Guarded division can be used throughout, or take the compatible zero convention for exceptional divisions in a necessity proof. If the resulting rational output differed from $X_i$, then avoiding all nonzero guard polynomials, poles and the discrepancy numerator on the preceding grids would give a real failure. Consequently $X_i$ belongs to the rational function field of the packets.

Take Smith form $UAV=\operatorname{diag}(d_1,\ldots,d_r,0,\ldots)$ over $R$, with $U,V$ unimodular. Substitution $z\mapsto\sigma$ respects composition because coefficients lie in the prime field. Both unimodular changes are polynomial automorphisms. Set $X=V(\sigma)T$ and $b=e_i^\top V$. We now have

$$
\sum_j b_j(\sigma)T_j\in
  \overline{\mathbb F}_p\big(d_1(\sigma)T_1,\ldots,d_r(\sigma)T_r\big).
$$

For $j>r$ the variable $T_j$ does not appear on the right, hence $b_j=0$. For each $j\le r$ treat all other variables as elements of the coefficient field. Divide $b_j=q_jd_j+s_j$ in $R$. A nonzero remainder would make $s_j(\sigma)T_j$ a nonconstant rational function of $d_j(\sigma)T_j$ of ordinary degree $p^{\deg s_j}<p^{\deg d_j}$. This is impossible: composition by a polynomial of degree $p^{\deg d_j}$ multiplies the degree of a nonconstant rational function by this degree. Indeed coprime numerator and denominator remain coprime by Bézout. Thus $d_j\mid b_j$ for every $j$. This is the asserted row-module membership, including any power of $z$ dividing $d_j$. In particular, recovering $X$ from $X^p$ on each finite field by a field-size-dependent inverse permutation does not supply the uniform rational identity.

**Sufficiency and cost.** If the two actual packets always have the displayed affine form in this mode, their coefficients are client-computable, and $c(z)A(z)=e_i^\top$, the client applies $c(\sigma)$ to the centered packets. This works on every extension and every database. For $D=\max\deg A_{lj}$ (use zero as a lower bound), a solution can be chosen of degree at most $rD$. Pick a nonzero $r$-minor with pivot rows $I$, pivot columns $J$, determinant $\Delta$. In any solution reduce all nonpivot coefficients modulo $\Delta$. Each removed multiple of $\Delta$ times a nonpivot row is a polynomial combination of pivot rows by the adjugate on $J$ and the fact that restriction to $J$ is injective on the row space over $\mathbb F_p(z)$. Solve for the new pivot coefficients on $J$. Their numerators have degree at most $\max(0,\deg\Delta-1+D)+(r-1)D$, and the denominator is $\Delta$, giving the bound. For constant $\Delta$ take all nonpivot coefficients zero.

It suffices to solve a coefficient system through degree $wD$ without finding Smith form. For polynomially bounded $w,D,p$ and uniformly polynomial-time generation of the local coefficients from the known queries, deterministic pivoting with safe denominators and iterated $p$-th powers are uniformly polynomial-time. No extra messages or probability of failure are needed. A union of finitely many declared packet modes can be tested mode by mode when the mode and coefficients are available to the client. The necessity proof only needs the generic mode, and it does not claim that exceptional branches are correct given a certificate there.

**Implication.** Evaluating the necessary polynomial row identity at $z=0$ gives the untwisted degree-one rows. At $z=1$ it gives the rows with every filter replaced by its coefficient sum. Therefore multiplying Boolean mask coefficients by arbitrary powers of Frobenius, or even per-slot polynomial filters normalized at $1$, cannot repair a missing target in the latter row spaces on that edge. The conclusion already holds when the decoder is only needed for the pairwise-coprime scattered class. A full polynomial module test is useful when both simpler tests pass. This does not constrain arbitrary data-dependent rational packets outside the stated class. In particular it gives no general width bound on new queries or new local row spaces.

## An honest scattered failure and a repeated-factor failure

Use the genuine bit-mask sampler $q\in\{0,1\}^N$ uniform and $q'=q\mathbin{\rm xor}e_i$. The two complete marginals are identical for each target. For $p=5,N=5$ take $h(z)=1+z+\cdots+z^{30}$ and the single reply

$$
Y_q=q^\top X+q_1q_2(h(\sigma)-1)X_1 .
$$

The same rule serves both sites. Both $A(0)$ and $A(1)$ give the usual dot-product rows on **every** edge. For $q=e_2$, $i=1$, the rows on the first two coordinates are $(0,1)$ and $(h,1)$, each primitive, and $h$ is not a unit. Both honest packets stay identical when a degree-31 first record is replaced by its fifth power: $h(\sigma)$ is its trace. Other records remain fixed. The check uses degrees $31,37,41,43,47$ with orbit ranks $15,36,40,42,46$. Both databases therefore really trigger the old hard mode at $g=0$. The required target differs. The calculation works separately in each subfield because the other four records cancel when comparing the two packets. The sampler here uses lengths $N,N,1,1$ for calibration.

There is also a growing version at fixed $p=5$. Take any prime $d>4N+3$, $d\ne5$, multiply the trace polynomial $1+\cdots+z^{d-1}$ by $1+(d^{-1}-1)z$ to normalize both specializations, and choose the first record in degree $d$. One can choose $d=O(N)$ by Bertrand's postulate. The remaining degrees and records are as above. The same collision persists because the normalized map factors through trace.

Even checking all scalar specializations over the algebraic closure can give a false positive. Put $h=z-1$. Answer a mask by $q^\top X+q_1h(\sigma)X_2$ and the second reading $h(\sigma)^2 X_2$. For each scalar $z=\lambda$, when $h(\lambda)$ is nonzero the second reading corrects the first, and at $\lambda=1$ the first is the usual dot product. Yet on $q=0$, $i=1$ the nonzero rows reduce to $(1,h)$ and $(0,h^2)$, which cannot yield $(1,0)$ over $R$. The module argument excludes uniform recovery even on the hard class. A separate small collision uses $p=3$ and $t^3-t=1$ in $\mathbb F_{27}$: $(0,0)$ and $(-1,t)$ agree on both packets. This small example directly tests the packet rule, with the large-input conclusion supplied by density.

## A positive joint calibration

Let $V=\sum_j X_j$ and use the same honest masks with an explicit server role. Send

$$
L=(q^\top X+V,\ (\sigma^2-1)V),\qquad
R=({q'}^\top X+\sigma V,\ (\sigma^3-1)V).
$$

The client forms $(1-2q_i)(R_1-L_1-R_2+\sigma L_2)=X_i$ because $(z^3-1)-z(z^2-1)=z-1$. Neither correction slot by itself has $z-1$ in its polynomial ideal. This is a real joint cancellation across packets, without any dictionary or native sample condition, using a common answer circuit with role. Its widths $N+1,N+1,2,2$ do not meet the desired upload bound. Run `python3 -B check.py` to reproduce `exact.log`. The positive calibration covers every target and fair mask on all triples over $\mathbb F_8$ and each scaled unit database over $\mathbb F_{27},\mathbb F_{25}$. The ring identities and the density argument give the quantified statements.

## If both servers can change what they send

There is a useful weaker test for **designing** a new pair of answers. Assume the polynomial matrices are generated from local queries and public parameters alone, and query generation is perfectly private in the branch under consideration. On an indeterminate database the target is algebraic over the packets exactly when
$$
 e_i^\top\in\operatorname{row}_{\mathbb F_p(z)} A(z).
$$
In the Smith coordinates above, a nonzero $b_j$ on a free column is impossible even for algebraic recovery, since the corresponding univariate polynomial in a free indeterminate is transcendental over the other coordinates. Conversely, clear denominators. A nonzero $d(z)$ then gives a known value of $d(\sigma)X_i$. Its ordinary degree is finite, so $X_i$ is algebraic. This test allows a finite ambiguity that the polynomial module test excludes. It also covers a valid residual equation of the kind in the [projection lemma](../cyclic/RESULT.md) when its parameters and right side are themselves derived from these packets and no other transcendental information.

If this weaker test passes on **every** real edge, there is a direct zero-error rewrite at the same packet widths plus one native header per server on the high-degree branch. Put $H=\max(1,wD)$, where $w$ counts rows on both servers together and $D$ is the public upper bound on filter degrees. Use the first database element $\theta$ of degree greater than $H$ and have the two servers send $A_s(\theta)X$ in place of the filtered packets, along with $\theta$. The client solves the row system on its edge. Every nonzero rank minor has degree at most $wD$ and stays nonzero, while identically vanishing minors of the augmented system with the target row stay zero. Therefore the target can be recovered exactly for each edge, even when no scalar in the prime field worked. No server must see the other query. If no such element exists, the Frobenius span has dimension at most $H(H+1)/2$, so use the bounded protocol with a prepaid independent query as in the [main report](../RESULT.md). This is a concrete application of the earlier [single-parameter specialization argument](../../apir-dense-research/tower/frontier.md), here with an automatic minor-degree bound. It needs polynomially bounded $w,D,p$, uniform computation of the local polynomial matrices, and all required query distributions in the fields where the rewrite is run. It does not assert that the old short masks admit any such matrices.

For a direct check, multiply the $p=5$ dot product by $f(\sigma)$ for $f(z)=z^5-z$. Every prime-field specialization vanishes. Adding 1 to the first scattered record keeps both original packets unchanged at every mask, and leaves its orbit rank at least $15-1>10$. The two databases are in the hard class. The local rewrite at $\theta=X_2$ recovers the target on every edge since $f(\theta)\ne0$ and $37>2\cdot5$. This uses $N$-symbol uploads. It checks the distinction between the two tests without supplying the missing short upload.
