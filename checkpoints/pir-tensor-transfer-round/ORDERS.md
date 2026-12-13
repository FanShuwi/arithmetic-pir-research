# A simultaneous lower test for the star method

This tests a natural proposed many-letter improvement of [STARS](STARS.md). It works on actual masks for the stated single-word input. The restriction is on how the correction is built. Nothing is frozen about the choice of polynomial or the supports of its monomials.

## Truncation obstruction

Suppose $x$ is a free word of $H$ independent bits. Use **any** polynomial $P$ with property (S), or even any polynomial in the packet entries independent of $x,T,Z$. Restrict the pads on one endpoint to the legitimate choices
$$
          B_{e,\ell}(Z)=x_\ell .
$$
That is, the constant entry is the corresponding bit and all the others are zero. These choices have nonzero probability in the product sampling. Sum (3) over all $2^H$ choices of $x$ in characteristic two. For every $d$ with $\sum_v d_v<H$, the actual result as a polynomial in $T$ is exactly $T^d$.

Indeed, after the substitution the input at each occurrence is $x_\ell(1+\Psi_e)$, with no constant in $Z$. A monomial omitting a letter vanishes from the binary sum by pairing that bit. Any monomial involving every letter starts at total $Z$-degree at least $H$. Multiplication by $D_*^{-1}$ cannot lower that degree. The subtracted $f(x)$ sums to one. This proves the assertion, also for (4) with the binary sign convention.

In particular if $H>s(2^g-1)$ and $D=2^g-1$, the top coefficient $d_v=D$ cannot always give low Boolean degree after the transformation. Its sum over the displayed probes is $\prod_v T_v^{2^g-1}$, the indicator that all $s$ field entries are nonzero. In $sg$ binary coordinates the coefficient of the full monomial is 1. At least one **actual** pad and word leaves degree $sg$. The assertion holds for a single common bit word with independent letters in a design where these array entries are independent names. It need not apply to a more compressed support where access to these probes is lost.

More generally, for the menu of residual functions of $T$ in this calculation, as $d,x,B$ vary the linear span contains **all** $T^d$ for $\sum d_v<H$, $0\le d_v<2^g$ if the corresponding untransformed inputs are permitted. These monomials are independent on the full grid by the univariate root bound iterated over coordinates. When $H>s(2^g-1)$ the same probes give an injectivity test on arbitrary *linear combinations* of these inputs with fixed word, if one tries to bound the dimension of their output functions in a common short dictionary even after combining them. This is not a rank bound at a fixed seed or on arbitrary joint decoders.

## Why local Frobenius powering does not fix it

In a monomial before translation, group repeated factors on each edge, leave one exponent unchanged and multiply the other exponents by $2^g$. This can be done consistently, for example by fixing an ordering of letter positions and keeping one copy of the first present position on each edge. This monomial map preserves (S). On setting a whole star equal to binary $x$, the incident factors see the same value with any such powering. The map applied to the remaining factors only uses the multiplicities on their own edges. Therefore the sum after restriction is the image of the old restriction under the same linear map on the nonincident polynomial.

In (2), on the truncated algebra, $\Psi_e^{2^g}=1$. Hence this change really does replace the load used in (5) by the number of **distinct** incident edges. A monomial of the gluing polynomial in (1) of STARS then has sum of such loads at most $2s(1+2\lceil\log_2s\rceil)$ and Boolean degree $O(s\log(2+\log s))$ on that side. This would be very useful even for $H$ exponentially larger than $s$. But in (3) a translated word can keep only the powered factors on an edge. Removing a single denominator then costs a full inverse, not a constant. The truncation obstruction already covers **any** choice of the powers, even though the one-sided estimate is correct.

For $s=2$, $H=3$, $g=1$, use $P(W)=W_1 W_2^2 W_3^2$ on the one edge, and $d=(1,1)$. The left of (2) is constant as a function of $T$, since $\Psi^2=1$ and the sole unpowered occurrence pays both denominators. With $x=(1,1,1)$ and $B_{e,\ell}=x_\ell$, the $P$ part of (3) is zero in the truncated algebra, and the remaining term is $T_1T_2$. Both inputs are in the support. This is the first strict truncation threshold in these dimensions.

## An incidence-only test

Here is another way to see the scaling difficulty before choosing any coordinate or table. Allow a power of two $q_v$ at each vertex. If
$$
                      H>\sum_v(q_v-1),
$$
then for some binary $x$ the polynomial $P(x+U)-f(x)$ contains a monomial with every incidence load a **positive multiple** of its corresponding $q_v$. This also holds for arbitrary families of nonempty keys in place of pairs with the analogous star property.

To prove this, work in the binary group algebra with generators $L_v^{q_v}=1$, equivalently the truncated polynomial algebra in $L_v+1$ with individual exponents below $q_v$. Set $U_{e,\ell}=x_\ell\prod_{v\in e}L_v$ and sum over all $x$. The same missing-letter pairing shows that the $P$ term lies in the $H$th power of the augmentation ideal, which is zero by the displayed inequality. The $f$ term sums to 1. In the original group basis the coefficient of the identity therefore equals 1. This selects monomials with all required divisibilities, and (S) forces positive incidence at every vertex. In the powers-of-two setting the two proofs agree after $L_v=1+Z_v$.

Taking $q_v$ equal to the largest power of two with $s(q_v-1)<H$ shows that bounding all translated monomials by the binary weights of their $m_v-1$ alone will cost at least $s\lfloor\log_2(1+(H-1)/s)\rfloor$ in the worst case, if no truncation is used. This is an obstruction to that **bound**, not an actual degree lower bound unless coefficient extraction and the domain justify it. The truncation argument above does justify the full-degree case.

If $H$ is of order $2^{\Theta(a)}$ while $s\ll H$, making $g$ much bigger than $\log H$ to avoid the issue has a price. In a full pair table with independent degrees a step already spends $2g$ in the logarithm per factor of the replicated name count. At the opposite extreme, taking $g$ much smaller forces full degree under the stated hypotheses. The tests do not rule out correlated words, differently encoded arrays, cancellations between multiple words, or avoiding (2) and (3) entirely.
