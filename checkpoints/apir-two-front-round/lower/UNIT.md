# Strict polynomial multipliers change the bound

This note gives the strongest conclusion here for generic rank one. The surrounding model is that of [CONTACT.md](CONTACT.md). It is essential to keep polynomial coefficients on the actual random tapes. No row basis or decomposition is imposed on the protocol.

## Uniform mask plus a polynomial offset

Fix a positive number of targets to count. On one genuine fixed fair branch per target suppose the two queries have the form
$$
                 x,\qquad y=x+\Delta_i(r)
$$
for all native $x,r$, with $\Delta_i$ polynomial over the integers. Common polynomial local processing can be included in the two answer circuits. We allow different roles. The chosen branch need not be the same fair assignment for different targets. The full protocol is still required to be private, with no privacy assumption after conditioning. The particular sampler with independent uniform $x,r$, independent branch choice, and these shifts on every branch has both full marginals uniform. Suppose a common $w$ lies in every marked characteristic-zero offset image **closure**. Subtracting $w$ from the second address for the proof lets us take $w=0$.

Let $d,b$ be the actual generic ranks of the two database Jacobians, $T$ the set of counted targets. If $d\le1$ or $b\le1$, then
$$
                            |T|\le d+b.                             \tag{1}
$$
In particular if one server can send one symbol and all targets are counted, the total download alone is at least $N$. This applies even when the other answer has arbitrary polynomial database degree and the client can choose a different polynomial decoder for each edge. A protocol replacing both answer maps, with a fresh joint decomposition, is subject to the same bound at these ranks. For the full class without the offset condition, the proof does not apply.

**Proof.** Take $k=\overline{\mathbb Q}$ and $d=1$, the rank zero case being immediate. Over the polynomial ring $k[x]$ all rows of the left Jacobian are polynomial multiples of a single primitive polynomial vector $R(x)$. To see this, divide a nonzero row by the gcd of its entries. If a reduced rational multiple has polynomial entries, every irreducible factor of its denominator must divide all entries of the primitive row. The scalar is therefore polynomial. The row need not be supplied as an actual answer.

Fix $i$. At the generic right point $y$, set $K=k(y)$, $V=\operatorname{row}V(y)$. By strict all-field correctness and differentiation at the zero database, substitute $x=y-\Delta_i(r)$ into the **polynomial** reconstruction identity. This gives
$$
           \overline{e_i}=A_i(y,r)\,\overline{R(y-\Delta_i(r))}
                     \quad\text{in }(K^N/V)\otimes_K K[r].           \tag{2}
$$
The bar is the fixed right quotient and $A_i$ is in $K[r]$. The substitution is legitimate for an identity in all native variables, and does not change the sampling law used to assert privacy.

If the left side of (2) is nonzero, apply any $K$-linear functional taking it to 1. The product of two polynomials in $r$ is 1. Both are nonzero constants in $K$, so $A_i$ is constant in $r$. Thus the whole projected vector is constant on the offset image and hence at zero by polynomial continuation. This puts the unit in the common space $\langle R(y),V(y)\rangle$. If $\overline{e_i}=0$, membership was automatic. Count the independent units. When $b=1$ simply hold the other end fixed. No pole order, degree cap, low complexity of the directions, or lower bound on branch probability is needed.

The sampler $\Delta_i(s,h)=s v_i+(sh-1)v'_i$ in [CONTACT.md](CONTACT.md) illustrates the distinction. It misses zero in actual independent direction planes in **every** field. The scalar proof cannot be made just by replacing the polynomial coefficient in (2) by a rational one. Already $r\cdot(1/r)=1$ over a rational function field has no such specialization at zero. And a lone unit on a single branch with literally constant shift $v_i$ has no common closure for distinct shifts.

## Many slope parameters, no restriction on nominal widths

There is also an intersection criterion for arbitrary ranks. Let the closures contain the planes through zero used below, and assume specifically that **each nonzero point of each marked offset plane** is in the corresponding image over $k$. Write $m_i$ for its dimension. Let
$$
             c=\dim_{k(y)}\left(\operatorname{row}U(y)\cap
                                         \operatorname{row}V(y)\right).
$$
With a common nonzero anchor $w$ use the corresponding translated banks. Then
$$
                         |\{i\in T:m_i>c\}|\le d+b-c.             \tag{3}
$$
For this assertion, actual surjectivity onto the punctured plane is crucial. Mere density in the plane was enough for (1). The rank $c$ is evaluated at the **common pair**. Its value can differ on the generic honest edge.

To prove (3), hold the generic $y$ fixed, extend $K$ to an algebraic closure, and parametrize one plane by an injective linear map $L$ on $m_i$ variables $z$. If $e_i$ lies outside the common sum, take $d$ actual left rows spanning at the generic left point. They continue to span near $z=0$ at $y-Lz$ as a selected minor is nonzero. Project modulo the fixed right bank. At zero these $d$ rows have rank $d-c$. Use that many with independent pivots, and eliminate their columns locally using a minor nonzero at zero. The other $c$ residual rows vanish at zero. The equivalently reduced target is nonzero there. Fix a coordinate of that target nonzero at zero and shrink the open neighborhood to keep it nonzero. In that coordinate the $c$ residual entries vanish at zero. Clear all local unit denominators. The common zero set of those $c$ polynomials in the neighborhood has a component through zero of dimension at least $m_i-c$, by the height theorem. If $m_i>c$ it contains a nonzero point. There the reduced rows cannot recover the reduced target, a contradiction.

For completeness, no change of field is being assumed for an honest tape in this geometric step. At every constant $z\ne0$ over $k$, use an actual parameter preimage and the polynomial identity with $y$ indeterminate. On the described open set those $c$ vanishing conditions must be impossible also over $\overline{K}$ because the punctured-plane surjectivity extends to any algebraically closed overfield. This follows either by algebraically closed field quantifier elimination, or by constructibility of the image over $k$. A nonempty constructible complement over the larger field would contain a point over $k$. The explicit family next has an elementary preimage formula over every field.

Take $m\ge2$ independent copies of each nonzero direction and use the following polynomial slope list. Start at $(1,0,\ldots,0)$, fill coordinates $2,\ldots,m$ arbitrarily by adding multiples of coordinate 1, then add arbitrary multiples of these coordinates to coordinate 1, then again use coordinate 1 to update coordinates $2,\ldots,m$. Each multiple uses a fresh uniform native scalar. The elementary updates are invertible with polynomial inverse, so the list never vanishes. Every nonzero tuple is attainable. If its first coordinate is zero, fill the nonzero tail and then set the first entry to zero. If the first coordinate is nonzero, start with a tail containing 1, set the first entry as desired, then adjust each tail entry. The original mask makes each marginal exactly uniform. The inverse elementary operations give polynomial coefficients combining the slopes to 1. Thus a dot product per copy is a real strict realization. If $N>d+b$, (3) forces at least $m$ common dimensions and hence at least $m$ actual generic dimensions at each role. This example attains that per-role rank threshold with arbitrary $m$ satisfying $2m<N$. Its upload is large. This is a download constraint for a sampler class. Its optimal total cost is left open.

Both proofs are algebraic. Domain-wide all-seed correctness supplies the polynomial identities. A branch test or division can destroy (2), and the common-pair premise need not hold for bit protocols or distinct fixed translates. The result neither applies to every BPP implementation nor raises the unrestricted lower bound.
