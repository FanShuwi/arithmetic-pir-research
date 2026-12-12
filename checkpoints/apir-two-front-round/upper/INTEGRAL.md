# An integral interpolation table without a scalar moment

This note and [STRICT.md](STRICT.md) give a different consequence of the long-word method. For strict arithmetic it is insufficient to solve a table modulo each prime separately. The proof works modulo every prime power outside the one designated alphabet prime $q$.

## Integral word weights

Take $q=2$ or 3 and let $d'=(q-1)d$, $R=5(d'+1)\lceil\log_2(H+1)\rceil$. Use all length-$H$ words on $R$ letters and at most $d'$ blank positions. For each nonempty specification $f:I\to[R]$, write $m_j=|f^{-1}(j)|$. Include the specification if at most $d$ multiplicities are nonzero modulo $q$. We need weights summing to 1 and with zero sum over the extensions of every included specification. Call this system $A h=e_\emptyset$, with row 0 the total sum.

**Claim.** It has a solution over $\mathbb Z[1/q]$. Its bit complexity is polynomial in the explicit table size.

Fix any prime $p\ne q$ and any $c\ge1$. Pass from $D=\mathbb Z/p^c\mathbb Z$ to a finite free algebra $D'$ whose residue field has size larger than $2^{\lceil\log_2(H+1)\rceil}+q$ and contains a primitive $q$-th root. For example use a monic lift of an irreducible of sufficiently large even degree. An element is a unit exactly when its residue is nonzero. Indeed, a lift of an inverse works up to a nilpotent multiple of $p$, which can be inverted by a geometric series. Lift the root successively modulo $p^j$ by correcting its next digit using the unit derivative of $Z^q-1$. Thus we have a grid of $q$ roots with pairwise unit differences. The base ring embeds.

The detector lemma of [LONG.md](LONG.md) works over this ring on that grid, with point degree $d'$. Here are the ring details.

* On the reserved $h_0=\lceil\log_2(H+1)\rceil$ coordinates take two grid choices per coordinate including the current point. Modulo $p$, an affine form takes $2^{h_0}$ distinct nonzero values there. One may increase the residue field to have vector dimension $>h_0$ over the prime field, use independent vectors for the two-choice increments and a further independent vector for the constant offset. Lift its coefficients. Inverses of its values at the chosen points are pairwise separated by units, so Vandermonde interpolation in the single parameter of (1) in that proof is valid over $D'$. The hypothesis is used at all $D'$-valued slots. No scalar-extension assertion from a smaller test set is needed.
* On the first reserve, directions with at most one detecting slot allow the two restrictions to agree for every remaining slot. The condition on slot coefficients from two distinct grid endpoints has at least one unit pivot. It has a free kernel with a linear section to the space of affine functions in the remaining variables, by taking zero coefficients in frozen coordinates for the section. Preserve the rest of the kernel as extra coordinates. Identical endpoints have zero difference already. Subtraction drops point degree exactly as a degree upper bound.
* On more detectors, the fresh-coordinate pulse is available by dividing a difference of two grid entries, a unit. A detector difference itself need not be a unit. The perturbation makes the two compared values exactly equal on one chord and retains their old difference on the other. The high coefficients replace slots by forms zero at both endpoints. The alternating sum on Boolean subcubes and descent in Hamming weight need no inverses. Thus the same $4h_0$ toggles and $d'+1$ reserves suffice. These are formal additions and multiplications including over rings with zero divisors.

Now let $b$ be **any** row over $D$ killing all columns of $A$. Write an affine slot as $\sigma_i(Z)=\sigma_{i0}+\sum_j\sigma_{ij}Z_j$. On grid points $v$ consider the polynomial
$$
 b_\emptyset\prod_i\sigma_{i0}
 +\sum_{I,f} b_{I,f}(-1)^{|I|}
          \prod_j v_j^{m_j\bmod q}
          \prod_{i\in I}\sigma_{i,f(i)}
          \prod_{i\notin I}\sigma_{i0}.
$$
It has point degree at most $d'$ and is linear separately in all slots. At any point expand the slots in the basis $1,1-v_j^{-1}Z_j$. A constant 1 slot appears only from a slot detecting at that point. With at most $d'$ detections, each basis word is allowed. Evaluating the display on that word gives exactly its entry of $bA$ because the powers of the grid coordinates cancel. The detector lemma with constant slots 1 therefore gives $b_\emptyset=0$ in $D'$ and in $D$.

To see that this proves the claim, use a rectangular Smith decomposition $UAV=\operatorname{diag}(s_j)$ over $\mathbb Z$. Every zero row must have corresponding entry of $Ue_\emptyset$ zero, by testing the corresponding row of $U$ at all powers of one prime. For a nonzero row and $c=v_p(s_j)>0$, its row of $U$ kills $A$ modulo $p^c$, so $p^c$ divides the same entry of $Ue_\emptyset$. This gives the solution over $\mathbb Z[1/q]$ by dividing the nonzero Smith entries, setting the other unknowns to zero and multiplying by $V$. Standard [polynomial-time Smith algorithms with multipliers](https://doi.org/10.1137/0208040) give polynomial bit length and generation time. No prime-power enumerations or factorization of the Smith entries are used in the generator.

The separate slot tensor of [SLOTS.md](SLOTS.md) has an integral solution by full row rank at all primes. Its value and error identity with integer coefficients is formal in the errors at actual bit centers, over the integers. This permits exactly the expansion in [RESOLVENT.md, Section 3](RESOLVENT.md) over $\mathbb Z[\omega_q,1/q]$, with signed word weights as above. The two-slot cancellation for $q=3$ is an identity of roots of unity before any reduction.

## A terminal evaluation over several short free integer algebras

We want the operation of [RESOLVENT.md, Section 2](RESOLVENT.md) over integers without sending the full table. Let $M_*\ge1$ be a common upper bound on the number of nodes needed by any table. There is an integral implementation in which the left result for each table is still one projected scalar. The right can give $H$ coefficients per table multiplied by a **total** auxiliary rank
$$
                      B\le 1+4\lceil\log_2(M_*+1)\rceil.
$$
The operations are linear in the native records, with no expansion of the records themselves. The bit cost of generating the tables and all coefficients is polynomial in $M_*,H$ and the input bit lengths.

Here are the details. For $M_*=1$ use the one node 0. Otherwise include the scalar integer nodes $0,1,\ldots,M_*-1$ with determinant $D_1$ of the resulting Vandermonde matrix. Every prime factor is $<M_*$. For each prime $p<M_*$, choose the least power of two $b$ with $p^b\ge M_*$. Then $b\ge2,\ p^b<M_*^2$. Group primes by this $b$. For each nonempty group choose one monic integer polynomial $G_b$ of degree $b$ irreducible after reduction at every member prime. Find a monic irreducible separately at each prime by trial division over the finite field and combine the coefficients by the Chinese remainder theorem. Existence of a monic irreducible of any degree over a finite field is standard. Enumeration is polynomial here since $p^b<M_*^2$. Take
$$
          A_b=\mathbb Z[T]/G_b(T).
$$
Choose $M_*$ nodes in $A_b$ by taking their $b$ coefficients modulo each member prime to be the base-$p$ digits of the node ordinal, and apply the same Chinese remainder procedure. The nodes are distinct after reduction at every prime in the group. The ranks used are distinct powers of two up to the least such power at least $\lceil\log_2 M_*\rceil$, plus the scalar. This proves the rank budget.

Represent the square Vandermonde solve on $A_b$ as a $bM_*$-by-$bM_*$ **integer** matrix using the multiplication matrices in its basis. Its determinant $D_b$ is nonzero modulo each assigned prime, since after reduction the system is an invertible Vandermonde over a field. Consequently $\gcd_b D_b=1$, including $D_1$. Pad smaller tables to $M_*$ with values zero at surplus nodes, assigning zero masks there. Always use the same ordered node list per algebra. With the integer adjugate, the interpolating coefficients $f_\nu\in A_b$ give $D_b f(c)$ at each used node, for integral table data regarded as scalar multiples of 1. Run the series identity in each algebra and project to the constant basis component **after** evaluation at the indicated node. This returns $D_b f(u_S)\prod_i X_{\gamma_i}$. The left projects immediately, the right sends the basis coefficients of its polynomial and the client evaluates and projects. Use the same raw table masks at all algebras. Combine by integer Bézout coefficients for the $D_b$'s. Each sign, coefficient selection and projection is public once the appropriate index or address is given. This also works column by column for linear forms.

The construction takes no inverse of $D_b$ in a native field. The multiplication rules and nodes have polynomial bit lengths by coefficientwise CRT and polynomial reduction modulo a monic polynomial. Matrix entries, minors and adjugates have polynomial bit lengths by elementary determinant bounds. Integer elimination and extended gcd give the required tables and coefficients in polynomial time. The auxiliary algebra may have zero divisors after deployment. Only the identities over $\mathbb Z$ are reduced, and $1-zZ$ has an explicit polynomial inverse modulo $Z^{M_*}$ in every such algebra.

An explicit small prime obstruction with its simultaneous correction is in [integer.py](integer.py).
