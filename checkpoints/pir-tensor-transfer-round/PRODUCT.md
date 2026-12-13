# A converse by multiplication over a square-zero extension

Combine this construction with [CLASS](CLASS.md). Fix a positive integer $c$. For a Boolean function $f$ on $m$ bits the following are equivalent, without a bound on message lengths.

1. For some prime $p$, the multilinear degree of $f$ on the Boolean cube over $\mathbb F_p$ is at most $2^{c-1}$.
2. A finite nilpotent group of class at most $c$ acts locally on paired marks such that two marked tuples belong to the same orbit exactly for equal outputs.
3. There is a perfect decomposable randomized encoding (DRE) in which every pair of equal-output inputs can have its entire transcripts aligned by a permutation of the shared tape from one common nilpotent group of class at most $c$.

In (3) the finite tapes are supported, and we can require the witnessing permutations to preserve the tape law. One may fix the prime in (1) if (2), (3) use $p$-groups. Uniform randomness in a finite group is allowed. For $p=2$ the construction uses just fixed-length fair bits. Constant functions are immediate. For an AND on $m$ bits this gives the exact least class $1+\lceil\log_2 m\rceil$. There is no restriction on the number of times an input is repeated.

The direction (3) to (2) uses functions on the tape as marks, and (2) to (1) follows from [CLASS](CLASS.md). Alternatively, from (2) to (3) take one uniform element of the acting group as tape. If $h$ transports one marked input to another, multiplication by $h^{-1}$ on the right aligns all transcripts. These permutations of the random tape constitute an action of the same class. The work is therefore to prove (1) to (2).

## Recursive orbit representation

Use an addition and multiplication **formula** of multiplicative depth $d$ over $\mathbb F_p$. Make each scalar factor part of a leaf. Sums may have arbitrary fan-in. Expand the multilinear polynomial as a sum of monomials, with balanced binary multiplication for each monomial, to obtain $d\le c-1$. The size of this expansion is charged below.

Work over a finite commutative $\mathbb F_p$-algebra $R$, using larger algebras as intermediate coefficient spaces. A formula tree $T$ has a space of leaf letters $V_T(R)$ and a map $P_T:V_T(R)\to R$. We maintain the following properties.

* The marked vector uses only the individual bit at each leaf, and $P_T$ on it evaluates the formula.
* A group $G_T$ acts on each leaf separately, with a common choice of group element. Its orbits in $V_T(R)$ are precisely the fibres of $P_T$.
* There are local permutations $Z_T(u)$ for $u\in R$ and $D_T(t)$ for $t\in R^\times$ shifting $P_T$ by $u$ and scaling it by $t$. The shifts are an additive action centralizing $G_T$. The scales are a multiplicative action normalizing $G_T$, and $D_T(t)Z_T(u)D_T(t)^{-1}=Z_T(tu)$. All rules commute with ring automorphisms acting also on the parameters.

A scalar leaf has $V=R$, marked value the specified individual function, $P$ the identity, trivial $G$ and the usual shifts and scales. For a sum, use the product of spaces and the sum of $P$ values. Include the independent groups and all tuples of shifts summing to zero. These preserve the sum and connect each fibre. Shift one designated summand and scale all summands. To act on a constant leaf one may attach the same letter to both alternatives of any input owner. Multiple leaves using the same bit are concatenated at its owner.

For a product with children $A,B$ put $S=R[\delta]/(\delta^2)$ and
$$
 V_T(R)=V_A(S)\times V_B(S).
$$
On $v=(v_A,v_B)$ write $P_A(v_A)=a+\delta a'$ and $P_B(v_B)=b+\delta b'$. Define
$$
                         P_T(v)=ab+a'+b'.
$$
The marked vector has zero new high components in the child outputs, since the input maps and the existing formulas are defined over the original coefficient field. Use
$$
 Z_T(w)=(Z_A(\delta w),1),\qquad
 D_T(t)=(D_A(t),\,\delta\mapsto t\delta\ \text{on all B letters}).
$$
The second operation on B is an $R$-algebra automorphism of $S$ and acts on all deeper coefficients. It scales $b'$ and leaves $b$ fixed.

Include $G_A(S)\times G_B(S)$ in $G_T(R)$, and include the following local permutations for every $u,v_0,w\in R$. Products of maps act right to left.
$$
 L(u,v_0,w)=
 \big(Z_A(u+\delta w)D_A(1-\delta v_0),\
      Z_B(v_0+\delta(-w-uv_0))D_B(1-\delta u)\big).
$$
At the two child outputs this acts by
$$
     (a,a',b,b')\longmapsto
     (a+u,\ a'+w-v_0a,\ b+v_0,\ b'-w-uv_0-ub).
$$
The product plus the two high components is preserved. This is the familiar multiplication mask of [Ishai, Claim 4.10](https://www.cs.columbia.edu/~tal/6261/SP20/reading/rand-survey.pdf), with the correction split between the two children. The use of $S$ here makes the correction part of the next child value and gives a **single permutation group** through all depths.

The transformations $L$ form a group: the parameters for the product with $L(\bar u,\bar v,\bar w)$ on the right are $(u+\bar u,v_0+\bar v,w+\bar w-v_0\bar u)$. They normalize the independent child groups by the induction hypotheses. Their intersection with those groups is trivial by the action on $(a,a',b,b')$. They act transitively on child outputs with the given $P_T$, since the first three components can be selected arbitrarily. The child groups then connect every pair in a fibre. The new $Z_T$ commutes with these maps because the extra scale times $\delta$ is $\delta$. The new $D_T(t)$ conjugates $L(u,v_0,w)$ to $L(tu,v_0,tw)$. The other asserted identities follow directly from the definitions. Therefore the construction can be repeated, and independent uniform child permutations followed by uniform $L$ give a uniform element of the full group. The analogous statement for the sum uses independent shifts with the last shift fixed by the zero sum.

## Class and cost

At the root use $R=\mathbb F_p$. Each leaf is an array of scalar coefficients on squarefree monomials in the successive $\delta$'s of its product ancestors. If there are $d_\lambda$ such ancestors it has $2^{d_\lambda}$ scalars. The scales $D_T(t)$ multiply **selected coordinates** in these arrays by $t$ over the current coefficient ring and leave the others fixed. This follows inductively from the scale rule at each sum and product. In scalar coordinates, an inserted factor $1-\delta u$ therefore acts as the identity plus a map raising the total monomial degree by at least one. Every generator of the mask group is affine with this property on the linear part. Translations are unrestricted for this bound.

Homogenize by a single constant coordinate of degree $-1$. The matrices of $G_T$ are identity plus maps raising degree by at least one on degrees $-1,0,\ldots,d$. A commutator of transformations raising degree above the identity by $j$ and $k$ raises it by at least $j+k$, by multiplying modulo maps of higher filtration. Thus this is a finite $p$-group of class at most $d+1$. In particular there is no extra class cost for a layer of sums. This proves the converse.

Put
$$
                       s_0=\sum_{\lambda} 2^{d_\lambda}.
$$
There are exactly $s_0$ scalar letters, counting coordinates of the leaf labels. The free choices for the mask group total $s_0-1$ scalars: a sum of $h$ children uses $h-1$ extra scalars and a product uses three, with its two child budgets over a doubled coefficient ring. The fibre of every output has $p^{s_0-1}$ points. Large multiplication fan-in cannot be counted as a single gate. For a balanced AND with $m$ a power of two the cost is $s_0=m^2$, attaining (2) in [CLASS](CLASS.md). This is not a claim of optimal unrestricted DRE length.

For retrieval of a Boolean database, the first server chooses uniform $u\in\mathbb F_p$ and a uniform mask. It applies the above shifts $Z_T(u)$ to the alternatives before masking, sends both alternatives and sends $u$ only to the client. The user selects one letter at each occurrence and sends the selected tuple to B. B returns $P_T$, and the client subtracts $u$. For fixed $X$, A has no target-dependent input. At B the selected letters are uniform on the **entire product** because the secret pad mixes equal-sized fibres. B's output is deterministic on these letters. Hence both full-view TVs are zero, and every seed recovers exactly. With $w=\lceil\log_2 p\rceil$ the four widths $(U_A,U_B,V_A,V_B)$ are
$$
                         (0,\ s_0w,\ (2s_0+1)w,\ w).
$$
All bits count, including the unselected alternatives. The interaction uses no setup or communication between servers. For odd $p$ one can sample exactly in expected finite fair-bit time, or use the rounding rule of [ROUTING](ROUTING.md) with separately charged statistical TV and no loss of correctness. For $p=2$ no adjustment is needed. The formula and its layout must be known at both servers and the client must know how to select occurrences. A uniform worst-case implementation on arbitrary $X$ uses the same full monomial list, with zero coefficients allowed. In particular one must not transmit a layout depending on $X$ to the client for free.

The direct sum-of-monomials application to arbitrary lookup does **not** reduce PIR communication. For $N=2^n$, balanced monomials and the full list give $s_0=O(Nn^2)$ with fixed layout, taking polynomial time and storage in $N$ for fixed $p$. Ring arithmetic by expansion in squarefree monomials takes polynomial time in $s_0$ and $\log p$, with naive preprocessing of the truth table also polynomial. Even a more efficient formula of depth $O(\log n)$ giving a short uniform action for every database would face the stronger description obstruction (1) of [CLASS](CLASS.md). The equality in degree cannot be used as evidence for a short lookup.
