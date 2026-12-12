# A one-pass barrier that permits arbitrary splitting of rows

Fix an answer set $A$ of size $r>0$ and a source term $\tau=\lambda^A\prod_i y_{u_i}$. Suppose some row $u_1$ is disjoint from $A$ and the other rows can be disabled simultaneously by fixing variables **outside** $A$ such that $\lambda^{u_1}=1$, $\lambda^{u_j}=0$ for $j>1$. For instance disjoint nonempty rows outside $A$ work.

In a replacement with the same $\Delta$, allow arbitrary nonlinear Boolean dependence on **all** entries from the old rows and their extensions by one position of $A$. In contrast to [Ragavan v2, Theorem 5.9](https://hexagonmath.org/pdf/2612.01006v2#page=40), a term can use many variables from one row. If the new answer degree is $\le r-h$, then necessarily
$$
                         2h\le r+1 .
$$

Indeed, fix outside variables as above and set the old variables of the disabled rows to one, their other entries being arbitrary constants. They stay fixed under the shift. No such entry can also be an active entry, since the disabled row contains an outside position at which the answer bit has been set to zero. The active shift on $(b,z)=(y_{u_1},(y_{u_1\cup\{p\}})_{p\in A})$ is $(1,\lambda)$ for $\lambda\in\mathbb F_2^r$. We need
$$
 G(0,z,\lambda)+G(1,z+\lambda,\lambda)=\lambda^{\rm all}.
$$
Substitute $\lambda=z+w$ with independent Boolean vectors $z,w$. The first summand has $w$-degree $\le r-h$, the second has $z$-degree $\le r-h$. The right side $\prod_j(z_j+w_j)$ has a monomial with both degrees $>r-h$ if $2(r-h+1)\le r$. Uniqueness of Boolean multilinear representatives gives a contradiction. This argument has no entry-degree assumption and uses arbitrary, not necessarily symmetric, functions.

For one active row this is sharp. Partition the expansion into monomials of $w$-degree $\le\lfloor r/2\rfloor$ and the remainder, which has $z$-degree $\le\lfloor r/2\rfloor$. Use the first sum to define $G(0,z,\lambda)$ via $w=z+\lambda$ and the second to define $G(1,w,\lambda)$ via $z=w+\lambda$. Both degrees in $\lambda$ are then at most $\lfloor r/2\rfloor$. The other starting bit follows by the shift involution.

A related bound for the original row-polynomial question is that the slope must be at least two. Already in one variable, if the degree is less than $2^{2h-2}$ for $h\ge2$, index the coefficients by subsets of $2h-2$ binary positions. The original constant is zero and the constant after translation by one is one. By the gap condition all coefficient subsets have size at least $h$ when nonzero. For each nonempty $T$ of size at most $h-1$ the sum of coefficients for supersets of $T$ is zero, by expanding the translate over $\mathbb F_2$. Thus the weighted sum evaluating any polynomial of Boolean degree $\le h-1$ on the coefficient subsets gives its value at the empty set. But $\prod_{j=1}^{h-1}(1+x_j)$ is one at the empty set and zero on all subsets of size at least $h$. This contradiction gives $\log_2\deg P\ge2h-2$. Taking $h$ arbitrarily large rules out a smaller slope with fixed additive constant.

These two barriers concern the specified ingredients. They do not bound replacement on sums of many source terms, a different query dictionary, or the communication of general PIR. Even in this design framework they give no matching lower bound on the number of distinct extensions used.
