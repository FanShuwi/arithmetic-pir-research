# A full-design obstruction that does not isolate a source term

Let $w$ be the number of matching bits, $N=2^w$, $a=\log w$ (rounding affects none of the leading constants). Consider the binary identity
$$
 L(x,Y)+R(x,Y+\delta(x))=x^{[w]}                                  \tag{1}
$$
for every $x$ and every mask $Y$. The coefficient functions of $Y$ are completely arbitrary. In an ordinary table design $\delta$ uses monomials on query sets and each endpoint is expanded in monomials on answer sets. We allow different endpoint functions. In particular these arguments do not require separate identities for any of the earlier terms. The results pertain to identities of the indicated form, not to general two-server PIR.

## 1. One end independent of the matching vector

Assume $R(x,Z)=f(Z)$, that every query direction coordinate has degree at most $k$, and that $L$ has point degree at most $r$ for each fixed mask. If $k<w$, then
$$
                               w\le 2^k r.                         \tag{2}
$$

For $s$ independent $w$-bit vectors $z_j$, consider
$$
 H(z_1,\ldots,z_s)= f\left(Y+\sum_{j=1}^s\delta(z_j)\right)
                              +\sum_{j=1}^s z_j^{[w]} .
$$
Fix all but one vector. By (1) the degree in the remaining vector is at most $r$ since the other shifts are just a new constant mask. Hence every squarefree monomial has degree $\le r$ in **each** block, and the total degree is at most $sr$. This argument is simultaneous over the blocks.

Partition the $w$ positions into $k+1$ nonempty groups. For $v\in\mathbb F_2^{k+1}$ take $z(v)$ equal to $X$ on groups enabled by $v$, zero on the rest, where $X$ is a vector of independent bits. The sum over $v$ of $\delta(z(v))$ is zero by the degree bound in $v$. Split the list into two halves of size $s=2^k$, and apply $H$ separately to each half. Their $f$-values cancel. Only the all-enabled vector contributes a full product, so their sum equals $X^{[w]}$. Neither half can have degree above $2^k r$, proving (2). More generally the proof applies if each query monomial omits a group, even if its own size exceeds $k$.

**Consequence with real dictionary costs.** Suppose the query and unshifted answer dictionaries are $\mathcal U,\mathcal A$, paying for all their bit tables, and put
$$
 C_0=1+\sum_{u\in\mathcal U}2^{|u|}+\sum_{A\in\mathcal A}2^{|A|}.
$$
Then $\log C_0\ge(1/4-o(1))a^2$. To prove this, if $\log C_0\ge a^2$ we are done. Otherwise every set has size $\le a^2$. Choose $m=\lfloor\sqrt w\rfloor$ coordinates uniformly without replacement, fix the rest to one and put $t=\lfloor a/2-3\log(a+2)\rfloor$. For large $a$, $m>2^t t$. If every set met the free coordinates in fewer than $t$ positions, the restricted identity would contradict (2). So every choice hits some set in at least $t$ positions. The probability for a fixed set is at most $\binom{\lfloor a^2\rfloor}t(m/w)^t$. The union bound gives
$$
 \log C_0\ge t\log(w/m)-t\log(a^2)=a^2/4-O(a\log a).
$$
This also applies if the direction coordinates are sums of the listed monomials, provided $C_0$ is actually charged. It does not count a sum of exponentially many monomials as that many uploads when they are implemented by a different, cheaper map.

This excludes an attempted shortcut from [Ragavan v2, Section 7.3](https://hexagonmath.org/pdf/2612.01006v2#page=71) that replaces the whole chain by one scalar shifted response and an arbitrary combined unshifted correction with the indicated table cost. It does not exclude Ragavan's many-server chain or a two-ended design with target-dependent selection on both sides.

## 2. Both ends may depend on the matching vector

Suppose the two point degrees in (1) are $r_L,r_R$. For **all quadratic or affine direction coordinates**, including arbitrary linear combinations and constants, one necessarily has
$$
 w< r_L+1+(r_R+1)2^{r_L+1},
 \qquad
 w< r_R+1+(r_L+1)2^{r_R+1}.                                  \tag{3}
$$
Here is the first bound. Take $p=r_L+1$ pivot positions and, outside them, disjoint groups $B_z$ of $r_R+1$ positions indexed by $z\in\mathbb F_2^p$. We argue by contradiction assuming enough positions. Fix remaining positions to one. Write $X$ for the variables in the union of groups. For every $z$ substitute $x=(z,X,\mathbf1)$. Choose a **common** mask $Y(X)$, independent of $z$, as follows. For each monomial of a direction coordinate:

* if it contains no pivot, use that monomial;
* if it contains a pivot and a group variable, it meets a unique group $B_b$. Use its value at pivot assignment $b$;
* if it contains no group variable and some pivot, use zero.

Add these choices in each coordinate. At $z$, $Y(X)+\delta(z,X,\mathbf1)$ has no dependence on $B_z$. All terms involving $B_z$ have cancelled. This is an algebraic substitution on honest mask identities. It does not require a server to see $z$ or to sample this mask distribution.

Sum (1) over all $z$. The left contributions vanish by degree in the pivot bits since $Y$ is common to the entire sum. Each right contribution has degree at most $r_R$ in $B_z$ and cannot contain the product of all group variables. The right-hand side has that product once, a contradiction. Interchange the two roles via $Y\mapsto Y+\delta(x)$ for the second inequality. Exactly the same proof works for a higher-degree family if no monomial touches a pivot and two different groups. More generally it suffices that its pivot monomial take the same value on the indices of all groups it meets.

With quadratic directions, put $C_A=1+\sum_{A\in\mathcal A_L}2^{|A|}+\sum_{A\in\mathcal A_R}2^{|A|}$. Restrict as in Section 1. If $\log C_A<a^2$, a choice avoiding $t$-fold hits gives $r_L,r_R<t$ and violates (3) for large $a$. Thus even the two answer dictionaries alone satisfy $\log C_A\ge a^2/4-O(a\log a)$. A stronger detail is that **each** dictionary separately satisfies the same leading lower bound if the other has maximum set size at most $a^2$: use (3) with a pivot count $t$, $a^2+1$ variables per group, and $t=\lfloor a/2-4\log(a+2)\rfloor$. The same union bound works.

## 3. Exact boundary of this substitution

For pivot bits $z$ and fixed chosen groups, split each direction coordinate by its squarefree support in $X$. The common $Y$ can eliminate all dependence on the group indexed by the current pivot assignment simultaneously iff for every nonempty support $E$ its coefficient as a function of $z$ takes equal values on all group indices touched by $E$. Necessity follows by comparing the coefficient of $X^E$ in $Y$ with each required value. Sufficiency follows by choosing that coefficient. This test combines all terms before testing compatibility.

For example a single cubic monomial $z_1X_aX_b$ for $a,b$ from different groups whose first index bit differs asks for two opposite values of the same coefficient. The test then fails. This is a counterexample to extending the *substitution*, not to a possible stronger lower bound, and is why (3) does not decide unrestricted two-sided designs. The positive construction in [UPPER](UPPER.md) uses larger supports. Neither (2) nor (3) uses adaptive flattening.
