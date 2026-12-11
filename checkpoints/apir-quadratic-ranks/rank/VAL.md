# The necessary denominator for a signed two-bank recursion

Let $x,z\in\{0,1\}^{n}$, $N=2^n$, and $H_{xz}=(-1)^{q_z(x)}$, with $q_z$ a Boolean polynomial of degree at most $d$ whose coefficients may be chosen independently for each column. Let $A,B$ be **integer-entry** matrices of rational ranks $r_A,r_B$. Assume

$$
A+H\circ B=\operatorname{diag}(s_x)
$$

as an exact integer identity. Here the two banks can be dense on every nontarget column and cancel only together. Scales $s_x$ may vary, vanish, or have either sign. For an integer $v\ge0$, let $J=\{x:s_x\ne0,\ v_2(s_x)\le v\}$ and $S(n,t)=\sum_{j=0}^{\min(n,t)}\binom nj$. Then

$$
|J|\ \le\ \min\{r_A+S(n,dv)\,r_B,\quad r_B+S(n,dv)\,r_A\}.
$$

**Proof.** Write the algebraic normal form of each $q_z$. On Boolean input its integer sign is the product over its supported monomials $x_T$ of $(1-2x_T)$. In this product keep terms that use the second summand in at most $v$ factors, obtaining an integer $K_{xz}$ congruent to $H_{xz}\pmod{2^{v+1}}$. This statement includes constant terms and $v=0$. Every column of $K$ has a multilinear representative of ordinary degree at most $dv$, since $x_Tx_U=x_{T\cup U}$. Its rational rank is at most $S(n,dv)$.

The integer matrix $A+K\circ B$ is congruent to the diagonal matrix modulo $2^{v+1}$. Restrict to $J\times J$ and divide each row $x$ by $2^{v_2(s_x)}$. All resulting entries are integers, with odd diagonal and even off-diagonal. Its determinant is odd, hence its rational rank is $|J|$. Entrywise product multiplies rational rank bounds, giving the first inequality. Entrywise multiplication of the starting identity by $H$ swaps the roles of $A,B$ and preserves all diagonal valuations. This gives the second bound.

**Sharp obstruction at the requested natural scale.** For a dyadic rank decomposition $I=L+H\circ R$ whose entries have a common denominator dividing $2^v$, take $A=2^v L,\ B=2^v R$. The new radius-two construction has $d=2,v=1$, so each side limited to $w$ rows must satisfy $w\ge\lceil N/(2+n+\binom n2)\rceil$. The interpolation-partition bound $\lceil N/(1+n+\binom n2)\rceil$ is within a factor $1+O(1/n^2)$ asymptotically (before rounding). This allows arbitrary scalar bank entries in $\frac12\mathbb Z$ and no partition assumption. For a constant denominator exponent and fixed $d$ the width must be $2^n/n^{O(1)}$.

If both widths are at most $2^{C a^2}$ with $a=\lceil\log_2(n+2)\rceil$ and all targets must have a common nonzero scalar, degree two requires
$$
v\ \ge\ n/4-O_C(\sqrt n\,a).
$$
Indeed for $2v\le n/2$, the elementary exponential-moment bound for $n$ fair signs gives $S(n,2v)/2^n\le\exp(-2(n/2-2v)^2/n)$. The rank inequality forces $S(n,2v)\ge2^{n-Ca^2}-1$. The same counting bound shows that for target-dependent scales only a vanishing fraction of targets can have valuation less than $(1/4-\epsilon)n$, for each fixed $\epsilon>0$. These are valuation bounds on the integral normalization, not bounds on its bit-generation complexity. Large dyadic scales are compatible with uniform polynomial time. The conclusion does not bound ranks over $\mathbb F_3$ alone, permits a separate characteristic-two protocol, and does not impose an integer denominator on a solver in other fields.

**Other target encodings and joint sums.** If the Boolean input features are arbitrary functions $\phi_1(x),\ldots,\phi_h(x)$ and the phases have Boolean degree at most $d$ in those features, replace $S(n,dv)$ by $S(h,dv)$ (or the actual rational span of their attainable monomials). For many terms $\sum_j H_j\circ B_j$ having a jointly diagonal integral sum, truncating each phase with the same $v$ gives $|J|\le\sum_j S(n,d_jv)\operatorname{rank}_{\mathbb Q} B_j$. Constant phases cost only their ordinary rank. The $H_j$ need not vanish individually off target. The bound applies if an actual protocol implies such a single diagonal identity. Local private normalization signs that depend on both the bank and the physical column cannot just be discarded to assert the identity.

**Higher-degree clean comparisons do not fix an exhaustive group menu.** Suppose an arbitrary private query permits local *Boolean* values $F_L-F_R=h(x)$ over $\mathbb F_2^m$ on every honest edge. The law of $F_L$ is the translate of the same target-independent law of $F_R$ by $h(x)$ for every $x$. Hence the latter law is invariant under the entire span of $h(x)-h(x_0)$. If that span has dimension $D$, each probability orbit has $2^D$ equal masses, and a fixed Boolean upload at either endpoint must contain at least $D$ bits. This holds even with nonlinear readout of the whole query. Sending two additive one-time-pad shares of $h(x)$ attains the dimension after an affine basis change. In particular supporting every degree-$d$ Boolean query on the full cube needs at least $S(n,d)-1$ bits per upload, however it is represented as a group: choose the vector of all nonconstant monomial values, whose affine span has that dimension by independence of Boolean monomials.

If a scheme sends one scalar per group and uses its joint clean Boolean comparison to distinguish the target within its group, up to arbitrary common row and column bit flips, its matrix of comparison values on a group of size $b$ has the form $I_b+\mathbf{1}u^\top+v\mathbf{1}^\top$. The row-difference span there has dimension at least $b-2$ (the global column flip disappears, the common row flip can remove at most one dimension). The upload bits are therefore at least $b-2$. A partition into $w$ such groups forces $(U+2)w\ge N$. Extending the clean-comparison alphabet to arbitrarily high Boolean degree cannot give quasipolynomial costs on *both* sides through this exclusive-group interface. Entangled joint outputs not having these clean Boolean values remain possible.

See `val_check.py` for exhaustive phase truncations modulo powers of two, the 32-label integer witness and a joint multiple-scale example. These checks calibrate the algebra; the asymptotic conclusions follow from the argument above.
