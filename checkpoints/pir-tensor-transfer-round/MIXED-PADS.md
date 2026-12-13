# What if one changes every rectangular pad distribution?

We remove both independence of the pads and the special-pad assumption from the large-alphabet rank test in [RECTANGLE](RECTANGLE.md). This is an obstruction to recursively reimplementing **the specified local scalar readouts** or to saving the actual upload by any local representation of the two tables. It also gives a reason to try genuinely joint readouts. It is entirely in characteristic two.

## 1. Cost of the mixed entries on honest pairs

Use the full grid $K^s$ with $K=\mathbb F_q$, $q=2^g$, $N=q^s$. Suppose the server views determine the objects $(u,Y)$ and $(v,B)$ of RECTANGLE. Fix any database. Suppose at every target $x$ the following holds except with probability $\eta$:
$$
                    u+v=x,\qquad Y=B+\delta(u,v),                 \tag{1}
$$
where the $ij$ cell of $\delta$ has coefficients $u_i^a v_j^b$ at $Z_i^a W_j^b$ for $0\le a,b<q$. No assumption on the sampling of these objects is made. Let $\zeta_L,\zeta_R$ bound the pairwise TVs of the **entire individual views**, and $\kappa=\eta+\zeta_L+\zeta_R$. The reference views below use one arbitrary fixed target.

**Claim.** At each server the entropy of the reference object is at least
$$
                    B_0(1-12\kappa),\qquad B_0=s^2(q-1)^2
$$
in bits. This bounds the cumulative incoming bits at a deterministic server, including all message boundaries and flags, even if there are many rounds and the table is generated only implicitly. With local coins one must count them too unless one separately proves a conditional entropy bound. This applies also to local methods based on feedback. The entropy conclusion needs only (1) and the privacy bound.

Let $\nu,\mu$ be the laws of the two reference objects, left and right. For every $x$, the pushforward of $\mu$ under (1) has TV at most $\kappa$ from $\nu$, by the triangle inequality and the real coupling. The map is invertible, so the reverse claim holds. Averaging over $x$ gives that each reference **share** marginal is within $\kappa$ of uniform. Change these marginals to uniform, keeping their conditional array laws $\nu_u,\mu_v$, extending the laws arbitrarily at zero mass. The loss is at most $\kappa$ on each side. Averaging the resulting comparison over $x$ gives, for independent uniform $u,v$,
$$
                  \mathbb E\,{\rm TV}(\nu_u,\mu_v+\delta(u,v))\le3\kappa .          \tag{2}
$$
Take fixed positions $i,j$ and fixed nonzero elements $z,w\in K$. Use the four comparisons at the rectangle with $u'=u+z e_i$, $v'=v+w e_j$. Every corner is marginally uniform on the pair. Thus the average TV between $\nu_u$ and itself shifted by the sum of the four $\delta$'s is at most $12\kappa$. For the right one can start instead at $\mu_v$. Only one cell changes. In that cell the pure coefficients are zero and the mixed coefficients form the outer product
$$
       ((u_i+z)^a+u_i^a)_{1\le a<q}\;\otimes\;
       ((v_j+w)^b+v_j^b)_{1\le b<q}.                              \tag{3}
$$
Here and below, a function $t^0$ at $0$ is 1.

For each fixed pair $u,v$, these $B_0$ shifts are a binary basis of a fixed subspace $\mathcal H$, independent of $u,v$. To see this, in a single cell the $q-1$ vectors on each side are even independent over $K$. This follows by subtracting a single base row in the square Vandermonde matrix before removing the constant column. In each cell impose zero pure entries and the relations
$$
             z_{[2a],[2b]}=z_{a,b}^2, \quad 1\le a,b<q,
$$
where $[l]$ denotes the representative in $[1,q-1]$ modulo $q-1$. On a doubling orbit of length $d$ the first entry must lie in $\mathbb F_{2^d}$, since $d\mid g$. All others are determined. Thus the space has binary dimension $(q-1)^2$ and includes every shift (3). These conditions define $\mathcal H$ on the whole table.

At each $u,v$ extend the shift basis to a binary basis of the array alphabet, and apply the chain rule to a sample from $\nu_u$ in this basis. The entropy of each of its first $B_0$ bits conditional on **all other bits** is at least 1 minus TV to the corresponding single-bit translation, by the chord bound on binary entropy. Thus averaging (2) and the four-corner comparisons gives $\mathbb E_u H(\nu_u)\ge B_0(1-12\kappa)$. For the original reference law, the same proof with the law of $u$ unmodified costs at most another $B_0\kappa$ if done by a direct TV comparison. To obtain the stated constant, work with the **joint measures before marginal normalization**. Let $n_u=N\Pr_\nu[u]\,\nu_u$, $m_v=N\Pr_\mu[v]\,\mu_v$, and take TV to be half the $\ell_1$ distance on these finite measures. Then (2) holds with $n_u,m_v$ and bound $\kappa$, directly by averaging the original comparison. The four-corner argument gives total cost $4B_0\kappa$ with the correct marginal weights. In particular the stated bound holds, also for $\mu$. There is no claim of conditional privacy after fixing a share.

One further consequence will be useful. If $\widetilde\nu$ is the joint law with $u$ uniform and arrays $\nu_u$, then
$$
 {\rm TV}(\widetilde\nu,\widetilde\nu+{\rm Unif}(\mathcal H))\le6B_0\kappa.          \tag{4}
$$
The shift affects only the array, independently. For each $u,v$ average over independent choices of including each basis vector with probability $1/2$ and use the triangle inequality. The uniform law on $\mathcal H$ is the same for every basis. The same statement holds on the right. The estimate (4) need not be small for arbitrary statistical error. The entropy claim has no factor $B_0$ in its fractional loss.

## 2. Surviving rank in **every coset**, not just with independent constants

A uniform element of $\mathcal H$ leaves all pure coefficients and all constants untouched. Thus the simpler large-field random-constant argument in RECTANGLE says **nothing** about a sampler using (1) with carefully chosen constants. We prove a stronger test.

Write $h$ for the smallest power of two strictly above $s$ and assume $q\ge 8h^5$. Let $P$ be **any multilinear** polynomial satisfying the two formal conditions in RECTANGLE. In particular it need not use a particular order or even the minimum total degree. Put
$$
 \mathcal D=\{d\ge0:|d|<s\},\qquad D=|\mathcal D|=\binom{2s-1}{s}.
$$
For each fixed $u$ and arbitrary base array $Y^0$, if $Y$ is uniform on $Y^0+\mathcal H$, the map from field databases to the local function $v\mapsto L_X(u,Y;v)$ in (2) of RECTANGLE has expected rank at least
$$
                                (1-s^2/q)D.                       \tag{5}
$$
It suffices even to test the output coefficients in $\mathcal D$. The symmetric result holds on the right. The following proof tracks the actual Frobenius-conjugate coefficients required by the bit masks.

Put
$$
             \ell=h+1,\qquad R=2h^2,\qquad M=s(R+\ell)+s-1 .
$$
Then $M<3h^3<q/R$, $\ell s+s-1<R$, and $\ell>s$. In each cell perturb the array on the orbit of $(R,\ell)$ by setting the increments at $([R2^j],[\ell2^j])$ to $c_{ij}^{2^j}$, $0\le j<g$, with an independent uniform $c_{ij}\in K$. This orbit has length $g$ because $R$ is a power of two. The variation belongs to $\mathcal H$. One may freeze all other orbits at arbitrary offsets. Among entries with **both** exponents at most $M$ only genuine, unreduced pairs $(R2^j,\ell2^j)$ can occur. Indeed before $R2^j$ wraps, the smaller exponent cannot wrap. After that, $2^j\ge q/R$ and the cyclic binary rotation of the odd $\ell$ contains the bit $2^j$. Its representative exceeds $M$. This explains the odd low bit in $\ell$. Replacing both exponents by arbitrary powers of two can introduce spurious small entries.

View the $c_{ij}$ as indeterminates for the rank calculation. For each $e\in\mathcal D$ form the nonzero multilinear polynomial
$$
 F_e(A)=[w^e]\frac{P((A_{ij}(1-w_j))_{ij})}{\prod_j(1-w_j)}.
$$
It is 1 at all ones, by the row condition. Let $A$ now be the constant entries of the frozen array. Choose **any** squarefree monomial $I_e$ with nonzero coefficient in $F_e(A+T)$, using indeterminates $T_{ij}$. The choice may be different for every $e$. Denote its row and column occurrence counts by $p_i$ and $q_i$ respectively, and $b_e=|I_e|$. Use the input field database with interpolating monomial $x^{d(e)}$, where
$$
                             d_i(e)=R p_i+\ell q_i+e_i .            \tag{6}
$$
These exponents are $\le M$ and the databases are distinct because of the separated ranges. Consider its output coefficient at $v^{e'}$, $e'\in\mathcal D$. There is no grid aliasing, since in (2) of RECTANGLE each exponent of $v$ is bounded by the corresponding index of the series coefficient, here $\le M$.

Every contribution of total $c$-degree $k$ spends $Rk$ powers of the $Z$ variables and $\ell k$ powers of the $W$ variables. In addition each factor of $v_j$ spends one $W_j$. Thus
$$
           (R+\ell)k+|e'|\le(R+\ell)b_e+|e|.
$$
In particular $k\le b_e$. If $k=b_e$, then $|e'|\le |e|$. For $|e'|=|e|$ there is no slack. All $Z$ powers come from the perturbed cells alone. All $W$ powers outside those cells are matched by $v$ powers. For some nonnegative row and column counts $p'_i,q'_i$ with multiplicities $2^j$ this forces
$$
                    R p_i+\ell q_i+e_i=R p'_i+\ell q'_i+e'_i .
$$
The right counts might initially be larger than $s$, so ordinary digit uniqueness alone would not be sufficient here. On the left $\ell q_i+e_i<R$, hence $p'_i\le p_i$ for every $i$. But $\sum p'_i=\sum p_i=b_e$. This forces equality coordinatewise, and now $\ell>s$ forces $e=e'$, $q'_i=q_i$. The leading matrix in this degree is triangular by increasing total output degree.

For $e'=e$ take the monomial $\prod_{ij\in I_e}c_{ij}$. It uses only the $j=0$ orbit increments (here $j$ denotes the doubling index). The input expansion must take $Z$-indices $R p_i$ and $W$-indices $\ell q_i+e_i$. Its binomial coefficient is 1 in $K$, since the two parts have disjoint binary digits. In the remaining factors we must use only constant array entries and the $v_j W_j$ terms of the denominators or their inverses. Consequently the coefficient is exactly $[T^{I_e}]F_e(A+T)\ne0$. This proves that the leading diagonal is nonzero. The determinant of this $D$-square minor is a nonzero polynomial of degree at most $\sum_e b_e\le Ds^2$.

For clarity, one does **not** need a field larger than $D$. At a point where a polynomial square matrix has rank loss $d$, its determinant vanishes to multiplicity at least $d$, by constant invertible row operations making $d$ rows zero at that point. For a nonzero polynomial of total degree $b$ the average multiplicity on a product of copies of $K$ is at most $b/q$. This follows by induction, taking degree $m$ in the last variable. At a fixed prefix differentiate the leading coefficient by a Hasse derivative of exact order equal to its multiplicity there and having nonzero value. Apply the same prefix derivative to the full polynomial, obtaining at that prefix a univariate polynomial of degree $m$. The initial multiplicity is at most the order spent plus the remaining univariate multiplicity. Sum and use the induction hypothesis with degree at most $b-m$. This proves (5). The right argument transposes the cells, exchanges the roles and uses $\bar P$.

## 3. Cost and limits

For the noninteractive query-only model, require each local message to let the client reconstruct **that role's specified scalar alone** given all client randomness, with error at most $\varepsilon$ for any fixed target and database. The local encoding may use unlimited computation and may be nonlinear, but the site must use just its object and independent coins, and the joint sampler is independent of the database. Additional independent public coins can be included if privacy is conditioned on them with the same bounds and the argument is averaged. Consider a uniform random target. By (1) and privacy, the law of the left object together with the other share is within $2\kappa$ of $\widetilde\nu$ times an independent uniform share. Indeed replace the other share by $x-u$, replace the left law at $x$ by the reference law, and normalize the share. On the right the same comparison applies. A scalar decoder using additional seed information can be replaced by the best predictor given the local answer and these two objects (local query and other share), on uniform databases. The omitted seed information is conditionally independent of the database and local coins given them. In the ideal experiment of (4) its average error is at most
$$
                   \tau=\varepsilon+(2+6B_0)\kappa.
$$
For $\tau\le1/2$ the entropy argument at the end of RECTANGLE therefore gives a width on **each** side of at least
$$
            (1-s^2/q)D-N(H_2(\tau)+g\tau)                         \tag{7}
$$
bits. For instance, if the errors and TVs are all at most $N^{-5}$ the second term is $o(1)$ in this parameter range. The auxiliary signed tests and derivatives use no nonuniform assumption on the genuine database bits. The information step is on honest uniform **binary** databases.

In particular $\log_2 C=\Omega(\max(g,s))=\Omega(\sqrt{\log_2 N})$ in this large-alphabet regime with the local scalar interface, even if all constants of the table and all correlations not required by privacy are changed. This is much larger than the hoped-for cost. The upload statement of Section 1 continues to hold for small fields, but the arbitrary-coset rank argument used in (7) needs room for the separated exponent ranges. For independent honest cells one can use Section 3 of RECTANGLE directly. A **different joint computation** whose two answers never separately implement the two old scalars, a distribution that changes the relation (1), or a data-dependent interaction used in place of the specified local readout is not subject to (7).

## 4. Exact check of the pivot

[The test](mixed_pads_check.py) verifies the binary mixed span at $q=4,8,16$ and works with actual truncated coefficients over $\mathbb F_{8192}$ for $s=3$. It includes the degree-nine perturbation and both roles. An instructive failure occurs if one first collapses the increments to $cC_{ij}$ for **one** variable $c$, then tries to read its leading coefficient from squarefree terms alone. In the fixed field encoding in [the log](mixed-pads.log) that prescription gives 760 where the correct value is 7115. A Taylor term using fewer cells may reach the same total degree through a Frobenius conjugate. The proof above takes a specified squarefree monomial in **independent** variables. For the separate one-variable computation the check retains the other terms too. These checks illustrate the need for that distinction and do not certify the asymptotic multiplicity estimate.
