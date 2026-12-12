# A finite set of shifts can force the contact bound

The extra hypothesis in [CONTACT.md](CONTACT.md) is automatic for certain sampler shapes with continuous native offsets. Here even the closures of the actual joint components can be disjoint. We allow arbitrary high degree and redesign of both banks.

Work in the same strict all-field model. Let $x$ range uniformly over $F^t$. For each target, suppose the sampler includes each of the shifts $x,x+v$, $v\in S_i\subset\mathbb Z^t$, on actual fair branches, for **all** $x$. The first and second marginal are each uniform when the shift is chosen independently of $x$, under any target-dependent law. The theorem needs full privacy of the protocol and places no conditional privacy requirement on arbitrary events. A common deterministic polynomial map on each role can be absorbed into its local bank. For a cost in $t$ it is the length of the transmitted mask that is being charged. The more general contact bound instead uses dimensions of the images.

Write $d,b$ for upper bounds on the generic Jacobian ranks at the two roles. Set $B=\binom{d+b}{d}$. Suppose for each marked $i$ the shifts lie in an affine space $L_i$ and are a determining set there for total degree at most $B-1$ over characteristic zero, meaning that a scalar polynomial of that degree vanishing on $S_i$ vanishes on $L_i$. Suppose all $L_i$ contain a common offset $v_*$. No sampled shift needs to equal $v_*$. Then
$$
 |T|\le\min\left\{d+b\binom{t+d}d,\ b+d\binom{t+b}b\right\},           \tag{1}
$$
where $T$ counts the marked indices. In particular at left rank one, the determining requirement is degree $b$, and the bound is $1+b(t+1)$. When $d$ is fixed and the sampler has this property at the physical right width, a positive fraction of marked indices gives the polynomial tradeoff of [CONTACT.md](CONTACT.md), with no upper bound on the formal degrees of the two contractions or banks. If one only knows a grid width $s$, one obtains either $\binom{d+b}{d}>s$ or (1), provided each grid has $s$ distinct axis values per axis. In particular $s$ can be specified from the physical interface before choosing either reply.

## The shift lemma behind the result

Let the constant field $k$ have characteristic zero. A polynomial of the form
$$
                  D(x,v)=\sum_{j=1}^h a_j(x) f_j(x+v)
$$
with polynomial $f_j$ and rational $a_j$ vanishes identically for $v$ ranging over an affine space $L$ if it vanishes identically in the generic $x$ at each member of a total-degree-$(h-1)$ determining subset of $L$. There is no degree restriction on the input polynomials.

Absorb the translate of $L$ into the $f_j$, change coordinates so that $L$ is the first $m$ coordinates, and put the other indeterminates into the coefficient field. Over that enlarged coefficient field take a basis $g_1,\ldots,g_l$ of the constant span of the functions $f_j$, $l\le h$. It suffices to prove the rows $(g_j(x+v))_j$ at the sample points span dimension $l$ over the field of rational functions of the remaining $m$ variables. Dependence among the original $f_j$ is therefore harmless. The cases $l=0$ and $m=0$ are immediate.

Choose the basis by the degree filtration so its leading homogeneous forms $G_j$ are independent over the coefficient field. Indeed in each degree choose independent representatives modulo the lower-degree subspace. The rows $(\partial^\alpha G_j(X))_j$ for $|\alpha|\le l-1$ have rank $l$ at a generic $X$. To see this, start from their order-zero row and add successive derivatives. A stall makes the row space stable under all partial derivatives, so its reduced echelon basis is constant by differentiating the pivot positions. A proper constant row space containing $(G_j)_j$ contradicts independence. Thus at most $l-1$ steps suffice.

Now put $x=X/z$ and multiply column $j$ by $z^{\deg g_j}$. For any $|\alpha|\le l-1$, combine the sampled rows by weights extracting coefficient $v^\alpha$ from polynomials in $v$ of degree at most $l-1$. These weights exist by the determining condition, also after extending the coefficient field. Divide this row by $z^{|\alpha|}$. Its constant term is exactly $(\partial^\alpha G_j(X)/\alpha!)_j$. Indeed before division the coefficient of $z^r$ has degree at most $r$ in $v$, and at $r=|\alpha|$ all contributions from subleading homogeneous terms have degree strictly smaller. Higher powers remain regular after division. The independent limiting minor gives the required rank for generic $x$. This proves the lemma.

## From generic membership to a common pair

Use physical rows from each Jacobian giving generic bases of sizes $d'\le d$ and $b'\le b$. At any fixed shift, the two arguments are individually generic, so these rows still span the two banks. For fixed $i$, let $k_i$ be the largest rank over sampled shifts of the stacked generic banks. Every $(k_i+1)$-minor of the augmented matrix
$$
                    [\,U(x)\ ;\ V(x+v)\ ;\ e_i\,]
$$
vanishes at all sampled shifts as an identity in $x$, using every-seed correctness and the strict Jacobian reduction. If the unit row is involved, expand first on that row. Every remaining determinant involving $a$ left rows and $c$ right rows expands as at most $\binom{a+c}a\le B$ products of a polynomial in $x$ with a polynomial in $x+v$. This also covers the minors not involving the unit. By the shift lemma every such minor vanishes identically on $L_i$. The original stack has rank at least $k_i$ at the generic pair there because some $k_i$-minor was nonzero at a sampled shift. Consequently the unit belongs to the joint span for the **generic** pair in this larger affine family.

Now apply the algebraic argument of [CONTACT.md](CONTACT.md) to these families and the common pair $(x,x+v_*)$. Its proof uses only generic membership and individual genericity at the pair. It does not require sampling from the enlarged family or preserving the stacked rank at that pair. This proves (1).

## Actual noncollapsing samplers

A $B$-by-$B$ Cartesian grid in a two-dimensional offset plane is determining by univariate interpolation twice. To avoid the easy all-target collision at a bad prime, choose a power of two $s\ge B$, take two independent uniform integers $j,k\in[1,s]$ using fair bits, and set
$$
                v=jv_i+(1+s!\,k)v'_i .
$$
Use separate copies of the requested incidence vector as $v_i,v'_i$. Since $\gcd(j,1+s! k)=1$, at least one block has nonzero slope in **every** characteristic at every actual seed. In characteristic zero no sampled pair lies on the common zero-offset diagonal. Different targets on the distinct incidence supports have disjoint sets of sampled offsets. All the original joint components are translated graphs. Thus applying just the common-pair hypothesis to those components would miss the example. The two marginal laws are individually uniform in every finite field.

For polynomial $s$ both generation and all integer computations are polynomial in $N$. The two-block cubic example in [CONTACT.md](CONTACT.md) works here too. For each of the polynomially many choices of the slope pair, use the extended Euclidean algorithm on the two cubes at circuit generation, and select the corresponding integers by the known fair bits. A literal dot product on each block uses the same argument on the slopes themselves. These are strict examples with the indicated actual grids.

For larger grids one may instead draw $j,k$ from $[1,s]$ with $s$ a power of two and use the slope pair $(j,1+j k)$. For each fixed $j$ there are $s$ different second coordinates, so we can interpolate along that coordinate first and then in $j$. The pair generates the unit ideal by $(1+j k)-kj=1$ over the integers. All size requirements here are polynomial in $\log s$ for constructing and reading the slopes, including the two-cube identity by the binomial expansion. Thus $s=2^N$, for example, only uses $2N$ extra fair bits, with no increase in transmitted width. One can also use the latter grid in the polynomial-size example. The theorem excludes a sub-square-root total with one Jacobian of generic rank one on this class, including with role-dependent alternatives. It does not show that either rank is forced to be one by the query graph.

## Sharpness of the shift lemma's sampling order

For $l$ terms in one variable, $\prod_{\nu=1}^{l-1}(v-\nu)$ has that many distinct zero shifts and is nonzero elsewhere. Substituting $v=(x+v)-x$ expresses it as $l$ separated terms. Thus the determining degree cannot just be reduced by one in the shift lemma. The binomial term count for minors may overestimate their necessary test size. No sharpness of (1) for arbitrary widths or unconditional lower bound is inferred.
