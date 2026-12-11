# Native characteristic-three row tests

Two distinct calculations concern endpoint answer functions. The lowering calculation applies to a ternary version of a single Ragavan pass. The second calculation applies to any given family of endpoint integer rows, including rows one might try to transmit as sums of Teichmüller lifts. The results have different hypotheses.

## Signed macro lowering

In the public binary lowering, Ragavan §5.2, Lemmas 5.5–5.6 and Proposition 5.7, the reply selectors are Boolean, the row variables are Boolean, and the difference is translation by the vector of selector products. Here keep Boolean selectors and change all row variables to independent **trits**. Let the shift be $y_u \mapsto y_u+s\lambda_u$, with $s=1$ or $-1$ global, where $\lambda_u=\prod_{p\in u}\lambda_p$. We work as functions of the true selectors and table variables on that domain, and use formal translation of the row polynomial as specified below.

For a term $\tau=\lambda_a\prod_i y_{u_i}$, let $r=|a|$ be even and partition $a$ into $m=r/2$ pairs $B$. Choose an $\mathbb F_3$-basis $e_B$ of $K=\mathbb F_{3^m}$ and write $Q=3^m-1$. Put
$$
 d_B=2-\sum_{p\in B}\lambda_p,\quad
 \alpha=\sum_B e_Bd_B,\quad
 \zeta_i=\sum_B e_B(2y_{u_i}-\sum_{p\in B}y_{u_i\cup\{p\}}),\quad
 \xi_i=\alpha y_{u_i}-\zeta_i .
$$
Here $d_B=0,1,2$ is the number of missing Boolean selectors. Thus $\lambda_a=1-\alpha^Q$. Boolean idempotence gives $\lambda_{u_i\cup\{p\}}=\lambda_p\lambda_{u_i}$ even for $p\in u_i$; consequently shifting $y$ changes $\zeta_i$ by $s\alpha\lambda_{u_i}$. Both $\alpha$ and $\xi_i$ are invariant.

Let $P(Z)=\sum_\nu c_\nu Z^\nu$ have degree at most $Q$. Require, *for all* $b\in\mathbb F_3^D$, that the constant term of the formal polynomial $P(Z+b)$ is $\prod_i b_i$, and its nonconstant terms have base-three digit sum of total degree at least $h$. Define
$$
 I=\sum_\nu c_\nu\alpha^{Q-|\nu|}\prod_i\xi_i^{\nu_i},
 \qquad \widehat G=\tau+I .
$$
Adding $I$ preserves either signed difference. Homogenization and evaluation at $Z_0=\alpha, Z_i=-\zeta_i, b_i=y_{u_i}$ express $I$ as
$$
 (\prod_i y_{u_i})\alpha^Q+
 \sum_{\nu:\operatorname{wt}_3(|\nu|)\ge h}
 [Z^\nu]P(Z+b)\,\alpha^{Q-|\nu|}(-\zeta)^\nu .
$$
The first term cancels the negative part of $\tau$, leaving the entry product. The other terms have selector degree at most $r-h$: the base-three digits of $Q-n$ are complements, so their sum is $r-\operatorname{wt}_3(n)$, and each $\alpha^{3^l}$ is affine-linear in the Boolean selectors. From the original invariant expression and trit Frobenius $y_u^{3^l}=y_u$, each term uses at most the larger of $D$ and the maximum $\sum_i\operatorname{wt}_3(\nu_i)$ over $P$'s terms; each entry comes from $u_i$ or $u_i\cup\{p\}$. The two bounds apply to the same reduced polynomial by uniqueness of interpolation on the product of Boolean and ternary domains. Here the unique exponents are 0,1 on a selector and 0,1,2 on a table entry. Repeated row labels use the actual ternary function ring: $y_u^2\ne y_u$ in general. Project coefficients by any $\mathbb F_3$-linear projection $K\to\mathbb F_3$ fixing one. For odd $r$, keep a single selector as an outside factor and run the argument on the remaining $r-1$, provided the degree bound holds with the smaller $Q$. An alternative pairing with one singleton only gives the automatic degree bound $r+1-h$.

If macro selectors count as single positions but each equals the product of an entire physical block, this proof is performed on those macro selectors. Splitting each remaining macro into two child positions at a schedule boundary at most doubles the number of macroselectors in the represented answer set. The already-created query labels are sets of physical positions and do not change. At any subsequent pass a query label can acquire one current block. Under the dyadic schedule of ../codes/TERNARY.md, each ancestor contributes at most a fixed number of added blocks per scale, so the total physical width is $O(a^2)$ and the number of available unions is at most $n^{O(a)}$. This verifies both factors in the table upload. For odd block count $t$, the singleton version removes at least $h-1$ positions; the threshold schedule uses $h$ proportional to $t$ and absorbs the one-position loss. Substituting a product into a Boolean selector is exact, including repeated copies in the input word. It gives no idempotence rule on a trit table value. If the invariant is written with $\zeta_i-\alpha y_{u_i}$, the translated point is $-b$ and $I$ must receive the factor $(-1)^D$.

Once a global design for $+1$ satisfies $G(\lambda,y+\delta)-G(\lambda,y)=\prod\lambda_p$ everywhere, $-1$ gives the opposite result by applying the identity at $y-\delta$. Thus a joint exact fair-bit slot permutation producing either nonzero displacement is sufficient; every coordinate in the entire table family must share that multiplier. Ragavan's original binary cycle lift (Lemma 4.7) uses two equal cross-term sums adding to zero. Those sums add to twice their common value in characteristic three. The macro schedule in ../codes/TERNARY.md starts from the single term $\lambda_{[n]} y_\varnothing$ and avoids this cycle lift. The one-pass identity alone does not supply the ternary row polynomials or their uniform enumeration.

## Short normalized rows imply an opaque-field compiler

Fix a genuine target and seed. Combine both endpoint matrices over $\mathbb F_3$ into $A$, of ordinary rank at most $r$, and write its columns $a_j$. The matrices on each endpoint are public poly-time functions of its own query. Assume that at every edge the row span contains a vector $c$ with $c_i=1$ and support at most $k$. This is an existential condition with the same bounds at every edge. The following makes the witnesses effective with polynomial losses.

Greedily represent $a_i$ by a basis of the remaining non-target columns and remove just the nonzero support of the expression. Each support has at most $r$ columns. Every expression intersects $\operatorname{supp}c\setminus\{i\}$ since a linear functional witnessing $c$ takes value 1 on $a_i$. These supports are mutually disjoint. After at most $k-1$ removals, solve the consistent system for a functional normalizing $a_i$ and vanishing on the remaining columns. Its row $c'$ has weight at most $K'=1+r(k-1)$. All operations are deterministic linear algebra over a fixed field on matrices explicit from the full client seed. No minimum-weight codeword search is required.

Choose $d=\max(1,\lceil\log_3 N\rceil)$. A deterministic polynomial-time generator finds an irreducible polynomial of degree $d$ over $\mathbb F_3$ by testing the $3^d=O(N)$ candidates. In $E=\mathbb F_{3^d}$, fix distinct tags $t_1,\ldots,t_N$. Each server sends its original linear rows $L$ weighted by the tags $t_j^v$ for $0\le v<K'$, i.e. the vector of native scalars giving
$$
 \sum_j L_j t_j^v x_j\quad\text{in }R=F\otimes_{\mathbb F_3}E .
$$
An element of $R$ costs $d$ elements of $F$, regardless of the extension degree of $F$. Only the public $E$-coefficients are decomposed in a basis. From the edge's $c'$, the client computes
$$
 P_i(Z)=\prod_{j\in\operatorname{supp}c'\setminus\{i\}}
 (Z-t_j)/(t_i-t_j)\in E[Z] .
$$
The only inverses here lie in the small public field $E$, units also in $R$ when $R$ splits. Contracting by the witness row coefficients and then the coefficients of $P_i$ yields $x_i\otimes1$. Read its coordinate along basis element 1. Deterministic field arithmetic for masks, Gaussian elimination and Lagrange coefficients can all be done on trit encodings via Boolean circuits. Scalar data wires use only linear operations with these query-dependent coefficients. Uploads are unchanged, and the length of each download is at most $dK'$ times its previous row count (pad to a public worst-case bound). All seeds have zero error, and privacy of both entire queries is inherited. If $r,k$, endpoint row counts and upload lengths are $2^{O(a^2)}$, then each new message is $2^{O(a^2)}$. No success claim on the original query pool follows without a uniform bound on these support sizes.

## Generalized divided powers give a necessary sparse-row test

Consider the following different proposed native repair on the same endpoint integer rows. For each row $C=(c_j)$, transmit *all* $t$ coordinates of the truncated 3-typical Witt linear sum $\sum_j c_j[x_j]$, with $[x]=(x,0,\ldots,0)$. Coefficients $c_j$ are integers depending only on the local query. A single decoder may process all the unrecombined coordinates jointly by AIS arithmetic and zero-tests.

Let $K_0=\mathbb F_3(x_1,\ldots,x_N)$. If such a fixed-size circuit recovers $x_i$ over every finite extension for the fixed seed, its generic branch gives a rational identity over $K_0$. Indeed each nonzero test or denominator on the generic branch defines a nonempty Zariski-open restriction. If the identity failed then the product with its discrepancy numerator would be nonzero and would have a nonzero evaluation in the algebraic closure; the finitely many coordinates of that point belong to one finite extension. Thus $d x_i$ must lie in the Jacobian row space over $K_0$.

Write $Y_j$ for the integral Witt coordinate polynomials of one row. For $s<t$ the exact ghost identity before any reduction is
$$
 \sum_{l=0}^s3^l Y_l^{3^{s-l}}=\sum_j c_j x_j^{3^s}.
$$
Differentiate in characteristic zero, divide both sides by the common $3^s$, then reduce the resulting integral coefficients mod 3. One obtains
$$
 \sum_{l=0}^sY_l^{3^{s-l}-1}dY_l
   =\sum_j \bar c_j x_j^{3^s-1}dx_j .
$$
Its coefficient on $dY_s$ is one. Thus the whole generic Jacobian row space is exactly the span of $A\operatorname{diag}(x_j^{3^s-1})$ for $s=0,\ldots,t-1$, where $A$ stacks all integer rows reduced modulo three.

Let $M$ be the vector matroid of $A$'s indexed columns. The column matroid of the displayed Jacobian is the $t$-fold union of $M$. To see this, expand any specified square minor along the $t$ row blocks. Assigning columns to the chosen rows of each block produces a monomial with exponent $3^s-1$ on just the columns assigned to block $s$. All assignments have different multivariate monomials, including when $s=0$, and the coefficient of a given assignment is up to sign the product of its ordinary minors. Hence a set of columns is independent exactly when it is the disjoint union of $t$ ordinary independent sets.

If $dx_i$ lies in the Jacobian row span, its $i$-th column must increase rank when added to all other columns. Write $D=[N]$. By the matroid-union rank formula $r_t(D)=\min_{S\subset D}(|D\setminus S|+t\operatorname{rk}A_S)$, choose a minimizer $S\subseteq D\setminus\{i\}$ for that smaller ground set. Adding $i$ externally raises the objective by one, and since rank rises by one this achieves the minimum on $D$. If $a_i\in\operatorname{span}A_S$, adding $i$ internally gives a still smaller value, a contradiction. There is therefore a normalized ordinary row vanishing on $S$. Its support is at most $|D\setminus S|\le r_t(D)\le tr$. This proves that even an arbitrary joint uniform decoder of the endpoint Witt coordinates must satisfy the sparse-row condition. Combined with the deterministic compiler above, successful short Witt answers on fixed row families would imply an opaque-field linear scheme of the same asymptotic log-width. It does not follow that sparse ordinary rows suffice to decode the original Witt replies; the compiler makes different replies.

For a boundary example on one edge, use $C_L=(1,\ldots,1), C_R=C_L+3e_i$. Over the integers their difference is exactly $3e_i$. The reduced column matroid is rank one with $N$ parallel columns, whose $t$-fold union is the uniform matroid of rank $\min(t,N)$; a coloop requires $t\ge N$. In particular access to all lower coordinates of *both* transmitted Witt sums, despite a constant bad scalar of exactly 3, cannot make this family of answers uniformly recover the input for $t<N$. This example concerns that input-output interface on one edge. It is not an edge claimed present in the archive or a PIR lower bound. For a fixed field separately, inverse Frobenius is a legitimate finite function, and the uniform-in-extension conclusion must not be read as an information-theoretic impossibility on a single field.

If only results from spoiled combinations are kept, e.g. $3^v[x_i]$ with $v>0$, every coordinate lies in $K_0^3$, since over characteristic three $3[x]=(0,x^3,0,\ldots)$. A set of $k$ common auxiliary rational database functions $f_1,\ldots,f_k$ adjoined to $K_0^3$ generates an extension of degree at most $3^k$. Any method that uses only such spoiled combinations and this same common side information to recover *all* independent $x_i$ needs $k\ge N$, as $[K_0:K_0^3]=3^N$. This last argument requires common side information; it does not apply to arbitrary query-dependent side information.

## Reproduction

Run `python check.py` from this directory (Python 3 and SymPy). The code checks the gap-two polynomial and signed identity by all selector/table evaluations for a single four-selector term, checks nine signed ghost derivative identities symbolically, and exhausts native interpolation on a three-element support in the split algebra $\mathbb F_9\otimes\mathbb F_9$. General statements above use proofs, not these cases. In particular, no bound on the maximal sparse-row support for the archived binary query scheme was established here.

Background sources: [Ragavan, §5.2](https://arxiv.org/abs/2612.01006), [Dotto et al., Witt polynomials and ghost homomorphisms](https://doi.org/10.1112/plms.70047), [matroid union rank formula, Corollary 9](https://www.researchgate.net/publication/45927134_Covering_a_Graph_by_Forests_and_a_Matching).
