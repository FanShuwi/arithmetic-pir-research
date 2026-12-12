# Hidden words for the two schedules

Notation and the size bounds are in [PACKED.md](PACKED.md). This note proves the logical protocol. In particular, the late rule is iterated down to individual bits, including on words longer than the characteristic. All extension calculations in the following lemmas concern public tables of **coefficients**. A linear projection to the prime field fixing 1 is taken before a coefficient acts on native database elements. No containment between an auxiliary field and the database field is required.

## 1. Odd primes, the mask and the exact recurrence

Write $i$ for the requested index, $f$ for the zero-padded vector on $n$ bits, and $\chi_W(x)=(-1)^{\sum_{j\in W}x_j}$. Use the Walsh coefficients $\hat f(T)=2^{-n}\sum_z f(z)\chi_T(z)$. Sample $n$ fair bits $\alpha$ and put $u=i\oplus\alpha$. For every nonempty subset $W$ of a single initial grid block let $x_W$ be its parity on $\alpha$. For a physical frequency $T$, write $\mathcal W(T)$ for its nonempty intersections with the current blocks. Initially
$$
  f(i)=\sum_T\chi_T(u)\hat f(T)\prod_{W\in\mathcal W(T)}(1-2x_W).
$$
Expand the products. Each old term is of the form $A\,\chi_T(u)\prod_{j=1}^H x_{\gamma_j}$ with $A$ a fixed linear form in the database. A hidden word is the list of labels $\gamma_j$, with repetitions allowed.

The right query consists of $\alpha$ and the following masks. At each pass sample independent uniform $\beta_{W,\gamma}\in\mathbb F_p$ for **all** old labels and all nonempty subsets $W$ of a current block, plus $W=\varnothing$. The left query consists of $u$ and
$$
                  y_{W,\gamma}=\beta_{W,\gamma}+\chi_W(u)x_\gamma.
$$
Each trit or larger prime symbol, raw or translated, is sent in its usual binary spelling. The bits of each new **raw** mask become new labels. All old labels remain. This describes a map on whole tuples of prime symbols and initial bits. For each fixed target recover $\alpha$ from $u$, then recover the raw masks pass by pass. At each step all earlier true labels are available in this inversion. Thus this is a permutation of the complete uniform logical tape. Conversion to the binary spellings and adding the role preserve index-independent marginals. The server need not perform the inversion.

Consider an active term, suppress $A$, and choose $s$ of its $t=|\mathcal W(T)|$ intersections $W_1,\ldots,W_s$, in fixed order. Put $v_j=\chi_{W_j}(u)$, $T'=T\setminus\bigcup_j W_j$. For a sign tuple $\tau$ use
$$
 z(v)=\theta_0+\sum_j\theta_j v_j,\qquad
 Y^\tau_\gamma=\theta_0 y_{\varnothing,\gamma}
                       +\sum_j\theta_j\tau_j y_{W_j,\gamma}.
$$
Write $B^\tau_\gamma$ for the same expression in the raw masks. Thus $Y^\tau_\gamma=z(v\tau)x_\gamma+B^\tau_\gamma$. Here juxtaposition of tuples means componentwise product. Allow an auxiliary extension $K/\mathbb F_p$. Let $P$ be a polynomial in $H$ variables of degree at most $D$, equal to the product on the required centers. Use its homogenization $P^h(Z;Y)$ of degree $D$, including at $Z=0$. Set $\rho:K\to\mathbb F_p$ to any linear projection fixing 1. With public weights $\mu$ on the sign cube, require
$$
 \sum_w\mu(w)z(w)^D=1 .
$$
For every positive total shift degree $k$ appearing in $P(x+Z)$ at a true center, require
$$
 \sum_w\mu(w) Q(w) z(w)^{D-k}=0
 \quad\text{when }\deg Q<b.                                    \tag{3}
$$
Here $b$ is the desired number of blocks deleted in one pass. It is unrelated to physical width.

Restore the multiplier $A$ after projection. Use a **single** left accumulator for the contributions given by
$$
 G=\chi_T(u)\rho\left(\sum_\tau\mu(v\tau)
                  P^h(z(v\tau);Y^\tau_{\gamma_1},\ldots,Y^\tau_{\gamma_H})\right).
$$
It uses only the left query. To generate the children, for each $J\subseteq[s]$ form the polynomial
$$
 B_J(X)=2^{-s}\!\sum_{\xi,\tau}\!
 \chi_{[s]\setminus J}(\xi)\mu(\xi\tau)
 P^h(z(\xi\tau);z(\xi\tau)X+B^\tau(X)).
                                                               \tag{4}
$$
In (4) characters of sign tuples denote products of the specified signs. $X$ in the term multiplied by $z$ is the old word, and $B^\tau(X)$ is the list of raw linear forms for the word, each raw prime symbol written as the sum of its bit labels times powers of two. Project coefficients by $\rho$. On the actual tape this is the Walsh coefficient of the expression defining $G$ with $\chi_{T'}(u)$ removed, treating the selected signs as the virtual argument $\xi$. In particular the raw tuple is held fixed when varying $\xi$. The left server never needs the formal arguments of (4).

Indeed the $k=0$ part of the homogeneous expansion contributes the old hidden product only for $J=[s]$, since $\xi\tau$ runs over the cube as $\tau$ varies. For $k>0$, hold $\tau$ fixed and change $\xi$ to $w=\xi\tau$. All factors except the character, $\mu$, and $z^{D-k}$ are then constant in $w$. For $|[s]\setminus J|<b$ these errors vanish by (3). Consequently the old term equals the left contribution **minus** the sum of
$$
              A\chi_{T'\cup\bigcup_{j\in J}W_j}(u)\ \rho(B_J)(x),
              \qquad |J|\le s-b .
$$
Retain those negative terms by expanding in new hidden words. Terms with no hidden letters can be sent straight to the left accumulator. Inactive terms pass through. This identity is required only at honest label values. We may replace a retained polynomial by a polynomial agreeing on all honest prime labels **before** the next step. Each next homogenization and virtual substitution is then on this specified representative. We impose no Boolean or prime-field relations on a virtual variable inside a formal jet identity.

At termination the right endpoint sends the accumulated coefficient of each physical frequency of cardinality less than $T_0$, computed from $\alpha,\beta$ and the database. No virtual sign from an earlier pass remains. The client adds the left accumulator to the corresponding right coefficients multiplied by its known $\chi_T(u)$. This is bounded by (2) after padding and is correct for every seed.

## 2. Late rule, valid in all odd characteristics

Take $b=1,\ s=T_0,\ D=H,\ P(Y)=\prod_jY_j$. Ignore a term with $H=0$ as above. Choose $\theta_0=0$ and weights so that $z$ is injective on the $s$-cube. If $p>2^s$ take $1,2,\ldots,2^{s-1}$ in the sense of successive powers of two. Congruence of the sums implies congruence of the corresponding binary masks since 2 is invertible. Otherwise use a basis in $\mathbb F_{p^s}$. Choose $H+1\le2^s$ different sums and take the leading-coefficient functional on their interpolation polynomials of degree at most $H$, extending by zero elsewhere. It extracts $z^H$ and kills **all** lower powers on that support. This is (3) with the constant test, even for $H\ge p$. The selected sign count can remain fixed throughout the late epochs since (4) now produces words of length at most $H$. The cost is more passes, which is why we separate the two schedules.

## 3. Large odd prime front

Apply the [periodic-correlation lemma](../../apir-bpp-revision/PERIODIC.md) with the auxiliary **size parameter** $n'=L^3$, without constructing a database of that size. Its available support limit is $m'=\lceil n'/2^{\lceil\log_2(\lceil\log_2(n'+2)\rceil^2)\rceil}\rceil$, of order $L^3/\ell^2$. In particular all active $t=O(L^2)$ fit below $m'$. For $t\ge C\ell$ it supplies $s\le t$, $d+1\ge t/8192$, $d\ge1$, linear $z$, and moments annihilating degrees less than $D-d$ against all tests through degree $d$, as long as $2d\le D\le 6m'$. Take $b=d+1$, $D=H+2d\le 6m'<p$ for sufficiently large $L_0$. Thus every denominator used for the public tables survives. This is a use of the archived bound at a smaller input parameter, with a potentially much longer bit string than in that checkpoint.

For clarity the Boolean flat polynomial for this step is obtained by writing
$$
 \sum_{k=d+1}^{2d+1}\binom{2d+1}k Y^k(1-Y)^{2d+1-k}
                  =\sum_{j=0}^d (A_j+B_jY)(Y^2-Y)^j .
$$
Multiply the $H$ copies and truncate to total index at most $d$. The omitted terms vanish through order $d$ at every Boolean center since each factor of $Y^2-Y$ vanishes there. The full product is constant through order $d$ at those centers by the two binomial tails. Thus all positive $k$ have $k>d$, as needed in (3). This is the flat product in [the earlier protocol](../../apir-bpp-revision/PROTOCOL.md). The hidden length grows by at most $2d$. Public coefficients can be reduced in $\mathbb F_p$ or generated by solving the guaranteed moment system there.

## 4. Small odd prime front

For $p\le L^3$ and $t\ge C p\ell$, put
$$
 r=\left\lfloor t/(p-1)\right\rfloor,\quad s=(p-1)r,\quad
 b=\lfloor r/128\rfloor,\quad D=p^r-1.
$$
Take a basis $e_j$ of $K=\mathbb F_{p^r}$, group $s$ selected signs into $r$ groups of $p-1$, and use
$$
 z(v)=\sum_{j=1}^r e_j\sum_{i\in G_j}(1-v_i),\qquad
 \mu(v)=-\prod_{i=1}^s v_i .
$$
The affine offset uses the empty-set masks. Each group tests exactly whether all its signs are $+1$, since the number of negative signs is between 0 and $p-1$. Thus $z^D=1-[v=\boldsymbol1]$ and the normalization is 1. If $s_p(k)$, the base-$p$ digit sum, is at least $b$, then $s_p(D-k)=s-s_p(k)\le s-b$. On actual signs every Frobenius power of $z$ is affine, so $z^{D-k}Q$ has degree less than $s$ for the tests in (3). Its signed sum is zero. This uses the full parity character, including over the auxiliary field.

Take $P$ from the [gap lemma](GAP.md) with this $b$ and $H$. For $C$ sufficiently large its ordinary degree is $<p^r$, since $32b+3\lceil\log_2(H+1)\rceil+8\le r$. Every positive shift that can occur meets the digit-sum test. The entry degree is at most $H+(p-1)(16b+4)$. In (4), expand a power by its base-$p$ digits and move Frobenius powers onto its public coefficients only, using the prime-valued old and fresh letters to **choose a representative on those letters**. The resulting ordinary length is bounded by the entry degree, even for repeated labels and even though the original degree can be exponential. Thus the growth is $O(t)$ and the support drop is at least $t/(512p)$. In particular the increasing ordinary degree is not paid in the next hidden length.

## 5. Binary case

Use the additive design instead of signs. For a padded record index $z$, let $\lambda_A=[z|_A=i|_A]$. Start with $\lambda_{[n]}y_\varnothing$. A term is now $\lambda_A\prod_j y_{u_j}$ with a coefficient in the prime field. Under simultaneous translation $y_u\mapsto y_u+\lambda_u$, the starting finite difference is $[z=i]$. For a current term $A$ meets $t$ blocks in disjoint nonempty pieces $B$. They are whole blocks of the refined grid restricted to the physical $n$ positions, because one only drops previous blocks. Set
$$
 \alpha=\sum_B e_B(1-\lambda_B),\qquad
 \zeta_j=\sum_B e_B(y_{u_j}-y_{u_j\cup B}),\qquad D=2^t-1
$$
in $\mathbb F_{2^t}$ with basis $e_B$. The vector $\alpha y-\zeta$ is invariant and $\alpha^D=1-\lambda_A$. Early use $b=\lfloor t/128\rfloor$ and the [gap lemma](GAP.md) for $p=2$, of degree at most $D$ by the same cutoff. Late use $b=1$, $P(Y)=\prod_j Y_j$, of degree at most $D$ since $t\ge T_0$. In either case add the invariant
$$
     \sum_\gamma P_\gamma\,\alpha^{D-|\gamma|}(\alpha y-\zeta)^\gamma.
$$
This includes $\alpha=0$, with constant powers evaluated as 1. On actual bits the old term plus the constant-shift part of the invariant is just the hidden product. In every remaining term of shift order $k$ the factor $\alpha^{D-k}$ uses at most $t-b$ pieces by binary digit sum. Products of matching indicators are indicators of unions. Hidden length grows by at most $16b+4$ early and by zero late, since the two factors from each split power use disjoint digits when the binomial coefficient is odd. Frobenius reduction is on actual bits and public coefficients. Project the coefficients to the prime field as before. The difference is preserved for every possible pair of matching tables. Terms with $H=0$ may be omitted here because their difference is zero.

For each required $u$ send a table of $2^{|u|}$ independent fair bits to the left. Send its translate flipping exactly the slot $i|_u$ in every table to the right. Each whole marginal is uniform. On a record $z$ the label $y_u$ means the entry indexed by $z|_u$. Group the final design as $\sum_A\lambda_A H_A(y)$. Each endpoint sends, for every terminal $A$ and assignment $c$, the native element
$$
                 \sum_{z:z|_A=c} f(z)H_A(y(z)).
$$
The client takes the two sums at $c=i|_A$ and forms their difference. This proves the bound (2) and recovery over every binary extension.

## 6. Local generation bounds

When $p\le L^3$ all auxiliary field degrees, label lengths and digit counts here are $L^{O(1)}$. Irreducibles can be obtained by exhaustive testing, including trial polynomial division. Large-field exponents are encoded by their digits and only powers with bounded digit sum are expanded. The gap construction, the signs, projections, expansions and Fourier transforms therefore use $2^{L^{O(1)}}$ operations per old term, up to polynomial factors in $n$ and choices of mask bits. For $p>L^3$, one can solve for the rational or prime-field moments with the archived integer weights or find them by the same deterministic procedure in the periodic lemma. In its large-parameter use here the integer weights have bit sizes polynomial in $L$. Solving a moment system on $O(L^2)$ signs fits the same cost. The late Vandermonde extension is only needed for $p\le2^{T_0}$, hence also with bit cost bounded by $L^{O(1)}$. When $p$ is large, conversions of known bit representations have at most $n+1$ summands. This adds $2^{L^{O(1)}O(\log(n+2))}$ in the crude branching estimate. The count in [PACKED.md](PACKED.md) covers these factors along entire paths.
