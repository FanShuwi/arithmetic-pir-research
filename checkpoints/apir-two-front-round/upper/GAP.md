# A prime-alphabet gap and a limitation of full mixed moments

This note records the characteristic-uniform details used in [LOCAL.md](LOCAL.md). The ingredients are Ragavan's flag interpolation and the archived [ternary argument, Section 1](../../apir-char3-round/codes/TERNARY.md). The second half also gives a test for an alternative multivariable extension of the BPP scalar moments.

## Shift gap

Let $p$ be prime, $H,b\ge1$, and let $s_p$ denote base-$p$ digit sum. There is a polynomial $P$ in $H$ variables over $\mathbb F_p$ with

* $P(x)=\prod_i x_i$ on all prime-field centers,
* the formal shift $P(x+Z)$ at every such center has no monomial of positive total degree $k$ with $s_p(k)<b$,
* $\deg P < p^{32b+3\lceil\log_2(H+1)\rceil+8}$, and $\sum_i s_p(\gamma_i)\le H+(p-1)(16b+4)$ for each of its exponents $\gamma$.

The construction takes $2^{\mathrm{poly}(p,H,b)}$ deterministic bit operations, independent of the native extension. Only $p\le L^3$ is needed here.

**Words.** Put $k_0=b-1,\ m=16k_0+\lceil 2\log_2(H+1)\rceil$. Use signed weights in $\mathbb F_p$ on words of length $H$, having at most $k_0$ blanks and remaining letters powers $p^j,\ 0\le j<m$. The total weight is one. For any nonempty set of specified nonblank letters whose sum $s$ has $s_p(s)\le k_0$, the total weight of all extensions is zero. This is a system over the prime field with at most $(m+1)^H$ unknowns and $1+(m+1)^H$ constraints.

Here is the existence argument to make the $p$-dependence precise. Over $\mathbb F_p$, the flag interpolation statement in the [cited proof](../../apir-char3-round/codes/TERNARY.md) remains valid with its same constant 256. It concerns evaluation at a point $x$ and $H$ covectors $\sigma$ on $\mathbb F_p^m$, on functions of reduced point degree $\le k_0$ and separately linear in the covectors. For a complete dual flag $E_j$, let $M=\max_j 2^{j/2}\#\{i:\sigma_i\notin E_j\}$. When $256^{k_0}M\le2^{m/2}$ the functional is a weighted sum of evaluations with at most $k_0$ covectors nonzero on their own point.

For clarity, the steps carrying the flag proof across alphabets are given here. At positive degree split a difference of evaluations along $w$ with $U\ge2$ detecting slots. Put $U'=1+\lfloor(U-1)/\sqrt2\rfloor,\ A=\lfloor(U-1)/17\rfloor,\ d=U-U'$, and $j=\lceil\log_{\sqrt2}(17M/(U-1))\rceil$. Use the initial profile $M$ for the whole splitting tree. The successive $j$'s strictly increase and are at most $m-7$. Prior perturbations belong to $E_j$, so at most $A$ current forms lie outside it. Choose $v\in E_j^\perp\setminus E_{j+1}^\perp$ and $\mu\in E_{j+1}$ with $\mu(v)=1,\mu(w)=0$, subtracting a suitable multiple of a detecting slot in $E_j$. Perturb each detector by $z_i\sigma_i(w)\mu$, with the $z_i$ Boolean. By multilinearity the difference is a polynomial in them. A coefficient involving at least $d$ variables replaces at least $d$ slots by multiples of $\mu$. It already has at most $U'$ detectors. On truncating these coefficients, the value at zero is a signed combination of values at weights between $d+A$ and $2d+A-1$. Indeed an alternating difference on a $d$-coordinate upward subcube is zero below degree $d$, so one can successively raise the lower weights. In the band split at $x+v$. The two new directions detect at most $A+\operatorname{wt}(z)$ and $A+U-\operatorname{wt}(z)$ slots. Both are at most $U'$, using $2d+A-1\le U'-A$. All of these are field identities with signs.

At a fixed flag level $j_0$, only final splits with $j\ge j_0$ can increase the number outside $E_{j_0}$. The first such split has $U-1<17\sqrt2 M2^{-j_0/2}$ and subsequent $U-1$'s decrease by a factor at least $\sqrt2$. Since $U\le2(U-1)$ during splitting, the leaf profile is at most $166M$. At a leaf with nonzero direction and at most one detecting slot, fix that slot if present. Use an affine section of the quotient by the direction, through the actual first endpoint. The difference of the two lifts separated by $w$ has reduced degree at most $k_0-1$, and the other slots annihilate $w$. Restrict the flag to $w^\perp$ by using a dimension-$j$ space containing $E_j\cap w^\perp$ at every level, as in the cited proof. Its profile does not increase. Induct in dimension $m-1$ since $166\sqrt2<256$. At most one detector is restored on lifting. Evaluation at an arbitrary point is evaluation at zero plus such a difference. Degree zero uses the origin and profile zero is immediate. This argument needs no identity asserting that a first difference is constant on a long affine line.

Take $K=\mathbb F_{p^m}$, $x=1$, all slots the same covector $\phi(1)=1$, and $E_1=\langle\phi\rangle$, giving $M=H$. Represent a slot $\mu$ by $\mu(z)=\mathrm{Tr}(\hat\mu z)$. At a point $t$ assign the blank weight $\mu(t)$ and the weight $(\hat\mu(1-t))^{p^j}$ to letter $p^j$. The weights sum to $\mu(1)$. Multiply the weights in a word and sum using the interpolation formula, projecting coefficients to the prime field by any linear map fixing 1. Too many blanks make the product zero. A specified marginal of letter sum $s$ contains the factor $(1-t)^s$, of point degree at most $s_p(s)$, times a separately linear function of the slots. For $s>0$ of small digit sum this marginal evaluates to zero at 1. The empty marginal evaluates to one. This proves consistency, so the generator can solve the explicit system without constructing the flag tree.

**Filling blanks.** A list of at most $b$ prime symbols has a linear code of length $l=16b+4$ and distance at least $2b-1$. Greedily add basis images outside the radius-$(2b-2)$ balls around the span. The count is bounded by
$p^b 2^{l h_2(1/8)}p^{2b}<p^l$, using the binary entropy $h_2(1/8)<0.55$. Scaling a new image by a nonzero scalar preserves the distance from the old span. Interpolate the product of the decoded symbols on all radius-$(b-1)$ balls, assigning zero elsewhere. Its unique reduced polynomial has individual degrees $<p$. Around a codeword each nonconstant monomial must touch at least $b$ coordinates, by uniqueness on every subcube varying at most $b-1$ coordinates. Substitute the code's linear forms raised to $p^j$, at positions $j=0,\ldots,l-1$. At a prime center the constants are unchanged. In every surviving nonconstant shift degree the multiplicities are base-$p$ digits on distinct places. Thus the polynomial has the required shift gap, degree below $p^l$, and entry degree at most $(p-1)l$. An empty blank list uses the constant one.

For each weighted word use this polynomial on the blanks and multiply by $\prod_{\text{nonblank }i}Y_i^{p^l\theta_i}$ with $\theta_i$ its letter. When expanding at a prime center, nonconstant blank terms have degree below $p^l$ with at least $b$ digits counted with multiplicity, disjoint from the remaining shift degrees. With the constant blank term, each specified nonempty high-letter shift of small digit sum cancels by its marginal. The other constant factors are the product of all unshifted center entries, independent of the chosen word. The degree is bounded by $p^l(1+H p^{m-1})$, within the stated cap. The entry bound follows from subadditivity of digit sum. The linear solves, the code, reduced polynomials and Frobenius expansions all fit the given generation bound.

## What if one just uses more scalar probes?

Here is a separate obstruction for full mixed moments, independent of the schedule. It allows overlapping probes and arbitrary joint signed weights. It is not a general APIR lower bound.

Let $z_1,\ldots,z_g$ be affine functions of $t$ bits over an extension of $\mathbb F_p$. Let $\Lambda$ be any weighted sum of evaluations on the bit cube with
$$
 \Lambda(Qz^\gamma)=0
 \quad (\deg Q\le d,\ |\gamma|<D-d),\qquad
 \Lambda(z^\beta)\ne0\text{ for some }|\beta|=D,\quad 1\le d<D .
$$
Then
$$
                       2^t\ \ge\ p^{(D-d)/(p-1)}.                  \tag{5}
$$
All tests here are on the original bits. Odd-characteristic signs give the same conclusion.

First, every moment of total degree below $D$ vanishes, by splitting off at most $d$ factors into $Q$. Choose a lexicographically largest nonzero exponent $\beta$ at total degree $D$. For each $0\le\alpha,\gamma\le\beta$ componentwise, form the matrix $\Lambda(z^\alpha z^{\beta-\gamma})$. Ordering the indices first by total degree and then by lexicographic order makes it triangular within each equal-degree diagonal block (the orientation there is reversed relative to the outer triangular order). Diagonal entries are the nonzero leading moment. Factoring through the evaluations gives
$\prod_i(\beta_i+1)\le2^t$.

In fact set $k=\lfloor d/p\rfloor+1\le d$. If $\sum_i\lfloor\beta_i/p\rfloor\ge k$, split off $k$ full $p$-th powers. On bits they become a product of $k$ affine functions. The remaining degree $D-kp$ is strictly less than $D-d$, contradicting the hypothesis. Thus for $r_i=\beta_i\bmod p$ we have $\sum r_i\ge D-d$. The chord bound $\log(r_i+1)\ge r_i\log(p)/(p-1)$ proves (5). In particular several independent probes do not avoid a $\log p$ factor per $p-1$ units of scalar degree when the *entire* mixed-moment rectangle is imposed. With $d=0$ the step $k\le d$ fails, exactly the latitude used by the late rule.
