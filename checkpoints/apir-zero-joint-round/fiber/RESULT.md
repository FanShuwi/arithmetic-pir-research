# A degree tradeoff for every Boolean-center digit-gap row

The word calculation below suggested counting large batches of equal base-$p$ digit places. This version applies directly to the Hasse coefficients of the many-variable row. It permits arbitrary cancellations between its monomials. No interpolation algorithm or weighted-word representation is assumed.

## The tradeoff

Let $K$ be any field of characteristic $p$, $D\ge1$, and
$$
 P(X)=\sum_\gamma a_\gamma X^\gamma\in K[X_1,\ldots,X_D].
$$
Suppose the values of $P$ at **Boolean** centers $b\in\{0,1\}^D$ are $\prod_i b_i$. Require every formal shift coefficient $[Z^\beta]P(b+Z)$ to be zero whenever $0<s_p(|\beta|)<h$. Here $|\beta|=\sum_i\beta_i$, with carries, and $s_p$ denotes base-$p$ digit sum.

Take the full-support monomials with nonzero coefficients, meaning $\gamma_i>0$ for every $i$. Let $m$ be an upper bound on the number of distinct base-$p$ digit places used across all their exponents together. In particular $\deg P<p^m$ suffices. Let $W$ be an upper bound on the entry degree $\sum_i s_p(\gamma_i)$ of any such monomial. Then for **every** $q=p^j$, $j\ge1$, with $D\ge m(q-1)+1$,
$$
 \boxed{\qquad W\ \ge\ D+(h-m)q+m-1.\qquad}
$$
The interesting case is $m<h$. The bound applies over arbitrary auxiliary extensions and allows nonconsecutive digit places.

For example, take $m=\lfloor t/(p-1)\rfloor\ge1$ in a $t$-block lowering and $h=\lfloor c t\rfloor$ for fixed $c>0$. If $D\ge t+1$ and $p$ is sufficiently large in terms of $c$, the test with $q=p$ yields $W-D\ge hp/2$. In this regime the near-additive entry bound $D+O(h)$ fails even after changing the interpolation centers from $\mathbb F_p$ to $\{0,1\}$. For $m\le(1-\delta)h$ one can always take the largest power of $p$ at most $1+(D-1)/m$ if $D\ge m(p-1)+1$. This yields $W-D\ge\delta h\max(p,(1+(D-1)/m)/p)$.

## Proof

For a multi-index $\beta$ let $D_\beta P(b)=[Z^\beta]P(b+Z)$. Multiply by $b^\beta$ and take a Boolean mixed difference over all $D$ coordinates. The resulting coefficient is
$$
 \sum_{b\in\{0,1\}^D}(-1)^{D-|b|} b^\beta D_\beta P(b)
 =\sum_{\gamma:\,\forall i,\ \gamma_i>0} a_\gamma\prod_i\binom{\gamma_i}{\beta_i}.
$$
Indeed each monomial contributes a scalar times $b^\gamma$ after multiplication, and the alternating sum of $b^\gamma$ is one on full support and zero otherwise. This is valid in characteristic two as well. At $\beta=0$ the expression equals one by the prescribed values, so a full-support monomial exists. At all the forbidden $\beta$ it equals zero. Write $\Lambda$ for the linear functional on functions of full-support exponents with these weights $a_\gamma$.

Fix any set $I$ of $D_0=m(q-1)+1$ coordinates. Write $\gamma_i=\sum_r\gamma_{ir}p^r$ and $c_r=\sum_{i\in I}\gamma_{ir}$. Put
$$
 S=\sum_r\lfloor c_r/q\rfloor.
$$
On every full-support monomial, $\sum_r c_r\ge D_0$ and there are at most $m$ places, so $S\ge1$. Every coordinate outside $I$ contributes at least one unit of entry degree. Thus $S\le(W-D+D_0)/q$.

For each $1\le k<h$,
$$
 \binom Sk=
 \sum_{\sum_r b_r=k}\prod_r\binom{c_r}{q b_r}\qquad\text{in } K,
$$
by the binomial theorem modulo $p$ as in the word calculation. For each such vector $(b_r)$, expand the product according to the digits at each slot, obtaining
$$
 \prod_r\binom{c_r}{q b_r}
 =
 \sum_{\substack{0\le u_{ir}<p\\ \sum_{i\in I}u_{ir}=q b_r\ \forall r}}
 \prod_{i\in I,r}\binom{\gamma_{ir}}{u_{ir}}.
$$
For each summand let $\beta_i=\sum_r u_{ir}p^r$ on $I$ and zero elsewhere. The product is $\prod_i\binom{\gamma_i}{\beta_i}$ in $K$ by expanding $(1+Z)^{\gamma_i}=\prod_r(1+Z^{p^r})^{\gamma_{ir}}$. Moreover
$$
 0<s_p(|\beta|)=s_p\left(\sum_r q b_r p^r\right)\le\sum_r s_p(b_r)\le k<h .
$$
Each summand is therefore annihilated by $\Lambda$. All sums use publicly fixed digit places and position sets, independent of $\gamma$.

If $W-D+D_0<hq$, every full-support monomial satisfies $1\le S\le h-1$. But then
$$
 1=\Lambda(1)=\sum_{k=1}^{h-1}(-1)^{k-1}\Lambda\left(\binom Sk\right)=0.
$$
This proves the bound.

## What this costs in a formal expansion

One consequence applies to a compiler which expands the full formal pad polynomial into a monomial list. Let $\zeta_i=\sum_{j=1}^t e_j B_{ij}$ for independent formal variables $B_{ij}$ and nonzero coefficients $e_j$ in $K$. If $t\ge p$, the expansion of $\zeta^\gamma$ has exactly
$$
 \prod_{i,r}\binom{t+\gamma_{ir}-1}{\gamma_{ir}}
 \ \ge\ 2^{\sum_i s_p(\gamma_i)}
$$
nonzero terms. At each digit, distribute fewer than $p$ units among $t$ slots. Every corresponding multinomial coefficient is nonzero modulo $p$, and the resulting powers uniquely recover all distributions digit by digit. For $d=\gamma_{ir}$, $\binom{t+d-1}d\ge\binom{2d}d\ge2^d$. Different $\gamma$ have disjoint pad supports by total degree in each row of variables. At the Boolean center zero, $P(0+\zeta)$ is just this substitution into the original monomials. Multiplying each monomial by any nonzero scale, as in homogenization at a fixed nonzero scalar, keeps the same conclusion.

For $n=\lceil\log_2N\rceil$, $a=\lceil\log_2(n+2)\rceil$, suppose a proposed step has $t=\Theta(n/a^2)$, $a^2=o(p)$, $p\le t$, $D\ge t+1$, $m=\lfloor t/(p-1)\rfloor$, and $h=\Theta(t)$. The entry bound forces at least one monomial of weight $\Omega(tp)=\omega(n)$. Thus even one such full list would have $2^{\omega(n)}$ terms. This applies before any quotient on pad variables or scalar projection. It gives no size bound for a factored evaluation circuit, and does not prove that a given execution must generate a step with these parameters.

## Scope

This proof uses the full formal digit gap at every Boolean center. A construction exploiting cancellations only on a smaller set of joint shifts, or controlling growth without the additive entry bound, remains possible. The argument gives no general PIR lower bound. In contrast with the [earlier full-grid jet argument](../../apir-real-moments-round/window/RESULT.md), the hypothesis on the sites of interpolation is weaker while the extra digit-place cap is essential to the conclusion. For $D\le m(p-1)$ even the $q=p$ test may be unavailable.

The adjacent script checks the signed Hasse identity at every Boolean center and every eligible monomial in several finite parameter ranges. The asymptotic statement is proved above.

## A digit-place obstruction in the weighted-word step

The [native ternary lowering](../../apir-char3-round/codes/TERNARY.md) uses a weighted-word construction to raise the gap of a row polynomial with many hidden entries. Extending its alphabet to powers of a variable prime p suggests saving a factor of p in the number of digit places. A separate approach would first change the centers of the row interpolation from the whole prime field to Boolean values, then keep the same weighted-word rule on nonblank entries. The obstruction here concerns that rule and holds independently of how well the blank rows can be interpolated.

### A signed combination of required zero marginals is the constant one

Let the coefficient field have characteristic $p$. A word has $D$ positions. Each is blank or carries one of $m$ distinct letters $p^{j_1},\ldots,p^{j_m}$, with arbitrary nonnegative integer exponents $j_i$. Use at most $B$ blanks in any word of nonzero weight. Require weights of total mass one. For every nonempty set of positions and specification of their nonblank letters, the sum of weights of words agreeing there must vanish when the sum $v$ of the specified letters satisfies $s_p(v)<h$, where $s_p$ is base-$p$ digit sum. The specification fixes no other position. These are the nonblank moment conditions in the referenced word construction, allowing arbitrary signed weights and a separate budget $B$.

**Claim.** If some $q=p^j$ with $j\ge1$ satisfies
$$
 D_0=m(q-1)+B+1\le D,\qquad D_0<hq ,
$$
the equations are inconsistent.

Fix any $D_0$ of the positions. For a word let $c_i$ count occurrences of letter $p^{j_i}$ there and put
$$
 S=\sum_{i=1}^m\lfloor c_i/q\rfloor .
$$
Since at most $B$ positions are blank, some $c_i\ge q$. Also $S\le D_0/q<h$. Thus $1\le S\le h-1$ on every permitted word.

For each $1\le k<h$, Vandermonde and the characteristic-$p$ binomial identity give
$$
 \binom Sk = \sum_{b_1+\cdots+b_m=k}\prod_i\binom{\lfloor c_i/q\rfloor}{b_i}
 \equiv \sum_{b_1+\cdots+b_m=k}\prod_i\binom{c_i}{q b_i}\pmod p .
$$
Indeed the coefficient of $Z^{qb}$ in $(1+Z)^c$ equals the coefficient of $Z^{qb}$ in $(1+Z)^{c\bmod q}(1+Z^q)^{\lfloor c/q\rfloor}$ modulo $p$. This proof also covers $b\ge p$.

Each product on the right counts mutually disjoint position sets with $qb_i$ occurrences prescribed for color $i$. Expanding as a sum of indicators, every indicator has a required zero marginal, since its positive letter sum obeys
$$
 s_p\left(\sum_i qb_i p^{j_i}\right)\le\sum_i s_p(b_i)\le k<h .
$$
Therefore the weighted sum of $\binom Sk$ is zero for each $1\le k<h$. But $\sum_{k=1}^{h-1}(-1)^{k-1}\binom Sk=1$ pointwise, contradicting total mass one. The argument uses no independence, position symmetry, positivity, or prescribed method of producing the weights.

**Parameter implications.** For the usual $B=h-1$, take $q=p$. If $m<h$ and $D\ge h+(p-1)m$, the test applies. In particular
$$
 m\ge\min\!\left(h,\left\lfloor\frac{D-h}{p-1}\right\rfloor+1\right).
$$
For $B\le C h$ and $m\le(1-\delta)h$, choose the least $q=p^j$ with $j\ge1$ and $(h-m)q>B+1-m$. Then $q=O_{C,\delta}(p)$, so $D\ge C'(mp+h)$ for a suitable constant $C'$ already rules out these words. In the regime $D/(hp)\to\infty$, the number of colors is at least $(1-o(1))h$. For letters of general positive integer values of digit weight at most $L$, the same proof works if $L\lfloor D_0/q\rfloor<h$.

In a lowering with $t$ public blocks, grouping $p-1$ deficits per auxiliary coordinate and using a degree cap $p^{\lfloor t/(p-1)\rfloor}-1$ permits at most $m=\lfloor t/(p-1)\rfloor$ distinct nonblank Frobenius places in the unmodified word recipe. If $h=\Theta(t)$ and $p$ grows, then $m<h$. Whenever $D\ge h+t$ and $B=h-1$, this blocks the recipe already on that single layer. Even an ideal small-row routine on the blanks would leave the contradiction intact. For example $p=101,h=48,m=6,B=48$ requires $D_0=649$ in the general test. It suffices to inspect those 649 positions regardless of how many further positions there are.

The scope is the full family of prescribed nonblank marginals. A direct many-variable row that achieves cancellation across different letter specifications, an adaptive decomposition with other monomials, or joint recovery from a new query family can evade the premise. The estimate does not by itself show that a particular implementation necessarily reaches such a layer, and gives no communication lower bound for arbitrary APIR.

## A separate obstruction to speeding up an individual flag split

Here is an elementary local certificate even if one attempts to change only the flag interpolation. Work on a two-dimensional vector space over $\mathbb F_p$. An evaluation at a direction $t=(x,y)$ and covectors $\sigma_i=(a_i,b_i)$ acts on functions linear in $t$ and separately linear in each covector. A detector is a slot satisfying $\sigma_i(t)\ne0$.

Let $q=p^j$ and $U=2q-1$. Define a function in this class by
$$
 F(t;\sigma)=x\prod_{i=1}^U a_i+
 y [Z^q]\prod_{i=1}^U(a_i+Zb_i).
$$
It is one at $t=(1,0)$, $\sigma_i=(1,0)$ for all $i$. At every evaluation with fewer than $q$ detectors it vanishes. For $t\ne0$ choose $q$ annihilating slots. Their product is a scalar times $(y-xZ)^q=y-x Z^q$ and the remaining product has degree $q-1$. The two contributions cancel identically. At $t=0$ the function is zero by linearity.

Consequently a signed combination of evaluations with fewer than $q$ detectors cannot express this desired evaluation. It also separates differences of point evaluations since $F$ is linear in the direction. Taking the product on $k$ disjoint groups gives a function of point degree at most $k$, with $k(2q-1)$ slots. Under $kq$ total detectors it vanishes by pigeonhole, while the same desired evaluation has value one. This forbids a uniform factor-$p$ reduction in a single two-dimensional interpolation of this form. The power identity uses the prime-field directions. Higher-dimensional splitters and multi-stage compositions are outside this argument.

## Reproduction

Run `python3 -B check.py` and compare with `exact.log`. Four small word systems explicitly expand the signed combination of zero marginals on every allowed word, including nonconsecutive digit positions. Three larger cases check every one-coordinate Lucas identity needed in the proof. The separate two-dimensional test enumerates projective directions and a tensor basis on the unrestricted slots, using the permutation invariance of the witness. These finite checks exercise the certificates and do not compile an asymptotic PIR circuit.
