# A one-symbol high-multiplicity attempt and an exact algebraic test

## Transmission

Let $p$ be an odd prime, $2\le d<p$, and $K/\mathbb F_p$ a finite extension. Seek directions $v_i\in K^s$ and a vector $P$ of $N$ homogeneous degree-$p$ forms over $K$ such that
$$
 P(v_i)=e_i,\qquad D^\beta P(v_i)=0\quad(1\le|\beta|\le p-d).          \tag{1}
$$
Here $D^\beta$ denotes a Hasse derivative, the coefficient of $Z^\beta$ in $P(X+Z)$. On a uniform $r\in K^s$, send $r+v_i$ left, $r$ right. With a bit database $X$ the left returns $P(r+v_i)X$. Read from the right the correction row
$$
 B_r[i,:]=\sum_{|\alpha|<d} v_i^\alpha D^\alpha P(r).
$$
Every missing term of degree $\ge d$ in $v_i$ has degree $\le p-d$ in $r$. By (1) their sum is $e_i$. Thus subtraction over $K$ works for every seed. The right server sends its row basis applied to $X$. With $b=\lceil\log_2|K|\rceil$, $T=\binom{s+d-1}{d-1}$ and $t_*=\max_r\operatorname{rank} B_r\le T$, the bit counts are $sb,sb,b,t_*b$. Sending a formal coefficient table instead costs $Tb$ on the right. All seeds give correct outputs, and exact uniformity gives TV zero for each server's full view at every fixed database. For non-power-of-two $|K|$, exact fair-bit rejection has unbounded worst running time. Alternatively reduce a uniform string of length $\lceil s\log_2|K|\rceil+\ell$ modulo $|K|^s$. Each translate is within $2^{-\ell}$ of uniform, so even pairwise TV is at most $2^{1-\ell}$, without changing correctness or communication.

Coefficient generation by solving the full jet system and ordinary row reduction is finite. For instance it can be done with polynomially many field operations in $N,s,\binom{s+p}{p}$ in a specified effective finite field, assuming given directions. This does not assert efficiency on hypothetical fast-growing degree families. The query and responses use field elements encoded as bits. This is **not** a characteristic-independent arithmetic construction.

## Algebra behind the test

Only derivatives of order $p-d$ are necessary. For $1\le j\le p-d$ and $|\beta|=j$ apply the scalar substitution $X=(1+t)v_i$ to $D^\beta P(X)$ and compare $t^{p-d-j}$. The value at $v_i$ is multiplied by $\binom{p-j}{p-d-j}\ne0$ and the other expression only uses order $p-d$ derivatives there. The argument does not force $P(v_i)$ itself to vanish.

Assume without loss the directions span the ambient space. Restricting forms to their span and changing basis maintains (1). Take $s$ of the directions as the unit vectors. The basis conditions leave the pure powers $X_j^p$ and monomials $X^\alpha$, $|\alpha|=p$, $\alpha_j<d$ for every $j$. Indeed a coordinate of size $d,\ldots,p-1$ can be detected by taking the entire complementary monomial as the derivative at that basis point. The pure powers satisfy all derivative constraints and interpolate the basis values. For independence of the remaining output evaluations it is therefore necessary and sufficient to interpolate their values by forms vanishing at the basis points.

Use the quotient
$$
 A=K[Y_1,\ldots,Y_s]/\big((v_i\cdot Y)^d:i\in[N]\big).
$$
The basis relations include $Y_j^d=0$. In $A_p$, the component of degree $p$, form the classes
$$
 \Theta(v)=\sum_{|\alpha|=p,\ \max\alpha_j<d}
              \frac{v^\alpha Y^\alpha}{\alpha!},
 \qquad \alpha!=\prod_j\alpha_j!.
$$
**Criterion.** Condition (1) is possible if and only if the $N-s$ classes corresponding to the nonbasis directions are linearly independent. Pair $Y^\alpha$ with $X^\alpha$ with weight $\alpha!$ on the surviving monomials before imposing the additional direction relations. Multiplying $(v_i\cdot Y)^d$ by $Y^\beta$ with $|\beta|=p-d$ pairs with a form to give $d!\beta!D^\beta P(v_i)$. All the factors are nonzero. The class $\Theta(v)$ pairs to give the value at $v$. This proves both directions of the test. In particular the class of a divided power can be nonzero even though the ordinary $p$-th power vanishes. Replacing the divided power by the ordinary one would incorrectly rule out actual protocols.

## One dependence, sharp threshold

For every minimally dependent set of $t$ directions it is necessary that
$$
                       (t-1)(d-1)\ \ge\ 2p-d.                      \tag{2}
$$
For a family consisting of just that circuit, this condition is sufficient. A zero or proportional direction cannot help. Otherwise restrict to the span of the circuit and rescale the basis and output coordinates so the extra point is the all-ones vector. It suffices to find one scalar form taking value 1 at that point and zero at the basis, with the stated derivatives. Pure powers and subtraction of this form recover all other values.

Write $D=(t-1)(d-1)$. If $D<2p-d$, replace each $X_j$ by $d-1$ formal copies and each power $X_j^e$ by the degree-$e$ elementary symmetric function of its copies divided by $\binom{d-1}e$. Equivalently, distribute its coefficient equally over the choices of distinct copies. This preserves the value at 1. For each order $1\le l\le p-d$ the moments on $l$-sets in this squarefree lift vanish. More precisely, on any set with $\beta_j$ copies in block $j$ the sum of coefficients of monomials containing it is the original derivative at 1 divided by $\prod_j\binom{d-1}{\beta_j}$. This is an invertible denominator. The lift would give weights on $p$-subsets of $[D]$ summing to 1 and having zero moments on all nonempty sets of size at most $p-d$. If $D<p$ there are no such columns. Otherwise each column has complement of size $D-p\le p-d-1$. Summing the weights of sets avoiding this complement gives 1 by inclusion-exclusion, so every weight is 1. Yet at order $j=D-p+1\le p-d$ the moment is $\binom{p-1}{p-j}\ne0$, a contradiction.

Conversely choose $2p-d$ of the $D$ copies, take their degree-$p$ elementary symmetric function and equate copies within each block. No block can support $p$ copies. At all ones the value is $\binom{2p-d}{p}=1$ in $K$ and all derivatives of orders $1\le j\le p-d$ vanish, since $\binom{2p-d-j}{p-j}=0$ in $K$. The same holds on equating the copies. No degree reaches $d$ in a single original coordinate. This proves sufficiency.


**The single-circuit test is not enough.** In $K=\mathbb F_9$ take four basis points and the two additional points $(1,1,1,1)$ and $(1,u,u^2,u^3)$ with $u$ of order eight. Every four are independent, by the nonzero entries and all the nonzero two-by-two minors of the last two rows. Both single-circuit tests at $p=3,d=2$ pass. After subtracting pure cubes, the basis test leaves only four cubic squarefree monomials. Writing their coefficients indexed by the omitted variable, the first derivatives at the all-ones point force all four coefficients equal. That leaves at most a single additional dimension even before testing the second extra point. Thus no six independent outputs are possible. This example concerns the formal polynomial construction (1).


## Frequency projection and checks

For $N=2^n$ let $v_x$ consist of $s=|\mathcal A|$ sign characters $(-1)^{a\cdot x}$, $a\in\mathcal A\subseteq\mathbb F_2^n$. Change the output basis to the full character basis, which is invertible in odd characteristic. For each required frequency $b$ one seeks weights of total 1 on multisets $\nu$ of size $p$ drawn from $\mathcal A$ summing to $b$ as binary vectors, with all nonconstant moments
$$
            \sum_\nu w_\nu \prod_a\binom{\nu_a}{\beta_a}=0
                          \quad (1\le|\beta|\le p-d).            \tag{3}
$$
Indeed the derivatives shift the frequency by the fixed sum over $\beta$. Character independence isolates each frequency in every constraint. Conversely (3) constructs the scalar form for $b$. Testing the top order suffices as before.

If each character has weight at most $k$ and $b$ has Hamming weight $w\ge2$, then
$$
                      pk-w\ \ge\ 2(p-d).                          \tag{4}
$$
For each coordinate $j$ of $b$ with value 1, let $z_j(\nu)$ count occurrences of $a$ containing that coordinate. Each count is odd, and $c_j=(z_j-1)/2$ is a nonnegative integer. Their sum is at most $(pk-w)/2$. If the displayed bound fails, choose $r_j\in[0,(p-1)/2]$ summing to $p-d$ and use the polynomial $\prod_j\binom{c_j}{r_j}$. It vanishes on every multiset but at $\nu=0$ each factor is $\binom{(p-1)/2}{r_j}\ne0$ in $K$. This contradicts (3), because polynomials of degree at most $p-d<p$ lie in the binomial span. This argument applies when $w(p-1)/2\ge p-d$. When this fails, $w=1$ and $d<(p+1)/2$. In that case (4) need not hold for $k=1$ (a pure power already gives $w=1$). The bound is asserted only for $w\ge2$ or when the displayed choice of $r_j$ is available. In particular it applies to $b$ the all-ones vector for $n\ge2$.

The stronger asymptotic test with sparse keys is [CIRCUITS](CIRCUITS.md), since a common list of right coefficients is the space of degree $<d$ functions of $v_x$. It applies when the dimension of this list actually is small. A small actual maximum of the ranks of $B_r$ without that condition does not suffice.

[Exact tests](flat_check.py) compare the two ranks, the single-circuit transition and some complete frequency blocks. For $p=3,d=2,s=4$ with the basis and the all-ones point the extra polynomial is the elementary symmetric cubic $E$, with vector $(X_1^3-E,\ldots,X_4^3-E,E)$. All 12,960 target, seed and database cases pass. The ranks of $B_r$ are 0, 1 and 2 on respectively 1, 16 and 64 seeds. This very small protocol has $8+8+2+4$ bits with separate encodings of trits and an exact uniform sampler. No asymptotic saving follows from it.
