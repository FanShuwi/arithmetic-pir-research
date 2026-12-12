# A different correction for a short Boolean word in intermediate characteristic

This is a local result. It combines BPP's Boolean flat extension, the digit idea of its Appendix A, and Wang's isolation and threshold lemmas 4–5. The tests below operate on bits, not on a table of arbitrary base-field entries. They do not give a replacement for all recursive stages.

## Honest pass

Suppose $n/2\le t\le n$, $p$ prime, $p\ge 2^{18}\lceil\log_2(2n)\rceil$, $r=\lfloor t/(p-1)\rfloor\ge8$ and a monomial has $H\le n/2^{19}$ hidden Boolean factors. Use the first $s=r(p-1)$ public sign positions, in $r$ groups of $p-1$, leaving the tail external. For $E=\mathbb F_{p^r}$ take a basis $e_0,\ldots,e_{r-1}$ and define
$$
z(v)=\sum_j e_j\sum_{l\in B_j}(1-(-1)^{v_l}),\qquad Q=p^r-1 .
$$
Then $z^Q=1-[v=0]$ exactly, since the number of ones per group is at most $p-1$. Use independent binary-word masks for every old label $\gamma$ at each individual sign and one additional mask translated by $x_\gamma$ alone. As in [the main protocol](PROTOCOL.md), the entire prefix is triangular with a common cut and the new masks are sent also in raw form to the other role. Weight the extra lifted word by $(p-1)\sum_j e_j$ and the sign words by $-e_j(-1)^{\sigma_l}$. At the true cut the resulting form is $Y_\gamma=z(u_S\oplus\sigma)x_\gamma+B^\sigma_\gamma$, with the noise independent of the public argument. No uniform sampling from $E$ is involved.

Write $b=\lceil\log_2(2r)\rceil$, $q=rb$. Distribute the $H$ positions evenly over $q$ groups, filling empty products with 1. Let $g_h$ be their products. Use the explicit isolation family of [Wang, Lemma 4](https://hexagonmath.org/2612.01306v1), $r$ rows each with at most $4096 b$ tests, at least half the rows isolating one element of any nonempty set in some test. Use the row
$$
F_j=\prod_{S\text{ in row }j}(1-|S|+\sum_{h\in S} g_h).
$$
The row vector at a Boolean input is either all ones or has at least half zero entries. Let $J_r$ be the multilinear threshold extension
$$
\sum_{|I|\ge\lceil3r/4\rceil}\prod_{j\in I}Y_j\prod_{j\notin I}(1-Y_j).
$$
At those row values it gives the original product. Every nonconstant term of its error expansion uses at least $r/4$ distinct row errors: if all ones use $1-J_r$, otherwise at most half the rows are nonzero. This argument works in every characteristic, even when the remaining rows are not bits.

Expand each $F_j$ in group products, retaining repeated occurrences. Each monomial has length at most
$$
4096b\lceil H/(rb)\rceil\le4096(H/r+b)<p/16
$$
since $r\ge n/(4p)$ and $b\le\lceil\log_2(2n)\rceil$. Apply the BPP flat extension **to each entire row monomial**, through order $\lfloor p/8\rfloor$ without homogenizing it yet. This gives $F'_j$ of degree below $p/2$ with the original value and with no nonconstant jet through that order at Boolean centers. Define
$$
P(X)=J_r\big((F'_j(X))^{p^j}:0\le j<r\big).
$$
Row values are in $\mathbb F_p$, so the center value is unchanged. In each error monomial at $x$, a participating row contributes a total exponent between $\lfloor p/8\rfloor+1$ and $p-1$, multiplied by $p^j$. Different rows occupy different base-$p$ digits with no carry. Thus $\deg P\le Q$ and any perturbation term of total order $k>0$ satisfies $s_p(k)\ge rp/32$, where $s_p$ denotes digit sum.

Homogenize $P$ to degree $Q$ and evaluate the resulting polynomial $P^h(z;Y)$ without dividing by $z$. The leading product has multiplier $z^Q$. Every error has multiplier $z^{Q-k}$ of Boolean degree at most $s_p(Q-k)=s-s_p(k)$, since the Frobenius powers of $z$ are still affine. Consequently the first role's computation
$$
-\sum_{\sigma\in\{0,1\}^S}\chi_S(\sigma)
 P^h(z(u_S\oplus\sigma);Y^\sigma)
$$
has the desired $\chi_S(u)\prod x_\gamma$ term and error of public degree at most $s-rp/32$. Indeed $\sum_\sigma\chi_S(\sigma)=0$ and the missing point occurs at $\sigma=u_S$. Multiply by the external tail character. Project the auxiliary ring to the constant coordinate in a polynomial basis containing 1. This uses a formal algebra with native coefficients over any characteristic-$p$ database field, even if the algebra splits. The constants $e_j$ and all sign/mask calculations belong to the base extension $E$. No arbitrary database coefficient is raised to a power or turned into bits. Multiply by the database coefficient outside this calculation.

The construction can process actual large first-layer frequencies. Preplace all nonempty block parity bits on a partition of width $2^{20}$ for the initial hidden factors only. Thus $H\le\lceil n/2^{20}\rceil$ for sufficiently large $n$. Use individual **physical** public signs for the probe. The number of initial names is $O(n)$ with a very large absolute constant. One public scalar per candidate cut suffices after summing over all these parents and monomials, not one answer per coordinate of the auxiliary algebra. The other role can form the lower Walsh terms from its masks by virtual public substitution. The actual word shifts are the same binary permutations for each target and seed. Local generation uses $p^r=2^{O(n)}$ to construct the auxiliary field even by enumeration, $q=O(n)$ so Wang's $2^{O(q+r)}$ isolation algorithm fits, and at most $(q+1)^{4096b}=2^{O(\log^2 n)}$ monomials per row, before flat extension. The flat product can be computed with a truncated single index per monomial. Evaluate the homogenization using the row cap $p-1$ per digit, since $Q=\sum_j (p-1)p^j$, including for the factors $1-F'_j$. The threshold takes at most $2^r$ products. Even enumeration of all initial frequencies, monomials and sign arguments stays within $2^{O(n)}$.

On **actual raw bits** in a child computation the Frobenius on a row can be pushed onto its auxiliary constants. Treat the bit labels anew as formal variables only after this step. The resulting formal degree is bounded by $rp/2$. This bound does not preserve the required small ratio of hidden length to public support. No assertion about a chain of $\Theta(a)$ such passes follows.

## A limitation of the same digit method

Let $P$ represent the $H$-fold product at Boolean centers over a characteristic-$p$ field, have degree $<p^r$ and have all nonconstant jets of digit weight $<h$ zero there. Necessarily $H<p^r$ and
$$
h\le (p-1)r-\max_{0\le y<H}s_p(y).
$$
Take the signed Boolean finite difference $\sum_{T\subseteq[H]}(-1)^{H-|T|}P((1+Z)1_T)$. Exactly monomials supported on all $H$ inputs survive, giving $\sum_{H\le j<p^r}a_j(1+Z)^j$ with $\sum_j a_j=1$. For every $0<s_p(k)<h$, the coefficient of $Z^k$ is zero. Lucas expresses these coefficient tests as the digit polynomials $\prod_\ell\binom{j_\ell}{k_\ell}$. Together with the constant, they span reduced polynomials of degree $<h$ in the digits by triangularity. Thus weighted evaluation at the digits of $j$ agrees with evaluation at the zero vector for all these tests. For any $0\le y<H$ the polynomial
$$
\prod_{\ell=0}^{r-1}\binom{p-1-X_\ell}{p-1-y_\ell}
$$
is nonzero at zero and vanishes at every $j\ge H$ in range, since some digit exceeds $y_\ell$. Its degree must be at least $h$, proving the claim. For instance $y=p^{\lfloor\log_p H\rfloor}-1$ forces the loss of $(p-1)\lfloor\log_p H\rfloor$ available digits of weight. This is a Boolean-center obstruction for the stated homogenized degree and jet criterion, not a general APIR bound.
