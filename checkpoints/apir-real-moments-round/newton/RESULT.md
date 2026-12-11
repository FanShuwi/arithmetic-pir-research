# What a divided-power replacement would have to change

The binary correlation gate of Ball–Podolskii–Prior §3.5 has a public scalar `z(q)`, the integer lift of a sum of singleton functions on the Boolean cube. On the noiseless line the hidden inputs to the gate are `y_i=z(q)c_i`, where `c_i` are bits. Its intended hidden term is the AND of `m` distinct such bits. Consider arbitrary integer-valued polynomials in these local scalars, including rational-coefficient polynomials that are integer-valued on the full integer lattice. This gives the gate access to all integral binomial coefficients of its arguments at the stated degree. The results below concern the kernel of one gate. The assumptions about the error-annihilating equations are explicit.

## All measures for the natural complete divided-power conditions

Let `d≥1`, `D=m+2d`, and `m≥3d+2`. Let `K(z,y_1,…,y_m)` be any integer-valued polynomial of total degree at most `D`. Its mixed Boolean coefficient on the noiseless line is

\[
 A(z)=\sum_{c\in\{0,1\}^m}(-1)^{m-|c|}K(z,zc_1,\ldots,zc_m).
\]

If the gate implements a scalar multiple of the AND there, its AND coefficient is exactly `A(z)`. The definition also permits arbitrary terms that omit one or more of the `m` bits. Let `z(q)` be any integer-valued sum of integer singleton functions with optional integral constant. For every prime `p≤D`, the evaluated vector `A(z(q)) mod p` belongs to

\[
 \mathcal V=\operatorname{span}\{Q(q)\tbinom{z(q)}{e}:\deg Q\le d,\quad 0\le e<D-d\}
\]

over the prime field and any extension. In particular a measure satisfying the complete divided-power zero conditions on this space has zero correlation with the intended AND coefficient. The statement survives restriction to any subset of actual virtual Boolean points. It also applies when the required AND coefficient is specified only modulo the characteristic on those noiseless inputs.

**Proof.** The integer Newton coefficients of `K` are iterated forward differences evaluated at the origin. In the mixed Boolean difference every term missing one `y_i` vanishes. Consequently `A(z)` is an integral linear combination of products

\[
 \binom{z}{k_0}\prod_{i=1}^m\binom{z}{k_i},\qquad k_i\ge1\ (i\ge1),\quad k_0+\cdots+k_m\le D.
\]

For `p≤2d+1`, write `t=p−1`. At most `floor(2d/t)` of the mandatory `k_i` can be positive multiples of `p`. Each such index costs at least `t` beyond its compulsory unit. Thus the sum of the units digits of all indices is at least `m−floor(2d/t)`. Lucas's formula expresses the product in the base-`p` digits of `z`, separately in each digit. In each digit position `j`, its reduced polynomial degree is at most the smaller of `p−1` and the sum of the indices' digits at `j`. Expand in the digitwise binomial basis and apply Lucas in reverse. Every resulting integer binomial index is then at most

\[
 D-\bigl(m-\lfloor 2d/t\rfloor-t\bigr)\le D-m+2d+1\le D-d-1.
\]

Here `t+floor(2d/t)≤2d+1` for `1≤t≤2d`. This uses only the units-digit reduction, so any additional reduction in higher digits can only decrease the bound. Lucas holds also at negative integer `z` by periodicity modulo `p^h` for indices below `p^h`, which follows from `(1+T)^{p^h}=1+T^{p^h}` in characteristic `p`. All terms lie in the span already with `Q=1`.

If `2d+1<p≤D`, then each `k_i` is below `p`, including `k_0≤2d`. The product is an ordinary polynomial function of `z mod p`. Reduce its degree to at most `p−1≤D−1`. For a power `z^b` of that degree, take `a=max(0,b-(D-d-1))≤d`. The Boolean-cube function `z(q)^a` has degree at most `a`. The remaining power `z^{b-a}` is an ordinary linear combination modulo `p` of `binom(z,e)` for `e≤b−a<p`. This proves membership.

At the initial top binary Fourier term `m=n`, with `d=floor(s/128)` and `s=2 floor(n/2)`, the size condition holds whenever the term is processed. Its degree-`n` monomial uses the distinct original mask bits, with nonzero coefficient at odd characteristics. No claim about independence of subsequently repeated labels is needed. In characteristic two the archived sign Fourier expansion itself degenerates; the algebraic statement above still holds.

This theorem assumes the full family of proposed Newton error equations. A different error family restricted to attainable pad multisets, a kernel defined on the integer seed set without a globally integer-valued representative of this degree, a nonscalar probe, and a scheme with a different degree budget require separate analysis. The zero-noise line describes an intended local interpolation property; the proof does not assume that all virtual addresses simultaneously have noiseless pads on one physical seed.

## Exact arithmetic cost of the top finite difference

There is also a sharp independent obstruction for the top forward difference, before imposing any flatness. Suppose `D≥m≥1`. For integer `z_0,h` and the same class of degree-`D` kernels,

\[
 \left.\Delta_r^D A(z_0+hr)\right|_{r=0}\ \in\ h^D G(D,m)\,\mathbb Z,\qquad G(D,m)=\gcd_{a_i\ge1,\,\sum a_i=D}\frac{D!}{a_1!\cdots a_m!}.
\]

For every prime `p` its exact valuation is

\[
 v_p(G)=\max\!\left(0,\left\lceil\frac{m-s_p(D)}{p-1}\right\rceil\right),
\]

where `s_p` denotes the base-`p` digit sum. Indeed the top difference is `h^D D!` times the leading coefficient in `z`. The products in the previous proof contribute multinomials for indices summing to `D`; merging `k_0` with `k_1` shows the additional unrestricted index cannot decrease the gcd. Every multimonial in its definition is realized by `K=∏ binom(y_i,a_i)`, so the displayed ideal is attained by an integral linear combination. Legendre's formula yields the valuation lower bound. To attain it, start with the `s_p(D)` units supplied by the base-`p` digits. If there are already at least `m`, partition into `m` nonempty groups; no digit can carry in any group. Otherwise split a unit of value `p^j` with `j>0` into `p` smaller units until the total lies between `m` and `m+p−2`. This is possible as `D≥m`. Partition all but one group as singletons. The remaining group has at most `p−1` units, hence no carries. The digit-sum lower bound with rounding is attained.

Every `p≤D` has `s_p(D)≤(D+1)/2`: write `D=pq+r` and note `s_p(D)≤q+r` and `2(q+r)≤D+1` for `q≥1`, `r≤p−1`. Thus when `D=m+2d` and `m>2d+1` **every** prime `p≤D` divides this divided-power normalization, even if no zero-moment conditions are specified. The BPP levels use `h=−2`. Only the actually selected `D+1` levels enter this finite difference, and the same conclusion modulo `p` follows if the local AND condition is only required there modulo `p`. Choosing a different measure is addressed by the first result under its own stronger hypothesis on the zero conditions.

## Verification

`python3 -B check.py` uses only the standard library. It enumerates all positive unordered `m`-partitions for `D≤33` and matches the gcd formula at all 561 parameter pairs. It independently computes exact forward differences on a shifted step `−2` progression. Finally it evaluates every diagonal Newton profile at four `(m,d)` choices on full Boolean cubes using integer sign weights `1,2,4,…`, builds the entire stated annihilator by modular row reduction and tests 2,179 prime/profile memberships. These are finite algebraic checks. They do not replay the full archived asymptotic PIR protocol.

Source definitions: Ball–Podolskii–Prior, §§3.4–3.5, 4.3–4.4, [arXiv:2612.15483](https://arxiv.org/html/2612.15483v1). Private checkpoint `0117d4706def9911d305b3ef94e135bd7d6a5073`, `checkpoints/apir-dense-research/archive/rational.md`.
