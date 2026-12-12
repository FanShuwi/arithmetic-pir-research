# Plugging the reciprocal into a two-server input

This file fixes the source and derives every width used in the comparison. The source is the binary design of [UPPER §§1–5, c8aaa6b](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/UPPER.md). The required local pass is [FIBER-PASS (P) and (T)](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/FIBER-PASS.md), with [PACKETS](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/PACKETS.md) and its finite certificates there. The starting ideas of designs, the cycle lift and row reductions are in [Ragavan v2 §§4–6](https://hexagonmath.org/pdf/2612.01006v2). The source is on a separate line of history, so the links here are pinned to its own commit.

## 1. Precise input and the initial block size

Let $n=\lceil\log N\rceil$, $a=\lceil\log(n+2)\rceil$. Set $k=\lceil a^{3/2}\rceil$,
$$
  w_j=(k+1)2^j-1,\qquad J=\min\{j:w_j\ge n\}.
$$
Use the source schedule with this initial $k$. This changes the $k=\lfloor ca^2\rfloor$ specialization of the source. We detail why it is valid. In particular $J=a-\frac32\log a+O(1)$ and $2^J=O(n/a^{3/2})$. Use the asymptotic construction when $J\ge64$ and the chosen terminal transfer size is in $[1,J]$. A finite initial segment can use constant queries and return the whole database from one site, with zero error and zero leakage. Choose $N\ge2$ here.

On $w$ positions write $\lambda^A=\prod_{i\in A}\lambda_i$ for bits $\lambda$. Table bits are $y_u$, and their formal shift is $y_u\mapsto y_u+\lambda^u$. The input design has shift difference $\lambda^{[w]}$. Begin with $y_{[k]}$. At width $2w+1$ sum over all pivots $p$ the product $\lambda_p F_p F_{p+w}$, with copies on the $w$ positions after each subscript cyclically. The two mixed terms of the shift difference cancel by reindexing $p$ to $p+w$. The remaining product over all positions occurs $2w+1$ times. This lifts the point-degree cap $T$ to $2T+1$ and the table-degree bound $D$ to $2D$. All degree bounds refer to Boolean representatives.

The local facts from the cited pass are as follows. To lower a term of point degree $r$ by $h$ while preserving the shift difference, it suffices that
$$
 \begin{array}{ll}
 {\rm(P)}&r\ge (10/3+12/J)h+\log_{1+1/J}D+4J+20,\\
 {\rm(T)}&r\ge (4s+5)h+(1+4/s)\log D+4s+20\quad(s\ge8)
 \end{array}
$$
respectively. Each old key gains at most one position in a pass. The table degree increases by at most $3h$. In a single decrement with $D<2^r$ there is also the no-increase version. Encode the $r$ bits by $x_0$ in a binary extension of degree $r$. For each row $y_u$, let $Z_u$ use the same basis on the $r$ extended keys. Then $Z_u+x_0y_u$ is invariant. Interpolating the leading coefficient of $\prod_{i=1}^d(Z_{u_i}+T_0 y_{u_i})$ at $d+1$ distinct nodes, $d\le D$, gives weights so the sum over assignments of the weighted invariant is $\prod_i y_{u_i}$. Project binary-linearly, fixing one. Adding this invariant kills the full point monomial. None of these facts depend on $k$.

After lift 5 lower from 31 to 5 by single decrements. Next use (P) after each lift while $T>J^3$, reducing the cap to
$$
 T'=T-\lceil (T-M_0)/A_0\rceil,\qquad A_0=10/3+12/J,\quad M_0=4J^2+20J+80 .
$$
For each term above $T'$ use its actual excess as $h$. After the last lift use (T) with $s=\lceil\sqrt J\rceil$, $A_1=4s+5$, $M_1=\lceil(1+4/s)(J+4)\rceil+9s+40$, with the same update until $T\le M_1$. Then use single decrements to $J$ if necessary. Each cap is an upper bound, allowing a pass to do nothing on smaller terms. From $D_5=32,T_5=5$, the recurrence after a partial or complete sequence of passes at level $j$ gives
$$
 D_j\le 2D_{j-1}+3(2T_{j-1}+1-T_j),\qquad
 D_j/2^j\le1+3(6/32-(T_j+1)/2^j)<2 .
$$
Thus $D<2^{J+1}$, the single decrements work and the slack in $M_0,M_1$ suffices for the displayed cutoffs. For example $(\log_2(1+1/J))^{-1}\le J+1$ and $A_0h<r-M_0+A_0$ on a term needing (P), with the corresponding inequality for (T). The final $r$ in [the transformation](RECIPROCAL.md) may be taken to be $J$, and $D=2^{J+1}$.

## 2. Counting original query names

Include every rotation of every child key placed on a lifted block. For a pass include the old keys and all extensions by one position. Restrict to the $n$ true positions at the end and take the union $\mathcal D$ of the downward closures. Put $u=|\mathcal D|$.

Write $\nu_j$ for the number of (P) passes just after level $j$. On any suffix of $l$ levels,
$$
 \sum_{\text{suffix}}\nu_j\le l/\log(10/7)+O(1).
$$
Indeed above threshold a pass multiplies the cap by at most $7/10+O(1/J)$ since $M_0=O(J^2)$. Each lift starts at most at $2J^3+1$. The ending cap at a level requiring (P) is at least $0.65J^3$ for large $J$, so all following levels require it. Taking logs between the first and last active levels of the suffix, intervening lifts multiply by $2+O(J^{-3})$, and $l\le J$ absorbs the rounding loss. Summing the suffix bounds gives
$$
                 \sum_j j\nu_j\le\frac{J^2}{2\log(10/7)}+O(J).
$$
The (T) decrements shrink the excess above $M_1$ by a fraction at least $1/A_1$ until integer termination, giving $O(\sqrt J\log J)$ passes. The remaining unit steps are $O(\sqrt J)$ and there are 26 early unit steps. Keys have size at most $K_0=k+O(J)$.

Up to rotation each lift cuts the cyclic gap list in at most $K_0$ ways. A pass gives at most $w_j+1$ new types per type at the current level. Restore $w_J$ rotations at the end and charge $2^{K_0}$ for each downward closure. Consequently
$$
 \begin{split}
 \log u &\le K_0+\log w_J+J\log K_0+\sum_j\nu_j(j+\log(k+1))
           +O(J^{3/2}\log J)\\
 &\le \beta a^2+O(a^{3/2}\log a),\qquad
 \beta=\frac1{2\log(10/7)}=0.971679104937\ldots .
 \end{split}                                                       \tag{9}
$$
Here $k=o(a^2)$ avoids adding a fixed positive term to $\beta$. The uniform generation estimate of UPPER §5 also still gives a server time $N^{1+o(1)}$, since $2^JJ\log(a+2)+a^6=o(n)$.

## 3. Actual input to (1) and the final widths

Use $N$ distinct binary column labels $z$ of length $n$ and pad both labels $z,x$ by zeros through $w_J$. The matching vector is $\lambda=\mathbf1+z+x$. The original query coordinates are indexed by $S\in\mathcal D$, with shift $\delta_S(x)=x^S$ including the empty set. On column $z$, replace $y_u$ by the linear form in these coordinates whose coefficients are those of the multilinear expansion of $\prod_{p\in u\cap[n]}(1+z_p+x_p)$ in $x$. Its difference is $\lambda^u$. Sum the resulting design over $z$ weighted by $X_z$. This gives exactly (1), since $\lambda^{[w_J]}=[x=z]$. There is a single $x$ across all columns. Expansion of the matching monomials in $x$ costs at most $2^J$ terms each. Perform the reciprocal step **after this expansion**.

Take $t=\lfloor(1-\beta)a/2\rfloor$, $h=\lceil\sqrt a\rceil$ and (2)–(7) of [RECIPROCAL](RECIPROCAL.md) with $r=J$. If desired replace $\beta$ by a computable upward approximation to accuracy $1/a$ to specify integer rounding without real comparisons. Use $e=1$ or $e=\lceil\sqrt n\rceil$, or any $e\le n^{O(1)}$. With $V$ native words and $U$ bits at each site the bound is
$$
 \begin{aligned}
 U &= u(M+1)B^{th},\\
 V &= \Big(\sum_{j=0}^{J-t}\binom nj\Big)
                \sum_{k'=0}^{2^{J+1}-1}(1+k'(B-1))^h,\\
 C_{\rm bit}&=2U+2eV,\qquad
 C_{\rm native}=2\lceil U/e\rceil+2V,\\
 \log C_{\rm bit},\ \log(e C_{\rm native})
       &\le \frac{1+\beta}{2}a^2+O(a^{3/2}\log a).
 \end{aligned}                                                     \tag{10}
$$
In particular $(1+\beta)/2=0.985839552468\ldots$. The estimate uses every uploaded series and both lists, including zeros. The uncompressed implementation in the cited [RESULT at c8aaa6b](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/RESULT.md) has actual $\log C=a^2-3a\log a+O(a)$. Thus the ratio of the new total to that specified total is at most $2^{-((1-\beta)/2-o(1))a^2}$. This is an asymptotic improvement in total bits, **still at a quadratic logarithmic exponent**. In fact the filled first factor of $V$ alone has log $(1+\beta)a^2/2+o(a^2)$. No practical crossover or general lower bound is inferred.

The series grid and answer lists have size $2^{O(a^2)}$. Coefficient extraction in (5) uses polynomially many convolutions per original term by introducing one more formal variable to mark the number of chosen $Y$ factors. A direct expansion over subsets would also cost $2^{O(D)}=2^{o(n)}$. Per-column work and generation therefore remain $2^{o(n)}$ after the change. The client can list the original query dictionaries and the coefficient grids and compute the two messages and the decoder weights in $2^{O(a^2)}$ bit operations for the displayed short binary fields. The proof of the communication bound does not use a time restriction.
