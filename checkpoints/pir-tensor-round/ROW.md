# A separate bound for the row-polynomial slope

In the exact convention of [Ragavan v2, Definition 5.4](https://hexagonmath.org/pdf/2612.01006v2#page=37), slope $23/3$ suffices with an absolute additive constant. This auxiliary bound is not used to deduce our communication result. The latter uses a different direct pass. Here is how to combine the two basis changes of [BALANCE](BALANCE.md) for the row question.

Use the sweep with ordinary weights $q^i$, $q=\sqrt2$. Let $d=a-1$ be the excess in a nonempty active group, $b$ the next donor size. Choose the stronger of the two moves of [BALANCE, Sections 1 and 5](BALANCE.md). Since $F$ there is 1-Lipschitz, the next excess is at most
$$
       f(d,b)=\min\{F(d)+b,\tfrac23(d+b)\}.
$$
For all nonnegative real $x,y,z$,
$$
      f(f(x,y),z)\le \tfrac25 x+\tfrac35 y+\tfrac45 z . \tag{A}
$$

**Verification of (A).** Put $v=f(x,y)$. The convex combination of the two bounds for $f(v,z)$ with weights $2/5,3/5$ gives $\tfrac25(F(v)+v)+\tfrac45 z$. It suffices to show $F(v)+v\le x+3y/2$. The case $v=0$ is immediate. If $x\ge v+F(v)$ this is clear. If $x\le5v/2-2F(v)$, use $y\ge3v/2-x$. In the remaining interval select dyadic $M$ with $M/2<v\le M$. Since $x>5v/2-2F(v)$ and $F(v)\le 2v/3$, we have $x>M/2$. Also $x<v+F(v)\le3M/2$. We show $x-3F(x)/2\ge F(v)-v/2$.

* For $x\le M$, $x-3F(x)/2\ge x-3M/4 \ge 5v/2-2F(v)-3M/4$. This suffices since $F(v)\le v-M/4$.
* For $M<x\le3M/2$, $x-3F(x)/2\ge 3M/4-x/2\ge3M/4-(v+F(v))/2$. This suffices since $F(v)\le M/2$.

Now use $y\ge v-F(x)$, proving (A).

Use the notation of [BALANCE, equation (B2)](BALANCE.md), with $d_l=0$ and $T=d_0+\sum_{j\ge1}q^j b_j$. The telescoping equality there holds for any $q>1$. Summing (A) on consecutive pairs and using $d_1\le(2/3)(d_0+b_1)$ gives
$$
  (1-2q^2/5)S\le (1+2q/3)d_0+(4/5+3q/5)(T-d_0).
$$
For the first donor the actual coefficient in relative units is at most $2/3+3q/5$ and this is covered. Hence $S\le 5(1+2q/3)T$, and each complete descent to a quotient increases the total weight by a factor at most
$$
 G=q^{-1}+(1-q^{-1})\,5(1+2q/3)=\frac{5+4\sqrt2}{3}
 < q^{11/3}.
$$
The last inequality follows by raising to the sixth power, or substituting $\sqrt2<1.415$ on the left and comparing sixth powers to $2^{11}$. Each temporary donor needs its preceding active bit to have positive excess. At depth $j$ it therefore uses index at most $1+\log_q(10D)+j\log_q G$.

For gap $h\ge2$, use the uncharted quotient recursion of [BALANCE, Section 4](BALANCE.md) with point degree $h-1$ in dimension
$$
            m=\lceil 2\log_2 D+(14/3)(h-1)\rceil+12.
$$
All indices fit at depth $j\le h-1$ because $m-j$ directions are available there. Taking the initial point to be the element one of $\mathbb F_{2^m}$ in a binary basis and any initial form taking value one on this element gives R's interpolation identity with at most $h-1$ detecting slots. The identity on scalar tests applies coordinatewise to extension-valued tests. By R, Lemma 6.9 and Proposition 6.5, with the small-row construction of [JETS](JETS.md) at length $3h-3$, we obtain
$$
 \log_2\deg P\le (3h-3)+\log_2 D+(m-1)
       \le(23/3)h+3\log_2D+12,\qquad
 \deg_{\rm entry}P\le D+3h-3.
$$
Use the product for $h=1$. The [one-variable obstruction](PASS-LIMIT.md) gives a lower slope of two. Neither estimate proves a general communication lower bound.
