# When a dual test must reuse the same label many times

[The partition construction](FIBRES.md) works for every fixed $k$ but uses a very large face. Could a better choice of cells make that proof yield a quadratic logarithm? For the complete degree-$k$ directions there is a quantitative obstruction. It applies even if the cells are arbitrary annihilating subsets, the two partitions are nonlinear, or a label is allowed many occurrences. The proof uses [the color and entropy approach](../pir-galactic-boolean-round/COVER.md) with a uniform-in-$k$ bound, **local** uniqueness, and a count of paths with no repeated label. The dependence of the old constant on $k$ would matter here.

## 1. Uniform graph estimate

Let $k\ge12$, $\eta=2^{1-k}$. Take a nonempty bipartite graph with $M$ edges, $V$ nonisolated vertices, $d=2M/V$, $T=\log_2(2M)$. A vertex carries a binary vector. The vector sum at the endpoints of an edge labelled $x\in\mathbb F_2^w$ gives the list $V_k(x)$ of all nonconstant squarefree monomials of degree at most $k$ (a common linear map on the vectors is enough). Labels on the edges at any single vertex are distinct. A fixed label can occur at most $L$ times in the whole graph. Then
$$
 \boxed{\quad
 \log_2 L\le 2^{k-10}\quad\Longrightarrow\quad
 d<\frac{5}{4\eta}\,T^{64\eta}.
 \quad}                                                         \tag{1}
$$
This estimates a graph used in a proof, not a PIR cost.

**Paths.** A nonempty set of distinct labels summing to zero on every monomial of degree at most $k$, **including 1**, has at least $2^{k+1}$ elements. For $k=0$ this follows by parity. Otherwise the set contains distinct points, so split at a coordinate taking both values. On each half the claim applies with $k-1$, by multiplying tests by the coordinate or its complement.

In any subgraph with average degree at least $5/(4\eta)$, delete vertices of current degree less than half that initial average, leaving a nonempty graph of minimum degree $\Delta\ge 5\cdot 2^{k-4}$. From a root grow walks of length $s=2^{k-3}$ using no label twice. There are at least $\Delta(\Delta-1)\cdots(\Delta-s+1)$ walks by local uniqueness. Two ending at the same vertex have the same unordered label set. Indeed the symmetric difference has even size at most $2s<2^{k+1}$ and vanishing monomial sums by telescoping along the two walks. The preceding observation forces it to be empty. Any ordering from the root gives at most one walk. Thus there are at least $\binom{\Delta}{s}\ge 2^s$ endpoints. In particular for the subgraph itself
$$
                  T\ge s,\qquad (k+\log_2 L)/T\le1/32.           \tag{2}
$$
The second inequality uses $k/2^{k-3}\le3/128$ for $k\ge12$.

**Color.** Pick $k-1$ independent uniform binary *affine* forms on the label bits and let $Z_x$ be their product. Then $\Pr(Z_x=1)=\eta$ including at label zero, and $Z_x,Z_y$ are independent for $x\ne y$. Give each vertex a color by a linear map so the sum of endpoint colors is
$$
                        (1,x)\,Z_x .
$$
All these coordinates have degree at most $k$ and the constant term is available by appending 0 at left and 1 at right **before** the map. Thus the colors agree exactly when $Z=0$. On disagreement the two colors determine the label, though possibly not the edge.

Pick an independent uniform edge followed by a fair choice of endpoint. For a fixed coloring let $q(c)$ be the probability of endpoint color $c$ under this sampling and $I=-\log_2 q(c)$ at the chosen endpoint. Always $0\le I\le T$. Given the coloring and $Z=1$ the edge is uniform on the $M_1$ disagreeing edges. A pair of colors then has conditional entropy at least $\log_2(M_1/L)$ because its fibre has size at most $L$. Cross entropy of each endpoint marginal against $q$ bounds its own entropy from above, so
$$
 \mathbb E[I\mid Z=1]\ \ge\ \tfrac12\log_2(\eta M/L).             \tag{3}
$$
Here the coloring is weighted by $M_1$ and we used convexity of $u\log_2 u$ with value zero at zero.

Write $p=1-\eta$ and let $b_v$ be the fraction of disagreeing edges at the chosen endpoint $v$. Conditional on the vertex and coloring, $\mathbb E[Z]=b_v$ in the sense of averaging over the incident edge. Local uniqueness gives
$$
  \mathbb E b_v=\eta,\qquad \operatorname{Var} b_v
     =\sum_v\frac{\deg(v)}{2M}\frac{\eta p}{\deg(v)}=\frac{\eta p}{d}.
$$
The difference $\mathbb E[I\mid Z=1]-\mathbb E[I\mid Z=0]$ is $\operatorname{Cov}(I,b_v)/(\eta p)$. Using $\operatorname{Var} I\le T^2/4$ bounds its absolute value by $T/(2\sqrt{d\eta p})$. This factor of two matters. No independence of $I$ and $b_v$ is being asserted.

For a same-color edge let $M_c$ count the edges with both endpoints of its color. Then $M_c\le M q(c)$. Whenever $d\ge5/(4\eta)$, (2), (3) and $1/(2\sqrt{d\eta p})<9/20$ give
$$
 \mathbb E[\log_2(2M_c)\mid Z=0]
 \le T/2+(k+\log_2 L)/2+T/(2\sqrt{d\eta p})
 <(31/32)T.                                                     \tag{4}
$$

**Descent.** Take a nonempty subgraph maximizing $d/T^\beta$ for $\beta=64\eta$. If (1) fails anywhere, on this subgraph $d\ge5/(4\eta)$, so (4) holds. Use its $T,M,V$ and put $\rho=VT^\beta/M$. Every nonempty same-color subgraph has at least $\rho M_c(\log_2(2M_c))^{-\beta}$ vertices, where the negative power applies to the logarithm. They have disjoint vertex sets. Taking expectations and using convexity of $u^{-\beta}$ gives
$$
 V\ \ge\ \rho p M\,\mathbb E[(\log_2(2M_c))^{-\beta}\mid Z=0]
 \ \ge\ V p (32/31)^\beta\ >\ V .
$$
The last inequality follows from $-\ln p\le\eta/p<2\eta$ and $64\ln(32/31)>2$. This proves (1).

## 2. Consequences for the design problem

Use all directions $V_k$ on $w$ bits and allow different degree-$\le k$ controls in the label at the two roles, with arbitrary dependence on the local mask. In a binary dual certificate for failure of
$$
             P(x,Y)+Q(x,Y+V_k(x))=f(x)
$$
on all pairs, take one graph edge $(Y,Y+V_k(x))$ per equation used an odd number of times. Such certificates exist for every inconsistent system by elimination. Both endpoint contributions must vanish for arbitrary local coefficients, so the incident labels sum to zero on all monomials through degree $k$, including 1. The labels are locally distinct, and the paths observation gives minimum degree at least $2^{k+1}=4/\eta$. The graph is nonempty as it must give an odd sum on the right side.

* If the labels are globally distinct, (1) implies
$$
            w+1\ge T>(16/5)^{1/(64\eta)}.
$$
Thus witnesses using one edge per label, in particular any better partition of the type in FIBRES with $b=c=k+1$, **need doubly exponentially many free coordinates in $k$**. A proof using just this balanced test on a complete degree-$k$ dictionary cannot on its own take $k$ larger than $O(\log\log w)$, far below $\Theta(\log w)$ as needed to match a quadratic logarithm by layer counting.
* More strongly, set $L_0=2^{2^{k-10}}$. Keep at most $L_0$ occurrences of each label and call the surviving edge count $M'$. Although local degree cancellations may be lost, (1) still applies to this subgraph. Its average degree is at least $(M'/M)4/\eta$, and $\log_2(2M')\le w+1+2^{k-10}$. Therefore
$$
      \frac{M'}M < \frac{5}{16}\,(w+1+2^{k-10})^{64\eta}.
$$
If $\log_2(w+1)=o(2^k)$ as $k$ grows, at least $11/16-o(1)$ of the occurrences must be discarded. In particular **a single label has to appear more than $L_0$ times**. This is a requirement on the dual test, not on honest executions or on the number of keys in an upper bound. An empty set of dual witnesses is also possible.
* For a small separation independent of the asymptotic constants, take $w=6$, query cap 2, control caps 1. An injectively labelled witness would have minimum degree 4 and girth at least 8 by the paths observation. From a central edge grow disjoint trees three steps out on each side. This needs at least $2(1+3+9+27)=80$ vertices and 160 edges, exceeding 64 distinct labels. But the [exact incidence test](ORBIT.md) with [log](orbit.log) excludes a solution for the point mass, so some dual witness **with repetitions** exists. This does not require finding its vertices individually.

The growth constraint on repetitions has a reason. Over a $(k+1)$-flat take the full binary span of its monomial vectors as masks and all edges for all labels on that flat. Every vertex has the required zero moments. Each label is repeated at most $2^{2^{k+1}}$ times, of the same doubly exponential scale. The number of repetitions is even, so this example does not detect any $f$. The syndrome on $f$ remains an additional essential requirement. The argument gives no lower bound on interactive or general two-server PIR.

## 3. Cost of moving off the Boolean cube in a dual proof

A useful comparison with the [formal split](FORMAL-SPLIT.md) is possible when the interpolation is in the **original coordinates**. Suppose a linear parity test over an extension of $\mathbb F_2$ uses at most $J$ evaluations per label at virtual left masks $u$ and their formal right partners $u+V_k(x)$. Assume the test kills every choice of the two endpoint coefficients of degrees at most $k$ and gives a nonzero syndrome on the desired function. If each $u$ has at most $s$ coordinates outside $\{0,1\}$, then it expands on the honest cube into at most $2^s$ edges. Indeed its weight at $y$ is
$$
                     \prod_j(1+y_j+u_j).
$$
This follows by multilinear interpolation. On the right, interpolation at $u+V_k(x)$ uses exactly these weights at $y+V_k(x)$. Add the weighted tests and apply a binary linear functional taking the nonzero syndrome to one. The resulting binary dual certificate uses no more than $J2^s$ masks per label. Thus in the growing regime above one needs
$$
                       s+\log_2 J>2^{k-10}.
$$
A change of basis on the masks over an extension may itself entail dense interpolation, even if the new vector has few non-Boolean entries. Only the actual support in the honest edge basis justifies this use of (1).
