# An affine private address and a punctured binary flat at every starting point

This tests an adaptive approach to two-server bit PIR. It allows the table to determine all the directions. The lower bounds here concern the **address**, and apply even when A is permitted to send a long description. They use a one-bit answer and a fixed form of the last decoding step. [SLOTS](SLOTS.md) treats a particular way of constructing such addresses, including an asymptotically sharp obstruction to making them small. These are not lower bounds on unrestricted PIR.

## 1. Experiment

Let $N=2^n$. For each database, with truth table $f$ on $\mathbb F_2^n$, server A sends the client a random plan without receiving any request. A plan specifies $q\in V=\mathbb F_2^m$, a binary matrix $L$ of size $m\times n$, and a bit $p$. The client sends B
$$
                               q+Lt .
$$
B replies with a bit $g(q+Lt)$, and the user adds $p$. Everything in the plan, its distribution and the coloring $g$ can depend on the whole database. The plan can be described implicitly. The last pad $p$ is independent of $t$ given the plan. Private B coins independent of the plan are allowed in the lower bounds. The plan can also include randomness drawn by the user before applying the affine map.

All four traffic lengths in the explicit matrix implementation are
$$
                        (0,m,(n+1)m+1,1).
$$
A's view is independent of the target. The TV requirement $\eta$ on B compares the actual complete views between targets at each fixed database. In particular their address marginals are within $\eta$. Use worst-case error $\epsilon$. No program for $f$ is given to the client in advance. Allowing the user to consult $t$ again in the final decoder changes this question, even if that decoder tests a single equality.

The minimum $m$ for **all** tables of $n=1,2,3$ bits of input, at zero error and perfect privacy, is respectively $1,3,6$. For $n=4$ it lies in $[8,9]$. The same numbers and interval apply if one only asks for the singleton table. The upper bounds use uniform addresses and deterministic permutations of the initial address for each fixed target and word. The lower bounds do not assume either property.

## 2. Two tests using just a singleton table

Put $D=2^n-1$. The following inequalities suffice:
$$
 \begin{array}{c|c}
 \text{condition}&\text{necessary address width}\\ \hline
 2N\epsilon+\eta<1&m\ge 2n-1\\
 n\in\{3,4\},\quad
 (1+D+D^2)N\epsilon+(D+2D^2)\eta
      <(1-2\epsilon-\eta)/2&m\ge 2n .
 \end{array}                                                     \tag{1}
$$
For the first line use $n\ge1$. The second condition implies the first. Bounds for a single table use only errors and TV for that table. In particular arbitrarily expensive computation or a highly nonuniform address law cannot circumvent the first test with leakage $o(1)$ and error $o(1/N)$.

Take $f(t)=[t=0]$. Use one random B tape throughout, inducing a coloring $g$. A plan is good if all its answers are correct under that tape. With the true joint law the bad mass is at most $N\epsilon$. From a good plan,
$$
     F_q=q+\operatorname{im} L
$$
is an affine $n$-flat, since no nonzero $t$ can give the address $q$. All points except $q$ have the opposite color to $q$. For two good starting addresses of opposite colors, their flats can intersect **only in the two starting addresses**. If they meet at all their intersection size is at least $2^{2n-m}$. Thus $m<2n-1$ rules out any such intersection. At equality $m=2n-1$ an intersection forces **both** incidences, and the intersection is exactly the pair. In particular on good starting points
$$
  y\in F_x,\quad y\ne x\qquad\Longrightarrow\qquad x\in F_y .       \tag{2}
$$

Here are the sampling details. Write $\pi$ for the law of $q$. Given a starting address, draw a plan according to its conditional law there, using an arbitrary bad dummy plan outside the support. Following any fixed displacement $t\ne0$ from $\pi$ gives an address law within $\eta$ of $\pi$. This remains true conditional on the B tape because the plans are independent of that tape. Starting at $\pi$ and using a fixed sequence of $j$ displacements with fresh conditional draws therefore ends within $j\eta$ of $\pi$ by contraction. Keep the same B tape. The probability of a bad plan at such an endpoint is at most $N\epsilon+j\eta$ after averaging over the tape. Just one step and two good plans prove the first line, since the endpoint on this step has opposite color and lies in both flats.

For the second line, at each tape call a color of smaller cardinality in **all of $V$** color zero, breaking ties arbitrarily. Its probability at the start, averaged over tapes, is at least $(1-2\epsilon-\eta)/2$. Indeed the two colors at $q$ and $q+Lt$ are opposite except on a set of probability at most $2\epsilon$ for any fixed $t\ne0$, and their marginal probabilities of being the smaller color differ by at most $\eta$. Draw the entire depth-two tree, using all $D$ nonzero displacements at each internal node. The union bound on bad plans at all nodes is at most the left side of the second condition. Thus one can fix a tape and a tree in which the root has color zero and **every** plan is good. Repetitions of the same address require no consistency of the chosen plans.

## 3. Why equality fails in dimensions five and seven

Translate the good root to $0$ and let $S=F_0$ be its linear $n$-space. Write $M=2^n$. Each $s\in S\setminus\{0\}$ has color one. Its chosen flat $F_s$ is a linear space, since it contains zero by (2). It meets $S$ in $\{0,s\}$. Its projection to $V/S$ is onto and each coset meets it in exactly two points, differing by $s$.

Choose a nonzero coset $C$ containing at most $M/2+1$ points of color zero. There are $M/2-1$ nonzero cosets, and at most $M^2/4-1$ zero points outside $S$. In $C$, draw the edge $F_s\cap C$ for each $s\ne0$. Both endpoints have color zero and were reached at depth two. After identifying $C$ with $S$ we have a simple graph on its nonisolated vertices $T$, with
$$
   |T|\le M/2+1,\qquad
   \{y+z:\{y,z\}\text{ an edge}\}=S\setminus\{0\}
                    \quad\text{without repetitions}.              \tag{3}
$$
For $y\in T$ take any one good plan there. The differences on all edges incident to $y$ are exactly $F_y\cap S$. In one direction use (2) on $y\in F_s$. Conversely any $s\in F_y\cap S$ is nonzero by color and gives $y\in F_s$ again by (2). Thus the neighbor set $B_y$ is an affine space of dimension $k_y\ge1$ since the intersection is nonempty in ambient dimension $2n-1$. In particular every degree is a power of two at least two.

If $y,z$ are adjacent, the direction spaces of $B_y,B_z$ have trivial intersection. Otherwise the two affine sets of incident differences share at least two elements, whereas only the edge $\{y,z\}$ can belong to both. So $k_y+k_z\le n$. If equality holds, the two **neighbor sets** meet at exactly one point, since their direction spaces are complementary.

* At $n=3$, the degree sum is 14, with at most five vertices and degrees two or four. At least two vertices must have degree four. Two such vertices on at most five points are adjacent, impossible by the dimension bound.
* At $n=4$, the degree sum is 30, with at most nine vertices. A vertex of degree eight would have eight neighbors all of degree two, giving only 24 in total. So all degrees are two or four, with at least six fours and at most three twos. Fix a vertex $y$ of degree four. All its neighbors of degree four must have **exactly one** neighbor in $B_y$ by complementarity. The graph induced on $B_y$ cannot have two disjoint edges, since the four points form an affine plane and the two differences would coincide. If three of its vertices have degree four globally, the fourth vertex, if of degree two, can have at most one incident edge in $B_y$ because it is adjacent to $y$. Thus at least three vertices in $B_y$ would have induced degree one and all would have induced degree at most one. This forces two disjoint edges. Consequently every four has at least two neighbors of degree two. The twos have too little total degree.

This proves (1). The argument only needed two levels of good transitions. It does not extrapolate the two small impossibilities to all larger dimensions.

## 4. A second test for any table of high Boolean degree

Assume the initial address is uniform and the update is a permutation for every target. In this part $L=L_q$ and $g$ are deterministic for each fixed word, with exact answers. Let $d=\deg f\ge2$. Then
$$
             d\le\deg g\le m-d+1,\qquad 2^d\mid\widehat G(\beta)
                   \quad(\beta\in V),                              \tag{4}
$$
where $G=(-1)^g$ and the Walsh transform is an **unnormalized integer sum**. In particular $m\ge2d-1$ for every such table, including every odd-weight table when $d=n$. No permutation needs to be linear in $q$.

Restrict $t$ to an input coordinate face of dimension $d$ on which the truth table has odd weight. Such a face exists by selecting a top monomial. Rebase the address at that face's zero point, possible by the permutation there, and replace $f$ by its restriction plus its new constant. Now $G(q+L_q t)=G(q)(-1)^{f(t)}$, and $\deg g\ge d$ by restriction. Also $G$ is balanced by any target with $f(t)=1$. For each $\beta\ne0$ and $\alpha\in\mathbb F_2^d$, orthogonality gives
$$
  2^d\sum_{q:L_q^\top\beta=\alpha} G(q)(-1)^{\beta\cdot q}
                    =\widehat G(\beta)\,\widehat{(-1)^f}(\alpha).
$$
The sum on the left before multiplication by $2^d$ is even. Indeed replacing $G$ by one makes the left side zero by the permutation requirement and orthogonality. The second factor on the right has 2-adic valuation one, since the weight is odd and $d\ge2$. This proves divisibility. On any coordinate face of dimension at least $m-d+2$, the sum of $G$ is a signed sum of its Walsh coefficients divided by at most $2^{d-2}$, hence divisible by four. Since $m\ge d$, the dimension is at least two. The number of ones of $g$ on every such face is even, giving the degree bound.

## 5. Positive controls

[The slot construction](SLOTS.md) gives $m=1,3,6,9$ at $n=1,2,3,4$ respectively for **all** truth tables. With the explicit plan the full costs are $5,14,32,56$ bits respectively. Using the slot format in equation (1) of SLOTS reduces the last three totals to $10,23,40$ respectively. Neither format beats direct download in these examples. A different positive control for the singleton for all $n$ is the following masked form of [Ishai's survey, Section 4.2.4, Facts 4.22–4.23 and Claim 4.24](https://www.cs.columbia.edu/~tal/6261/SP20/reading/rand-survey.pdf#page=21) from Ishai–Kushilevitz. Use its reflected version, swapping the triangular roles by reflection across the antidiagonal.

Let $J$ have ones on the first subdiagonal and zero elsewhere. Use
$$
    M(t)=J+\operatorname{diag}(1+t_1,\ldots,1+t_n)+p E_{1n}.
$$
Its determinant is $[t=0]+p$ over the binary field. Draw $p$ fair, $R$ uniform upper unitriangular, and $U$ upper unitriangular with independent fair bits above the diagonal only in its first row. Send to B the $m=n(n+1)/2$ entries on and above the diagonal of $UM(t)R$. These are affine functions of $t$. B takes the determinant with the fixed lower entries restored.

For fixed $t$, rows $i=n,\ldots,2$ determine $R$ uniquely from row $i-1$ of $R$ plus $(1+t_i)$ times the already known row $i$ of $R$. The remaining random bits of $U$ add arbitrary combinations of the resulting lower rows to the first row, and $p$ adds the last coordinate unit. These $n$ vectors form a basis. Thus the transmitted address is uniform and the update from its value at $t=0$ is a permutation. This also works for $n=1$. The explicit traffic is $(0,m,(n+1)m+1,1)$ with the general plan. For just the publicly fixed singleton the user could instead receive the $m$ random bits and implement the public formula locally. The server work to build the explicit plan is $O(n^4)$ bit operations by evaluating at zero and the coordinate units, and B can use cubic time and quadratic storage. This method by itself asks for a short determinant program for the desired table. Counting all $n$-input affine matrices with $k^2$ entries gives at most $2^{(n+1)k^2}$ choices, so a full table family cannot have $k=N^{o(1)}$ via this common determinant decoder.

## 6. Scope and comparisons

* [ROUTING](../pir-tensor-transfer-round/ROUTING.md) discusses affine plans with an additional **target-dependent** affine output pad and a reduction to decomposable randomized encodings. [Ball–Crawford-Kahrl–Podolskii–Prior, arXiv:2610.21216v2, Sections 2.3 and 3](https://arxiv.org/pdf/2610.21216v2) price the separate owner messages in OR protocols. The quantity $m$ here is the single mixed address the client transmits. Its order need not agree with the sum charged for separate owners.
* The two color classes give two induced point–flat matchings in the exact full-support experiment. Compare [Hunter–Pohoata–Verstraëte–Zhang, arXiv:2601.19879v1, Definition 1.1](https://arxiv.org/pdf/2601.19879v1) for the point–line question, and [Ellis, arXiv:1003.2960v1](https://arxiv.org/pdf/1003.2960v1) for irredundant **coordinate** subcubes. Here the directions are arbitrary and each color supplies witnesses for the other. A single irredundant family would not justify (2). The earlier [LINES](LINES.md) treats one field parameter and a different geometric restriction.
* At $m=2n-1$ with all points good, the indicators of $F_x$ at the points of either color interpolate singletons on that class. They have degree at most $n-1$, by the affine equations of a flat. The dimension of this polynomial space is $2^{m-1}$. Thus each color is an information set and each such indicator is unique, a special maximum-algebraic-immunity condition. For the underlying annihilator criterion see [Limniotis–Kolokotronis–Kalouptsidis, ePrint 2012/046, Theorem 1](https://opencryptology.org/2012/046.pdf#page=2). The interpolation requirement alone does not give the affine shapes of the neighborhoods used in Section 3.
* Run `python3 -B islands.py | diff -u islands.log -`. An independent finite search tries affine neighbor sets, tracks the used differences and checks (3). It verifies the small obstructions without using the degree-sum argument. It also tests the reflected determinant map on all inputs and coins up to order four. The checks for SLOTS are separate.
