# Why sparse supports cannot rescue the full-cube quadratic two-bank equation

Let $V=\mathbb F_2^n$, $N=2^n$. For any field $F$ of odd characteristic suppose that $I=L+H\circ R$, where $H_{xz}=(-1)^{q_z(x)}$ and each column uses an arbitrary Boolean polynomial $q_z$ of degree at most two. The ordinary ranks are measured in $F$. Then
$$
N\le 32(\operatorname{rank}_F L+\operatorname{rank}_F R)^8.
$$
The same proof works over every field of characteristic other than two, including characteristic zero. In particular no choice of sparse masks, arbitrary cross-column sharing, or field-dependent coefficients within this equation gives subpolynomial rank over the full Boolean address cube.

### Folding the diagonal phase

Use the matrix $M=L+R\,\operatorname{diag}(H_{zz})$. Write $w=\operatorname{rank} M$, which is at most the sum of the two bank ranks. Its diagonal is identically one. Off the diagonal $M_{xz}\ne0$ forces $q_z(x)\ne q_z(z)$. An affine 3-flat $T$ cannot have an anchor $z\in T$ such that $M_{xz}\ne0$ for every $x\in T$. Indeed, apart from $z$ all seven values of $q_z$ on $T$ would be opposite to $q_z(z)$. Their eight-bit sum would be one, whereas the restriction is a polynomial of degree at most two in three binary coordinates and has zero sum.

Conversely, every $M$ with this diagonal and this off-diagonal support property supplies $L=M/2$, $R=M\,\operatorname{diag}(H_{zz})/2$, of ranks at most $w$ each. Folding thus preserves the optimum total rank to within a factor of two.

### A low-rank matrix forces an anchored flat

This part works for a matrix over any field. In the address space fix a $k$-dimensional linear subspace $U$. A coset $P$ is good if there is an anchor $z_P\in P$ for which $M_{xz_P}\ne0$ at every $x\in P$. Choose one such anchor per good coset. If there are $g$ good cosets, build the $g\times g$ matrix
$$
B(P,Q)=\prod_{u\in U}M_{z_P+u,z_Q}.
$$
Its diagonal is nonzero. For each $u$, the factor is a row/column selection from $M$ and has rank at most $w$. Hence $\operatorname{rank} B\le w^{2^k}=:D$ by the Hadamard-product rank bound. A slightly tighter bound is $\binom{w+2^k-1}{2^k}$, since each product of $2^k$ row linear forms acts on one common column vector.

Put an undirected edge between distinct $P,Q$ if either $B(P,Q)$ or $B(Q,P)$ is nonzero. Any independent set restricts $B$ to a nonsingular diagonal matrix, so it has size at most $D$. By Turán's inequality the graph has at least $g(g/D-1)/2$ edges. Equivalently, the mean degree is at least $g/D-1$, by the standard random-ordering independent-set bound.

An edge with $B(P,Q)\ne0$ makes $P\cup Q$ an anchored flat: $z_Q$ is already an anchor for $Q$ and the product certifies all entries from $P$ into that column. Each unordered edge has one nonzero difference $d$ in $V/U$. At fixed $d$ the unordered pairs are disjoint and give distinct cosets of the enlarged direction $U'=U+\langle\tilde d\rangle$, where $\tilde d$ is any lift. Among the $N/2^k-1$ possible nonzero quotient directions some choice therefore gives at least
$$
g_{\rm next}\ \ge\ 
\frac{g(g/D-1)}{2(N/2^k-1)}
$$
good $U'$-cosets whenever the denominator is positive. Different layers can select different directions. This is an existence proof of a forbidden flat in a fixed matrix; PIR does not sample these directions.

Suppose $N>32w^8$, so in particular $w\ge1$ and $n\ge3$. At $k=0$, all $N$ singleton cosets are good and $D=w$. Since $N\ge2w$, at least $N/(4w)$ good cosets remain for some direction. At $k=1$ we therefore have $g\ge2w^2=2D$, so the edge count is at least $g^2/(4w^2)$. There are fewer than $N/2$ quotient directions and hence some dimension-two choice gives $g_{\rm next}\ge N/(32w^4)$. At $k=2$ this exceeds $w^4=D$, so an edge exists. It supplies an anchored affine 3-flat. This contradicts the quadratic parity constraint and proves the bound.

If only $m\le N$ labels are occupied, use zero rows and columns outside that subset and start with $g_0=m$. The same calculation gives $g_1\ge m^2/(4wN)$ and $g_2\ge m^4/(32w^4N^3)$ provided the active set at each of the first two stages has size at least $2D$. The assumption $m^4>32w^8N^3$ guarantees these side conditions: since $m\le N$ it implies $m>32w^8$ and $N>32w^8$; also $m^2/(4wN)>\sqrt{2}\,w^3\sqrt{N}\ge2w^2$. At the final stage $g_2>w^4$, again forcing the contradiction. Thus $m^4\le32w^8N^3$. In particular a polynomial rank lower bound survives embeddings in cubes with $N\le m^{4/3-\epsilon}$ for any fixed $\epsilon>0$.

The obstruction concerns this specific coefficient factorization for every column. Padding to a substantially larger cube and using only a thin subset of labels, changing the phase family, or decoding general seed-dependent reply matrices requires a separate argument.

### Joint cancellation across any fixed number of quadratic phases

More generally, suppose
$$
I=\sum_{h=1}^{b} H_h\circ A_h,\qquad
(H_h)_{xz}=(-1)^{q_{h,z}(x)},\qquad W=\sum_h\operatorname{rank}A_h.
$$
The phases can differ in every column and the summands may leave arbitrary residuals that cancel only after all $b$ are added. The folded matrix $M=\sum_h A_h\,\operatorname{diag}((H_h)_{zz})$ has rank at most $W$ and diagonal one. Set $\widetilde q_{h,z}=q_{h,z}+q_{1,z}$ for $h\ge2$. If all the relative phases at $x$ agree with their values at $z$, all the signs in the original sum differ from their diagonal signs by one common factor. Thus $M_{xz}=0$ for such $x\ne z$. Define the binary polynomial
$$
P_z(x)=\prod_{h=2}^b\big(1+\widetilde q_{h,z}(x)+\widetilde q_{h,z}(z)\big).
$$
It equals one at $z$ and zero at every off-diagonal row of the support of the $z$-th folded column. Its degree is at most $2b-2$. Thus an anchored affine $d$-flat with $d=2b-1$ is impossible, since every degree-$<d$ polynomial has zero sum on such a flat.

For completeness, the graph iteration forces an anchored flat of dimension $d$ in any nonzero-diagonal matrix of rank at most $W$ if
$$
N>C_{d-1} W^{(d+1)2^{d-2}},\qquad C_j=2^{\,2^j+j-1}.
$$
To verify it, let $h_0=0,\ h_j=j2^{j-1}$ for $j\ge1$. Start with $g_0=N$. While $g_j\ge2W^{2^j}$, the graph lemma gives
$$
g_{j+1}\ \ge\ \frac{2^j g_j^2}{4N W^{2^j}},
$$
and hence $g_j\ge N/(C_j W^{h_j})$ by $C_0=1,\ C_{j+1}=4 C_j^2/2^j$ and $h_{j+1}=2h_j+2^j$. The displayed strict size hypothesis ensures all these side conditions through $j=d-2$, by monotonicity of $h_j+2^j$ and $C_{j+1}\ge2 C_j$. It gives $g_{d-1}>W^{2^{d-1}}$, so an edge at the last stage produces the flat. For $d=1$ this just says that a nonzero-diagonal matrix with all off-diagonals zero has rank $N$.

It follows that a joint identity with $b$ quadratic-phase banks satisfies
$$
N\le 2^{4^{b-1}+2b-3}\, W^{b4^{b-1}}.
$$
For constant $b$, at least polynomially many total rank coordinates are necessary. For growing $b$, if $\log_2 W\le(\log_2 n)^{O(1)}$ where $n=\log_2 N$, the inequality requires $b\ge(\tfrac12-o(1))\log_2 n$. A family of phases depending more generally on the query mask can fall outside the equation.

## Re-encoding on a thin algebraic subset

Suppose the public label is an injective $E:\mathbb F_2^n\to\mathbb F_2^m$ and each binary coordinate of $E$ has degree at most $e$. Every columnwise quadratic on encoded labels pulls back to degree at most $2e$ on the original full cube. The folded-matrix argument therefore forces an anchored flat of dimension $2e+1$ when $N>C_{2e} W^{(2e+2)2^{2e-1}}$. This does not require any affine plane in the image of $E$. For example, the sparse graph encoding $x\mapsto (x,x^3)$ over $\mathbb F_{2^n}$ has $e\le2$, since squaring is binary-linear and field multiplication is binary-bilinear. The threshold gives width $\Omega(N^{1/48})$ for one quadratic phase on this encoding. Permuting all labels of an entire cube also preserves the original rank obstruction simply by reindexing. Arbitrary sparse, high-degree encodings still require a different argument.
