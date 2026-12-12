# Removing a common nonlinear function on many genuine edges

For the bit lower bound, the joint radical in [BINARY](BINARY.md) need not have a small defect. Here we use a metric on **local functions**, retaining edges inside balls at a cost depending on the number of balls at each name. The proof covers high individual ranks on both sides. No bipartition or parity condition on the quadratic support graph is used.

## Statement for arbitrary binary quadratic lists with a local covering bound

Use the model, statistical errors, trimming and notation of [LOWER](LOWER.md), with $N$ independent bits, list lengths $b_s$ of quadratic **Boolean** observations, fixed bit uploads $u_s$, arbitrary subsequent local processing and any joint decoder. Write $b=b_L+b_R$, $\Delta=1-\epsilon/\tau-\zeta_L-\zeta_R>0$ and $w=b/2+\log_2(1/(1-2\tau))$, with $0<\tau<1/2$. The number of transmitted bits per answer is $b_s$ when the measurements themselves are returned. The number of observations, rather than the width of any subsequent compression, occurs below.

For each local name form the binary polar matrices of all XORs of its measurements. For $Q(x)=c+\ell\cdot x+\sum_{i<j} A_{ij}x_i x_j$ the polar matrix is the symmetric $A$ with zero diagonal. Assume at each name these matrices are covered by at most $L_s$ balls of radius $R$ in rank distance with alternating centers, and let $L=\max_s L_s$. All balls and centers can depend on the name. For a fixed role $s$ and any integer $h\ge1$, put
$$
 \delta=\Delta(2^{u_s}L_s)^{-1/h},\qquad
 t=(b+1)(R+1)+h(2R+\lfloor2w\rfloor)+1,\qquad H=\binom{t+k}k.
$$
For all integers $d\ge k\ge1$,
$$
  \binom dk > 2^{u_s} L_s H
        \quad\Longrightarrow\quad
                  \delta N\le k(2dk+1)L H . \tag{C1}
$$
There is **one** destination-list cost $L$ on the right, with no product over the two names or over derivative steps.

In particular if $b,R,\log(1/(1-2\tau))$ are at most polylogarithmic in $N$, $\Delta=\Omega(1)$, and $L\le N^{1-\alpha}$ for any constant $\alpha>0$, **each** upload in bits is $\Omega(\log^2 N/\log\log N)$. We may assume the upload in question is at most $\log^2 N$. Use
$$
 h=\max\{1,\lceil2(u_s+\log L_s)/(\alpha\log N)\rceil\}
$$
so $t$ is polylogarithmic and $\delta N/L\ge\Delta N^{\alpha/2}$. The degree-one calculation following (5) in [LOWER](LOWER.md) applies with $u_s+\log L_s$ and this new effective record count. Subtracting $\log L_s=O(\log N)$ preserves the conclusion. The upload to the other role need not be bounded. In particular no condition on the partner's name length enters this partition.

A sufficient example is an arbitrary polylogarithmic number of linear measurements together with at most $(1-\alpha)\log N$ independent quadratic parts per name, no matter how large the individual polar ranks. The total answer length can exceed $\log N$ by any fixed power of $\log N$. One can also add polylogarithmically many more quadratic measurements of individually polylogarithmic polar ranks without changing the conclusion, by increasing $R$ by the sum of these ranks. For comparison, [Ragavan v2, Remark 11.10](https://hexagonmath.org/pdf/2612.01006v2#page=121) allows one unrestricted server but asks for very little residual entropy after linear tests at the other. Large-rank quadratic parts can carry almost a full bit of residual entropy each, even for a fixed number of such parts. For instance for two disjoint rank-$r$ nonsingular quadratic blocks, conditioned on any $d$ linear tests, each of the three nonconstant parities has conditional bias at most $2^{-(r-2d)/2}$ on every nonempty fiber. Restricting to codimension $d$ costs at most $2d$ ranks. By Fourier inversion the two bits then have conditional entropy $2-o(1)$ if $r-2d\to\infty$. This example concerns the structural hypothesis, not a PIR protocol.

## A metric interpretation

For a bit function $f$ let $m(f)$ be the least number of binary linear tests that determine $f$. Equivalently $m(f)$ is the codimension of its translation stabilizer. Define
$$
             D(f,g)=\min_{\ell\ \mathrm{linear}} m(f+g+\ell).
$$
The triangle inequality follows by concatenating tests. This pseudometric ignores affine changes. For a quadratic $f+g$, it is exactly the rank of the polar matrix. Indeed a translation preserving any affine modification must lie in the radical. The constant derivative on the radical is a linear functional there, so extends and can be cancelled. Also $m(f+g)\le D(f,g)+1$. If $f+g$ has nonzero sign correlation against $(-1)^{x_i}$, the vector $e_i$ belongs to the span of the tests for $f+g$. Otherwise translation by an element of their common kernel flips just the target sign in that expectation.

After trimming, for each surviving tape choose a parity of the two lists with absolute correlation at least $2^{-w}$ as in [BINARY, Section 2](BINARY.md). Denote its two local functions by $f,g$. Then $D(f,g)\le\lfloor2w\rfloor$ by the squared bias formula. At a name assign each possible local parity to one of its covering centers within distance $R$, represented by any quadratic form with the specified polar. The centers are now functions.

## Partition what is actually used

Make a bipartite graph with vertices the pairs (name, center number) that occur on the surviving tapes. A tape gives a real edge connecting the assigned centers for $f,g$. Keep its original target and trimmed weight, allowing repeated edges. Adjacent center functions have distance at most $2R+\lfloor2w\rfloor$. Put $K$ equal to the number of vertices of the role $s$ under study, so $K\le2^{u_s}L_s$.

Choose a uniform common integer radius $j\in[1,h]$ and a uniform random order of the $K$ vertices of role $s$. Each vertex on either side is assigned to the earliest such vertex at graph distance at most $j$. These assignments always exist, since every vertex in the graph is incident to an edge. For a fixed edge let $K_l$ be the number of possible centers of role $s$ within graph distance $l$ of **at least one** endpoint. Then $K_0=1$ and $K_h\le K$. The earliest of the $K_j$ possibilities lies among the $K_{j-1}$ with probability $K_{j-1}/K_j$. In this event both endpoints are assigned to it. Averaging over $j$ and using arithmetic-geometric mean, the chance of being kept is at least
$$
 \frac1h\sum_{j=1}^h\frac{K_{j-1}}{K_j}
      \ \ge\ (K_0/K_h)^{1/h}\ \ge\ K^{-1/h}.
$$
Choose a partition preserving at least $\delta$ average target mass. The surviving marginals remain dominated by the original reference measures. This is an averaging argument over actual edges. No assumption of privacy after conditioning on the center numbers is made.

## Common subtraction and a short list of row spaces

Write $B$ for the local center function at a vertex and $A$ for the center function of the vertex to which it was assigned. Then $m(B+A)\le h(2R+\lfloor 2w\rfloor)+1$. For all parities $f$ assigned to this same local center, the functions $f+B$ lie in the span of the local list and $B$, a space of dimension at most $b_s+1$. Take a basis **from this family**, each member requiring at most $R+1$ tests. Concatenating these tests and the ones for $B+A$ gives a single space of at most $t$ linear rows determining $f+A$ for every such $f$.

On a kept edge both vertices have the **same** $A$. Thus $f+g=(f+A)+(g+A)$ is determined by the two row spaces. Its nonzero correlation forces $e_i$ to lie in their sum. A name has at most $L_s$ choices of spaces. They now depend only on the local name and the center number. Center numbers themselves may be selected by the whole tape. All of this is for the lower-bound argument, with no messages added to the actual protocol.

Apply the proof of (5) in [LOWER](LOWER.md) to the resulting local linear maps. At the starting role each name gives at most $L_s H$ homogeneous equations. At a derivative crossing, take the union over at most $L$ choices at the destination name, giving at most $(2dk+1)LH$ targets there. Sum using the dominating law of the **name**, not a law conditioned on any choice. This proves (C1).

The same argument holds with arbitrary Boolean measurements if the covering condition holds in $D$ and the selected correlated parities obey a bound on $D(f,g)$ in place of $\lfloor2w\rfloor$. Small correlation loss alone does not imply this last condition outside quadratics. Even inside quadratics the number of centers can be too large. For example independent forms on disjoint blocks, each of rank greater than $2R$, require a distinct ball for each XOR. This proof does not yield a lower bound for all binary quadratic protocols.

The exact path test in `cluster_check.py` verifies the shared subtraction with a large defect of the kind in [BINARY](BINARY.md), and counts the partition probabilities and label overhead. Its edges have genuine recovery identities. It is not a private query distribution and is only a check of the local and graph lemmas.


## Extension to characteristic-two native records

Here the records are independent uniform elements of $K_0=\mathbb F_q$, $q=2^e$. Keep the error and TV assumptions, and use lists of $b_s$ arbitrary native quadratic measurements with arbitrary postprocessing. Upload widths $u_s$ are in bits (use $u_s=U_s\log_2 q$ for native uploads). Put
$$
 L_s=1+(q^{b_s}-1)/(q-1),\quad L=\max_s L_s,\quad
 r=\left\lfloor b+2\log_q(1/(1-2\tau))\right\rfloor .
$$
Then (C1) applies with $t=(3h+1)r+2$ and the same formula for $\delta$. In particular for bounded lists, fixed positive $\Delta,1-2\tau$ and $L\le N^{1-\alpha}$, each upload is $\Omega_\alpha(\log^2 N)$ **bits**, allowing the constant to depend on the list and bias bounds. Indeed assume $u_s\le\log^2 N$, use the same $h=O_\alpha(\log N)$ as before and now $t=O(\log N)$. When $q=N^{\Theta(1)}$ the conclusion gives $\Omega(\log N)$ native symbols in the indicated range of list lengths. It does not preclude subpolynomial upload. The positive-power lower bound in [INSEPARABLE](INSEPARABLE.md) is stronger when one scalar side suffices.

To prove the extension, use the character choice of [CUBIC, Section 1](CUBIC.md) with $p=2$ in its Fourier step. The chosen linear blend of observations minus $X_i$ has bias at least $(1-2\tau)q^{-b/2}$. The polar of a quadratic is the bilinear form $B(x,y)=Q(x+y)-Q(x)-Q(y)+Q(0)$. The same square-bias calculation gives polar rank at most $r$, since the inner average over $x$ is zero unless $B(x,y)$ is identically zero in $x$.

At each name use one label for zero local multipliers and one label for each projective class of nonzero multipliers. Choose representative quadratic polynomials at these labels (including the zero polynomial), so that on any retained tape the blend is $aP+b'Q$, $a,b'$ nonzero. If a zero label was used its scalar may be one. The distance between two polar matrices is now the minimum of $\operatorname{rank}(A-cB)$ over $c\in K_0^\times$. It has the triangle inequality by multiplying the two aligning scalars. Adjacent vertices have distance at most $r$.

Partition this graph as before. At a cluster anchor write $C$ for its polar and $W$ for its polynomial. Every vertex with polynomial $P$ in the cluster has a fixed scalar $c_P\ne0$ with $\operatorname{rank}(B_P-c_PC)\le hr$. If $\operatorname{rank} C>(2h+1)r$, any retained edge in this cluster satisfies $a c_P+b' c_Q=0$, since the polar of the blend has rank at most $r$. In that case use $P-c_P W$ and $Q-c_Q W$ as local functions, keeping the blend unchanged. In clusters with $\operatorname{rank} C\le(2h+1)r$ use the original functions. In either case each local function has polar rank at most $(3h+1)r$.

A native quadratic with polar rank $d$ in characteristic two is determined by at most $d+2$ native linear forms. Use $d$ forms determining the quotient by the radical and evaluate on a linear section. The residual on the radical, after subtracting its constant, is linear plus the square of a linear function in native coordinates, since the field is perfect. Hence two more linear tests suffice. A nonzero correlation against the target character now forces $e_i$ to lie in the sum of these native row spaces. Otherwise their common kernel permits **all** target translations and the character average vanishes. Apply the same list version of (5).

This projective alignment is necessary in this proof. Allowing arbitrary nonzero rescalings in the graph metric but subtracting the same unscaled polynomial on every vertex would generally change the chosen blend.
