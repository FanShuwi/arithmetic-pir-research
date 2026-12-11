# Growing one-phase product using even block distances

Write the padded address length as $n=5m$. Partition each five-bit block into its radius-two Hamming ball about zero and its complementary ball about the all-ones vector. Write $c$ for the resulting $m$-bit cell index. Within each five-bit ball the 16 points allow quadratic interpolation of arbitrary Boolean functions. Indeed the all-zero ball is indexed by subsets of size at most two, and the evaluation matrix of squarefree monomials indexed by the same subsets is an inclusion matrix with unit triangular diagonal. Translation handles the second ball. For every five-bit label $w$ choose the interpolating quadratic $b_w$ agreeing with its point indicator on its own ball.

For a column $z$ take the **single** Boolean quadratic
$$
q_z(x)=\sum_{i=1}^m(1+b_{z_i}(x_i))\pmod2.
$$
On the cell $c(x)=c(z)$, this is the parity of the number $j$ of unequal five-bit blocks. Outside the cell our readout has zero coefficient. Let $d=\lfloor m/2\rfloor$, $v=d+v_2(d!)$, and set
$$
P(j)=(-1)^d\binom{j/2-1}{d}=\frac{\prod_{h=1}^d(2h-j)}{2^d d!},\qquad
K_{xz}=[c(x)=c(z)]\,2^vP(j).
$$
For even distances $2,4,\ldots,2d$ this vanishes, and $P(0)=1$. For each odd prime $p$, the residues $2h-j$ cover all residues modulo $p^e$ in each full block of $p^e$ consecutive $h$. Hence the numerator has $p$-adic valuation at least that of $d!$ whenever it is nonzero. It follows that $K$ has integer entries; at an odd distance the denominator of $P(j)$ in lowest terms is exactly $2^v$. Entrywise we have
$$
2^{v+1}I=K+H\circ K,\qquad H_{xz}=(-1)^{q_z(x)}.
$$
This holds even though neither summand vanishes at odd distances.

**Uniform rank bound with an integer factorization.** For every cell pick a base label in each of its $m$ sixteen-point alphabets. A row-function basis on that cell consists of products of indicators fixing a nonbase row symbol on a subset $S$ of blocks, allowing the empty product. A row function depending on at most $d$ blocks is spanned by products of order at most $d$: each one-block indicator has a representation in the basis consisting of the constant and the 15 nonbase indicators. Here $P(j)$ is a polynomial of degree at most $d$ in the sum of the mismatch indicators, so its expanded row function is a sum of functions each depending on at most $d$ blocks. All basis coefficients of $K_{*,z}$ are integers. The coefficient on a labeled subset $S$ is its mixed finite difference at the base labels,
$$
\sum_{T\subseteq S}(-1)^{|S|-|T|}K(x_T,z),
$$
where $x_T$ keeps the indicated row labels on $T$ and takes base values elsewhere in that cell. It vanishes for $|S|>d$. Extending each row indicator by zero off its cell, the factorization therefore has width
$$
W=2^m\sum_{h=0}^d\binom m h15^h .
$$
Every table and its integer factors can be generated in time polynomial in $N=32^m$. For example enumerating every basis term and every column and summing at most $2^m$ integer entries per coefficient uses polynomially many arithmetic operations; all entries have $O(m\log(m+2))$ bits by the displayed product. Physical signs require just a quadratic form on Boolean input. For general $N$ pad to the next $32^m$, increasing the logical database size by less than 32.

**Physical protocol.** Use the earlier root sampler on $n$ address bits. It gives local signs $s_R(g,z),s_L(g s_x,z)$ with $s_L=(-1)^{q_z(x)}s_R$. Both servers return the column factor of $K$ contracted with data and their own signs. The client weights the two replies by the row factor of $K$ at $x$; summation gives $2^{v+1}s_R(g,x)X_x$ for every seed. Each complete query is uniform in its private root registers, with an optional fixed-role bit. Each query costs $n+n^2+1$ bits-as-field-elements including role; each download costs $W$ native elements. The same quadratic phases can instead be sampled with the compressed features of the 32-record construction (one uniformly sampled bit for every monomial through degree two, including the constant). This gives two identical uploads of length D_n=1+n+binom(n,2), and the two replies each have length W. Over odd characteristic the exact scalar is invertible. It vanishes in characteristic two.

There is also a division-free same-circuit combination for every native field. Append just the independently sampled pure-three-power branch of the [archived subcubic construction](../../../arithmetic-pir-subcubic.md), before its final Bézout coefficients. That branch returns an integer identity Q_3 X_x with Q_3 a public power of three on every seed. If U_3 is its upload per endpoint including its fixed role tag, and D_3 its padded download per endpoint, the four lengths for this explicit concatenation are D_n+U_3, D_n+U_3, W+D_3, W+D_3. Each single-server marginal is a product of two target-independent complete marginals. The client removes the known local sign, then uses integer Bezout coefficients for 2^{v+1} and Q_3. This gives a unit in all characteristics with no division or field branch test. Both generators take polynomial bit time in N; Euclidean coefficients and constant multiplications do as well. The appended costs are subpolynomial in N, so the polynomial download exponent below persists. The archived whole protocol is already asymptotically better. The isolated 32-label optimum needs no companion.

Stirling's formula or the largest summand gives
$$
\log_2 W=(2+\tfrac12\log_2 15)m+O(\log(m+2)).
$$
Thus the reply width is $N^{0.790689\ldots+o(1)}$, strictly smaller in order than $N/\operatorname{poly}(\log N)$ within the raw, single-quadratic signed comparison. It remains exponentially more expensive in the address length than the archived unrestricted all-field protocol. No global PIR improvement follows.

**Odd-field support characterization.** Suppose $I=L+H\circ R$ over a field of characteristic different from two, with $H_{xz}=(-1)^{q_z(x)}$. Scale each column of $H,R$ by $H_{zz}$, producing $H',R'$, so the diagonal of $H'$ is $+1$. Write $b_{xz}=[H'_{xz}=+1]$, which is the value of a Boolean quadratic for each column. Then $C=L+R'$ has rank at most $\operatorname{rank}(L)+\operatorname{rank}(R)$, and
$$
 b\circ C=I.
$$
Conversely this last identity, with columnwise Boolean quadratics $b$, gives $I=C/2-(-1)^b\circ C/2$, with each ordinary bank rank at most $\operatorname{rank}(C)$. Thus, up to factor two in width, this full two-bank signed family can equivalently be searched through low-rank $C$ and Boolean quadratic support patterns. It imposes no condition on general nonlinear or multiple-bank whole-address readouts.

## Sharp exponent for arbitrary radial contractions on these cells

On a given sixteen-symbol product cell allow the two banks' entries to be arbitrary functions $f(j),g(j)$ of block distance, subject only to the full joint identity $f(j)+(-1)^j g(j)=[j=0]$. For $m\ge 2$ and every field of odd characteristic (also characteristic zero), at least one matrix has rank at least
$$
T_m=\binom m d15^d,\qquad d=\lfloor m/2\rfloor .
$$
Consequently when both banks vanish off their own coarse cells, the larger total bank has rank at least $2^{m-1}T_m$ even if the two functions vary by cell. This lower bound and the constructed upper bound give the same exponent. It excludes a better exponent from a new pair of radial functions on these cells. It does not require separately vanishing off-target contributions of either bank.

For the proof let $b_i$ denote the equality indicator on coordinate $i$. All radial functions have a unique expansion in $e_t(b)=\sum_{|S|=t}\prod_{i\in S}b_i$, for $0\le t\le m$. Indeed, at $k$ agreements the evaluation matrix has entries $\binom{k}{t}$ and is unit triangular over the integers. For a coefficient sequence $a_t$, the radial matrix therefore sums, with coefficient $a_t$, all tensor matrices with identity on $t$ selected coordinates and the all-ones matrix $J$ elsewhere. One sixteen-symbol vector space splits into constants and the coordinate-sum-zero subspace of dimension 15, since 16 is invertible. The corresponding weight-$h$ piece of the tensor cube has dimension $D_h=\binom m h15^h$, and the matrix acts there by the scalar
$$
\lambda_h=\sum_{t=h}^m a_t\binom{m-h}{t-h}16^{m-t}.
$$
The scalar map is upper triangular with invertible diagonal. For $h\ge d$, $D_h\ge T_m$: the sequence $D_h$ is log-concave and $D_m=15^m\ge 2^m15^{m/2}\ge D_d$. Thus a matrix of rank less than $T_m$ has $\lambda_h=0$ for all $h\ge d$, and recursively $a_h=0$ there too.

If both ranks were below $T_m$, the entries of $f+g$ would be a combination of $\binom{m-j}{t}$ with $t<d$. The $d$-th even-step finite difference of each such sequence at $j=0$ vanishes as an integer before reduction modulo the native characteristic. For example the usual step-one difference lowers order by one by Pascal's identity, and $T^2-1=(T+1)(T-1)$ for the unit shift $T$. But on $j=0,2,\ldots,2d$ the joint decoding assumption gives values $1,0,\ldots,0$ for $f+g$, with $d$-th difference $(-1)^d$. This proves the claim in every odd field, including small characteristics where polynomial interpolation with factorial denominators would be invalid. Summing rank over disjoint diagonal cells and using $\max(r_L,r_R)\ge(r_L+r_R)/2$ gives the stated total.

## A lower bound after dropping radiality and the coarse support mask

The repeated phase above has a large *constant principal submatrix*. Take address pairs of the form $(u_1,u_1,u_2,u_2,\ldots)$, fixing the last block to a common anchor if $m$ is odd. For every two such addresses $x,z$, each of their paired local terms $1+b_{z_i}(x_i)$ occurs twice, irrespective of coarse cell membership. The last anchor is fixed, so $H$ is constant on a principal submatrix of size $32^{\lfloor m/2\rfloor}$. Restricting **any** joint decomposition $I=L+H\circ R$ there gives
$$
\operatorname{rank} L+\operatorname{rank} R\ \ge\ 32^{\lfloor m/2\rfloor}.
$$
This holds in every field, with arbitrary dense matrices in both banks and no radiality, support, individual cancellation or denominator assumption. It rules out subpolynomial cost for this phase even after abandoning the radial contractions. It is a phase-family obstruction.

More generally, on a product of $m$ copies of a fixed alphabet of size $s\ge2$, suppose $H_{xz}=(-1)^{\oplus_i h_i(x_i,z_i)}$. The functions $h_i$ may be arbitrary, independently selected for the coordinates and for each $m$. Pair up positions with identical local truth tables, leaving at most $T$ unpaired positions where $T\le 2^{s^2}$ is the number of available table types. Require equality of the two letters in each matched pair and fix each unpaired letter. All paired signs cancel simultaneously for all row and column addresses in the resulting set. The constant principal submatrix has size $s^{\sum_t\lfloor m_t/2\rfloor}\ge s^{(m-T)/2}$, where $m_t$ are the table multiplicities. This yields $\max(\operatorname{rank}L,\operatorname{rank}R)\ge s^{(m-T)/2}/2=\Omega_s(\sqrt N)$ for $N=s^m$. The constants may be enormous in the unequal-table version. Row-only and column-only sign factors are absorbed by diagonal scaling. Cross-coordinate phases, dependence of a local table on the entire column, growing alphabets with unbounded type count, and unrestricted whole-address measurements are outside this general theorem.
