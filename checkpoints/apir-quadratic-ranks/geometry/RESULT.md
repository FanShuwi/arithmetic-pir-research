# A distance-mod-four signed family and its limits

Let the addresses be the binary cube of dimension $n$, with $N=2^n$. We seek an integer signed two-bank factorization
$$
c I=A+H\circ B,\qquad H_{xz}=(-1)^{q_z(x)},\qquad \deg_{\mathbb F_2}q_z\le2 .
$$
The ranks below are over the rationals, with explicit integer row banks.

## A growing family with dyadic scales

Write $t=|x\oplus z|$, $m=\lfloor n/4\rfloor$, and $G_z(x)=[4\mid |x\oplus z|]$. Over the Boolean polynomial ring, let $e_i$ denote the elementary symmetric polynomial of degree $i$. The two least significant bits of the weight of $y$ are $e_1(y)$ and $e_2(y)$. Therefore $G_0=(1+e_1)(1+e_2)$ has degree at most three, and $q_z=G_z+G_0$ has degree at most two, since translation cancels its degree-three part.

Set
$$
v=2m+v_2(m!),\quad S=2^v,\qquad
P(t)=\binom{m-t/4}{m}=\frac{\prod_{j=1}^m(4j-t)}{4^m m!}.
$$
Every integer $t$ gives $SP(t)\in\mathbb Z$. For any odd prime $\ell\mid m!$, choose an integer $k$ congruent to $t/4$ modulo $\ell^{v_\ell(m!)}$. Then $\prod_{j=1}^m(4j-t)$ is congruent to $4^m\prod_{j=1}^m(j-k)$ modulo that power. The latter is divisible by $\ell^{v_\ell(m!)}$ since the product of $m$ consecutive integers is divisible by $m!$. The indicated $S$ handles the entire power of two in the denominator.

Define
$$
A_{xz}=SP(|x\oplus z|),\qquad B_{xz}=-(-1)^{G_0(x)}A_{xz}.
$$
Then $A+H\circ B=2A G_z=2S I$ entrywise. Indeed $P(0)=1$, and the other distances divisible by four are $4,8,\ldots,4m$, all roots of $P$. For fixed $z$, the Hamming distance is affine in $x$ over the rationals. Thus $A$ has Boolean multilinear degree at most $m$. Its multilinear coefficients are integer finite differences of its integer cube values. These give an explicit integral factorization with at most
$$
w=\sum_{j=0}^{m}\binom nj=2^{(H_2(1/4)+o(1))n}
$$
terms. Multiplying the target-side factors by the row sign yields a factorization of the same width for $B$. Integer evaluation, Möbius inversion and generation of the phase table take $N^{O(1)}$ bit operations. The numbers have $O(n\log(n+2))$ bits, including after finite differences.

For the physical signed root, take one independent fair bit per nonconstant Boolean monomial of degree at most two and send the resulting pad $r$ and its translate $r+E'(x)$ to the endpoints. Include one deterministic role bit in each to assign the constant term of each phase on exactly one endpoint. Each marginal is exactly uniform times its fixed role. Signs $\psi_L(z),\psi_R(z)$ evaluated on the local shares have ratio $H_{xz}$ on every seed. In each bank take the signed database dot product against all its public factor rows. After target-side recombination, the surviving native coefficient is $2S\psi_R(x)$ on the target and zero elsewhere. The four lengths for this scaled extraction are $d,d,w,w$, $d=1+n+\binom n2$. Odd-characteristic scalar decoding mathematically inverts $2S$; over characteristic two this scaled identity vanishes. No field-independent inverse gate is claimed. The separate unit scheme below works also in characteristic two. The distance family's exponent $H_2(1/4)\simeq0.8113$ already exceeds the elementary whole-matrix square-root cost; it does not improve the all-field bound.

If an integer-valued distance polynomial $C(t)$ takes an odd value at zero and even values at $4j$ for $1\le j\le m$, then its ordinary degree is at least $4m$. Indeed its Newton coefficients $b_h$ are integer forward differences, determined by $C(0),\ldots,C(n)$. Modulo two, $(1+X)^{4j}=(1+X^4)^j$, so only indices divisible by four contribute and
$$
 C(4j)=\sum_{k=0}^j b_{4k}\binom jk \pmod 2 .
$$
The $m$-th forward difference in $j$ of the point indicator at zero on $0,\ldots,m$ is odd, forcing $b_{4m}$ odd. This addresses only a distance-dependent multiplier integer-valued on the whole interval; different joint readings or nonsymmetric multipliers are unrestricted.

## Independent integer checks of the 32-address witness

For the smaller-denominator construction, partition the five-cube into the two radius-two balls centered at $0^5$ and $1^5$. Their quadratic evaluation matrices each have rank 16. For each column $z$, interpolate a quadratic $p_z$ equal to the target-point indicator on its own ball. With $A_{xz}$ equal to membership in the same ball, $q_z=1+p_z$ gives $2I=A+(-1)^{q_z(x)}\circ A$, and both banks have rank two. For a physical unit certificate, use the bits of the phase $p_z$ directly and subtract the two answers on the selected ball. On each active column the local bit difference is zero if $x\ne z$ and is a known $\pm1$ if $x=z$. This gives exactly the same four lengths $16,16,2,2$ in all characteristics. On Boolean input, XOR is the integer polynomial $b+c-2bc$, so both servers use one characteristic-independent arithmetic circuit. The role bit assigns each constant coefficient. The compressed pad is also the actual marginal projection of the old raw matrix query: $(\alpha_i,B_{ij}+B_{ji}+\alpha_i\alpha_j)$ has independent uniform coordinates for $i<j$, and on honest edges the projected feature vectors differ by $E'(x)$.

The script also constructs the growing interpolation partition by exact independence-preserving matroid exchanges. The $d$ points of weight at most two form an information set, and each translate is another information set because translation acts invertibly on the space of quadratics. Averaging its intersection with any subset $T$ shows $d|T|/N\le\operatorname{rk}(T)$. These inequalities give a partition into $r=\lceil N/d\rceil$ independent blocks. In detail, build disjoint independent blocks incrementally. Starting from an unassigned point, search for a shortest exchange path. If a reached point outside a block lies in its span, its representation gives edges to every block member with nonzero coefficient. If it lies outside the span the path may terminate there. In the absence of a terminal, each intersection of a block with the set $T$ of reached points spans $T$. Counting gives $r\operatorname{rk}(T)=|T|-1$, a contradiction. Augment along a shortest terminal path. For each block the paired coefficient submatrix on the removed points is triangular with ones on the diagonal, because a forward edge to a later removed point would shorten the path. The terminal's final insertion is outside the old span. Thus independence is preserved. Gaussian elimination, shortest paths and interpolation give a deterministic polynomial-time generator in $N$. This approach has $d,d,r,r$ field elements, and its $\sim N/d$ downloading cannot yield the desired asymptotics.

Run `python3 check.py` from this directory. Besides comparing all 1,024 entries of the signed 32-address certificate, the replay tests the signed and integer-unit physical equations for all $(\alpha,u,z)$ and both attained values of the relevant mask projection. For fixed $(\alpha,u,z)$, all raw mask dependence enters through this same projected bit at both endpoints. The replay checks the resulting 65,536 cases, interpolation partitions through $n=9$, the quadratic Boolean degree for the distance family through $n=8$, and the integer distance and finite-difference identities at listed sizes through $n=128$. The proofs, not the tested ranges, establish the general statements.
