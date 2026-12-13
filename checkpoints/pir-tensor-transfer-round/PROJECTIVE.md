# A low-upload trial using fractional linear changes of the entire label

An invertible fractional linear change of label over $K=\mathbb F_q$, $q=2^n$, has an $O(n)$-bit name and usually mixes the binary digits nonlinearly. The binary affine-chart proof does not apply. This note gives a stronger bound for this different group. In particular it deals with the apparent possibility of using poles to cancel a dense polynomial to a single indicator.

## 1. The candidate

Take $N=q+1$ labels $Z=\mathbb P^1(K)$. Use the group $G=\operatorname{PGL}_2(K)$, with $\log_2|G|=\log_2(q(q-1)(q+1))$. As in [CHARTS](CHARTS.md), choose $g$ uniformly and $g'=T_{g(i)}g$ with $x\mapsto T_x x$ a permutation. For example take $T\in G$ with $0\ne T(1)\ne\infty$, use $T_x(z)=xT(z/x)$ for $0\ne x\ne\infty$, and the identity at the two exceptions. The same inverse argument gives perfect single-server privacy with exact sampling. Sampling random invertible $2\times 2$ matrices and normalizing suffices. With a fixed fair-bit budget, successive unranking of a nonzero first column and a second column outside its span, from one uniform index modulo $|\operatorname{GL}_2(K)|$, gives TV at most $2^{1-b'}$ between targets when the index uses $\lceil\log_2|\operatorname{GL}_2(K)|\rceil+b'$ bits before reduction. Each matrix can simply be sent in $4n$ bits. The seed is local.

For a power $e\ge0$ use $p_e(z)=z^e$ at finite $z$, with $0^0=1$, and zero at infinity. The indicator of infinity is also available. If
$$
          P(z)+Q(Tz)=\mathbf1[z=1]                              \tag{1}
$$
with $P,Q$ sparse in these functions, two-server PIR follows. On local input $g$ send the $K$-valued sums of the data against the powers at $g(j)$ on the corresponding side. At nonexceptional $x=g(i)$ divide the arguments by $x$ by rescaling each moment. This works also on the two indicators. Add two bits on the first side for the records mapped to zero and infinity. With $s,t$ powers the bit bill is at most $4n,4n,ns+2,nt$ counting the exceptional indicators in $s,t$ as powers. There would be no error for any seed. The computation given the lists is $N(s+t+1)\operatorname{poly}(n)$ for exponents normalized to $[0,q-1]$, apart from sampling if an unbounded rejection tape is chosen. The test below rules out subpolynomial lists.

## 2. More general obstruction

Suppose a left endpoint may depend arbitrarily on $s$ such power moments, with **a different fractional linear change for each power**, chosen using its whole query. The other endpoint may answer nonlinearly with $b$ bits. Neither endpoint's actual queries need be the proposed group action. Under the one-round independent-bit data and privacy/error assumptions of [TESTSPACE](TESTSPACE.md), if both privacy distances and the correctness error are $o(1)$ then
$$
                     (ns+1)^2(b+1)=\Omega(N).                   \tag{2}
$$
For the one-bit permutation interface, if the **binary coefficient row itself** is a sum of $s$ powers over $K$, $(s+1)^2(b+1)=\Omega(N)$. This costs at least a power of $N$ on one of the message lengths for the proposed moment lists, with no assumption that a nonlinear use of $s$ moments actually sends $ns$ bits.

Take any partition of the $n$ binary places into two parts. Write $R$ for the sum of the corresponding powers of two in the first part and $S=q-1-R$ for the other part. For $T=R,S$ use the space of homogeneous polynomials spanned by
$$
       u^j v^{T-j},\qquad j\text{ a binary submask of } T,
$$
evaluated on the representatives $(u,v)=(z,1),(1,0)$ of the projective line. Its dimension $d_T=2^{\operatorname{wt}(T)}$ follows from ordinary interpolation at the finite points. It is the span of products of independent choices of $u^{2^i}$ or $v^{2^i}$ on the indicated places. Any invertible matrix on $(u,v)$ acts invertibly on each space before representative normalization by the Frobenius identities. Normalizing representatives merely scales the columns by nonzero numbers. Transitivity therefore gives the balance property (1) of TESTSPACE on each side, and $d_R d_S=q$.

Let $v_z,w_z$ be the two evaluation columns. For any function $a$ on the line form
$$
                  M(a)=\sum_z a(z)v_z w_z^{\mathsf T}.
$$
After fractional linear change of the argument its rank is unchanged: the two normalizations in the outer product have total degree $q-1$, so their scalar product is one. For $a=p_e$ normalize $e$ to $0,\ldots,q-1$. An entry is $\sum_{z\in K} z^{e+j+k}$, zero unless $e+j+k$ is a positive multiple of $q-1$. This follows by summing a character on $K^\times$, and $q=0$ in $K$ for the constant. There are at most two eligible values of $j+k$ and each has a **unique** binary split. The rank is at most two. For the indicator of infinity it is at most one. The same bounds hold on every Frobenius power of each moment row.

Each of the two common annihilator spaces, on the $R$ or $S$ side, has codimension at most $D=2ns$ over $K$. Indeed the binary coordinate rows of each moment are $K$-linear combinations of its $n$ Frobenius powers by the trace pairing. For the single binary coefficient row described above use $D=2s$ directly. In the proof of TESTSPACE (2), take the test $h$ at the current target in the $S$ space, and the test $g$ for earlier targets in the $R$ space. The exceptional fraction for $h$ is at most $D/d_S$. After fewer than $\alpha d_R/(D+1)$ previous constraints one can still select a new target with both evaluations nonzero, where
$$
        \alpha=1-\eta_L-\eta_R-\varepsilon/\tau-D/d_S .
$$
The product $gh$ is $K$-valued. Project by a binary linear functional taking its nonzero current value to 1. It remains zero at all earlier positions and still annihilates all required **binary** rows because the projection commutes with each such row. This gives exactly the binary triangular database directions of that proof. Hence $b\ge (1-H_2(\tau))\lceil\alpha d_R/(D+1)\rceil$ when $\alpha>0$.

Choose $d_S$ the first power of two at least $4(D+1)$ if it is at most $q$. Then $d_R>q/(8(D+1))$. Taking $\tau=1/4$ proves the claim. If that choice exceeds $q$, $D$ is already large enough. For a linear first bank made of sparse **binary rows**, $s$ can be replaced by the combined number of displayed powers in a basis, with no factor $n$ inside $D$.

The split of the binary places is not tied to a matrix flattening of the original data in coordinate order. It uses a public bilinear test that survives every change of projective chart. Generic permutations and more complicated compositions of affine and projective operations need not preserve it.
