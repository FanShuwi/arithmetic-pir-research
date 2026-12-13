# Trying a low-upload group action and ruling out sparse power replies

## 1. A candidate whose entire upload would be quadratic in the index length

For $N=2^n$, identify the labels with $K=\mathbb F_{2^n}$, using a fixed binary basis. A server can be asked for a permutation of the labels from $\mathrm{AGL}_n(2)$ at a cost of $n^2+n$ bits. Choose a uniform affine bijection $g$ at the first server. For each label $x$ let $T_x$ be an affine bijection such that $x\mapsto T_x x$ is a permutation. For target $i$ put
$$
              x=g(i),\qquad g'=T_x g .
$$
This is an exact bijection of query names for every $i$. From $g'$ recover $x$ by inverting the label permutation at $g'(i)$, then invert $T_x$. Hence both whole views have TV zero for any fixed database. One can sample by rejecting singular matrices, or use a fixed fair-bit sampler of the following form. Reduce an $(\lceil\log_2 |G|\rceil+b)$-bit integer modulo $|G|$ and unrank the group elements. The TV from uniform is at most $2^{-b}$, so variation between the two possible target laws at a server is at most $2^{1-b}$. Unrank independent columns successively by completing the current basis and sampling from the complement of its span in these coordinates, and use $n$ more bits of the group index for the affine translation. This takes polynomial time in $n+b$. The multiplier of the last partial bucket in the modular sampling is counted in the TV estimate. No special arithmetic circuit model is needed.

The concrete trial uses a **single** invertible binary affine map $T$ with $T(1)\ne0$. For $x\ne0$ take
$$
            T_x(z)=x T(z/x),
$$
and take $T_0$ to be the identity. The label permutation is multiplication by $T(1)$. This includes maps which mix all the binary digits. If two polynomials $P,Q$ on $K$ with small power supports satisfied
$$
                    P(z)+Q(Tz)=\mathbf1[z=1],               \tag{1}
$$
the servers could send power moments of the permuted database. More explicitly the first sends $\sum_j g(j)^d X_j$ for exponents of $P$, the second the analogous moments of $g'$ for $Q$. The client rescales each degree by $x^{-d}$ and uses (1). Add the bit at the preimage of zero on the left for $x=0$. With $s_P,s_Q$ distinct powers this would give worst widths
$$
               n^2+n,\quad n^2+n,\quad n s_P+1,\quad n s_Q    \tag{2}
$$
in bits, one round, zero error for every seed. For explicit choices the server work is $N(s_P+s_Q+1)\operatorname{poly}(n)$ bit operations. Costing the sparse identities in advance would be separate. The test below rules out the hoped-for sparse choices even with unlimited search. The condition $T(1)\ne0$ matters. For $T(z)=z+1$ one has $1+(z+1)^{N-1}=\mathbf1[z=1]$, but every nonzero $x$ is sent to zero, destroying the second marginal.

## 2. A bound that survives arbitrary changes to the other answer

Define
$$
 l=\left\lfloor\frac{4(n+1)}{29}\right\rfloor,\quad
 V=\mathrm{RM}(l,n),\quad d=\sum_{\nu=0}^l\binom n\nu,\qquad
 \rho_n=2(n+1)(805/841)^{\lfloor n/2\rfloor}.
$$
Use the space of multilinear polynomials of Boolean degree at most $l$ on the labels. It satisfies the balance property in [TESTSPACE](TESTSPACE.md) by translations.

Suppose a left query can use arbitrary functions of $s$ power moments
$$
                 \sum_{z\in K} X_z \,\phi(z)^e ,
$$
where each power has its **own** binary affine bijection $\phi$ chosen by that endpoint and an arbitrary exponent. Count $e=0$ as the constant function 1 including at 0, and reduce positive exponents to $1,\ldots,2^n-1$. The maps can depend on the entire local query. There is no requirement on the generation of the query, apart from the hypotheses of the test. The codimension in that test is at most
$$
                             D \le s n\, d\, \rho_n .        \tag{3}
$$
This is a numerical upper bound and may be rounded down for the integer codimension. An extra point read has defect at most 1.

It follows from (2) of TESTSPACE with $\beta=0$ and, for instance, $\tau=1/4$ for vanishing correctness error, that if the statistical distances and error tend to zero then
$$
                (s+1)(b+1)\ \ge\ 2^{\gamma n-O(\log n)},
 \qquad \gamma=\tfrac12\log_2(841/805)>0.0315,               \tag{4}
$$
where $b$ is the *actual bit width* of the other answer, arbitrary and possibly nonlinear. Indeed if $D/d$ is already at least $1/4$ the size of $s$ suffices. Otherwise $b=\Omega(d/(D+1))$. Here $d\ge (1+4/25)^n/(n+1)$ by the binomial mode estimate below. The conclusion also holds when the prescribed sparse form is only required at a fixed positive fraction of the left queries with reference probability bounded away from zero, with constants adjusted to this fraction.

In particular the proposal (2) fails to give subpolynomial downloads. The bound even covers a nonlinear use of these moments on one side and a complete rewrite of the other answer with the same width. The representation parameter $s$ counts inputs to the local computation. If a server internally forms a huge number of moments before returning very few bits, (4) cannot be used as a lower bound on the bits it returned. For the one-bit permutation interface it rules out supplying the left coefficient row by few such power terms in arbitrary affine charts, even when that row has high matrix rank. It is not a lower bound for arbitrary generated permutations or arbitrary masks.

## 3. The binary carry calculation

Extend scalars in the test space from $\mathbb F_2$ to $K$. Its basis can be taken to be the functions $z^r$ for $0\le r\le M=2^n-1$ of binary weight at most $l$. Each is a product of at most $l$ binary-linear Frobenius powers, the polynomials of degree $\le M$ are independent as functions, and the count is $d$. The basis may also be expressed using any one binary affine change of variables. Thus for one moment, in the basis for its own chart, its multiplication matrix is
$$
                  \left(\sum_{z\in K} z^{r+s+e}\right)_{r,s}.
$$
An entry can be nonzero only if $r+s\equiv -e\bmod M$. The positive-multiple condition on $r+s+e$ only removes possibilities. We count pairs of small-weight integers with this residue for an **arbitrary** right-hand side $t\in[0,M-1]$.

Use cyclic carries to add the two $n$-digit strings. A pair counted above has $r+s=t$ or $t+M$ since $l<n$. Hence one can start and end with the same carry 0 or 1. Assign a weight $u$ per one among the two strings. At a required output bit $j$ the transitions from incoming to outgoing carry are
$$
                 A_0=\begin{pmatrix}1&u^2\\0&2u\end{pmatrix},
 \qquad          A_1=\begin{pmatrix}2u&0\\1&u^2\end{pmatrix}.
$$
Their product in bit order, traced, counts the weighted cyclic paths. For $u=2/5$, multiply each matrix by 25. The four ordered two-step products have maximum row sums at most 805; a lone step costs at most 29. For example, a step using the row $(25,4)$ has next row sums 29 and 20 in some order, costing at most $25\cdot29+4\cdot20=805$. The other possible first row $(0,20)$ or $(20,0)$ costs at most $20\cdot29$. Thus the number of pairs is at most
$$
         2 u^{-2l}(1+u^2)^n(805/841)^{\lfloor n/2\rfloor}.
$$
Since $l$ is a mode of $\binom nr u^{2r}$, one has $(1+u^2)^n\le(n+1)\binom nl u^{2l}$. The bound on the number of pairs is at most $d\rho_n$, which also bounds the rank. This is a count of **all** surviving entries, so it is valid without a nonsingularity assumption.

The rank bound is basis invariant under the affine changes above. For a native $K$-valued row the common binary kernel imposes at most $n$ times its $K$-rank in binary codimension, by restricting the coefficient variables to the binary subspace and expanding the output constraints in a binary basis of $K$. Equivalently one may use the $n$ binary linear projections of each moment. Intersect these kernels for the $s$ moments, proving (3). For (4), the numerical comparison is $\tfrac12\log_2(841/805)=0.0315585\ldots$. None of these bounds asks that the affine permutations be scalar multiplications over the large field.

A related elementary case is a row which is an indicator of an affine flat. If its codimension is below $n-2l$, the product with any two test polynomials sums to zero by degree. Otherwise the support size is at most $2^{2l}$, which bounds the rank directly. Thus a sparse sum of affine-flat indicators also has low defect with this choice of test space. This illustrates the difference between a high Boolean degree and the rank of the multiplication test.
