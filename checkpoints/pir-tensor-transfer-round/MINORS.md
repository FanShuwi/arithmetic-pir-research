# An explicit jet via principal minors, and a short-odd-sum obstruction

This is an upper-bound attempt for the one-symbol interface [FLAT](FLAT.md) over a chosen odd characteristic. The trick avoids solving the large derivative system. It also offers a way to test feasibility **before** worrying about the cost of interpolating or sending the derivatives. We give general identities, bounds on the resulting message menus, and an actual finite success. No improvement of order follows.

## 1. A rank perturbation suffices

Work in a finite field $K$ of odd characteristic $p$. Use $1\le t\le p-2$, let $m=2p-1$ and write $E_j(M)$ for the sum of principal size-$j$ minors of an $m\times m$ matrix, so $\det(I+zM)=\sum_j E_j(M)z^j$. Suppose $v(x)\in K^s$ are the directions, one for each of $N$ labels $x$. For each index $h$ in a new $N$-element list suppose we have a *matrix of linear forms* $M_h$ and scalars $\lambda_h(x)$ such that
$$
     \operatorname{rank} L_h(x)\le t,\qquad
     L_h(x)=M_h(v(x))+\lambda_h(x)I .
$$
Suppose also that $[\lambda_h(x)]_{x,h}$ is invertible. Then the homogeneous forms
$$
                              P_h(Y)=-E_p(M_h(Y))
$$
satisfy $P_h(v(x))=\lambda_h(x)^p$ with all positive-order Hasse derivatives through $p-t-1$ zero, giving (1) of FLAT with $d=t+1$ after a common output basis change.

Indeed for $0\le j\le p$ the binomial expansion of the selected diagonal entries gives
$$
 E_j(A+cI)=\sum_{i=0}^j {m-i\choose j-i} E_i(A)c^{j-i}.
$$
At $j=p$ all interior coefficients vanish in $K$ and the extreme ones are 1. Thus $E_p(L_h(x)+M_h(Z))=E_p(M_h(v(x)+Z))+\lambda_h(x)^p$. The left side starts in degree at least $p-t$ in $Z$ by expansion in columns. The matrix of $p$-th powers is invertible since its determinant is a $p$-th power. Neither division by $p!$ nor extension of complex ranks to finite characteristic is needed.

We get the four bit messages in FLAT, at most
$$
   sb,\quad sb,\quad b,\quad b\min\left\{\binom{s+t}{t},N\right\},\qquad
                              b=\lceil\log_2|K|\rceil .
$$
In particular if $T_j$ is the dimension of the space of functions on the $N$ labels spanned by products of at most $j$ coordinates of $v(x)$, including the constant, we can use $bT_t$ on the right. One may instead use its smaller actual row basis at each seed. For the fixed bit counts the random addresses are a uniform $r$ and $r+v(x)$, TV zero for each entire view. For bounded fair-bit time one may use the near-uniform sampler of FLAT, with per-server pairwise TV $\le2^{1-\ell}$ and still no correctness error. Given the matrices and directions, one can compute $P(r+v(x))$ for all $x$ by ordinary determinants with one formal variable up to degree $m$. Thus solving and sending a basis at each seed takes polynomially many field operations in $m,s,N$ with no enumeration of formal monomials needed. The comparison uses no auxiliary processors or offline advice to the servers with knowledge of the target.

## 2. A constructive instance with a missing frequency

Let $A$ be a set of characters of a finite abelian group of order prime to $p$ over a splitting field $K$. Write characters multiplicatively, indices additively, and take $v(x)=(\chi_a(x))_{a\in A}$. An individual output $\lambda_h=\chi_h$ is possible with $t=1$ if $m$ auxiliary frequencies $b_i$ satisfy
$$
                             h+b_i-b_j\in A\quad(i\ne j).
$$
Take the off-diagonal entries $Y_{h+b_i-b_j}$ and zero diagonal. At $v(x)$, adding $\chi_h(x)I$ gives an outer product of rank one. In particular an interval of exponents $\{\pm1,\ldots,\pm(2p-2)\}$ permits the missing exponent zero. We can also use just the nonzero elements of $\mathbb Z/(2p-1)$, taking all its elements as the $b_i$. In that case every other frequency is already available via a pure $p$-th power. This shows why merely proving that the missing frequency is outside the original set would be an invalid negative test. But the *same* auxiliary-frequency method already puts $h$ in $A+A-A$ by taking a triangle. One should test all matrices instead.

## 3. A bounded output alphabet forces low degree

Let $\lambda=\lambda_h(x)$, $M=M_h(v(x))$ and $L=M+\lambda I$. For any univariate $Q(T)=\sum_{j=0}^p q_jT^j$ we have
$$
                  \sum_{j=0}^{p-1} q_j E_j(M)-q_p E_p(M)
                    =\sum_{i=0}^t E_i(L)D^i Q(\lambda).             \tag{1}
$$
For $j<p$ use the diagonal expansion and $\binom{2p-1-i}{j-i}(-1)^{j-i}=\binom ji$ modulo $p$. At $j=p$ the coefficient statement for $i=0$ changes sign because $p$ is odd. The terms $1\le i\le t<p$ at $j=p$ vanish on both sides. This sign is essential in the protocol above.

Suppose the values of each $\lambda_h$ lie in some set $D_h\subseteq K$ of size at most $c$ (these sets can vary with $h$). Take the remainder of $T^p$ modulo $\prod_{\lambda\in D_h}(T-\lambda)^{t+1}$. It has degree at most $u=\min(p,c(t+1)-1)$. At every value used by that row its derivatives through $t$ agree with $T^p$, by divisibility. By (1) with its last-slot convention $\lambda_h(x)^p$ has degree $\le u$ in $v(x)$, so
$$
         N\le T_u\le T_t^{\,\lceil u/t\rceil}.
$$
The second inequality splits a monomial into blocks of length at most $t$. In particular with sign characters, $N\le T_t^3$. This proof works even for mixtures of arbitrarily many characters in each coordinate of $v$, and no use of the special outer product is made. It charges the full coefficient menu if that is indeed sent. For constant $t,c$, $N\le(1+s)^u$ already forces polynomial *uploads* in this interface even with unrestricted compression of the right reply.

## 4. Long cyclic indices do not remove the test

For the character directions of Section 2, allow a completely general linear matrix for each Fourier output $\chi_h$. There need not be a bounded alphabet. Normalize $M$ pointwise by $\chi_{-h}(x)$, so that $L$ is also scaled and the desired scalar is 1. Apply (1) with the remainder of $T^p$ modulo $(T^2-1)^{t+1}$. This polynomial is odd, even when it equals $T^p$, by uniqueness of remainders. The resulting identity is a constant 1 expressed by odd-order principal sums in the scaled entries. All scaled entries have support in $A-h$. Taking the constant Fourier coefficient gives, for **some** odd $g\le 2t+1$,
$$
                                    gh\in gA.                       \tag{2}
$$
Here $gA$ denotes the $g$-fold sumset. This explains the triangle obstruction without assuming the single-character off-diagonal recipe. Any test relying only on a scalar cycle in the matrix support would miss possible cancellations among its entries.

For a cyclic group each frequency has at most $g$ preimages under multiplication by $g$. Therefore if all Fourier outputs are supplied by this method then
$$
                       N\le(t+1)^2 T_t^3 .
$$
Indeed $|gA|\le T_t^3$ by splitting into at most three blocks, and $\sum_{j=0}^t(2j+1)=(t+1)^2$. The same argument with fiber size one applies to an elementary binary group. For arbitrary groups the kernel sizes have to be paid for. Neither the cyclic nor the bounded-alphabet argument bounds the actual ranks of unrelated $B_r$ by $T_t$ from below. A matrix of unrelated output functions mixing many frequencies with arbitrarily many values per function need not obey (2).

The example and the sign in (1) are checked by [minors_check.py](minors_check.py). The obstruction is a theorem about this rank-perturbation synthesis. It has not been proved for every flat jet or an arbitrary one-bit permutation protocol.
