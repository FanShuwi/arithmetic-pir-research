# Approximate real phases with a divisibility guarantee

This test takes seriously the possibility of using a small norm error instead of an exact identity. The idea is suggested by the separation of norm and divisibility in [Arithmetic tensor geometry, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf#page=3). The actual obstruction below is a direct determinant estimate.

## A concrete bit protocol if the approximation were available

Take a modulus $m\ge2$, public integer vectors $a_i,b_j\in[0,m-1]^r$, and write $W_{ij}=\langle a_i,b_j\rangle/m$. Let $z=\exp(2\pi \mathrm i/m)$ and
$$
 \delta_{ij}=|1-\exp(2\pi\mathrm i W_{ij})|.
$$
One hoped-for certificate is
$$
 \delta_{ii}>0,\qquad \sum_{j\ne i}\delta_{ij}^2\le\eta^2\delta_{ii}^2
           \quad\text{for every }i,\qquad \eta\le 1/8.                 \tag{1}
$$
Use a uniform $u$ in $(\mathbb Z/m)^r$ and send $u,u+a_i$ respectively. Supply the same pairwise independent fresh signs $\sigma_j$ to the two sites by appending $1+\lceil\log_2 N\rceil$ bits to each query (random affine function on the binary index). Each returns the real and imaginary parts, to absolute error at most $1/(32m)$ each, of
$$
                \sum_j\sigma_j X_j z^{\langle u_s,b_j\rangle}.
$$
The two true answer values have magnitude at most $N$. With $\delta_{ii}\ge 4/m$, dividing their difference by the known signed complex target coefficient costs at most $\sqrt 2/64$ in additive error from message rounding. The client's numerical computation can use another $1/16$ of error. For instance use rational approximations of the roots to error $1/(1024m^2(N+1))$, sum and round at a grid spacing at most $1/(64m)$, and use rational arithmetic in the last division. The denominator error is at most twice the root error, the numerator magnitude at most $2N+1$, so the last division is within that budget. Each server's message takes $O(\log N+\log m)$ bits. The normalized off-target error with true phases has mean square at most $\eta^2$, at every fixed database and target, by pairwise independence conditional on $u$. Its chance of magnitude at least $3/8$ is at most $1/9$. Nearest-bit decoding therefore succeeds with probability at least $8/9$.

The two individual views have TV zero with rejection sampling and exactly uniform masks. Worst-case bit widths are
$$
   \lceil r\log_2 m\rceil+\lceil\log_2 N\rceil+1
   \quad\text{per upload},\qquad O(\log N+\log m)
   \quad\text{per download}.
$$
Repeated independent trials for amplification multiply **all four** costs by $O(\log N)$ for error $N^{-5}$. They can be sent simultaneously. Uniform mask generation by reducing extra local fair bits instead of rejection changes the TV of the right view by at most $2^{1-b}$ per copy with $b$ extra bits. The mean square calculation holds for every $u$. Given the vectors, integer arithmetic, argument reduction followed by Taylor approximation with rational approximations of $\pi$, and evaluation take polynomial time and space in $N,r,\log m$. The analytic estimate does not assume complex numbers are transmission symbols.

## The obstruction

**Proposition.** For any real $N$-square $W$ of rank $r'$ and maximum absolute entry $H$, put $\rho_i=\operatorname{dist}(W_{ii},\mathbb Z)>0$. Under (1),
$$
                N=O\big(r'\log_2(2+N H/\min_i\rho_i)\big).             \tag{2}
$$
It is enough that (1) holds on a principal submatrix, using its size instead. In particular in the bit protocol, $H\le rm$, $\rho_i\ge1/m$ and $r'\le r$, giving
$$
             r\big(\log N+\log(r+1)+\log m\big)=\Omega(N).
$$
When $r\le N$, either $r\log m=\Omega(N)$ or $r=\Omega(N/\log N)$. Thus even before amplification this one-pair bank with its indicated uploads does not yield subpolynomial communication. The proposition is about the rank and size of a real **lift**. Arbitrary long public constants are not transmission lengths, and an alternative implementation with a different rank-size relation would need its own accounting.

**Proof.** For each row choose the least power of two $t_i$ with $t_i\rho_i\ge 2/3$. This is an even integer, with $t_i\rho_i\le4/3$. Set $U_{ij}=t_iW_{ij}$. Round to an integer matrix $M$ by taking the nearest odd integer on the diagonal and nearest even integer elsewhere. Then $M\bmod 2=I$, so $|\det M|\ge1$. The diagonal errors have magnitude at most $1/3$. Using $4\operatorname{dist}(x,\mathbb Z)\le |1-\exp(2\pi\mathrm i x)|\le 2\pi\operatorname{dist}(x,\mathbb Z)$, each row of $E=M-U$ has Euclidean norm at most
$$
         \sqrt{1/9+(2\pi\eta/3)^2}<1/2.
$$
A row of $U$ has norm at most $B=4\sqrt N H/(3\min_i\rho_i)$. Expand $\det(U+E)$ in rows. More than $r'$ rows from $U$ give zero, so Hadamard's inequality gives
$$
 1\le\sum_{j\le r'}\binom Nj B^j2^{j-N}
        \le 2^{-N}(1+2NB)^{r'} .
$$
The last bound follows by bounding $\binom Nj$ by $N^j$ and keeping the binomial factors on the right. This proves (2).

Interference may cancel in other constructions. This proof requires (1), and does not infer it from a small output error, pass to an arbitrary sum of phases, or rule out a query-dependent joint split. In particular it does not apply to the exact characteristic-two designs in the preceding checkpoint.
