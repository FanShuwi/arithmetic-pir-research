# One extra native scalar separates the two rank-one bounds

Here is a strict polynomial example meeting the order of the general [common-pair tradeoff](CONTACT.md) at left rank one. It also refutes applying the [unit argument](UNIT.md) to arbitrary query maps merely because there is a common pair with both marginals generic. The physical change is that the right query contains an additional scalar from the slope seed. Padding the interfaces and giving both roles one answer circuit is allowed.

## An integer selector with a polynomially generated quotient

Index $N=\binom m2$ records by the pairs of positions in $[m]$. For $i$ let $v_i$ be the corresponding binary incidence vector. Choose the first $N$ primes $l_i$ and set
$$
         g_i(U)=1+U+\cdots+U^{l_i-1},\qquad G=\prod_i g_i .
$$
For $j\ne i$ choose $h_{ij}\in[1,l_i-1]$ such that $h_{ij}l_j\equiv1\bmod l_i$, and form
$$
 P_i(U)=\prod_{j\ne i}\left(\sum_{k=0}^{h_{ij}l_j-1}U^k\right),
 \qquad \eta(U)=\sum_i P_i(U)v_i .
$$
Each factor equals a multiple of $g_j$, and equals 1 modulo $g_i$ because the terms after the constant split into complete shifted blocks of length $l_i$. This holds in $\mathbb Z[U]$, so $\eta(U)\equiv v_i\bmod g_i(U)$ for every $i$.

With native variables $u,w$ define
$$
 z=u+wG(u),\qquad
       \Delta_i(u,w)=\frac{v_i-\eta(z)}{g_i(u)}.                  \tag{1}
$$
The fraction denotes an integer **polynomial**, evaluated also at $g_i(u)=0$. Indeed split the numerator at $\eta(u)$. Its first part $v_i-\eta(u)$ has explicit quotients by the preceding block sums and the telescoping identity for a product minus 1. Its second part has the factor $z-u=wG(u)$, with the usual polynomial difference quotient of $\eta$. This gives a division-free gate implementation. The first $N$ primes are polynomially bounded by standard prime-counting estimates. Trial division and modular inverses here are only generation-time integer operations. Each sum, product, difference quotient, and coordinate has polynomial degree and a polynomial-size uniform expression. The divided differences can be implemented gate by gate, using $AB-A'B'=(A-A')B+A'(B-B')$. In particular the example does not need an exponential formal degree.

## Queries, answers, and identity

Take $x$ uniform on $F^m$ independently of uniform $u,w\in F$. Query the left site at $x$ and the right at
$$
                         (y,z)=(x+\Delta_i(u,w),z).
$$
The right $y$ is uniform conditional on $u,w$, and $z$ is independent of the index in law. Thus the **joint** right marginal is independent of $i$ over every finite field, even when the selector has many roots. The left is uniform.

Use $f(t)=\sum_{j<k} X_{\{j,k\}}t_jt_k$. The left sends $f(x)$ alone. The right sends the value and all first derivatives at each of $y$ and $\eta(z)$. The two client computations are
$$
\begin{aligned}
 A&=f(x)-f(y)+df(y)[\Delta_i]=f(\Delta_i),\\
 B&=f(\eta(z))+g_i(u)\,df(\eta(z))[\Delta_i]+g_i(u)^2 A
       = f(v_i)=X_i .
\end{aligned}
$$
They follow by the quadratic expansion over $\mathbb Z$ and (1). This includes characteristic two and all roots of any selector. No comparison, division or branch on a native value occurs. With a role bit and a padded left scalar in the query, and a single answer circuit padded to the larger width, the four native lengths are
$$
                   m+2,\qquad m+2,\qquad 2m+2,\qquad 2m+2 .
$$
The generic left Jacobian rank remains one, with all other slots zero. A public injection into the pairs handles intermediate $N$ as well.

## Exact location of the obstruction

Over the characteristic-zero algebraic closure, $(z,\lambda)=(u+wG(u),1/g_i(u))$ is dense in the plane. Outside the finite set of zeros of $G$, the second coordinate takes infinitely many values, and for each such $u$ the first ranges freely. Thus the joint image closure contains every pair
$$
             (x,\ (x+\lambda(v_i-\eta(z)),\,z)).
$$
The common pair $(x,(x,z))$ at $\lambda=0$ has generic individual marginals for independent generic $x,z$. Hence [CONTACT.md](CONTACT.md) gives an order-$\sqrt N$ lower bound when the left rank is one, matching the example. Just substituting this common pair in the original stack would incorrectly force linear total width. The rank drop is real. The right bank at the pair includes the left value and has only $O(m)$ dimensions.

Here the extra scalar $z$ is sent independently of the target in distribution but depends on the slope seed. At fixed generic $y,z$, the parameter ring is subject to $z=u+wG(u)$. In that ring $g_i(u)$ is a **nonconstant unit** since $g_i(z)$ is invertible in the coefficient field and is a multiple of $g_i(u)$ since $g_i(z)-g_i(u)$ is a multiple of $G(u)$. This is exactly the step at which the proof of (2) in [UNIT.md](UNIT.md) would fail. Neither privacy nor a common generic pair forces a polynomial-ring fiber. The comparison concerns two sampler classes and their achievable ranks. It does not assert a cost for changing a particular query without allowing both answers to be redesigned.
