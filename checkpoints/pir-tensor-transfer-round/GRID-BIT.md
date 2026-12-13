# A database-nonlinear test using the actual range of the residual

Use the [query geometry and notation of GRID-RANK §1](GRID-RANK.md). The left answer is now **one bit** $L_{u,V}(X)$, a Boolean polynomial of degree at most $p\ge1$ in the database bits. There is **no** degree restriction in the mask, nor any bound on the number of input variables it can use, and it need not factor through few linear measurements. The right reply $Y_z$ of $t$ bits and the decoder are arbitrary. Take the same four lengths $(mB,mB,1,t)$ and the same single-server view TV zero. The result also holds if the actual left answer differs from such a bit with mean probability at most $\xi$ over the tested experiment, by adding $\xi$ to the error bound before applying the argument.

**Claim.** If $\Delta<q$ and $1\le d\le q/2$ is integral, then
$$
   \sum_{j=0}^p\binom{2t+2p+3}{j}+2^{p+2} q^2\epsilon
       \ \ge\ \frac{q-2d+1}{\Delta}(d/q)^B .                  \tag{1}
$$
When $q\ge 4(B+1)$ take $d=\lfloor Bq/(2(B+1))\rfloor$. The right side is $\Omega(q/((B+1)2^B\Delta))$. Indeed $d/q\ge\tfrac12(1-\tfrac{3}{2(B+1)})$, whose $B$-th power is bounded below by an absolute constant times $2^{-B}$. For $\epsilon\le q^{-5}$ and $B+\log_2\Delta\le(1-c)m$ with $c>0$ fixed, whenever $p=o(m)$,
$$
       p\log_2\big(e(2t+2p+3)/p\big)\ge
                       m-B-\log_2\Delta-O(\log(m+2)).
$$
In particular $p=O(m/(\log m)^2)$ rules out $\log_2(t+1)=o((\log m)^2)$. This tests a nonlinear replacement of the bit, not only the specified linear first answers in the tabulations. A left answer of unrestricted degree or an arbitrary permutation of the query tape need not satisfy the hypotheses.

## The algebraic part

At each $z$ put
$$
        R_u(z,X)=X_{u+\gamma}+L_{u,V}(X).
$$
Let $r_z$ be the binary rank of the matrix of its degree-one coefficients in the **multilinear** Boolean representation, all $u$ included. Its rows have the form $e_{u+\gamma}+A_{u,V}$ with exactly one fixed residual vector per left address. This uses only the coefficients of the functions, not an assumption that decoding is linear.

Use the right constraints in [GRID-RANK §3](GRID-RANK.md) for all $u$, with $D=Td-1$, now taking $h=d,\ldots,q-d$ and **no** left constraints. After substitution, put
$$
   G_u(s,W)=\sum_h (s+u)^{Th}P_h^{(u)}(s,W),\quad
   F_{u,V}(s,W)=\sum_h\big(\sum_x A_{u,V}(x)x^{Th}\big)P_h^{(u)}(s,W).
$$
At $(\gamma,V)$ the sum $G_u+F_{u,V}$ vanishes to order $T$ for every $\gamma$ with the same $F_{u,V}$ along this line in the input coordinates. Induct on the transverse order $j$ through $\lfloor D/q\rfloor$ as before. The current transverse coefficient of $G_u$ has degree in $s$ less than $q(T-j)$, using vanishing of its lower orders on the grid. That of $F_{u,V}$ has degree at most $D<q(T-j)$ since $d\le q/2$. Their sum is identically zero by the $q$ roots with multiplicity. The first is divisible by $(s+u)^{Td}$ and the second has degree less than $Td$. They are both zero separately. Thus $G_u=0$ formally as before. This time there are $q$ distinct factors $X'-(s+u)^T$ of a polynomial of $X'$-degree at most $q-d$, so all unknowns are zero. Counting right constraints gives
$$
           \mathbb E r_z\ge (q-2d+1)(d/q)^B/\Delta.
$$
The proof would also work with a list of $M$ possible residual rows at each left address, if $q-d$ in the range of $h$ were replaced by $\lceil q/M\rceil-d$ and $2d\le\lceil q/M\rceil$. Use the most frequent row separately at each $u,V$, and $\lceil q/M\rceil$ roots instead of $q$. For growing linear measurement dimension the direct space charge in GRID-RANK is stronger.

## Why the actual right message controls rank

The argument here adapts the affine restriction in [Dvir–Gutfreund–Rothblum–Vadhan, Theorem 5.7](https://people.seas.harvard.edu/~salil/research/poly-entropy-ics.pdf), with an exceptional set. Fix the auxiliary coins as in GRID-RANK. At $z$, call a database successful if **all** $q$ decoders are correct on it. The average failure probability over $z,X$ is at most $q\epsilon$. Discard right addresses with failure probability greater than $2^{-p-2}$, of measure at most $2^{p+2}q\epsilon$. Their rank charge is at most $2^{p+2}q^2\epsilon$.

Fix a remaining $z$. Remove failures and also each fibre $Y_z=y$ whose successful part has mass at most $2^{-t-p-2}$ in the original database law. The additional discarded mass is at most $2^{-p-2}$. In each retained successful part the decoder at a given $u$ is either constant or the left bit plus a constant. At positions where it is constant, the target coordinates of $X$ are fixed. They are distinct, so there are at most $t+p+1$ such positions by the strict mass threshold. At all other positions $R_u$ is constant on this part. Thus at least $1-2^{-p-1}$ of the input mass maps to a list of at most $2^{2t+p+1}$ residual words.

Take a uniform affine map of a binary $k=2t+2p+3$ dimensional space into the database space. Injection is unnecessary. Any two distinct inputs have independent uniform images. For a residual word of positive probability $\mu$, the chance that no point maps to that word is at most $1/(2^k\mu)$ by the second moment. The expected total probability of missed listed words is at most $2^{-p-2}$. So some map misses residual words of total mass at most $3\cdot2^{-p-2}<2^{-p}$, including the discarded outputs. Every nonzero linear combination of the residual functions has weight at least $2^{-p}$ as a nonzero Boolean polynomial of degree at most $p$ (induct on a variable occurring in a top monomial). Thus restriction preserves their rank as functions. The restricted space has dimension at most $\sum_{j\le p}\binom{k}{j}$. Taking just the degree-one coefficients cannot increase that rank. This proves (1). For linear bits the entropy inequality in [FOLD-TEST](FOLD-TEST.md) gives the sharper $2t+qh_2(\epsilon)$ in place of the left side of (1).
