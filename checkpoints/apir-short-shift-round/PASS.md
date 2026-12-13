# Using the new invariant in a degree reduction

We use the binary subspace interpolation and its rank estimates (F), (R) from [FIBER-PASS §§2 and 4, c8aaa6b](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/FIBER-PASS.md). These precede the row invariants logically. The statement used from that proof and the changed dimension check are given here. The new construction needs no finite sparse identity from the older PACKETS file.

Let
$$
               \tau=\lambda^A\prod_{i=1}^D y_{u_i},\qquad
               r=|A|,\quad D>0,\quad h\ge1 .
$$
The table shift is $y_u\mapsto y_u+\lambda^u$. For $J\ge64$ a sufficient middle-pass condition for preserving the shift difference and lowering point degree to $r-h$ is
$$
             r\ge (13/4+12/J)h+\log_{1+1/J}D+4J+20.                \tag{P'}
$$
A terminal condition for $s\ge8$ is
$$
             r\ge(4s+5)h+(1+4/s)\log_2 D+4s+20 .                  \tag{T}
$$
Only points of $A$ are used in the resulting answer polynomials. The original keys and the extensions $u_i\cup\{p\}$ with $p\in A$ suffice. The new table degree is at most $D+2h$. A term with no table factors can be deleted, since its difference is zero.

## Interpolation input

Write $m=r+1$, $V=\mathbb F_2^m$, let $\varphi$ read the first coordinate and $e=\mathbf1$. For any test $f(t;\sigma_1,\ldots,\sigma_D)$ of point degree at most $h$ in $t\in V$, separately linear in the $D$ forms $\sigma_i\in V^*$, evaluation at $(e;\varphi,\ldots,\varphi)$ equals a common binary sum of evaluations
$$
                         \sum_{t\in P}f(t;\sigma_1,\ldots,\sigma_D)
$$
with the forms held fixed throughout each subspace $P$. There are $d\le\ell=\dim P\le h$ marked slots. All the other forms vanish on $P$ and have joint rank $R$ satisfying
$$
\begin{array}{ll}
{\rm(P')}&R\le1+J+\log_{1+1/J}D+(1+12/J)\ell,\\
{\rm(T)}&R\le1+(1+4/s)\log_2D+4s\ell .
\end{array}
$$

Here we use exactly the same interpolation lists and proof as in the source. In brief, at any depth $i<h$ one splits a difference along basis directions. The two-group interpolation redistributes dual forms until at most one slot is active in a given direction, marking it when present. The difference on the quotient has point degree one smaller. Pulling evaluation at zero successively back from a quotient sums the full preimage, giving the stated subspace. The middle proof uses the inequality $a'-1\le (2/3)(u-1+b')$ for an active group of size $u$ and donor occupancy $b'$, and geometric weight growth at most $(1+1/J)^{1+12/J}$ per quotient. The **temporary** donor index in that proof, counted from zero, is bounded by
$$
 J+1+\log_{1+1/J}(4D)+i(1+12/J).
$$
This is $<m-i$ under (P') since $\log_{1+1/J}4\le2(J+1)$, so the reduced cutoff supports every step of the cited interpolation, including temporary donors. The terminal interpolation has its original cutoff. In particular there is no appeal to a claim of interpolation outside the available dimension.

## The changed correction

Give row $Y_i\in V$ an independent shift by $t$. For a fixed leaf let $U$ be the common kernel of all unmarked forms, so $P\subseteq U$, $\dim U=m-R$. If $d=0$, the indicator $[t\in P]\prod_i \sigma_i(Y_i)$ is already invariant. Otherwise put
$$
           q=h-\ell,\qquad b=\left\lceil (5d+13q)/4\right\rceil+2.
$$
For (P') the required dimension satisfies
$$
\begin{split}
 R+\ell+b
 &\le 1+J+\log_{1+1/J}D+(1+12/J)\ell+\ell+5\ell/4+13(h-\ell)/4+3\\
 &\le 4+J+\log_{1+1/J}D+(13/4+12/J)h\le m .
\end{split}
$$
For (T) one has
$R+\ell+b\le4+(1+4/s)\log_2 D+(4s+9/4)\ell+13(h-\ell)/4\le m$.

Choose $P\subseteq\Theta\subseteq U$ with $\dim\Theta=\ell+b$. Let $b$ linear forms cut out $P$ on $\Theta$, and extend them to $V$. Use [CARRIES](CARRIES.md) with these forms as $\mu_j$ and with $B_i=\sigma_i$ on the marked rows. Multiply by $[t\in\Theta]$ and the product of all unmarked $\sigma_i(Y_i)$. The result is invariant, since on $\Theta$ the unmarked factors do not change. Its difference from
$[t\in P]\prod_i\sigma_i(Y_i)$ has point degree at most
$$
                (m-\ell-b)+(b-q-1)=m-h-1.
$$
The row degree is at most $D-d+3d+2q\le D+2h$. The new proof only needs linearity on the marked rows. It does not require an invertible marked minor.

Add these leaf invariants to $[t=e]\prod_i\varphi(Y_i)$. For every row assignment, the sum of the leading indicators pairs to zero with every test of point degree at most $h$ by the interpolation identity. In detail, the coefficient of a point monomial on $C$, $|C|\ge m-h$, is the sum of values on points supported in $C$. This is the pairing with $\prod_{j\notin C}(1+t_j)$, an allowed test when multiplied by the separate linear row evaluations. Hence the point degree of the whole sum is at most $m-h-1$.

Finally specialize $t=(1,\lambda_A)$ and
$Y_i=(y_{u_i},(y_{u_i\cup\{p\}})_{p\in A})$. An honest shift of this row adds $\lambda^{u_i}t$, so all leaf invariants remain unchanged. The first summand before the additions is exactly $\tau$, and the point-degree bound after specialization is $r-h$. Repeated or overlapping actual keys are allowed. The construction-time estimate in [FIBER-PASS §5](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/FIBER-PASS.md) continues to apply. The new leaf expansion has cost $2^{O(m\log(m+2))}$ here, subsumed by the existing bound.
