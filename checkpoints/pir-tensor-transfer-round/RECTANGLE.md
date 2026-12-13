# Two private label halves, a comparison for every pair of positions

This is a constructive test of joint evaluation. The client is allowed to combine the two complete answer vectors at the real pair of queries. The test pays for the lookup tables. It improves on the **one-pass** star comparison of [STARS](STARS.md). Even the resulting cost is much worse than the recursive bit protocol at `c8aaa6b`. A matching obstruction below concerns the one-pass output and the associated class of gluing identities. There is no general lower bound here for changing both output maps.

## 1. A simple rectangular identity

Given formal entries $(C_{ij})$ in $s$ rows and $t$ columns, require a polynomial $P$ to obey

* $P=0$ whenever any whole column is zero.
* $P=1$ whenever any whole row is one.

These are polynomial identities in **every** unassigned variable. A test of the first row and column still available removes the column if the result is 1 and the row if it is 0. When all columns have been removed output 1. When all rows have been removed output 0. Replace a test of $c$ by $(1-c)P_0+cP_1$. This uses degree at most $s+t-1$. Neither a true zero column nor a true one row is ever removed on a surviving path, so both assertions follow by induction. The construction is multilinear. Write $\bar P(C)=1-P(1-C)$. Each monomial of $P$ visits every column, each of $\bar P$ visits every row.

In fact the total degree is optimal in **every characteristic**. Set all values in column $j$ equal to $z_j$. Then $P(\mathbf z)=\prod_j z_j\cdot L(\mathbf z)$. Since every monomial in the expansion of $\bar P$ uses at least $s$ variables, $P(\mathbf1-\mathbf y)=1+O((\mathbf y)^s)$, meaning no positive degrees below $s$. Consequently
$$
 L(\mathbf1-\mathbf y)=\prod_j(1-y_j)^{-1}\pmod{(\mathbf y)^s}
$$
has coefficient 1 at every monomial of total degree below $s$. The polynomial $L$ has degree at least $s-1$. This proves $\deg P\ge s+t-1$, including in the case where identifying **all** cells with one variable would give cancellations modulo the characteristic.

## 2. Actual queries

Take $s=t$, $q=2^g$, $K=\mathbb F_q$ and $N=q^s$ independent bits. For imperfect sizes use a full grid and pad with zeros. Interpolate the database as a polynomial $f_X$ on $K^s$, of individual degrees at most $q-1$. A target label $x$ is the sum of two uniform shares $u,v\in K^s$: sample $u$, put $v=x-u$. Write
$$
 D_i=1-u_i Z_i,\quad E_j=1-v_j W_j,\qquad
 \Pi=\prod_i D_i\prod_j E_j .
$$
Work modulo $Z_i^q=W_j^q=0$. Each inverse here is the finite geometric series. For a matrix cell $ij$, sample $B_{ij}$ uniformly with its $q^2$ coefficients in $K$ on $Z_i^kW_j^l$, $0\le k,l<q$. Put
$$
                 Y_{ij}=B_{ij}+(D_iE_j)^{-1}.                    \tag{1}
$$
Use independent pads for all cells. Send $(u,Y)$ to the left server, $(v,B)$ to the right. The pair is parameterized by independent uniform $u,B$, and for every $x$ both complete views including deterministic replies have TV zero from their respective laws at every other target. No rejection, public setup or shared coins are needed.

Use the coefficients $c_{de}$ of $f_X(U+V)$ in the formal powers $U^d V^e$. With the supplied variables held fixed the left computes the following polynomial in $v$, and the right the second polynomial in $u$:
$$
\begin{aligned}
 L_X &=\sum_{d,e} c_{de}\,[Z^dW^e]\Pi^{-1}P((D_iE_j Y_{ij})_{ij}),\\
 R_X &=\sum_{d,e} c_{de}\,[Z^dW^e]\Pi^{-1}\bar P((-D_iE_j B_{ij})_{ij}).
\end{aligned}                                                      \tag{2}
$$
On the actual pair the two numerators add to 1 **as whole polynomials in the series variables after substitution of both shares**, by (1). The sum of (2) at these shares is $f_X(u+v)=X_x$ for every seed. No party needs to know its partner's share to compute the sent coefficients. This identity also works in odd characteristic with precisely the displayed signs.

In the first formula every $E_j$ cancels because every monomial of $P$ visits every column. A monomial of degree $d'$ contributes degree at most $d'-s\le s-1$ in the unknown $v$. In the second formula every $D_i$ cancels and the symmetric bound holds in $u$. Reduce exponents on the field grid and send the coefficient vectors. With
$$
 \mathcal D=\{d\in\{0,\ldots,q-1\}^s:|d|<s\},\qquad D=|\mathcal D|\le\binom{2s-1}s
$$
the four fixed widths in bits are
$$
             g(s+s^2q^2),\qquad g(s+s^2q^2),\qquad gD,\qquad gD .
$$
The client substitutes the other share in each reply and adds. A uniform polynomial-time implementation in $N$ suffices, including trial division to find the field, interpolation on grids, dynamic evaluation of the rectangular decision recursion in the truncated algebra, or even expansion of the $2^{O(s)}$ paths. Naive arrays and arithmetic take $N^{O(1)}$ space and operations. With $n=\lceil\log_2 N\rceil$, $g=\lceil\sqrt n\rceil$, $s=\lceil n/g\rceil$ and padding, the log total cost is at most $2\sqrt n+O(\log n)$. This removes a $\sqrt{\log n}$ loss from the particular single-pass cost estimate in STARS. It does **not** challenge the $O((\log n)^2)$ baseline.

## 3. A rank obstruction on the same physical edges

Consider **any** gluing polynomial obeying Section 1, even with higher degree and a completely different path rule. Keep (1) and the scalar readouts (2). Allow any lossless way to send a single local answer enabling the corresponding scalar on every partner, whether linear or not. For the full grid each side needs at least $D$ bits in the worst case. This lower bound concerns separately implementing the two scalar contributions. It need not hold for a joint decoder that never needs either scalar.

Fix $u$ and use the honest choice $Y_{ij}=D_i^{-1}$, independent of $j$. All $v$ occur with this left query. In the left numerator set $C_{ij}=1-v_jW_j$. By the row property the numerator is 1 modulo monomials of total $W$ degree $\ge s$. For $|e|<s$ the contribution in (2) is exactly $u^d v^e$. The right argument uses $-B_{ij}=E_j^{-1}$ and exchanges the roles. Therefore every database polynomial of total degree below $s$, with all individual degrees $<q$, is recovered solely by that scalar at the specified endpoint, evaluated at arbitrary $u+v$. This gives rank at least $D$ over $K$ on the full space of field databases. The images of the actual **binary** unit databases span the same space over $K$. Some $D$ of them are linearly independent, hence their $2^D$ binary sums must give distinct local answers. For example $D\ge 2^s-1$ by taking squarefree monomials except the full one. This also handles $q<s$. The upload and this worst-case download already imply $\log_2 C=\Omega(\sqrt n)$ on full layers.

The large-rank phenomenon is not confined to the isolated special pads when the field is large. Set $A_{ij}=Y_{ij}|_{Z=W=0}$. For each $e\in\mathcal D$, consider
$$
 \mu_e(A)=[w^e]\,\frac{P((A_{ij}(1-w_j))_{ij})}{\prod_j(1-w_j)}.
$$
For $A_{ij}=1$ the coefficient is 1 by Section 1. It is a nonzero polynomial of degree $\le\deg P$. Fix any $u$. In the image of the database polynomial $x^e$ the only term of degree $|e|$ in $v$ that can occur is $\mu_e(A)v^e$. Indeed all lower powers of $v$ in the input require fewer $W$ coefficients, and every occurrence of $v_j$ in (2) is paid for by one $W_j$. To attain total degree $|e|$, the $Z$ exponents are all zero and the arrays provide only the constant terms. There is no reduction of these powers on the field grid. Triangularity therefore gives rank at least the number of nonzero $\mu_e$. For the other server apply the same proof to $\bar P$ with constant matrix $-B(0,0)$ transposed.

By root counting over independent uniform constants the expected number of missing pivots is at most $D\deg P/q$. If $\deg P\le 2s-1$ and $q/s\to\infty$, the realized rank is $(1-o(1))D$ with probability $1-o(1)$ over **each** honest local query. For smaller fields, multilinearity gives nonvanishing probability at least $(1-1/q)^{2s-1}$ by induction on the degree. These are bounds on the rank of the scalar maps, not lower bounds on their decoding from the partner's answer.

The first probabilistic conclusion still excludes a short encoding of the individual scalar on almost all trials with an inverse-polynomial error. Suppose a local decoder must reproduce that scalar given the local answer and the complete edge, with error at most $\varepsilon$ per database and target. At a uniform target the other share is uniform independent of the local query. For every at-least-$d$ rank local query, fix $d$ binary unit records and $d$ partner points giving an invertible submatrix over $K$. Under a uniform binary database those $d$ output values contain at least $d$ bits of entropy. Give the answers and the local query to a decoder. Averaged over the local query, the sum of the conditional entropies of **all** $N$ partner outputs is at most $N(H_2(\varepsilon)+\varepsilon g)$ by binary failure flags and concavity. Independent additional coins can be given to the decoder. Thus the actual local width is at least the expected rank lower bound above minus $N(H_2(\varepsilon)+\varepsilon g)$. In particular for $\varepsilon\le N^{-5}$ and the balanced parameters it is at least $(1-o(1))D$ even allowing nonlinear encodings.

[rectangle_check.py](rectangle_check.py) tests attacks at actual masks. Its finite computations are checks on the signs, pivot calculation, and the exact two-sided recovery. They do not prove the bounds.
