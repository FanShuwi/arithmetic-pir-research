# List interpolation with a short vector from the addressed site

Here and below "addressed site" means the site seeing a *masked* address $u$. One can reduce the opposite-address degree to about $n/\log_2 M$ in a **single** layer using $nM$ upload bits per site and a short vector at the site seeing $u$. This breaks the scalar threshold of [HALF](HALF.md) with affine shifts. A finite inequality below shows how far the idea can go with $M$ choices of shift per individual bit. This is a tradeoff and a diagnostic, not an improvement on the total in [TOTAL](TOTAL.md).

The auxiliary list is never a list of possible PIR outputs. It is used to specify a tensor of reply coefficients. Compare the definitions and model distinctions in [CHOICES](CHOICES.md).

## 1. The exact construction

Pad to $N=2^n$, identify addresses with binary $n$-vectors, and let $K=\mathbb F_{2^e}$ be the record field. Use a fixed codebook $c:\{0,1\}^n\to[M]^n$. Its only requirement is that for every $z\in[M]^n$ at most $L$ labels $a$ agree with $z$ in at least $k$ places, with $1\le k\le n$. This property still holds for agreement in at least $k$ places inside any prescribed subset $S$ of the positions. Extend a partial word arbitrarily to see this. No decoding-time assumption is necessary.

Choose $d$ public functions $h(a)$ over $K$ whose column vectors on any such list are independent. If $e\ge n$, use $d=L$ and the powers $0,\ldots,L-1$ at $N$ distinct field elements. For all $e$, take powers in $\mathbb F_{2^n}$ and replace each nonconstant power by its $n$ bits, so $d=1+n(L-1)$ suffices. Any binary relation on these columns would be a relation on the Vandermonde columns in $\mathbb F_{2^n}$. Independence over the binary field implies independence over every binary extension by a nonzero minor. One can also choose a binary matrix with
$$
                     d=L+\lceil n\log_2 M\rceil+1
$$
rows by a union bound. For each of $M^n$ full words the failure probability for a random binary matrix is at most $(2^L-1)2^{-d}$ by summing over nonzero relations. All these choices are independent of the database.

Pick $a$ uniformly, set $u=a+x$, and independently draw $n$ uniform **even-parity** vectors $\beta_j$ of length $M$. Transmit
$$
     (a,\beta)\quad\text{and}\quad
     (u,v),\qquad v_j=\beta_j+u_j e_{c_j(a)}.                   \tag{1}
$$
Here $e_z$ denotes a unit vector, not a field width. Omit the last bit of each row at both sites. Their parities are known locally, respectively $0$ and $u_j$. The first site knows $a$ and the second knows $u$. For every fixed $x$, (1) is a permutation between the two sets of compressed messages. Indeed $a=u+x$ recovers the choice of unit vectors and the additions undo themselves. Each query is therefore uniform for every target. All computation is local, deterministic and on a fixed schedule. The statistical distances for complete local views at fixed database are separately zero.

Write the database function as
$$
 X_{a+u}=\sum_{S\subseteq[n]} b_S(a) u^S,\qquad
                     b_S(a)=\sum_{T\subseteq S} X_{a+\mathbf1_T}.
$$
For each $S$ of size at least $k$ and $z\in[M]^S$ solve for a vector $P_{S,z}\in K^d$ with
$$
               h(a)^T P_{S,z}=b_S(a)
                 \quad\text{if }|\{j\in S:z_j=c_j(a)\}|\ge k.    \tag{2}
$$
The list property supplies the independent equations. Fix a linear solution map, taking zero on empty lists. The right site returns
$$
           A(v)=\sum_{|S|\ge k}\sum_{z\in[M]^S}
                        P_{S,z}\prod_{j\in S}v_{j,z_j}\in K^d .   \tag{3}
$$
It does not need $a$ or any answer from the other site. For fixed $a,\beta$ define the residual
$$
              B_{a,\beta}(u)=X_{a+u}+h(a)^T A(v).
$$
In (3), use the unit-vector part of (1) on $I\subseteq S$ and use $\beta$ elsewhere. If $|I|\ge k$ then (2) fixes the projected coefficient for every remaining $z$, and this contribution after projection is
$$
             u^I b_S(a) \prod_{j\in S\setminus I}
                                      \left(\sum_{\ell=1}^M\beta_{j,\ell}\right).
$$
It vanishes unless $I=S$. For $I=S$ the contribution cancels that database monomial. All other terms have $u$-degree below $k$. Thus the left site, which can use dummy $u$ and (1) in local calculations, returns just the coefficients of $B$ through degree $k-1$. The client evaluates $B(u)$ and adds $h(a)^TA(v)$. The correctness error is zero for every seed.

These messages use a single simultaneous round. With $U=nM$ and $V=\sum_{i=0}^{k-1}\binom ni$, the counts are
$$
\begin{array}{c|cc}
 &\mathrm L &\mathrm R\\\hline
 \text{upload, bits}&U&U\\
 \text{download, native words}&V&d
\end{array}\qquad
 C_{\rm bit}=2U+e(V+d),\quad
 C_{\rm native}=2\lceil U/e\rceil+V+d .
$$
The padded interface costs $eC_{\rm native}$ bits. Precomputing (2) may be very expensive.

## 2. Parameters

For a fixed received word the chance of at least $k$ agreements of one random codeword is at most $\binom nk M^{-k}$. Choose codewords independently with replacement. A codebook with list bound $L$ exists whenever
$$
                 M^n\left(2^n\binom nk M^{-k}\right)^{L+1}<1.    \tag{4}
$$
This follows by considering every full word and every set of $L+1$ distinct labels. No growing-alphabet capacity theorem is invoked.

Write $b=\log_2 M$ and take $b\to\infty$ with $b=o(n)$. One can take $k=(1+o(1))n/b$ and $L=O(b^{3/2})$. For instance put $k=\lceil(1+b^{-1/2})n/b\rceil$ and $L=\lceil 3b^{3/2}\rceil$. For all sufficiently large $n$, $\log_2\binom nk\le k\log_2(\exp(1)n/k)=o(n/\sqrt b)$, so (4) holds. In particular for $M=n^{O(1)}$ and $b=\Theta(\log n)$, the two uploads and the right download are polynomial in $n$, while the left download has
$$
                \log_2 V=(1+o(1))\,n(\log_2 b)/b.
$$
The displayed asymptotic follows by bounding the sum below by $\binom n{k-1}\ge(n/(k-1))^{k-1}$ and above by $(k+1)(\exp(1)n/k)^k$. For record width at most polynomial in $n$, balancing $b=\lceil\sqrt{n\log_2 n/2}\rceil$ instead gives
$$
             \log_2 C_{\rm bit}\le (1+o(1))\sqrt{n\log_2 n/2}.
$$
This last scale is much larger than the quadratic logarithmic exponent in TOTAL. The point of this construction is the polynomial-upload tradeoff and the one-step conversion. Feeding degree $n/\log n$ into [CODED-PAIRS](CODED-PAIRS.md) still costs a quadratic logarithmic bound.

## 3. Why a single layer with few choices stops here

This part allows arbitrary deterministic computations on both queries and a different representation of the pads. Take independent uniform $a\in\{0,1\}^n$ and a random seed $\beta$ independent of $a,x$. Let $u=a+x$. Assume a decomposition for every database
$$
        X_{a+u}=B_X(a,\beta,u)+
                   \sum_{l=1}^d h_l(a,\beta)A_{l,X}(u,w(a,\beta,u)) ,
              \qquad \deg_u B_X(a,\beta,\cdot)<k.               \tag{5}
$$
Here $h$ is fixed independently of $X$ and $u$. For some $k$ coordinates $I$ and all fixed $\beta$, suppose the **whole tuple**
$$
               (w(a,\beta,u):\operatorname{supp}(u)\subseteq I)
$$
takes at most $S_I$ values as $a$ varies. Then
$$
                             2^{n-k}\le d S_I.                   \tag{6}
$$
Indeed, for each $a$ take (5) across all unit databases and sum over this subcube of $u$. The low-degree term cancels. The desired vectors are the incidence vectors of all cosets of a $k$-coordinate subspace, of rank $2^{n-k}$ by disjoint supports. For fixed tuple of right queries, the sum on the right lies in the span of just $d$ vectors independent of $a$. Summing dimensions proves (6). This argument does not require linearity of either server in the database.

For (1), $S_I\le M^k$, because the only addresses that can affect that tuple are the $k$ symbol choices at $I$. This gives
$$
                      k\ge(n-\log_2 d)/(1+\log_2 M).            \tag{7}
$$
For $b$ as in §2 and polynomial $d$, this matches the sufficient threshold to leading order. No restriction on how many mask bits each choice might affect is needed. The same bound holds if the right tuple outside the active positions is independent of $a$ and each active position has $M$ choices of arbitrary transformations determined by $a$.

**Small errors.** In (5), $h$ is independent of $X$. Fix one representative per coset and test all $2^k$ points of the face at each representative. At any fixed seed the possible vectors of summed answers on the representatives belong to a common space of dimension at most $d S_I$, even for nonlinear servers. Indeed the $l$-th sum at a fixed right tuple is one scalar, and it multiplies the fixed column of $h_l$ on all representatives with that tuple, extended by zero elsewhere. A uniform database has independent uniform coset sums. Hence if $d S_I<2^{n-k}$, the chance of simultaneous correctness is at most $1/|K|$. Each individual test at fixed $a,u$ has conditional failure probability at most $N\epsilon$ over $\beta$ by worst-case error on target $x=a+u$ and uniform $a$. There are $N$ tests, so (6) follows whenever $N^2\epsilon<1-1/|K|$.

For (1) there is a stronger conclusion under $N\epsilon<1-1/|K|$. Pick the representatives by a common uniform translate, and independently translate the face to $u=u_0+t$ with $u_0$ uniform and $t$ supported on $I$. Take one common random right vector $v^0$ of row parities $u_0$ and set
$$
     \beta_j(a)=v^0_j+(u_0)_j e_{c_j(a)} .
$$
This is one fixed even pad per representative throughout the face. The observed right vectors are $v^0_j+t_j e_{c_j(a)}$, still with at most $M^k$ distinct tuples. The parity of the summed low-degree term is unchanged by translating the face. For each fixed index of a test the joint law is now that of an honest experiment with uniform target. Indeed $a$ and $u$ are independent uniform and the pads conditional on them are independent uniform even rows. Use the same dimension argument and a union bound over the $N$ tests. The shared randomness across these mathematical tests is immaterial.

There is another useful version with **no** bound on $S_I$. Suppose, at each fixed $u$, all functions $w\mapsto A_{l,X}(u,w)$ lie in a fixed linear space of dimension $D$ independent of the database, or take the largest such dimension over $u,l$. The vector of summed answers across the cosets lies in a fixed space of dimension at most $2^k d D$ by expanding in these functions before summing. Therefore
$$
                              D\ge 2^{n-2k}/d.
$$
The preceding error argument with fixed representatives still applies. For example, affine expansion of $m$ received bits has $D\le m+1$, and degree $t$ has $D\le\sum_{j\le t}\binom mj$. This excludes only such restricted expansions at a single layer. The bound says nothing about an arbitrary short nonlinear description of a large table.

## 4. Finite examples

[Program](lists.py) and [output](lists.log) use symbol alphabet $\mathbb F_4$ defined by $T^2+T+1$. Interpret $a$ in consecutive two-bit pieces $x,y$ or $x,y,z$.

* $n=4,k=2$. Use the four evaluations of $x+yT$. The largest agreement list has size 6. At record width 4 modulo $T^4+T+1$, the messages are $16+16$ bits up and $5+6$ words down, totaling 76 bits or 19 native words. This small check costs more than sending the database. The program verifies all $16{,}777{,}216$ unit identities across all seeds, targets and columns.
* $n=6,k=3$. Use the four evaluations of $x+yT+zT^2$ followed by $z,y$. All triples of coordinates distinguish the 64 messages. The full-word list histogram is 64 lists of size one and 4,032 lists of size eleven. The script also tests every required partial-word interpolation on every label in its list and all 64 unit columns. With $\mathbb F_{64}$ modulo $T^6+T+1$, the messages are $24+24$ bits up and $22+11$ words down, totaling 246 bits or 41 native words. Sampling one even pad per $a$ and then running all targets and unit databases gives 262,144 additional identities. At address 6, queries are $(3,246398)$ and $(5,246398)$ as pairs of integers. Taking each record as the low six bits of the first SHA-256 byte of its decimal index, the contractions are 36 and 3, whose field sum is 39.

The script uses no solver. It verifies injectivity on every $k$-tuple of code coordinates, builds (2) by polynomial interpolation, computes (3) from the right wires alone, and obtains the left coefficients by a Boolean transform. The degree check is separate from the client contraction.
