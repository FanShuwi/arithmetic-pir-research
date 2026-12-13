# Short physical queries by interpolating at packed extension-field points

This construction has a different tradeoff from [TOTAL](TOTAL.md). For every fixed real $\epsilon>0$ there are two-server schemes on $N$ records with simultaneous queries, each of length
$$
                            O_\epsilon(\log N)\ \text{bits},
$$
with one answer of **one** record word and the other of at most $O_\epsilon(N^\epsilon)$ record words. The words can be binary or from any public $\mathbb F_{2^e}$. Correctness is exact for every seed. At every fixed database both full-view statistical distances are zero. The hidden constants in the upload can grow very rapidly as $\epsilon$ decreases. For fixed $\epsilon$ the filled download in the asymptotic schedule below is larger than the total in TOTAL. This theorem concerns the short-query tradeoff.

The idea of a masked label and successively removing point dependence by a triangular permutation is related to [Ball, Podolskii and Prior §3](https://arxiv.org/html/2612.15483v1#S3). Here a whole previous query is encoded **nonlinearly as a point**. A fresh pad is added to the product of that point and a single packed public scalar. We prove an interpolation lemma for the joint values and derivatives of products of distinct Frobenius powers. It works over a finite binary extension and simultaneously for every required subset of positions. The operations may involve large finite searches.

## 1. A finite interpolation lemma

Fix $n$ binary digits numbered from $0$. Write $K=\mathbb F_{2^B}$ with $B\ge n$. Let $L\ge1$ be the number of coordinates of a point in $K^L$, and put $Q=L+1$. A set $A\subseteq\{0,\ldots,n-1\}$ of $s$ digits defines a polynomial space spanned by
$$
        M_\sigma(Z)=\prod_{\substack{i\in A\\\sigma_i\ne0}}
                           Z_{\sigma_i}^{2^i},
                    \qquad \sigma\in\{0,1,\ldots,L\}^{A}.           \tag{1}
$$
These $Q^s$ monomials are distinct by uniqueness of binary digits in each coordinate. For $1\le t\le s$, use at each center $c\in K^L$ the following $J_{s,t}$ linear tests on $P$:
$$
 \begin{split}
 &\left[\prod_{i\in I} T_{\lambda_i}^{2^i}\right] P(c+T)
     \quad(I\subseteq A,\ |I|<t,\ \lambda:I\to\{1,\ldots,L\}),\\
 &J_{s,t}=\sum_{j=0}^{t-1}\binom sj L^j .                          \tag{2}
 \end{split}
$$
The empty test is the value. All other tests are specified Hasse coefficients, with no division by factorials.

Let $\mathcal A$ be any collection of nonempty digit sets, possibly with different $t=t_A$. To choose $M$ common centers at which the full sets of tests are independent for **each** $A$, it suffices that
$$
 \begin{split}
 (M-1)J_{s,t}&<Q^{s-t+1} \quad(A\in\mathcal A),\\
 2^B&>(2^n-1)\sum_{A\in\mathcal A}J_{s,t}.                         \tag{3}
 \end{split}
$$
In particular at all centers one can prescribe arbitrary values and set all specified positive-order coefficients to zero, separately in each polynomial space. The first inequality is sufficient, and can be replaced by directly testing the ranks for given parameters.

### Proof of independence

Choose centers successively. Fix a digit set. The previously chosen rows span a $K$-space $W$ of dimension at most $(M-1)J_{s,t}$. Adjoin a provisional center $z$ of $L$ algebraically independent coordinates, working over $K(z)$. Multiply each new test row by $\prod_{i\in I}z_{\lambda_i}^{2^i}$. At column $\sigma$ the scaled row entry is exactly
$$
               M_\sigma(z)\prod_{i\in I}[\sigma_i=\lambda_i] .       \tag{4}
$$
This follows from Frobenius and the absence of binary carries. On a single digit the $Q$ functions $1,[\sigma_i=1],\ldots,[\sigma_i=L]$ are independent. Their full products on the grid are a basis. In particular the selected products involving fewer than $t$ digits are independent.

A nonzero linear combination of functions involving at most $j$ digits on a $Q$-ary grid of length $s$ is nonzero in at least $Q^{s-j}$ positions. For an induction, if it is nonconstant choose a digit and two slices with a nonzero difference. That difference involves at most $j-1$ digits in each term on a grid of length $s-1$. At each nonzero position at least one slice is nonzero. A nonzero constant gives the starting case.

Suppose a nontrivial combination of the new scaled rows were in $W\otimes_K K(z)$. Clear the denominators of its coefficients, obtaining polynomial coefficients $b_{I,\lambda}(z)$, not all zero. Fix a monomial order and take the smallest monomial appearing in any of these coefficients. Its coefficients in the sums
$$
                \sum_{I,\lambda} b_{I,\lambda}(z)
                                    \prod_{i\in I}[\sigma_i=\lambda_i]
$$
form a nonzero grid function by the basis property. At least $Q^{s-t+1}$ columns have this same smallest monomial before multiplication by $M_\sigma(z)$. Afterwards they have pairwise distinct smallest monomials by (1), so those entries are linearly independent as polynomials over $K$. Indeed in a nontrivial scalar relation the least of the distinct smallest monomials cannot cancel. All entries of a vector in $W\otimes_K K(z)$ together lie in the $K$-span of at most $\dim W$ rational functions by writing the vector in a fixed $K$-basis of $W$. This contradicts (3).

Consequently for each digit set some full row minor of the old and new **unscaled** tests is a nonzero polynomial in $z$. Only its $J_{s,t}$ new rows involve the variables and its degree is at most $(2^n-1)J_{s,t}$. The product of one such minor per digit set is nonzero of total degree less than $2^B$. A nonzero polynomial of degree less than the field size in each variable cannot vanish on the whole grid, by successive univariate root bounds. This provides one actual center working simultaneously for all sets. The argument applies at each addition without a field-size factor $M$ in the second inequality of (3). A fixed public search using ranks alone can find all the centers. This proves the lemma.

## 2. Removing point dependence

The client has a public-side label $u$ of $n$ bits and a hidden state $\gamma$ of $m$ bits. Public-side means available to the right server, not broadcast. Pack $u$ as $U$ by any fixed injective binary linear map into $K$. For $A$ write $a_A=\sum_{i\in A}2^i$. The functions $U^{a_A}$ for all $A$ are a basis of functions of $u$ over $K$, since powers $0$ through $2^n-1$ are independent on $2^n$ distinct inputs. Also the functions with $|A|\le w$ are a basis of the Boolean degree-$\le w$ part. They all have that degree bound, since $U^{2^i}$ is binary-linear, and their number is the correct dimension. In particular $B$ need not be divisible by $n$.

Suppose that for every fixed hidden state the current binary residual $g(\gamma,u)$ has degree at most $w$ in $u$. To reach a cap $r<w$ take $A$ with $r<s=|A|\le w$ and set $t=s-r$. Choose centers $c(\gamma)$ as in §1 with $M=2^m$. Expand
$$
                  g(\gamma,u)=\sum_{|A|\le w} d_A(\gamma) U^{a_A}.
$$
Choose $P_A=\sum_\sigma p_{A,\sigma}M_\sigma$ with values $d_A(\gamma)$ at the corresponding centers and all positive tests of (2) zero. Fix a linear right inverse of the evaluation matrices to make the construction linear in $g$.

The client samples $\beta\in K^L$ independently uniformly and gives the right site, in addition to its earlier query, the vector
$$
                            v=\beta+U c(\gamma).                   \tag{5}
$$
The contribution to the right answer before binary projection is the sum over $A$ of
$$
           H_A(U,v)=\sum_{\sigma}p_{A,\sigma}
                 \prod_{i\in A} w_{\sigma_i}^{2^i},
                    \qquad (w_0,w_1,\ldots,w_L)=(U,v_1,\ldots,v_L). \tag{6}
$$
On (5), an expansion of (6) selecting no pad digits gives $U^{a_A} d_A(\gamma)$. For every selection of pad digits $I$ and coordinates $\lambda$, the coefficient multiplying
$$
                       U^{a_{A\setminus I}}\prod_{i\in I}
                                                    \beta_{\lambda_i}^{2^i}
$$
is exactly the test in (2), now allowing $I$ of any size. Thus only terms with $|I|\ge t$ can survive beyond the prescribed value. Each surviving error has point degree at most $s-t=r$. This identity uses no division by $U$ and holds at zero.

Project the sum of (6) by a public binary-linear map $\pi:K\to\mathbb F_2$ fixing one. The next binary residual
$$
         g'((\gamma,\beta),u)
         =g(\gamma,u)+\pi\!\left(\sum_A H_A(U,\beta+U c(\gamma))\right)
                                                                    \tag{7}
$$
has degree at most $r$ in $u$. The projection keeps the old binary residual unchanged and preserves the bound on the remaining degree. This argument treats each $d_A$ as an arbitrary function on the entire hidden state. It is important to charge all $LB$ new pad bits in that state.

## 3. Full scheme, sizes, privacy and errors

Take $n=\lceil\log_2 N\rceil$ and pad the database. Start on binary records with independent uniform $\alpha\in\mathbb F_2^n$, $u=x+\alpha$, $\gamma_0=\alpha$, $m_0=w_0=n$ and
$$
                            g_0(\alpha,u)=X_{\alpha+u}.
$$
Fix a positive constant $\delta<1/2$ and stop at the first $w_j\le\delta n$. While above that cap, set $r=\lceil 3w_j/4\rceil$ and use (5)–(7), with $w_{j+1}=r$, $m_{j+1}=m_j+L_jB_j$. For large $n$ these steps all strictly decrease the cap. Any finite initial range where they would stall can use a fixed query with a full download.

One explicit choice for each step, with $w=w_j$ and $m=m_j$, is
$$
 \lambda=\left\lceil\frac{m+n+1}{2r-w+2}\right\rceil,\qquad
 Q=2^\lambda,\quad L=Q-1,\quad B=3n+n\lambda+1 .                    \tag{8}
$$
Indeed $J_{s,t}\le2^s Q^{t-1}$ and $s-2t+2=2r-s+2\ge 2r-w+2$. These give the first inequality of (3), and there are at most $2^n$ sets in the second. For fixed $\delta$ there are $O_\delta(1)$ stages. Inductively $m=O_\delta(n)$, because the denominator of (8) is $\Omega_\delta(n)$, so $\lambda,L=O_\delta(1)$ and $B=O_\delta(n)$ at each stage. These constants need not be small. Reapplying (8) with a vanishing $\delta$ is not a uniform linear upload estimate.

One simultaneous round sends the entire final hidden state to L and $(u,v_0,\ldots,v_{j-1})$ to R. The right site returns the sum of all projected contributions, a single binary symbol. The left site computes the final residual for dummy labels, and returns its Boolean coefficient list in the bits of $u$ through degree $w_j$. Substituting the actual $u$ and adding the right symbol gives $X_x$ by (7) for every seed. Neither site needs to see the other query to perform these calculations. There is no intermediate communication.

For fixed $x$, the full map from the left query to the right one is a permutation. Recover $\alpha=x+u$ first, then successively recover each $\beta_i=v_i+U_i c_i(\gamma_i)$, using the known earlier components. Thus both queries are uniform on $m_j$ bits for all targets, and all further local work and replies at fixed database can be deterministic with fixed timing. The two complete-view TV distances are separately zero, and correctness error is zero.

Use the same queries on all $e$ coordinates of $\mathbb F_{2^e}$ in a public binary basis and pack the binary answers into native words. The temporary fields of (8) are local arithmetic. Each $v_i$ is physically charged as $L_i B_i$ bits. The complete schedule is
$$
\begin{array}{c|cc}
                    & \mathrm L&\mathrm R\\\hline
 \text{upload, bits}&U&U\\
 \text{download, native words}&V&1
\end{array}
\qquad U=n+\sum_{i<j} L_iB_i,\qquad V=\sum_{k=0}^{w_j}\binom nk .
$$
Hence $C_{\rm bit}=2U+e(V+1)$ or $2\lceil U/e\rceil+V+1$ full $e$-bit words, including separate padding on the uploads. There is no client database hint. All parameter searches and linear maps can be fixed publicly. The theorem uses unrestricted computation.

For $0<\delta<1/2$, $V\le2^{n H_2(\delta)}$ by the binomial expansion with weights $\delta,1-\delta$. Choose $\delta$ such that the binary entropy $H_2(\delta)<\epsilon$. This proves the announced estimate. The exponent of the download is a tradeoff against the upload constant.

## 4. A complete small protocol

[packed.py](packed.py) uses $N=32$, $n=B=5$, $K=\mathbb F_{32}$ modulo $T^5+T^2+1$. Take $L=5$. For a unit database at label $z$, use $1+(\alpha+U+z)^{31}$ with the label vectors interpreted in $K$. The coefficient at $U^{31}$ is one and is sent directly as a contribution to (6). For $s=4$ take $t=2$, for $s=3$ take $t=1$, and handle all other terms in the residual of cap two. This uses a directly verified codebook, outside the conservative estimate (8).

* All five four-digit systems have 672 independent rows and 1,296 columns. All ten three-digit systems have 32 independent rows and 216 columns. The verifier tests every chosen coefficient vector against all original tests after elimination.
* Each site gets 30 bits. L returns 16 words and R one. This is 77 bits for bit records. For three-bit records each upload is ten words and the total is 37 native words or 111 bits. This small protocol is an algebra and billing check.
* In [the log](packed.log), at zero-based address 3 the two queries in five-bit integers are $(12,16,11,20,27,27)$ and $(15,8,0,26,16,6)$. Dense three-bit records are the low three bits of the first SHA-256 byte of the decimal index. The L contraction is 1 and R returns 7, yielding 6. For every $\alpha$ the script samples one full $\beta$, varies all 32 targets, and checks all 32 unit columns in parallel, 32,768 identities. It also checks the inverse permutation and the absence of all residual degrees above two.
