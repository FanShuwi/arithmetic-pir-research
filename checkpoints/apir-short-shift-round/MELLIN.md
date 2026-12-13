# Sparse powers after changes of coordinates

This is a different attempt at two-server retrieval over short binary extensions. The servers can use different coordinate systems on the entire address space, without additive query shares. In each system they take linear measurements using functions of the form $z\mapsto z^j$ in a binary extension. These are also the multiplicative characters on the nonzero labels. Low-degree changes of coordinates can spread one power across many of the other basis's powers. Can they allow two short lists to isolate a single label?

There is a [finite positive example](#6-a-protocol-on-15-records) using the four bits of a field inverse in two different bases. The asymptotic answer in this class is limited by binary carries. The bound applies to **arbitrary exponents**, at any computational cost. It also applies to multiple, adaptively chosen systems under the conditions of §4. These are restrictions on the linear observations being made, even when the physical responses are nonlinear. This is unrelated to merging independent terminal tables.

## 1. A lower bound in arbitrary binary degree

Write $K=\mathbb F_{2^n}$ and $M=2^n-1$, $n\ge2$. Use $s\ge2$ systems $\pi_i$ of coordinates, each a bijection of the label set onto $K^\times$ (first version) or $K$ (second version). Every transition $\pi_j\pi_i^{-1}$, in both orders, has Boolean degree at most $d\ge1$. On $K^\times$ it suffices to have extensions of the bits of that degree to all of $K$. Coefficients can be taken in $K$. For instance the degree bound is one for binary linear changes of basis, or affine changes on $K$.

At each site allow any $K$-span of powers $\pi_i(z)^j$, for $j$ in a list $D_i$. On nonzero points reduce powers modulo $M$ to residues $0,\ldots,M-1$. On the full field also allow an arbitrary separate term supported at the origin of this system, and count only the distinct residues used off zero. Write $D=\sum_i|D_i|$.
Set
$$
 h=(s-1)d,\qquad
 0<X,Y<1,\quad X+Y+\sqrt{XY}\le1,\qquad c=XY^h.
$$
Define
$$
 B_\times=\frac{(1+c)^n-c^n}{1+(X+Y)^n},\qquad
 B_{\rm all}=\frac{(1+c)^n-c^n-1}{1+(X+Y)^n}.                    \tag{1}
$$

**Theorem.** If the sum of the spans contains the indicator of one label on $K^\times$, then $D\ge B_\times$. On the full field, at any label that is not one of the $s$ origins, the bound is $D\ge B_{\rm all}$. On $K^\times$ a nonzero function supported on just $l$ points in the sum of the spans even requires
$$
                      D\ge Y^{d\lfloor\log_2 l\rfloor} B_\times.     \tag{2}
$$
These are list sizes, in general distinct from communication costs. See §4 for the exact implication for wires.

One choice is $X=1/(h^2+h+1)$, $Y=h^2/(h^2+h+1)$. Then $c=\Theta(1/h^2)$, by $1+h^{-1}+h^{-2}\le\exp(2/h)$. Thus the lower bound on log list size is $\Omega(n/h^2)$ when $n/h^2$ tends to infinity. With two linear systems $X=Y=1/3$ gives
$$
             B_\times=\frac{(10/9)^n-9^{-n}}{1+(2/3)^n}.
$$
At $n=64,128,256$ its ceilings are 849, 719381, 517508614542 respectively. No symmetry between the two lists is assumed.

## 2. Counting modular differences by a two-state carry

Let $\operatorname{wt}$ mean Hamming weight on $n$ bits, applied to the canonical residue when taken modulo $M$. For every $k$ in $0,\ldots,M-1$ we have
$$
 \sum_{a=0}^{M-1} X^{\operatorname{wt}(a)}
                    Y^{\operatorname{wt}((k-a)\bmod M)}
                 \le 1+(X+Y)^n .                                 \tag{3}
$$

Indeed the sum counts pairs of canonical words $a,b$ with $a+b\equiv k\bmod M$. Read the desired bits $k_j$ from least significant to most significant, with a carry in $\{0,1\}$. Each local choice of operand bits $u,v$ has weight $X^uY^v$. With rows indexed by incoming carry and columns by outgoing carry, the matrices for the two possible desired bits are
$$
           T_0=\begin{pmatrix}1&XY\\0&X+Y\end{pmatrix},\qquad
           T_1=\begin{pmatrix}X+Y&0\\1&XY\end{pmatrix}.
$$
This is the equation $u+v+\text{in}=k_j+2\,\text{out}$. Every counted pair gives a closed path. If $a+b=k$ use initial carry zero. If $a+b=k+M$ use initial carry one. Hence the left side of (3) is bounded by the trace of the product of these $n$ matrices. That trace can also count operands equal to the all-ones word.

The positive row $(1,\sqrt{XY})$ is componentwise nonincreasing under right multiplication by either matrix. The product therefore contracts the corresponding weighted $\ell_1$ norm. Its eigenvalues are real since it is nonnegative of size two, and nonnegative since the trace and determinant are nonnegative. Both are at most one. Their sum is at most one plus their product, and their product is at most $(X+Y)^n$ by the determinants of the two matrices. This proves (3).

For any $r\ge0$ call $a$ bad for $k$ when
$$
            \operatorname{wt}((k-a)\bmod M)
                           \le h\operatorname{wt}(a)+r .
$$
Its weight $c^{\operatorname{wt}(a)}$ is then at most $Y^{-r}$ times the corresponding summand of (3). Thus the total weight bad for one $k$ is at most $Y^{-r}(1+(X+Y)^n)$. All canonical words together weigh $(1+c)^n-c^n$, or one less if we exclude $a=0$. These exact counts will give (1).

## 3. A perturbation that all the observations miss

For any $r\ge0$, if $D<Y^r B_\times$ choose a common $a$ good for every $k=(-j)\bmod M$ on all lists by §2. For the full-field version use $D<Y^r B_{\rm all}$, choosing $a\ne0$. Put
$$
                        W(z)=\prod_i\pi_i(z)^a .
$$
It is nonzero at every nonzero site coordinate simultaneously, and in the full-field case vanishes at all chart origins. We use the bilinear pairing $\sum_z W(z)f(z)$ over $K$.

Work in the $i$-th coordinate $u=\pi_i(z)$. The remaining product over $j\ne i$ has Boolean degree at most $h\operatorname{wt}(a)$ in $u$, because a Frobenius power is binary linear. The same product times any extra multiplier having degree at most $r$ in these coordinates has degree at most $h\operatorname{wt}(a)+r$. Every Boolean polynomial of degree at most $b$ on $K$ is a combination of powers with binary weight at most $b$ on nonzero inputs. To see this, the powers with one bit are a basis of the binary-linear $K$-valued functions by the univariate root bound and dimension. Multiply them out and combine repeated bits by carrying, including $2^n\equiv1\bmod M$. Carries never increase weight. A polynomial on the nonzero inputs can be handled using the promised extension.

After multiplying by $u^{j+a}$, the sum over $u\ne0$ can be nonzero only if the other factor has a power of residue $-j-a$. This follows by summing the powers of a generator of the cyclic multiplicative group. The choice of $a$ rules it out. The origin contributes zero in the full-field case because $a>0$. Thus $W$ annihilates every observation, and remains an annihilator after multiplication by any common function having the stated degree in every chart. Taking $r=0$ rules out the claimed point indicator.

For (2) use $r=d\lfloor\log_2 l\rfloor$. On any set of $l$ distinct binary vectors there is a polynomial of degree at most $\lfloor\log_2 l\rfloor$ distinguishing one of them from all the others. Split on any nonconstant bit and keep a smaller nonempty side, multiplying by the affine indicator of that side. Repeat until one vector remains. Use this multiplier on the support in the first coordinate system. Its degree in every system is at most $r$. Its product with $W$ pairs to a nonzero value with the proposed function, proving (2). The same proof on the full field uses $B_{\rm all}$ when the support avoids the origins.

In particular the proof is insensitive to the choice of a reconstruction such as a rational formula, provided the available **linear observations** lie in the stated spans. More precisely, the adaptive version follows next.

## 4. Adaptive protocol consequences

The records are $e$ bits, for example words of $\mathbb F_{2^e}$ with $e=1$ or $e=\lceil\sqrt n\rceil$. The auxiliary $n$-bit field for indexing and analysis need not be transmitted. Use all $N=M$ or $N=2^n$ labels respectively, with arbitrary independent records. Give the sites the replicated array. Suppose the following hold.

* For each fixed target and tape the execution is a tree of binary linear observations of the database bits, with arbitrary nonlinear controls, messages and client output. Include all observations used to compute the responses, even those not sent on the wires. As in [CUTS §2](CUTS.md), the tree can be a refinement, with each leaf fixing the output on exactly its affine cell.
* On any actual path, the observations at site $i$ have binary coefficient functions, on each record bit plane, in the span described for site $i$ in §1. Allow an entire list for a path, grouping repeated uses into just one list. The coordinate systems may be chosen adaptively, provided one system per site works for the whole path with the transition degree bound. On the full field require each site's choice of origin to be determined by its own local view. A fixed number of systems at a site can instead be counted separately in the algebra, charging the number of possible origins on that view accordingly.

If a path has $D$ below the relevant threshold and the target lies outside all origins, §3 produces $W$ with nonzero value at that target and zero pairing with all binary masks on every plane. Choose a binary-linear functional $K\to\mathbb F_2$ sending this particular value to 1. Applying it pointwise to $W$ preserves the zero pairings since the masks are binary. The resulting perturbation can be used on each plane separately. It stays in the leaf and permits any change at the target word. Consequently under uniform records that word is uniform conditional on the leaf. This conclusion holds on the whole leaf even if the path certificate of small $D$ is given at just one of its points.

Let $\epsilon$ be worst-case correctness error and $\eta_i$ the fixed-database, pairwise TV bounds of each complete site view. On a uniform database, uniform target and honest tapes we obtain
$$
 \begin{array}{ll}
 N=M: & \Pr[D\ge B_\times]\ \ge\ 1-\epsilon/(1-2^{-e}),\\
 N=2^n: & \Pr[D\ge B_{\rm all}]\ \ge\
                1-\epsilon/(1-2^{-e})-s/N-\sum_i\eta_i .
 \end{array}                                                        \tag{4}
$$
Indeed the low-cost event outside the origins is contained in leaves with conditional error $1-2^{-e}$. In the second case the chance that the target is the local origin is at most $1/N+\eta_i$ for each site. At any fixed database compare the origin law for each target to the law at a uniform independent target, then average. This charges all rounds just once. The first case did not need privacy.

**How the lists are charged.** If $D\le b V$ on every execution for $V$ total answer words, (4) gives a lower bound on $\mathbb E V$ equal to the relevant threshold times the nonnegative part of the probability bound divided by $b$. One way to meet this assumption is to use at most $b$ different exponents per answer word across all the linear observations behind it. If one internally reads a $K$-valued weighted sum and then its bits, a power $j$ can contribute all $n$ Frobenius residues $2^t j$, since a binary coordinate is a linearized polynomial. Charge this factor when applicable. A single word depending on many internally read powers is outside a small-$b$ assumption.

Another case is a binary observation space stable under **every multiplication of the local label by a nonzero scalar** in its own coordinate system. On the nonzero inputs its $K$-span then has as basis precisely the exponents that occur. For a function $\sum_j a_j u^j$, multiply its rescaling by $\lambda^{-k}$ and sum over $\lambda\ne0$ to extract $a_k u^k$. Distinct powers are independent. Thus for such a space on one bit plane, a bound on the number of binary spanning tests bounds the list size without a per-test sparsity assumption. For multiple planes one can sum the respective dimensions. Stability of the space is a condition on the available measurements at the given path. It does not follow from the ability to request different queries on other paths.

With uploads $U_j$ in bits and $V_i$ answer words per site, the actual cost is $\sum_j U_j+e\sum_i V_i$ bits or $\sum_j\lceil U_j/e\rceil+\sum_i V_i$ words of $e$ bits on a padded interface. If any site actually transmits a separate $K$ element, count its full $n$ bits. The bound above uses only the download part. For constant $s,d$, polynomial $b$ in $n$ and the small errors in the question, it already gives a polynomial lower bound in $N$. This does not limit arbitrary responses, arbitrary preprocessing, moving to many unrelated coordinate systems on a path, or non-sparse powers without the measurement-space condition.

## 5. Projective labels

There is an analogous obstruction for multiplicative characters on projective space, including when the ground field grows. In this section let $n=mb$ with $m\ge2$, $Q=2^b$, $K=\mathbb F_{Q^m}$ and take $N=M/(Q-1)$ labels, the lines in $K$ over $\mathbb F_Q$. A system is now induced by an invertible $\mathbb F_Q$-linear map $L_i$ on $K$. Use exponents divisible by $Q-1$ so $L_i(z)^j$ is well-defined on the line of $z\ne0$. Count distinct residues as before. Let $s$ be the number of systems. The point-indicator threshold can be taken to be the larger of
$$
  \frac{c^b(1+c)^{n-b}-c^n}{1+(X+Y)^n}
           \quad (h=s-1),\qquad
                       m^{\lfloor b/s\rfloor}.                     \tag{5}
$$
The nonzero-input proof of (4) also works for this threshold and these labels.

For the first estimate restrict the common $a$ to multiples of $Q-1$. For any choice of $n-b$ upper bits of $a$ one can choose the bottom $b$ bits to attain this congruence. Their additional weight factor is at least $c^b$ and we may subtract $c^n$ for the all-ones word. Now use §3. The witness is constant on each line and each line has $Q-1$ nonzero representatives, an odd number.

For the second estimate divide the $b$ residues $0,\ldots,b-1$ into $s$ parts, each of size at least $\lfloor b/s\rfloor$. Independently for each residue $r$ select one of the $m$ positions $r+lb$, $0\le l<m$, uniformly. Let $a_i$ be the exponent selecting the positions for part $i$. Then
$$
                      W(z)=\prod_i L_i(z)^{a_i}
$$
is nonzero and well-defined on every line because the total exponent is $0\bmod(Q-1)$. Expand in coordinates $u=L_i(z)$. Each transition has the form $\sum_{l<m} c_l u^{Q^l}$, by the root bound and dimension over $K$. Thus in each expanded term the exponent of $W$ has exactly one position per residue modulo $b$, including the positions in $a_i$ itself. Indeed Frobenius rotates a position by a multiple of $b$, and reducing positions cyclically modulo $n$ never causes a collision. The exponent has weight exactly $b<n$.

For exponent $j$ on list $i$ to pair nontrivially, $(-j)\bmod M$ must have that form and include every selected position from part $i$. This happens with probability at most $m^{-\lfloor b/s\rfloor}$. A union bound gives a witness annihilating all powers if $D<m^{\lfloor b/s\rfloor}$. This proves the second estimate.

With two systems the bound is at least $2^{n/25-O(1)}$ uniformly over $m,b$. For $m\ge32$ in the first expression use $c=1/9$, giving log slope at least $\log_2(10/9)-(\log_2 10)/32>1/25$. For $2\le m<32$ use the second and $\log_2(m)/(2m)>1/25$ throughout this finite range. Neither proof relies on the specific privacy sampler in the next section.

## 6. A protocol on 15 records

Here take $n=4$, $K=\mathbb F_2[T]/(T^4+T+1)$ with digits in ascending degree order, and use all 15 nonzero labels in integer order. At each site a query selects one of 120 permutations $\pi$ of the labels. The site returns four $e$-bit words, each a binary linear combination of the records. Its four coefficient functions are the four binary coordinates of $1/\pi(z)$. L also returns the XOR of all records. The four inverse bits lie in the span of exponents $-1,-2,-4,-8\bmod15$. L uses the extra constant exponent. All coordinate transitions are binary linear. Thus $D=9$ works. No auxiliary field value has to be sent as a fifth response on R.

The following finite specification and [inverse.py](inverse.py) constitute a certificate. Use the eight four-column binary matrices in the script, with the columns encoded as integers. For each matrix $P$ take all 15 maps $z\mapsto P(az)$ for $a\in K^\times$. Use the script's matrix order then increasing integer $a$. Each map is bijective. Let $S_i$ be the 16 binary vectors on the label set given by all linear combinations of its four inverse bits. For target $x$, form a bipartite graph between two copies of the query list. Draw edge $i,j$ if
$$
                   \mathbf1+e_x\in S_i+S_j .
$$
The script enumerates every edge, stores the two combining masks, and constructs a perfect matching by augmenting paths, separately for every $x$. The finite check finds 368 edges for each target and tests all 120 distinct matches on each side. One can also transport a matching by multiplying the input labels by an arbitrary scalar, as the list is closed under that action.

Choose $i$ uniformly and send it to L. Send its match $j$ to R. The client uses the two combining masks and includes the extra XOR on L. Thus the net coefficient is $e_x$, giving correctness error zero for every sample. Both queries are individually uniform regardless of the target. Each full local view has TV zero for every fixed database, since the subsequent computations, timing and responses can be deterministic with a fixed schedule. This is one simultaneous round on replicated data with no client hint or setup. Public finite matchings are independent of the data.

The raw cost is $7+7+5e+4e=14+9e$ bits. The padded cost is $2\lceil7/e\rceil+9$ words of $e$ bits. That is 23 bits at $e=1$ or 41 raw bits and 45 padded bits at $e=3$. For the three-bit database in [inverse.log](inverse.log), at label 9 the zero-based queries 42 and 25 give $(7,6,1,6,4)$ and $(0,0,0,2)$. The masks 27 and 9 produce 3 and 2, recovering 1. All 27,000 basis-label checks and 1,800 dense-data tests are exhaustive over the 15 targets and 120 seeds. The example is intended to exhibit the mechanism, with no asymptotic or practical saving inferred.

[The arithmetic checks](mellin.py) compare 1,042,464 canonical operand pairs with both the carry traces and the real-weight bound using exact fractions, and check the displayed ceilings. For random small coordinate systems the script evaluates the witness and all allowed power sums directly, including nonlinear transitions of degree two in both directions. It also evaluates the projective witness using a single representative per line. The [log](mellin.log) lists 18,456 field and 6,420 projective zero sums. These are finite checks in addition to the proofs.
