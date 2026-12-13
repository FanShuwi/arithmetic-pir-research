# Two-point queries on a projective line

This is a short-query tradeoff for two noncommunicating replicas. A query is just an **unordered pair of points**. A client pairs these pairs using five-point sublines. In the two local coordinate systems the servers evaluate different lists of powers. The main ingredients are Hermite interpolation at four points, and a split by the two parities of the Frobenius positions. We prove the exact threshold for the class of lists used here and a separate obstruction for arbitrary sublists. The communication bound in [TOTAL](TOTAL.md) is asymptotically much smaller. In this tradeoff the uploads have a small explicit coefficient.

Let $n=2m\ge 2$, $q=2^n$, $M=q-1$, $E=\mathbb F_q$, $N=q+1$. Use one $e$-bit record at each label of $\mathcal P=\mathbb P^1(E)$, with representatives $(z,1)$ and $(1,0)$ for infinity. No relation between $e$ and $n$ is required. An $\mathbb F_{2^e}$ record is handled in its public bit basis. For other lengths pad with zeros to the next such $N$. Use $\log=\log_2$. Define
$$
 L=\lfloor m/2\rfloor,\qquad
 c(t)=\sum_{\substack{0\le i,j\le m\\
   \min(i,m-i)+\min(j,m-j)\le t}}\binom mi\binom mj .
$$

The protocol has one simultaneous round. Correctness error is zero on every seed. Worst complete local-view TV is zero on the left and zero on the right, for each fixed database. The four lengths are
$$
 \begin{array}{c|cc}
 &\mathrm{L}&\mathrm{R}\\ \hline
 \text{upload bits}&U=2n&U=2n\\
 \text{answer words}&V_L=1+c(L)&V_R=c(L-1).
 \end{array}
$$
Indeed $\lceil\log\binom{q+1}2\rceil=2n$. The raw cost is $4n+e(V_L+V_R)$ bits. With whole words it is $2\lceil2n/e\rceil+V_L+V_R$ words of $e$ bits. No index-field element is transmitted as an uncharged scalar. The answer sum is $2^{H_2(1/4)n+O(\log n)}$, where $H_2(1/4)=0.811278\ldots$ is binary entropy. One upper bound for $c(L)$ is $4\sum_{j\le L}\binom nj$ by complementing either bit class. For a lower bound take $i,j$ near $m/4$ with sum $L$. Stirling's estimate gives the claim.

## 1. Queries

Write $l_p(Z,T)=Z+pT$ for finite $p$ and $l_\infty=T$. Each is linear with its unique projective zero at $p$. Fix a total order. Choose $A=\{a,b\}$ with $a<b$ uniformly among all pairs. For target $x\in A$ take $B=A$. Otherwise let
$$
                s=l_a(x)/l_b(x),\qquad Y=l_a,\quad H=s\,l_b .
$$
The coordinate $Y/H$ takes the values $0,\infty,1$ at $a,b,x$. Let $w\in\mathbb F_4\subseteq E$ satisfy $w^2+w+1=0$. Take $B$ to be the pair mapping to $w,w^2$. Send $A$ to L and $B$ to R using their ordered list indices.

Any two ordered triples of distinct points of a projective line are related by a unique projectivity. The above normalization to $0,\infty,1$ proves existence, with the other orders obtained by permutation. A projectivity fixing $0,\infty,1$ is the identity. In particular a map between triples on the standard $\mathbb F_4$ subline is already defined over $\mathbb F_4$. Thus the subline through the three points is independent of the order. Starting at $B,x$ produces the same subline, with complementary pair $A$. Together with the loops at pairs containing $x$, this is an involution for every $x$. Both marginals are uniform. The servers can use a fixed deterministic schedule, so their entire local views, including input, computation and replies, have target-independent laws at any fixed database. No shared secret or user hint is used.

## 2. Requested measurements

For a pair $\{a,b\}$, the $k$-th mask is the $E$-valued function
$$
             f_{A,k}= l_a^k l_b^{M-k},\qquad 0\le k\le M
$$
with exponent zero interpreted as the constant one. Its homogeneous degree $M$ makes evaluation independent of the representative. Put $k_j$ equal to the number of ones of $k$ in positions of parity $j$, numbered from zero. Let $d(k)=\sum_{j=0,1}\min(k_j,m-k_j)$ and $D(t)=\{k:d(k)\le t\}$. Request the masks in $D(L)$ at L, and in $D(L-1)$ at R. Include the all-ones mask at L. Section 4 implements a list of $d$ masks by $d$ binary masks weighted on the records, one transmitted word each. Reordering a pair simply complements all bits of $k$, preserving the list.

If $x\in A$, its indicator is $1+l_x^M$, available at L. Otherwise it is
$$
                           1+(Y+H)^M .                              \tag{1}
$$
The two forms with roots at $B$ are $Y+wH,Y+w^2H$, up to publicly computable nonzero factors and order. Each endpoint sees just its own pair. The client can adjust powers of the factors. It is enough to give a homogeneous identity for the second term of (1).

## 3. Why the split works

Make one two-dimensional formal slot per digit $i$ with basis $Y_i,H_i$. At the end substitute $Y_i=Y^{2^i}$ and $H_i=H^{2^i}$. Multilinear products with one factor per slot give the powers $Y^kH^{M-k}$. These are independent formal polynomials. Target the tensor $\prod_i(Y_i+H_i)$. The alternative bases are $Y_i+w^{2^i}H_i$ and $Y_i+(w^2)^{2^i}H_i$. Groups of even and odd slots each have size $m$. In each group the alternative ordered basis is constant up to the one interchange between groups.

In a group take the symmetric tensors, meaning equal coefficients on all basis words with a given number of first factors. This space has dimension $m+1$ in characteristic two. For an integer $i\ge0$ let $A_i$ be the span of orbit sums on words within $i$ changes of either constant word in the first basis. Likewise let $B_j$ use the alternative basis. Use the zero space at negative subscripts. These filtrations obey
$$
                 A_i+B_j=\text{whole symmetric space}
                 \quad\text{if}\quad 2(i+1)+2(j+1)\ge m+1          \tag{2}
$$
for $i,j\ge-1$. In fact any functional on the symmetric space corresponds exactly to a homogeneous polynomial $P$ of degree $m$ in two variables, by evaluating it on $(uY+vH)^{\otimes m}$ in formal variables. The coefficient of $u^k v^{m-k}$ is its value on the orbit sum with $k$ first factors. This uses each word once. Killing $A_i$ imposes multiplicity at least $i+1$ at each of the two first-basis directions. In the other basis, killing $B_j$ imposes multiplicity $j+1$ at two different points. A nonzero binary form cannot have more than $m$ roots counted with multiplicity. This proves (2), with no division by factorials.

For the group target $P_*$ write $P_*=a_i+b_{L-1-i}$ for $-1\le i\le L$ using (2). Indeed $2L+2\ge m+1$. Then
$$
         P_*=\sum_{i=0}^{L}(a_i+a_{i-1}),\qquad
                         a_i+a_{i-1}\in A_i\cap B_{L-i}.            \tag{3}
$$
Here $a_{-1}=0,a_L=P_*$, and the second membership follows by adding the two $b$ terms. Multiply (3) for the two groups. Terms indexed by $(i,j)$ with $i+j\le L$ use only left powers of distance at most $L$ in total. When $i+j>L$ their right expansion uses distance at most $2L-i-j\le L-1$. This proves (1) from the stated lists. A client can solve for the normalized coefficients once by finite-field elimination and apply just the known rescalings for each query.

## 4. Binary compression and actual wires

Squaring a mask rotates the $n$ binary digits of $k$ by one place modulo $M$, treating $0,M$ separately as fixed. The two parities exchange, so the list is closed under rotations. A cycle of length $d$ has values of its first mask in $\mathbb F_{2^d}$ since each value is fixed by $d$ squarings. Expand this one mask in a public binary basis of that subfield. The server returns the $d$ XORs weighted by its binary coordinates. Each is a complete $e$-bit word. For each record bit plane the client recovers the weighted $E$ sum at this mask by basis expansion. Its Frobenius powers give every other sum in the cycle because the bit coefficients are binary. This uses $d$ words for $d$ masks. The client applies §3 and the total XOR, then takes any binary linear projection of $E$ fixing one. This yields each desired bit exactly. Neither the $E$ scalars nor the projection choices need extra messages.

## 5. Threshold and scope

Fix one edge with $x$ outside both pairs. Keep precisely the power-mask model, allowing even the entire $E$ span on each side and an extra constant. For thresholds $t_L,t_R\ge-1$, recovery from $D(t_L)$ and $D(t_R)$ is possible exactly when
$$
                         t_L+t_R\ge2L-1 .                           \tag{4}
$$
Sufficiency follows from the same assignment in (3) with cutoff $t_L$. For necessity suppose $(t_L+1)+(t_R+1)\le2L$. Divide the $t_L+1$ units into counts $\alpha_0,\alpha_1$, and the $t_R+1$ units into $\beta_0,\beta_1$, with $\alpha_j+\beta_j\le L$. In each group choose $\alpha_j$ slots killing the first left direction, and another $\alpha_j$ killing the second left direction. Make corresponding disjoint choices of $\beta_j$ slots for each right direction. This fits in $m$ slots. Killing a direction means applying a nonzero linear functional on the slot with exactly this kernel. Use any one of the four kernels for remaining slots. The target direction differs from all four, so the product functional is nonzero on the target. A left word avoiding all kills must use at least $\alpha_j$ of each type in group $j$, and thus has distance at least $t_L+1$. The analogous statement holds on the right. The functional kills all available powers.

The tensor conclusion passes to functions. Evaluation of homogeneous degree $M$ is injective by the root bound on $q$ affine points. All such functions sum to zero on the $q+1$ projective points, as is seen on $Z^kT^{M-k}$ by summing the powers and adding infinity. The extra constant sums to one. It cannot change the homogeneous part. For binary records with complete linear observations including their Frobenius conjugates, a missing indicator leaves a kernel perturbation changing the target. Indeed the binary observations span the masks over $E$ and conversely by the full cycles in §4. Only these measurements are being considered.

For **arbitrary sublists** of sizes $d_L,d_R$ of the two projective power bases, with the target distinct from all roots, a weaker necessary condition is
$$
                \lfloor\log d_L\rfloor+\lfloor\log d_R\rfloor+2>n   \tag{5}
$$
where an empty list contributes zero slots in place of $\lfloor\log d\rfloor+1$. Use a fresh slot to kill the more frequent of its two directions among remaining left words. At most half survive. Repeating kills the whole list in the indicated number of slots. Do the same for the right list if there are enough slots. Every functional retains the target, giving a contradiction. This argument also sums over any number of pairs. Count all powers actually used, including conjugates when taking binary components. Outside the stated class there is no lower bound on the number of downloaded words from this argument. For example it does not forbid a single nonlinear response computed from a large number of tests.

## 6. Finite evidence

[five.py](five.py) works over $\mathbb F_{64}=\mathbb F_2[T]/(T^6+T+1)$, with $w=58$ in low-bit-first polynomial notation. It eliminates a normalized $64$-coefficient system with $32$ columns, checks three boundary obstructions, computes complete responses from each single pair and runs all $65\binom{65}2=135200$ edges. It verifies the involutions, all 8,788,000 unit-label equations, and a dense three-bit example, including loops and infinity. See [log](five.log).

At target 11 the zero-based query indices 713 and 1321 represent $\{12,24\}$ and $\{25,47\}$. The two answers in octal digits are 03107766544575370615323163374 and 1610. The client XORs the selections 0x1c25ea6b and 0xb, with low bit indexing the first answer word. The parts are 1 and 7, giving 6. Each upload uses 12 bits. Left and right download 29 and 4 words. That is 57 bits on a bit database, or 41 whole three-bit words and 123 bits for the three-bit example. At $N=1025$ the corresponding bit count is 309, including both 20-bit uploads.
