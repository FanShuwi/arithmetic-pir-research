# A scalar moment construction over every characteristic above 3n

This is a zero-error upper-bound result for a range of characteristics. Write $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$. The large-characteristic branch of the [previous review](../../apir-relaxed-ais-review/RESULT.md) works with worst-case $\log_2 C=O(a^2)$ and perfect privacy, seed by seed, for **every $p>3n$** and every finite extension in that characteristic. The former sufficient cutoffs $p>N$ and $p>2^{n^\xi}$ for fixed $\xi>0$ are unnecessary in this branch. This does not settle all characteristics. The argument below constructs a new measure for the existing flat-product recursion. It never needs a nonsingular integer Gram matrix to remain nonsingular modulo $p$.

## 1. A rank step for the Boolean cube

Over a field of characteristic $p$ let $x_1,\ldots,x_r$ be Boolean coordinates, $x_A=\prod_{i\in A}x_i$, and $z_r=\sum_{i=1}^r w_i x_i$. Call a subset $A=\{i_1<\cdots<i_j\}$ ballot when $i_k\ge 2k$ for all $k$. Use the empty set at $j=0$. For an integer profile $L_j\ge0$, we use columns of length $2^r$ given by
$$
 x_A z_r^v,\qquad A\text{ ballot},\quad 0\le v<L_{|A|}.
$$
Indices $j>\lfloor r/2\rfloor$ are absent. Values of $L_j$ for absent indices are taken as zero. Any ballot subset containing $r$ becomes a ballot subset on $r-1$ positions after removing $r$.

**Step.** Suppose the old columns at $r-1$ with profile $L'_j$ are independent. The new profile $L_j$ is nonincreasing on its index range, has $L_0\le p$, and satisfies
$$
 2L'_j\ \ge\ L_j+L_{j+1}
 \qquad (0\le j\le\lfloor(r-1)/2\rfloor). \tag{1}
$$
Then the new columns are independent over the rational function field with $w=w_r$ an indeterminate, keeping the old $w_i$ fixed.

To prove this, clear a hypothetical dependence so its coefficients are polynomials in $w$. Group the columns according to whether they use $x_r$. At $x_r=0$ and $1$ the two resulting relations on the old cube have polynomial components indexed by the same old ballot subsets. Write these components respectively as
$$
 P_A(Z), \qquad Q_A(Z)=P_A(Z+w)+R_A(Z+w).
$$
Here $Z$ denotes the old scalar argument, $j=|A|$, $\deg_Z P_A,\deg_Z Q_A<L_j$, $\deg_Z R_A<L_{j+1}$, and $R_A=0$ if the extra subset is unavailable. Both vectors $P$ and $Q$ vanish after summing their components multiplied by $x_A$ and evaluated at $Z=z_{r-1}$. They cannot both be identically zero in $Z,w$.

Form all $w^{-L'_j}P_A(wT)$ and $w^{-L'_j}Q_A(wT)$ simultaneously. Let $m$ be the largest exponent of $w$ occurring and write $H_A(T),J_A(T)$ for the coefficients of $w^m$ in the respective lists. At least one component is nonzero. **Every term in these leading components has $T$-degree at least $L'_j$.** Indeed the coefficient vector of any fixed $w^u$ before rescaling is itself a dependence on the old cube. If nonzero it must contain a monomial $Z^v$ in some component of size $j'$ with $v\ge L'_{j'}$, by the old independence. That monomial attains rescaled exponent at least $u$. Any monomial from the same vector below its own threshold attains exponent strictly less than $u$, so cannot survive at $m$. At fixed component and fixed power of $T$ distinct $u$ give distinct rescaled exponents, so this comparison is unaffected by cancellation.

Extracting $w^m$ in the translated relation gives
$$
 \deg_T\big(J_A(T-1)-H_A(T)\big)<L_{j+1}.
$$
Take a component where either side contributes a nonzero polynomial. Necessarily $L_j>L'_j$, hence $q=L_{j+1}<L'_j$ by (1). Differentiate $q$ times in $T$, including the identity operation at $q=0$. The two derivatives coincide and are nonzero, since all degrees are below $p$ and the chosen nonzero polynomial has degree at least $L'_j$. The common polynomial vanishes at $0$ and $1$ to order at least $L'_j-q$ each, but has degree at most $L_j-1-q$. Inequality (1) gives $2(L'_j-q)>L_j-1-q$, a contradiction. This proves the step.

## 2. Two profiles, one common choice of weights

For the rest of the proof put $D_{\max}=3n$ and assume $p>D_{\max}$. Let $t\le n$ be the active support size.

First, the full staircase $L_{j,r}=r-2j+1$ for $j\le\lfloor r/2\rfloor$ obeys (1) with equality at every step from $r=0$ through $t$. At $r=0$ there is one independent column. For $0\le j\le r/2$ the number of ballot subsets of size $j$ is $\binom rj-\binom r{j-1}$ (reflect the initial segment ending at the first excess of chosen over unchosen positions to count the nonballot subsets). For any $d\le t/2$ the independent staircase columns with $v+|A|\le d$ number
$$
 \sum_{b=0}^{d}\sum_{j=0}^{b}\left(\binom tj-\binom t{j-1}\right)=\sum_{b=0}^d\binom tb .
$$
All have Boolean degree at most $d$, so they span the full degree-$d$ filtered space. In particular all Boolean polynomials of degree at most $d$ can be expanded in that subset of columns. This uses no division by a characteristic-dependent integer.

For the second profile, fix $d=\lfloor t/128\rfloor$ and $t\ge t_*=128(a+2)$. At the final size demand $L_{j,t}=D_{\max}+1$ for all $0\le j\le d$ and zero otherwise. Going backward until $r_0=2d+1$ use
$$
 L_{j,r-1}=\left\lceil (L_{j,r}+L_{j+1,r})/2\right\rceil,\qquad L_{d+1,r}=0 .
$$
The profiles are nonincreasing in $j$ and satisfy (1). To check the starting rank, let $b_j=2(d-j)+1$ for $0\le j\le d$ and $b_{d+1}=0$. Then
$$
 L_{j,r-1}-b_j\le\tfrac12\big((L_{j,r}-b_j)+(L_{j+1,r}-b_{j+1})\big).
$$
Iterating bounds the excess at $r_0$ by
$$
 (D_{\max}+1)\Pr[\operatorname{Bin}(t-2d-1,1/2)\le d]
 \ \le\ (3n+1)2^d(3/4)^{t-2d-1}<1 .
$$
The probability bound applies Markov's inequality to $2^{-\operatorname{Bin}}$. The strict inequality follows, for example, from $3n+1\le 2^{a+2}$, $d\le t/128$, and $\log_2(4/3)>1/4$. Thus the second profile at $r_0$ fits inside the staircase there. It suffices in general that it fits, even for smaller finite parameters.

Maintain both ranks using the same weights. For $3n<p\le N$, work in an auxiliary field $K=\mathbb F_{p^l}$ of the least degree with $p^l>4n2^n+2$. At each step with preceding weights already chosen, the rank lemma gives a nonzero minor polynomial in $w_r$ for each required profile. Their degrees together are at most $(3n+n)2^r$. Choose a value in $K$ passing both actual rank tests by enumeration. The size of $K$ is at most $p(4n2^n+2)$, polynomial in $N$. Enumerating an irreducible by trial division and doing finite-field matrix arithmetic are deterministic polynomial-bit-time tasks at these sizes. One can perform the entire construction separately for each needed $t$ and $p$. The enumeration and pivoting determine constants for the uniform circuit generator. They do not depend on the database, native randomness, or a representation of the native field. For $p>N$ retain the earlier characteristic-independent rational branch. Finitely many exceptional small input sizes can reply with the database.

## 3. Scalar measures and the answer circuit

Use sign coordinates $s_i=(-1)^{x_i}$ and the linear sign probe
$$
 z(x)=\sum_i w_i s_i=\sum_i w_i-2z_t .
$$
The change of scalar variable is affine with invertible slope, preserving independence for both profiles. For any $D=m+2d\le D_{\max}$, select the linear functional on the final second profile which reads the coefficient of the column $z^D$ (empty ballot subset) and kills every other listed column. Extend it to the whole function space on $\{0,1\}^t$ by Gaussian elimination, writing it as weights $\mu(x)$ on the cube. For any Boolean polynomial $Q$ of degree at most $d$ and $e\ge0$ with $e+d<D$,
$$
 \sum_x\mu(x)z(x)^D=1,\qquad
 \sum_x\mu(x)z(x)^e Q(x)=0 .
$$
Indeed the staircase expansion of $Q$ uses $z^v x_A$ with $v+|A|\le d$. Multiplication by $z^e$ stays in the final second profile and no exponent reaches $D$. This is the whole correlation condition, including powers and lower-support terms, required in the [archived flat-product recursion](../../apir-dense-research/archive/rational.md).

For clarity about a native field $F$ of arbitrary extension degree in this characteristic, compute a single weighted flat-product step in $F\otimes_{\mathbb F_p}K$. All inversions for construction of the measure occur offline in $K$. No inverse of an arbitrary element of the tensor algebra is needed. The previous step's formal coefficients are native. Use the projection fixing $1$ to the native component of the tensor-basis representation on both the emitted answer and the next formal coefficients after each step. This commutes with applying the formal polynomials at native entries. The surviving top coefficient is the original native one. The forbidden near-top coefficients are zero at every real bit and pad assignment before projection, hence after projection too. Only the permitted residual coefficients propagate. They are projected as formal polynomials without Boolean simplifications. In the truncated coefficient evaluator all substitutions and projections are performed in the indicated order. Even an implementation retaining independent copies of the auxiliary algebra down a chain multiplies the cost by at most $l^{O(a)}=2^{O(a^2)}$.

More explicitly the shifted input at the chosen cut has the form $z(u\oplus\sigma)X+B^\sigma$ with $B^\sigma$ independent of the virtual public address. In degree $m$ the flat product's top term is $z^D\prod X_i$. Every other term has $z$ exponent $e=D-|\nu|$ for $|\nu|>d$. Near-top Fourier extraction tests only Walsh characters missing at most $d$ selected coordinates, which have Boolean degree at most $d$. The top term is independent of the pad, so the sum over all twists $\sigma$ gives exactly one times the hidden product, before multiplication by the parent sign. For each fixed twist the measure cancels all the tested errors. There is no assumption that $\mu z^D$ itself kills the nonconstant low characters for a fixed twist. All other children drop at least $d+1$ support positions, and hidden degree grows by at most $2d$, preserving the bound on hidden degree plus twice public support of $3n$. The sign and normalization factors outside the moment table in the archived formula are powers of two and invertible. This proof is independent of the characteristic-zero Gram construction, including its bad determinant primes.

## 4. Four physical lengths and scope

Use the [reviewed binary schedule](../../apir-relaxed-ais-review/RESULT.md) with singleton probes and the above threshold $t_*$, using the full parent support $t$ at each lowering. Let $R=4096a$, $w=a^4$, $h_0=n$, $p_j=nh_j$ (pad count), $h_{j+1}=h_j+(w+1)p_j$. For all sufficiently large sizes $2^w>2p_j$ throughout. Including the role bit in the two queries and padding the two replies to the same length, the branch uses
$$
 U=1+n+w\sum_{j<R}p_j,\qquad
 W=\max\left(\sum_{j<R}(2p_j+1),\ \sum_{i<t_*}\binom ni\right).
$$
These formulas apply directly for $3n<p\le N$. In a combined large-characteristic implementation take the coordinatewise maximum with the old $p>N$ branch, which can keep its original threshold $4096b$, $b=8\lceil\log_2(8n+2)\rceil$. No flag is required to distinguish these two modes since all parties can detect the characteristic range. Its four lengths are $U,U,W,W$, each with logarithm $O(a^2)$. For each fixed target the map from fair tapes to the first endpoint's public address and translated pad words is a bijection. In the proof one can invert it using that fixed target and undoing each earlier layer in order. The endpoint never needs to know the target. The other endpoint receives the original tape. Therefore the entire marginal query distributions are exactly target independent. The layer calculation holds for every tape and chosen common cut. It gives $\epsilon=\delta_L=\delta_R=0$. No new upload or download carries auxiliary elements. The signs, probe weights and measures are all public. Additional modes in a combined protocol require their own fixed-width maximum and any selector bits.

The explicit search uses at most polynomially many candidates and matrices of dimension at most $2^n$. Previous recursive compilation uses $O(t)$ branch bits per active node, $\sum t=O(n)$ along a chain and coefficient-array dimensions $2^{O(a^2)}$, so all generators and arithmetic circuits remain polynomial size in $N$. The finite prime list through $N$ permits selecting the characteristic in the common circuit by zero tests on integer constants. All division in parallel branches, including inactive ones, requires the usual protected denominators. The result is a widened zero-error range. A complete zero-error protocol paying for a slower small-characteristic fallback has to charge that fallback even for the good characteristics.

The cutoff here rests on avoiding differentiation of degrees at least $p$. This construction does not settle $p\le3n$. Neither the rank calculation nor the tests give a general impossibility claim in those characteristics.


## 5. Reproduction

Run python3 -B check.py in this directory with NumPy and compare with [exact.log](exact.log). The finite examples use the backward profile fit directly, below the deliberately generous asymptotic threshold. At $t=9,d=1,D=27,p=29$ the two ranks are 252 and 512. At $t=8,d=2,D=5,p=29$ they are 168 and 256. Both use the prime field itself and an exhaustive deterministic ordering of the candidates, which suffices for these two examples. The second example also checks the homogeneous majority-of-five flat polynomial for all 58 bit and scalar-offset pairs. The signed shift test evaluates the full Boolean cube for both the actual and twisting signs and checks 222 Fourier coefficients including wraparound cases. The generic rank proof, rather than these finite examples, provides the parameter range and the extension-field guarantee.

## 6. Fixed-width block specialization

Already a fixed block width gives a larger range. Group $a$ bits as one digit in $(\mathbb F_2)^a$ and use $m=\lceil n/a\rceil$ digits, padding the database by zeros. Begin with $u=i\oplus\alpha$ on the $ma$ bits, where $\alpha$ is uniform. The initial hidden labels are the $h_0=m(2^a-1)$ Boolean parities $r\cdot\alpha_j$ of each digit for each nonzero $r\in(\mathbb F_2)^a$. In an initial Fourier term there is at most one nonconstant character per digit. Its hidden factor is $1-2(r\cdot\alpha_j)$ and contributes just one degree. Supply a probe $\chi_r(u_j)$ for every digit and nonzero $r$ and every old label. A given parent uses only one sign per active digit. These signs are independent in the public Fourier sum. On the chosen cut the expression involves only these signs and the hidden variables. Multiplication by the parent character thus either retains or removes that digit's frequency. No other frequency of that digit is created. The degree bound plus twice the active digit count is now at most $3m$, so the rank argument applies for $p>3m$. For $3m<p\le 3n$ one may use auxiliary cardinality just above $4n2^n+2$ as before.

The per-layer pad count is $p_j=h_0 h_j$ with the same recurrence for $h_{j+1}$. Each upload uses $1+ma+w\sum p_j$ (the second role derives the parity labels from $\alpha$), and each reply uses the maximum of $\sum_j(2p_j+1)$ and $\sum_{i<t_*}\binom mi(2^a-1)^i$. All four logarithms are $O(a^2)$. The seed inversion and honest-cut identities hold without independence assumptions on the old parity labels. The possible root frequencies number $2^{ma}$ and children only delete active digits. This preserves polynomial generation time. The main report further refines block sizes during recursion.
