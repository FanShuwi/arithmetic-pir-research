# A low-degree target parameter does not compress these masks

A possible way to avoid explicitly sending a large mask is to give each side a short description of a *curve* in the space of masks. At the private target parameter the two points on the curves should differ by the desired direction. An attractive feature of this idea is that products of many polynomial coordinates stay polynomials in a single parameter. Even degree one can give $2^n$ different values for a fixed description, outside the small-range regime of [WALKS](WALKS.md).

Here are two results over binary extensions.

* For the filled dictionary of [TOTAL](TOTAL.md), even allowing rational maps of a polynomial number in $a$ of arbitrarily placed Frobenius powers, and $2^{a^{O(1)}}$ exceptional choices of map per description, the leading upload exponent cannot be reduced by such reconstruction.
* Independently, for an additive two-part client decoder of this form, **even without reconstructing any old mask**, each simultaneous query must be long. A fixed number of powers, polynomial degrees in $n$, $2^{o(n)}$ choices and sufficiently small errors give a lower bound $N^{\Omega(1)}$ bits **per query**. Arbitrary nonlinear replies are allowed. The decoder class is important. This does not limit general PIR or general binary decompositions of the private target.

We prove a common lemma and give explicit parameter inequalities. Logarithms are binary. In this file $q=2^n=N$, $E=\mathbb F_q$, and $K$ is any finite binary extension containing $E$ and the field for the data. Enlarging $K$ for analysis is free. If any element is physically transmitted the wire must pay its actual width.

## 1. Edges, pieces and thinning

Let the target $t$ be uniform in $E$. Each side $i$ has a random ordinary description $Q_i$ with at most $2^{M_i}$ values. Its worst pairwise TV over targets is $\eta_i$. At either endpoint the client may use one of $J=2^r$ pieces of the description. The two piece choices can be private arbitrary joint functions, including functions of both queries and the target. They need no privacy. We even allow choosing any successful pair of pieces in an existence argument. A vertex $v$ is a description together with a piece index.

An edge at $t$ is good if there are maps attached to its selected vertices satisfying
$$
                         P_v(t)+P_w(t)=d(t)                         \tag{1}
$$
in $K^h$, with both sides defined there. In applications the maps and $d$ may first be longer lists and $h$ a dimension after a common linear projection. Each vertex has just one fixed map. Suppose the good edge probability is at least $1-\epsilon_*$, and
$$
                    \rho=1-\epsilon_*-\eta_L-\eta_R>0 .
$$

We may color the edges by any of $C$ colors to select a common projection or variable change later. There is a nonempty single-color subgraph of good edges in which **every remaining vertex touches at least $\delta q$ distinct targets**, where
$$
                           \delta=\rho/(4CJ).                       \tag{2}
$$
Indeed, if $\mu_i$ is the ordinary description marginal, the joint marginal of the target and that description is within $\eta_i$ of uniform times $\mu_i$ by convexity. Discard failures and trim the excess over $\mu_i(Q_i)/q$ for each $(t,Q_i)$ on each side. This loses at most $\epsilon_*+\eta_L+\eta_R$ in total. Retain one color of mass at least $\rho/C$. Repeatedly delete a vertex with fewer than $\delta q$ distinct remaining labels and all its edges. The weight lost at that vertex is at most $\delta\mu_i(Q_i)$. Summed over both sides and all pieces this costs at most $2J\delta$. Positive mass remains. The argument uses no independence between the two views.

## 2. Separation and dimension lemma

We now use only this subgraph. Allow a common relabeling $T=t^{2^j}$, a bijection of $E$. Write all maps in the new parameter. Suppose each $P_v$ is rational in at most $m$ variables $T^{2^i}$, with possibly different positions $0\le i<n$ at different vertices. Suppose there is one common denominator per vector, and numerator and denominator degrees at most $B$ in **each** variable. It suffices that the denominator be nonzero on the incident labels. Let $d(Z)$ be a polynomial vector on the field with
$$
                 \operatorname{span}_K\{d(z)+d(0):z\in E\}=K^h .    \tag{3}
$$

We need this separation property. For a polynomial $R$ of total degree at most $h$ on $K^h$, consider
$$
             D_v(T)^h R\big(P_v(T)+d(Z)\big),                      \tag{4}
$$
where $D_v$ is the common denominator. In every monomial $T^iZ^j$,
* the exponents $i$ use only binary positions in a set $I_v$, and $j$ only positions in a disjoint set $I_d$,
* $i+j<\delta q$.

These are bounds on formal nonnegative powers. No reduction modulo $q-1$ after multiplying out is used. The hypotheses can also hold for a larger degree cutoff $b$ in place of $h$, with the corresponding changes in the proof.

Then each side obeys
$$
                    M_i+r+m\log(hB+1)\ \ge\ h .                    \tag{5}
$$

**Proof.** Suppose $R(P_v(T))$ is identically zero as a rational function for every remaining left vertex. For any right vertex $w$, (4) with $v=w$ vanishes at $Z=T$ on every incident label by (1). This gives at least $\delta q$ distinct roots. The degree bound makes the univariate polynomial identically zero. As the two exponent supports are disjoint, $i+j$ uniquely determines $(i,j)$, so the bivariate polynomial was identically zero. For every fixed $z\in E$, the translated polynomial $R(\cdot+d(z))$ therefore vanishes on all right curves. Interchanging the two sides gives that $R(\cdot+d(z)+d(z'))$ vanishes on all left curves for every $z,z'$. Both operations preserve the degree bound.

Repeat with $z'=0$. At one defined point of any remaining left curve, $R$ must vanish on its translate by the binary span of all $d(z)+d(0)$. Select $h$ independent vectors over $K$ using (3). This set of points contains an affine image of the full $h$-bit cube with invertible linear part. The restriction of degree-at-most-$h$ polynomials to this cube has rank $2^h$, by the multilinear basis after affine substitution. The map taking $R$ to all of its left-curve restrictions must therefore also have rank at least $2^h$.

On each vertex, after clearing the denominator, there are at most $(hB+1)^m$ possible formal monomials in the $m$ variables. Substituting powers of $T$ cannot raise that dimension. There are at most $2^{M_L}J$ vertices. This gives (5) for the left, and the argument from the right is identical. In fact the proof works with rational curves replaced by any parameterization satisfying separation and a bound on the dimension of each restriction.

## 3. A direct protocol lower bound

Consider a one-round two-server protocol on $q$ records of $e$ bits, identified with a public binary field. Ordinary queries include all the incoming information available to the servers, excluding the database and private local randomness. Assume a database-independent client sampler. For simplicity first use deterministic servers. The client sees arbitrary replies $A_i$. Suppose its output on any fixed tape is an addition in $K$ of two expressions
$$
                  G_{i,Q_i,c_i}(T,A_i),\qquad c_i\in[J].
$$
The result is to equal the embedded record in $K$. For each query and piece, at most $m$ Frobenius positions are used. Their set can vary with the query and piece but is fixed across reply contents. For each reply, the expression is a rational function of those powers of the label, of degree at most $k$ per variable in numerator and denominator. Coefficients and denominators can depend arbitrarily on the reply. The client selects the pieces before the answers. Only on the used samples must the formulas be defined. Any exceptional branch can be paid for as a failure. Independent private server coins can be included by first sampling the functions for all possible queries independently of the client, then fixing a choice with at most the average failure on the tests below. This does not alter the query law. Public randomness known to a server needs to be included in the ordinary description or treated by conditioning with the corresponding privacy accounting.

Let $\epsilon$ be worst-case correctness error and $\eta_i$ worst fixed-database pairwise TV of the complete local view. Query marginal TV is at most this by projection. Fix $h\ge1$ and take
$$
 \begin{aligned}
  C&=2m+1,\quad g=\lfloor n/C\rfloor,\quad
  \epsilon_*=Cnh\epsilon,\quad \rho=1-\epsilon_*-\eta_L-\eta_R,\\
  B&=nh k,\qquad
  b_P=\max(1,\lceil\log(mhB+1)\rceil),\qquad
  b_d=\lceil\log(h^2+1)\rceil,\qquad
  b_0=\lceil\log(1/\delta)\rceil+1 .
 \end{aligned}                                                     \tag{6}
$$
Use $m,k\ge1$ by padding and (2) for $\delta$. If $\rho>0$ and
$$
                       b_P+b_d+b_0\le g,                            \tag{7}
$$
then (5) holds for both query lengths. If a common denominator of degree $k$ works across the tested replies at a given vertex, use $B=k$.

To prove this, partition the cyclic list of $n$ positions into $C$ consecutive arcs as evenly as possible. Each edge misses a whole arc in the union of the used positions of both sides. Choose such an arc as its color. For each color rotate the parameter so that a missing interval of length $g$ is at the top $g$ positions. Rotation is allowed because conjugating by a Frobenius bijection rotates all positions on field inputs. Put
$$
                  b=n-g+b_P,\qquad
                  d_j(T)=T^{2^b j},\quad 1\le j\le h .
$$
Use as test databases the $n$ individual binary coordinates of each of these $h$ functions on all labels, for each of the $C$ rotations. Fill each record with the indicated zero or one. The simultaneous correctness event on this whole set of tests costs at most $\epsilon_*$ by a union bound. These hypothetical tests only appear in the proof. They do not require running the protocol on other databases during retrieval. The ordinary query pair and the pieces are already fixed on a common tape. Apply §1 to the successful samples.

At the selected color take each endpoint's list of client contributions on these $nh$ tests. Combine each set of $n$ by the binary basis of $E$ to obtain the vector in (1). Multiplying all $nh$ denominators gives bound $B$ in (6). In (4) the $T$ exponents are sums of at most $mhB$ powers from positions below $n-g$. Thus they are strictly below $2^b$. The $Z$ exponents are multiples of $2^b$ and at most $2^b h^2$. Consequently there is no overlap, and each sum is less than $2^{b+b_d}\le 2^{n-b_0}<\delta q$. The powers $2^b j$ are distinct, positive and below $q$, so (3) follows from the root bound. This proves (5) for arbitrary nonlinear server replies under this decoder hypothesis.

**Linear variant.** If each realized total decoder is binary linear on the data, then on a uniform database its success probability is at most $1/2$ unless it is the correct linear map. Thus use $\epsilon_*=2\epsilon$ instead in (6), by averaging over the uniform database. A wrong affine functional also agrees on at most half the inputs. The argument includes deterministic linear endpoint tests and more general implementations with this property.

For fixed $m$, $k\le n^{O(1)}$, $r=o(n)$, $\epsilon\le N^{-c}$ with fixed $c>0$, and $1-\eta_L-\eta_R$ bounded below by a positive constant, take $h=\lfloor 2^{\alpha n}\rfloor$ with any
$$
                      0<\alpha<\min(c,1/(4(2m+1))).
$$
The strict margin absorbs all logarithmic terms in (7). Then $M_i\ge (1-o(1))h$ bits at each end. The linear variant with small constant errors only needs $\alpha<1/(4(2m+1))$ and positive constant $\rho$. If **both sides always use the same single position**, use $C=1$ with an empty top interval of length $n-1$ after rotation, i.e. $g=n-1$ instead. In the common-denominator case $b_P=\log h+O(\log n)$ and the exponent condition in that example becomes $\alpha<1/3$. These are sufficient bounds, with no optimality claim.

For fixed query and response lengths $M_i$ bits and $V_i$ words of width $e$, charge $M_L+M_R+e(V_L+V_R)$ bits, or $\lceil M_L/e\rceil+\lceil M_R/e\rceil+V_L+V_R$ whole words. If a reply uses a separate longer field, include its true bit width instead. With variable-length descriptions use the logarithm of actual support size for $M_i$ in (5). For strings of at most $l_i$ bits this is less than $l_i+1$. No query bound on expected lengths without further argument is implicit.

The result does **not** cover arbitrary postprocessing after forming a sum in an auxiliary field. An arbitrary binary projection or trace of that sum need not obey (1) in $K$. For instance a trace may require all $n$ Frobenius positions. Many independent target coordinates, large lists of private decoder choices and arbitrary nonlinear joint decoders are also outside this statement. In particular the powers in [FIVE](FIVE.md) and the bit coefficients in [TOTAL](TOTAL.md) need not give a low-degree final expression of the required kind.

## 4. Application to a dictionary of binary monomials

Here no restrictions on the final PIR decoder are imposed. We test a proposed intermediate task. The two sides, or the client from their descriptions, produce vectors in $K^u$ whose sum at the true parameter is the old **binary** direction vector, embedded in $K^u$. Individual vector entries need not be binary. The client may privately choose both pieces after obtaining the entire descriptions. Allow arbitrary protocols to produce them, measuring their actual support logs $M_i$ and their marginal TV. Each vector at each vertex is given by rational functions of at most $m$ common Frobenius positions, of individual degree at most $k$ per variable, with possibly different denominators for every entry. The positions can vary with the vertex. We only require (1) on the realized samples and at the desired coordinate projection. Let $\epsilon_*$ denote the average failure probability, including poles. Assume $\rho>0$.

Use any binary affine bijection of the $n$ address bits to $E$ as parameter. Suppose among the direction coordinates are **all products of one chosen address bit from each of $l$ disjoint blocks**, whose lengths are $d_1,\ldots,d_l$. Write $u$ for an upper bound on the number of coordinates kept. To simplify the parameter choices below, take $u$ to bound the size of the entire dictionary. We will only need the denominators for the tensor coordinates, which could give a smaller bound. Set
$$
 \begin{split}
   C&=(n+1)^{2m},\qquad B=uk,\qquad
   b_P=\max(1,\lceil\log(mu B+1)\rceil),\\
   b_d&=\lceil\log(ul+1)\rceil,\qquad
   b_0=\lceil\log(1/\delta)\rceil+1,\qquad
   F=2m(b_P+b_d)+b_0+b_d .
 \end{split}                                                        \tag{8}
$$
Color by the ordered pair of position sets, using sorted padded lists. This fits $C$. After §1 only at most $2m$ common positions remain. Suppose $n>(2m+1)(b_P+b_0+1)$ and every block has $d_j>F+1$. A valid lower bound is (5) with
$$
                              h=\prod_j (d_j-F-1).                  \tag{9}
$$

For the proof rotate the parameter to leave the last $b_P+b_0$ positions free of selected powers. Such a gap exists by cutting after the selected positions and choosing a largest empty arc. Denote their rotated union by $A$. Let $I$ be the union of the intervals $[i,i+b_P)$ for $i\in A$. In (4) every possible $T$ exponent is a sum of at most $mhB\le muB$ powers of two from $A$, so its occupied digits lie in $I$. To justify the latter statement, split the union into runs of overlapping or adjacent intervals. Within a run whose last starting position is $j$, the total is $<2^{j+b_P}$ and is divisible by the power at the first starting position. Contributions from separate runs cannot carry into each other. Every used position is below $n-b_0$.

Call a position $p$ safe if $[p,p+b_d)$ is below $n-b_0$ and disjoint from $I$. There are at most $F$ unsafe positions by (8), including the high end. In each block take $d_j-F-1$ independent $K$-linear combinations of the corresponding address bits whose univariate representations are linear combinations of $T^{2^p}$ **only at safe positions**, with zero constant term. Indeed the address bits after an affine relabeling and Frobenius rotation are affine binary functions. Their linear parts have a basis of Frobenius powers over $K$, by dimension and the root bound on $E$. The original bits in any one block are independent over $K$ by evaluation on the binary cube. Removing unsafe coefficients and the constant imposes at most $F+1$ linear conditions.

Project the tensor coordinates to all $h$ products of one selected form from each block. Clearing the original vector denominators uses degree at most $B$ per variable, also after projection. The projected products are independent as functions over $K$, because they are the tensor products of independent functions on disjoint blocks in the original binary variables. They vanish at $T=0$ by the condition on the constants. Thus (3) holds. In each monomial of (4) the $Z$ exponent is a sum of at most $hl\le ul$ powers in safe positions. The same run argument bounds its support by the union of the safe intervals, disjoint from $I$ and below $n-b_0$. This proves separation, including $i+j< 2^{n-b_0}<\delta q$, and completes (9).

**For the actual filled input of TOTAL.** Let $a=\lceil\log(n+2)\rceil$, take its initial block size $a$, and use $u=u_0$ there. Suppose $m,r,\log(k+1)\le a^c$ for any fixed $c$ and $\rho$ is bounded below by a constant. These hypotheses allow degree $2^{a^c}$ and up to $2^{a^c}$ maps at each fixed description. By [TOTAL (4)](TOTAL.md), $\log u=\beta a^2+O(a\log a)$ with $\beta=1/(2\log(31/21))$. In (8), $F\le a^{O_c(1)}$ for $l=O(a)$.

Use the blocks in [WALKS §3](WALKS.md), starting at a sufficiently large constant times $\log(a+2)$ depending on $c$, without shortening the first one. In brief, keep the first copy of the child each time. At level $j$ through the next-to-last lift divide the fresh positions into $\nu_j$ disjoint blocks, one per pass. Keep every choice of one position per block and then use downward closure. Every product occurs, $\nu_j=O(1)$ and block lengths are $2^{j+\log(a+1)-O(1)}$. Take the starting level large enough that every used length exceeds $2(F+1)$. By [TOTAL (3)](TOTAL.md),
$$
                       \log h\ge\beta a^2-O_c(a\log a) .
$$
Equation (5) subtracts only $a^{O_c(1)}$ from $h$. Thus for either description
$$
                  \boxed{\log M_i\ge \beta a^2-O_c(a\log a).}       \tag{10}
$$
This includes a scalar parameter with many possible values at each fixed description and is independent of the range bound in WALKS. It only applies if the selected old directions really are realized. It places no such restriction on directly reproducing a final answer, or on replacing this dictionary with a new construction. Likewise, arbitrary nonlinear relabeling of the target before the parameterization may destroy the safe-position projection in this section.

## 5. A useful witness to the scope

The curve condition is of some interest even when mask values are allowed to be nonbinary. For example the single-row [CARRIES](CARRIES.md) correction can be used with formal input masks in an arbitrary binary extension. To do so, in place of the power $A_i^{2^p}$ in every slot take the **linear form** on the row with just the coefficients of $A_i$ raised to $2^p$. On a binary point this form changes by $X^{2^p}$ under the specified shift. After division by $X^{2^p}$ its change is one. The identity in the separate slots and the carry count therefore remain valid, without taking powers of the mask inputs. The coefficient projection used to return from the auxiliary extension is applied to formal coefficients, not to a mask value. The identity before projection is a formal one in the row coordinates for each binary point, including $X=0$ by the nonnegative powers and polynomial invariance argument in CARRIES. All operations with projected polynomials then extend to any binary field. The row degree bound is unchanged when powers of mask variables are kept and counted with multiplicities. In later passes treat repeated factors as distinct rows, then identify their variables. The unmarked forms, the subspace interpolation and the leading row products in [PASS](PASS.md) are multilinear identities before these identifications. The cycle lift and the early single decrements of [BOUND](BOUND.md) also hold with formal masks. This explanation uses the single-row construction and does not require extending the Boolean certificates in TRIPLES.

For a point degree of $\operatorname{poly}(a)$, such a polynomial could be evaluated on polynomially parameterized masks by returning the coefficients of the composed polynomial, also retaining the short point monomials. For example with one parameter of degree $B$ and mask degree $D$, each fixed point coefficient needs only $BD+1$ field entries before further processing. This explains the incentive to try the curve substitution. The description bound above concerns the preceding reconstruction step. The same block argument applies with the single-row pass count and its coefficient $1/(2\log(13/9))$ in place of $\beta$.

## 6. Arbitrary scalar functions of joint information

In a different tradeoff one can dispense with the positions and even the relationship of the private parameters to the target. Suppose the desired old directions span $u$ dimensions and the risk bounds hold at every target. At a fixed description allow each output vector, up to a common nonzero scaling, to come from **any one of $J$ vector polynomials**, each in $m$ parameters with individual degree at most $k$. Coefficients may be arbitrary in any common field of characteristic two. Parameter values, the scaling, and choice of polynomial may use both endpoints, the target and extra coins. Allow the zero vector. This includes ratios with a common denominator, but not the arbitrary different denominators at all $u$ coordinates of §4 at the same degree.

Restrict the targets to $u$ independent directions and apply a common linear transformation sending them to distinct unit vectors. The hypotheses on individual risk and privacy persist. The polynomial-parameter version of [HANKEL §§1–4](HANKEL.md) applies with $N'=u$, $D_i(j)\le J(jk+1)^m$ at positive degrees. Use $h'=2b$ in that theorem. For fixed $m\ge1$, $k\ge1$, $\rho$ bounded below and $u/(J k^m)$ growing, choose
$$
                 b=\left\lfloor c_m\left(\frac{u}{J k^m}\right)^{1/(m+1)}\right\rfloor
$$
with the positive constant small enough depending also on the success margin. This makes the strict deletion inequality hold, since $3b(A_L+A_R)\le18bJ(bk+1)^m$. Then $M_i\ge b-\log(J(bk+1)^m)$ on either side. The bound uses a linear change of **outputs** and hence preserves the common scaling and degree count.

For the full binary monomial dictionary, directions span its full cardinality by independence of squarefree monomials on the cube. Thus with the setting of TOTAL, fixed $m$ and $\log(J k)=o(a^2)$, this gives
$$
                         \log M_i\ge\left(\frac{\beta}{m+1}-o(1)\right)a^2 .
$$
It rules out an order change by this type of intermediate reconstruction even if the few extension symbols supplied privately at decoding are arbitrary functions of the joint sample. The stronger leading coefficient in (10) uses the Frobenius position assumption. Neither of the results in these two sections applies merely from correctness in retrieving the final record.

## 7. Checks

[curves.py](curves.py) and [log](curves.log) contain three checks.

* Eight $\mathbb F_8$ records use $E=\mathbb F_2[T]/(T^3+T+1)$. A uniform binary mask $Y$ goes to the first site and $Y+e_t$ to the second. Both also get a uniform index $i\in\{0,1,2\}$ in two bits. Set $\phi_i(z)=z^{2^{i+1}}+z^{2^i}+1$, nonzero since the order-seven multiplicative group has no element of order three. For local mask $A$ each site replies with $X_0 X_1+\sum_z A_z \phi_i(z)X_z$. The client divides both answers by $\phi_i(t)$ and adds. This is exact with TV zero on each side. Each upload is 10 bits and each reply a three-bit word. Total 26 raw bits, 10 whole words or 30 padded bits. At $t=3,i=1$ masks 157 and 149 give replies 6 and 2. Multiplying by the inverse 6 gives parts 2 and 7 and output 5. There are 1,579,008 checks on every binary database plus one dense word database. A second version adds four bits per side, revealing the target with flags of probability $1/16$ and $1/32$ respectively, and flips the output on another event of probability $1/32$. It costs 34 raw bits or 12 whole words. This independently verifies the distinct risk parameters.
* A direction test on $\mathbb F_{4096}$ uses $d(T)=(T^8,T^{16},T^{32},T^{64},T^{128})$. With uniform $U$ and its translate $U+T$, the maps $d(U)+(1,2,3,4,5)/(1+T)$ sum to the required vector except at a pole. The descriptions are one 12-bit field element per endpoint. This checks a reconstruction primitive, with no server answer or PIR claim. The test expands 756 cleared polynomials with 25,253 nonzero terms and verifies disjoint exponents, then computes rank 32 on the multilinear restrictions.
* A trace-basis calculation in $\mathbb F_{2^{64}}$ removes 24 unsafe positions by explicit linear combinations. It then checks the integer bounds for two blocks of length 256, $m=k=1$, one piece, zero risks. With the full $65,536$ products, $F=142,h=12,769$ give at least 12,740 description bits per side in this restricted problem. The calculation of these lengths does not enumerate a field with $2^{512}$ elements.
