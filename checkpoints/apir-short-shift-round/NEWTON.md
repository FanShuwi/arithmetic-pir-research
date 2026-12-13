# Short sums of directions in growing characteristic

This test uses one scalar from a translated site. It does not impose a derivative formula on the other answer. It explains why applying [ODD](ODD.md) with a growing prime to the usual sparse Walsh keys cannot give a subquadratic communication logarithm. The proof permits errors and does not require finding weights in ODD. A sharp example for one signed relation is included.

## 1. The scaling condition

Fix a prime $p$, $K=\mathbb F_{p^e}$, and $m$ prime symbols in the mask $Y$. Consider identities on a finite target set $D$,
$$
 f(x)= A_f(Y+\delta(x)) + B_f(Y,x),\qquad
 B_f(Y,x)=\sum_{j=1}^V b_{f,j}(Y) h_j(x),                         \tag{1}
$$
with fixed $\delta:D\to\mathbb F_p^m$, $h_j:D\to K$, and
$$
                   A_f(cY)=c A_f(Y)\quad(c\in\mathbb F_p^*).       \tag{2}
$$
Condition (2) holds for a homogeneous polynomial of degree $p$, or any sum of homogeneous parts of degrees congruent to 1 modulo $p-1$. We allow arbitrary functions with (2). A constant offset can be moved to the unshifted answer with a constant coefficient. A client term independent of $f$ can be eliminated by subtracting two database instances, paying the sum of their errors. Linearity in $f$ is unnecessary. The coefficients $h_j$ are functions of the target, independent of the seed.

Let $\epsilon_x$ bound failure for this $f$ with a uniform mask at target $x$. Each site receives $m$ prime symbols. The shifted site returns one $K$ word, the other returns $V$. Count
$$
  2\lceil m\log_2 p\rceil+\lceil e\log_2p\rceil+
                 \lceil e V\log_2p\rceil\quad\text{bits},
 \qquad 2\lceil m/e\rceil+1+V\quad\text{whole }K\text{ words}
$$
for the two formats, the latter of width $\lceil e\log_2p\rceil$ bits each. With exact translation of a uniform mask, the TV distances of the complete individual views are both zero, including deterministic computations and replies on a fixed schedule. If (1) comes from a coupling with original-mask marginal within $\theta_x$ of uniform and the claimed translation or reconstruction rule can fail with probability $\nu_x$, one may use physical error plus $\theta_x+\nu_x$ here. Small pairwise privacy distance alone does not guarantee closeness to uniform.

**Short relation test.** Suppose two lists $x_i^\pm$ of equal size $l$, $1\le l<p$, satisfy
$$
      \sum_i\delta(x_i^+)=\sum_i\delta(x_i^-),\qquad
      \sum_i h_j(x_i^+)=\sum_i h_j(x_i^-)\quad(j\le V).             \tag{3}
$$
Put $D_f=\sum_i(f(x_i^+)-f(x_i^-))$. Then $D_f=0$ if
$$
               l\binom{3l-1}{l-1}
                 \sum_{i=1}^l(\epsilon_{x_i^+}+\epsilon_{x_i^-})<1 .
                                                                    \tag{4}
$$
In particular (3) is impossible for distinct multisets if all unit databases are required and (4) holds for each. With zero error this implies
$$
               \binom{|D|+l-1}{l}\le p^{m+e V}
                       \qquad (1\le l<p).                          \tag{5}
$$
Indeed all different multisets must have different sums, since some multiplicity differs by a nonzero element of the prime field.

## 2. Proof by Newton identities

Write $T_i^\pm$ for translation by the corresponding $\delta$. These are commuting operators on functions. Use power sums $S_k^\pm=\sum_i(T_i^\pm)^k$, $\Delta_k=S_k^+-S_k^-$. If (1) holds on every required mask, applying it to $Y/k$ and multiplying by $k$ gives
$$
                        \Delta_k A_f=kD_f\,{\bf 1}
                                  \qquad (1\le k\le l),           \tag{6}
$$
where $\mathbf 1$ is the constant function. The $B$ terms disappear by (3). Only nonzero prime scalars occur. At a particular $Y$ this equation needs just the $2l$ tests at $Y/k$.

Let $E^\pm(z)=\prod_i(1+zT_i^\pm)$. In the commutative operator ring, modulo $z^{l+1}$, the power-sum form of Newton's identities gives
$$
  E^+(z)=E^-(z)
          \exp\left(\sum_{k=1}^l(-1)^{k-1}\Delta_k z^k/k\right).   \tag{7}
$$
Expand the logarithm of each factor to see this. All denominators through this degree are units, including those in the exponential. Each $\Delta_k$ kills constants, so terms with two or more such factors vanish on $A_f$ by (6). Comparing degree $l$ and applying to $A_f$, the left side minus the corresponding $E^-$ term is zero by equality of total translations in (3). The remaining terms give
$$
       0=D_f\sum_{k=1}^l(-1)^{k-1}\binom{l}{l-k}=D_f .
$$
Indeed on constants each translation acts as the identity. This proof uses the product of actual translations, and never divides by the characteristic.

For (4), choose one uniform base point $Y_0$. It suffices for (6) to hold at $Y_0$ plus all nonnegative sums of the $2l$ directions of total multiplicity at most $l-1$. There are at most $\binom{3l-1}{l-1}$ such sums. In (7) at degree $l$, keep the rightmost $\Delta_k$ intact in every nonempty term of the exponential and expand all operators to its left into translations. Their total multiplicity is $l-k$. Thus (6) on those points permits exactly the preceding cancellations. Each tested point divided by $k$ is uniform. The union bound in (4) gives a simultaneous good choice even with errors deliberately correlated across the tests.

## 3. A quadratic logarithmic cost for local coordinates

Take the whole $n$-bit cube $D$, $N=2^n$, $a=\lceil\log_2(n+2)\rceil$. Suppose each coordinate of $\delta$ and each full coefficient $h_j$ depends on at most $b$ address positions, with possibly different, overlapping sets. Let $b\le a^{O(1)}$. Assume per-target error at most $2^{-c n}$ for a constant $c>0$. If (1) is to work for every database, and $A_f$ is homogeneous of degree $p$ (more generally satisfies (2) and has a polynomial representation of degree at most $p a^{O(1)}$), then
$$
                  \log_2 C_{\rm bit}\ge a^2-O_c(a\log_2 a) .        \tag{8}
$$
The implicit constant also depends on the fixed polynomial bounds. One can instead suppose the coordinates are linear combinations of a total of $M$ local features using $\le b$ positions each. Then the lower bound holds for $\log_2 M$, and gives (8) if $M$ is charged or at most $2^{O(a\log a)}$ times the cost. Uncharged expansions of dense features do not give the same cost conclusion.

For the proof use the database equal to one at the all-ones address only. On a face of dimension $\lfloor\min(c/2,1)n\rfloor$ through that address, the union bound gives some common mask at which all evaluations are correct, for large $n$. Every local function has Boolean polynomial degree at most $b$ over $K$. The output on this face thus has degree at most $b\max(1,\deg A_f)$ after reducing the Boolean relations. The required indicator has full face degree by uniqueness. This forces $p\ge n/a^{O(1)}$.

Choose
$$
      j=\lfloor\log_2(n/a^C)\rfloor=a-O(\log a)
$$
for a sufficiently large fixed $C>0$, so $l=2^{j-1}<p$ and $l=o(n)$. Then (4) holds, since $\binom{3l-1}{l-1}\le2^{3l}$. For every $j$-set of positions consider the face through the all-ones address on exactly those positions. Put the two parity classes of this face on the two lists. Any feature missing a free position has identical sums on them by pairing opposite values of that position. If each feature misses some free position, (3) holds, whereas the desired difference is $\pm1$. Therefore every $j$-set must be contained in some feature's support. In particular $b\ge j$ and
$$
             M\ \ge\ \binom n j\big/\binom b j\ \ge (n/b)^j.
$$
Taking $M=m+V$ in the first setting proves (8). This uses worst-target errors. With only an average error one needs a separate argument to select the faces.

For [ODD](ODD.md), both dictionaries consist of the Walsh characters on the transmitted frequency set, with the constant included. This proves (8) even for an arbitrarily thinned local dictionary used on both sides. For complete block Hamming balls on $w$ blocks of $d$ bits with $wd=n$, $b=kd$ for radius $k\le w$. If $kd>a^2$, the ball already contains the $2^{kd}$ frequencies on a fixed set of $k$ blocks. Otherwise the theorem applies. In particular shrinking the additive loss in ODD's restriction lemma alone cannot give $\log C=o(a^2)$ in these full dictionaries. There is no obstruction here to ODD at fixed $p$ and large supports.

## 4. Why the threshold $l=p$ cannot be included

Take an odd prime and $m=2p-2$. Use the standard basis directions $e_i\in\mathbb F_p^m$ and the additional direction $v=\sum_i e_i$. The elementary symmetric polynomial
$$
                  P(Y)=\sum_{|S|=p}\prod_{i\in S}Y_i
$$
vanishes at every $e_i$ and has value $\binom{2p-2}p=1$ in the field at $v$, by the coefficient of degree $p$ in $(1+T^p)(1+T)^{p-2}$. For every direction $z$ in this list, formally,
$$
              P(Y+t z)=P(Y)+t\sum_i z_i\,\partial_i P(Y)+t^p P(z).
                                                                    \tag{9}
$$
For basis vectors this is multiaffinity. At $v$ the terms retaining any particular $j$ variables with $1\le j\le p-2$ have coefficient $\binom{2p-2-j}{p-j}=0$ in the field by the same factorization with $p-2-j$ in place of $p-2$. Terms retaining $p-1$ variables give the derivative. This proves (9). In particular it realizes the indicator of $v$ using the span of the constant and the coordinate functions for the unshifted decoder. The pure powers $Y_i^p$ give the linear restrictions, so arbitrary values are possible.

To obtain **equal lists of $p$ entries with all multiplicities one**, use $2p$ labels. Choose directions $e_1,\ldots,e_{2p-1}$ in $m'=2p-1$ coordinates. Add $v'=\sum_{i=1}^p e_i-\sum_{i=p+1}^{2p-1} e_i$. List the first $p$ basis directions against the remaining $p-1$ and $v'$. The constants and direction coordinates satisfy (3). Apply (9) on the first $2p-2$ coordinates after multiplying each by the sign of the corresponding coefficient of $v'$. Each basis vector becomes zero or a signed unit and $v'$ becomes $v$. Thus the indicator of $v'$ is still possible. Again use the pure powers for arbitrary data. The physical queries have $m'$ prime symbols each and the replies have $1$ and $V=m'+1$ extension words, with the costs of §1. This is a small-parameter illustration, not a good asymptotic total.

## 5. The formal second-derivative version and changing the frequencies

In (9) the smallest possible linear dependence of directions for **arbitrary** values has at least $2p-1$ entries. Here the polynomial is homogeneous of degree $p$ and (9) is required as a formal identity. To check this, take any independent directions as coordinates on their span, and subtract the pure powers giving their prescribed values. For each coordinate, (9) says the remaining polynomial has no powers of that coordinate of degrees $2,\ldots,p-1$. It also has no pure $p$th powers. It is thus multiaffine homogeneous of degree $p$. At any further direction $z$ on which (9) holds, its expansion $P(z+W)$ has no monomial in $W$ of degree $1,\ldots,p-2$, by taking out the homogeneous degrees in (9). If $z$ is supported on $\le 2p-3$ coordinates, kill at most $p-2$ coordinates to leave $<p$ nonzero. The value there is zero by multiaffinity, and equals $P(z)$ by the gap and multiaffinity in $W$. Thus these further values were forced by the subtracted pure powers. The first example in §4 meets $2p-1$. Taking $b$ instead of 1 as the last permitted non-top degree of $t$ in (9), $1\le b<p$, the same argument uses individual degrees at most $b$ after subtraction. In that case put $c=\lceil p/b\rceil$. The gap in $W$ excludes degrees $1,\ldots,p-b-1$. Killing $c-2$ coordinates can introduce degrees at most $b(c-2)\le p-b-1$, and on $c-1$ nonzero coordinates the polynomial vanishes by the individual degree bounds. This gives the dependence threshold $2c-1$ without asserting sharpness for $b>1$.

Let the original labels be the binary cube, with Walsh directions $\delta(x)=(\chi_d(x))_{d\in\mathcal D}$, $\chi_d(x)=(-1)^{d\cdot x}$ for an odd prime. A useful feature of (9) is that even a change which need not extend to a linear map can be tested. Choose any
$$
 \phi:\mathcal D\to\mathbb F_2^q,\qquad
 d_1+d_2=d_3+d_4\ \Longrightarrow\
 \phi(d_1)+\phi(d_2)=\phi(d_3)+\phi(d_4).
$$
In standard terminology this is a Freiman homomorphism of order two. The very same polynomial satisfies (9) on the new directions $(\chi_{\phi(d)}(w))_d$, $w\in\mathbb F_2^q$. Indeed the coefficient of $t^2$ in (9) vanishes. It is a Fourier sum indexed by pair sums of labels, so every grouped coefficient is zero by independence of characters over $K$. The new grouping only merges such zero coefficients. Over an odd field this means the second directional derivative is identically zero, and differentiation gives all orders $2,\ldots,p-1$ since their factorials are units. The coefficient of $t^p$ is evaluation by homogeneity.

On any affine binary face of dimension $j$ with $2^{j-1}<p$, the restriction of $w\mapsto P((\chi_{\phi(d)}(w))_d)$ lies in the span of the restricted coordinate characters. One proof is the dependence statement just proved, since the face has at most $2p-2$ points and the direction coordinates are in $\mathbb F_p$. Each absent nonconstant frequency on the face also yields a signed test by §1, using gradients and the constant in the decoder. The dependence proof also handles an absent constant.

**Example of the scope.** Choose $\mathcal D$ among sums of at most $k$ members of a list of binary vectors $v_1,\ldots,v_q$ in $n$ dimensions, with no nonempty vanishing subset of size at most $4k$. The $v_i$ may themselves have high weight. The incidence word of the unique subset is a valid $\phi$. If $2^k<p$ then the changed output has no Fourier coefficient of weight $>k$. For each set of $k+1$ positions freeze all the others arbitrarily and use the missing full frequency on that face. All global coefficients containing this set vanish by character independence on the frozen positions. Restricting back to $w_i=v_i\cdot x$ shows that **all** outputs lie in the span of the characters of sums of at most $k$ of the $v_i$. In particular if $\sum_{j\le k}\binom qj<2^n$, arbitrary databases are impossible in (9). This shows why a large pool of dense labels without useful short dependencies may still fail. It does not exclude dictionaries with many short dependencies or nonhomogeneous replies outside (2).

## 6. Finite checks and why to keep nonhomogeneous replies

[Program](newton.py), [output](newton.log). The operator tests use 200 pairs of cyclic translation lists of equal sum at every $1\le l<p$ for $p=3,5,7,11,13,17$. They compare the power-sum recurrences and (7) with actual products in the cyclic group algebra. The program verifies the $2p$-label scheme on every seed at $p=3$ and thirty sampled seeds each at $p=5,7,11$, for every target and unit database. At $p=5$ the two queries have nine prime elements each, the scalar site returns one and the other ten. The four separate messages cost 69 bits by dense coding or 29 three-bit words on a whole-word interface.

Dropping (2) can break the test already at $l=2$, as the last 100 evaluations demonstrate. Take $p=5$, binary $x_1,x_2$, $\delta(x)=x$, $A(Y)=Y_1Y_2$, and subtract $Y_1Y_2+x_1Y_2+x_2Y_1$. The output is $x_1x_2$, although the two pairs of opposite corners agree on every coordinate sum and on the constant. Both sites receive two prime symbols and return respectively one and three. This single-function check costs 20 bits densely or eight three-bit words (each upload costs five bits, the downloads cost three and seven). Here the quadratic rule scales by $c^2$. It is homogeneous, but not of degree congruent to 1. Unrestricted nonhomogeneous rules are likewise outside (2).

## 7. Beyond degree $p$ and a test for mixed scaling

There is a stronger reason to look at genuinely mixed scaling. It is possible to remove the restriction to degree congruent to 1 from the **asymptotic local-feature conclusion for any single homogeneous part of bounded degree relative to $p$**. The relation test of §1 itself still needs (2), as the quadratic example shows.

Write $H=\langle 1,h_1,\ldots,h_V\rangle$ over $K$. For $t\ge1$ use $H^t$ for the span of products of $t$ elements of $H$. Restrict attention to any subset $F$ of labels of size $M_F$, and bound each error there by $\epsilon$.

### A diagonal observation

Suppose first that for each nonzero prime scalar $c$ the function $A_f(cY)$ equals $\lambda(c)A_f(Y)$, with $\lambda$ a multiplicative character, and put $\lambda(0)=0$. For a homogeneous positive degree $d$ this is $\lambda(c)=c^d$. If $\lambda$ is not the identity then $f|_F\in H^2|_F$ whenever
$$
                         (2M_F^2+M_F)\epsilon<1.                 \tag{10}
$$
Choose nonzero $c,d'$ for which $\lambda(c+d')\ne\lambda(c)+\lambda(d')$. They exist because a unital additive function on the prime field is the identity. For every nonzero $b$ the function $A_f(Y+b\delta(x))-\lambda(b) f(x)$ is in $H$ on any labels passing (1) at $Y/b$. For $b=0$ it is constant in $x$.

Choose a common uniform $Y$ for the array
$$
       A_f(Y+c\delta(x)+d'\delta(z))-\lambda(c)f(x)-\lambda(d')f(z)
                             \qquad (x,z\in F).
$$
One test with fixed $z$ and one with fixed $x$ per pair make all columns and rows restrictions of $H$ functions. Impose also the individual tests on the diagonal with scalar $c+d'$ when nonzero. Every tested mask is uniform and (10) suffices. The array lies in the tensor product of the two restricted spaces, by expanding each axis in a basis extending a basis of the restricted space. Restriction to the diagonal is therefore in $H^2$. The diagonal also equals the nonzero scalar difference above times $f$ plus a member of $H$. This proves the observation. In particular, local coefficient supports of size at most $b$ already fail for the indicator on a face of dimension $2b+1$ if (10) holds. Thus (8) holds as stated also for **any one positive homogeneous degree at most $p a^{O(1)}$**, with no congruence requirement. The nonidentity scaling case needs no degree bound at all.

### A finite test using several scalar classes

Allow an arbitrary function on the mask. Suppose there are constants $\alpha_c\in K$, $1\le c\le t<p$, for which
$$
       \sum_{c=1}^t c\alpha_c=1,\qquad
       P(Y)=\sum_{c=1}^t \alpha_c A_f(cY)
                              \quad\text{satisfies (2)} .          \tag{11}
$$
The zero function qualifies as $P$. For a mixture of degrees with residues $r$ modulo $p-1$ a sufficient condition is that the vector $(c)_{c=1}^t$ not be in the span of $(c^r)_{c=1}^t$ for the residues other than the identity. Here residue zero is evaluated on the nonzero scalars. This follows by choosing the separating linear form, and it applies also to sums of arbitrary functions with those scaling laws. For example any residues among $1,2,\ldots,t$ satisfy the test by the Vandermonde determinant. A single other residue $r$ together with the identity permits $t=2$ if $2^r\ne2$ in the field.

Then on $F$, $P(Y+\delta(x))$ agrees with $f(x)$ plus a function in $H^t|_F$, except for a fraction at most
$$
                        \epsilon'=\epsilon\sum_{c=1}^t cM_F^c     \tag{12}
$$
of uniform base masks. Indeed for each $c$ consider
$$
              A_f(cY+\delta(x_1)+\cdots+\delta(x_c))
                              -\sum_{i=1}^c f(x_i).
$$
Every line parallel to an axis is an $H|_F$ function when the tests for that axis pass. There are at most $c M_F^c$ individual tests, each on a uniform mask. As above the whole array then lies in the tensor power. Taking its diagonal puts it in $H^c|_F$. Use (11) to combine the diagonals. The decoder coefficients on exceptional masks can be chosen arbitrarily. This step is a mathematical test with the same query size, not a communicating protocol that sends the larger list for free.

Now apply §1 to $P$ with $\epsilon'$ and the decoder space $H^t|_F$. In the setting of §3 suppose (11) holds with fixed $t$, and retain the bound $\deg A_f\le p a^{O(1)}$ to force $p\ge n/a^{O(1)}$. Take each of the $j$-faces there for $F$. Then $M_F=2^j$ and the inflation in (12) is polynomial in $n$, so (4) still holds. Every $j$-set must lie in a direction support or the union of at most $t$ coefficient supports. With the original $m+V$ local features,
$$
      (1+m+V)^t\binom{tb}{j}\ge\binom n j,\qquad
      \log_2 C_{\rm bit}\ge a^2/t-O_{c,t}(a\log a).               \tag{13}
$$
This still rules out a smaller order for fixed $t$. When the scalar spectrum cannot be separated by a short initial segment, (13) gives no such conclusion. In particular a bound that depends on $t$ cannot simply be applied to every nonhomogeneous response with a uniform constant.

The last program test takes $p=5$, $A=Y_1^5+Y_1Y_2$, $f=x_1+x_1x_2$ on the binary square and the two nonzero scalars $1,2$ with coefficients $2,2$. This gives $P(Y)=Y_1$ on prime-symbol masks. The ordinary residual for $A$ is affine in $x$. After combining, the missing quadratic term belongs to $H^2$, illustrating why the larger space is charged. All 225 axis restrictions of the arrays used in the proof are checked. The original messages have the same lengths as the quadratic example in §6.
