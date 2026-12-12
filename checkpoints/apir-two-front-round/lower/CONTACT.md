# A common pair in the algebraic closure of the legal edges

## Setting and the additional hypothesis

Let the one-round, replicated, two-server family be polynomial-time uniform, over all finite fields, with the strict gates $0,1,+,-,\times$, fair bits and independent uniform native elements in the query generator. Correctness is for each seed, database and target. Privacy concerns the whole query at each site, with the original random tape. Write $t_L,t_R$ for transmitted native lengths and $b_L,b_R$ for answer lengths, with role and padding charged when needed. The theorem allows separate circuits. In particular it applies to a common equal-width circuit. As in [the previous strict analysis](../../apir-strict-lower-round/RESULT.md), on a fixed fair branch correct decoding is a polynomial identity over $\mathbb Z$ in the native tape and database. A nonzero coefficient would survive in a sufficiently large prime characteristic and the polynomial could not vanish on all inputs in arbitrarily large extensions. Taking the database derivative at zero gives row membership over characteristic zero on the generic edge. Denote the two local Jacobian matrices by $U(x),V(y)$, with $N$ columns. Neither the replies nor the decoder have a degree bound here.

Work over an algebraically closed field $k$ of characteristic zero such as $\overline{\mathbb Q}$. For each marked target choose a genuine fair branch, and write $Z_i$ for the joint image closure of its polynomial query map. This is irreducible. Its two projection closures are $X_i,Y_i$. In the simplest case there is one $X$ and one $Y$ and a pair $(x_*,y_*)$ over a sufficiently large field that is in every $Z_i$, with $x_*$ generic on $X$ and $y_*$ generic on $Y$. The two points need not be independent. Equivalently a component of the intersection dominates both marginal varieties. **We impose no condition on the rank of the stacked banks at this pair.** It may even be impossible to sample the pair. This hypothesis is solely about the sampler.

For no fair tape, perfect privacy already gives common marginal closures, by the [integer specialization argument](../../apir-cross-field-lower-round/geometry/GEOMETRY.md). More generally that argument gives private multisets of marginal component names. It does not imply the extra intersection hypothesis. We never replace unconditional privacy by privacy on a fixed tape or a conditioned subevent.

## The bound

Let $a_L,a_R$ be upper bounds on generic row ranks on the two marginal varieties. Let $m_s$ be the transcendence dimension of the marginal on side $s$ (at most $t_s$). For $T$ the set of marked targets,

$$
 |T|\ \le\ \min\left\{
   a_L+a_R {m_R+a_L\choose a_L},\
   a_R+a_L {m_L+a_R\choose a_R}\right\}.                                      \tag{1}
$$

One can always substitute the physical $b_s,t_s$ for $a_s,m_s$. This allows arbitrary redesign of both local answer circuits within their widths, arbitrary edge-dependent decompositions, and arbitrary private randomness on other branches. If the left generic rank is bounded by a fixed $d\ge1$ and $|T|=\Omega(N)$, then
$C=t_L+t_R+b_L+b_R=\Omega_d(N^{1/(d+1)})$ even for a growing right width. At rank one the explicit tradeoff is $|T|\le1+b_R(1+t_R)$ and hence $b_R+t_R\ge 2\sqrt{|T|-1}-1$. Rank zero gives $|T|\le b_R$. This is an asymmetric tradeoff. If AIS padding is required, a small rank need not mean a small padded physical interface.

More generally one may choose a single point for each of several left or right names. Each chosen point is individually generic on its marginal, and each marked branch must contain the corresponding pair in its joint closure. With $a_L$ a uniform rank bound, the first estimate in (1) is replaced by
$$
 |T|\le \sum_X a_L(X)+\sum_Y a_R(Y){\dim Y+a_L\choose a_L},
$$
with the analogous transposed estimate. Distinct anchors on the same variety must be counted separately. Only actual marked branches are used.

## Why a rank drop is harmless after taking derivatives of one bank

For $Y$ choose a transcendence basis among its coordinates and differentiate its rational functions in these coordinates, extending the derivations across the finite separable extension. Write $J_jV$ for all rows of a generic row basis of $V$ and their iterated derivatives up to total order $j$ in those variables. The extended coordinate derivations commute (their commutator vanishes on the basis and hence everywhere). The span is unchanged by generic basis changes by the product rule. All entries are rational functions on $Y$, so the rank attains its generic value at every generic point, and the number of rows is at most $a_R\binom{\dim Y+j}j$. Using all ambient partials of the selected $a_R$ actual independent polynomial rows gives a containing bank with the looser parameter $t_R$.

Fix $i$. Suppress its subscript. Let $L=k(Z)$ and $K=k(X)\subset L$. In $L$ choose **any** rational decomposition $e_i=u+v$, $u$ in the left row space, $v$ in the right. Existence follows also by comparing minors at the original parametrization and in $L$. Put $C_0=\{f\in L:f\text{ is algebraic over }K\}$. The common constants of all $K$-derivations of $L$ are exactly $C_0$. Indeed they kill algebraic elements by separability, and a transcendental element can be included in a transcendence basis and differentiated to one. The derivations used here are a proof device.

Take the row $v$ and all its derivatives by these derivations, allowing arbitrary ordered compositions. The span through order $j$ is $W_j$. It lies in $\langle e_i,U(x)\rangle_L$, of dimension at most $a_L+1$, because derivatives fix $x$. If $v=0$ the result is immediate. Otherwise $\dim W_0=1$, and an equality $W_{j+1}=W_j$ implies stability under all the derivations by the product rule. Thus $W=W_{a_L}$ is stable. A reduced echelon basis of $W$ has all entries in $C_0$. Differentiating such a basis row leaves a vector in $W$ whose pivot coordinates are all zero.

Every element of $W$ is in the span of $J_{a_L}V(y)$ over $L$. To see this, each $K$-derivation of $L$ restricted to $k(Y)$ is an $L$-linear combination of the coordinate derivatives chosen above, determined by its values on the transcendence basis. Differentiate the contraction for $v$ repeatedly, including its coefficients. This costs at most one additional derivative of the local right bank each time.

Hence there is an identity $e_i=u_0+w$ with $u_0$ in the left bank and $w$ in $W$, now over $C_0$, since the echelon basis and the left bank are defined there and linear-system consistency descends. In particular $w$ is fixed over the generic left point, up to an algebraic extension. We explain specialization because the original coefficients in $L$ can have poles at the common pair.

Let $R\subset L$ be the algebra generated over $K$ by the right query coordinates. The common pair defines evaluation on $R$ since the left point is generic and all equations of $Z$ hold. Adjoin to $R$ the finite algebraic extension of $K$ containing the finitely many constants just used. This is an integral extension inside $L$. Lift evaluation to an algebraically closed overfield of the point by lying over (equivalently, localize at its kernel, take a prime above, and embed the resulting algebraic residue extension). At the generic right point all denominators in $J_{a_L}V$ are nonzero. The minors witnessing that adjoining $w$ does not increase the generic rank of $J_{a_L}V$ still vanish there after clearing these denominators. The unaugmented derivative bank keeps its rank by marginal genericity. The original stack need not. Therefore

$$
             e_i\in \operatorname{row}U(x_*)+\operatorname{row}J_{a_L}V(y_*).
$$

The auxiliary algebraic lifts can differ by target. The two physical proof banks in the displayed inclusion are fixed at the same points, and rank descends to the field of those points. Counting independent units proves the first estimate, and exchanging roles proves the rest. The argument also works with a smaller order whenever the span of the right contribution and all its fiber derivatives has smaller dimension. That refinement would require a separate certificate.

## A query class forcing this condition under every redesign

Let $x$ be uniform on $F^t$, and let $y=x+\Delta_i(r)$ where $r$ consists of fresh native samples, independent of $x$. Assume that the characteristic-zero image closure of the polynomial offset contains the origin for every marked target. Both actual whole marginals are uniform, including in small fields. The diagonal $(H,H)$ at indeterminate $H$ is in every corresponding closure. These samplers include a random unimodular direction pair
$$
          \Delta_i(s,w)=s v_i+(s w-1) v'_i
$$
with fixed integer directions. The pair of coefficients generates the unit ideal since $ws-(sw-1)=1$. In characteristic zero their image is dense in the plane, since for nonzero first coordinate the second is unrestricted. With independent directions the zero offset need never be sampled, even over the algebraic closure. The proof does not require two slots specifically, nor affine dependence on the native samples. Arbitrary deterministic polynomial postprocessing at either site can be absorbed into the banks, or applied to the two points for the image-version bound whenever marginal genericity holds.

There is a second application involving a reply condition. For literal $x,x+v_i$, suppose the generic row spaces at both roles are invariant under scaling their own addresses by a nonzero scalar (for example, homogeneous rows of possibly different degrees). On the generic edge substitute $x=H/z$ and rescale the row spaces to $H,H+zv_i$. This yields generic membership on the cone of dilates, so the same proof with common diagonal applies. One need not sample the zero dilation. This extension allows arbitrary new homogeneous banks, but arbitrary nonhomogeneous redesign on the fixed translates need not satisfy it. More generally it suffices that the **closure of the cone of scaled pairs** has the indicated common frame and the individual points are generic on the corresponding scaled marginals. A scaled pair is used only for algebra and leaves the query law intact.

The fixed-shift graphs for different $v_i$ themselves have no common pair. The bit samplers of the BPP-type construction use many point components. Neither case is forced into (1) by privacy alone. Nothing here improves the unconditional $\Omega(\log^2 N/\log\log N)$ migration in the full strict class.


## A calibration requiring more than first derivatives

Here is a strict example, using the classical two-point cubic computation on a pair of independent blocks. For every three-subset $I$ of $[m]$ use $v_I=(1_I,0)$ and $v'_I=(0,1_I)$ in the unimodular sampler. Let $f(z)=\sum_I X_I\prod_{j\in I}z_j$. Each site returns $f$ and all first derivatives on each of its two blocks. The four lengths are $2m,2m,2(m+1),2(m+1)$. Each marginal is uniform by the independent common mask. On a block with offset $c1_I$, put $p(T)=f(z+Tc1_I)$. Then $p'(0)+p'(1)-2(p(1)-p(0))=c^3X_I$. For $c=s$ and $c=sw-1$, the two cubes generate the unit ideal over the integers in the random variables. Expand $(sw-(sw-1))^5=1$ and group by which cube divides the term. Thus correctness holds even when a block offset vanishes. Generation and evaluation are polynomial in $\binom m3$. All finite fields use the same gates.

Distinct target planes intersect only at zero. The all-target common pair is necessarily on the diagonal, where the two Jacobians coincide. Even the two banks with all first derivatives at that point span at most $2\binom m2$ dimensions over characteristic zero. Indeed on a cubic, the value and first derivatives lie in the span of the second derivatives at the same point by Euler identities, and mixed second derivatives suffice by squarefreeness. For $m\ge9$ this bound is strictly smaller than $\binom m3$. At a generic diagonal point no unit belongs to those first jets, by simultaneous permutation of the $m$ coordinates. The second jets of the gradients give all units. A proof substituting the common point into the original stack or always using just first derivatives would fail here.

Run `python3 -B check.py` from this directory with SymPy 1.14 and compare [the log](exact.log). The separate two-record dot-product test uses $v_i,v'_i$ on the two copies of coordinate $i$ with decoder $w$ times the first difference minus the second, checking complete marginal laws and every unit on all seeds over three fields. The cubic check tests the four integer coefficients and exact ranks at one actual pair and the corresponding diagonal. The last computation illustrates why differentiation over a non-algebraically-closed function field can produce a stable basis over its relative algebraic closure. These computations calibrate the proof only.
