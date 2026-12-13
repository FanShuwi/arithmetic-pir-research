# A common space of translations with no bad seed

## 1. The condition can be local to one reference word

The model is the two-replica bit model of [CUBES](CUBES.md) with a fixed charged schedule and total budgets $C=\sum_s(U_s+V_s)$. Here take correctness on every seed. Server tapes are independent private tapes. A common tape visible to both servers is also fine if it can be fixed preserving the two TV bounds, in particular with perfect privacy. The tapes, public data and computation can be large. Fix **one** reference word $Y$, say the zero word. The following certificate hypothesis is only needed there.

At server $s$, consider one **local** transcript through $Y$, including its incoming messages and the replies it gives. Choose canonically a server tape that can produce this transcript on $Y$. For deterministic servers the incoming messages already suffice. A certificate comprises a public list of at most $l_s$ Boolean polynomials $p_{sj}$ of algebraic degree at most $d$ in the $N$ word bits. It requires
$$
                      p_{sj}(W)=p_{sj}(Y) \qquad\text{for every }j .
$$
Whenever these hold, the server on $W$ with the selected tape and the recorded incoming stream would emit the same replies. A certificate need not recognize **all** such $W$. Its choice is fixed by the local transcript, without the partner's transcript or separate access to the target. In particular:

* Arbitrary nonlinear processing of an adaptive tree of measurements on the word qualifies if on the actual path its measurement values have the indicated polynomial descriptions. Fix all values on the path. There is no need to send them on the original links.
* A whole history could have short sufficient equations at $Y$ even if no convenient polynomial computes its actual replies. All computations in unreachable histories remain unrestricted.

Write $D=d(l_A+l_B)$, $t=\min(N,D+C+1)$, and take $d\ge1$. **There exists a simultaneous protocol**, still correct on every seed, with full-view TV at most the old bound at $Y$, whose four worst lengths in bits are
$$
 \boxed{
 \left(
 U_A+\delta_A V_A,\quad U_B+\delta_B V_B,\quad
 l_A\sum_{j=0}^{\min(t,d-1)}\binom tj,\quad
 l_B\sum_{j=0}^{\min(t,d-1)}\binom tj
 \right)}.                                                        \tag{1}
$$
Here $\delta_s=0$ for deterministic servers and $1$ for servers with private coins. The result does not need a hidden public coin or data-dependent setup. All searches can be done off line on the protocol or locally. The exhaustive decoder can take time exponential in $t$. With $\delta_s=0,d=1$, (1) contains the exact affine-on-history simulation with $l_s=V_s$. With $d=2$ only $t+1$ coefficients are sent per measurement, even with dense quadratic parts, large rank and no control on the radical. We did not assume a linear reconstruction in the new protocol.

## 2. Preserve the top difference of every joint certificate

In the squarefree binary polynomial representation consider a nonzero indicator $P$ of degree $r$. For $r>0$, its $r$th iterated Boolean difference $T_P$ is a nonzero alternating $r$-linear form, independent of the base point. Indeed the $r$th difference of a squarefree monomial of degree $r$ is the determinant of the direction coordinates on its support, and lower degrees give zero. Test a maximal monomial on its own standard coordinate directions to see nonvanishing. Alternation here means that repeated arguments give zero, including in characteristic two.

If $t<N$ choose $t$ independent uniform random vectors in $\mathbb F_2^N$ as columns of $H$, without conditioning on linear independence. For fixed $P$, the probability $T_P$ vanishes on their span is at most
$$
                        (2^r-1)2^{-t}.                            \tag{2}
$$
To see this, scan the columns, keeping a contraction by the next one whenever the result stays nonzero. From a nonzero alternating form of order $j$, the map inserting the next vector has kernel of codimension at least $j$: any tuple attaining a nonzero value is independent modulo that kernel, as seen by inserting a relation and the other $j-1$ arguments. Hence the chance of failure at this step is at most $2^{-j}$. The number of contractions needed is stochastically no slower to decrease than the remaining rank deficit when spanning $\mathbb F_2^r$ with fresh uniform vectors. One coupling uses the same uniform number at each trial, with success when the number exceeds the conditional failure probability. If the deficits agree, the contraction cannot fall behind. The rank deficit stays positive with probability at most $(2^r-1)2^{-t}$ by a union bound on nonzero annihilators. If the contractions finish, the restriction is nonzero. For $r=0$ no trial is necessary.

For a joint script reached on $Y$ take
$$
                P(W)=\prod_{s,j}(1+p_{sj}(W)+p_{sj}(Y)).
$$
This is nonzero at $Y$, and $r\le D$. The product works for every client tape giving this script. Only $2^C$ external transcript pairs are possible, even if there are far more tapes. By (2) the probability of losing any top difference is less than one. Fix one successful matrix $H$ **before** all inputs. When $t=N$ just use the identity. Then for every $X$ and every such pair of transcripts there is $y\in\mathbb F_2^t$ with
$$
                            P(X+Hy)=1.                            \tag{3}
$$
In fact the restricted function still has the same degree on every translate, or is the constant one. A separate direction space selected after seeing the partner would not suffice.

## 3. Real communication

Generate the real client queries by simulating the original protocol on the public $Y$ with its original coins. For each role send the recorded incoming script and, only for a role with private coins, its outgoing response bits. At $Y$ the selected canonical server tapes can be substituted jointly. Their compatibility follows from the product support and the fact that each reproduces its own local record. Arbitrarily correlated hidden coins would need a separate justification.

At the real word $X$, each server sends the coefficients of
$$
                           p_{sj}(X+Hy)
$$
as a polynomial in the parameter $y$, through degree $d-1$. Degree $d$ is already known to the client: its coefficients only involve the linear part $Hy$ of the substitution and the public polynomial, since using any component from $X$ would lower the degree. An apparent $d$th-degree term with a repeated variable reduces to lower degree by squarefreeness. These calculations do not require an input alphabet larger than a bit. They give exactly (1).

Now obtain any $y$ as in (3). With the client tape of the simulation and the two canonical server tapes, the original protocol on $W=X+Hy$ would have the identical transcript, by induction on the messages. Its output on $Y$ is $Y_i$, hence $W_i=Y_i$ by zero error on $W$. Return $Y_i+(Hy)_i$. **The equality was used on a different input $W$.** Neither local nominated history had to be feasible on $X$ itself. The client's choice of $y$ is made after both answers without sending another message. Each actual query is a projection of the old full view on the fixed $Y$, and the new response at a fixed $X$ is a deterministic function of the query. Thus full local TVs are bounded at each actual database, without conditioning the privacy law on the two simulated transcripts together.

### Two useful refinements

It suffices that the **pair** of local measurement lists allows the client, on its own tape, to specify a nonempty certified set on which $W_i$ is a known constant. For instance, each local list may consist of *arbitrary* Boolean functions. If specified XORs across the two lists have algebraic degree at most $d$, the client can still use (1), taking just the coefficients of degrees below $d$ of each unrestricted local function after substitution. The truncated parts add exactly. The combined degree-$d$ part is again independent of $X$. In this formulation allow at most $J$ distinct systems of equations with product degrees at most $D$. Replace $C$ in $t$ by $\lceil\log_2 J\rceil$. One may instead choose a canonical joint system per target and transcript, so $J\le N2^C$. The additional terms may depend on the target at the client but the **two lists** must remain local. The functions whose XORs are used must be public given their records. This refinement is a sufficient recovery condition, not a claim that every decodable pair has short XOR witnesses.

With binary measurements it is possible to use one common dense affine mask family also in [CUBES §2](CUBES.md). The independent random affine map there has relative variance at most $2^{-t}/p_F$ for identical-set sampling, by pairwise independence. For the joint error estimate one can bound the covariance and the second moment as there, giving an average excess error at most $2^{1+V-t}$ with unrefined transcripts and $V=V_A+V_B$. This is an existence result in the mean-error setting and does not on its own guarantee (3) for every word.

## 4. Where the representation breaks

To test descriptions of *the full set of successful parameters* in [CUBES](CUBES.md), let
$$
      r_0=\left\lceil\log_2 N+\log_2\log_2 N+4\right\rceil.
$$
For large $N$ there is a fixed single Boolean predicate $f$ such that **for every** binary $H$ of rank at least $r_0$, all $2^N$ words have different tables
$$
                            y\longmapsto f(X+Hy).
$$
Indeed use independent fair function values. For a fixed $r_0$-dimensional subspace and two distinct translates indexed by $X,X'$, equality with the same parameterization costs probability $2^{-2^{r_0}}$ if the affine spaces are disjoint, and $2^{-2^{r_0-1}}$ otherwise. In the second case the nonzero difference pairs points within the space. Union over at most $2^{Nr_0+2N}$ choices. Larger direction spaces contain one of dimension $r_0$. The same argument works after adding a common affine offset.

Consequently, sending enough to restore even this one translated local predicate pointwise can require $N$ bits for each such direction space, or nearly $N$ under average-case success on uniform words. This counterexample is about **full local descriptions**, not all PIR or all certificates. An arbitrary extra bit of a protocol could simply be useless. One should test whether the two nodes can instead send just enough to recover the needed conditional sign or exhibit *some* certified set.

### Finite and formal checks

There is also a deterministic way to finish the contraction proof. Give a form with $j$ arguments left the weight $2^j-1$. When $j>0$ the failure probability is at most $2^{-j}$, so its mean remaining weight after one vector is at most half its current weight. A vector halving the **sum** exists at each step, with no independence across the forms. This yields a common list whenever the initial sum is below $2^t$. [Flats.lean](Flats.lean) proves the finite averaging, integer rounding and iteration from the one-step count, for arbitrary finite families. See the [axiom log](flats-lean.log). The alternating-form argument establishing that count, and the protocol use of the list, are paper proofs.

[The exact check](certify_check.py) tests (2) for all 255 nonzero three-bit predicates against all 512 three-column maps. It then builds an eight-bit interactive protocol. For low bits numbered from zero let $c=X_0X_2$, $d=X_4X_6$, $Q=X_0X_1+X_2X_3+X_4X_5+X_6X_7$ and $q_a=a\cdot X+Q$. A gets uniform $a$ and sends $c$. B gets $a+e_i$ and $t=u+c$ for a fresh bit $u$, and sends $d,q_{a+e_i}+td$. A receives $r=v+d$ for a fresh bit $v$ and sends $q_a+rc$. Check both marginal laws and every recovered bit. On the zero reference path the four required tests are $c=d=q_a=q_{a+e_i}=0$. With the five binary direction masks $3,12,48,85,149$, all 2,048 scripts up to the two pads hit a valid point on **every** translate. With $15,51,85,150$, exactly 1,472 scripts fail on some translate. The script reconstructs every restricted polynomial from the sent constant and first-degree terms and known quadratic terms. These computations test the mechanism, not the tightness of (1). In fact here the initial $2+1$ contacts cost $9,9,2,2$ bits, while this particular five-parameter implementation costs $9,9,12,12$. See [the log](certify.log).
