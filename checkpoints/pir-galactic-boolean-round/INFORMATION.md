# Turning an information imbalance into two-server PIR

**A sufficient condition.** It is enough to give the client *some* information about a random polynomial's value and to leak sufficiently little Shannon information to the two holders of the polynomial. The comparison is on the full transcript of each server separately, averaged over independent uniform polynomials and inputs. It can be favorable even for a perfectly distinguishing server channel on some pairs of inputs, including channels chosen adaptively using the database. The conclusion is for **every** fixed database and requested index, in total variation, counting both directions. This leaves an inner communication problem open. No improved unrestricted upper bound is claimed here.

## 1. What the inner protocol has to accomplish

Use a finite field $K$ of size $q\ge 2$ and let $\ell=\log_2 q$ and $M=q^m$. Let $\mathcal F$ be a $K$-linear space of polynomial functions $K^m\to K$ of total degree at most $d\ge1$. It contains constants and is invariant under invertible affine input changes. In fact one needs only a doubly transitive subgroup of such changes. Write $D=\dim_K\mathcal F$. The full space for $d<q$ has $D=\binom{m+d}d$.

Run a finite protocol with both servers holding $P$ uniform in $\mathcal F$ and the client holding $Y$ uniform in $K^m$, independently. No initialization of the client depending on $P$ is allowed. The inner interaction can have arbitrary rounds, private local coins and database-dependent failure sets. Let $V_A,V_B,U$ be the two local records and the client record, including their respective randomness. External public coins are recorded by everyone. Suppose the worst-case total number of bits is $C_0$ including framing. Measure
$$
  I_j=I(Y;V_j\mid P), \qquad J=I(P(Y);U\mid Y).
$$
By randomly interchanging roles, independently of the inputs and with the choice known to the parties, use $I=(I_A+I_B)/2$ on both sides. The choices can be part of the public table below. Without interchange one may use $I=\max I_j$. In particular $J$ does **not** condition on $P$. Define
$$
       \mu=\frac{I}{m\ell},\qquad \nu=\frac J\ell,\qquad
       \gamma=\nu-d\mu .
$$
Here is the criterion:
$$
                            mJ>dI.                         \tag{1}
$$
A high output success probability is unnecessary. For example, a recognized exact value with probability $p$ gives $\nu\ge p$, even for erasures correlated with the answer, by bounding posterior entropy on the erased part. An estimator with success $p>1/q$ gives $J\ge\ell-h_2(p)-(1-p)\log_2(q-1)$. A verified advantage $\beta$ for even a single balanced bit of the answer gives $J\ge 1-h_2(1/2-\beta)$.

**Rate statement.** For $0<\epsilon<1/4$, assume $\gamma>0$ and choose
$$
 T\ \ge\ C \frac{d\nu}{\gamma^2}\log_2(1/\epsilon),
 \qquad 1\le b\le\frac{\gamma T}{6d},\qquad T+b\le q.       \tag{2}
$$
Here $C$ is an absolute constant, for example $10^5$. There is an ordinary two-server evaluation protocol at any $b$ requested points of $K^m$. The error of the whole answer is at most $\epsilon$ at every polynomial and tuple. The distance between either server's full views for any two tuples at the same polynomial is at most $\epsilon$. The total is at most
$$
 T C_0+2s,\qquad
 s=O(\log_2(2+D\ell+bm\ell)+\log_2(1/\epsilon)).            \tag{3}
$$
A single header of $s$ bits to each server suffices. For a simultaneous inner scheme, the outer one can remain simultaneous. For other schemes the $T$ independent executions can proceed in parallel with their own histories. One can instead run them in order. All schedules and bits used in the inner execution must be accounted for.

For **ordinary binary PIR**, take $N\le D$ and $b=1$. There are $D$ points whose evaluations form a basis of the dual, since a function vanishing at all points is zero. Solve the interpolation system once per database with the $N$ bits prescribed at the first $N$ points and zeros elsewhere. In particular (2) with $\epsilon=N^{-c}$ costs only a polynomial overhead in $n=\lceil\log_2 N\rceil$ if $d,1/\gamma,\log D,m,\ell$ are polynomial in $n$ and the field is large enough. A family with $\log C_0=o((\log n)^2)$ under these conditions would meet the proposed change of order. Taking large $q$ can change the inner problem and its costs. This implication cannot simply be applied to a protocol for retrieving one Boolean coordinate of the coefficient array.

## 2. Sharing and scrambling

First allow independent public seeds of unrestricted finite length. Section 6 replaces the whole seed string by one charged header.

Use distinct positions $\beta_1,\ldots,\beta_b,\alpha_1,\ldots,\alpha_T$ in $K$. For prescribed targets $t_j$ choose a vector polynomial $y(s)$ uniformly among those of degree at most $r+b-1$ with $y(\beta_j)=t_j$. This has $M^r$ choices. At the other positions $y_i=y(\alpha_i)$ the client wants information about
$$
             w_i=P(y_i), \qquad k=d(r+b-1)+1\le T .
$$
These values come from a univariate polynomial of degree below $k$. Equality at the $\beta_j$ is imposed even if some targets coincide. At every position independently choose

* an affine scrambler $G_i$ uniform in the doubly transitive group,
* a multiplier $a_i$ uniform in $K^\times$ and a polynomial $Z_i$ uniform in $\mathcal F$,
* the role choice if used.

At that position both holders simulate the inner protocol on
$$
           P_i^*=a_i P\circ G_i^{-1}+Z_i,\qquad z_i=G_i y_i
$$
where only the client uses input $z_i$. The client knows $G_i,a_i,Z_i$. It need never know $P_i^*$. The servers know the entire public string, their database, and everything they locally observe. They use fresh inner coins and do not pass private state from one execution to another. The client also uses independent inner coins. Public inner coins, when present, are fresh.

For fixed outer $P$ and even **conditional on the whole sharing** the $P_i^*$ are independent uniform polynomials independent of the $G_i,a_i$. Thus the transformed inner experiments have exactly the independent law of Section 1. The joint observation with the public string still needs proof of privacy. Merely saying the inputs are randomized would miss the main issue here.

## 3. An elementary sum behind both estimates

Let $\mathcal L$ be a collection of $H^u$ words of length $T$ over an alphabet of size $H$. With respect to zero, suppose a uniform word has probability $H^{-j}$ of vanishing on any $j\le u$ specified positions, and only zero has $u$ or more zeros. For $0\le c_i\le1$ put $e_i=H(1-c_i)$. Then
$$
 \sum_{v\in\mathcal L,\ v\ne0}
       \prod_{i=1}^T (c_i+e_i[\,v_i=0\,]) \ \le\ H^u.       \tag{4}
$$
Expand by subsets. A subset of size $j<u$ contributes with multiplicity $H^{u-j}-1$ and a larger one contributes zero. Replacing both by $H^{u-j}$ gives $H^u\prod_i(c_i+e_i/H)=H^u$. All coefficients used for this comparison are nonnegative.

For sharing differences, factor off $\prod_j(s-\beta_j)$ and use interpolation with $H=M,u=r$. For differences of the scalar answer polynomials, use $H=q,u=k$. In particular we never assume that all transmitted positions are independent before applying the public transformations.

## 4. Full server views, including the public string

Fix either physical server. Write $W_{Q}(v|z)$ for its marginal view channel in the inner experiment at polynomial $Q$, and $R_Q(v)=M^{-1}\sum_z W_Q(v|z)$. If roles are randomized, fix the role when taking this average and include it as a separate seed component. Public inner coins may simply be part of $v$. This marginal integrates over **all** private interactive histories on the other side. At each fixed outer polynomial the reference law uses the real public string and, conditional on it, independent $R_{P_i^*}$. It is the same for all tuples. The server can derive its simulated database and any preprocessing from its outer data, coins and seeds.

For $\lambda(v,z,Q)=W_Q(v|z)/R_Q(v)$ use only positive reference atoms. Define the real-experiment information density $X=\log_2\lambda(V,Y,P)$ using a fresh inner polynomial, input and view with physical role as above. Then $\mathbb E X=I$ or the specified upper bound applies. Set
$$
    A=\Pr\left[\sum_{i=1}^T X_i>h\right],                    \tag{5}
$$
where these variables are independent copies. The following is a per-tuple bound on TV to the reference:
$$
    \Delta\ \le\ \tfrac12\left(A+\sqrt{2A+2^h M^{-r}}\right). \tag{6}
$$

To prove it, the likelihood ratio for one sharing is the product of the $\lambda_i$ at its transformed points. Average these products over the $M^r$ sharings, **first truncating each whole product to zero if it exceeds $2^h$**. The lost mass under the reference is exactly (5), by Section 2. In the second moment of the truncated mixture, identical sharings contribute at most $2^h M^{-r}$ by the first moment. For distinct sharings remove both truncations. In a single coordinate, the cross moment given $Q$ and two transformed inputs $z,z'$ is
$$
              \sum_v \frac{W_Q(v|z)W_Q(v|z')}{R_Q(v)} .
$$
Its average over independent uniform $z,z'$ is 1. Its average over equal inputs is in $[1,M]$ by Jensen and $\lambda\le M$. Because $Q=P_i^*$ is independent of the scrambling map in the public-seed average, double transitivity makes the averaged entry $c_i+e_i[\,y_i=y_i'\,]$ with exactly the parameters of (4). This works for arbitrary dependence of the channel on the simulated polynomial. Cross moments multiply across positions. Averaging (4) over the uniform difference proves that **all off-diagonal terms together are at most 1**, irrespective of the single-copy chi-square information. The truncated mixture has mean $1-A$, so its squared distance to 1 in $L^2$ is at most $2A+2^h M^{-r}$. Cauchy–Schwarz and the mass removed give (6).

If the mean equal-input Gram entry is at most $B$ at every position one can instead keep the entire product. This gives $\Delta\le\frac12\sqrt{B^T/M^r}$. For a deterministic inner leakage with at most $L$ values conditional on the polynomial one has $B\le L$. The same holds if the rest of the local observation is independent of the input given this leakage and the polynomial. Equation (6) is useful when the Gram diagonal is enormous due to rare revelations.

## 5. Decoding directly from posterior information

The client uses a lookup rule depending only on the inner scheme:
$$
        L(z,u,x)=q\,\Pr[P(z)=x\mid Y=z,U=u].
$$
Use the uniform prior of Section 1 (and the specified role if needed). The posterior includes no external seed-dependent prior correction. This rule can be computed by enumeration. For each polynomial $w$ of degree below $k$, assign score
$$
       S(w)=\prod_i
       L\big(z_i,U_i,a_i w(\alpha_i)+Z_i(z_i)\big).
$$
Consider the true $w_0(s)=P(y(s))$. Its log score has the law of a sum of independent copies of
$$
  X'=\log_2 L(Y,U,P(Y)),\qquad \mathbb E X'=J.
$$
This is true conditional on $P$ and the whole initial sharing, before sampling the public string. In particular the calculation uses neither an average over the actual outer databases nor an average over requested indices.

For a fixed difference $v=w-w_0$ use
$$
   a_i w(\alpha_i)+Z_i(z_i)=P_i^*(z_i)+a_i v(\alpha_i).
$$
The multiplier is independent of the transformed inner experiment. If the difference is nonzero at that site, the tested value is uniformly distributed over the other $q-1$ symbols conditional on that experiment. The expected score for the true symbol is in $[1,q]$ by the posterior collision formula. The $q$ scores sum to $q$ pointwise. Consequently the expected score factor for this $v$ has the form in (4) with $H=q$. Independence and (4) give
$$
                    \mathbb E\sum_{w\ne w_0} S(w)\le q^k .
$$
Choose the highest score with any fixed tie rule, and evaluate it at the $\beta_j$. For any real threshold $g$, the probability of even a word error is at most
$$
          \Pr\left[\sum_i X_i'<g\right]+q^k2^{-g}.           \tag{7}
$$
Indeed, when the correct score is at least $2^g$, failure forces the wrong-score sum to be at least that large. No assumption on the input dependence of the inner errors has been made. In particular no independent additive error model and no bounded-distance decoding radius were used.

## 6. Concentration, short public descriptions and actual costs

Here are details to make the slack and seed lengths explicit. In either information calculation write $Z=X/(m\ell)$ or $Z=X'/\ell$, with mean $p$. Then $Z\le1$ and $\mathbb E 2^{-Z}\le1$. The latter follows from the likelihood ratio identity on its positive support and Jensen, since each normalizer is at least one. With $a=\ln 2$ and $|\theta|\le a$, elementary Taylor bounds give for $z\le1$
$$
 e^{\theta z}-1-\theta z\ \le\
 \frac{4\theta^2}{a^2}(e^{-az}-1+az).
$$
For $0\le z\le1$ use an upper bound $\theta^2 z^2$ on the left and lower bound $a^2z^2/4$ inside the parentheses. For $z<0$ use the absolute power series. Hence $\mathbb E\exp(\theta(Z-p))\le\exp(6p\theta^2)$. At $\theta=\pm t/(12(p+t))$, each tail of the empirical mean at deviation $t>0$ has probability at most
$$
                         \exp[-T t^2/(24(p+t))].             \tag{8}
$$

Take $r=\lceil T(\mu+\gamma/(3d))\rceil$. Then $k\le T(\nu-2\gamma/3)+db+1\le T(\nu-\gamma/3)$ under (2). Apply (6) with $h=T m\ell(\mu+\gamma/(6d))$, and (7) with $g=T\ell(\nu-\gamma/6)$. Both tail terms are at most $\exp(-T\gamma^2/(1008d\nu))$ by (8), and both exponential remainders are at most $2^{-T\gamma/(6d)}$. These constants leave error and reference TV below $\epsilon/8$ in (2). A separate choice of the two target errors can be made directly using (5)–(8).

For each fixed $(P,t_1,\ldots,t_b)$ and **whole outer seed string**, take three numbers in $[0,1]$:

* the conditional error for the stated decoder,
* the two conditional distances of the real local views to their product references from Section 4.

Their population means satisfy the preceding bounds because the public seed itself is part of the view. Sample a list of $2^s$ independent strings, with repetitions allowed. By Hoeffding and a union bound, a single list simultaneously increases none of these means by more than $\zeta$ if
$$
               2^s\ge
       \frac{\ln(3q^D M^b)+1}{2\zeta^2}.                     \tag{9}
$$
Use $\zeta=\epsilon/8$. Fix that list independent of all data for all time. To execute the protocol sample a fresh uniform list index and **send it to both servers**. The distance to the new reference is the average of the conditional distances with this index included, even if a string occurs more than once. The triangle inequality compares arbitrary pairs of tuples at each fixed database. This proves (2)–(3). If the inner scheme is always correct and $k\le T$, ordinary interpolation gives zero error on every list. Repeated calls to the outer protocol need fresh list indices and randomness, with standard additive composition of statistical losses.

One can store at most $O(2^s T((D+m^2+1)\lceil\ell\rceil+1))$ bits of public tables by writing the polynomials and affine matrices explicitly, in addition to the inner protocol description. This quantity may dwarf the communication and the original database. With a rational finite inner protocol a list can be found by exhaustive search, testing the actual conditional bounds with slack. A finite computable description of the algebraic space and probabilities suffices when the inequalities have explicit slack. Client work includes forming all transformed inputs, evaluating $Z_i$ and, for the generic soft decoder, inspecting up to $q^k$ candidate polynomials and computing the posterior table. Server work includes constructing the $T$ transformed polynomials or reading their precomputed representations and running the inner algorithm. None of this storage or work is asserted efficient. No selected list, posterior or initial client information depends on the actual database.

For a fixed set of four traffic caps $(u_A,u_B,v_A,v_B)$ without swapping, the two uploads are at most $s+T u_A,s+T u_B$ and the downloads $T v_A,T v_B$. With swapping one sums the respective caps in their chosen orders. The total is unchanged. All logarithmic costs above describe actual bit strings via the integer header and actual inner binary lengths.

## 7. Why the polynomial pads matter, and a finite execution

For an arbitrary quadratic $P$ put $P_2$ equal to its homogeneous quadratic part. On input $z$, choose $x$ uniformly and let $v=z-x$. Send $x$ to A and $v$ to B. A returns $P(x),\nabla P(x)$. B returns $P_2(v)$. The identity
$$
             P(z)=P(x)+\nabla P(x)\cdot v+P_2(v)
$$
is exact in all characteristics. To test the adaptive part of the proof, have the client now report $P(z)$ to B. This deliberately wasteful step makes B's channel depend on the simulated polynomial and even lets B tell some inputs apart with certainty. Its independent $v$ and deterministic local answer add no information beyond this report given $P$. Thus $J=\ell$, $I_A=0$ and $I_B\le\ell$. Without swapping, (1) holds if $m>2$.

If the $Z_i$ are omitted, even random $G_i,a_i$ cannot help the reported values: B divides out $a_i$, interpolates $w_0$ and obtains the answer, giving TV one when values differ. With the polynomial pads, take $T=3,b=r=1,q=5,m=16$, $\zeta=2^{-16}$. Then $D=153,k=3$, so interpolate the reported inner values after unmasking. The equal-input Gram mean for B is at most $q$. By Section 4 and (9) with $s=40$, pairwise TV is at most $5^{-13/2}+2\zeta<0.000060$, and error is zero. Writing each field element in three bits gives uploads $(184,193)$ and downloads $(153,9)$, hence **539 bits**. This is solely an accounting and adaptivity test. It would be cheaper to delete the report or, at this size in the binary application, to send the database. The generic proof does not require a detectable wasteful report.

A different distinction is visible if a channel reveals its whole uniform $257$-ary input with probability $1/4$ and otherwise erases it. It has $\mu=1/4$, while $B=65>\sqrt{257}$, so a product second moment at sharing rate $1/2$ gives a growing bound. This explains the use of the whole-string truncation in (6). It does not assert that a single field of fixed size allows $T$ to grow without bound.

## 8. Checks and sources

Run `python3 -B information.py | diff -u information.log -`. The [script](information.py) uses exact rational enumeration for (4), (6) and (7), with two scalar-output examples and vector and scalar sharing differences. In the leakage test, over $K=\mathbb F_5$ with one variable, take $\mathcal F$ to be the affine polynomials and send B the indicator of a zero value. After transformation this flag is either constant or detects one exceptional sharing symbol, with the exceptional symbol uniform. Conditional distances are computed for every seed type before averaging. The distance to the reference for $T=4,r=2$ is $729088/9765625$. The two posterior experiments have length four and dimension two. The partition experiment reveals only the class in $\{\{0,1\},\{2\},\{3,4\}\}$, the additive channel gives the true value with probability $9/10$ and each wrong value with probability $1/40$. Ties are counted as failures. The script also checks 59,049 quadratic instances and the separate three-call cost example. These are checks of the estimates or building blocks, not a search for a short inner protocol.

The following distinctions affect this application.

* [Applebaum, ePrint 2026/3345](https://eprint.iacr.org/2026/3345), *Quadratic Statistical Randomized Encoding for All Functions*, Section 6.3, Lemma 6.4, uses the likelihood Gram identity for a mixture over sharings. Its finite Reed–Muller calculation concerns a structured leakage family. [Applebaum–Bitansky–Geier, ePrint 2026/1121](https://eprint.iacr.org/2026/1121), Section 5.3, Corollary 3, gives amplification for statistically input-hiding randomized functions applied to a private sharing. The premise there bounds statistical distance to an input-independent channel. Here inputs can be perfectly distinguished on individual calls. We symmetrize **both** the polynomial and the point, truncate only the sharing diagonal, and use the companion answer-polynomial sum for soft decoding. Copies read via OpenCryptology on 2026-12-13, SHA-256 `6cbb4042fbee0f9ad27ec6e44714e7b30d0f7bef1baecb83250eb32c6e6b7fef` and `acdfb152b9696462a7a4ca6e6c60e6364f72da8bdebb0b1e9d4ae44c17f30f56` respectively.
* [Sun–Wootters, arXiv:2610.12357v2](https://arxiv.org/abs/2610.12357v2) and [Nguyen, arXiv:2610.17711v1](https://arxiv.org/abs/2610.17711v1), in particular Nguyen's Theorems 1–3, study resilience to local leakage of the underlying shares. We control the channel being executed, can preprocess the polynomial and have public input scramblers included in the observed law. We prove no bound against leakage functions maliciously chosen after these scramblers are disclosed.
* [Lin–Kumar–Rosnes–Graell i Amat–Yaakobi, arXiv:2007.10174v3](https://arxiv.org/abs/2007.10174v3) analyzes several leakage metrics for weak PIR. Our inner problem concerns evaluation at field points. A weak PIR for the coefficients alone need not give information about a typical value of a random polynomial. [Bitansky–Couteau–Mazor, ePrint 2026/2101](https://eprint.iacr.org/2026/2101) uses client secret-key preprocessing and computational assumptions. Neither input is used here.

The argument above is self-contained. These references explain the starting observations and nearby problems. No priority claim is intended.
