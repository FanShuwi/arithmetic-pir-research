# Counting successful fibers together

This strengthens the error terms of [RATIONAL](RATIONAL.md) and [INSEPARABLE](INSEPARABLE.md). It works even when each chart is chosen after seeing the database. It uses affine varieties over an algebraic closure for the proof, without granting the protocol access to that closure.

## Joint degree bound

Fix a tape and a pair of charts. Let $f=(f_1,\ldots,f_b)$ be their combined list of rational functions on $X\in K^N$, $K=\mathbb F_q$, with numerator and denominator degrees at most $D\ge1$. Write $r=\operatorname{trdeg}_K K(f)$. Work on the open set on which all denominators are nonzero. A success at a point of $K^N$ requires $X_i=\psi(f(X))$ for an arbitrary function $\psi$ on the list values. This includes the effects of further processing on the given charts.

**Claim.** If $X_i$ is transcendental over $K(f)$, the fraction of all $q^N$ inputs giving success is at most
$$
       \frac{D^r+(2D)^r}{q}. \tag{F1}
$$
In rank zero one may simply use $1/q$. No characteristic restriction. If the span of the gradients of $f$ has dimension $r$ over $K(X)$ and excludes $e_i$, the bound can be taken as $(D^r+2rD)/q$.

We recall the geometric facts used below. All dimensions and degrees can be taken over $\bar K$. Algebraic independence is unchanged by this constant extension. The sum of the degrees of the irreducible components cut out by $r$ equations of degrees at most $d$ in affine space is at most $d^r$ for $d\ge1$. This follows by the hypersurface Bézout inequality, retaining components contained in the next equation at their old cost. Restricting to an open set and taking closure only discards components. A fixed affine slice gives the same degree bound. The closure of a coordinate projection of an irreducible variety has degree at most the original degree, and a proper projected closure is contained in a hypersurface of at most that degree. For the latter assertions see [Dvir–Kollár–Lovett, Section 3.2, Lemma 3.4](https://arxiv.org/pdf/1203.4532#page=5). One can also get the projection bound by slicing the image to finitely many generic points, then slicing its positive-dimensional preimages by enough general affine hyperplanes upstairs. We only need the closure bound, not openness of an image. For Bézout see also [Guo, Lemma 2.7](https://arxiv.org/pdf/2105.02908). We give the dimension arguments to specify where exceptional fibers enter.

Choose a sublist $f_1,\ldots,f_r$ forming a transcendence basis, and $N-r$ original variables $W$ including $X_i$ independent over $K(f)$. This is possible by starting with $X_i$ and extending. Denote the remaining $r$ variables by $Z$. The map $(Z,W)\mapsto(f_1,\ldots,f_r,W)$ is dominant and generically finite. Call a defined point bad if, holding its $W$ and its first $r$ outputs fixed, there is a positive-dimensional component of the resulting $Z$-fiber through the point. This describes **geometric**, not finite-set, dimension.

### Good successes

Write $f_j=P_j/Q_j$. The first $r$ outputs being in $K$ is exactly
$$
               P_j^q-P_j Q_j^{q-1}=0,\quad 1\le j\le r,
$$
on the open set. The sum of component degrees is at most $(qD)^r$. Each irreducible component there has constant first $r$ outputs, since their joint image is finite.

At a good point $x$, any such component through $x$ has dimension at most $N-r$. Indeed cutting it by the $N-r$ linear equations fixing $W$ leaves an isolated point there, and a hypersurface cuts dimension by at most one locally. Conversely a component through $x$ of the **full** fiber $f=f(x)$ has dimension at least $N-r$. For this last assertion apply [Noether normalization](https://stacks.math.columbia.edu/tag/00OY) to the $r$-dimensional affine closure of the image of $f$. Its finite projection to $r$ coordinates given by polynomials has finite fibers. Fixing those $r$ functions of $f$ imposes $r$ equations, and every irreducible component maps to one of finitely many outputs. This gives the dimension lower bound by the height theorem. Consequently a full-fiber component through $x$ equals a component of the displayed equations, by inclusion and equal dimension. It is important to count the full list here even if the other $b-r$ outputs are not rational functions of the first $r$.

For each such component of degree $d_0$, every success on it requires one **fixed** value of $X_i$. This leaves at most $q^{N-r-1}$ choices for the remaining entries of $W$. For each, its good points are isolated in that affine slice and hence number at most $d_0$ by Bézout. Summing gives at most
$$
                     (qD)^r q^{N-r-1}
$$
good successes. The count pays for all finite outputs and their multiplicities at the same time.

### Bad points

In the gradient case choose the $r$ independent gradients and an invertible generic minor in variables $Z$ avoiding $i$ as in [RATIONAL](RATIONAL.md). The same $W$ works since the nonzero Jacobian minor implies algebraic independence over $\bar K(W)$ (or use the formal inverse at a nonsingular point). The numerator of the minor after clearing squared row denominators has degree at most $2rD$. Outside its zero set the point is isolated in the relevant fiber. This proves the asserted gradient version.

For arbitrary characteristic no derivative is required. Take a second copy $Z'$ and form the incidence
$$
       f_j(Z',W)=f_j(Z,W),\quad 1\le j\le r ,
$$
where both copies are defined. After clearing denominators each equation has total degree at most $2D$ in $(X,Z')$. Each irreducible component dominating $X$ has dimension $N$ since the generic fiber is finite. Explicitly, $W,f_1,\ldots,f_r$ are independent on such a component, and each entry of $Z'$ satisfies a nontrivial univariate equation over their field pulled back from generic finiteness. Other components project into a proper closed subset after taking closure.

Use **one** additional general affine hyperplane in $Z'$ over $\bar K$. Choose it to cut each dominating component properly or miss it. Also require it to meet the defined $Z'$-fiber at each bad rational $x$. To check compatibility, for each of the finitely many bad inputs choose one positive-dimensional component of that fiber. A general linear form is nonconstant on all these components. Its image on each contains a nonempty open subset of the affine line by constructibility, hence misses only finitely many scalars. Choose its constant value avoiding all these exceptions and any constant values on dominating components. If there are no bad points, this step is unnecessary.

The resulting incidence has total component degree at most $(2D)^r$. Each component now projects into a proper subset of $X$ after closure. Multiplying the hypersurfaces containing those projections gives a nonzero polynomial in $X$ of degree at most $(2D)^r$ vanishing on all bad rational inputs. Coefficients in $\bar K$ are harmless when evaluating on the grid $K^N$. The root bound gives probability at most $(2D)^r/q$, proving (F1).

## Two PIR consequences

Use the same one-round assumptions, chart counts $L_s$, uncovered fractions $\omega_s$, pairwise marginal TVs $\zeta_s$ and error $\epsilon$ as in [RATIONAL](RATIONAL.md). The count on a chart ignores restrictions selecting it and thus upper-bounds successes on that chart. Trim the original tape distributions as there. Nothing is conditioned on a particular value of the database.

1. For $p>(\mathrm e D)^b$ the independent gradients have the full transcendence rank by the elementary degree argument in [RATIONAL](RATIONAL.md). In (R1) we can replace the numerator $2bD+(\mathrm e^2D^2)^b$ by $2bD+D^b$. Thus for $q=p=N^{\Theta(1)}$, fixed $b$, one list per side, error plus privacy and uncovered losses bounded away from one, subpolynomial native upload on even **one** side requires $D=\Omega_b(q^{1/b})$ with the constant also depending on the allowed losses. Indeed if $D\le c q^{1/b}$ for a sufficiently small fixed $c$, both the characteristic and retained-mass tests hold, giving a polynomial upload. For $L_s=N^{o(1)}$ one still rules out $D\le q^{1/b-\alpha}$ for every fixed $\alpha>0$.
2. For one measurement on one side in **any** characteristic, replace $B_q$ in [INSEPARABLE](INSEPARABLE.md) by $(D^b+(2D)^b)/q$ while keeping its Hasse-row parameter bound. For constant $b,D$ the discarded mass per chart pair is now $O_{b,D}(1/q)$. For example if $L_LL_R\le q^{1-\alpha}$ and $\max_s L_s\le N^{1-\alpha}$ for fixed $\alpha>0$, $q=N^{\Theta(1)}$, and the other losses sum to at most $1-c$ for fixed $c>0$, each upload is polynomial in $N$. With longer lists on both sides (F1) still proves algebraic recovery on many tapes. It does not turn mixed Hasse products into sums of separate local rows.

A small calibration in `fiber_check.py` checks the need to handle extra outputs on exceptional fibers and the degree exponent in the chart test. It supplies no asymptotic inference.

## What can go wrong at the degree boundary

The $D^r/q$ term cannot be dropped in a field-independent estimate for a **single successful edge**. Fix $b\ge2$, $K=\mathbb F_{p^b}$, and a basis $(c_j)$ over its prime field. Use independent coordinates $t=X_i,z_1,\ldots,z_b$ and output
$$
                      f_j=z_j^p-z_j+c_jt.
$$
All $b$ gradients together exclude $e_i$ because the minor in the $z$ columns is $-I$. In fact $t$ is transcendental over $K(f)$, as the displayed equations make every $z_j$ algebraic over $K(f,t)$. But the traces of the outputs give $\operatorname{Tr}(c_jt)$ for all $j$, determining $t$ on **every** input by nondegeneracy of the trace pairing. Here $D=p$, $r=b$ and $D^r/q=1$, with no positive-dimensional exceptional $Z$-fiber.

A multiplicative example over $\mathbb F_{211}$ takes $f_1=t x^{14}$ and $f_2=t y^{15}$. Again $t$ is transcendental over the measurements and outside the gradient span. On $xy\ne0$,
$f_1^{15}=t^{15}$ and $f_2^{14}=t^{14}$. Their ratio recovers nonzero $t$, and the zero case is immediate. The denominators of this **decoder** are unrestricted. This gives high average success with degree 16 on this one field. It provides no growing family of primes with prescribed divisors.

For the exceptional locus, take $f=(x,xy,y)$ and target $t$ independent of $x,y$. On $x=0$ the first two outputs do not even give a finite choice independent of field size for the last one. Paying for the bad set, or proving some other bound on it, matters. These are algebraic calibration examples and have no privacy guarantee on their own.
