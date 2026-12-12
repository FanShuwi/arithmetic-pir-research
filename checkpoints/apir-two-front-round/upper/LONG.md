# An additive-length correction for long words

Here is an alternative to both early odd-prime cases of [LOCAL.md](LOCAL.md). It uses no scalar moment of positive test degree and works also when the word length is much greater than the characteristic. It is slower by a logarithmic factor in the local support reduction. It suffices for the **same promised-extension bound** in [PACKED.md](PACKED.md). The point of the proof is to control the cost of a word passed to the next step.

Let $H\ge1$ be the number of occurrences in the current word and $d\ge0$. With
$$
 h=\lceil\log_2(H+1)\rceil,\quad R=5h(d+1),\quad s=R+3d ,
$$
on any $s$ active blocks we can remove at least $d+1$ of them, with new hidden length at most $H+2d$. Use the usual prime-valued Walsh masks in any odd characteristic. A sharper sufficient condition in terms of a finite signed-word system is given below.

## Interpolation on a Boolean cube

Let $v$ be a point of a Boolean cube and $\sigma_1,\ldots,\sigma_H$ slots containing affine functions of the cube coordinates over a field. Allow also arbitrary extra vector coordinates in a slot which are ignored when evaluating $\sigma_i(v)$. Call the slot detecting at $v$ when $\sigma_i(v)\ne0$. Consider $g(v;\sigma)$ of point degree at most $d$ and linear separately in the entire vector of each slot. The following is a Boolean-domain variant of the detector argument of [Ragavan, Section 6](https://hexagonmath.org/2612.01006v2), with extra coordinates reserved to avoid using non-Boolean lifts.

**Claim.** If $g$ vanishes at all evaluations with at most $d$ detecting slots, it vanishes for every $v$ on every slot tuple whose affine parts all ignore a common set of $R$ fresh coordinates. Nothing is assumed about how many other coordinates these slots use.

To prove the claim, one may extend scalars to an infinite field. Indeed for each fixed Boolean point and set of exceptional slots, the evaluation tuples to test are products of linear spaces defined over the original field. Multilinearity extends vanishing by checking bases.

Use induction on $d$, including the case of any smaller positive number of slots. With no slots there is nothing to show. Set aside $h$ coordinates in the first reserve of $5h$. Given an evaluation at $x$, on those $h$ coordinates choose an affine function $L$ taking $2^h$ distinct **nonzero** values on the cube, using an infinite coefficient field. Replace the scalar affine parts by
$$
                   \sigma_i-\lambda \sigma_i(x)L .                   \tag{1}
$$
Leave any extra coordinates unchanged. For every one of these $2^h$ values there is a point $y$ differing only on those $h$ positions, at which the modified slots all vanish when $\lambda=1/L(y)$. At $d=0$, independence of the point gives vanishing at $x$ with these modifications. We now show the same at positive $d$. Interpolation of a polynomial of degree at most $H$ in $\lambda$, at more than $H$ distinct roots, then gives vanishing at $0$, as desired.

For fixed modified slots it suffices to show the difference between $x,y$ is zero. In the rest of the first reserve there are $4h$ unused coordinates. They have zero coefficients in all current forms, and the endpoints agree on them. A **direction detector** now means a slot having distinct values at the two endpoints.

* Suppose the difference has at most one direction detector. Freeze it if it exists, and freeze the first $5h$ point coordinates in turn to the two patterns of the endpoints. Subtraction has degree at most $d-1$ in all remaining point coordinates because any surviving monomial must have used at least one frozen coordinate. For every remaining slot require that the two affine restrictions have the same values as functions of the other coordinates. The slot space subject to this one linear condition maps onto the full space of affine forms in the other coordinates by common restriction. Use a linear section independent of the frozen coordinates, keeping its kernel as extra coordinates. Thus we have exactly the same type of multilinear problem. When at most $d-1$ of those slots detect at a point, both lifts have at most $d$ detections, as required. The remaining $5hd$ fresh coordinates were never used. The induction hypothesis kills the difference.
* For $U\ge2$ direction detectors, let $k=\lceil U/3\rceil$. Take one unused bit and toggle it at the first endpoint $x'$ to obtain $z$. Choose an affine $\mu$ on that bit with values $0,0,1$ at the two old endpoints $x',y'$ and at $z$, respectively. Perturb each detector independently to $\sigma_i+\xi_i(\sigma_i(y')-\sigma_i(x'))\mu$ on its affine part, with $\xi_i$ Boolean. The coefficient of any monomial of degree at least $k$ in this difference replaces at least $k$ slots by multiples of $\mu$ with extra coordinates zero, leaving at most $U-k$ detectors. For Boolean values of weight $k$ through $2k-1$, split the difference at $z$. The two resulting direction detector counts are precisely the weight and $U$ minus the weight. Each count, and also $U-k$, is at most $3U/4$ for all $U\ge2$. Recurse on the smaller counts. Once the high coefficients vanish, the polynomial in $\xi$ has degree below $k$, so the indicated band of zero values implies vanishing at zero. In detail, use a $k$-dimensional upward subcube from any point of weight $k-1$, then descend one weight at a time. An alternating sum is zero below degree $k$ and $2k-1\le U$.

The recursion uses at most $4h$ toggles along a path since $H(3/4)^{4h}<1$. High coefficients also consume the toggled bit. No calculation assumed that the difference stays on a one-coordinate line. Each decrease of point degree discards the whole first reserve, including any bits on which the chord became long. This proves the claim.

## Extracting signed words

Change from Boolean coordinates to signs $v_j\in\{1,-1\}$ in odd characteristic. Consider the functional averaging $g(v;1,\ldots,1)$ over the $R$-cube, using constant slots. The claim says it lies in the span of evaluations with at most $d$ detecting slots, by finite-dimensional duality. No auxiliary coordinates are needed in this application. At any such $v$ expand each slot in the basis consisting of the constant 1 and $1-v_j Z_j$ for $1\le j\le R$, where $Z$ denotes a formal point. The latter forms vanish at $v$. In this expansion the constant can occur only in an originally detecting slot. Average the representation over independent flips of the $R$ sign coordinates, acting simultaneously on the point and the slots. This fixes the original functional. The resulting representation is a signed mass on words $w$ of length $H$ with at most $d$ blanks and nonblank letters in $[R]$. Each uses a uniform point $v$, with slot 1 for a blank and slot $1-v_j Z_j$ for letter $j$.

A concrete equivalent system for this representation, also usable at smaller $R$, is
$$
 \begin{split}
 &\sum_w a_w=1,\\
 &\sum_{w:\ w|_I=f}a_w=0
       \quad(\emptyset\ne I\subseteq[H],\ f:I\to[R],\
       |\{j:|f^{-1}(j)|\text{ is odd}\}|\le d).
 \end{split}                                                       \tag{2}
$$
Test the nonconstant coefficient in each specified slot and the constant coefficient elsewhere, multiplying by the character of the odd-multiplicity set. The sign average yields exactly the claimed equation, up to a unit sign. All other characters of degree at most $d$ give zero automatically in this test. The empty specification gives normalization. These tests span the evaluation problem. In particular (2) is solvable over every odd prime at the stated size. We do not require one rational solution with denominator coprime to all those primes.

## From (2) to the actual pass

Each nonblank occurrence $i$ with letter $j$ uses
$$
        v_j y_{W_j,\gamma_i}=x_{\gamma_i}+v_j\beta_{W_j,\gamma_i}.
$$
Use $3d$ additional disjoint active signs to compute the product of the at most $d$ blank occurrences by the [slot lemma](SLOTS.md), with protection through order $d$, allowing unused slots. The empty product uses 1. Multiply this by the nonblank factors and sum with the weights $a_w$.

On the true bits the blank errors use more than $d$ additional signs. With their constant term, a nonempty selection $I$ of nonblank errors has sign product equal to the character of its odd-multiplicity set. At any fixed assignment $f$ the other factors are the product of all unperturbed center bits and the selected raw masks. They are independent of the word extension, even when occurrences coincide. Hence (2) kills every such term of Walsh weight at most $d$. Normalization gives the desired product. The full-word degree after expanding is at most $H+2d$ since a word with $k$ blanks uses a slot polynomial on $k+2d$ slots. Nothing in this argument identifies a true bit with a formal variable. A monomial is expanded on the right by substituting the formal old bits and the raw mask bit expressions, then extracting characters, keeping only nonempty error weights above $d$. Multiplication by the parent character removes at least $d+1$ blocks in every retained term. The left reads only its translated masks and signs. All masks can be reused across parents. System (2) takes at most $(R+1)^H$ rows and columns. The slot lemma uses at most $(d+1)^{3d}$ columns up to the single blank convention.

### A second proof of the promised logical schedule for odd primes

Take $L,\ell$ as in [PACKED.md](PACKED.md), $c=2$ for **all** odd primes, $H\le L^{13}$. While $t\ge 2048\ell$, take $d=\lfloor t/(512\ell)\rfloor$. Since $h\le 14\ell$ when $L\ge2$, $R+3d\le t$. Each pass drops at least $t/(512\ell)$ and adds at most $2d$ letters. Use $2048\ell$ passes per early width, with the same number of early widths as before. This proves the previous factor-four contraction to the inactive threshold. The sum of starting counts over widths is $O(L^2+\ell^2)$. Within one width consecutive active drops have telescoping sum, so the total added hidden length is $O(L^2+\ell^2)$. This verifies the cap. Use the unchanged late degree-zero rule at $t\ge T_0$, with the number of passes prescribed in [PACKED.md](PACKED.md). The same role answers, the same joint privacy proof, $O(n\ell/L^2)+n^{o(1)}$ log logical bit length and the same $\log C=O(a\log(2P))$ follow. All local elimination and enumeration sizes are bounded by $2^{n^{o(1)}}$ as there. Thus one need not select the odd-characteristic correction by comparing $p$ with a scalar degree. Characteristic two can still use the binary construction.

The lost factor $h$ is significant without the extension promise. A constant-proportion drop for all long words would require a further argument. For example $t,H$ both of order $n/a^2$ give only order $t/a$ guaranteed drop in this lemma. We have not proved a general all-field improvement by this method.

### Why charging two discarded coordinates at a time was not justified

An attempted improvement keeps the endpoints one-hot and uses a suffix pulse at each new pivot. The difficult branch is the **high coefficient**, which changes slots without moving either endpoint. Take endpoints $e_0,e_1$, pivot $e_2$, sixteen copies of the first-coordinate form and pulse $Z_2+Z_3$. In a degree-six coefficient six slots change into signed copies of the pulse. Ten detectors remain from $e_0$ to $e_1$, but six previously invisible ones now detect the move from $e_1$ to $e_3$. The two new counts along the path through $e_3$ are 16 and 6. These do not subdivide the original 10. The assumption that all previously inserted pulses vanish on the next movement is false. This invalidates that shortcut, with no impossibility claim for other pivots. The proof above explicitly spends the full reserve.

The [word solver](words.py) and [tensor check](slots.py) give small independent calibrations, including width below the proved sufficient bound. They do not establish the asymptotic interpolation lemma.
