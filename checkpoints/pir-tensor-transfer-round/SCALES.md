# A common letter at all probability ratios

The [concurrent channel proof](../pir-galactic-boolean-round/CHANNEL.md) and [our real transport bound](TRANSPORT.md) both arrive at a score that involves *different* posterior laws at different sites. This note improves the transfer from there. Selecting one offset in [COLLIDE](../pir-galactic-boolean-round/COLLIDE.md) costs a logarithm even for two roles. We can instead draw a threshold continuously, use a separate phase to remove all collisions, and combine all ratios in **one** sign per site, including for more than two roles. There is no guess of the relevant offset.

## 1. Interface

There are $k\ge2$ roles, $M_j$ sites per role, letter alphabets of cardinalities $r_j$, exponents $\theta_j=1/p_j>0$ with $\sum_j\theta_j=1$, and $P=\max p_j$. We use the notation for $W_i,\rho_{ja}$ from [TRANSPORT](TRANSPORT.md), with $i$ the desired sign in a uniform word $x$ of length $N$. All we require about these nonnegative arrays is
$$
 \sum_a\rho_{ja}=1,\qquad \sum_{\mathbf a} W_i(\mathbf a)\le1,\qquad
 \sum_a W_{ij}(a)\left(\frac{W_{ij}(a)}{\rho_{ja}}\right)^{1/(p_j-1)}\le1, \tag{1}
$$
where $W_{ij}$ denotes the $j$-th marginal. A zero $\rho$ requires zero marginal. The last bound follows from the individual positive operator bounds by duality as in [WEIGHTS §2](WEIGHTS.md).

At each word $x$ and site $ja$ there is a probability distribution $Q_{ja,x}$ on a common finite set of witnesses. On witness $y$ the site has a letter $z_{ja}(x,y)$ and a sign $s_{ja}(x,y)$. For every tuple and target the user has a table $f_{i\mathbf a}(\mathbf z)$ in $[-1,1]$ on the product of the letters. Abbreviate $q_j=Q_{j a_j,x}(y)$, $V=\prod q_j^{\theta_j}$ and $Z=x_i f_{i\mathbf a}((z_{j a_j})_j)\prod s_{j a_j}$. Suppose
$$
               \mathbb E_{i,x}\sum_{\mathbf a} W_i(\mathbf a)
                         \sum_y V Z\ge h>0.                         \tag{2}
$$
No restrictions on the dependence of $q,z,s$ on $x$. Only $x$ and the local site, not the target or its other sites, are available at a server. Each $y$ inside a summand of (2) is used at **every** role for that summand. The terms can have either sign.

**Theorem.** With one of the $M_j$ names uploaded to each server and one sign and one letter downloaded from each, a simultaneous protocol with exactly private whole single-server views can attain mean signed correlation
$$
                 b\ \ge\ c_{k,P}\,h^{P}.                           \tag{3}
$$
The user uses a fixed number of fair bits, and no real coordinates or word-dependent user advice. This is an existence result with potentially enormous public tables.

For two roles and $p_1=p_2=2$ this yields $\Omega(h^2)$ in place of $\Omega(h^2/\log(2/h))$. With [CHANNEL (14)](../pir-galactic-boolean-round/CHANNEL.md) this is $\Omega(g^2/\log^2(2/g))$ from a regular-form norm lower bound $g$, when the entropy condition there holds. With $n=\lceil\log_2 N\rceil,\ u=\min_j\lceil\log_2 M_j\rceil,\ v_j=1+\lceil\log_2 r_j\rceil$, the simultaneous perfect, zero-error costs from [SIMULTANEOUS](SIMULTANEOUS.md) are
$$
          \left(O(n(u+n)), O(n(u+n)), O(n(v_1+1)), O(n(v_2+1))\right)
             \cdot O\!\left(\frac{\log^4(2/g)}{g^4}\right) .        \tag{4}
$$
The other name count need not be small. One can use [TRANSPORT (9)](TRANSPORT.md) alone at the weaker $h=g^2/256$ if desired. Nothing in this estimate proves the existence of forms beating the known PIR bound.

## 2. Spend imbalance only once

At each positive tuple and witness define
$$
 \sigma=1/(P-1),\quad
 D=\max\left(1,\max_j W_{ij}(a_j)/\rho_{j a_j}\right),\quad
 m=\min_j q_j,\qquad R=V/m .
$$
Ignore zero-product witnesses. The user knows $D$ but need not know $m,R$. By (1), $\sum_{\mathbf a}W_i D^\sigma\le k+1$. Since the weight of a minimizing role is at least $1/P$,
$$
               V R^\sigma\le\max_j q_j,\qquad
               \sum_y V R^\sigma\le k .
$$
Consequently for $K=(2k(k+1)/h)^{P-1}$,
$$
            \mathbb E_{i,x}\sum_{\mathbf a} W_i
                      \sum_{y:DR>K}V\le h/2.                      \tag{5}
$$
The active query weights will be $W_i/D$ with each marginal at most its $\rho$. The rest is the problem of realizing the scaling $DV/K$ **locally** when $DR\le K$. It is bounded by $m$ on these witnesses.

## 3. A simultaneous collision correction

Fix $x$. Use the space of points $(y,t)$, $0<t\le1$, with counting measure on $y$ and Lebesgue measure on $t$. Site $ja$ accepts the set $A_{ja}=\{(y,t):t\le Q_{ja,x}(y)\}$ of mass one. Draw a common Poisson process of intensity one on this space. A site selects its point if it sees exactly one accepted point, and otherwise outputs a dummy letter and an independent fair fallback sign. At a selected point use $z_{ja}(x,y),s_{ja}(x,y)$, multiplying the sign by the role's trial sign. Just as in [WEIGHTS §5](WEIGHTS.md), each point has a fresh uniform list of $k$ trial signs with product one. Only selections of the *same* point across all roles contribute in expectation.

For any tuple let $U$ be the measure of the union of its sets. The probability density of a common unique selection is
$$
                       e^{-U}1[0<t\le m]\,dt                       \tag{6}
$$
on witness $y$, by independence of disjoint Poisson counts. Merely lower bounding $e^{-U}$ is unsafe for signed tests. We now produce the sign correction $e^{U-2k}$, at once for all tuples, using only local values.

Let $\omega$ run over the $(2k+2)$-th roots of unity. Draw a phase with law
$$
 \Pr[\omega]=\frac{|1/2+\omega+\cdots+\omega^k+\omega^{k+1}/2|^2}
                     {(2k+2)(k+1/2)} .
$$
By Fourier orthogonality this is a probability. For each $1\le d\le k$ its $d$-th moment is $(k+1-d)/(k+1/2)$, since the coefficients at shift $d$ have $k-d$ full products and two half-products and there is no alias. In particular
$$
                    (2k+1)(\mathbb E\omega^d-1)=1-2d.              \tag{7}
$$
Draw an independent common process of intensity $2k+1$ with an independent such phase at every point. At each site multiply all phases on its accepted set. For a tuple a point in exactly $d$ accepted sets contributes $\omega^d$. By the Poisson generating function (or directly summing its power series) the expectation of the product of these local complex multipliers is
$$
       \exp\int\big(1[d>0]-2d\big)=\exp(U-2k).                     \tag{8}
$$
The number $d$ is used only to calculate the expectation. Each site uses just its own set. The same two processes work for all choices of target and all tuples for this $x$. The resulting multiplier of (6) is exactly $e^{-2k}$, independent of the number and relative sizes of overlaps.

## 4. A frequency that aligns all scales

Take a real frequency $\xi$ with characteristic function $\varphi(v)=(1-|v|)_+$. For example its probability density is $(1-\cos \xi)/(\pi \xi^2)$, by Fourier inversion of the convolution of two centered unit intervals. Crucially this one frequency is chosen **once for the entire table**, across words as well as sites, and is independent of §3. Its choice is known at design time to the user. Servers never disclose any $\log q_j$.

At the selected point multiply each site's phase by
$$
           \exp\!\left(\mathrm i\xi\theta_j(\ln t-\ln q_j)\right)
$$
and multiply the **client score** by the phase $\exp(\mathrm i\xi(1+\ln(K/D)))$. This is legal because the site sees $t,q_j$ locally and the client sees $D$ in the public tuple. If all select the same point the product averaged over the common frequency is precisely
$$
                  \varphi\!\left(1+\ln\frac{Kt}{D V}\right).        \tag{9}
$$
Distinct selections still have zero mean by trial signs. With $t_0=DV/K$, the integral of (9) over $(0,m]$ lies in $[0,\eta t_0]$ where
$$
          \eta=\int_{-2}^0 e^s(1-|1+s|)\,ds=(1-e^{-1})^2 .
$$
It equals $\eta t_0$ whenever $DR\le K$ since then $m\ge t_0$. Thus (9) gives a nonnegative cutoff with exact value on the needed range. A zero $q_j$ is never selected at a common point.

To convert complex factors to real scores, choose uniformly one of the $2^k$ even-cardinality subsets of the **$k+1$ factors**, including the client, once for the entire table. Take imaginary parts there, real parts elsewhere. Put the sign $(-1)^{|S|/2}$ at the client. Averaging produces $2^{-k}$ times the real part of the complex product. For each site use one randomized sign with the resulting local factor in $[-1,1]$ as its mean, times the existing signs. The rounding coins are independent by role and site. Fallback signs stay independent. The client uses the resulting real factor times its original letter table. In particular there is no extra transmitted offset, phase, trial index or precision parameter.

Now use active masses $W_i/D$, and score zero on the deficits. In expectation over the design the signed mean score on the active masses is at least
$$
       2^{-k}e^{-2k}\frac{\eta}{K}\,(h-h/2)=: b_0.                 \tag{10}
$$
Indeed the terms with $DR\le K$ keep their prescribed relative weights, and the possible alteration of the others is at most their absolute mass in (5), **once**. The frequency and the choice of components are common to all words. All other randomness can be fixed separately per word and site after the common choices, respecting the stated joint sampling. Some deterministic finite local tables attain at least $b_0$. For each tuple and every letter tuple replace the user multiplier by the better of the two signs times the product of reported signs, which cannot hurt the mean. This removes even the user-side precision requirement. The probabilistic design may have used continuous variables, but the final tables are finite.

Finally halve the active masses, round down on a common power-of-two grid of size $T\ge\max(2\max M_j,4\prod M_j/b_0)$, and choose role totals at least $\lceil T\rho_{ja}/2\rceil$ summing to $T$. Complete the marginal deficits by pairing lists and predict fairly on added slots. This retains $b_0/4$ and proves (3). The site's entire query law is fixed across targets. The role sees only its name and its own deterministic response together with its word. The weak protocol has mean bit error at most $(1-b_0/4)/2$, **not** a zero-error guarantee. The conversion to (4) removes all error and preserves simultaneous requests. All local and user tables can be found by exhaustive search with a strictly weakened positive rational promise. No bound polynomial in $N$ is intended.
