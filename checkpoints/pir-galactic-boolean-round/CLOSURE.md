# What a leaky inner evaluation must hide from its own decoder

The criterion in [INFORMATION](INFORMATION.md) allows each side to learn roughly a $1/d$ fraction of a random input. Can this save most of the **upload** by encoding an additive mask unusually sparsely, or by reading just a small part of each answer? This note rules out several such attempts. For small selected answers and subpolynomial upload in the coefficient dimension, almost **one whole input** has to be accounted for across the two local names and the client's local reading choices, per normalized unit of value information. The factor one is sharp. For growing degree the obstruction for short answers can persist until the number of uploaded bits is nearly linear in the coefficient dimension.

This is an inner-problem result. It uses a simultaneous query graph independent of the random polynomial. The inner axes include field inputs other than Boolean points, and the result gives **no general PIR lower bound**.

## 1. Local states and information

Let $Y$ be uniform in $K^m$ and $P$ uniform in the space of polynomials of degree at most $d$ over $K=\mathbb F_q$, independently, $2\le d<q$. Set $D=\binom{m+d}d$, $\ell=\log_2 q$, $M=q^m$. A client experiment $e$ is sampled independently of $P$, includes $Y$, and specifies two states $a,b$. Write $p_a,p_b$ for their respective marginals and $S_A,S_B$ for the numbers of states. Each state has a fixed arbitrary function of $P$ returning a letter in an alphabet of size at most $L_A,L_B$, respectively. Denote the two returned letters by $A,B$. Define
$$
   \nu=\frac{I(P(Y);A,B\mid e)}{\ell},
   \qquad I_* = I(Y;a)+I(Y;b), \qquad H=S_A L_A+S_B L_B .
$$
The client may postprocess these letters jointly and arbitrarily. Independent server coins can be fixed, or revealed to the analyst, conditioning on them and averaging. They are independent of $e,P$. Public randomness independent of $Y$ can be conditioned on throughout, with uniform caps and averaged conditional leakages.

A state can be the actual local query. It can also be the query **plus a private choice of a function of that reply**, made before receiving any answers. In the latter interpretation the chosen letter is the function's value, not necessarily the reply. The choice is not billed as real traffic, but its information and the number of possible states enter the bound. A server can return an exponentially large menu for purposes of this lower bound. It still has to be paid for in a real scheme. The inner information criterion can then use only the value information extracted from the selected letters. An analysis using the raw replies instead must pay their alphabets here.

For $s,h\ge1$ define
$$
    V_h(y)=(y^\alpha:|\alpha|\le h),\qquad
    F(s,h,k)=\max_{\dim W\le k}|\{y\in K^s:V_h(y)\in W\}|.
$$
In this note $h<q$. Use $F=q^s$ for $k\ge\binom{s+h}h$.

**Two bounds.** For each integer $k\ge1$, real $\tau>\log_2\mathrm e$ and $1\le p<m$,
$$
 \begin{split}
 \nu &\le \frac{I_*}{\tau-\log_2\mathrm e}
       +\frac q2\sqrt{L_A L_B}\, H^{1/(2k)}\,R,                       \tag{1}\\
 R&=\min\left\{
     2\sqrt{2^\tau F(m,\lfloor d/2\rfloor,2k)/M},\
     2^\tau\left(q^{-p}+\frac{F(m-p,d-1,2k)}{q^{m-p}}\right)
                         \right\}.
 \end{split}
$$
One can always substitute the actual probability of the union of the two upper information-density tails at $\tau$ for the first summand. The first option in $R$ also works for $m=1$.

The first option allows $\tau$ close to $m\ell$. The second uses degree **$d-1$** and gives a much better upload exponent when little is leaked. Both hold with arbitrary nonuniform query laws, arbitrary dependence of the two states given $Y$ and nonlinear answers. No simultaneous correctness over a set of databases is presumed.

## 2. The size of a small span

There is an exact evaluation of $F$. Sort the exponent vectors of degree at most $h$ in increasing lexicographic order, the first coordinate most significant. When $k<\binom{s+h}h$, let $\alpha$ be vector number $k+1$, counting from one. Then
$$
 F(s,h,k)=\sum_{j=1}^s\alpha_j q^{s-j}.
 \qquad\text{In particular,}\qquad
 k<\binom{c+h}h\ \Longrightarrow\ F(s,h,k)<q^c
 \quad (1\le c\le s).                                             \tag{2}
$$
Indeed a rank-$k$ subspace of evaluation vectors imposes $\binom{s+h}h-k$ independent polynomial zeros. Conversely the annihilator of any such set of polynomial constraints gives a possible subspace. The common zero count is $q^s$ minus the corresponding generalized Hamming weight. Apply [Heijnen–Pellikaan, Theorem 5.10](https://ruudp.win.tue.nl/paper/29.pdf#page=22) and replace the exponent vector by its coordinatewise complement in $q-1$ to reverse the lexicographic order. Equivalently [Beelen–Datta, Theorem 4.6](https://arxiv.org/pdf/1706.02114v2#page=8) gives the common-zero count directly, including sharpness. The first $\binom{c+h}h$ vectors have all entries zero outside the last $c$ coordinates. This proves the consequence in (2).

## 3. A matrix moment with a local information budget

Discard edges on which either end has
$$
      \log_2\big(M\Pr[Y=y\mid\text{state}]\big)>\tau.
$$
The mass discarded is at most $I_*/(\tau-\log_2\mathrm e)$. To see this, express each mutual information as the integral of $t\log_2 t-(t-1)\log_2\mathrm e$ against the independent law, $t$ the density ratio. This integrand is nonnegative and on the tail it is at least $t(\tau-\log_2\mathrm e)$. Suppressing the subtraction and charging an additive constant would give a weaker conclusion for weak signals. The retained edges incident to each state, divided by its **original** marginal, have mass at most one and at most $2^\tau/M$ for any prescribed label $y$.

Given $e$, compare $(P(y),A,B)$ to an independent uniform symbol paired with the same two letters. Normalized entropy deficit of a $q$-point distribution is at most $q/(q-1)$ times TV to uniform, by the chord upper bound on $t\log_2(qt)$ on $[1/q,1]$ and dropping the nonpositive terms. Fourier inversion on $K$ now shows that on retained edges the contribution to $\nu$ is bounded by $q/2$ times the largest, over nontrivial additive characters $\chi$, of
$$
           \left|\mathbb E_{e,P}\,
            1_{\mathrm{kept}}\,\chi(P(y))\,C_e(A,B)\right| .       \tag{3}
$$
Here one may optimize over complex matrices with entries of modulus at most one. In detail, the TV bound is half the sum over nontrivial characters and letter pairs of
$|\mathbb E_P \chi(P(y))1_{A=i,B=j}|$.
Choose the conjugate phases separately at every edge and letter pair, then take the largest after averaging over $e$. For discarded edges use only the trivial bound one on normalized information.

Form a bipartite block matrix with block $(a,b)$
$$
 T(P)_{ab}=\sum_{\substack{e:(a,b)\\\mathrm{kept}}}
      \frac{\Pr[e]}{\sqrt{p_a p_b}}\ \chi(P(y)) C_e .
$$
Its expectation of operator norm bounds (3), by testing against the vectors of one-hot answer indicators multiplied by $\sqrt{p_a}$ or $\sqrt{p_b}$. Both vectors have Euclidean norm one. These vectors can depend arbitrarily on $P$.

Expand $\mathbb E_P\operatorname{tr}[(TT^*)^k]$. A contributing closed walk of $2k$ edges must satisfy
$$
                     \sum_{j=1}^{2k}(-1)^j V_d(y_j)=0.             \tag{4}
$$
A nonzero coefficient vector would leave a uniform linear combination of the independent coefficients of $P$, killing the character. This remains true in characteristic two. Each matrix product in the trace costs at most $L_A(\sqrt{L_A L_B})^{2k}$ in modulus. On a closed walk the square-root denominators telescope to the product of the marginals of the departing states. Thus from each initial state the remaining weights are precisely those of the substochastic walk choosing an incident retained edge with its probability divided by the original marginal. We can ignore the final return for an upper bound. If the mass of walks satisfying (4) is at most $R^{2k}$ from every start, taking a $2k$-th root bounds (3) by $H^{1/(2k)}\sqrt{L_A L_B}\,R$. This argument permits parallel edges and private tapes. Integrals or a finite grouping by $y,a,b$ and averaged score matrices give the same conclusion.

## 4. Two counts of the surviving walks

**Half degree, conditioning on the past.** Take $h=\lfloor d/2\rfloor$ and form a matrix whose columns are $V_h(y_j)$. Equation (4) implies that its row space in $K^{2k}$ is totally isotropic for the nonsingular diagonal form with diagonal $((-1)^j)_j$. Hence the rank is at most $k$. During sequential generation at least $k$ columns must lie in the earlier span. At each specified such time, conditional on the past, the mass is at most $2^\tau F(m,h,2k)/M$. Sum over at most $\binom{2k}k\le4^k$ choices of times. This yields the first root bound in (1). No assumption of independent steps is involved.

**Degree $d-1$, counting complete label sequences.** Each prescribed sequence has mass at most $(2^\tau/M)^{2k}$ by the conditional cap on every step. Thus it suffices to count (4) for $2k$ independent uniform points and multiply the probability by $2^{2k\tau}$. Write these auxiliary points as $(x_j,z_j)$, with $p$ and $m-p$ coordinates. Use only the equations
$$
                  \sum_j (-1)^j x_j V_{d-1}(z_j)^\top=0 .
$$
For fixed $z_j$ the probability is $q^{-p t}$ where $t$ is the rank of the $2k$ columns $V_{d-1}(z_j)$. Reveal the $z_j$ successively. If a column is independent, the running weight $q^{-p\,\mathrm{rank}}$ drops by the factor $q^{-p}$. Otherwise it stays fixed and the conditional probability of this case is at most $F(m-p,d-1,2k)/q^{m-p}$. Multiplying the bounds for conditional expectations proves the second root bound. This proof never conditions a real future query on the independence of its coordinates.

## 5. Consequences and thresholds

Suppose $m\to\infty$, $\log_2(1/\nu)=o(m\ell)$ with $\nu>0$, and $\log_2(L_A L_B)=o(m\ell)$.

1. If $\log_2 H=D^{o(1)}$, then
   $$
                             I_*\ge(1-o(1))\nu\,m\ell.              \tag{5}
   $$
   Take $k=\max(1,\lceil\ln H\rceil)$, so $H^{1/(2k)}$ is bounded. For any fixed $\delta>0$ take $c=\lceil\delta m\rceil$. For $h=\lfloor d/2\rfloor$ we have $D\le\binom{c+h}h^{3\lceil m/c\rceil}$ by splitting a monomial into at most three factors of degree at most $h$ and restricting each factor to blocks of $c$ variables. Therefore $2k<\binom{c+h}h$ eventually. Take $\tau=(1-2\delta)m\ell$ for $\delta<1/2$. By the first count the second term in (1) is $o(\nu)$. Let $\delta$ decrease to zero. A version for large alphabets, $\log_2(L_A L_B)\le\lambda m\ell+o(m\ell)$ for fixed $0\le\lambda<1$, gives $I_*\ge(1-\lambda-o(1))\nu m\ell$ by reducing $\tau$ by $\lambda m\ell$.

   The coefficient in (5) is attained: with probability $\nu$ pick one uniformly random server, send it $Y$ and ask for $P(Y)$, and otherwise make dummy requests. Include the branch in the states. This leaks $\nu m\ell/2$ on each side and has exactly the specified normalized information. Upload is $O(m\ell+1)$, which meets the stated size regime when $m\ell=D^{o(1)}$. This is a calibration of the leakage, not a private protocol. At $d=2$ the leading constant alone cannot decide a strict inequality. In fact asking a single random server for the three coefficients left after revealing $m-1$ coordinates meets the information condition for quadratics with gap $1/m$.

2. If $d\to\infty$ too and $I_*=o(\nu m\ell)$, then
   $$
                             \log_2 H\ \ge\ D^{1-o(1)}.             \tag{6}
   $$
   To see the quantitative version, take $k$ as before and any $p$ with $1\le 2p<m$. If $2k<\binom{m-2p+d-1}{d-1}$ then the second count gives $R\le 2^{1+\tau}q^{-p}$. Choose $p=o(m)$ with $p\ell$ much larger than $1+I_*/\nu+\ell+\log_2(L_A L_B)+\log_2(1/\nu)$, possible under the assumptions. At $\tau=p\ell/2$ the right hand side of (1) would be $o(\nu)$, a contradiction. Thus $2k\ge\binom{m-2p+d-1}{d-1}$. The logarithm of this binomial coefficient is $(1-o(1))\log D$: by symmetry, concavity of $\log\binom{x+y}x$ in either nonnegative integer argument separately and its zero value at zero, the ratio of the logs is at least $(1-2p/m)(1-1/d)$.

   For example, if $m\ell=D^{o(1)}$ and the states are just the actual query names, (6) requires **at least one upload of $D^{1-o(1)}$ bits**. The order in the exponent is sharp. A uniform additive sharing of $V_d(Y)$ takes two uploads of $D\lceil\ell\rceil$ bits, each server can return a single inner product in $\lceil\ell\rceil$ bits and the sum gives the value. This is a statement about small answer alphabets. The gradient protocol for quadratics, or a large reply containing many possible readings, does not contradict it.

3. To use [INFORMATION](INFORMATION.md) with physical queries $Q_A,Q_B$, one needs $I(Y;Q_A)+I(Y;Q_B)<2\nu m\ell/d$ in the simultaneous setting. With states $(Q_j,F_j)$ that include hidden local reading choices, (5) forces
   $$
          \sum_{j=A,B} I(Y;F_j\mid Q_j)
                       \ge (1-2/d-o(1))\nu m\ell                   \tag{7}
   $$
   under the state-count and small-letter hypotheses. If the upper bound on the physical leakage and the hidden information combined is $o(\nu m\ell)$ for growing $d$, (6) applies. The reading choices can be **uncommunicated**. Charging (7) as actual bits would be erroneous. At constant $\nu$ and $d\ge3$, a menu with only $2^{o(m\ell)}$ readings per site does not suffice in this regime. Using the whole raw replies in (5) instead shows that the total number of answer bits must be at least $(1-2/d-o(1))m\ell$ if $\log_2 H=D^{o(1)}$. Neither statement covers adaptively chosen later requests or general long joint answers.

In particular a low-entropy distribution on two compressed masks whose sum is always the coefficient vector $V_d(Y)$ would fall under (6) by returning one field element per side, even if the mask labels have no algebraic structure. The same conclusion holds if a random polynomial's value is learned only with weak normalized information satisfying the stated scale. A direct argument counting mask identities would have required correctness as a polynomial identity.

## 6. Provenance and checks

For the span sizes I read the [author's copy of Heijnen–Pellikaan](https://ruudp.win.tue.nl/paper/29.pdf), IEEE Transactions on Information Theory 44 (1998), 181–196, Proposition 5.9 and Theorem 5.10, SHA-256 `51fa206ea67c8f1cb47aed3a57c69f6eef6563ba58b42bebb5d89a47bf815483`. See also [Geil–Martin, arXiv:1407.6185v4](https://arxiv.org/abs/1407.6185v4), Theorems 4.4 and 4.6 and [Beelen–Datta, arXiv:1706.02114v2](https://arxiv.org/abs/1706.02114v2), Proposition 4.3, Proposition 4.5 and Theorem 4.6. The operator walk is related to [WALK](WALK.md). Here the labels are evaluations of a random polynomial, so character cancellation yields (4) even for arbitrary nonlinear letters. The two estimates in Section 4 use that extra structure.

Run `python3 -B closure.py | diff -u closure.log -`. The [script](closure.py) enumerates all point subsets in five span tests and counts exact cancellations by matching two sums over five small prime-field grids. The block experiment keeps 17 of 18 client edges after a density cutoff of three. All $3^6$ two-variable quadratics give an average fourth trace $16643/23328$ in the two-dimensional letter blocks. The independent walk computation retains 225 of 2,549 closed walks and reproduces this rational number. The last four numerical tests illustrate the second count for $\nu=1$, $I_*\le2m\ell/d$, $L_A=L_B=q=257$. For $m=320,d=20$, $\log_2 D$ is about $106.29$ and the indicated test forces $\log_2 H>2^{91.57}$. Here $H$ counts states times letters, so this is a bound on state-description bits. If the only states are the actual queries then $\max u_j\ge\log_2 H-\log_2(2q)$ at fixed upload widths. For hidden selections this last substitution is generally invalid.
