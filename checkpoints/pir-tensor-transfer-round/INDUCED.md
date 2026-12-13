# One induced part of the support for all databases and colours

A large signed multilinear norm can select its sites anew on each word. A private retrieval protocol cannot. The following comparison makes the choice of sites **once**. On the retained sites it uses all the original entries, with no extra coefficients that vary by tuple or by label. In particular it applies to post-hoc optimization of tensors on a prescribed support, where freely inventing a new law of requests would give an inconclusive test.

## 1. Statement

Use the finite setup of [TRANSPORT (1)](TRANSPORT.md) with $M_j$ sites in role $j$, $M=\max M_j$, $\sum_j 1/p_j=1$, $\theta_j=1/p_j$, $P=\max p_j$, $1<p_j<\infty$. For each label $i$ let $T_i$ have been normalized so the **sum of its block maxima** $R_i(\mathbf a)=\max_{\mathbf z}|T_i(\mathbf a,\mathbf z)|$ over tuples at any fixed site is at most one. These are the plane sub-stochastic bounds. They imply individual positive domination by Hölder over tuples. In particular the $T_i$ can be signed or real tables in $[-1,1]$ on arbitrary matchings, with alphabets of any sizes $r_j$.

Define
$$
 \begin{split}
 G&=N^{-1}\mathbb E_y\left\|\sum_i y_iT_i\right\|
                   _{\prod_j \ell_{p_j}^{M_j}(\ell_1^{r_j})},\\
 H&=\max_{\mathbf S}\frac{1}{N\sum_j|S_j|}
    \mathbb E_x\max_{s,z}\sum_{i,\ \mathbf a\in\prod S_j}
            x_i\,T_i(\mathbf a,(z_j(a_j))_j)\prod_j s_j(a_j).
 \end{split}                                                       \tag{1}
$$
Here and below $\sum_{i,\ \mathbf a\in\prod S_j}$ sums all $N$ colours and all tuples in the product. The $S_j$ range through fixed nonempty subsets of their sites. The $x,y$ are uniform independent-sign inputs. Each $s_j(a)$ is a sign and each $z_j(a)$ one letter, chosen locally at the site on the given word (jointly optimizing their tables is allowed). This is a **ratio of expectations to a fixed cardinality**. The outer maximum in $H$ is outside the expectation.

**Theorem.** Suppose $G\ge g>0$ and $2\ln M/N\le(g/4)^P$. Then
$$
        H\le G,\qquad
        H\ \gtrsim_{k,P}\ \big(g/\log(2/g)\big)^P .                \tag{2}
$$
The second estimate also holds under the smaller-name sufficient condition of [CHANNEL (2)](../pir-galactic-boolean-round/CHANNEL.md) in place of the displayed entropy condition. With just [TRANSPORT (9)](TRANSPORT.md) we get the self-contained weaker $H\gtrsim_{k,P}g^{2P}$. The power $P$ in (2) cannot be decreased in general, apart from logs.

The first inequality follows by taking amplitudes $|S_j|^{-\theta_j}$ on the subsets and zero elsewhere. Indeed $\prod |S_j|^{\theta_j}\le\sum |S_j|$. For the second, write $h$ for the posterior score (2) of [SCALES](SCALES.md) obtained from CHANNEL or TRANSPORT. We show $H\gtrsim_{k,P}h^P$.

## 2. Joint budget of two thresholds

Fix $x$, tuple and witness $y$. As in SCALES write $\rho_j=\rho_{j a_j}$, $q_j=Q_{j a_j,x}(y)$ and set
$$
     A=\prod\rho_j^{\theta_j},\quad V=\prod q_j^{\theta_j},\quad
     m_\rho=\min_j\rho_j,\quad m_q=\min_j q_j,\quad
     D=A/m_\rho,\quad R=V/m_q .
$$
Zero products are omitted. The score has weights $R_i(\mathbf a)A V$, with the original signed letter test $T_i/R_i$. With $\sigma=1/(P-1)$,
$$
     A D^\sigma\le\max_j \rho_j,\qquad V R^\sigma\le\max_j q_j.
$$
Indeed each minimizing factor has exponent at least $1/P$. Hence
$$
       \sum_{\mathbf a}R_i(\mathbf a) A D^\sigma\le k,\qquad
       \sum_y V R^\sigma\le k,
$$
the first bound using the plane sums. Choosing $K=(2k^2/h)^{P-1}$, the total mass with $DR>K$ is at most $h/2$, even for fixed $i,x$.

Draw a single uniform real $s\in(0,1]$ at **design time**, and select sites with $\rho_j\ge s$. These are the $S_j(s)$, and their total size has expectation $k$. This test never sees $i$ or $x$. Independently use the common point selection of [SCALES §3](SCALES.md), on witness $y$ and height $t$. Its corrected joint density is exactly $e^{-2k}\,dt$ on $0<t\le m_q$. The second random process uses only the $q$'s at this $x$. No process normalizes a site that did not enter $S_j(s)$.

## 3. A signed integral removing the logarithmic density

Let $\phi(z)=(1-|1+z|)_+,\quad \psi(z)=\mathrm e\,\phi(z+1)-\phi(z)$. For $t_0=AV/K$ and $u=\ln(m_\rho m_q/t_0)$ we have
$$
 \begin{split}
 \int_0^{m_\rho}\!\!\int_0^{m_q}
                 \psi(\ln(st/t_0))\,dt\,ds
 &=t_0\int_{\mathbb R} e^z\psi(z)(u-z)_+\,dz\\
 &=t_0\int_{\mathbb R} e^z\phi(z)
            \big[(u+1-z)_+-(u-z)_+\big]\,dz .
 \end{split}                                                       \tag{3}
$$
The first identity follows by setting $s=m_\rho e^{-r}, t=m_q e^{-w}$ and integrating over $r+w$. The second shifts the first summand by one. The expression lies in $[0,\eta t_0]$ for $\eta=(1-e^{-1})^2$, and equals $\eta t_0$ when $DR\le K$ since then $u\ge0$. Using only a triangle in (3) would leave an unwanted logarithm, changing the relative weights of the signed summands.

Here (3) can be realized by the **servers alone** up to a constant. For a common real frequency $\xi$ as in SCALES §4 and the local selected height $t$, each site multiplies its factor by
$$
       \exp\big(\mathrm i\xi\theta_j\ln(st/(\rho_j q_j))\big).
$$
Give the first role the additional multiplier
$$
       \exp\big(\mathrm i\xi(1+\ln K)\big)
                         (\mathrm e\,e^{\mathrm i\xi}-1)/(\mathrm e+1).
$$
Its modulus is at most one. The expected real part of the product is $\psi(\ln(st/t_0))/(\mathrm e+1)$. Choose the frequency once for the whole design. Use the real/imaginary projection on the $k$ roles only, with its overall sign placed at the first role. As in [SCALES §4](SCALES.md) the overall cost is $2^{1-k}$ and each selected role sends one sign. All selection sets and extra phases are independent of which tuple uses them. No extra sign or reweighting at the client is needed, even if the letter table $T_i$ is fixed and cannot be modified.

Combine this calculation with the signed terms in (1). With $J(s)$ the numerator defining $H$ **divided by $N$**, one obtains
$$
              \mathbb E_s J(s)\ \ge\
              \frac{2^{1-k}e^{-2k}\eta}{\mathrm e+1}\frac{h}{2K}.   \tag{4}
$$
Indeed $J(s)$ is at least the mean for any choice of local letters and signs, including the ones constructed above. Across words the common $s$ was not resampled. Equations (3)–(4) change the normalized density $AV$ by a common scale and a factor between zero and one, exactly one on all good terms. The uncontrolled signed loss on the remaining terms is at most $h/2$ before scaling. Since $J(s)\le H\sum_j|S_j(s)|$ even when some subset is empty, integration proves (2).

## 4. Cost and sharpness

For $k=2$ on permutation supports with $|T_i|\le1$, take the fully induced graph on the chosen sets, including matched entries of both signs. With $L$ the least power of two at least $\max(|S_1|,|S_2|)$, allocate one active slot to every retained matching edge of each colour, including holes of score zero if desired. Pad the two sets with dummy vertices to $L$ and pair all leftovers arbitrarily separately for each colour. Each complete request is uniform on its length-$L$ list, for every target and database. Use the original real table times the returned signs as the mean prediction on retained edges, and guess fairly on padding. These real scores are for proving a **mean** lower bound. Deterministic binary rules approximating or improving that mean suffice for an executable protocol. There are $\log_2 L$ bits in each upload and $1+\lceil\log_2 r_j\rceil$ in each actual download. The mean signed advantage can be at least $H/2$. If an original letter table is itself sign-valued then its signed use on retained edges needs no modification. Nothing guarantees all individual edges or all words work until one applies [SIMULTANEOUS](SIMULTANEOUS.md).

For the sharpness example let $d\mid N$, and take $d$ leaves on a role $j$ with $p_j=P$ and one site on each other role. Assign disjoint groups of $N/d$ labels to the leaves. Form $i$ has just one nonzero entry block, supported on the corresponding leaf and the other fixed sites. It returns the one sign of the leaf's $N/d$-sign letter at the index inside the group. All other roles are scalar. These are partial matching supports, with the option of padding by zeros to full permutations at two roles. For every $y$ the maximizer can store all signs locally at their leaves. Hölder on the leaf amplitudes gives exactly
$$
                     G=d^{-1/P},\qquad H=1/(d+k-1).
$$
For $H$ taking $s'$ leaves contributes $s'/d$ before dividing by $s'+k-1$, so all leaves are optimal. Take $N$ a large enough multiple of $d$ to meet the entropy condition. This is an obstruction to improving the **induced-set** transfer exponent. A different answer alphabet, a new graph or another protocol for those same $N$ signs is not constrained by this example.

## 5. Testing a construction by random matchings of the *tensors*

For clarity, here is a consequence in which even the real arrays, their amplitude choices on each word and the sites to be used may be optimized **after** drawing the graph. The mean values on a small induced set can be much larger than the mean over the original full graph. One cannot simply compare two unweighted full-graph scores.

Consider two roles with the experiments and the preassigned sign menus $\mathcal F_{iab}$ of [DECODERS §1](DECODERS.md). In each of $N$ colours partition $M$ sites per role into corresponding cells of equal sizes. Let $B_i$ be the row-stochastic matrix with uniform probabilities on the partner cell. Independently choose uniform perfect matchings within each cell of each colour, giving permutation matrices $A_i$. Given the entire draw choose **any** real tables from the convex hull of the respective menus, one separately at each triple. A preassigned sign menu may include the two constant signs, allowing a block to be deleted. Multiply each table by the coefficient $A_i(a,b)$ before forming the tensor. The result is always plane sub-stochastic in absolute block maxima.

Denote by $G(A)$ and $H(A)$ the suprema over choices of these tables in the respective tests (1). Define $G(B),H(B)$ using the same menus but multiplying each table instead by $B_i(a,b)$. In the latter experiment different partners in the same cell can have different tables. Both sides can choose all new functions. Let $\Pi(t)$ bound the maximum number of sign patterns of a menu on any $t$ letter pairs, and $d$ the total bit width of two letters **including the two signs**. Put $D_t=2\sqrt{2\ln \Pi(t)/t}$.

**Comparison.** For any $0<\epsilon<1$, except with probability at most
$$
 \frac4\epsilon\sum_{s=2}^{2M}
       \binom{2M}{s}\,2^{d s t}\exp(-\epsilon^2 Ns/128),             \tag{5}
$$
one has
$$
             H(A)\le H(B)+D_t+\epsilon\le G(B)+D_t+\epsilon.         \tag{6}
$$
This version uses a single system of menus. For a list of $2^{L_0}$ systems multiply the exception bound by that number, or restrict the sum in (5) to sizes of interest and pay for only the corresponding systems.

**Proof.** Use the empirical comparison of [DECODERS §2](DECODERS.md), changing the sample normalization and number of exposures. First fix nonempty $S_1,S_2$ of total size $s$. For any given functions of the word at those sites (including their signs), the best choice of a table at one triple is attained on a sign menu, since the mean is linear. On $t$ fresh whole words the expected empirical maximum exceeds the true maximum by between zero and $D_t$ at that triple, by the independent-copy symmetrization in DECODERS. The additional product of two observed signs is simply part of the observed examples and does not increase the number of patterns given the data. Each experiment has coefficient mass at most $Ns$ on the subgraph.

If the comparison with $H(B)+D_t+\epsilon$ fails, fix the offending sets and maximizing functions on $A$ **before sampling**. With probability at least $\epsilon/4$ over the sample, the empirical difference of scores for these functions, optimizing both laws' letter tables, is at least $\epsilon/2$ by expectation and boundedness. In the other direction, fix the sample and any set and assignment of the at most $dst$ response bits on its sites. This fixes all empirical triple weights. Only reveal the images of the left sites of this set in each matching, at most $Ns$ entries in all. Use zero weight outside the set. The conditional expected unnormalized sum of weights differs by at most four between two feasible choices of one next image, by swapping the two images within that cell. The initial expected value is exactly the sum with coefficients $B_i$. Azuma gives an upper tail at $\epsilon Ns/2$ bounded by $\exp(-\epsilon^2 Ns/128)$. The union bound and integration give (5). No union bound over $M$-site functions of all $2^N$ words is involved.

For example, suppose that $\ln M,d,1/g=N^{o(1)}$ (allow bounded parameters), the exponents are fixed, and the preassigned menus have VC dimension at most $N^{1-\delta}$ with fixed $0<\delta\le1$. Take $\beta\asymp_{k,P} (g/\log(2/g))^P$ a known lower bound from (2), $\epsilon=\beta/4$ and $t=\lceil N^{1-\delta/2}\rceil$. By Sauer's inequality $D_t=o(\beta)$. Equation (5) is at most $\exp(-N^{1-o(1)})$. Hence, with this high probability,
$$
       G(A)\ge g\quad\Longrightarrow\quad H(B)\ge\beta/2.           \tag{7}
$$
In (7) one can use the elementary $g^{2P}$ version of $\beta$ as well. The single induced pair of sets for $B$ supports actual simultaneous decoding. Normalize the active masses $B_i(a,b)$ on the selected pairs by the sum of set sizes. Row and column sums at each retained site are at most the reciprocal of this sum. Pad the deficits to common marginal laws as in SCALES §4. Each role sends one sign plus one letter. A bounded mean decoder on active inputs suffices. Rounding to dyadic probabilities loses at most a constant factor in the advantage. This proves a constructive necessary condition for a random lift even when tested through arbitrary signed operator norms rather than a given PIR.

With a single cell per colour the product law has $B_i(a,b)=1/M$ for every entry. The bound on information from $d$ bits on a uniform word, [LIFTS (3)](LIFTS.md), gives $H(B)\le \frac12\sqrt{2d/N}$, since $|S_1||S_2|/(Ms)\le1/2$. This contradicts (7) for the parameters stated. Thus **even optimizing nonflat tensor witnesses on a typical collection of independent random permutations** cannot attain inverse-subpolynomial growth there with such menus. It is not enough to say that the optimizing amplitudes can concentrate on a different small set for each word. This test excludes a random-support route. It does not exclude unrestricted post-hoc decoder tables, deliberate dependencies among the permutations, small-entropy menus chosen as a function of the entire graph outside the specified class, or interactions.

There is a useful refinement for a list of global readouts. Small sets that attain $H(A)\ge\beta$ have a cost even without concentration. The joint list of all answers at their $s$ sites contains at most $ds$ bits. For every $i$ average only the retained selected triples, dividing by $s$ and treating everything missing as a zero score. This gives a test in $[-1,1]$ of that whole list. The same information inequality now gives $\beta\le\sqrt{2ds/N}$. Thus in testing the implication (7) one can start the sum in (5) at
$$
               s_0=\max\{2,\lceil\beta^2 N/(2d)\rceil\}.
$$
Under the stated hypotheses $s_0\ge N^{1-o(1)}$. Consequently (7) remains valid against the post-hoc selection of one of $2^{N^{2-\lambda}}$ **entire systems** of readout menus for any fixed $\lambda>0$. The failure probability is at most $\exp(-N^{2-o(1)})$; if the sum is empty the event is impossible. A triple in each system may have its own menu. With one cell per colour there is no need to specify the systems to analyze the product-law side, since its upper bound holds even for all readouts at once.

The [small checks](induced.log) distinguish the two orderings of the maxima and the expectation. The first comparison with the product law can have a real gap at small $N$, and using the full site sets can be suboptimal. These are tests of finite identities and of what is being optimized, not an asymptotic estimate.
