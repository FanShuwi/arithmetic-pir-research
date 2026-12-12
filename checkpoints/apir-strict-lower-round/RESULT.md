# Strict all-field APIR — how much can a low-degree share serve?

Review base ad59398eda5232a55fc222ae4523d6c3a96fd362. Private lower-bound work only.

**Outcome.** The unrestricted lower bound stays at $\Omega(\log^2 N/\log\log N)$. We get a different, tight-in-examples tradeoff with one extra parameter. Measure the Boolean degree of **one contribution to a two-sided reconstruction**, allowing the best simultaneous decomposition at every seed, even an approximation in the sense below. For any fixed bound $D$ on this degree, either side individually obeys

$$
N=O_D\bigl(d_R+d_L(1+t_L)^D\bigr),\qquad
N=O_D\bigl(d_L+d_R(1+t_R)^D\bigr).
$$

Here $t_s,d_s$ are actual upload and download widths in native elements. There is no restriction on the query graph, tape length, query degree, the other site's upload, equality of local spaces, or the original database degree. In particular $D=2$ gives a cube-root lower bound with matching order on the classical cubic family, and $D=1$ gives a square-root lower bound. For infinitely many $D$ the upload power is attained. Strict arithmetic alone does not imply this restriction on effective recovery.

[Native masks](NATIVE.md) gives a companion two-ended interpolation bound using the formal all-field identity. It saves half the formal degree in the upload exponent under its own hypotheses and explains why that saving fails for Boolean degree. [Exact checks](check.py) and [output](exact.log) calibrate the arguments. Neither finite replay nor a priority claim is part of the proof.

## 1. Model and what was already known

Use [AIS, Definitions 2.2–2.3](https://opencryptology.org/2026/1224.pdf#page=9) with the restrictions in this question. We checked the submission source `APIR-submission.tex`, in particular “Strict arithmetic, zero error” and “A consequence of Ragavan's lower bound”. One polynomial-time uniform polynomial-size circuit family from $1^N$ works over every finite field, with $0,1,+,-,\times$ and client randomness, no division, no zero test and no field-specific advice. Integer constants synthesized by these gates are fine. Allow a fixed independent fair tape and a fixed number of independent uniform native samples, padding unused wires. For each field, index, database and seed the decoder must be correct. Each server's *whole* query has the same law for every index. The common answer circuit and equal widths can be retained, including any role coordinates. Bounds below even allow different roles. The four fixed widths sum to $C=t_L+t_R+d_L+d_R$. The submission's strict construction uses fair bits only. Its other theorem allowing errors and tests is outside this review.

For fixed index and fixed fair tape, leave native coins $R$ and database $X$ formal. Correctness forces the composite identity over $\mathbb Z[R,X]$. Otherwise a prime preserving a nonzero coefficient and an extension larger than all individual degrees detect the discrepancy by the root bound. Let $M_s(q)$ be the database Jacobian of the local answer at zero. Differentiation gives

$$
 e_i=A_i+B_i,\qquad A_i=\lambda_L M_L(q_L),\qquad B_i=\lambda_R M_R(q_R).
$$

The two decoder derivatives $\lambda_s$ are taken at the **actual pair of answers on the zero database**, which can be nonzero. The derivatives and the matrices are polynomial. Gate differentiation, local evaluation at zero and the client's simulation of both answers on zero are polynomial-time uniform with polynomial overhead. Conversely these polynomial certificates with the same sampler and local row generators suffice by sending $M_s(q_s)X$ and summing the contractions. Thus discarding terms above first order in the database is lossless for existence at these widths. This does not make an arbitrary fieldwise row span an integer polynomial certificate.

For the existing binary transfer one only needs characteristic two. Keep the true binary seed law, including all native samples. Fix *one realized* seed. Its values embed in every binary extension and the queries there are the embeddings of the two binary queries. The composite polynomial in $X$ is identically the requested coordinate over a sufficiently large extension, hence over $\mathbb F_2$ since its coefficients already lie there. The derivatives, evaluated as above, are binary. Replacing both answers by their linearizations leaves the two marginal laws and all four lengths unchanged. [Ragavan v2, Definition 11.1 and Theorem 11.9](https://hexagonmath.org/pdf/2612.01006v2#page=120) now give the existing total lower bound, and quadratic-log upload for logarithmic answers. No conditional privacy after fixing native samples is used. See also the earlier [cross-field](../apir-cross-field-lower-round/RESULT.md) and [shared-symbolic](../apir-shared-symbolic-round/RESULT.md) checkpoints.

## 2. An additional parameter on honest binary recovery

Work at native $\mathbb F_2$. Fix an index $i$ and write $U(q),V(q')$ for the row spaces of the two local Jacobians. For each seed one may choose **any** $A_i$ such that

$$
 A_i\in U(q_L),\qquad e_i+A_i\in V(q_R).
$$

These choices can depend on the entire edge and need not be the derivatives of the original decoder. The physical banks stay fixed during this choice. A low-degree witness is a binary vector polynomial $P_i$ of multilinear degree at most $D$ on the uniform seed cube that agrees with such choices except with probability at most $\epsilon=2^{-D-3}$. Equivalently both memberships for $P_i$ hold simultaneously except on that mass. Exact low degree is a special case. This error is **only in an auxiliary approximation**. The protocol is still required to be correct on every seed. The contribution on the other side is approximated by $e_i+P_i$, of the same degree bound. Arbitrary extra independent bits, or a separate relabeling of the uniform tape for each index preserving its honest query-pair law, are harmless. No bound on the input cube dimension is imposed.

Let $T$ be the set of indices admitting these witnesses. For either ordering of the two roles put

$$
 k=t_L+2D+4,\quad R_D(k)=\sum_{j=0}^{D}\binom{k}{j}.
$$

**Claim.**

$$
 (1-2^{-D-3})|T|\le 2d_R+2^{D+3}d_L R_D(k). \tag{1}
$$

In particular the claim only needs a good representation on the indices being counted. It does not require uniform synthesis of the witnesses. Any change to both physical answer circuits is allowed provided the new banks meet the same hypothesis. For exact $D=0$ the simpler bound $|T|\le d_L+d_R$ follows by taking a common query per role, since the two contributions are then constant for each target.

### Proof

**Anchor the right endpoint.** Average over the actual common right marginal. For each $i\in T$ a mass at least $1-\epsilon$ of right names admits some successful witness seed. A single right name $q_*$ therefore serves a subset $T_*$ of size at least $(1-\epsilon)|T|$. For each of these targets choose such a seed $b_i$ with $e_i+P_i(b_i)\in V(q_*)$. The left law conditioned on this name can be arbitrary.

**Pin a small affine cube without conditioning the original law.** Separately for each $i\in T_*$, map $y\in\mathbb F_2^k$ to $b_i+My$ with a random binary matrix of the appropriate size. Every nonzero $y$ gives a uniform seed, and distinct nonzero $y$ give pairwise independent seeds because they are linearly independent over $\mathbb F_2$. The map need not be injective. Let $\nu$ be the empirical left-query distribution on this cube, and $\mu$ the *unconditional* common left law. With $K=2^k$ and $m=|\operatorname{supp}\mu|\le 2^{t_L}$,

$$
 \mathbb E\|\nu-\mu\|_{\rm TV}\le K^{-1}+\tfrac12\sqrt{m/K}.
$$

Indeed the fixed atom contributes at most $1/K$ to the bias and each empirical frequency has variance at most $\mu(q)/K$. Sum the square roots and use Cauchy–Schwarz. The expected fraction $\eta$ of failed witnesses on the cube is at most $\epsilon$, since its origin is good. Thus there exists a map with $\|\nu-\mu\|_{\rm TV}+\eta\le 2^{-D-1}$. Fix it. For this index write

$$
 W_i=\operatorname{span}\{P_i(b_i+My): y\in\mathbb F_2^k\}.
$$

Affine substitution followed by Boolean reduction does not increase degree, hence $\dim W_i\le R_D(k)$ by counting vector coefficients. The pinned value $P_i(b_i)$ belongs to $W_i$.

**A new sample has to serve all indices through the same bank.** Let $S$ be any current span of left banks. If $W_i\not\subseteq S$, choose a functional zero on $S$ and nonzero somewhere on $W_i$. On the cube it gives a nonzero scalar polynomial of degree at most $D$, nonzero on a fraction at least $2^{-D}$. To see this, take a maximum-size monomial and fix all other variables arbitrarily. The coefficient of the chosen monomial stays one, so at least one assignment of its variables works. Outside the failed mass each such query has a row in $W_i\setminus S$. This is a property of the query name and its actual row space, hence the probability for $q\sim\mu$ that

$$
 \dim((S+U(q))\cap W_i)>\dim(S\cap W_i)
$$

is at least $2^{-D}-\eta-\|\nu-\mu\|_{\rm TV}\ge 2^{-D-1}$. The individual affine cubes were used only to certify this inequality under **one common physical sampling law**.

Start with $S=0$ and draw independent queries from $\mu$, adding their entire left banks. Until $W_i$ is included, at most $R_D(k)$ dimension increases are needed, each with conditional waiting time of expectation at most $2^{D+1}$. Consequently after $2^{D+2}R_D(k)$ samples each fixed index is covered with probability at least $1/2$ by Markov's inequality. Some single list covers at least half of $T_*$. For these indices $e_i$ lies in $S+V(q_*)$ by the pinned decomposition. Counting independent units proves (1). The sampled left names need not have any edges to $q_*$. The proof uses the ability to span one demand's contribution by the *same physical replies* that serve others.


## 3. Communication consequences, including growing degrees

For $D\ge 1$, $R_D(k)\le (ek/D)^D$ by inserting $x=D/k$ into $(1+x)^k$. Consequently, with binary logarithms and $L=\log N$, for a fixed positive fraction of indices in $T$,

$$
 L\ \le\ \log C+O(1)+D\log\!\left(2e\left(2+\frac{C+4}{D}\right)\right). \tag{2}
$$

In particular the following are actual communication lower bounds under the indicated degree condition.

* Fixed $D$ gives $C=\Omega_D(N^{1/(D+1)})$.
* For $l=\log L$ and $D\le L/(l+\log l)$ we have $C=\Omega(L^2)$. Otherwise along a subsequence $C=o(L^2)$. The last term of (2) increases in $D$ (differentiate), so substitute the cap. The logarithm in that term is then at most $l+\log l-\omega(1)$, giving a deficit larger than $\log C+O(1)$. For $D\le(1-\delta)L/l$, $0<\delta<1$ fixed, (2) similarly gives $C\ge L^{1+1/(1-\delta)-o(1)}$ by testing any strictly smaller fixed exponent.
* For a strict scheme with $\log C\le K a^2\log a$, $a=\lceil\log_2(\lceil\log_2 N\rceil+2)\rceil$, all but $o(N)$ indices must resist even these approximations for $D=\lfloor c_K L/(a^2\log a)\rfloor$, for a sufficiently small positive $c_K$. Indeed the right hand side counting $|T|$ in (1) is then at most $2^{(1/2+o(1))L}$ if $c_K K<1/2$. The submitted strict family in particular must have this property. The bound remains compatible with its existence. A small set of successful contractions or a high degree in a displayed decoder would not by itself prove this statement.

## 4. Calibration on natural strict protocols

Fix $D$ a power of two, including 1, and $m\ge 2D-1$. Take $N=\binom m{2D-1}$ and
$f(q)=\sum_{|B|=2D-1}X_B\prod_{b\in B}q_b$.
For target $I$ use uniform native $q$ and $q+1_I$. The common answer returns the squarefree partials of orders $0,\ldots,D-1$, one per subset, i.e. the corresponding multivariate Hasse coefficients. Both complete query laws are uniform in every finite field. For fixed $q$ the highest coefficient of $f(q+T1_I)$ is $X_I$. At $T=0,1$ the derivatives through order $D-1$ in the Hasse convention are linear sums of these answers over the direction subsets. They determine the polynomial of degree below $2D$ over the integers by the Chinese remainder identity for $T^D,(T-1)^D$ (expand $(T+(1-T))^{2D-1}$ to see comaximality). Extraction of the top coefficient is therefore an integer linear operation, uniformly implementable for fixed $D$. Every seed works over every field.

Over $\mathbb F_2$ only the two order-$(D-1)$ coefficients need be added. Indeed $\binom{j}{D-1}$ is odd for $0\le j\le 2D-1$ only at $D-1$ and $2D-1$, by factoring $(1+z)^j$ using Frobenius. The former cancels. Each contracted contribution has degree at most $D$ in the binary seed. Each upload is $m$, each answer has $d=\sum_{j<D}\binom mj=\Theta_D(m^{D-1})$ elements. Thus $N=\Theta_D(d\,m^D)$. This attains the exponent in (1) even under exact decoding. For $D=1$ one can also batch $m$ independent length-$m$ inner products at the same address, obtaining $N=m^2$ with widths $m,m,m,m$. For $D=2$ the all-field formula is $f_I'(0)+f_I'(1)-2(f_I(1)-f_I(0))$ with $f_I(T)=f(q+T1_I)$. It has total $4m+2$, and (1) rules out $o(N^{1/3})$ for *any* physical banks satisfying the quadratic condition. A universal half-degree exponent for Boolean witnesses would already contradict this cubic example.

## 5. Where an unconditional inference breaks

Uniform polynomial circuit size is a very different resource from semantic low-degree recovery. Here are two checks that allow **all** alternative decompositions in the exhibited physical banks.

Start from any strict protocol on $N$ records, and let $b$ be the left answer length. Reserve $K b<N$ coordinates of the database as blocks $Z_1,\ldots,Z_K$ of length $b$ (assume $K$ a power of two). Run the old protocol on the remaining coordinates padded by zeros in those slots. For a reserved target use any fixed old index instead. Independently choose a uniform $J\in[K]$ by fair bits, sent only to the left. Add $Z_J$ to the old left answer, coordinatewise. The right returns the old right answer and all $K$ blocks. The client subtracts the known block or directly reads the requested reserved coordinate. Padding and role bits implement the common circuit. This adds $\log K+O(1)$ to each padded upload and $Kb$ to each padded download for an initially equal-width scheme. For fixed $K$ the order is unchanged. The operations are polynomial, full marginals remain private and correctness is per seed over every field.

For a primary index $i$, at a physical edge where $e_i$ is outside the projected old right bank, any successful left contraction uses a nonzero coefficient row $c$. Its auxiliary part is exactly $c$ in block $J$ and zero elsewhere. Averaging over the right marginal, at most $2d_R$ primary indices belong to the projected right bank with probability more than $1/2$, where $d_R$ is its old width. For every other primary index the auxiliary part is forced nonzero with probability at least $1/2$. Each single auxiliary bit is supported on mass at most $1/K$. If $K\ge 2^{D+1}$, approximation to within $2^{-D-3}$ by a degree-$D$ vector would make every auxiliary coordinate identically zero by the minimum-support argument, a contradiction. This works even after relabeling the tape. It blocks deducing any fixed $D$ merely from a low communication **order** closed under fixed-factor overhead. It does not preclude choosing better physical replies.

For an exact-only warning use just one block, add it on the left only when $k$ independent fair bits are all one, send that single flag, and always send the block on the right. Whenever a projected right bank misses $e_i$ on any seed, some auxiliary coordinate is nonzero on a positive mass at most $2^{-k}$, forcing exact degree at least $k$ even for optimal decompositions. This costs just one extra answer block. The approximation in (1) deliberately ignores this particular obstruction if $2^{-k}\le\epsilon$.

The first wrapper costs a factor growing with $D$ and the second does not refute approximation. Neither disproves a low-degree normalization near logarithmic communication. What remains missing for a general square-log bound by (1) is a reason that protocols with $C=o(L^2)$ must admit the stated $D\le L/(l+\log l)$ approximations on a positive fraction of indices, possibly after a justified small-overhead redesign. The strict identity alone constructs the two contributions but supplies no such estimate.

## Replay and scope

Run `python3 -B check.py` from this directory with Python 3.10+ and the standard library. See [exact.log](exact.log). The tests are finite checks of the anchoring, contraction, interpolation and obstruction arguments. No formal verification or end-to-end experimental proof of an asymptotic inequality is claimed.
