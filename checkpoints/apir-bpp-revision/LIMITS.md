# What is sharp and what remains open

All three statements below concern interfaces for doing a support reduction. None bounds a general two-server protocol. Set $n=\lceil\log_2 N\rceil$ and $a=\lceil\log_2(n+2)\rceil$.

## A. The cutoff is order-sharp for the full scalar moment test

The starting Frobenius observation is already in the [rational audit](../apir-dense-research/archive/rational.md). The extension here counts arbitrary shared initial labels and exempt frequencies. Let the coefficient characteristic be an odd prime $p$. Suppose a linear form in Boolean signs $z(q)$ over *any extension* and a weight function satisfy the two identities of [the correlation lemma](PERIODIC.md) for $D=m+2d$, $d\ge1$. Then $D<p$ is necessary. Indeed if $D\ge p$, take
$$
k=p(\lfloor d/p\rfloor+1).
$$
If $d<p$, $k=p\le D$. Otherwise $k\le2d\le D$. In either case $k>d$, but $z^k=(z^p)^{k/p}$ on the cube has degree at most $k/p\le d$ since $z^p$ is linear in the same signs. Taking $Q=z^k$ and $e=D-k$ contradicts the top identity. Even if the low tests are stated over the base field, monomial tests suffice by extension of scalars. In particular choosing different extension coefficients for the probe will not help this test.

Here is a consequence that does not presume which initial block representation is used. Suppose one begins with $n$ public XOR bits $u=i\oplus\alpha$ and an expansion
$$
f(i)=\sum_{T\subseteq[n]} \chi_T(u)C_{T,f}(X(\alpha)).
$$
There are $h$ shared scalar labels $X_\gamma$ independent of the data and of $u$, and the equality holds for all $\alpha,u$ and databases. At most $b$ initial frequencies are exempt from processing, the same list for all databases. At each other frequency, all nonzero homogeneous parts at the start are to be processed by the full scalar moment test above with positive $d$ (parameters can depend on the part). Thus these polynomials have degree $<p$. To avoid **any** degree or dimension assumption on exempt polynomials, first take Walsh coefficients in $u$. At every nonexempt $T$ the coefficient equals $\hat f(T)\chi_T(\alpha)$. Taking the database supported at position zero gives $\hat f(T)=2^{-n}$ at every frequency, even for a padded database. All $2^n-b$ nonexempt characters must therefore be in the degree-$<p$ span on the same labels. Hence
$$
2^n-b\le\binom{h+p-1}{p-1}\le(h+1)^{p-1}.
$$
The final bound encodes a monomial by padding a sorted list of factors with a blank. In particular for $h,b\le 2^{O(a^2)}$ one needs $p=\Omega(n/a^2)$. This matches the new sufficient scale up to constants in this interface. With a fixed initial block size the true support threshold can be larger. Related [honest first-pass obstructions](../apir-real-moments-round/RESULT.md) treat some weaker tests but a more specific initial expansion. This counting argument does not assert that every successful protocol has such a scalar decomposition or needs all the moments.

## B. An obstruction beyond scalar weights at aggressive reduction rates

There is a direct four-center test for a broader *single stage*. Take $t$ independent public signs $v_i$. The hidden center $b$ ranges over $D$ Boolean coordinates; here $D$ denotes a word length. In row $i$, the given public mask is $Y_i=\beta_i+v_i b$. Consider an arbitrary function $G(v,Y)$ (including mixtures of nonlinear probes) over an odd-characteristic output field. The hypothesis after stripping the parent sign is
$$
2^{-t}\sum_v \chi_K(v) G(v,\beta+v b)=[K=\varnothing] f(b)
\qquad (|K|\le d),\qquad \chi_K(v)=\prod_{i\in K}v_i .
$$
It is enough to require this at each indicated center and all **interior** integer pad matrices used below. All other inputs to the readout are fixed or functions of the displayed inputs. The equality asks for the top term and vanishing of every near-top term, before inter-parent or later-stage cancellations.

If $t\le2d$, $f$ must be constant. If $t=2d+1$, then
$$
b+c=e+h\quad\Longrightarrow\quad f(b)+f(c)=f(e)+f(h)
$$
for Boolean centers with the displayed equality over the integers. In particular on the full cube $f$ is affine, so even a product of two independent bits is excluded.

Proof. Define $U((b_i)_i;\beta)$ to be the sign average of $G(v,(\beta_i+v_i b_i)_i)$. If all but at most $d$ centers are $b$, the average is $f(b)$. Fix the signs at the exceptional positions. Adjust their pads by $v_i(b_i-b)$, now fixed. The conditional sign average at this modified pad equals $f(b)$ by expanding the condition on the fixed signs into characters of degree at most $d$. Averaging those fixed signs proves the assertion. Two Hamming balls overlap when $t\le2d$.

For $t=2d+1$ let $\tau_x$ translate one row of the pad by $x$. For either sign $v$,
$$
(\tau_e+\tau_h)(\tau_{vb}+\tau_{vc})
=(\tau_b+\tau_c)(\tau_{ve}+\tau_{vh}).
$$
For the negative sign both sides acquire the common translation $\tau_{-(b+c)}$ relative to the positive sign. Multiply this identity over rows, apply to $G(v,\cdot)$ and average over $v$. Each inner mixture of $b,c$ has a strict majority and there are $2^{t-1}$ mixtures with each majority. The $2^t$ outer choices are translations of the initial pads. This gives $2^{2t-1}(f(b)+f(c))$ on the left and the corresponding expression with $e,h$ on the right. Cancel the power of two. The parallelograms with two disjoint supports and zero give affineness by induction. With all initial pads equal to 4 the outer translations and sign adjustments only require pads from 3 to 6 and readings from 2 to 7. They fit the zero cut at modulus 16 or larger. For an uncompressed first stage with independent initial bits these centers and sign assignments are honest via choice of target and seed. If some additional query words reveal correlated hidden labels, they are not included in this test. BPP uses a shallower reduction $d\ll t/2$.

## C. Why merely re-expanding the aggregate deficit table can be expensive

This last observation concerns a proposed adaptation of the [integer deficit table](../../quadratic-upload/arithmetic-pir-quadratic-upload.md) to a BPP degree budget. Suppose an odd characteristic $p$, $k$ signs $v$, $H$ different hidden occurrences, and a table $P_v(Y)$ with
$$
\mathbb E_v\chi_I(v)P_v(B+h v)=[I=\varnothing][h=0]\qquad(|I|<d).
$$
Here the input is an integer vector, $h$ the number of zero hidden bits, and $B$ is minus the sum of the lifted independent raw masks for each sign. We only need the identities for $h=0$ on a centered box $B_*+[-P,P]^k$ and for $h=P$ at its center, where $P$ is a power of $p$ and $2P\le H$. Nonzero constant scales can first be removed. This is a table hypothesis, not an assertion that arbitrary correlations between different hidden occurrences permit this specialization.

Suppose the functions $P_v(B)$ at $h=0$ have polynomial representations in the independent raw mask bits of degree at most $r$. Then $r\ge dP$. To see this, in each of the $k$ mask rows vary the low bits of $2P$ distinct masks between values 2 and 3, fixing all others to 2. This gives the indicated box with center at $-2H-P$ per coordinate, up to reversing the low bits. The lift at cut zero is exact. Let $y=B-(B_*-P\mathbf1)$. The unique Newton expansion on $[0,2P]^k$ uses products $\prod_i\binom{y_i}{j_i}$ (unit triangular, also modulo $p$). Its coefficients are precisely the squarefree coefficients on prescribed subsets of the variable bits of those cardinalities, by summing over equal-sized subsets. Hence $|j|\le r$. At the zero-deficit box the sign-dependent constant Fourier coefficient is identically 1 and every nonconstant Fourier coefficient of weight below $d$ is zero. These statements hold coefficientwise in the Newton expansion. Now set $B=B_*$ and $h=P$. At $y_i=P+Pv_i\in\{0,2P\}$ all $0<j_i<P$ give zero modulo $p$ by $(1+X)^P=1+X^P$. Every surviving product with $|j|<dP$ therefore depends on fewer than $d$ signs. Averaging the substituted expansion gives 1 if $r<dP$, contradicting the required zero. This proves the bound.

For fixed odd $p$ the largest admissible power $P$ gives $\Omega_p(dH)$. A word expansion on these independent mask bits cannot in general replace this aggregate table at cost $O(H)$ with growing $d$. This does not apply to an arbitrary compressed representation, repeated correlated labels, or a protocol retaining errors from several tables for joint cancellation.
