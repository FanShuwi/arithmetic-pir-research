# One multiplier for many masks, tested at the actual reply address

One tempting replacement for a long list of prefix masks is to use one field element as the hidden share and let it move many masks at once. [FOLD](../pir-galactic-boolean-round/FOLD.md) studies a **single common right function space** for this query. It explicitly leaves open the cost of changing that space at each right address. Here we allow the right server to tailor an arbitrary encoding to each address, with no restriction on the decoder. We test two candidate left computations. The first has relatively low ambient degree on special inputs. The second permits high ambient degree arising from symmetric pooling and inverse Frobenius. The second test even allows an arbitrary number of channels. See [the comparisons with one-bit prefix protocols and the multiplicity method](PRIOR.md).

## 1. Costs and actual rows

Put $q=2^m$, $K=\mathbb F_q$, $N=q$. The bit database $X$ is indexed by $K$. The two servers hold the entire database and do not communicate. In a simultaneous one-round protocol use $b$ public multipliers $v(u)\in K^b$, with arbitrary joint dependence on $u$. The queries on target $i$ are
$$
       (u,V),\quad(\gamma,\beta),\qquad
       \gamma=i+u,\quad V=\beta+v(u)\gamma.
$$
Draw $u,\beta$ independently uniformly using $m(b+1)$ fair bits. For each $i$ both maps from this tape to a **whole** address are bijections. Thus TV at each server, including its reply and local tape at every fixed database, is zero. The four worst-case lengths are
$$
                 m(b+1),\quad m(b+1),\quad 1,\quad t
$$
bits. All lower bounds below are independent of computation time, public tables and storage. They apply to constant or vanishing error in the indicated ranges. Mean error $\epsilon$ is on independent uniform $X,i$ and the protocol randomness, so a worst-case upper bound on error suffices. We can fix any auxiliary tapes independent of query generation at their mean-error guarantee or better when the structural hypothesis holds for each fixing.

Suppose first that the left bit is linear in $X$, written $P_X(u,V)$. Any known affine offset can be undone by the client. At a fixed right address $z=(\gamma,\beta)$ define the $q$ **binary** linear forms
$$
                 R_u(X)=X_{u+\gamma}+P_X(u,\beta+\gamma v(u)).
$$
The right server may even ignore these forms in constructing its message.

**Entropy at an arbitrary subset of rows.** If $s$ of the $R_u$ are independent, denote their label set by $J$. Let $Y$ be the $t$-bit message and $\epsilon_{u,z}$ the error averaged over data. For each $u$, conditional on $Y=y$, the decoder as a function of one bit is constant, the identity or the complement. The error bit then determines either $X_{u+\gamma}$ or $R_u$, with the choice allowed to depend on $u,y,z$. Charge one bit for the other. By concavity of binary entropy $h_2$,
$$
 H(X_{u+\gamma}\mid Y)+H(R_u\mid Y)\le 1+h_2(\epsilon_{u,z}).
$$
In this expression $u,z$ are fixed, so the entropy refers only to the data. On summing over $J$ the left side is at least $2(s-t)$, since each list separately comprises $s$ independent bits. Thus
$$
 2t\ \ge\ |J|-\sum_{u\in J}h_2(\epsilon_{u,z}).                    \tag{1}
$$
In particular with $r_z$ the rank of all residual rows,
$$
 2t\ \ge\ \mathbb E_z r_z-qh_2(\epsilon).                          \tag{2}
$$
The uniform law of $(u,z)$ follows from uniform $i$ and the original tape. The estimate allows a different right code at every $z$. At zero error there is also an exact minimum for a fixed $z$. For each nonempty message fibre at each $u$ choose the target or residual row according to whether the decoder ignores the left bit on that fibre. All selected rows are constant on it. If $s_*$ is the minimum rank over the $2^q$ lists making these choices, each fibre has size at most $2^{q-s_*}$, so $t\ge s_*$. Sending a basis for one minimizing list attains the length at this address. This characterization need not be an efficient algorithm.

**Field test.** Fix $1\le D\le q/2$ and $H=\{1,3,\ldots,2D-1\}$. On test inputs
$$
                  X_c(x)=\operatorname{Tr}_{K/\mathbb F_2}
                             \sum_{h\in H}c_h x^h
$$
there are unique coefficients $A_{u,h}(V)$ expressing $P_{X_c}(u,V)$ as $\operatorname{Tr}\sum c_h A_{u,h}(V)$ by nondegeneracy of the trace pairing. Equivalently, if the left linear form has support $B$ then $A_{u,h}=\sum_{x\in B}x^h$. In particular these are **field-valued moments of a bit answer**. One does not transmit $D$ field elements. Define
$$
 M_{u,h}(\gamma,\beta)=(u+\gamma)^h+A_{u,h}(\beta+\gamma v(u)).    \tag{3}
$$
Any binary dependence among $R_u$ gives the same dependence among rows of $M$, by testing each $c_h$ separately. Hence $\operatorname{rank}_K M(z)\le r_z$, also for row restrictions. We never require $c\mapsto X_c$ to be injective. We do not charge the encoder or restrict correctness to this special input distribution in (1).

## 2. Low ambient degree implies a large actual download

Suppose the $A_{u,h}$ have polynomial representatives over $K$ of total degree at most $L$ in $V$. Write $T=\max\{2D-1,L\}$. Then
$$
          2t\ge \left\lceil\frac{D}{b+2}\right\rceil(1-T/q)
                          -q h_2(\epsilon).                       \tag{4}
$$
For example, if $q\ge4,L\le q/2$ and $\epsilon\le q^{-2}$, take $D=q/4$. For $b=q^{o(1)}$ this gives $t=\Omega(q/(b+2))$. There is no hypothesis that a table or an uncompressed basis has to be sent. A bounded-away-from-half error variant follows below.

**Derivative.** Regard (3) as a formal matrix via the given representatives. Write $D_j=\operatorname{diag}(v_j(u))$. In characteristic two the action on the left masks cancels in
$$
      \partial_\gamma M+\sum_{j=1}^b D_j\partial_{\beta_j}M
               =\big((u+\gamma)^{h-1}\big)_{u,h}.                 \tag{5}
$$
This right side has rank $D$ on **any** $D$ rows, by Vandermonde on the distinct $(u+\gamma)^2$. If the generic rank on a row restriction is $s$, factor $M=AB$ there over $K(\gamma,\beta)$ through $s$ columns. All terms differentiating $A$ have common right factor $B$. The $b+1$ terms differentiating $B$ have rank at most $s$ each. Consequently $D\le (b+2)s$ on any set of at least $D$ rows. This derivation makes no use of a single factorization working at every finite point.

**Specialization.** Take a nonzero generic minor of order $s_0=\lceil D/(b+2)\rceil$. At $z$ its determinant has order of vanishing at least $s_0-$ the rank of the minor, since by constant invertible row operations that many full rows vanish there. Its degree is at most $s_0 T$. By [Dvir–Kopparty–Saraf–Sudan, Lemma 8](https://arxiv.org/pdf/0901.2529v2#page=9) its average multiplicity on the uniform grid is at most $s_0T/q$. Hence $\mathbb E_z r_z\ge s_0(1-T/q)$. This proves (4). Requiring the entire minor to survive and bounding its vanishing probability would only give a useful estimate for $s_0T<q$. Counting lost dimensions avoids that extra factor.

For constant error, repeatedly remove $s_0$ distinct rows witnessing a nonzero such minor, until fewer than $D$ rows remain. At each $z$ keep in each group a maximal independent subset of its minor. Each group separately uses (1). Denote by $J$ the result for a random group and a random $z$. Its expected size is at least $s_0(1-T/q)$ and the expected sum of its error probabilities is at most $s_0\epsilon/(1-D/q)$. Concavity with weights proportional to the selected sizes gives
$$
 2t\ge s_0(1-T/q)\left(1-h_2\left(
                 \frac{\epsilon}{(1-D/q)(1-T/q)}\right)\right)    \tag{6}
$$
if the argument is below $1/2$. Thus for every fixed $\epsilon<1/2$, $L=o(q)$ and $b=o(q)$, one still obtains $t=\Omega_\epsilon(q/(b+2))$ by taking a sufficiently small fixed fraction of $q$ for $D$ when the degree condition holds there. The same proof works with a uniform slack below one in the product condition.

This degree assumption cannot be inferred just from the existence of interpolation. Even reduced polynomials can have total degree $b(q-1)$. A formal function such as $V^q$ agrees on the field with $V$ and has a different formal derivative. Formula (5) alone is insufficient. The rank transfer back to the actual grid is indispensable.

## 3. Pooling channels before powering, including high ambient degree

Here is a more specific attempt to evade the low-degree test by using a different pooled mask on each binary digit and each test power. Allow arbitrary functions $\phi_{u,h,j}:K^b\to K$, defined for the occupied binary digits $j$ of $h$, such that
$$
 \phi_{u,h,j}(\lambda V)=\lambda\phi_{u,h,j}(V),\qquad
 \phi_{u,h,j}(V+\gamma v(u))=\phi_{u,h,j}(V)+\gamma .
$$
Try moments $A_{u,h}(V)=\prod_{j\in\mathrm{bits}(h)}(u+\phi_{u,h,j}(V))^{2^j}$. One way to ensure consistency for a **single bit** is given below. The following obstruction allows still more general moments.

**Two-parameter test.** Suppose, for all $u,h$ in the test, there are functions $g_{u,h,l}$ with $g_{u,h,0}=1$ and
$$
 A_{u,h}(\lambda V+\gamma v(u))=
       \sum_{l=0}^h \lambda^l (u+\gamma)^{h-l}g_{u,h,l}(V)        \tag{7}
$$
as functions on the actual grid, including $\lambda=0$. These functions need not be polynomials of small degree in $V$. The example above satisfies (7) by expansion. Then
$$
       2t\ge \frac{\sum_{h\in H}(q-h)^2}{q(q-1)}
                                  - qh_2(\epsilon).               \tag{8}
$$
At $D=q/2$ the first term is exactly $(q+1)/6$ because $\sum_{h\in H}(q-h)^2=q(q^2-1)/6$. In particular $t\ge(q+1)/12$ for zero error and $t\ge(1/12-o(1))q$ for any $\epsilon=o(1)$. This bound is independent of the number of masks. It charges the actual right reply even if both its basis and its coding rule change at every query.

**Proof.** Comparing the coefficient of $\lambda$ at $V+c v(u)$ with the formula at $V$ after replacing $\gamma$ by $\gamma+\lambda c$, we get
$$
               g_{u,h,1}(V+c v(u))=g_{u,h,1}(V)+c.                \tag{9}
$$
Indeed both polynomials in $\lambda$ have degree $\le h<q$, and $h$ is odd. Choose any $\gamma\ne u$ to cancel $(u+\gamma)^{h-1}$. Thus $g_{u,h,1}$ is uniform for uniform $V$. There is no independence requirement between rows or columns.

Fix $V$, and use the grid of real addresses $(\gamma,\beta)=(\gamma,\lambda V)$ with $\gamma\in K$ and $\lambda\in K^\times$. For each $h$ let $m_h$ be the number of $u$ at which $g_{u,h,1}(V)\ne0$. Stack the following column vectors of length $q$ over **all** grid points to obtain long columns indexed by $h,k,j$:
$$
   \lambda^k\gamma^j M_{:,h}(\gamma,\lambda V),\qquad
   0\le k<q-h,\quad 0\le j<\min(m_h,q-h+1).                       \tag{10}
$$
Their joint rank is bounded from above by the sum of the individual grid-point ranks of $M$, by containment in the direct sum of the pointwise column spaces.

These long columns are linearly independent over $K$. In a nonzero relation take the smallest $k$ used. Equation (7) cancels the $\lambda^0$ term of (3), so all $\lambda$ powers in the putative relation range from $1$ to $q-1$. They are independent on $K^\times$. The coefficient at $\lambda^{k+1}$ must therefore satisfy, for every $u$,
$$
 \sum_{h} p_h(\gamma)(u+\gamma)^{h-1}g_{u,h,1}(V)=0,\qquad
                   \deg p_h<\min(m_h,q-h+1).
$$
Each summand has degree at most $q-1$ in $\gamma$, so we have formal identities. Take the smallest $h_0$ with $p_{h_0}\ne0$, divide by $(u+\gamma)^{h_0-1}$, then evaluate at $\gamma=u$. This forces at least $m_{h_0}$ distinct roots of a nonzero polynomial of degree less than $m_{h_0}$, a contradiction.

For a uniform $V$, $\mathbb E(q-m_h)=1$ by (9), so $\mathbb E\min(m_h,q-h+1)\ge q-h$. Each fixed nonzero $\lambda$ makes $\lambda V$ uniform. Dividing the expected column count in (10) by $q(q-1)$ and applying (2) proves (8). These many auxiliary evaluations are used for a proof, not sent by the client.

## 4. Actual left bits and the point of the test

**Symmetric pooling.** Take a power of two $r$ and $2r-1$ channels with nonzero $v_j(u)$, and let
$$
 \phi(V)=\left(\sigma_r\big(V_j/v_j(u):j\text{ selected}\big)\right)^{1/r}.
$$
Here $\sigma_r$ is the elementary symmetric polynomial and the root is the inverse of the Frobenius automorphism. The mixed coefficient at a product of $l$ variables after simultaneous translation by $c$ is $\binom{2r-1-l}{r-l}c^{r-l}$, zero in characteristic two for $0<l<r$, while $\binom{2r-1}r$ is odd. This parity is also the choice in [Ragavan, Lemma 6.29](https://hexagonmath.org/pdf/2612.01006v2#page=63). Hence (7) holds even if every digit uses its own such pool. Already for $r=2$ on at least three channels, the reduced polynomial for the square root has monomials of total degree $q$. Thus the first test can lose all its force.

**Frobenius consistency.** A claimed recipe on formal powers does not specify a bit unless consistency is checked. Set $A_{u,0}=1$ and use the construction on all $1\le h\le q-1$, indexing the bits cyclically modulo $m$. For each orbit of the multiplication-by-two permutation on positive exponents modulo $q-1$ (use $q-1$ for residue zero), choose the pools for one representative. Transport them by cyclic rotation of the digit positions. Use assignments invariant under the stabilizer of that representative, e.g. equal choices along each cycle of the stabilizer. This gives $A_{u,2h\bmod(q-1)}=A_{u,h}^2$ with the positive-residue convention. Thus the prescription
$$
  X(z)=\sum_{h=0}^{q-1}c_h z^h,\qquad P_X(u,V)=\sum_{h=0}^{q-1} c_h A_{u,h}(V)
$$
is binary linear. Indeed the coefficients of the reduced polynomial of a Boolean function obey the same cyclic squaring rule by uniqueness, so $P_X^2=P_X$. Applying the prescription to a traced monomial verifies exactly the moment formula in §1, including a short orbit. This permits much more than the special choice of one common $\phi$, which would just look up one shifted bit. Efficient public choices, e.g. pools indexed by binary necklaces, and direct field interpolation cost polynomial time and space in $q,b$.

**Communication verdict.** A server could supply all $q$ residual bits and obtain perfect correctness at the lengths of §1 with $t=q$. With these left moments, even an unrestricted right encoder and arbitrary decoder cannot reduce this below a constant times $q$ for vanishing error. This is a genuine obstacle to this attempted cheap replacement of the prefix. Neither (5) nor (7) is forced by the mere fact that a left answer has one bit. In particular, we have not ruled out high-degree left moments outside these identities, a different prefix permutation, or several rounds.
