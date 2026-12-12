# Two private evaluations of a streamed sparse sum

This is an auxiliary **two-server** protocol for a shared list with a private evaluation point. Within one pair the same input list of coefficients is available to both sites, possibly by computing its cells on demand. It converts a sparse list into short answers in time nearly linear in the list length up to a $2^{o(d)}$ multiplier. It never fills the ambient Walsh cube. This is what lets the [three-role construction](../outer/TRIANGLE.md) retain a sublinear online exponent.

The proof adapts [Ball, Podolskii and Prior, Sections 4–6](https://arxiv.org/abs/2612.15483), [the Wang binary cuts as recorded in our archive](../../apir-bpp-revision/RESULT.md), and the archived [public frequencies and formal evaluator](../../apir-bpp-revision/PROTOCOL.md). Here we can choose a large **working ring** before seeing data, use one correlation modulus and restrict the dynamics to the descendants of a single incoming support. The result is for ordinary bit algorithms.

## 1. Interface

Let $a=\lceil\log_2(d+2)\rceil$ and $m=\lceil d/a\rceil$. The client has $v\in\{0,1\}^h$, with $h=\operatorname{poly}(d)$. The desired value is
$$
                 F(v)=\sum_\nu A_\nu \chi_{T_\nu}(v),
   \qquad \chi_T(v)=(-1)^{\sum_{j\in T}v_j},\quad |T_\nu|\le m.
$$
Frequencies may repeat. The list, indexed without knowing $v$, can have many terms. The server can stream it or regenerate it locally. The allowed public parameters may include a common address known to both servers. Require the same recipe at the two sites within this pair. There is no requirement that another pair know the list. Coefficients are in the odd ring below. For a bounded integer application, assume an integer $B=\operatorname{poly}(d)$ and $|F(v)|\le 4^d6^d2^B$ on the intended inputs, with the Walsh representation valid modulo the working modulus.

There is a deterministic uniform construction with the following properties for fixed public sizes.

* The client's coins are fair bits. Every realization is correct, and the complete marginal at each of the two sites is identical for all $v$. One round, no computational assumption.
* Each upload, each reply, the number of coin flips and client work are bounded by $2^{O(a^2)}$ bits or bit operations. No factor depending on the list length is included in the online client work.
* Server work, apart from enumerating and furnishing the terms, is $2^{O(m+a^2)}$ per term and a one-time $2^{O(a^2)}$ setup. Here and below a public deterministic computation can be repeated online and is counted. Scratch is not persistent storage. The size of the output table at either site is independent of the number of input terms.

For a bounded prefix of $d$ an uncompressed list protocol in the application suffices. Equivalently for the abstract interface, enumerate all $2^h$ input values locally and return all function values with an empty query in that bounded prefix.

## 2. An explicit scalar moment with one residue modulus

Take $R=4m+3$, $b=4\lceil\log_2(R+1)\rceil$, $d_0=\lfloor b/256\rfloor$. Assume $d_0\ge1$ and $m\ge2b$. We first find $\omega\in[0,R)^b$ such that on every fiber of $\sum_i\omega_i q_i\bmod R$, $q\in\{0,1\}^b$, the low Walsh matrix $V_j$ has full row rank over $\mathbb Q$. Its rows are the characters indexed by subsets of size at most $d_0$ and its columns are the points in residue $j$.

Here is a short existence proof. With $H$ rows we have $H\le2^{b/24}$ by the binary entropy bound. Put $G_j=V_j V_j^\top$. For uniform $\omega$, two distinct nonzero Boolean vectors have independent uniform subset sums even for composite $R$, since they have a two-coordinate minor $\pm1$. For each pair of characters the contribution from the origin is deterministic, and the other points are pairwise independent. Summing variances over $j$ gives $(2^b-1)(1-1/R)$ per entry. The squared bias from the origin contributes $1-1/R$ per entry relative to the target $(2^b/R)I$. Hence
$$
 \mathbb E\sum_j\|G_j-(2^b/R)I\|_F^2
       =H^2 2^b(1-1/R)<(2^b/R)^2 .
$$
One choice has every $G_j$ nonsingular. Find it by scanning at most $R^b=2^{O(a^2)}$ choices and checking the small integer matrices by elimination. Let $\Delta=\prod_j\det G_j$. It is positive with $\operatorname{poly}(d)$ bits by the row norm bound. Use
$$
 \mathcal M=1+2^{B+10d+4}\,R!\,\Delta,\qquad
 \mathcal R=\mathbb Z/\mathcal M .
$$
All factors in the added product are units. This modulus need not be prime. In particular, the mass $\sigma_j=V_j^\top G_j^{-1}e_\varnothing$ is defined on the fiber in $\mathcal R$, has total mass one, and gives the same low-degree moments on all residues. Indeed its nonconstant character moments through degree $d_0$ are zero. These are algebraic weights, never sampled.

For any active $t\in[2b,m]$ use
$$
 k=\lfloor t/(2b)\rfloor,\quad B_0=kb,\quad s=2B_0,\quad
                      l=k(d_0+1)-1 .
$$
Then $s\le t$, $l+1\ge t/1024$, $1\le l<B_0$. For each $2l\le D\le3m$ we require a sign form $z(\xi)=\sum_{j=1}^s\theta_j(-1)^{\xi_j}$ and weights $\mu_D$ on $\{0,1\}^s$ with
$$
 \sum_\xi\mu_D(\xi) z(\xi)^D=1,
 \qquad
 \sum_\xi\mu_D(\xi)Q(\xi)z(\xi)^e=0
      \quad(\deg Q\le l,\ 0\le e<D-l).                         \tag{1}
$$

Take $k$ blocks of $b$ raw bits. For $0\le r<R$ average the products of the $\sigma_{j_u}$ over all residue tuples summing to $r\bmod R$, with multiplier $R^{1-k}$. The moment of every monomial of degree at most $l$ is independent of $r$. In at least one block its degree is at most $d_0$, so use the common moment there and sum all other residues freely.

Let $W$ be the sum of the $k$ raw subset sums as **ordinary nonnegative integers**. On this support $0\le (W-r)/R<B_0$ is integral. Append $B_0$ carry bits drawn with equal algebraic weights over the layer of that weight. Call the resulting mass $\nu_r$. The form coefficients are the repeated $\omega$ and $B_0$ copies of $-R$, so $z=c-2r$ on the support, $c=\sum_j\theta_j$. A monomial involving $u$ specified carry bits is averaged by multiplying its raw part by
$$
          \binom{(W-r)/R}{u}/\binom{B_0}{u}.
$$
All required denominators divide products of factors of $R!$. The expression is polynomial of total degree at most $u$ in the raw bits and $r$. Thus the $\nu_r$-moment of every degree-$l$ test is polynomial of degree at most $l$ in $r$. Taking
$$
             \mu_D=\sum_{r=0}^D
       \frac{(-1)^{D-r}\binom Dr}{(-2)^D D!}\nu_r
$$
proves (1) by a finite difference. Here $D<R$. Each weight can be evaluated without summing all residue tuples. At a specified cube point its raw bits pin all the residues and $r$, and one tests the carry weight. This is polynomial in $d,B$. Here the working modulus is under our control. One can invert every Gram determinant by extended Euclid and use adjugates, computed over the integers by polynomial-time determinant algorithms. This also works when some elimination pivot in the working ring is a nonunit.

## 3. Actual fair queries

Let $J_*=2048a$. Initially one site (raw) has a uniform $\alpha\in\{0,1\}^h$, the other (translated) $u=v+\alpha$ in the Boolean group. The hidden variables $x$ begin as the $h$ bits of $\alpha$. In a pass with $h_j$ existing labels put $P_j=h h_j$ and choose $w_j=\lceil\log_2(2P_j+1)\rceil$, $M_j=2^{w_j}$. For **all** positions $i\in[h]$ and existing labels $\gamma$, use independent uniform $w_j$-bit pads $\beta_{i,\gamma}$ and transmit respectively
$$
          \beta_{i,\gamma},\qquad
          y_{i,\gamma}=\beta_{i,\gamma}+(-1)^{u_i}x_\gamma\bmod M_j.
$$
Choose $c_j$ as the least element of $[0,2P_j]$ outside all $\beta$ and $\beta+1\bmod M_j$ for this pass. The cut exists. For $L_c(z)=z+M_j[z<c]$ the integer identity
$$
 L_{c_j}(y_{i,\gamma})=L_{c_j}(\beta_{i,\gamma})+(-1)^{u_i}x_\gamma
$$
includes both wrap directions. The only forbidden transitions for $\pm1$ start at $c$ or $c-1$. Add as labels every bit of each pad and the bit $[\beta_{i,\gamma}<c_j]$. Thus $h_{j+1}=h_j+(w_j+1)P_j$, and the lifted raw pad is a linear form $B_{i,\gamma}(X)$ on the new labels. A zero-length input may simply use one unused bit.

Generate all $J_*$ passes unconditionally. For any $v$ the map from the raw tuple to the translated tuple is bijective. From $u$ recover $\alpha$, then invert each translation, recompute that pass's cut and flags, and continue. Hence both entire names are uniform on their respective bit strings. The raw server can compute the flags. The translated server tries every possible current cut and never learns a chosen cut. This uses no non-dyadic random source and has no failure tapes.

## 4. Removing positions from one incoming frequency

For one $T$ start with the contribution
$$
    \chi_T(u)\, C(X),\qquad C(X)=A_T\prod_{i\in T}(1-2X_i).
$$
A descendant has the same form with a smaller support and a new *formal* polynomial in the hidden labels. Let $t=|T|$. If $t<2b$ leave it at the raw site as a terminal summand. Otherwise take the first $s$ positions supplied by Section 2 as a list $I$ and let $T'=T\setminus I$. Write $\eta=u_I$. The moment parameters in this pass use $t$. For $\tau\in\{0,1\}^s$, define for every old label
$$
  Y^\tau_\gamma(c)=\sum_{j=1}^s\theta_j(-1)^{\tau_j}L_c(y_{I_j,\gamma}),
  \qquad
  V^\tau_\gamma(X)=\sum_{j=1}^s\theta_j(-1)^{\tau_j}B_{I_j,\gamma}(X).
$$
On the true cut and labels, $Y^\tau=z(\eta+\tau)x+V^\tau(x)$.

For an ordinary homogeneous component $C_f$ of degree $f$, set $D=f+2l$. Use the univariate flat extension
$$
 \sum_{k=l+1}^{2l+1}\binom{2l+1}{k}y^k(1-y)^{2l+1-k}
   =\sum_{r=0}^l(A_r+B_r y)(y^2-y)^r .
$$
The coefficients on the right exist over the integers by monic division. The left side agrees with the bit through order $l$ at either Boolean center, by the two binomial tails. Multiply one copy per occurrence, retain total index at most $l$, and homogenize to degree $D$ using $z$. Denote the resulting linear operator on the coefficients of $C_f$ by $P_f[C]\,(z;Y)$. Discarded terms vanish through order $l$ at all Boolean centers, even for repeated occurrences. Hence on the true bits
$$
 P_f[C]\,(z;zx+V)=z^D C_f(x)
       +\sum_{|\nu|>l} g_\nu(x)V^\nu z^{D-|\nu|}.
$$
This is a polynomial identity, valid even at $z=0$. It assumes the center is Boolean only for this assertion about the jets.

The translated site adds to the accumulator for this pass and trial cut $c$
$$
  G_c=\chi_T(u)\sum_{\tau,f}\mu_D(\eta+\tau)
                  P_f[C]\,(z(\eta+\tau);Y^\tau(c)).
$$
Every trial is computed from the local name. For each $J\subseteq[s]$ define the formal child polynomial
$$
  H_J(X)=2^{-s}\sum_{\xi,\tau,f}\chi_{[s]\setminus J}(\xi)\,
   \mu_D(\xi+\tau)
   P_f[C]\big(z(\xi+\tau);z(\xi+\tau)X_{\rm old}+V^\tau(X)\big).
$$
Here a character of a bit tuple is the parity sign. $D=f+2l$ depends on $f$ in each sum. The coefficients are determined by the public recipe and server list alone. On honest labels, these are the Walsh coefficients in the variable $\xi$ of the translated expression with $\chi_{T'}(u)$ removed, with the raw labels fixed. The leading terms give $C(x)$ at $J=[s]$ and zero elsewhere by (1). For every error term fix $\tau$ and change variables to $\xi+\tau$. The only test on this variable apart from $\mu_D z^{D-|\nu|}$ is the sign character of $[s]\setminus J$ up to a constant. If its degree is at most $l$, (1) kills it. This proves on every honest tape
$$
   \chi_T(u) C(x)=G_{c_j}
         -\sum_{|J|\le s-l-1}
                \chi_{T'\cup I_J}(u)\,H_J(x).
$$
Continue with **negative** child polynomials. Their degree increases by at most $2l$, and the support drops by at least $l+1\ge t/1024$. Hence along a path $\sum(l+1)\le m$, $\sum t\le1024m$, and every $D\le3m$. Even a last evaluation of $G_c$ can be charged this way by deleting all $s$ positions for accounting. The pass budget suffices since $(1-1/1024)^{2048a}m<1$. No Boolean relation is applied to the child polynomials at virtual inputs. Only evaluations at the actual raw bits use the discarded-jet identity.

## 5. Width, evaluation time and uniformity

The translated answer has $\sum_{j<J_*}(2P_j+1)$ scalars, one per pass and current trial cut, summed over the entire input. The raw answer has $\sum_{r<2b}\binom hr$ scalars, one per terminal support, formed by summing its coefficients on the actual raw bits. The client knows every cut and $u$, so it adds the chosen accumulators and all terminal coefficients times their known signs. Each query uses $h+\sum_{j<J_*}w_jP_j$ bits. All lengths are worst-case. To see their scale, $\log h=O(a)$, $\log h_j=O((j+1)a)$ and $w_j=O(a^2)$ by the displayed label recurrence for $j=O(a)$. This follows inductively since the logarithm of $1+(w_j+1)h$ is $O(a)$ throughout. Also $2b=O(a)$. The scalars are spelled in $\lceil\log_2\mathcal M\rceil=\operatorname{poly}(d)$ bits. The client can generate the labels and cuts, list terminals and reconstruct in $2^{O(a^2)}$ bit time. It never visits the coefficient stream.

Here are the computational details that prevent a hidden exponential in the stream bound. Start a recursion at each **present** frequency. Each descendant has a named parent on that path. To evaluate its polynomial on arbitrary inputs, recursively evaluate the parent in the definition of $H_J$. No scan of possible other parents, all frequencies or all monomials in the label alphabet is necessary. To evaluate all $P_f[C]$ at one argument in one parent call, substitute for old label $\gamma$ the expression
$$
        Z\sum_{r=0}^l(A_r z+B_rY_\gamma)
                       (Y_\gamma^2-zY_\gamma)^r E^r
$$
in the commutative coefficient algebra extended by $Z,E$ modulo $Z^{3m+1},E^{l+1}$. A coefficient $[Z^f E^e]$ selects degree $f$ and total index $e$. Multiply by $z^{2(l-e)}$ and sum over $e\le l$, giving the required homogenization. Since the current $z$ depends on the support and the signs only, all $f$ use the same substitution. Multiply by their own $\mu_{f+2l}$ after extraction. This works with arbitrary virtual inputs and over a composite modulus. It implements algebraic evaluation, without division by $z$ or a hidden variable.

There are $O(a)$ levels of nested algebras, each with two truncation lengths $O(m+1)$. Even dense multiplication in these auxiliary arrays takes $2^{O(a^2)}$ time. There are at most $2^{O(m+a^2)}$ path descriptions per input term, since at a pass $O(t)$ bits encode the child, point and shift, $\sum t=O(m)$, and there are $O(a)$ passes. For a chosen path, evaluating from its last node back up to the root also needs at most $2^{O(m+a^2)}$ recursive calls by the same accounting, with degree and index loops costing at most $(3m+1)^{O(a)}$. The trials for a translated accumulator multiply the bound by at most $2^{O(a^2)}$ once. Each invocation can form a full array of input labels, perform base-ring arithmetic and compute its weights within $2^{O(a^2)}$ nonrecursive work. Multiplication of these bounds gives $2^{O(m+a^2)}$ per present term.

All recipes are generated using integer operations with polynomially many bits in $d$ for the public scalars, by the bounds on $G_j$, $R!$, the flat polynomial and $\mathcal M$. Intermediate masked-register integers have $O(a^2)$ bits, with larger products formed in the ring. For sizes $d$ well below the global logarithm of the data size, one can instead run the direct, uncompressed base protocol on chunks with $4^d\le2^{O((\log\log n)^2)}$, or use the padding rule stated in [storage](../storage/STORAGE.md). In particular there is no need to assume that a tiny chunk can work on a global $B$-bit record in time polynomial in its own dimension.
