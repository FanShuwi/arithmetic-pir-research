# A single exact terminal pass on an entire public block set

This is the strongest upper result in this checkpoint. The main change is the terminal pass below. It can use a native point chosen **after** a complete logical bit message is specified. No mask used for privacy has a distribution depending on that point. The large point set is paid for in the logical address length. Repeated interpolation nodes inside a product need no divisions.

## 1. Tradeoff

Write $n=\lceil\log_2 N\rceil$, $a=\lceil\log_2(n+2)\rceil$. Let $P=P(n)\ge2$ be a deterministic polynomial-time computable integer, $\log P=o(a)$. A constant $P$ is allowed. The field promise is
$$
        F=\mathbb F_{p^e},\qquad p\le N,\qquad e\ge \lceil 2^{n/P}\rceil .
$$
The circuit has neither a field description nor a promise witness. On this class there are uniform, polynomial-size, one-round, replicated two-server protocols with the following **worst-case** lengths in native field coordinates. The error bound holds separately at every database and every index. The variation distances are maxima over all pairs of indices for each site's complete query.

| Guarantee | Two uploads | Two replies | Error | Left TV | Right TV |
|---|---|---|---:|---:|---:|
| Hide encoder failure | $2,2$ | $W,W$ | $\le2^{-N}$ | 0 | 0 |
| Explicit block on failure | $U,U$ | $W,W$ | 0 | $\le2^{-N}$ | 0 |
| Degree balance on $\lceil2^{n/P}\rceil\le e\le E$ | $U,U$ | $W,W$ | 0 | 0 | 0 |
| Degree balance on $r\mid e$ | $U,U$ | $W,W$ | 0 | 0 | 0 |

Here $U=\max(2,\lceil\log_2\lceil N/W\rceil\rceil)$, with the improvement of [MARKERS.md](MARKERS.md) applied. On a narrower prime window $p_0\le p\le N$ replace the base 2 in this formula by the prescribed prime $p_0$. Any every-seed protocol with a common answer circuit on this promise needs $p_0^U W\ge N$ when that prime occurs, even without privacy. The two-coordinate floor pays for ordinary packing.

Also $E\ge4N$ is any fixed polynomial upper bound, and $r\ge\lceil2^{n/P}\rceil$ may be any polynomially bounded public integer generated from $N$ in polynomial time. The last two rows are separate, narrower promises. On $e>E$ the third protocol still has zero error and both TVs at most $2^{-N}$. The bounds apply past a finite initial segment, where full download with constant queries can be used. Every nonzero error bound comes from a target-independent encoding event. In particular the **first** row is not an every-seed result.

For absolute constants one can use
$$
 L=\max(P,L_0),\quad \ell=\lceil\log_2(2L)\rceil,\quad
 m=L^2,\quad H_* =3m,\quad t_*=4096\ell,
 \qquad W=H_*\sum_{j<t_*}\binom mj .
$$
Take $L_0$ sufficiently large and $\binom mj=0$ above $m$. Thus the first row has
$$
       \boxed{\log_2 C=O(\log^2(2P))} ,
$$
and all three every-seed rows have $\log_2 C=O(a+\log^2(2P))$. Two useful regimes follow.

* On $p\le N,\ e\ge N^\epsilon$ for any fixed $\epsilon>0$, choose $1/P<\epsilon$. The first row has **constant communication**, with constants depending on $\epsilon$. This includes the region far below degree $N$. The zero-error rows cost $O_\epsilon(\log N)$ elements. If the promise includes characteristic two, the all-zero-tape argument of [BALANCE.md](BALANCE.md) makes this order sharp for every-seed correctness, without using privacy.
* At $P=a^2$, the first row gives $O((\log a)^2)$ log communication. Each zero-error row has $O(a)$ log communication on its stated promise.
* This improves the $O(a\log(2P))$ log cost of [the preliminary tradeoff](PACKED.md). The [archived relaxed all-field result](../../apir-relaxed-ais-round/RESULT.md) gives $O(a^2)$, and its direct one-mask packing already gives constant communication at degree at least $N$ with a small failure probability. These comparisons are with specific constructions. The first row does not settle the worst case over all fields. No unqualified priority claim is made.

The proof has three parts. A first stage leaves few active **large** blocks, an exact terminal pass handles a whole residual block set at once, and a native-encoding step accounts for every input and every branch of the arithmetic circuit. The proofs of [SLOTS.md](SLOTS.md) and [LONG.md](LONG.md) are used for the first stage. We give the two-alphabet extension here. The scalar BPP moment lemma and the small-characteristic digit lemma of [GAP.md](GAP.md) are not needed for this bound.

## 2. Terminal identity

Suppose a summand has the form
$$
             f(u_S)\prod_{i=1}^H X_{\gamma_i},\quad 1\le H\le H_* .
$$
Here $u_S$ is a restriction of the first site's public string to a set $S$ of blocks. The $X_\gamma$ are actual bits known to the second site. Repeated occurrences are allowed. The table $f(c)$, $c\in\mathcal C_S$, is a public recipe for native linear combinations of the database, independent of both sites' masks. In particular it need not be known to the client. Both sites hold the entire database. A summand of degree zero is sent straight to the first accumulator.

Take any distinct native nodes $z_c$ for this table, known to both sites and the client. Write $M=|\mathcal C_S|$, $z=z_{u_S}$, and compute $f(c)=\sum_{\nu<M} f_\nu z_c^\nu$ by interpolation in the native field. The symbols $f_\nu$ are linear forms with coefficients depending on the nodes. Include in the second query independent uniform prime pads $\beta_{S,c,\gamma}$ for every needed triple. Include in the first query the coordinatewise translates
$$
               Y_{S,c,\gamma}=\beta_{S,c,\gamma}+[u_S=c]X_\gamma
                   \quad\text{in }\mathbb F_p .
$$
The same table of queried pads is reused across all summands, all occurrences and all database columns. Each endpoint receives just its version. The nodes have no part in generating these logical tables.

Work in $F[Z]/(Z^M)$ and put
$$
 B_\gamma(Z)=\sum_c \beta_{S,c,\gamma}\sum_{j<M}z_c^j Z^j,\qquad
 L_\gamma(Z)=\sum_c Y_{S,c,\gamma}\sum_{j<M}z_c^j Z^j.
$$
In this ring $L_\gamma=B_\gamma+X_\gamma/(1-zZ)$. The inverse here is the finite geometric sum, valid also at zero. Let $\mathcal L_f(A)=\sum_{\nu<M} f_\nu [Z^\nu]A$. This functional acts only on expressions independent of the database. The first site adds to its **one** accumulator the quantity
$$
               \mathcal L_f\left((1-zZ)^{H-1}\prod_i L_{\gamma_i}\right).
$$
The second site computes a polynomial in a **formal** $T$ given by
$$
 R_f(T)=\mathcal L_f\left(
       \sum_{\emptyset\ne I\subseteq[H]}(1-TZ)^{|I|-1}
        \prod_{i\in I} B_{\gamma_i}\prod_{i\notin I}X_{\gamma_i}
                            \right).
$$
It adds its coefficients to the common list for $S$, padded to $H_*$ entries. The degree is at most $H-1$. No value of $u_S$ is needed at this endpoint. The client subtracts the resulting list evaluated at $z$ from the first contribution. Indeed the empty selection of pads contributes
$$
          \mathcal L_f((1-zZ)^{-1})\prod_iX_{\gamma_i}
                       =f(u_S)\prod_i X_{\gamma_i}
$$
and every nonempty selection contributes exactly its term of $R_f(z)$. Signs and multiplicities are ordinary field operations. The derivation is an identity on raw honest inputs even in characteristic two, for $H\ge p$, at zero nodes, with a single node, and at repeated labels. The only field inversions in constructing coefficients are of differences of distinct **table** nodes, or pivots in the equivalent Vandermonde solve. No input index, database element or raw mask is inverted.

One may sum over every physical frequency, every old word and every database column before transmitting. For a fixed $S$, the same $z$ is used for all summands. The first accumulator also includes all earlier publicly evaluated contributions. The client thus uses only one first-site scalar and at most $W$ second-site scalars. Both sites pad to $W$. This is compression of the readout by an additional private query component. Each accumulated answer is a native linear form.

A direct implementation never enumerates $M^H$ tuples. Multiply truncated arrays of length $M$ over a second coefficient variable of degree $O(H)$. For instance, start from a pair of products $U=\prod(X_i+(1-TZ)B_i)$, $V=\prod X_i$ and maintain the polynomial $(U-V)/(1-TZ)$ by telescoping one factor at a time. Equivalently expand the $2^H-1$ subsets as displayed, which fits our parameters. Interpolating the $f_\nu$ by a cubic-size linear solve also suffices. Even a fresh such computation per summand has polynomial cost in $M,H,2^H,N$. No hidden cost in the extension degree occurs.

## 3. One early epoch suffices

### Actual public characters and the two alphabets

Use the alphabet size $q=2$ for odd $p$, $q=3$ for $p=2$. For a public alphabet of size $q$ use the group $G=(\mathbb Z/q)^n$ and zero-pad the database. This uses at most $3^n=\mathrm{poly}(N)$ positions. Let $K=\mathbb F_p$ if $q=2$, $K=\mathbb F_4$ if $q=3$. Fix an element $\omega$ of order $q$ in $K$. Characters are $\chi_T(u)=\omega^{T\cdot u}$. They form an invertible Fourier transform because $q$ is a unit. To avoid any implicit embedding of $\mathbb F_4$, carry out the construction first for each **unit column** in $K$. Take the constant-coordinate projection to $\mathbb F_p$ fixing 1 before using its coefficients on arbitrary native data. A projected identity on all unit columns is exactly a native database-linear identity. All operations on elements of $K$ at the endpoints can be done with known bits.

Take $\alpha$ uniform in $G$ and $u=i-\alpha$. The second string starts with $\alpha$, the first with $u$. Partition the $n$ positions into $m$ consecutive blocks of size at most $\lceil n/m\rceil$. For a physical $T$, write $t$ for the number of blocks on which $T\ne0$. Begin with the Fourier expansion at $i$. Each $\chi_T(\alpha)$ is the product of $t$ factors, one per nonzero block. Each factor is a linear combination over $K$ of the indicators $[T_B\cdot\alpha_B=c]$ for $c\in\mathbb Z/q$. Use these actual bits as the initial hidden labels for all local block frequencies and expand. Terms now have the form
$$
              A\chi_T(u)\prod_{i=1}^H X_{\gamma_i},
              \qquad H\le m.
$$
The coefficient $A$ is independent of the seed. There is no extension-coordinate expansion of an input record.

### The local decrease

Let $t\ge t_*$ and $H>0$. Set $d=\lfloor t/(2048\ell)\rfloor$, $d'=(q-1)d$, $h=\lceil\log_2(H+1)\rceil$, $R=5h(d'+1)$. With $H\le H_*$, $h\le4\ell$. Use $R$ primary and $d'+2d$ auxiliary variables $v_j\in\langle\omega\rangle$. When $q=2$, use one distinct active block per variable, taking $v_j=\chi_{T_B}(u)$ with zero outside the block. When $q=3$, use **two** distinct active blocks $B,C$ per variable and $v_j=\chi_{T_B-T_C}(u)$. Use disjoint blocks throughout. The choices can be the first available blocks in order. The count fits since
$$
               2(R+d'+2d)\le t\qquad(t\ge4096\ell).
$$
Indeed $d\ge2,\ R\le50\ell d$. For either alphabet, multiplying $\chi_T$ by $v_j^k$, $k\not\equiv0\bmod q$, kills at least one previously nonzero block, without introducing any new one. In the ternary alphabet the two multipliers on the paired frequencies are $1+k,1-k$, exactly one zero.

The following weighted words over $K$ exist. They have length $H$, letters in $[R]$ or a blank, at most $d'$ blanks. The total weight is one. For every nonempty partial specification of nonblank letters with at most $d$ nonzero multiplicities modulo $q$, the sum of weights of all extensions is zero.

For the binary alphabet this is [LONG.md, equation (2)](LONG.md). For precision in the ternary case, use exactly the detector lemma there on the $q$-point grid with point total degree at most $d'$. Its proof uses only the following facts. On the reserved $h$ coordinates one can choose two values per coordinate including the actual point and obtain $2^h>H$ distinct nonzero affine values over an infinite scalar extension. A fresh common coordinate of two endpoints can be changed to a different value by a pulse which is zero at both old endpoints and one at the pivot. Subtracting two frozen restrictions drops total degree. The perturbation parameters are still Boolean, with the alternating-difference identity valid in all characteristics. These arguments do not require a group operation preserving the Boolean subgrid. The hypothesis is imposed at all grid points. The proof thus goes through with $5h(d'+1)$ coordinates for this grid and point degree $d'$.

Apply duality to the uniform average with all slots equal to 1. At a point $v$ use the basis $1,1-v_j^{-1}Z_j$ of affine functions in the grid variables $Z_j$. Only detecting slots can produce blanks. Average over coordinatewise multiplication by any grid point, transforming the slots contragrediently. The averages exist since $q$ is invertible. To test a marginal, extract the coefficient of $Z_j$ in each slot whose letter $j$ is specified, and the constant term in the other slots. Multiply by the point character $\prod_j v_j^{k_j\bmod q}$, with $k_j$ the indicated multiplicities. Its degree is at most $(q-1)d=d'$. The extracted inverse powers cancel it, up to sign. On the all-constant slots the test is zero. The entirely constant test gives normalization. This proves consistency of the finite system of weighted words and allows uniform solution by elimination over $K$.

In each pass and for every old bit label, use fresh independent uniform masks in $K$ indexed by **all** single-block or block-pair characters of the indicated type, including those ignored on a particular term. Where a chosen variable is $v_j$, the first endpoint receives the spelling of
$$
       Y_{j,\gamma}=\beta_{j,\gamma}+v_j^{-1}X_\gamma,
$$
and the second receives the spelling of the raw mask. Actual new raw-mask bits become the new labels, and every earlier label survives. For an occurrence assigned letter $j$, the first endpoint uses $v_jY_{j,\gamma}=X_\gamma+v_j\beta_{j,\gamma}$. For the $k\le d'$ blanks use the [slot polynomial](SLOTS.md) on $k+2d$ of the auxiliary variables, with their own masked vectors. Use 1 if there is no blank. Multiply and add with the word weights, the old $A$, and $\chi_T(u)$. Include the projection of this contribution in the first accumulator.

At true bits the auxiliary polynomial gives the product of the blank entries plus terms involving more than $d$ distinct auxiliary variables, each to the first power. These latter terms always delete $d+1$ or more blocks. In the former product, expand by the set of nonblank occurrences using a pad instead of a center. For fixed nonempty such set and fixed letters there the coefficient outside the sign variables and word weights is exactly the product of those pads times all other centers. It is independent of the extension of the partial word. Thus the word equations annihilate every term using at most $d$ nonzero exponents modulo $q$. The completely unperturbed term is the original product. The two types of variables use disjoint block sets.

Retain the negative of the remaining terms, whose physical frequencies now each have at most $t-d-1$ active blocks. To do this formally one may expand the first polynomial on substitution $Y=\beta+v^{-1}X$, collecting the powers of each $v_j$ modulo $q$. Discard the indicated high-support coefficients using the **true-value** identity. No flatness on arbitrary virtual inputs is asserted. All retained coefficients are polynomials in the old letters and bits of the raw masks with no unknown public arguments left. A word with $k$ blanks uses at most $H-k+k+2d=H+2d$ factors after the masks are rewritten as linear forms in their spelling bits. This handles repeated occurrences and zero coefficients without any degree truncation on the retained polynomial. The next stage acts on this actual representative.

### Number of stages and remaining tables

Across a path, $\sum(d+1)\le m$ because the grid is **never split**. Including a last public evaluation with a fictitious such drop gives $H\le3m$. With $J=16384\ell^2$ simultaneous passes, every surviving frequency has $t<t_*$ since otherwise its count is at most $m\exp(-J/(2048\ell))<1$. Inactive terms are copied. Terms with no hidden factors go entirely into the first accumulator.

For a residual frequency $T$ take $S$ to be its set of active blocks. At fixed public assignment $c$ on $S$, take $f(c)$ to be the projected column contribution $A\chi_T(c)$ applied to the native record. The hidden product is a product of prime bits, so projection commutes with taking this product out. Equivalently sum all such projected contributions over the original columns first. We are now exactly in Section 2. Use a single common node list for each $S$, even when the originating terms use many different frequencies. This accounts for the binomial factor in $W$. In particular no table index $c$ is received separately in the answer. The case $S=\varnothing$ uses one table entry.


## 4. Communication, generation, honesty

The construction starts with ideal independent uniform symbols, all of which can be indexed by one mixed-radix integer. On each target the second logical address is the raw tape. The first is a permutation of the whole symbol tape. Recover $\alpha$ from $i,u$, then invert the earlier mask translations using previously recovered bits, and finally invert the table translations using the same history. All public spellings and deterministic padding preserve this exact one-site privacy. For any such tape, summing the telescoping identities from Section 3 with the subtraction in Section 2 gives the desired record. The first and second answer maps can be placed in a common deterministic circuit with an uploaded role bit.

Write $b=\lceil n/m\rceil$. Initial labels number at most $mq^{b+1}$. Each pass multiplies the number of stored labels by at most $1+O(m^2 q^{2b}(n+1))$, including all raw spelling bits. The final table masks multiply it by at most $1+O((n+1)W q^{t_* b})$. Initial public coordinates, role, and all work bits used **as messages** are included before padding. Hence the maximum padded bit length $Q$ on either side, over all primes $p\le N$, may satisfy
$$
 \log_2 Q=O\!\left((n/L^2)\ell^2+(a+\ell)\ell^2\right)
                     \le n/(2P).
$$
We increase $Q$ to at least $16n$ and include any $n+2$ extra fair-sampler bits below. A sufficiently large absolute $L_0$ absorbs the first term, the other is $n^{o(1)}$. There is room for rounding. In particular $Q$ itself is polynomial in $N$. A uniform generator can check these integer caps and apply a literal protocol on the finite exceptional prefix.

The early local weight and tensor systems have at most $2^{O(m\log(m+1))}$ entries up to an absolute constant in the exponent. At one old word one need search only the local $O(m)$ probes and $H$ labels, with at most $n+1$ bit terms per mask. Full monomial and Fourier expansion costs $2^{O(m(\ell+a))}$ up to a polynomial factor in $n$. The product of these bounds over $J$ steps is $2^{n^{o(1)}}$. The true spelling dictionaries need be listed once. There is no $H$-fold Cartesian product of full dictionaries. The terminal table has size $M\le q^{t_* b}\le\mathrm{poly}(N)$. Section 2 bounds generation and computation per retained term, including on all $N$ columns. The initial loop over $q^n$ frequencies, the prime list through $N$, finite-algebra arithmetic on public bits, expansion and recording of the resulting native gates therefore take $\mathrm{poly}(N)$ time and gates.

### Native compilation

Use the modes of [PACKED.md, Compiling to native messages](PACKED.md), [BALANCE.md](BALANCE.md), and [FAIR.md](FAIR.md). We spell out the dependence on the chosen native sample, since it matters here. On the ordinary logical edges let $g$ be the independently chosen element of degree at least $Q$. Pack each padded logical string $b_j$ as $(g,\sum_{0\le j<Q} b_j g^j)$ and Moore-unpack it as in [PACKED.md](PACKED.md). For the table nodes now encode the local public symbol assignments $c$ by their distinct fixed-length bit strings of length at most $2n$. Use the same powers of $g$ to encode those strings as $z_c$. Independence of $1,g,\ldots,g^{Q-1}$ proves distinctness. Both servers and the client can compute the whole list. Only the first site and the client know the selected point. This is the reason there is **no** factor $[F:\mathbb F_p]$ or auxiliary coordinate factor in $W$. All of the locally interpolated coefficients and the reply are native elements. The earlier Fourier-mask operations need no $g$ at all.

All applications of the encoding lemmas are valid conditional on any such $g$ because the **logical query map is independent of $g$** and recovery works for every $g$ passing the test. The logical answer circuit is allowed this public argument here because it is present on every ordinary packed query. At an ordinary all-zero raw tape the second polynomial is zero for every summand. The ordinary first answer alone recovers the symbol. This supplies an anchor for the last two rows, with the raw logical name independent of the target. For the first two rows, an independent uniform ordinal of size $M_0$ for the symbol tape can be drawn by a capped fair tape as in [FAIR.md](FAIR.md), increasing its power-of-two range to at least $2^{N+16n+2}M_0$ so that the failure probability satisfies the stronger hypothesis of [BALANCE.md](BALANCE.md). The logical seed and this finite-lift test are independent of the native samples and of the target.

* For the first two rows use $N+3$ native samples and the first passing one. The combined failure probability is at most $2^{-N}$ by the union bounds of [PACKED.md](PACKED.md). The first row sends identical markers on failure and returns a default value. The second sends the requested record block explicitly to the first site then, and a fixed block marker to the second. The server returns the entire block with padding and the client uses the offset within the block. The complete ordinary marginals are independent of the target, including $g$. This proves the table's separate claims for each error and TV.
* For the last two rows use [the anchor schedule](ANCHOR.md) with one sample of degree threshold $Q'$ and an independent orientation coin. First make the logical tape dyadic, retaining one designated unmodified anchor. The outer schedule on the bounded interval uses divisor inversion and the schedule on multiples uses least common multiples. Every replacement of an ordinary query occurs at the fixed raw side of the anchor. There the other role already returns the desired record. Use the outer block refinement of [MARKERS.md](MARKERS.md) on both roles. The first coordinate of each ordinary query lies outside the prime field. The explicit block marker and dummy codes fit $U$ prime coordinates, and the answer width needs no extra record slot. The two schedules are exact on **every** tape, including the all-zero tape, on their respective promises.
* Test the characteristic using integer multiples of 1 through $N$, use deterministic bit circuits on known spellings, and protect all field inverses on masked-out branches and invalid messages by replacing zero denominators with one. Nodes and Moore systems require polynomially many native operations. Masked-out logical computations with no valid $g$ can take arbitrary safe defaults. All four physical widths are the maxima over the common prime list and the indicated branches. Circuit selection, slot computations and native random draws have fixed polynomial bounds. No representation of an opaque field value is inspected.

## 5. Scope

Without large-degree packing, the logical address can cost $2^{\Theta(n/m)}$ bits or more. One may still use the terminal identity over a public auxiliary extension and project coordinates, paying that degree in the reply. This does not remove the large upload on a small field. In particular the result does not simultaneously improve the four widths of the all-field relaxed protocol. Perfect privacy with zero error on **every** large extension would descend to the prime field by the orbit-counting argument in [BALANCE.md](BALANCE.md). The last two rows keep separate promises.

The new algebra is the coefficient identity of Section 2 and the control of degree and word length in Section 3. The prefix idea is from [Ball–Podolskii–Prior](https://arxiv.org/html/2612.15483v1#S3), the detector method builds on [Ragavan](https://hexagonmath.org/pdf/2612.01006v2), and the comparison with [Wang](https://hexagonmath.org/pdf/2612.01306v1) concerns the all-field arithmetic question. There is no assertion that a formal auxiliary intermediate agrees with an actual bit at every virtual evaluation.

See [resolvent.py](resolvent.py) and [its log](resolvent.log) for finite checks of the terminal identity and [ternary.py](ternary.py) for a paired-block calibration. The [small chain test](chain.py) joins a real early pass to the terminal step over two different native extensions. Its [log](chain.log) covers every target and initial offset in those instances, with one specified mask tape per offset. The asymptotic claims above are analytical.
