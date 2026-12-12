# Boolean product lowering by shared rows and a global obstruction with arbitrary joint decoding

This note tests a route around the bad native characteristics of the [old scalar moment gate](../../apir-real-moments-round/scalar/RESULT.md). It changes how the physical rows are combined. The gate works in every odd characteristic on a considerably larger range of monomials than independent majority blocks. A mixed family of **honest seeds**, including a fixed sample $g=0$ if the scheme has that preliminary branch, shows why this improvement cannot be the entire fallback. The obstruction allows an arbitrary second answer and an arbitrary joint decoder. It applies to specified query and first-answer structure only.

## A variable-length allocation inside a fixed query

Suppose $D$ Boolean labels $b_j$ are queried in $t$ rows. At the selected cut, after multiplying the received entry in row $i$ by the known sign $v_i=(-1)^{u_i}$, its value is

$$ h_{ij}=b_j+v_i\beta_{ij}. $$

Here the $\beta_{ij}$ on an honest right seed do not depend on the virtual public signs. This is the integer identity for a signed singleton word at a good cut, then reduced to the native field. Over a known characteristic $p$ the relation can also be used directly on additive pads modulo $p$. The following construction is a readout on the same physical array, without any choice of transmitted rows after observing the target or pads.

Let $M_s$ be the integer multilinear polynomial for majority of $s$ Boolean arguments, $s$ odd, obtained by summing the indicators of all winning strings. Set $M_{-1}=0$. On each column use initial segments of the available row list. Write

$$ \Delta_r=M_{2r+1}-M_{2r-1},\qquad 0\le r\le d. $$

At a Boolean center $b$ repeated in the column, $M_{2r+1}$ is $b$ plus terms of total order at least $r+1$ in the disturbances. In fact, it is constant if at most $r$ inputs are perturbed, by multilinearity and its values on Boolean vertices. Thus $\Delta_r$ has order at least $r$, also for $r=0$ with the trivial bound.

With $P_{0,d}=1$, let
$$
P_{D,d}=\sum_{r=0}^d \Delta_r(\text{column 1})
 P_{D-1,d-r}(\text{remaining columns, rows after }2r+1).
$$
A physical budget $t=D+2d$ suffices because the tail needs $(D-1)+2(d-r)$ rows. In each summand the tail is $\prod_{j>1} b_j$ modulo terms of order $d-r+1$ by induction. Multiplication by $\Delta_r$ postpones every such error to order $d+1$. The sum of the main terms telescopes to $M_{2d+1}\prod_{j>1} b_j$, proving
$$ P_{D,d}(b+Z)=\prod_j b_j+\text{terms of order at least }d+1. $$
Every monomial uses at most one entry per row. For the Walsh step take odd characteristic. Substitution $Z_{ij}=v_i\beta_{ij}$ therefore puts every error on a Walsh support of size at least $d+1$. On multiplying by the parent character, if the chosen rows belong to its support, all these children remove at least $d+1$ positions. The top coefficient survives. This also works for repeated label values. Compared with a separate majority of length $2d+1$ for each column, the row requirement has dropped from $D(2d+1)$ to $D+2d$.

There is a digit interpretation. In the unshifted polynomial replace $h_{ij}$ by $X_j^{p^{\lfloor i/(p-1)\rfloor}}$, indexing rows from zero. In the shift at a Boolean center, at most $p-1$ disturbances occur at any one digit place. Thus no carry takes place even in the ordinary *sum* of all disturbance exponents. The resulting polynomial has degree less than $p^{\lceil (D+2d)/(p-1)\rceil}$, entry digit weight at most $D+2d$ and gap at least $d+1$. Boolean centers are essential. This assertion does not apply unchanged to the full $\mathbb F_p$ grid of a native table design.

The polynomial is generated in $2^{O(D+d)}$ steps by enumerating the at most $\binom{D+d}D$ budget assignments, then the multilinear majority terms on disjoint row segments. Coefficients on one path have $O(D+d)$ bits. Thus for $D+2d\le n=\lceil\log_2 N\rceil$ the local construction is polynomial time. It permits the same per-candidate-cut aggregate on the first server and one physical word per row and old label. There is no claim of a short complete protocol from this gate.

## Why this route still fails as the sole zero-error fallback

Here is an information argument independent of Fourier decomposition, primes in denominators, and decoder linearity. Let $N=2^n$, choose $k$ public bit positions $B$, put $m=n-k$, and write $(u,b)\in\{0,1\}^k\times\{0,1\}^m$. Suppose for each such pair we can specify a genuine target and honest seed, with the following properties.

1. The targets exhaust all $N$ records once.
2. The complete right query only depends on $b$.
3. For each fixed database and $u$, each of the $d_L$ left reply coordinates on these honest seeds has multilinear degree at most $R$ as a function of the $m$ bits of $b$, over the native field.

If both replies use fixed widths $d_L,d_R$ and every one of these seeds decodes correctly, then

$$
 2^k d_L \sum_{j=0}^{\min(R,m)}\binom mj + 2^{m}d_R\ \ge\ 2^n. \tag{1}
$$

Indeed, encode a database by recording the multilinear coefficients of the left functions for each $u$, and the actual right answer for every $b$. Multilinear expansions on a Boolean cube are unique over every field by triangular inversion. The encoded list recovers both genuine replies at each pair. The prescribed client state at that pair is fixed independently of the database, so even an arbitrary nonlinear joint decoder recovers the entire database. Counting injective images of native databases over the same finite field proves (1). No computational bound on the hypothetical encoder or decoder, or any assumption of linear database dependence, is used. If the servers are given extra local random coins one can fix them consistently in a seedwise-correct model.

In particular, take $k=\lceil\log_2(2\max(1,d_R))\rceil$ assuming $k\le n$. Then $2^m d_R\le 2^{n-1}$. If $\log_2\max(2,d_L,d_R)=O(a^2)$ for $a=\lceil\log_2(n+2)\rceil$, the binomial entropy bound $\sum_{j\le\epsilon m}\binom mj\le 2^{m h_2(\epsilon)}$ for any fixed $0<\epsilon<1/2$ forces $R\ge (1/2-o(1))n$. The same proof uses any predetermined linear space of low-dimensional functions of $b$ in place of the multilinear span.

### A concrete honest seed family

Consider the old signed singleton query schedule. Its left public mask $u$ and hidden original bits $b$ have $i=u\mathbin{\rm xor}b$. Set $u=0$ outside $B$, $b=0$ inside $B$, leaving $k,m$ free bits respectively. A dyadic word of modulus at least 16 has left value $\beta+(-1)^{u_j}X$ modulo its modulus for a hidden bit $X$, and the right receives the pad. In **every** layer and at every old label take

* $\beta=4-X$ for rows $j\notin B$, so that the received left word is always 4,
* $\beta=4$ for rows $j\in B$, so that the right pad is always 4.

Both are genuine choices. All words and their predecessor and successor values avoid wrap at the zero cut, and the pad's wrap flag there is constant. Subsequent labels formed from the old bits, the pad bits, and these flags stay independent of $u_B$ and have degree at most one in the original free $b$. Each individual bit of $4-X$ is an affine function of the single bit $X$. The argument also allows additional initial labels that are arbitrary Boolean functions of at most $g_0$ original bits, increasing this degree bound to $g_0$ (take $g_0=1$ in the ordinary case). All unqueried independent random samples, including a preliminary low-degree test sample, may be fixed to zero. This construction presupposes that any other parts of the right query remain independent of $u_B$ on these seeds, and any additional left information obeys the degree bound used below.

Suppose the first reply is a sum of terms each reading one layer, with coefficients depending arbitrarily on the database and public $u$. In each term let each physical row have degree at most $r$ in its left entries. Arbitrary separate functions of an individual left word are allowed as the entry variables, because each is affine in that word's hidden bit on our restriction. Only the $k$ rows in $B$ vary. Thus $R\le r g_0 k$. The same argument allows a bounded sum of degrees per physical row on products crossing several layers. In odd characteristic the majority readout above uses $r=1$ and one layer per summand. Formula (1) requires $r g_0=\Omega(n/a^2)$ at the proposed fixed widths. One can also count digit degrees of individual entry powers in characteristic $p$, since $p$-powering a multilinear function of Boolean inputs preserves its degree bound. In particular, even arbitrary summation of the new lowering gates under this interface, with a completely redesigned right answer and arbitrary joint decoding, cannot settle the large hidden-degree stage. Requiring first answers at many cuts does not change the argument if their individual restricted degrees remain bounded.

The argument applies over arbitrarily large extension fields when the degree bound holds for all native databases as assumed in (1). This counting proof uses all databases. For finite AIS circuits the [generic argument in the main report](../RESULT.md) localizes the obstruction to the scattered family with pairwise coprime subfield degrees as well. The counting proof is unaffected by $g=0$ being rare. It requires neither a failure probability calculation nor a short header. A different query graph, cross-layer products of sufficiently high degree, or a first answer outside the stated restriction remain possibilities. Equation (1) is no model-wide lower bound.

## Finite checks

Run `python3 -B check.py` and compare to `exact.log`. Integer polynomials were translated at every Boolean center for four pairs $(D,d)$, with no digit-weight loss under grouping in characteristics 3, 5 and 7. The native test runs all $2^2\cdot 2^4\cdot 3^8$ shifted matrices over $\mathbb F_3$, checks all complete marginals, and verifies the constant and the four forbidden coefficients of the stripped gate. A separate two-layer honest seed test checks the interior assignments, expands a two-layer left readout by Boolean inversion, and checks the numerical inequality $216<256$ for a one-symbol left answer and a two-symbol right answer. It also illustrates the obstruction for a small Fourier terminal menu. The proof of (1) itself permits arbitrary terminal representations.
