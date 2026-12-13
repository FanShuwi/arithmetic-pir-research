# Pairing with error-correcting codes

This improves the range of the sufficient condition in [COUPLINGS](COUPLINGS.md). It gives $\log_2 C=o(a^2)$ for **any** starting auxiliary degree $r=n^{o(1)}$ when the two starting queries, the auxiliary bits and the record width are polynomial in $n$. This includes $\log r$ of order $a^{4/5}$. The starting representation is a hypothesis. The filled starting query of [TOTAL](TOTAL.md) still has logarithm $\Theta(a^2)$. Applying this theorem to it does not eliminate that term.

The improvement inside the reduction comes from encoding the inputs of a mask monomial across the pairs. Previously every pair processed the entire monomial. The code is used only to define a public polynomial. There are no channel errors, transmitted check symbols or decoding failures in the transformation.

## 1. Parameters and the code

Use [COUPLINGS §1](COUPLINGS.md), including the common polynomial after adding a side tag if needed. Let $u$ be its query length and $m\ge2$ the length of the private joint auxiliary vector $h$. At each stage the common polynomial is expressed as a sum of terms
$$
  \alpha(X) f(y)\prod_{\nu=1}^r H_{k_\nu,c_\nu}(h),\qquad
  H_{k,c}=[Z^c]L_h(Z)^k,\quad L_h(Z)=\sum_{i=0}^{m-1} h_i Z^i .
$$
Here $0\le k_\nu\le K$, $0\le c_\nu\le(m-1)k_\nu$. Pad short terms by $H_{0,0}=1$. The coefficient $\alpha(X)$ may be in any public binary extension, with arbitrary dependence on the database. The mask monomial $f$ uses $d\le D$ binary factors, with $D\ge1$. Reduce powers of binary variables between stages. At the start ordinary Boolean degree at most $r$ in $h$ works with $K=1$ and one can take $D=u$.

For $r\ge2$ let $s=\lfloor r/2\rfloor$. Choose any binary linear injection
$$
                   E:\mathbb F_2^D\to(\mathbb F_2^b)^s
$$
with block distance at least $2t-1$, $t\ge1$. One unconditional choice of parameters is
$$
     t=\lfloor s/4\rfloor+1,\qquad
     b=1+\left\lfloor\frac{D+s}{s-2t+2}\right\rfloor .             \tag{1}
$$
Indeed for a uniform binary matrix and any fixed nonzero message, any specified $s-2t+2$ blocks are zero with probability $2^{-b(s-2t+2)}$. The union bound over messages and subsets is less than one. Fix a successful matrix by public deterministic search, independently of the database. In particular
$$
                              bs\le 2D+3s .                       \tag{2}
$$

For the given monomial let $v$ be the list of its $d$ input bits followed by $D-d$ zeros. Define a Boolean function $P_f$ on the $bs$ received bits. Return the product of the first $d$ decoded bits in every radius-$(t-1)$ ball around a message, and zero outside. These balls are disjoint. Use the **multilinear polynomial in the individual received bits** for this function, including when making formal substitutions. Write
$$
                    P_f(Ev+T)=\sum_{J\subseteq [s]\times[b]}
                                       p_J(v) T^J .               \tag{3}
$$
For a fixed binary message $v$ the following are true even as statements about the formal coefficients of $T$.

* $p_\emptyset(v)=f(y)$.
* $p_J(v)=0$ if $J$ is nonempty and meets fewer than $t$ blocks.
* Each $p_J$ has degree at most $bs-|J|$ in the original mask bits.

For the second claim restrict $T$ to those blocks. On their Boolean cube the value is constant by decoding. Multilinearity in the individual $T$ coordinates and uniqueness on the cube force every nonconstant coefficient there to vanish. This argument precedes any evaluation on series, which need not be Boolean. For the third claim expand the linear substitutions in a degree-$bs$ multilinear polynomial and then reduce the ordinary mask bits. This does not require $Ev$ to have independent coordinates.

## 2. Common query and invariant

Set
$$
 B=2^{\lceil\log_2((m-1)K+1)\rceil},\quad M=(B+1)K,\quad
 P=(M+1)((m-1)M+1).
$$
Use the truncated binary ring with $W^{M+1}=Z^{(m-1)M+1}=0$ and write
$$
                  L=1+W L_h(Z),\qquad Q=L^{-1}.
$$
Split the first $2s$ factors into pairs $a_i=H_{k,c}H_{\ell,d'}$ and let $p$ be the leftover factor or 1. As in [PAIRS §2](PAIRS.md), for each pair
$$
        a_i=\pi_i Q,\qquad \pi_i=[W^{k+B\ell} Z^{c+Bd'}].
$$
This follows by Frobenius and $\deg L_h^k<B$. The projections may be different in every term. Use the **same** $P$-bit array $Y_j$ for each old query bit $y_j$ in all terms and pairs. Put $[W^0Z^0]Y_j=y_j$. As in [COUPLINGS §2](COUPLINGS.md), choose nonconstant coefficients independently uniformly on the left and set
$$
                   Y^R_j=Y^L_j+((y_L)_j+(y_R)_j)Q .
$$
Then $I_j=y_j+LY_j$ agrees at both endpoints for the realized pair. This claim uses no distributional or shift assumption about the old endpoints.

Use $s$ formal copies of the ring in their tensor product over the binary field, one distinct pair $(W_i,Z_i)$ per block, with superscripts $(i)$ indicating the copy. The arrays in each copy have identical binary coefficients. Write $\mathbf Y$ for the vector of the arrays for $v$, with zero padding, and $\mathbf I^{(i)}=v+L^{(i)}\mathbf Y^{(i)}$. To the term, suppressing $\alpha(X)$, add
$$
 p\,(\pi_1\otimes\cdots\otimes\pi_s)
    \left[\left(\prod_{i=1}^s Q^{(i)}\right)
          P_f\!\left(\left(E_i\mathbf I^{(i)}\right)_{i=1}^s\right)\right]. \tag{4}
$$
Here $E_i$ denotes just block $i$ of the encoder. The result of (4) is identical at both endpoints by the equality of the $I_j$. The formal copies keep all projections independent without using extra queries.

Expand by (3) with $T_{i,l}=L^{(i)}(E_i\mathbf Y^{(i)})_l$. The empty selection is the original term, which cancels in characteristic two. For a nonempty selection write $J_i=\{l:(i,l)\in J\}$. An untouched block contributes $a_i$. A touched block with $j=|J_i|>0$ contributes
$$
 \pi_i\left(L^{j-1}\prod_{l\in J_i}(E_i\mathbf Y)_l\right)
   =\sum_{k=0}^{j-1}\sum_{c=0}^{(m-1)k}
      H_{k,c}(h)\binom{j-1}{k}
      \pi_i\left(W^k Z^c\prod_{l\in J_i}(E_i\mathbf Y)_l\right).   \tag{5}
$$
The tensor projection factors this way because the coefficients, including $p_J(v)$, are ordinary bits once the arrays and $h$ are fixed. The right side of (5) displays an actual server algorithm for the coefficients, requiring no knowledge of $h$. A touched block contributes at most one factor on the new list, with index $k\le b-1$. There are at least $t$ such blocks. Across all blocks the selected arrays have degree at most $|J|$ in their bits. Including $p_J$ therefore gives the following simultaneous bounds:
$$
           u'=uP,\qquad r'=r-t,\qquad K'=\max(K,b-1),
                       \qquad D'=bs .                            \tag{6}
$$
All cancellations use the common polynomial evaluated on a single edge. They preserve even an incorrect original output. One may apply arbitrary public partial sums or expand every coefficient in full. The unrestricted computation assumption matters here.

## 3. Iteration and cost

Iterate (1), (6) until $r_L=1$, taking $r_0\ge1$. There is only one physical transmission in each direction per site, sending the last arrays and the final coefficient lists. Every earlier query is represented in the nested constant positions. Each site receives $U$ bits and returns $V$ native words of $e$ bits, where
$$
        U=u_0\prod_{i<L}P_i,\qquad
        V=K_L+1+(m-1)K_L(K_L+1)/2 .
$$
Total $2U+2eV$ bits, or $2\lceil U/e\rceil+2V$ full native words and $2e(\lceil U/e\rceil+V)$ bits including padding. The client contracts the two lists with the corresponding $H_{k,c}(h)$ and adds. Correctness error for every database and target is unchanged. Conditionally on the old triple, each site's new nonconstant bits are independent fair bits. The old query can be read back at that site. Thus each pairwise local total variation distance is exactly preserved, including the site's deterministic computation, fixed schedule and reply at a fixed database. The two bounds remain $\eta_L,\eta_R$ separately, independently of the correctness error $\epsilon$.

For (1) one has $s\ge r/3$, $t\ge s/4$ so $L=O(\log(2r_0))$. By (2), $D_i\le 2^i(D_0+3r_0)$ and $K_i\le\max(K_0,2^i(D_0+3r_0))$. As $P_i=O(m^3 K_i^4)$,
$$
 \log_2(U/u_0)=O\!\left(\log(2r_0)
                       \log(2+m+D_0+K_0+r_0)\right).              \tag{7}
$$
In particular when $m,u_0,e,r_0\le n^{O(1)}$, $D_0=u_0$ and $K_0=1$, then $V\le n^{O(1)}$ and
$$
                         \log_2 C=O(a\log(2r_0)).
$$
The same bound applies to the lookup premise of [COUPLINGS §4](COUPLINGS.md) for polynomially many lookups and $n^{o(1)}$-bit addresses with $r_0$ set to one plus the largest address length. The code avoids the cubic logarithm in the earlier sufficient estimate. No assumption of independent message errors, shared randomness at the servers or free downloading is made.

## 4. Finite check

[Coded pairing program](coded_pairs.py) and [output](coded_pairs.log) use $D=4$, $r=8$, $m=8$, $K=1$. Pair the four bits as $A,B\in\mathbb F_4$ and encode as $(A+zB)_{z\in\mathbb F_4}$ in the polynomial basis modulo $T^2+T+1$. Thus $s=4,b=2,t=2$, by the root bound for a nonzero line. The code has 16 disjoint balls of 13 words. The program expands all 256 shifted coefficients for all 16 messages. The decoder for the product of four bits has degree eight. A single step changes $(r,D)$ from $(8,4)$ to at most $(6,8)$. The repeated whole-monomial degree bound was 16 at the same drop.

For an end-to-end test, $h=x$ is an eight-bit address. Take $y_L$ uniform over the four-bit strings except 1111, $y_R=1111$ and $F=f(y) X_h$ with $f$ the product of all four bits. This is a simple starting identity with zero error and zero local TV. Pad the multilinear expansion of $X_h$ to eight positions using $1$ in the absent positions. Apply one transformation. Here $B=8,M=9,P=640$. For this test only, stop after one step and send all squarefree coefficients of $h$-degree at most six, $V=\sum_{i=0}^6\binom8i=247$. There are $U=2560$ upload bits at each site. For $e=3$ the two ends total 6,602 raw bits or 2,202 three-bit words, 6,606 padded bits. These filled messages are deliberately large on the toy instance.

Each sample uses all the random array positions. The program forms the coefficients without the target via Boolean transforms, checks every forbidden degree and tests all 256 unit databases for each of 256 targets, one reproducible sample per target. It checks both downloaded lists on a dense three-bit database for three targets as well. The last lines evaluate only the integer recurrence for a hypothetical input with $m=u_0=D_0=n=2^a$ and $r_0=2^{\lfloor a^{4/5}\rfloor}$. They demonstrate the size of the constants, with no claim of an available starting identity at those parameters.
