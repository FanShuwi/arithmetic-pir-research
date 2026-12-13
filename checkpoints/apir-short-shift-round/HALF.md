# The first affine layer has an exact half threshold

This concerns the first move of [PACKED](PACKED.md) in a larger class, with arbitrary binary affine maps, arbitrary tape width and arbitrary local computation. The exact threshold also has an explicit elementary realization using the off-diagonal matrix of [MATRICES](MATRICES.md). The result is about one layer. Its download is large.

Let $N=2^n$ with $n\ge1$, $x\in\mathbb F_2^n$ and use a replicated database $X$ of words in $\mathbb F_{2^e}$ in a fixed basis. Choose independent uniform $\alpha$ (an $n$-bit vector) and $\beta$ (an $m$-bit vector) and put $u=x+\alpha$. Consider identities
$$
 X_x=A_X(u,\beta+L_\alpha(u))+B_X(\alpha,\beta,u),
                    \qquad\deg_u B_X(\alpha,\beta,\cdot)\le r.     \tag{1}
$$
The right site has $(u,\beta+L_\alpha(u))$, and the left has $(\alpha,\beta)$. Each $L_\alpha$ is affine in $u$ over the binary field. There is **no** degree condition on the dependence on $\alpha$, no degree condition on $A_X$ and no restriction on the way $X$ enters either function. Boolean degrees are in the bit coordinates. A common term depending only on $u$ can also be added to all $L_\alpha$, even a nonlinear one, by changing $A_X$.

The least possible $r$ in (1), requiring exact answers for all seeds, is
$$
                          r_*=\lfloor(n-1)/2\rfloor .
$$
The lower bound still holds under worst-case error strictly less than $1/N$. The realization has worst-case error zero and $m=n(n-1)$. The lower bound makes no claim about multiple triangular layers, general couplings or arbitrary decoders.

## 1. Two hidden addresses with the same right query

Assume $2r+3\le n$. Let $P,Q$ be disjoint coordinate blocks of size $r+1$, and let $h$ be a coordinate unit vector outside both blocks. Use the fixed database
$$
             X_z=z_{\mathrm{supp}(h)}\prod_{i\in P\cup Q} z_i ,
$$
where the first factor means the single bit in the support of $h$. The values are bits even when the records have more than one bit.

Choose $\alpha,u_0$ independently uniformly and an independent uniform $m$-bit vector $V$. Write $\alpha'=\alpha+h$ and
$$
       L_\alpha(u)+L_{\alpha'}(u)=Du+c
$$
for a binary matrix $D$ and vector $c$ fixed after choosing $\alpha$. For $a,b$ ranging over the subcubes on $P,Q$, respectively, put
$$
          u=u_0+a+b,\qquad \beta=V+Db,\qquad
          \beta'=V+D(a+u_0)+c .
$$
The two right queries are identical at every pair $(a,b)$, because $\beta+\beta'=Du+c$. In the unprimed left computation the tape is fixed when $a$ varies and $b$ stays fixed. Its sum over $a$ is zero by the degree bound. In the primed computation the tape is fixed when $b$ varies and $a$ stays fixed, giving zero after that summation. Consequently the sum of the computed answers over both copies of all pairs is zero. The sum of the correct answers is one. Indeed the difference at one pair is the product on $P\cup Q$, and exactly one pair makes this product one.

At least one of these $2^{2r+3}$ tests fails for every draw. For any fixed pair and either copy the address, first mask and second mask have exactly the law of an honest experiment with uniform address. The independent $u_0$ randomizes the address conditional on the first mask and $V$ randomizes the second mask conditional on both. Taking expectations gives
$$
       \Pr_{x,\alpha,\beta}[\text{wrong on this }X]\ge 2^{-2r-3}.
$$
In particular the worst address has at least that error. The same proof works with additional independent coins fixed in advance if each fixed choice gives functions of the stated form. The identity must therefore have $2r+3>n$ under either error requirement above. This is exactly $r\ge r_*$. The corner argument uses only the stated sampler and the two residual descriptions, even if $m$ is arbitrarily large.

## 2. A flat polynomial with separate slots

For $k,d\ge0$ fix $k+2d$ slots. Each slot has a formal input for each of $k$ rows. We construct a polynomial $P_{k,d}$ using at most one input per slot in each monomial. On replacing every input in row $i$ and slot $j$ by $c_i+T_{ij}$, where the $c_i$ are arbitrary bits, it has constant term $\prod_i c_i$ and no nonconstant monomial of total degree at most $d$ in the formal perturbations $T$. The variables $T$ are all distinct. This is a separate-slot version of flat interpolation at the Boolean cube. Compare the flat polynomial and homogenization in [Ball, Podolskii and Prior, §3](https://arxiv.org/html/2612.15483v1#S3). The simple slot argument is included here.

Take $P_{0,d}=1$. Use $M_j$ equal to the multilinear Boolean majority on the first $2j+1$ slots of row 1. The polynomial $M_j$ expanded around the common bit $c_1$ equals $c_1$ plus terms selecting at least $j+1$ slots. Indeed at most $j$ bit flips do not change its value, and the restriction to any such set of variables is multilinear and constant on its Boolean cube. Hence this also holds on formal expansion. Set $M_{-1}=0$ and use
$$
 P_{k,d}=\sum_{j=0}^{d}(M_j+M_{j-1})
                 \ P_{k-1,d-j}\big|_{\text{rows after 1, slots after }2j+1}.
$$
There are exactly $(k-1)+2(d-j)$ slots left. Each difference has order at least $j$ on expansion around the bits, including the vacuous bound for $j=0$. By induction, replacing the suffix by its constant changes nothing through order $d$. Telescoping leaves $M_d\prod_{i>1}c_i$, which proves the claim. The construction is independent of the database.

## 3. Using the binary slots directly

Use the physical messages
$$
       (\alpha,\beta)\quad\text{and}\quad(u,v),\qquad
       v_{ij}=\beta_{ij}+\alpha_i u_j\quad(i\ne j).
$$
Thus $m=n(n-1)$. Expand the desired function as a binary multilinear polynomial with word coefficients,
$$
                  X_{\alpha+u}
                    =\sum_{S\cap T=\varnothing} b_{S\cup T}\,u^S\alpha^T ,
$$
where $b_R=\sum_{z:\,\mathrm{supp}(z)\subseteq R} X_z$. Set $r=r_*$. Keep terms with $|S|\le r$ in the left residual. For any other term put $s=|S|$, $k=|T|$, $d=s-r-1$. Crucially
$$
                      k+2d\le n+s-2r-2\le s .
$$
Use the rows in $T$ and the slots indexed by $S$, in increasing order. Pad any extra slots as unused. For each monomial of $P_{k,d}$ multiply one factor per slot $j$:
* the factor $v_{ij}$ if the monomial uses that entry in slot $j$,
* the factor $u_j$ if it omits that slot.

Sum these products as the contribution to $A_X$ with the coefficient $b_{S\cup T}$. No diagonal entry is needed. This construction involves no division. On substituting $v$, the terms choosing no pad give $u^S\alpha^T$. For any particular selection of rows and slots of the pads, the coefficient is exactly the corresponding formal coefficient in §2 times the product of $u_j$ over the other slots. Thus every surviving correction uses at least $d+1=s-r$ pad slots and has $u$-degree at most $r$. This gives (1) for every assignment. The left site can form $B_X$ either by expansion or by computing the residual on all dummy labels $u$ and using the Boolean coefficient transform. It never needs the true $u$.

One consequence in the notation of MATRICES is $R(p,q;0,r)$ whenever $p+q\le2r+2$, with the first block on the left. In particular, reading the opposite address on *only* the left suffices at the stated threshold. The improved degree-one result at nine positions in MATRICES uses both sides.

## 4. Wires and checks

The two queries are uniform separately for every target since $\alpha=x+u$ followed by $\beta_{ij}=v_{ij}+\alpha_i u_j$ gives the inverse. With deterministic computations and replies on a fixed schedule, full-view TV is zero on each side for every fixed database. Correctness error is zero. In one simultaneous round each side receives $U=n^2$ bits, the left returns $V=\sum_{i=0}^{r_*}\binom ni$ words and the right returns one word. The client contracts the left reply with the monomials in $u$ and adds the right reply. The total is $2U+e(V+1)$ raw bits or $2\lceil U/e\rceil+V+1$ native words of $e$ bits with separate per-upload padding. This filled download is $\Theta(N)$ words. In particular a sharp first layer on its own is not a small total.

[Program](half.py) and [output](half.log) check the polynomial coefficients through ten slots and the affine corner through $n=11$. For $n=4$ the protocol runs on all 65,536 seeds and all targets, testing every multilinear database basis element. For $n=6,10$ it takes 25 seeds and one seed, respectively, and again tests the entire basis at all targets. The basis test is exact by linearity. For $n=10$, $r=4$, the traffic is $100+100$ bits up and $386+1$ words down. This totals 587 bits for binary records. Three-bit words cost 1,361 raw bits, or 455 words with padding. The example at zero-based address 331 uses the low three bits of the first SHA-256 byte of the decimal label as each record. The contractions are zero and three, yielding three.
