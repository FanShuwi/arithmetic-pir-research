# A simultaneous partition for any fixed number of layers of Boolean products

The starting question was whether pooling across **all** terms can yield a scheme with a fixed point-degree bound at *both* roles and a fixed degree for the query directions. Here is a negative answer. The joint partition below handles **every fixed degree of the directions**, not just affine or quadratic ones. A common mask substitution for [quadratic directions](../pir-shared-stage-round/GLOBAL.md) would give incompatible requirements on cubic monomials. The new substitution assigns several projected polynomials recursively. The hidden positions at a given endpoint depend on values outside them. The price is a very large threshold. This proof uses no stepwise degree-reduction condition and no hypothesis about the key count, the mask-degree of the answers or the amount of preliminary cancellation.

## 1. A combinatorial lemma

Take $k\ge 1$ and a list of positive integers $b_1,\ldots,b_s$. Define $w=W_k(b_1,\ldots,b_s)$ recursively.

* $W_k(b)=b$ and $W_1(b_1,\ldots,b_s)=\sum_j b_j$.
* Otherwise put $p=W_k(b_1,\ldots,b_{s-1})$ and
$$
          W_k(b_1,\ldots,b_s)=p+W_{k-1}(
                          \underbrace{b_s,\ldots,b_s}_{2^p}).
                                                                    \tag{1}
$$
This terminates by lexicographic induction on $(k,s)$. The list may be reordered before applying the lemma. No claim of optimal sizes is made.

Write $V_k(x)$ for the list of all nonconstant squarefree monomials up to degree $k$ in $w$ bits. For every $j$ there is a partition $\mathcal P_j$ of the whole cube into **coordinate subcubes of dimension $b_j$**, and there are vector functions $A_j$ such that
$$
        V_k(x)=\sum_{j=1}^s A_j(x),\qquad
        A_i\text{ is constant on every cell of }\mathcal P_j
                            \quad(i\ne j).                        \tag{2}
$$
In fact every $A_j$ is a linear map of $V_k$. Thus the real variations on the cells of different colors lie in independent subspaces. More precisely, if $W_j$ is spanned by $V_k(x)+V_k(x')$ within the cells of $\mathcal P_j$, the sum of the $W_j$ is direct: the linear maps in (2) act as identity on the corresponding $W_j$ and zero on the others.

**Proof.** With one color use the whole cube, and at degree one partition into coordinate blocks of sizes $b_j$, projecting onto the respective blocks. In (1) write the cube as $(u,x)$ with $p$ old bits in $u$. Let $A_i^0(u)$ be the old functions and $D_z(x)$ the lower-degree functions indexed by $z\in\mathbb F_2^p$. Use the old partitions at fixed $x$. For the last color keep $u$ fixed and use the lower-degree partition of color **$u$** on $x$. These are full partitions with the claimed cell sizes.

Pure $u$ monomials use the old split, and pure $x$ monomials go entirely to the last color. For $u^I x^J$ with $I,J$ nonempty, $|I|+|J|\le k$, set
$$
 \begin{aligned}
   A_i(u,x)_{I,J}
        &=\sum_z\big(A_i^0(u)_I+A_i^0(z)_I\big)D_z(x)_J \qquad(i<s),\\
   A_s(u,x)_{I,J}
        &=\sum_z z^I D_z(x)_J .
 \end{aligned}                                                     \tag{3}
$$
Here $|J|\le k-1$. The sum is $u^I x^J$, and the equations for the old colors hold by keeping $x$ fixed. On a last-color cell all $D_z$ except possibly $D_u$ are fixed, and its possibly changing coefficient in the first line is **zero**. This is what a single fixed choice of a block for each $u$ would not guarantee. Finally the first line equals $A_i^0(u)_I x^J+\sum_z A_i^0(z)_I D_z(x)_J$. Inductively the split for a monomial of degree $j$ has degree at most $j$, with zero constant part, which proves linearity in the list of monomials. $\square$

In particular, for two colors
$$
 \begin{aligned}
 W_1(b,c)&=b+c,\\
 W_2(b,c)&=b+2^b c,\\
 W_3(b,c)&=b+t_{2^b},\qquad t_0=0,\quad t_{j+1}=t_j+2^{t_j}c.
 \end{aligned}
$$
In the last recurrence $t_1=c$. For $b=c=2$ this gives $t_3=2058$ and $t_4=2058+2^{2059}$. The result on cubic directions is asymptotic even for these small answer caps.

## 2. The PIR consequence and its quantitative error version

Let $x$ be an index of $n$ bits, $N=2^n$. Consider one simultaneous pair of addresses
$$
        Y,\qquad Z=Y+\phi(x)
$$
in a binary vector space, with each coordinate of $\phi$ of Boolean degree at most $k$. The pair is initially uniform over all such $Y$. For any fixed database, each deterministic server's answer appended to its address leaves TV zero between any two targets on its whole view.

On each edge suppose the output is the sum of $L_X(x,Y)$ and $R_X(x,Z)$ in characteristic two, where at fixed local masks they are of degrees at most $l,r$ respectively in $x$. The client can use the entire pair to form the summands from the answers. A candidate may use different local functions at different addresses. There need not be any degree bound in the database or masks. For a negative test we may even allow arbitrary functions of $X$ in generating their coefficients. The output must equal the bit, embedded as $0,1$.

Take $b=l+1,\ c=r+1$, $w=W_k(b,c)$. If $w\le n$, then on **every** coordinate $w$-face of the labels the desired output has even sum in every exact realization. Indeed restrict $\phi$ to the face and absorb the constant term. By (2) the restriction equals $U(x)+V(x)$ after a fixed linear map and a constant adjustment. At each label test the actual edge with
$$
                  Y=Y_0+V(x),\qquad Z=Y_0+U(x).                 \tag{4}
$$
Now $Y$ is constant on the first-color cells, and $Z$ on the second-color cells. Summing the left contribution over each first cell gives zero since it has degree $<b$ on $b$ free bits. The right sum vanishes on the second cells for the same reason. This holds for every $Y_0$. On the full cube the output function therefore has degree at most $w-1$ (all coordinate differences of order $w$ vanish). In particular one database having just a single 1 contradicts the claim. The same conclusion follows interchanging $b,c$.

The chosen edges in (4) do not change the protocol. With $Y_0$ uniform, each label has **exactly** the honest pair law, despite coupling the tests strongly. On the database with a single 1 on the face, at least one error occurs on the face for every $Y_0$. Hence the worst label error is at least $2^{-w}$. For uniform databases the parity on the face is unbiased. Partitioning the entire cube into faces gives mean error at least $2^{-w-1}$. A common independent random tape for auxiliary trials can be coupled across the labels when the displayed degree bounds hold with the tape fixed. For a pair law within TV $\tau$ of the uniform translated pair law on each label, add $\tau$ to the error in the test. **Marginal** TV alone does not imply this assumption. If the actual decoder is an arbitrary nonlinear final test, or the low-degree condition holds only on a subset of the aligned pairs, this argument needs separate justification.

The same proof is valid when the two functions use any of the coefficient dictionaries restricted to the face, provided each has zero sum on its own cells when the mask is fixed. In particular dense linear combinations of the listed monomials and arbitrary pooling across terms are already allowed.

### A second consequence with no decoder restriction

At a fixed $Y_0$ the number of distinct left addresses in (4) is at most $2^{w-b}$ and the number of distinct right addresses at most $2^{w-c}$. They simultaneously read one actual occurrence of each face bit. For arbitrary deterministic answers and arbitrary decoders, if the average error on the face and uniform databases is at most $\epsilon$ under the translated law then
$$
                        2^{-b}B_L+2^{-c}B_R\ \ge\ 1-h_2(\epsilon)                \tag{5}
$$
for the actual two fixed answer widths. Indeed give the decoder (as side information) $Y_0$, independent random tapes and all bits outside the face. The entropy cost of these replies is at most $2^{w-b}B_L+2^{w-c}B_R$ bits. For each bit bound conditional entropy by the binary entropy of its decoding error and apply concavity. The same reasoning permits private independent tapes and client tape completion conditional on the pair. This is only the elementary coverage consequence. For example with $k=2$, $b=c$, it gives an order $n/\log n$ bit bound, much weaker than the obstruction for bounded-degree contributions. No such conclusion follows for arbitrary queries not represented by (4).

## 3. Superpolynomial cost of Boolean designs

For clarity, $n$ below is the number of positions, called $w$ in [Ragavan v2, Section 12, first bullet on p.119](https://hexagonmath.org/pdf/2612.01006v2#page=123). The following answers **the design subquestion** of that bullet negatively. It does not answer the unrestricted two-server PIR question in the same bullet, or the $2^{o((\log n)^2)}$ cost question in the next one. This argument does not require the PIR upper bound of any prior checkpoint.

Consider families $\mathcal U,\mathcal A$ of subsets of $[n]$, arbitrary scalar functions $L_a,R_a$ on $\mathbb F_2^{\mathcal U}$, and the identity
$$
       \sum_{a\in\mathcal A} x^a\left(L_a(Y)+R_a(Y+(x^u)_{u\in\mathcal U})\right)
             = \prod_{j\in[n]} x_j
       \qquad (x\in\mathbb F_2^n,\ Y\in\mathbb F_2^{\mathcal U}).        \tag{6}
$$
Every [Definition 4.1 design](https://hexagonmath.org/pdf/2612.01006v2#page=26) is included. Take the families of its query sets and answer sets and $L_a=R_a$ equal to the coefficient functions of $x^a$ in that definition. Coordinates outside the query family are ignored. Different banks or different families on each side are allowed here, using the union for $\mathcal A$ and zero coefficients as needed.

**Theorem.** For every integer $k\ge1$, set $w=W_k(k+1,k+1)$, $s=k+1$, and
$$
       D_s=\left\{d\in\binom{[n]}s:d\subseteq u
                    \text{ for some }u\in\mathcal U\cup\mathcal A\right\}.
$$
For every solution of (6), if $n\ge w$,
$$
 \boxed{\qquad
 \operatorname{cost}_2(\mathcal U)+\operatorname{cost}_2(\mathcal A)
       \ \ge\ |D_s|\ \ge\ \frac{\binom ns}{\binom ws}\ \ge\ (n/w)^s .
       \qquad}                                                    \tag{7}
$$
Here $\operatorname{cost}_2(\mathcal B)=\sum_{A\in\mathcal B}2^{|A|}$, the actual table count in [Theorem 4.5](https://hexagonmath.org/pdf/2612.01006v2#page=29). In particular even the size of the **downward closure of the union**, discarding all duplicates and counting just a single layer, already has the stated bound.

**Proof.** Suppose a $w$-set $W$ contains no member of $D_s$. Set all positions off $W$ to **one**. The right side stays the full monomial on $W$. The query monomials and both banks of answer controls now have degree at most $k$, by the assumption on $W$. These are exactly the caps of Section 2 with $b=c=k+1$. Repeated projected keys cause no difficulty. The same original mask coordinates are still used. The choice (4) supplies an actual edge for each $x$, and summing (6) gives $0=1$. So every $W$ contains some $d\in D_s$. Count ordered inclusions to get
$$
       \binom nw\le |D_s|\binom{n-s}{w-s}.
$$
Multiply by $\binom ws$ and cancel the positive last binomial. A set $u$ contributes at most $2^{|u|}$ different $d$'s. The last bound follows factor by factor from $(n-i)/(w-i)\ge n/w$ for $0\le i<s$. $\square$

For each fixed exponent $P$, choose $s>P$. Now $w$ is independent of $n$, and the ratio of the cost to $n^P$ tends to infinity. Equivalently the cost is $n^{\omega(1)}$. If $n\ge w^2$ the bound is at least $n^{(k+1)/2}$. The recursion is extremely fast-growing in $k$. In particular this argument is **not** a quadratic lower bound for the logarithm of the cost. It forces one or both of the query and answer caps to be unbounded, and a superpolynomial total number of table entries. It does not force either cap to grow separately.

For nonexact (6) with a uniform mask, every missing $W$ forces worst-label error at least $2^{-w}$ by the same coupling, so even error tending to zero precludes a fixed polynomial cost. For the statistical variant it suffices that the worst-label error plus the variation loss specified in Section 2 be strictly below $2^{-w}$. The argument about dictionary cost also applies when shifts and local controls are arbitrary sums of functions on the listed sets. It charges the displayed table costs. It does not charge **untransmitted** monomials to an implementation in which a smaller, different representation suffices.

## 4. Independent checks

[Partition.lean](Partition.lean) proves a finite theorem `ManyCells.design_lower` for every $k$, with exactly the quantifiers of (6), an existential finite width $w\ge k+1$, and both middle counting inequalities (each after multiplying through by $\binom ws$). The proof uses finite tests with link relations in place of explicit cells. In the induction step it integrates the derivatives of a monomial against a function on the old test points. The old-test value names the only active color of the lower test. In particular it does not assume a bounded-degree mask-decomposition theorem. The Lean version starts with degree zero and need not give the same numerical $w$ as (1). Its axiom report is in [the log](partition-lean.log). The explicit sizes in (1), the analytic implications, the probabilistic claims and the identification of (6) with the hypotheses of the external paper are on paper.

[Independent binary elimination](fibres_check.py) constructs the partitions in (1), then **forgets the projection formulas** and finds the maps by eliminating all cell differences in the monomial vectors. It checks the shifts at every point and the annihilation of every allowed coefficient function by grouping the actual local addresses. In the [log](fibres.log) the asymmetric cubic test has 2,048 points and 231 direction coordinates. The two cell-difference spaces have dimensions 56 and 175 and their sum is direct. The three-color quadratic test has dimensions 11, 19 and 36 in a space of dimension 66. These are small finite checks, independent of the Lean argument.
