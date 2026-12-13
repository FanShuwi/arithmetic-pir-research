# How many bits can correlated and implicit pads save?

This test accompanies [PAD-FRONTIER](PAD-FRONTIER.md). It imposes **no** independence on the generated tree, no alphabet or linearity condition on its encoding and no degree bound on the replies. It applies to a *specific interface*, namely reconstructing the two compatible BPP trees, including all the genuine binary digit operations. Its quantitative statistical version is important. At large primes an argument requiring $p$ repeated translations per level might give nothing at inverse-polynomial privacy.

## 1. Result

Use $N=2^n$, $a=\log_2 n$, $w=\lceil\log_2p\rceil$, $p$ odd prime with $4n<p\le2^n$, and $R=\lceil128\ln n\rceil$. As usual, this lower test uses the full label cube. We use only sufficiently large $n$. Retain in the test the paths from any root bit of $\alpha$ that use the **first $j$ stages in order**, $1\le j\le R$, and have pairwise distinct player indices along the path. An index may equal the root number. Each step after the first includes a choice of digit from the previous pad. The right tree has the $\alpha$ bits and the corresponding $B$ pads. The left tree contains $u=x\oplus\alpha$ and the corresponding $V$ words of [BPP (9)](https://arxiv.org/html/2612.15483v1#S3.SS2). Truncating to any fixed set of digits at each step gives an interface closed under ancestry. Both physical messages need only permit **local** reconstruction, at a fixed database, from the two respective views. Require this pair of trees to have the displayed relation with probability at least $1-\eta$ at each target. The law of the pads can be chosen arbitrarily, including cross-level dependencies.

Let the two complete-view pairwise TV errors be $\zeta_L,\zeta_R$. Write $U_L,U_R$ for the two cumulative incoming bit counts (including variable boundaries if any). The following lower bounds hold at each server for deterministic servers, even with multiple rounds and arbitrary replies.

* With exact privacy and compatibility, for each side
$$
                       U_s\ge n(n)_R(w-1)^{R-1}\log_2 p,               \tag{1}
$$
where $(n)_R=n(n-1)\cdots(n-R+1)$. Thus each side pays a constant fraction of BPP's full **uncompressed** upload, even if only the tested descendants have to be reconstructed. Indeed $(n)_R/n^R=1-o(1)$ and $(1-1/w)^{R-1}$ stays bounded away from zero because $w>\log_2 n$.
* With $0\le\eta,\zeta_L,\zeta_R\le N^{-c}$, any fixed $c>0$, for each side
$$
         \log_2 U_s\ \ge\ (R+1)a+(R-1)\log_2\min(w,n/R)
                          +\log_2 w-O_c(R).                           \tag{2}
$$
This matches the upper log upload in PAD-FRONTIER up to $O_c(R)$. In particular for $w=\Theta(n)$ even the saving of order $R\log R$ in the log cost there has an explanation. The right sides of (1) in bits, and (2) in log bits, also apply to the **two-way** cost at each cut with independent private server coins. Do not give a server private randomness shared for free with the other parties in this inference.

There is no hypothesis about the correctness of a general PIR decoder in these tests. The hypothesis is about compatibility of reconstructed queries. The result does not apply just because two short answers suffice to evaluate BPP's final identity. We give the proofs for the right seed versus the left prefix, with all roles named. The sampling measure in this proof is not assumed to be the honest independent sampling of the public algorithm.

## 2. Converting privacy to relations on the seed side

Take one fixed reference label and fix the database throughout. Let $\mu,\nu$ be the reference laws of the reconstructed right and left objects on any of the stated projections. For any target $x$ let $F_x$ take right to left objects by the actual triangular rule. It is a bijection of the two entire sets of names, regardless of the laws on them. Indeed the prefix $u$ and $x$ give $\alpha$, and each next seed pad is its prefix word minus a known signed digit. By the hypotheses
$$
       d_{\mathrm{TV}}((F_x)_*\mu,\nu)
             \le\kappa:=\zeta_R+\zeta_L+\eta\quad\text{for every }x.   \tag{3}
$$
The TV bound between an image and a wrong version of that image follows from the actual joint coupling at target $x$. In particular we have not set any source masks to a special value in the privacy experiment.

Fix one root $j$. For each sign vector $s\in\{\pm1\}^n$, let $T_s$ be a permutation of **right** objects flipping $\alpha_j$ and preserving all prefix words computed with those signs. It is an involution. At a child of player $i$ the rule is
$$
                    B'_v=B_v+s_i(\gamma_v-\gamma'_v),                \tag{4}
$$
where the primed digit comes from the already changed parent. Other roots and their descendants remain unchanged. For a family of permutations $A(s)$ define
$$
       e(A)=\mathbb E_s\,d_{\mathrm{TV}}(A(s)_*\mu,\mu)
$$
with auxiliary uniform independent signs. Then $e(T)\le2\kappa$. To see it, (3) first gives this latter TV bound for $F_{x\oplus e_j}^{-1}F_x$ separately for each target $x$. On the input slice $\alpha$, that permutation is $T_s$ for $s_i=(-1)^{x_i+\alpha_i}$, outputting on the *disjoint* slice $\alpha\oplus e_j$. Total variation is a sum over those disjoint slices. Averaging over $x$ makes $s$ uniform on each input slice separately, giving exactly the stated average of TVs, even if $\mu$ has a nonuniform root marginal.

We will use
$$
 e(A^{-1})=e(A),\qquad e(AB)\le e(A)+e(B),\qquad e(A(s^i))=e(A(s)),
$$
where $s^i$ flips sign $i$. In the last equality the notation means reindexing the family before taking the expectation. No commutativity or statistical independence of the moves is used. If a permutation is assembled on pieces of state space, on each of which it agrees with a permutation preserving that piece, the resulting TV error is at most the **sum** of the errors of those whole permutations. This follows by summing absolute discrepancies on each piece. Partitions may vary with $s$. Pointwise inversion of a whole permutation for some signs does not alter its TV error at those signs.

## 3. An operation isolating an ordered path

Fix a projection onto the same chosen digit set along every link between two word levels. Let $f(b)$ be the vector of these digits of the usual representative of $b\in\mathbb F_p$. An ordered path $\pi$ of length $k$ specifies the root, the distinct players (in order) and $k-1$ digit decisions. Its terminal node has a single scalar pad. We build families of words in moves (4) such that through level $k$ their net action is **only** a translation of that pad by a fixed nonzero $\delta$. The words may act below level $k$ and must be lifted when a child is to be addressed. This is why isolating a coordinate in an abstract quotient of the tree would not be enough.

At player $i$ at depth one apply $T_s$ and then $T_{s^i}$. This fixes the roots and translates just that one level-one pad by $2s_i(2\alpha_j-1)$. Inversion if necessary gives a translation by 2. The two choices partition by the root bit, which the composite preserves. Powers give any desired fixed step. The word uses sign flips only at $i$.

For the induction suppose $A(s)$ makes the stated shift at $\pi$ using sign flips only among its players, and append a new player $i$. The elementary moves in its word all see the **same** sign $s_i$ on that child, so (4) telescopes on each child with this player,
$$
         \Delta B_{\pi,i}=s_i\big(f(b)-f(b+\delta)\big),\qquad b=B_\pi .
$$
The vector on the left includes the digit choices for this last link. $A(s^i)$ gives the opposite sign with the same parent shift. Apply chronologically
$$
      A(s),\quad A(s^i),\quad A(s)^{-1},\quad A(s^i)^{-1}.              \tag{5}
$$
The root and all pads through level $k$ return. Through level $k+1$ the only change is
$$
        2s_i\big(f(b)-2f(b+\delta)+f(b+2\delta)\big)                  \tag{6}
$$
on the displayed group of children.

Here are the ordering and locality details. Each word is selected, if necessary, using only signs on the path, the root bit and **strict ancestor** values along the selected path. On those inputs it is unchanged by $s\mapsto s^i$ for $i$ outside the path. Its action for any fixed such choice on any other node uses only that node's ancestors and the signs of players on that ancestral chain. This follows by iterating (4). In the four parts of (5), all the state variables used for selecting $A$ are fixed at the part boundaries. The same word and its inverse can therefore be used, including at a shifted parent value. On a different parent path all its ancestors and that parent are fixed at the boundaries, so the four translations on its children cancel in inverse pairs. The parent can contain player $i$ earlier, and the two forward words need not act the same there. On the selected parent the other children have identical forward actions under the two sign choices. Their second forward action at $b+\delta$ is undone by the first inverse from $b+2\delta$, and the remaining inverse undoes the action at $b$. This checks even different orderings of the *same* set of players. Newly selected words below will again use decisions only at strict ancestors of the new target, maintain those ancestors at the final boundary, and use flips only along the new path. Thus this locality argument continues through every level. In particular applying (5) on projected states never needs a choice based on a descendant.

By conjugating (5) with $A(s)^l$ and its inverse we get (6) at $b+l\delta$ instead of $b$, still fixing everything through the tested depth except those children. The conjugations cancel on the children because (5) fixes all of their ancestors. The cost in $e$ of this family is at most $(4+2|l|)e(A)$.


## 4. Perfect privacy, all but one digit

Project onto the $w-1$ least significant digits. With $\delta=1$ the vectors
$$
             f(z)-2f(z+1)+f(z+2),\qquad z\in\mathbb F_p
$$
span $\mathbb F_p^{w-1}$. Any linear combination of the selected digit functions annihilating every second difference is affine in $z$, by constant first differences around the cycle. It is zero at $0$ and $2^{w-1}<p$, so is identically zero. Evaluation at the lower powers of two kills each coefficient. This proof uses an omitted digit. With all digits, the integer value function would itself be a nonzero annihilator.

By Section 3, conditional on the parent value, all translates and scalar multiples of these vectors can be realized on the child group. Choosing one product per parent value costs nothing under exact invariance. It preserves that partition, so again gives an invariant permutation. This establishes the induction with unit shifts. At level $R$ these are translations of individual terminal coordinates, independent of the rest of the projection. Thus those coordinates are jointly uniform even conditional on the rest. Their number is $n(n)_R(w-1)^{R-1}$. This gives the entropy claimed in (1) on the seed side.

## 5. Inverse-polynomial leakage without a factor $p$ per step

The preceding proof might assemble a whole prime's worth of cases and iterate through arbitrarily long cycles at each stage. Since $p$ can be exponential in $n$, use the following shorter words instead. Put
$$
 d=\left\lfloor\min\left\{\frac{w-6}{2},\frac{cn}{16R}\right\}\right\rfloor,\qquad
 D=2^d,\qquad \delta=2D .
$$
For large $n$, $d\ge1$ and $p>32D^2$. Use the $d$ binary positions $d+1,\ldots,2d$ only, the digits of $\lfloor b/\delta\rfloor$ modulo $D$ for a representative in $[0,p-1]$. This projection is allowed by the original interface. The fixed translation at level one costs at most $8D\kappa$ in $e$, by the two root cases after the two moves and powering by $D$.

At any $b$ and for each $1\le h\le d$, choose $-D-1\le l\le D-1$ so the three ordinary integers $b+(l+j)\delta$ for $j=0,1,2$ stay in $[0,p-1]$ and
$$
             \lfloor b/\delta\rfloor+l=2^h-2\pmod D .
$$
Use $l=0,\ldots,D-1$ if $b$ lies in the lower half and $l=-D-1,\ldots,-2$ otherwise. Both ranges cover every residue and the margin follows from $p>32D^2$. In the upper half the last admissible position here is $-2$. Taking $-1$ instead could wrap the third evaluation, for example $p=131,D=2,b=127$. Let $e_0,\ldots,e_{d-1}$ now denote standard basis vectors on the selected positions and set $e_d=0$. The second difference inside the parentheses of (6) at this translate is the **integer** vector
$$
             C_h=-2e_0-\sum_{j=1}^{h-1}e_j+e_h .
$$
Indeed the three low $d$-bit strings represent $2^h-2,2^h-1,2^h$ modulo $D$. This includes the last transition to zero and the case $d=1$.

Each $D e_j$ is an integer combination of these $C_h$ with coefficient absolute sum at most $2D$. For $j\ge1$ use
$$
   D e_j=\sum_{h=j}^{d-1}2^{d-1-h+j}(C_h-C_{h+1})
$$
by $C_h-C_{h+1}=2e_h-e_{h+1}$. For $j=0$ use $(D e_1-D C_1)/2$ with $e_1=0$ when $d=1$. The preceding coefficients for $D e_1$ are all even. Inverting the sign of (6) if needed, the resulting child translation is $2D e_j$, precisely the step for induction, with no division modulo the large prime.

For each $h$, the choice of $l$ based on $b$ is among $2D+2$ permutations preserving that parent, so its error costs at most $(2D+2)(6+2D)e(A)$. The sign correction does not cost a sum over all signs. For the next word the total is at most
$$
          2D(2D+2)(6+2D)e(A)\le 32D^3 e(A).
$$
These are bounds on TV propagated through permutations, not a claim about the client's running time. Selection of a whole preceding word in a conjugation is already charged at its previous bound. No product over all possible parent *values* $p$ is used. At level $R$ a pure coordinate translation therefore has distance at most
$$
     \rho=(32D^3)^R\kappa \le 2^{-cn/2}
$$
for all sufficiently large $n$, since $3dR\le3cn/16$ and $R=O(\log n)$. This terminal action is the same for every auxiliary sign vector.

Fix any selected terminal coordinate and condition on all other coordinates of the right object. The conditional law on $\mathbb F_p$ has, on average, TV distance at most $\rho$ from its translate by $\delta$. Along this single cycle the drop from the largest probability to the smallest is at most that TV (sum just the positive drops). Thus the mean largest probability is at most $1/p+\rho$. By the min-entropy bound and Jensen the conditional entropy is at least
$$
           -\log_2(1/p+\rho)\ \ge\ \min(1,c/2)\log_2 p-1 .
$$
Sum these lower bounds by the chain rule, using that conditioning on *all* other coordinates only decreases entropy. The coordinate count now is $n(n)_R d^{R-1}$. Since $d=\Theta_c(\min(w,n/R))$, this gives (2) at the entropy level.

## 6. Charging both servers and all rounds

Write $Z_R,Z_L$ for the two reconstructed objects on the chosen projection at the reference target, and let $J_0$ be the bit length of literal names for this projection. The bijection $F$ at this target satisfies $Z_L=F(Z_R)$ except with probability at most $\eta$. The binary entropy bound with an error flag and then an arbitrary name gives
$$
 I(Z_R;Z_L)\ge H(Z_R)-H_2(\eta)-\eta J_0
$$
for $\eta\le1/2$. The last two terms are zero in (1) and $o(1)$ in (2) because $J_0\le2^{O(a^2)}$. For deterministic servers each reconstructed entropy is bounded by the bits received. With independent private tapes use the cut argument of [TABLES](../pir-shared-stage-round/TABLES.md). Given a complete transcript across one server's cut, consistency is a separate predicate on that tape and on all other tapes jointly. Conditional independence and data processing bound the mutual information by the entropy of the cut transcript. Count all boundaries, choices of timing and lengths. Therefore every cut pays the same lower bound in both directions combined. A shared random oracle available to both servers and hidden from this count is excluded.

With padding to nonpowers of two one can instead work on any full subcube of labels, using its players and roots only, with parameters recomputed or bounded from the actual scheme. The theorem as stated on powers of two is already a test of a purported strict order saving for all large databases.

See [pad_check.py](pad_check.py) for independent finite evaluation of the lifted words, failure of an all-digit independence claim, and the actual pruning decoder. Its checks are not proofs of asymptotic communication or the external BPP identity.
