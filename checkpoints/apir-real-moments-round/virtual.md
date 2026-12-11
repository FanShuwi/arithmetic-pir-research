# One physical upload for all virtual binary parity words

This changes the dyadic query. Fix $B=2^w$, $w\ge2$, a public binary string $u$, and one honest hidden bit $X$. For each $A\subseteq[n]$ with $d=|A|<w$, independently sample $b_A$ in $\mathbb Z/2^{w-d}$. Give the right endpoint $b_A$ and the left endpoint $y_A=b_A+X\prod_{i\in A}u_i$ in the same ring. Encode each in its fixed $w-d$ bits. From its own address the left can compute, for **any** $M\subseteq[n]$,

$$
Y_M=\sum_{A\subseteq M,\ |A|<w}(-2)^{|A|}y_A
   =\beta_M+\chi_M(u)X\pmod B,\qquad
\beta_M=\sum_{A\subseteq M,\ |A|<w}(-2)^{|A|}b_A .
$$

Indeed the signal is the product $\prod_{i\in M}(1-2u_i)$; all omitted terms are multiples of $B$. Reducing the smaller coefficient rings does not change the displayed equality. For one old label, each of the two uploads and the fresh randomness have length

$$ h(n,w)=\sum_{d=0}^{\min(n,w-1)}(w-d)\binom nd. $$

There are $n+2$ bits per label when $w=2$. For $w=O(a)$ the logarithm is $O(a^2)$. With $r$ labels these allocations are $rh(n,w)$ per endpoint, in addition to the public-mask/old address portion. Given the previous seed and $u$, the entire new left block is independent uniform, by translation of the product of its coefficient rings. The right block is fresh independently of target. Thus stacking finitely many prescribed blocks preserves whole-query perfect marginal privacy under the original binary masking, with fixed fair-bit lengths. Every modular word identity holds on every seed. This gives no downloads until a readout is specified.

The image module for the full mask family has exactly $2^{h(n,w)}$ elements for unrestricted coefficients, by triangular subset Möbius inversion on $M$. Equivalently the integer Walsh matrix has subset-zeta factorization $Z\,\operatorname{diag}((-2)^{|A|})Z^\top$. The optional entropy interpretation assumes an additive mask law invariant under the whole indicated subgroup. The allocation above suffices without assuming such a necessity for arbitrary query distributions.

## Why the original integer lift cannot simply consume the virtual table

For a fixed hidden seed the archived common-cut interpolation needs a simultaneous lift for the two signs as the virtual query runs. An adaptive catalog of cut assignments may contain arbitrary different cuts $c_j(M)$ for different masks. The client may select its catalog index after seeing the full seed. Let $L$ distinct nonempty masks need service for one label and set $q=B/2$. Under the physical coefficient sampler, conditional on the parity of $b_\varnothing$, the $\beta_M$ are pairwise independent uniform residues of that parity. To check a pair, condition on all coefficients of degree $\ge2$. The common term $(b_\varnothing-\operatorname{parity}(b_\varnothing))/2$ is uniform modulo $q$. A singleton in the symmetric difference supplies an independent uniform difference modulo $q$ with unit coefficient. The same argument permits any fixed public additive offset for each mask, adjusting its parity class.

For a prescribed $c_j(M)$ exactly one residue of the corresponding class is forbidden (either $c_j(M)$ or $c_j(M)-1$). The number $Z$ of offending masks has mean $L/q$ and variance $L(q-1)/q^2$. By Cauchy–Schwarz, $\Pr[Z=0]\le(q-1)/(L+q-1)$. Thus a catalog covering all honest pads with a simultaneous two-sign lift must satisfy

$$J\ \ge\ 1+\frac L{B/2-1}.$$

There is also an actual-edge version for *target-independent templates* and a fixed hidden bit $X=1$. Vary $u$ independently uniformly: distinct nonempty masks have pairwise independent sign values. For each mask exactly one of the two candidate pad residues causes a crossing at its *actual* sign, giving hit probability $1/B$, with pairwise independent hits. This gives $J\ge1+L/(B-1)$ even without testing both signs at that edge. For instance assign the first $w-1$ singleton pads values producing increments $2,4,\ldots,2^{w-1}$, set all others to zero, and use an extra independent coordinate of $u$ to set the sign. A mask family shattering these $w$ coordinates realizes both signs at every even residue; no scalar common cut works on that edge. A left computation that changes the templates as a function of its raw words, a different cut for every monomial with a compressed readout, or a joint decoder might evade the catalog bound. Its dimensions must be counted separately. Combined with [the support count](pruning.md), small lists of entire cut assignments cannot replace the exponentially many mask types needed by the explicit-syndrome recursion when each assignment must serve that mask bank simultaneously.

A complementary statement needs no particular lift at all. Fix the prior hidden bit values. Suppose the coefficient family at the top of a parent must equal a nonconstant function of them, on every fresh pad seed, with a common fixed nonzero scale. For each fixed $u$, the *entire* fresh table $y$ is uniform independently of $X$. Consequently the mean over fresh pads of any left-only function of $(u,y)$ is independent of $X$, even if it reads all virtual residues nonlinearly. The same holds after the prescribed public Fourier projection. Averaging divides by a power of two, valid in every odd characteristic. Thus residues alone with a fixed public extraction cannot retain this top coefficient. A selector or normalization depending on the hidden pad seed, extra side information from previous public words, or a surviving terminal parent changes the assumptions. In particular this is a statement about the standalone lowering input, not every use of the entire growing query.

## The cut-free multiplicative identity and its remaining obstruction

For $w=2$ put $b_j=b_{\{j\}}\bmod2$ and work in Gaussian coefficient pairs with $\iota^2=-1$. Then the physical local computation satisfies

$$
\iota^{Y_M}=\iota^{b_\varnothing}\chi_M(b)
       \left((1-X)+\iota\,\chi_M(u)X\right)
$$

on every seed and for every mask. The server only uses $Y_M\bmod4$. The hidden per-slot phase $\chi_M(b)$ is itself a Walsh character of $M$. With distinct hidden slots $\gamma$, their coefficient vectors $b_\gamma$ are independent. Even choosing a code $C$ after seeing the seed, a common phase across all these slots for every $M\in C$ requires $C\subseteq\langle b_\gamma-b_1\rangle^\perp$. For $n$ distinct slots there are honest seeds with differences spanning $n-1$ dimensions; no such common code can have dimension two on that seed. This is a constraint on a *common* phase, not on arbitrary use of the whole matrix of phases.

The independent directions at the root are forced even if the pad law may be correlated. Here is the exact scope. The right query contains the original $n$-bit mask $\alpha$ and the root coefficient pads, the left contains $u=x\oplus\alpha$ and the normalized coefficient words $Y_j=\beta_j+\alpha_j v(u)$ for every root bit $j$, where $v_A(u)=\prod_{i\in A}u_i$. Both complete views have target-independent laws. Thus $\alpha$ is uniform and the pad law $\pi_\alpha$ conditional on $\alpha$ is target-independent. At fixed $u$, choose the targets so that $\alpha=0$ or $e_j$. The same left marginal forces $\pi_0$ to be the translate of $\pi_{e_j}$ by $e_j\otimes v(u)$, for **every** $u$. Subtract the relations for $u$ and $0$. Boolean Möbius inversion on the vectors $v(1_B)-v(0)$ isolates every nonempty-coordinate generator, including in the different-sized coefficient rings. Consequently $\pi_0$ is invariant under the full nonempty-coordinate subgroup separately in every root slot. Given the empty-coordinate pads, all nonempty-coordinate pads are jointly uniform. The other $\pi_\alpha$ are translates by the same fixed-$u$ marginal argument. Thus correlating the original root pads to force common slot phases cannot preserve exact privacy in this upload. This argument does not impose independent digits on arbitrary subsequent derived labels.

In the $w=2$ representation the two endpoint singleton matrices differ by the rank-one binary matrix $X u^\top$. This gives a specific way to pursue the matrix direction: try to decode on these raw matrices while retaining the distinct row phases, instead of enumerating an unwrapping or forcing all slot phases to align. The unresolved test is whether the two endpoints have a uniformly generated low-width contraction for all independent row-phase shifts, with the same coefficient identity on the next layer. None of the counted local improvements proves that.

Run `python3 -B virtual_check.py` for exact small residue, joint-marginal, coverage, actual-wrap and phase tests.
