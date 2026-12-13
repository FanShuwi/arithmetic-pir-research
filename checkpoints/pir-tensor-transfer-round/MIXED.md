# Products of different prime powers

The test of [PAIRING](PAIRING.md) extends to translations of a single finite abelian group whose exponent is divisible by several primes at once. This matters when the client is free to combine everything from the two replies. Killing one branch in isolation, or reducing the database modulo a different prime, would not suffice. The argument here uses binary data, binary final bits and the *whole* displacement. No reply is projected onto a prime component.

## Result

Fix a finite nonempty set of primes $\mathcal P$. The seed is uniform on a finite abelian group $G$ of exponent dividing $\prod_{p\in\mathcal P}p^{h_p}$ with $h_p\ge1$. Use the same one-bit, palette or linear-bank models as in PAIRING. Queries are $r,r+v(x)$. The actual communication in bits is $\lceil\log_2 |G|\rceil$ per upload, the actual left width (one for the one-bit test), and $b$ on the right, for the literal uniform-address encoding. Translation gives exact privacy of each full view. Exact uniform draws can require rejection for odd orders. If the implemented pair law at each tested label is within TV $\tau$ of this ideal pair law, the same bound with an extra $\tau$ mean error applies under the ideal law. Each implemented single-server TV between two labels is at most $2\tau$ in that case. Marginal privacy alone does not imply such a coupling to the ideal **pair**.

Suppose that on the tested labels, grouped into $w$ blocks, $v$ is a sum of arbitrary functions on at most $k$ blocks each. Each block admits at least $p_{\max}=\max\mathcal P$ independent **choices** of its label, with the full product tested. Take $k\ge1$ and put
$$
 L_p=(p-1)(k+h_p-1),\qquad
 L=\sum_p L_p,\qquad T=\prod_p p^{L_p}.
$$
Under (1) of PAIRING with effective mean error at most $2^{-C_{\mathcal P}(L+1)}$, the following holds for a sufficiently large constant depending only on the fixed primes:
$$
      w\le T\left(\log_2(b+1)+O_{\mathcal P}((L+1)\log_2(2P))\right).
                                                               \tag{1}
$$
For **any** one-bit left decoder the effective error to use is that in (3) of PAIRING with $M=p_{\max}^w$ and any TV loss already added to the initial error. For two binary affine banks we may use $P=2^l$ as before. The server computations, stored tables and seed-dependent coefficient changes are free for this lower bound.

Consequently, for $N=2^n,\ a=\log_2 n$, at per-input error $\le N^{-c}$ for fixed $c>0$, a bank of $S=2^{o(a^2)}$ displacement terms each using $n^{o(1)}$ bits and with every $h_p=o(a)$ still forces
$$
            \log_2(b+1)+O_{\mathcal P}(a\log_2(2P))
                   \ \ge\ n^{1-o(1)}.                          \tag{2}
$$
For arbitrary one-bit left decoders the second term can be dropped in this asymptotic statement. Indeed restrict as in [KEYS](KEYS.md) to $n^{1-\theta}$ free bits with interactions of size at most $\lceil\theta a\rceil$, for any sufficiently small fixed $\theta>0$. Group them into blocks of $\lceil\log_2 p_{\max}\rceil$ bits, fixing the remainder. This keeps $w=\Omega_{\mathcal P}(n^{1-\theta})$, while $T\le n^{\theta\sum_p(p-1)\log_2 p+o(1)}$. Either $b\ge 2^{w/2}$ or the effective error is sufficiently small. Take $\theta$ arbitrarily small. The same reasoning applies to the circuit formulation there. This estimate would have no such scope for unboundedly many primes or when the total number of steps grows too quickly. It does not refer to a scheme with a nonuniform slot permutation merely because its projected addresses have prime moduli.

## 1. Line codebooks in an array

For fixed $l\ge2$, suppose one has a public domain within a side-$m$, order-$l$ array. Each line parallel to each axis is predicted on the domain by one of $\le 2^B$ public words on it, $B\ge1$. At every included entry each line prediction has unconditional error at most $\delta$ over a common distribution of data. Let $q$ be the fraction of the full array included. Then for every positive integer $t$ there is a public codebook of log size at most $t^{l-1}B$ predicting the entire partial array with expected error, as a fraction of the full array, at most
$$
                8^l(q\delta+B/t).                             \tag{3}
$$
Selected line words, including all entries on a line, can depend on the data. The domain and codebooks do not.

For order one the assertion holds by hypothesis. For higher order sample $t$ independent uniform values for the first index. Encode the corresponding slices with their order-$(l-1)$ codebooks, which work in the remaining directions. On each first-coordinate line choose a word from the original line list minimizing sampled disagreements with these approximations on the domain. To see that this works, compare the empirical errors of **each fixed candidate against the truth**, not against the noisy sampled estimates. The maximum expected positive excess of true over twice empirical loss in the sense of PAIRING Section 2 is bounded by $8(B\ln2+1)/t\le16B/t$. Empirical errors here again include zeros for points outside the domain. For the selected candidate the empirical loss against truth is at most that of the original line predictor plus twice the empirical error of the sampled slices by the triangle inequality. Hence if $E_{l-1}$ denotes the averaged slice loss, the mean loss is at most $2q\delta+4E_{l-1}+16B/t$. Applying the induction bound with the mean slice density $q$ gives (3). Average over data and then fix one public sample. This proves the size bound without paying to encode a list of positions or a fresh prediction per line.

## 2. Real queries, changing label alphabets

Order the primes from largest to smallest. Run $L_p$ stages of arity $p$ in that order. Write $l_j$ for stage $j$'s arity, $0\le j<L$. The current label at stage $j$ lies in $\mathbb F_{l_j}^w$. At a switch to a smaller prime take a fixed coordinatewise injection of its alphabet into the former one, using the identity when there is no change. Keep the last alphabet at termination. In the formulas below, $\iota_j$ is the resulting map **from the next cube into the current one**.

Set $g=v$ and $Y=X$ initially. At a step of arity $l$ consider the full product of independent labels $x_1,\ldots,x_l$ on the current cube. At a fixed seed $r$ the required bit is
$$
            \bigoplus_{i=1}^l Y(x_i)\ \oplus\
                   H_{r+\sum_i g(x_i)}(X).
$$
In coordinate $i$ use the old word at seed $r+\sum_{j\ne i} g(x_j)$ and the parity of the other $Y$ terms. Keep only entries on which **all** old domain requirements hold. For a uniform $r$ averaged with the labels, the left address $s=r+\sum_i g(x_i)$ is uniform independent of those labels. At fixed $s$ and fixed stage history the requirements reduce to the same single-label test $(s-g(x_i),x_i)$ for independent $x_i$. If the old density is at least $\mu$ on average over histories, the new one is at least $\mu^l$, by convexity.

Let $A=8^{p_{\max}}$, $K=8A$, and $\delta_j=2^{-8}K^{j-L}$. Start with effective error $\le\delta_0/2$, so selecting a color and pruning as in PAIRING gives $\mu_0=1/(2P)$. Set $\mu_{j+1}=\mu_j^{l_j}/2$. Use (3) at each seed and history with $B=b_j+1$,
$$
 t=\left\lceil\frac{B}{\delta_j\mu_j^{l_j}}\right\rceil,\qquad
                 b_{j+1}=t^{l_j-1} B .
$$
Mean error over the whole array and the parameters is at most $2A\delta_j$ times mean domain density. Prune entries with error over data above $\delta_{j+1}$. This loses at most a quarter of the included mass.

Only now draw independent uniform shifts $d_i$ in the current cube and restrict $x_i=\iota_j(z)+d_i$, where $z$ is the new label. Every fixed $z$ sees an independent product of $x_i$ before the shifts are fixed. Thus the density bound on average and error bound on retained points needed for the next stage both hold. New history includes these shifts. Update
$$
 g'(z)=\sum_i g(\iota_j(z)+d_i),\qquad
 Y'(z)=\bigoplus_i Y(\iota_j(z)+d_i).
$$
Here the first sum is in the actual group and the second in bits. This builds a family of counting tests. These are not additional queries in the protocol.

With $T_0=1,\ T_{j+1}=T_jl_j$ we have $\log_2(1/\mu_j)\le T_j\log_2(4P)$. The recurrence for $b_j$ gives
$$
 \log_2(b_{j+1}+1)
 \le l_j\log_2(b_j+1)
    +O_{\mathcal P}(L-j+1+T_{j+1}\log_2(4P)).
$$
Divide by $T_{j+1}\ge2^{j+1}$ and sum, obtaining $\log_2(b_L+1)\le T(\log_2(b+1)+O_{\mathcal P}((L+1)\log_2(2P)))$.

## 3. Vanishing at each prime, and distinct leaves

At the start of the $p$ phase each original summand, including all its translated copies, still depends on at most $k$ blocks because the injections and translations act separately on each block. Project **in the algebraic analysis only** to the $p$-primary part of the seed group. On a function of those blocks apply the translation operators on $\mathbb F_p^k$ before restricting to the smaller alphabet in the last step of the phase. Write $D_i=T_{e_i}-1$ for a unit-coordinate translation minus the identity. Each stage operator is a sum of $p$ translations and belongs to the ideal $(p,D_1,\ldots,D_k)$, since the translations are polynomials in $1+D_i$ with constant one. Give $p^s D^\alpha$ weight $(p-1)s+|\alpha|$. Products of $L_p$ such stage operators have weight at least $L_p$ in every term. The reduction
$$
                D_i^p=-\sum_{t=1}^{p-1}\binom pt D_i^t
$$
never reduces weight because every displayed coefficient is divisible by $p$. Modulo $p^{h_p}$ the only surviving terms at that weight are multiples of
$p^{h_p-1}\prod_{i=1}^kD_i^{p-1}$. This operator gives a constant function since multiplication by any $D_i$ kills it. The assertion holds also on dummy unused blocks. Later phases preserve constancy. Consequently the final $g$ is constant in the **entire group**, not merely one residue.

At each final label the expression $Y$ is an XOR of $T$ original entries, each leaf an injective map of that label. For a given final label, two distinct paths coincide with probability $\le 2^{-w}$ over the shifts. Indeed take the earliest stage, in order from the original cube, where the paths choose different copies, freezing all later stages. The two shifts there are independent uniform and all maps through the preceding common stages are injective. If $\binom T2 2^{-w}>\mu_L/2$, (1) follows already from the bound on $1/\mu_L$. Otherwise after deleting coincident-leaf labels some history and seed retain at least $\mu_L/2$ of the final cube. For any label at most $T^2$ labels, counting itself, can intersect its leaf set since each path is injective. Greedy selection yields at least $2^w\mu_L/(2T^2)$ disjoint nonempty leaf sets. Their XORs are independent fair bits. As in PAIRING the last single bit $H$ suffices beyond the approximant, and $b_L+1\ge 2^w\mu_L/(4T^2)$. The preceding log-size estimate proves (1).
