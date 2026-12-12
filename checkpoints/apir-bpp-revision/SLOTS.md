# Exact single-slot masks by two possible scales per layer

**New implementation result relative to the concurrent checkpoint.** Keep the complete partition, lowering schedule, base-field representation bits and moment choices of [the prime-word variant, section 4](../apir-stat-upper-round/refine/RESULT.md), commit `95f03eef0d540bed6eb8c9412bb59008ade85031`. Let $H<p\le Q_0=4n2^n+2$ as in that proof. We keep its two short single-slot uploads, eliminate **all** statistical distance and keep zero error on **every** fair tape. The price is at most a factor $2^R=n^{O(1)}$ in downloads, where $R=24\lfloor\log_2(a^2)\rfloor+12a$. In the range $H<p\le n^c$ for fixed $c\ge1$, even the **total** physical communication is $(1+o(1))$ times the statistical implementation and remains smaller by $2^{\Theta(a\log a)}$ than its given complete-cut implementation. No claim of a better order in the global worst case is intended. The orbit rotation itself is the familiar APIR fair-slot trick. Using a full history of **two** nonzero step sizes to protect a formal recursive correction is the extra step.

## 1. Couple a layer, not a coordinate

For fixed $i,\alpha$ and preceding raw masks, the prescribed translations in layer $j$ form one vector
$$
v=(\chi_W(u)x_\gamma)_{W,\gamma}\in\mathbb F_p^{P'_j},\qquad u=i\oplus\alpha .
$$
$x_\gamma$ are true hidden bits, including digits of the **unscaled** earlier pads. Work over the prime subfield for masks only. Let $G=p^{P'_j}$, $M=2^{\lceil\log_2 G\rceil}$. Choose a uniform integer slot $s\in[0,M)$ with fresh fair bits and project $s\bmod G$ to the base-$p$ vector $\beta$. Each vector has one or two slots.

If $v=0$ use the identity permutation and set $\lambda_j=1$. Otherwise, order each orbit by repeated addition of $v$, starting at its smallest numeric address. Put each address's slots consecutively in increasing order on the circular list. Rotate by the largest block size (1 or 2). If it is 2, total length is at least $p+1\ge4$. A move cannot stay within the starting block since both circular distances are at least 2, and can advance only one or two address blocks. For size 1 it advances one. The resulting projected $y$ satisfies
$$
y=\beta+\lambda_j v,\qquad \lambda_j\in\{1,2\}\subseteq\mathbb F_p^\times.
$$
Transmit the unscaled raw $\beta$ to the right and $y$ to the left, one native element per entry. Do not send $\lambda_j$ to either server.

For every fixed input target, the map of **full tapes** $(\alpha,s_1,\ldots,s_R)$ to $(u,s_1',\ldots,s_R')$ is a bijection. Recover $\alpha$ with that target, then invert each orbit rotation knowing the recovered earlier raw masks. Even though $v$ depends on all those earlier layers, this determines the same conditional permutation on each fiber. The projected entire left query has the target-independent law of independent projected slots and a uniform $u$. The right query is the projection of the original tape. Both include only a fixed role and padding in addition. One does not condition privacy on the selected multiplier, or assert independence of the mask coordinates **inside** one layer. Only the client needs the true history.

## 2. Why two scale options suffice for formal recursion

For any public guess $l=(l_1,\ldots,l_R)\in\{1,2\}^R$ use the original prime-word **formal recurrence**, with the left linear combinations of $y_j$ multiplied by $l_j^{-1}$ and the formal noise linear forms in $\beta_j$ multiplied by the same $l_j^{-1}$. The bits representing each $\beta_j$ remain unscaled old inputs to all later layers. The right server computes these bits by equality against $0,\ldots,p-1$. It never treats $l_j^{-1}\beta_j$ itself as a Boolean center.

On the matching history,
$$
l_j^{-1}y_{W,\gamma}=\chi_W(u)x_\gamma+l_j^{-1}\beta_{W,\gamma}.
$$
In the notation of the prior proof $Y_\gamma^\tau=z(s\tau)x_\gamma+l_j^{-1}\mathcal B^\tau_\gamma$. For a fixed guess, the latter noise term is independent of the virtual sign argument. The top and zero moment proof is literally valid with these scaled formal forms. Each degree and support bound is unchanged. Coefficients retained from earlier passes are those of this same guessed prefix. **Never recompute** a slot permutation as a function of a virtual sign assignment. Formal substitutions use the syntactic polynomials, with no bit simplifications. The algebra gives the per-pass identity for every fixed $l$ and all real bit centers with the displayed shift relation. Applying that identity to the true history is valid even though this history depends on the target and seed. In particular terms of distinct homogeneous degrees need no common post-hoc scalar normalization.

For each $l$ the left sends the sum of its public contributions and the right sends its entire terminal coefficient list, both in a fixed order. Both messages are local to the query. Wrong guesses have no correctness obligation. The client selects the true pair of entries and uses the original Walsh decoder. Thus the only modified coefficient is the inverse of **one or two** in an odd prime field. Nothing requires a generator of the native field, or the bits of a database element.

## 3. Cost and uniformity

Use the notation of the [concurrent refinement](../apir-stat-upper-round/refine/RESULT.md):
$$
b_p=\lceil\log_2 p\rceil,\quad h'_0=B_0,\quad P'_j=B_{\ell(j)}h'_j,\quad
h'_{j+1}=h'_j+b_pP'_j,\quad S'=\sum_{j<R}P'_j,\quad V=\sum_{t<8(a+2)}\binom nt.
$$
With one role coordinate, a common reply circuit and each shorter reply padded to the larger, the four widths are exactly
$$
(U',U',W',W'),\qquad U'=1+n+S',\qquad W'=2^R\max(1,V).
$$
The total is $2(U'+W')$. The client knows $G$ and builds orbit order using just the $p$ addresses in the current line. Bit sizes are $O(P'_j\log p+1)$ with $p\le Q_0=\operatorname{poly}(N)$. Use bounded comparisons, modular arithmetic and bit selection, no enumeration of $G$. Only digitized *known* bits are arithmetized. The right pad coordinates are in the small enumerable prime subfield and can be tested against its entries, unlike arbitrary opaque database symbols. All stage computations duplicate the existing polynomial generator at most $2^R$ times. Characteristic detection through $Q_0$, parallel generation with padding and protected inactive inverses are still polynomial. Thus $\log U',\log W'=O(a^2)$.

The last $12a$ singleton passes alone imply $\log S'\ge(12-o(1))a^2$, whereas $\log(2^R V)\le(8+o(1))a^2$. The total ratio to the prior statistical single-slot branch tends to one. When $p\le n^c$ in this window, $b_p=\Theta(a)$ rather than $w+1=a^4+1$, and the two allocation formulas have $R=\Theta(a)$ successive factors of ratio $\Theta(a^3)$. The complete-cut implementation's actual total is larger by $2^{\Theta(a\log a)}$. This is a comparison for those concrete protocols at those characteristics. An arbitrary AIS dispatcher must still pad to the largest widths among its characteristic branches, including the unbounded primes.

For an **independent** application use [the periodic branch](PROTOCOL.md) with $p>L$ and $p\le Q_0$ and its own stage and terminal counts. The same argument gives the same formulas with those substituted counts and hence logarithms $O(a^2)$. Its much larger terminal threshold does not supply the same leading-constant comparison. The argument also applies to BPP Theorem 11 at its own chosen prime. It supplies an exact bounded-coin implementation there without access to a prime-field randomness gate.

## 4. Scope

At an unbounded prime a full orbit may be too expensive to enumerate, and even identifying its characteristic is unavailable by a bounded prime loop. For that range the binary-cut branch remains necessary in this implementation. This is not a universal compiler for arbitrary PIR query distributions. It uses the common linear translation of a whole layer and a formal correction valid for every input noise. Interpreting BPP's original query as perfectly uniform on a set of odd cardinality using only a bounded number of fair bits would still be false. Here the projected distribution is deliberately nonuniform.
