# Consequences for real uploads, including postprocessed and sparse directions

Use [PAIRING](PAIRING.md), and set $N=2^n,\ a=\log_2 n$. A restriction to a $w$-dimensional subcube tests $2^w$ independent coordinates of that same database using the original protocol. This changes neither seed nor query distribution. Bounds for all sizes follow by testing a full binary cube of size $2^{\lfloor\log_2 N\rfloor}$ when that labeling is present. The error assumption in these applications is per database and per target $\le N^{-c}$ with any fixed $c>0$, including zero. This is more than enough for (2)–(3) of PAIRING. In the one-bit case split off $b\ge 2^{w/2}$ first, since it already gives a strong lower bound.

## 1. The short sparse upload test

Suppose the shifts in an abelian 2-group of exponent at most $2^h$ are sums of $S$ arbitrary group-valued functions each of at most $k$ of the $n$ positions. This permits arbitrary reuse and mixing by additive maps. Let $h=o(a)$, $k=n^{o(1)}$, and
$$
              \log_2(2S)\le (\gamma+o(1))a^2,\qquad 0\le\gamma<1/4 .
$$
Then for one bit on the left, **even with arbitrary nonlinear answers and decoder**, the actual right download satisfies
$$
             \log_2(b+1)\ \ge\ n^{\,1-2\sqrt\gamma-o(1)}.       \tag{1}
$$
The bound holds also under (1) of PAIRING with an edge-selected palette such that $\log_2 P=n^{o(1)}$. More generally the tradeoff is
$$
           \log_2(b+1)+O(a\log_2(2P))\ \ge\
                       n^{\,1-2\sqrt\gamma-o(1)}.                \tag{2}
$$
In particular if $S=2^{o(a^2)}$, preserving a short right download requires $\log_2 P\ge n^{1-o(1)}$. An XOR selected from a bank of $b_L=2^{o(a^2)}$ left bits using at most $t$ of them has $\log_2 P\le t\log_2(1+b_L)$, by counting ordered choices with padding. Such a scheme must actually use $t\ge n^{1-o(1)}$ somewhere. For two binary linear answers with any decoder, (2) and the reverse-role test imply both widths must be at least $n^{1-o(1)}$ if both logarithms are $O(a^2)$ and $S=2^{o(a^2)}$. This last conclusion alone falls far short of excluding those widths. The test gets its strength for small palettes, especially one-bit proposals.

**Proof.** For any $\sqrt\gamma<\theta<1/2$, choose $w=\lfloor n^{1-\theta}\rfloor$ positions uniformly without replacement. For any key the probability of hitting at least $d=\lceil\theta a\rceil$ positions is at most $\binom kd(w/n)^d$. Thus with probability $1-o(1)$ all keys hit fewer than $d$, since the log union estimate is at most $(\gamma-\theta^2+o(1))a^2$. Fix such positions, and the other bits arbitrarily. Then $L=d+h$ suffices for a constant last shift. Apply (2) of PAIRING, with $w/2^L=n^{1-2\theta+o(1)}$. Since the choice of fixed $\theta$ is arbitrary, this gives the exponents asserted, where $n^{c-o(1)}$ in a lower bound means that every fixed smaller exponent works eventually. This argument also works with a small-image exceptional remainder as specified in PAIRING when its cost fits the final count.

If the $S$ functions are individual conjunctions of literals, their widths can be **unbounded**. First keep each coordinate independently with probability $1/2$ and otherwise fix it to a fair bit. Remove duplicate literals and contradictory terms. A term of width $K$ survives with probability $(3/4)^K$. With probability $1-o(1)$ all surviving terms have width at most $O(a^2)$, and at least $n/3$ bits remain free. Apply the preceding argument on that cube. The same extension applies to disjunctions via complementation. This includes direction coordinates that are arbitrary sums of such terms with the stated total count.

## 2. From the shift description to a communication lower bound

There is a necessary distinction between the number of source terms and paid bits. If the source list is huge while an additive circuit computes it from a much shorter upload, (1) need not apply to that circuit. In particular the size of a formal expansion is not in general an upload cost.

But for one actual binary shift bit per arbitrary key, with $k=n^{o(1)}$, or one shift per monomial of any width, $S$ is bounded by the upload length. The same holds if the public description uses at most $C\, 2^{o(a^2)}$ such terms throughout, where $C$ is the total number of bits. In this case for the one-bit interface or the stated small palettes
$$
              \log_2 C\ \ge\ (1/4-o(1))a^2.                    \tag{3}
$$
Otherwise pass to a subsequence with a fixed smaller leading coefficient and use (1). In the one-bit binary translation proposal the widths are $m,m,1,b$ with $m=\log_2|G|$. For a left linear row $H$ and $B_r[x,:]=e_x+H(r+v(x))$, a row-basis answer on the right is exact at $b=\max_r\operatorname{rank}B_r$. Hence (1) applies to this **maximum itself**, allowing an unrelated right space at every seed. Unlike [UNITS](UNITS.md) and [CIRCUITS](CIRCUITS.md), there is no union of the decoder spaces over all seeds on the left side of the bound.

For arbitrary *dense* Boolean coordinates of degree $\le d$, no sparsity is required for the direct full-cube version
$$
            \log_2(b+1)+O(d+1)\ \ge\ n/2^d\quad(P=1,\ d\ge1)
$$
in an elementary abelian group under (3) of PAIRING. Thus $\log_2 b=O(a^2)$ requires $d\ge a-2\log_2 a-O(1)$ for large $n$. An arbitrary high-degree function hidden among a few exceptional shift bits can instead be covered by the small-image variant of PAIRING.

## 3. A circuit version

A short *nonlinear* combination of many monomials might evade the term count in Section 2. In fact (1)–(2) still hold if the displacement is a sum of $G$-valued multiples of a bank of Boolean outputs from an unbounded fan-in AND/OR circuit with negations and total size $S$ (including outputs), of fixed depth. The final group sum is unrestricted. The same proof works at depth $D=o(a/\log a)$ with the estimates below. The circuit here only describes **the displacement as a function of the target**. No condition is imposed on the separate server computations. In particular (3) holds if the displacement circuit has size $\le C\,2^{o(a^2)}$ under these assumptions. This is a restriction on the lookup scheme and does not count server runtime as communication.

Here are details using the random restriction argument of [Håstad, Chapter 4, switching lemma](https://www.csc.kth.se/~johanh/thesis.pdf#page=24). We include a counting proof of the decision-tree version to fix the parameters. On remaining input bits let each be free independently with probability $p$ and otherwise fixed to a uniform bit. A DNF with terms of width $\le t$ has probability at most
$$
                   2(16pt)^s                                     \tag{4}
$$
of having canonical decision tree depth at least $s\ge1$, when $16pt\le1/2$. The dual holds for CNF. Indeed the tree takes the first not-yet-falsified term, tests all its free variables in order and continues until a constant is known. Empty satisfied terms terminate. For each bad restriction fix a long path, stopping after the whole batch that first reaches depth $s$, at length $l\in[s,s+t-1]$. Change the $l$ free positions to the settings satisfying their respective terms. Record their positions *within those terms*, the ends of the batches and the actual path bits, with at most $(4t)^l$ choices. The restriction is recovered by finding the first satisfied term, reading the positions of its batch and changing just those positions to the recorded path bits, then repeating. Earlier terms stay falsified at each step since the earlier path and the initial fixed bits already falsify them. The selected term is satisfied because its whole remaining free part is one batch. Restore all recorded positions to free at the end. The probability weight of an original restriction divided by its image weight is $(2p/(1-p))^l\le(4p)^l$. Summing over lengths proves (4). Terms are preprocessed as in Section 1.

Move negations to the inputs by keeping both polarities of every gate, at most doubling the count. Let $t=\lceil 8a^2\rceil$. At each depth except the last, apply a further independent restriction of retention $1/(64t)$ to the surviving variables. Conditional on earlier success, all shallower gates have decision trees of depth at most $t$ on the current free bits. An OR of such gates is a width-$t$ DNF by taking the 1-leaves, and an AND a width-$t$ CNF by the 0-leaves. This description has no gate-count cost in (4). A union bound over all gates and depths gives failure $o(1)$ for retaining the depth cap. At the final step take retention $p=n^{-\theta}$ and demand depth $<d$ with $d=\lceil\theta a\rceil$, **including all earlier outputs** in this last step. By (4) the log union estimate is $(\gamma-\theta^2+o(1))a^2$, again strictly negative. One can use a dummy final layer. With probability $1-o(1)$ there remain at least half the expected $n^{1-\theta}(64t)^{-O(D)}=n^{1-\theta-o(1)}$ free positions, by independent thinning before conditioning on success. Each output is now a sum of conjunctions of width $<d$ via its accepting leaves. There is no need to bound the number of these conjunctions to apply the full-cube proof, so (1)–(2) follow.

## 4. What remains open

The circuit version does not handle recursive XOR or higher MOD gates inside the AND/OR layers, nor adaptive target-dependent server interaction, arbitrary noncommuting query permutations or the lack of a common translation mask. In particular a general two-server protocol can have wide left answer spaces with exponentially many possible public contractions. The explicit scheme of the preceding checkpoint uses exactly this freedom, in addition to its large specified upload. These tests do not contradict that upper bound and do not establish (3) for general two-server PIR.
