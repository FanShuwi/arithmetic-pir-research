# Random matching queries with two unrestricted nonlinear servers

We can remove **both** encoder restrictions in [the random-completion test](LIFTS.md) if we control the variety of client rules instead. The client may compute a different function of both answers at every edge, selected after seeing all matchings. The quantity that matters here is how many patterns that edge can express on a *sample of words*, not how many answer strings are possible. We also get a deterministic necessary condition on graphs as a byproduct. This is a test of a query construction, not a bound on all two-server PIR.

## 1. Statement and interface

Use the two experiments in [LIFTS §1](LIFTS.md) with $N$ database bits, $M$ query names on each side, and $N$ independently and uniformly matched colours, possibly preserving different partitions into corresponding equal-size cells for each colour. Write $G$ for the public realization and $P$ for the query law with the two names independent **inside** each corresponding cell. The actual bit widths are
$$
          \lceil\log_2 M\rceil,\quad \lceil\log_2 M\rceil,\quad
          v,\quad w,\qquad d=v+w\ge1.
$$
The two download functions of the whole word may be **arbitrary**, different at every site. They are chosen after seeing $G$. If the query law is the matching or the independent-cell law, each server's full request is uniform at every target, hence the TV distance of its views for any two targets on every fixed word is zero. Take power-of-two cell sizes and $M$ if bounded fair-bit generation is desired. As in LIFTS the primary comparison is **mean signed advantage** on uniform words and positions, namely $1-2\Pr[\text{error}]$. No correct-for-all-words seed is needed.

Before drawing $G$, fix at most $2^{L_0}$ systems of menus. One system $j$ specifies **for every possible triple** $(a,b,i)$ a nonempty set $\mathcal F^j_{abi}$ of functions $\{0,1\}^d\to\{-1,1\}$. The client can choose $j$ once after seeing the whole graph and then choose any function from the corresponding menu separately at every triple. For instance:

* A decoder independent of the random completion, but arbitrary given the names and the target, has singleton menus.
* Arbitrary graph-specific circuits with $s$ two-input Boolean gates on $d$ answer bits can be chosen separately at every triple. The log menu size is $O((s+1)\log(2+s+d))$ by wiring lists. This also allows hardwiring the target, names and any input-independent work done before reading the two answers, provided the residual circuit fits. The client can use arbitrary stored data if its effects fit the menus. Time with random access to an arbitrary graph-dependent table need not imply such a bound.
* Real affine thresholds on all answer bits have VC dimension at most $d+1$, without any precision limit. Indeed, among $d+2$ lifted vectors $(1,z)$ there is a nontrivial dependence with both signs. No weak-positive / strict-negative threshold can realize its sign pattern.
* The client may even select one unrestricted truth table per target, shared over all its pairs, paying $L_0=N2^d$ once, then modify inputs by permutations, affine maps or selections from the answers charged to the menus. This cost is useful only if $M$ is large enough.

All conclusions are uniform over the choices of the encoders, system and rules. Randomness independent of word and label at the servers, including shared server coins, can be frozen for at least the mean advantage. For a fixed triple the realized tapes of the client are independent of the word. A mixture of allowed rules cannot beat the best choice. Define
$$
  \Pi(t)=\max_{j,a,b,i\,;\ z_1,\ldots,z_t\in\{0,1\}^d}
          |\{(f(z_1),\ldots,f(z_t)):f\in\mathcal F^j_{abi}\}|.
$$
Below $\ln$ denotes natural logarithm. If $\Pi(t)\le 2^s$ we may always use $\ln\Pi(t)\le s\ln 2$. With VC dimension at most $V\ge1$ and $t\ge V$ we have $\ln\Pi(t)\le V\ln(\mathrm e t/V)$ by [Sauer](https://doi.org/10.1016/0097-3165(72)90019-2). For a direct proof, delete the last point of a list. The union of the two restrictions has dimension at most $V$, their intersection at most $V-1$ as a shattered set there would extend by the last point. Induction gives $\sum_{j\le V}\binom tj$, bounded by multiplying by $(V/t)^V$ and using the binomial formula. A singleton has growth one.

## 2. Descent at the original answer widths

For $0<\epsilon\le1$ and any integer $t\ge1$ put
$$
           D_t=2\sqrt{2\ln\Pi(t)/t}.
$$
**Theorem 1.** Except with probability at most
$$
       \frac4\epsilon\, 2^{L_0+dMt}\exp(-\epsilon^2 NM/128),        \tag{1}
$$
every matched protocol can be used on $P$ with the **very same two reply functions**, at the original download widths, losing at most $D_t+\epsilon$ in mean signed advantage. Only the readouts need to be chosen anew inside the same system. In particular, if $d,1/g=N^{o(1)}$, $L_0=o(g^2 NM)$ and $V\le N^{1-\delta}$ for some fixed $\delta>0$, any score $g>0$ on a typical graph gives at least $g/2$ on $P$. One can take $\epsilon=g/4$ and $t=\lceil N^{1-\delta'/2}\rceil$ with $0<\delta'\le\min(\delta,1)$, giving exceptional probability $\exp(-N^{1-o(1)}M)$.

*Proof.* Fix $G$, a system and all local reply functions. Sample $t$ independent uniform **whole words** $X^r$. At each triple define its empirical score as
$$
        w_i(a,b)=\max_f \frac{1}{t}\sum_{r=1}^t
        (-1)^{X_i^r} f(A_a(X^r),B_b(X^r)).
$$
For the true score, put expectation inside the maximum. Expected empirical score is at least true score. Its excess is at most $D_t$ at each triple. Indeed subtract an independent sample inside the supremum, using Jensen's inequality. Swapping each sample and its twin independently leaves the law unchanged. The triangle inequality for suprema now gives twice the expected maximum over $f$ of a signed sum on one sample with independent fair signs, divided by $t$. Given the sample, at most $\Pi(t)$ vectors occur. The exponential moment of a signed sum is at most $\exp(t\lambda^2/2)$ by $\cosh\lambda\le\exp(\lambda^2/2)$, giving the claim after minimizing over $\lambda>0$. For $\Pi(t)=1$ the expected signed sum is zero.

If the true optimal matched minus product gap for those banks and system exceeds $D_t+\epsilon$, the empirical difference has expectation above $\epsilon$ and lies in $[-2,2]$. It exceeds $\epsilon/2$ with probability at least $\epsilon/4$.

Conversely, condition first on the sampled words. At each endpoint only its $t$ transmitted strings need to be specified. There are at most $2^{L_0+dMt}$ settings. For each setting the whole array of empirical scores is fixed before the graph is exposed. The **maximum over the menu** is already taken on every possible triple, so no count of realized edges or their decoder choices enters. A swap changes the sum over all $NM$ matched edges by at most four, and its expectation is $NM$ times the mean under $P$. Exposing the matching one image at a time and coupling two possible images by a swap within the remaining cell gives a bounded-differences tail $\exp(-\epsilon^2 NM/128)$ for an upward difference above $\epsilon/2$. A union bound, then integration over samples and comparison with the preceding conditional probability proves (1). $\square$

Large alphabets cause no factor $2^d$ at the endpoints here. A union bound over arbitrary full encoders would cost $dM2^N$ bits, and using $2^d$ instead of $V$ for polynomial-time client circuits would lose the subpolynomial regime. For ordinary lifts of a smaller matching graph, choose one alias per base site by averaging on $P$ as in LIFTS §6B, fixing the corresponding client rules as well.

## 3. A stronger list test and the cost of typical random permutations

Fix a target score $0<g\le1$. Let
$$
 R=\left\lceil32(d+1)/g^2\right\rceil,\qquad \beta=g/4,\qquad R\le N.
$$
Choose $t$ with
$$
          \ln\Pi(t)+\ln(\mathrm eN/R)+\ln(16/g)\le g^2 t/16.       \tag{2}
$$

**Deterministic consequence.** Suppose *any* doubly uniform matching graph, however structured, has score at least $g$ in the stated model. Fix the system that succeeds. For a fraction at least $g/8$ of random lists of $t$ words the following two properties hold simultaneously.

1. For all but an $R/N$ fraction of possible pairs $(a,b)$, **each** assignment of $dt$ reply bits at that pair allows empirical correlation at least $g/2$ on at most $R$ labels. A different decoder can be used for each label. The set of exceptional pairs can depend on the list but not on the endpoint assignments.
2. There is one assignment of $dt$ bits per pair arising from a **common assignment at its endpoints** such that at least $\beta NM$ of the actual labelled matching edges attain empirical correlation at least $g/2$.

To prove the first property, fix a pair and $dt$ bits, chosen before sampling. The $N$ label vectors now tested are independent vectors of $t$ fair signs. At any given label the probability of achieving correlation at least $g/2$ is at most $\Pi(t)\exp(-g^2t/8)$ by the exponential moment bound. The same conclusion for $R$ prescribed labels is raised to the $R$th power, since the menus and bits are fixed. Thus the probability this pair is exceptional is at most
$$
  2^{dt}\binom NR \big(\Pi(t)\exp(-g^2t/8)\big)^R
          \ \le\ 2^{dt}\exp(-g^2tR/16)\ \le\ gR/(16N).
$$
The last step follows from $dt\ln 2\le g^2tR/32$ and (2) with $R\ge2$. Markov's inequality gives failure probability at most $g/16$ for the first property, for any $M$. For the second, use the real protocol and the very same $t$ words at every endpoint. Expected empirical mean score is at least $g$. As it is bounded above by one, with probability at least $g/4$ its value is at least $3g/4$. Then at least $g/4$ of the edges have correlation at least $g/2$. This proves the two properties together. In particular the first property must hold against *all* assignments even though the second can select the actual ones after seeing the sample.

**Theorem 2.** Take a single cell per colour, so that $G$ consists of independent uniform permutations of $M$ sites. Then
$$
   \Pr[\text{there exists a protocol with score at least } g]
   \ \le\ \frac8g\,2^{L_0+dMt}
           \min\{1,2\mathrm e^2 R/(\beta N)\}^{\beta NM}.           \tag{3}
$$
Neither $M$ nor the descriptions of any server programs enter the exponent per edge.

*Proof.* First fix the sample. For any one system meeting property 1 and any assignment of the $dMt$ bits, mark **all possible triples** reaching empirical correlation $g/2$. At most $2RM^2$ are marked. Write $p_{ia}$ for the fraction of B partners marked in row $a$ at colour $i$. Their mean is at most $2R/N$. For any set of $l$ distinct colour-row positions, the probability they are all marked by their actual assignments is at most
$$
                 \mathrm e^l \prod_{(i,a)\text{ selected}}p_{ia}.
$$
Indeed, within one colour with $s$ selected rows each admissible injection has probability $1/(M)_s$ and their count is bounded by the product of the $s$ row sizes. Here $(M)_s=M(M-1)\cdots(M-s+1)\ge(M/\mathrm e)^s$ by comparing the average of the first $s$ decreasing logarithms with that of all $M$, then bounding $\ln(M!)$ by the integral from below. The colours are independent. With $l=\lceil\beta NM\rceil$, sum over choices of positions. As the sum of the products is at most $(\sum_{ia}p_{ia})^l/l!$, we get a probability at most $(2\mathrm e^2 R/(\beta N))^l$. Cap at one and take a union bound over systems and endpoint bits. Integrate over samples. Every graph that succeeds has joint witness probability at least $g/8$ by the preceding deterministic consequence applied to **one fixed successful system for that graph**. No high-probability claim about a sample simultaneously for all $2^{L_0}$ systems was needed. This proves (3). $\square$

### Consequences

For constant $g$, $d=o(N)$ and VC dimension at most $V$, condition (2) holds with $t=O_g(V+\log_2(N/d))$. In fact for $V>0$ take $t$ the ceiling of $K_g(V+1+\ln(N/d))$ and use $\ln(1+x)\le x$. A large enough constant $K_g$ beats the resulting $O(\ln K_g)$ factor. For a finite menu with at most $2^s$ functions one can take $V\le s$. Consequently when $L_0=o(NM\log(N/d))$, typical independent-permutation PIR at constant score needs
$$
                   d\,(V+\log_2(N/d))=\Omega_g(N\log_2(N/d)).    \tag{4}
$$
More precisely, if the left side is below a sufficiently small constant times the right scale, the success probability is $\exp(-\Omega_g(NM\log(N/d)))$. Some instances:

* Singleton menus, with $L_0=0$, require $d=\Omega_g(N)$. With only $O(\log N)$ bits of graph-specific advice per edge and a preassigned algorithm of arbitrary complexity, $d=\Omega_g(N\log\log N/\log N)$. For the latter, if $d<N/\sqrt{\log N}$ use $\log(N/d)\ge\tfrac12\log\log N$, while larger $d$ already suffices.
* Arbitrary affine thresholds or affine parities selected on both answers need $d=\Omega_g(\sqrt{N\log N})$. This includes **nonlinear encoders at both servers and ordinary average-error decoding**. For parities it removes the need in [EDGE-BASIS](EDGE-BASIS.md) to have any pair correct on all words. When $d>N^{3/4}$ the claim is immediate and otherwise $\log(N/d)=\Omega(\log N)$. The same argument for a real threshold of a multilinear polynomial of fixed degree $k\ge1$ gives $\Omega_{g,k}((N\log N)^{1/(k+1)})$ via its monomial feature dimension.
* With $d=N^{o(1)}$, a typical random graph with constant advantage would require $V=\Omega_g(N\log N/d)$ in any prescribed menu system with the stated global budget. Ordinary edge-specific Boolean circuits with at most $s\le N$ gates would have to satisfy $d(s+1)=\Omega_g(N)$. This does not price unrestricted preprocessing as zero gates if a large table is subsequently addressed by the answer bits.
* The same estimate bounds the number of graph descriptions that could succeed. For a distribution with maximum point probability at most $2^b/(M!)^N$, multiply (3) by $2^b$. A concentrated distribution, in particular deliberately structured permutations, is **not** ruled out. Typical random pairings can be used to rule out a universal black-box assertion that any family of response tables can be freely retrained on such a graph with a small client.
* None of the counts require the actual pairs to be deterministic conditional on a hidden tape of fixed length in the original application. If their joint law is changed by TV at most $\xi$ at each target from a given matched law, evaluate the same local functions and choose the best allowable decoder at each triple. Signed advantage on the matched law loses at most $2\xi$. Small leakage of the two separate marginals alone does not imply this hypothesis.

The proofs permit arbitrary time, memory and public tables, no database-dependent setup at the user, one simultaneous request per server and a bit database. All samples and global lists in the counting argument are proof devices. No server sends them. In particular the bounds do not assume an alphabet of bounded cardinality, linearity of the code, privacy of the database against the client, or decoder independence of the graph. The restriction on **what readouts can be chosen** is material. With two arbitrary codewords of width much larger than $\log N$ and a fully arbitrary joint lookup table, (2) may need $t\gtrsim 2^d$. This removes the advantage of the sample argument at once.
