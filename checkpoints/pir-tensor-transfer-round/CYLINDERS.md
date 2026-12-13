# Actual support per seed, even if the menu is not fixed

In [PREFIX](PREFIX.md) the two query constructions admit a stronger coupling. This section upgrades the covering test from a fixed *union* of proposed corrections to their actual use on a random tape. The latter can be exponentially smaller a priori. It applies to the full masked prefix of [BPP (9), Theorem 22](https://arxiv.org/html/2612.15483v1#S5.SS1), with no reliance on their particular answer algorithm or how many internal stages it uses. The proof applies a dimension bound for sums of functions each missing a block of input, as in number-on-forehead communication. The entire random table of a database supplies the independent test bits.

## 1. Statement

Use (1) of PREFIX with the entire output in any field $K$, $N=2^n$. For each $X,\rho$ (and coins, if any), let $\mathcal A(X,\rho)$ be **any** list of subsets of $[n]$ such that
$$
              R_X(\rho;u)=\sum_{A\in\mathcal A(X,\rho)}
                                      r_{X,\rho,A}(u|_A).
$$
In particular the list, coefficients and individual functions can all change with the seed, even with the database. It is selected before varying $u$, i.e. for the whole function at that right endpoint. All internal cancellations are allowed. For $J$ of size $k$ let $\mathsf{hit}(J)$ mean $J\subseteq A$ for some actual member. This test applies in particular to the **unique** multilinear expansion as a function of the public bits, over the field being used. A nonzero mixed difference over the face $J$ implies a hit no matter which expansion is used.

Assume the grouped coupling of §2. Write
$$
       m=2^k,\quad h=\lfloor(n-k)/m\rfloor,\quad D=2^{n-k},
       \quad d=m2^{-h}D .
$$
Put $\Delta=1-H_2(\eta)-H_2(d/D)-d/D$, where $H_2$ is the binary entropy. For $0<\eta<1/2$, $d/D\le 1/2$ and $\Delta>0$, one has, for a uniform random bit database independent of the honest seed,
$$
 \Pr_{X,\rho}[\mathsf{hit}(J)]\ \ge\
   \eta\left(1-2^{-D\Delta}\right)-m\varepsilon .       \tag{1}
$$
Here and below include the independent coins in the averages. In particular
$$
       \mathbb E_{X,\rho}\sum_{A\in\mathcal A(X,\rho)}
                   \binom{|A|}{k}
       \ \ge\ \binom nk\left[\eta(1-2^{-D\Delta})-m\varepsilon\right].
                                                                   \tag{2}
$$
With $a=\log_2 n$ choose $k=\lfloor a-\log_2 a-2\rfloor$ and $\eta=1/4$ for large $n$. Then $m\le n/(4a)$, $h\ge 4a-O(1)$, $d/D=o(1)$ and $m\varepsilon=o(1)$ even if $\varepsilon=1/n$. If each $|A|\le s\le a^c$ with fixed $c$, this implies
$$
       \log_2 \mathbb E|\mathcal A(X,\rho)|
          \ \ge\ a^2-(1+c)a\log_2 a-O_c(a).                    \tag{3}
$$
Use $\binom nk/\binom sk\ge(n/s)^k$ for $s\ge k$. If $s<k$ the hypotheses cannot hold. One may approach $1/2$ in place of $1/4$ by letting $\eta$ tend slowly to $1/2$.

Consequently a server sending one or more bits for each term, even in a list with no charge for the names, incurs a square-log bill in this class. More generally it suffices that the total number of actual terms per right answer bit have logarithm $o(a^2)$. In the particular sparse multilinear interface with maximum degree $s=O(a)$, $c=1$ with a constant factor inside $s$ gives $\log_2 C\ge a^2-2a\log_2 a-O(a)$. There is no contradiction with the preceding checkpoint, which uses a different two-sided decoder, not (1) of PREFIX with that aligned prefix. Reusing a single bit in an arbitrary dense global decoding function can escape. A lower bound on term count is not by itself a lower bound on an arbitrary encoding of the same answer.

## 2. Coupling entire blocks

Fix $J$. Fix the bits of the public word outside $J$ by an independent uniform $b$. The words $t$ in the face are indexed by their $k$ bits on $J$. Give each of the $m$ words a private block $I_t$ of $h$ positions outside $J$, all disjoint. Also freeze $\alpha|_J$ uniformly. The $D$ rows of the test correspond to $\alpha|_{\bar J}=y$ running through the entire cube. Use shared random parameters $\theta$ to choose $\beta(y)$ so that

1. for each fixed $b,\alpha|_J,y$, over $\theta$ the pad is honest uniform,
2. for each fixed $b,\alpha|_J,\theta,t$, the entire observation $V(t,\alpha,\beta(y))$ is independent as a **function** of all bits of $y$ in $I_t$.

Both separate-root and dense affine constructions of PREFIX give this. In the inversions or the affine correction, assign the same $t$ to every root of $I_t$. Unused roots are allowed. If the two servers have auxiliary randomness, freeze the tapes at this stage as well. This changes neither the target-wise correctness nor the individual view distribution in the actual protocol. No ability to send new queries after seeing a reply is assumed here.

## 3. Proof

Take the alternating difference over $t$ on the face, with coefficients $a_t=(-1)^{|t|_J}$, all nonzero. For fixed $b,\alpha|_J,\theta$, the target vector
$$
            Z_X(y)=\sum_t a_t\, X(t\oplus\alpha)
$$
has $D$ independent coordinates under a random database, with largest atom at most $1/2$ in each coordinate. The $m$ terms use distinct records, and different $y$ give disjoint sets of records. Fixing all but one input bit to one coordinate proves the atom bound. In contrast the sum of left contributions is in a **fixed** space $W$ of dimension $\le d$ over $K$, since each summand omits the block $I_t$. This statement holds simultaneously for every database. Each cylinder of functions ignoring $h$ bits has dimension $D/2^h$.

Condition on all but one independent bit at each coordinate of $Z_X$. The remaining law is uniform on a product of two-point sets, distinct in every coordinate. If a word is within distance $\eta D$ of $W$, choose among the matching positions a basis for the coordinate evaluations on the punctured subspace, of size at most $d$. The set and its match values can be specified in at most
$$
               \sum_{j\le d}\binom Dj 2^j
                 \ \le\ 2^{D H_2(d/D)+d}
$$
ways. Any fixed extension in $W$ of those match values predicts **all** the matches. It can be chosen deterministically, without knowing which other positions were matches. Predict the corresponding free bit at each coordinate, using an arbitrary bit for a value outside its two-point set. A Hamming ball of radius $\eta D$ contains at most $2^{D H_2(\eta)}$ bit words. Thus with probability at least $1-2^{-D\Delta}$ the distance from $Z_X$ to $W$ is at least $\eta D$. This reasoning works over arbitrary fields, including large extensions. Over $\mathbb F_2$ the simpler count of all $2^d$ candidate words suffices.

At a row $y$ without a hit the entire right alternating difference is zero. If all the actual tests there are correct, the target coordinate therefore agrees with the left sum. Average over $y$, then over all coupling parameters. With uniform independent $b,\alpha|_J,y$, for each fixed choice of the $k$ bits of $t$ its public prefix is uniform outside $J$ but **not necessarily on $J$**. Randomly permute the $m$ assignments by a uniform XOR shift of their $k$ labels (and assign corresponding blocks) before forming the coupling. Now each labeled test has uniform $t$ independent of $\alpha$ and conditional uniform pads. Hence its target $t\oplus\alpha$ is uniform independent of the actual seed. The expected fraction of rows having any test failure is at most $m\varepsilon$. Each row's seed has the honest marginal independent of $X$. Comparing the expected distances gives (1) and summing gives (2).

## 4. A stronger conclusion for individual mask choices in an exact binary linear protocol

For a linear residual and linear left contribution on the database, consider the right difference row at the fixed face, over all unit databases. The $D$ corresponding target rows are independent over $K$ by disjointness. Every column of the matrix of left contributions lies in $W$, so that matrix has rank at most $d$. Thus for every fixed alignment the $D$ residual rows have rank at least $D-d$. This holds for all choices of the aligned pads, without assuming exactness on virtual masks. Averaging gives a nonzero right difference on a fraction at least $1-d/D$ of the honest seeds (as a **linear functional**, prior to testing a database). If the menu is independent of $X$, this replaces the right side of (1) by $1-d/D$ under these zero-error linear hypotheses. It does not say that the rows for different faces are independent at one fixed seed.

As a test for a proposed shortening, suppose each of the $b$ transmitted bits can be used in at most $L$ local terms in a right expansion of public support size at most $s$, including representations chosen after learning that seed. If $s\le a^{O(1)}$ then $\log_2 b+\log_2 L\ge a^2-O(a\log a)$. Any escape via a very small list of multi-use generator vectors must have large fanout in this precise sense or use genuinely nonlocal dependence on $u$. These are statements about additive recovery with the stated preimage alignments, not all PIR, PSM or tensor protocols.
