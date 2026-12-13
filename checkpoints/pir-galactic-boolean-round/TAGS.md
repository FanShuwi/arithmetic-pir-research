# A shared cycle and a list of optional prefixes

The [word model](WORDS.md) has a sharp tradeoff when every term uses at most one word **starting** at any given letter. A cycle can be reused across many supports by inserting extra letters immediately before a few intervals. This gives the optimal exponential rate in that model. Even choosing a new order separately for every support, the previous method of cutting the **whole** support into cyclic intervals has a strictly worse exponent.

The estimates here are polynomial in database length, much worse than the [general baseline](../pir-packet40-round/RESULT.md). The point for a possible much shorter protocol is the distinction between the number of different starting letters, the number of uses of one letter, and the length needed after that letter. Section 4 also bounds the necessary reuse without any one-use hypothesis.

## 1. Model and result

Use the binary Boolean algebra and $n$ address bits. Take any prefix-closed dictionary of nonempty words on $[n]$, including all singletons. Use one free bit per word, denoted $R_w$, with the convention $R_\emptyset=1$. Set
$$
 Y_{wj}=R_{wj}+R_w x_j .
$$
For each truth table $f$ seek a Boolean function $B_f$ and a residual $P_{f,R}$ such that
$$
              B_f(Y)= f(x)+P_{f,R}(x),\qquad
              \deg_x P_{f,R}\le r                                      \tag{1}
$$
for every $R,x$. Let $U$ be the dictionary size. The terminal table has $V_r=\sum_{j\le r}\binom nj$ coefficients. We charge the full widths $(U,U,V_r,1)$. A server may use unrestricted computation and no efficiency in finding the formula is assumed.

Count the number of factors $Y_w$ starting at $i$ in a monomial of the unique multilinear representative of $B_f$. For the first result impose a cap of one for every $i$, every monomial and every $f$. In particular, variables appearing later in a word have **no** such restriction. Let $U_*(n,r)$ be the least $U$ handling all tables under this cap. For $0\le r<n$ put
$$
       M(n,r)=\max_{r<k\le n}\frac{\binom n{k-r}}{\binom k{k-r}}.
$$

**Theorem.** There are absolute polynomial factors only:
$$
  M(n,r)\le U_*(n,r)\le n+n^4(n+2) M(n,r).                           \tag{2}
$$
One may attain the upper bound with the stronger rule that all letters in each monomial are distinct, even across words. In particular with $N=2^n$,
$$
     \min_r(2U_*(n,r)+V_r+1)=N^{0.5521773158\ldots+o(1)}.              \tag{3}
$$
In the restricted construction using one cycle on all $k$ letters of each support with every length-$(k-r)$ interval available, the corresponding minimum is $N^{0.6800993655\ldots+o(1)}$. Both exponents are defined by entropy formulae below.

## 2. One cycle can carry arbitrarily many extra letters

Let the support $S$ have size $h+d$ where $h\ge1$, $d\ge0$. Order $h$ distinguished letters $A$ in a cycle with a marked vertex $0$ (a local name). Linearly order the $d$ other letters $D$. A dictionary for this support needs only

* all nonempty cyclic intervals of $A$, including full turns starting anywhere,
* all singleton letters in $D$, and any one such letter followed by an interval **avoiding** 0.

It has at most $h^2+d(1+h(h-1)/2)$ words. All nonempty prefixes occur. In fact all these words are used by the following expression.

**Formula.** Cut the cycle at a nonempty set of gaps. List the resulting nonempty blocks $C_0,C_1,\ldots,C_s$ from the block containing 0, in cyclic order. Choose any $t$ letters $j_1<\cdots<j_t$ of $D$ with $0\le t\le s$. Append the term
$$
       Y_{C_0}\prod_{i=1}^t Y_{j_i C_i}
              \prod_{i=t+1}^s Y_{C_i}
              \prod_{j\in D\setminus\{j_1,\ldots,j_t\}}Y_j .           \tag{4}
$$
Here $j_i C_i$ is concatenation. Sum over the cuts and choices in the binary field. Then
$$
                  B(Y)=x^S+\text{terms of }x\text{-degree}\le d .     \tag{5}
$$
The identity is formal, with each letter occurring exactly once in each term, before and after expanding the updates. No randomness or division is used in (5).

For example on $A=(0,1,2)$ and $D=(3,4)$, cutting into singletons allows the four choices of the tagged blocks. The resulting terms are
$$
 Y_0(Y_1Y_2Y_3Y_4+Y_{31}Y_2Y_4+Y_{41}Y_2Y_3+Y_{31}Y_{42}).
$$
There is no term with just the second block after 0 tagged. The order requirement matters for cancellation.

### Proof by counting preimages

Expand each factor into its full $R$ word, or its prefix in $R$ and its last letter in $x$. Each resulting monomial has $R$ words and single $x$ letters partitioning $S$. The pure $x$ term occurs exactly once. We need to rule out every mixed term of $x$-degree $>d$.

Fix such a candidate monomial. Let $b$ be the number of letters of $D$ in its $R$ words, and $g$ the number of **core** letters (letters of $A$) in $x$. Its degree is $d-b+g$, so
$$
                                g>b.                               \tag{6}
$$
Each $R$ word with nonempty core part specifies a surviving interval, plain or tagged. The tagged ones already specify the letter of $D$ used as prefix. The others of the $b$ letters occur as $R_j$ singletons. They either came from $Y_j$ or from a tagged block of length one in the core which emitted its core letter in $x$. Every letter of $D$ in $x$ came from a singleton $Y_j$. We count only configurations consistent with (4), declaring all inconsistent ones to have no preimages.

If 0 is in a surviving interval, that interval is plain and is the distinguished one. If 0 is an $x$ letter, use 0 itself as the starting point for the list after it. In the latter case, 0 can be a singleton block or it can be the final emitted letter of a preceding plain interval. These two possibilities are both allowed whenever that preceding interval ends just before 0.

In the sequence after the distinguished position, the tagged surviving intervals must precede all the other plain surviving intervals. If **any** of these other plain intervals is followed by an $x$ letter on the cycle, there is cancellation. Indeed that first $x$ can be a plain singleton or it can be emitted at the end of this interval. Toggle these choices. No tag is affected because tagging is already over until the next distinguished block. When that $x$ is 0 the toggling changes the distinguished block but leaves the point where tagging can start unchanged. Use the first such plain interval in the fixed surviving list. We may therefore assume no such gap exists. In particular if 0 is an $x$ letter, there are then no plain surviving intervals.

Let $t$ now be the number of tagged surviving intervals. Their tags must be strictly increasing. There are $a_0,\ldots,a_t$ remaining $R_j$ singletons before, between and after those tags in the order on $D$, so $\sum a_i=b-t$. Let $g_0,\ldots,g_t$ count the successive gaps of core $x$ letters, starting after the distinguished interval or after 0, cutting at each of the $t$ tagged surviving intervals and stopping at the plain suffix or upon returning to the start. Thus $\sum g_i=g$ if 0 survives, and $g-1$ if 0 is an $x$ letter.

For a gap before a required tag, every position must itself be a tagged singleton except possibly its first position. This first position may be emitted by the preceding surviving interval. If the preceding object is just the $x$ letter 0 this exception is unavailable. Hence a necessary condition is $g_i\le a_i+1$, or $g_0\le a_0$ when starting after an $x$ letter 0.

In the final gap $g_t$ after a surviving interval, any initial stretch may have singleton tags in increasing order. The rest are plain singletons. Again one can instead first emit one position from the preceding interval. The number of choices modulo two is
$$
          \sum_{j=0}^{g_t}\binom{a_t}j
             +\sum_{j=0}^{g_t-1}\binom{a_t}j
                          =\binom{a_t}{g_t}.
$$
No choice elsewhere is changed by this count. These are all possible preimages since a block can emit at most its last letter. Thus an odd coefficient requires $g_t\le a_t$. Adding the inequalities gives $g\le b$ in both starting cases, contradicting (6).

The only remaining case has 0 in $x$ and $t=0$, with no surviving core interval. Then $g=h>b$ and the first block is the singleton 0. Every subset of the $b$ letters can serve as singleton tags on the subsequent initial stretch, for $2^b$ choices. This is even unless $b=0$, in which case we are back at the pure $x$ term. This proves (5), including $h=1$.

## 3. Shared dictionary and actual protocol

For each $k>r$ put $h=k-r$. Choose a family of $h$-sets such that every $k$-set contains a member. At most
$$
        \left\lceil (n+1)\frac{\binom n h}{\binom k h}\right\rceil
$$
sets suffice. Sample that many uniform $h$-sets independently. A given $k$-set is missed with probability at most $\exp(-n-1)$, so the expected number missed is less than one. A public deterministic search can use greedy selection, since some $h$-set covers at least the average fraction of those still uncovered. Give each selected set a single cycle, e.g. the sorted order starting at its least letter. Store all its interval words and all permitted tagged words, now allowing any letter outside the set. Use the common order on $[n]$ for the tags. The cost per selected set apart from shared singletons is at most $n^3$. Summing over $k$ gives the upper bound of (2).

Expand $f$ in the Boolean monomial basis. Terms of degree $\le r$ go directly to the residual. For each other term use a selected core inside its support and (4) with $d=r$. All terms work simultaneously on the same $R$. If identical words are shared across terms, they are updated by exactly the same rule. The sum $B_f$ meets the cap since each of the original terms meets it.

The client chooses $U$ independent fair bits $R$, sends $R$ to one server and $Y$ to the other. For each $x$ the triangular update is a bijection, so the two full individual views at each database have pairwise TV zero. One server sends the $V_r$ coefficients of the residual, the other sends the bit $B_f(Y)$. Evaluating at $x$ and adding gives the requested bit on every seed. There is no client storage depending on $f$, no rejection event, and no interaction beyond this simultaneous round. Hence $C=2U+V_r+1$ counts all traffic.

Public greedy search takes $2^{O(n)}$ bit operations, by scanning subsets and checking containments. The public dictionary uses $O(Un\log(2n))$ bits even with direct letter lists. For any table, compute its Boolean expansion by a subset transform. There are at most $2^n$ terms, with at most $2^{h+d}=2^n$ cut and tag choices each. Straight expansion for the residual adds at most a $2^n$ factor. Thus $2^{O(n)}$ local bit operations suffice on demand, even with simple indexing. Alternatively each server can precompute all replies, for a combined $2^U(V_r+1)$ bits and at most $2^{U+O(n)}$ preprocessing time with the public tables available. The client uses polynomial time in the widths and $n$. No precomputation changes the charged widths.

## 4. What is forced by a bound on reuse

Fix a letter $i$. Let $m_i$ be the number of words starting with $i$, and $c_i$ the largest number of such factors in a single term of $B_f$, maximized over the tables. Letters may repeat within words. Define $h=k-r$ for $r<k\le n$. For **every** $k$-set $S$ containing $i$ there is a choice of at most $c_i$ words starting at $i$, all supported on $S$, with at least $h-1$ different letters other than $i$ in their tails. In particular
$$
        \sum_{j=0}^{c_i}\binom{m_i}{j}\ \ge\
                   \frac{\binom{n-1}{h-1}}{\binom{k-1}{h-1}} .       \tag{7}
$$
If the longest word starting there has length $l_i$, then $c_i(l_i-1)\ge h-1$.

**Proof.** Take $f=x^S$ and set $x_i=0$. On the zero seed, target $x+e_i$ gives exactly the same $Y$ as target $x$ and seed
$$
                  R^i_{iw}(x)=\prod_{j\in w} x_j,
                 \qquad R^i_v(x)=0\quad(v\text{ not starting at }i).
$$
Indeed the one-letter update gives $x+e_i$ and all longer updates cancel. This is a deterministic comparison, not a new query sampler. Consequently
$$
                x^{S\setminus\{i\}}=P_{f,0}(x+e_i)+P_{f,R^i(x)}(x).
$$
In the joint multilinear expansion of $P_{f,R}$ in $(x,R)$, $x$-degree is at most $r$ by (1). The degree in $R$ variables starting at $i$ is at most $c_i$ because each nonconstant prefix preserves its head. Also $P_{f,0}$ is the $R$-constant part. Set all letters outside $S$ to zero. To supply the full coefficient of degree $k-1$, at least $k-1-r=h-1$ letters must come from a set of the indicated tails. When $h=1$ the empty set suffices. From each possible collection with enough letters, mark a fixed subset of $h-1$ of them. It accounts for at most $\binom{n-h}{k-h}$ of the $\binom{n-1}{k-1}$ possible sets. This proves (7).

When $c_i\le1$ and $h>1$, the necessary word starting at $i$ has length at least $h$. Its first prefix containing $h$ distinct letters is also available. Counting just such words, not the empty set, gives $m_i\ge\binom{n-1}{h-1}/\binom{k-1}{h-1}$. The same inequality holds at $h=1$ by the singleton rule. Summing over $i$ gives even $U\ge h\binom n h/\binom k h$. This finishes (2).

For example at $r=n^{o(1)}$ and $\log_2 U=o((\log_2 n)^2)$, (7) at $k=\lfloor n/2\rfloor$ forces every $c_i\ge n^{1-o(1)}$ since the logarithm of the right hand side is $(1-o(1))n$. In fact $c_i\log_2(m_i+1)\ge(1-o(1))n$. This tests the **internal** monomials, not the actual download. There is no prohibition on reusing letters this often in the ordinary problem. The two-letter construction in [WORDS](WORDS.md) already shows the difference between unrestricted and unit reuse.

## 5. Exponents and comparison with cutting the whole support

Write $H$ for binary entropy, with $0\log 0=0$. Uniformly up to $O(\log(n+1))$ in the logarithm, the binomial coefficient $\binom ab$ has binary log $a H(b/a)$ for $1\le a\le n$. For $r/n\to \rho\in[0,1/2]$, (2) gives
$$
 \begin{split}
 \lim n^{-1}\log_2 U_* &=
       \max_{\rho\le s\le1}\{H(s-\rho)-sH(\rho/s)\}\\
       &=1+\rho-(1+\rho)\log_2(1+\rho)+\rho\log_2\rho=:g(\rho).
 \end{split}
$$
At the zero endpoint take limits. The derivative in $s$ in the interior is $\log_2((1-s+\rho)/s)$, so the maximum is at $(1+\rho)/2$. The table costs exponent $H(\rho)$ on this range, and one for $\rho\ge1/2$. Since $g$ decreases and $H$ increases up to $1/2$, the minimum in (3) is $H(\rho_*)$ for the unique root $g(\rho_*)=H(\rho_*)$, $\rho_*=0.1280902450\ldots$. The subsequence argument for arbitrary integers $r$ uses compactness of $[0,1]$.

**A different cost if the cycle must run over the whole support.** Require for each support of size $k>r$ one cyclic order with all its length-$h$ intervals in the dictionary, $h=k-r$. The truncation argument in [WORDS `3](WORDS.md) then gives (1). For $0<\rho<1/2$ the best upload exponent under this requirement is
$$
                      g_0(\rho)=\max_{\rho\le s\le1}
                                         (1-\rho/s)H(s).            \tag{8}
$$

For the lower bound take a uniform $k$-set and its assigned cycle, starting at the smallest element. This ordered tuple has entropy $\log_2\binom nk$. Its $k$ consecutive length-$h$ windows have entropy at most $\log_2 U$ apiece. The sum of the window entropies is at least $h$ times the tuple entropy: order the positions linearly for the chain rule, condition each term in a window on all earlier positions of the tuple to decrease it, then count each position $h$ times. This gives the lower estimate for every $k$.

Here is the matching upper bound. Choose $n+1$ independent uniform cyclic orders of the $n$ letters. For each $k>r$, put $s=k/n$ and $L=\min(n,\lceil h/s+n^{2/3}\rceil)$. Store all length-$h$ subsequences of each consecutive interval of length $L$ in the global orders, with prefixes. For a fixed $k$-set, in one order every length-$L$ interval has at least $h$ of its letters with probability $1-o(1)$, uniformly in $k$. Indeed, $L=n$ is automatic. Otherwise each count has the hypergeometric law with mean $sL\ge h+s n^{2/3}$ and lower tail at most $\exp(-2s^2 n^{4/3}/L)$ by the sampling-without-replacement Hoeffding inequality. To see this bound directly, the exponential moment of the sum is an average of products of $L$ distinct members of the list of exponentiated indicators. This is bounded by the $L$th power of the list mean, by pairwise averaging the two most separated nonnegative entries (the elementary symmetric sum cannot decrease). For a binary variable the log centered moment is at most $\lambda^2/8$ by its tilted variance bound $1/4$. Optimize over the negative parameter. A union bound over the $n$ starting positions suffices since $s$ stays bounded away from zero. In particular the miss probability for one order is less than $1/2$ for large $n$. With $n+1$ orders a union bound over all $2^n$ supports gives a public choice working for all of them. Restrict a successful order to the support. All its $h$-windows are included. The storage is bounded by a polynomial times $\max_k\binom L h$, which gives (8) by continuity, including when $h/n\to0$.

The best total exponent in this comparison is $H(\rho_0)$ for the intersection $g_0(\rho_0)=H(\rho_0)$, $\rho_0=0.1800102029\ldots$. For fixed $\rho>0$ the maximum lies in $(1/2,1)$ and solves
$$
            \rho H(s)+s(s-\rho)\log_2((1-s)/s)=0 .
$$
The left side is positive at $1/2$ and strictly decreasing above $1/2$ by differentiation. The endpoint $\rho=0$ already costs exponent one by the lower bound. This comparison permits arbitrary search over orders. Formula (4) avoids that lower bound by using an order on just the selected core.

## 6. Finite checks

~~~bash
python3 -B tags.py | diff -u tags.log -
~~~

[Verifier](tags.py), [log](tags.log). For each $1\le h\le h+d\le13$ the verifier expands **all** contributions of degree greater than $d$ in (4), checks the letter partition and the exact set of used words, and tests (5). The public greedy tests use all monomial databases and all targets for each of four seeds at each of three sizes, via bit-parallel subset transforms. The tiny greedy instances are tests of the implementation, and their total bit counts exceed even sending the database. The printed root estimates use floating point bisection, independently of the entropy arguments.
