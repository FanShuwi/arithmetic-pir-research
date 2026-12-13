# Extending the test to nonlinear word permutations, reuse, and partial mixing

This extends [FOREST](FOREST.md). Keep (2) there, with the following changes. The exponents here are for the **actual correction answer**. In particular the correction can be an arbitrary lookup depending on all public positions at every right query.

1. Allow a directed acyclic graph, with $n$ source bits (roots) and independent uniform finite pads at the other nodes. Let $P$ be the tuple of pads or root bits at the parents of $v$. Use an arbitrary permutation
$$
                          V_v=\pi_{v,u_{J_v},P}(B_v)
$$
of the alphabet of $v$. It need not be additive. Say that at a fixed letter $b$, the set of letters
$$
             \{\pi_{v,t,P}^{-1}\pi_{v,t,P'}(b)\}
$$
has size at most $K$, over all local inputs and parent values, uniformly over vertices and $b$. The alphabet size is always an upper bound. Sparse moves can give a much smaller $K$ than the whole alphabet. Each query still has a uniform law by triangular inversion.
2. Partition the nonroots into public packets. Allow one arbitrary scalar function per packet, added in (2) with the correction. A packet can include **different stages**. The only restriction is that a parent and its child cannot be in the same packet. For example on a layered graph with only adjacent-level dependencies, one arbitrary function of all even levels and one of all odd levels works as far as this hypothesis is concerned.
3. At each vertex $v$, require its children's control sets $J_w$ each to lie inside a block of a partition of the $n$ public positions into blocks of size at most $k\ge1$. The partition can be different at every vertex. This includes using whole small alphabet symbols instead of individual bits. The same bounds allow a new invertible affine change of public coordinates at each vertex if all its children's controls in that system are single bits from a common basis. In this latter case take $k=1$ and, within an incoming free affine space, handle dependent linear forms only when their restrictions are individually constant or among a **single basis** of its dual. Arbitrary successive changes of bases need not have this restriction property.

Use $s$ equal to the number of directed paths starting at one chosen root, including the empty path. Count paths with different histories separately even when they end at the same vertex. As before, $2sN^2\varepsilon<1/2$ suffices. Set
$$
 f_k(m)=f(m/k),\qquad m_{*,k}=\left\lceil32k\,2^{\sqrt{2(f_k(n)-\log_2 s)}}\right\rceil .
$$
When $f_k(n)-\log_2s>f(256)$,
$$
                  2s K^{1+\lfloor\log_2 s\rfloor}2^{n-m_{*,k}}b
                           \ \ge\ 2^{n-1}-1.                       \tag{1}
$$
Thus for $k=n^{o(1)}$, $\log_2(K+1)=n^{o(1)}$ and $\log_2 s\le(\gamma+o(1))a^2$, $\gamma<1/2$, (4) of FOREST still holds. Large prime pads with shifts of a bit have $K\le3$. This includes the case where each word looks at a small tuple of unrelated earlier pads but adds a Boolean function of them with either sign. The logarithm of the number of paths is important here. For example at depth $O(a)$ and maximum indegree $n^{o(1)}$, unrolling incurs a factor $2^{o(a^2)}$ over the actual vertex count, by counting paths backwards. If the log total communication is $o(a^2)$ and all the nontrivial independent words are actually sent, this is impossible in the indicated setting. For general high fan-in or long directed acyclic graphs, a small physical vertex count by itself need not bound the path count well enough.

## Proof

Compare two seeds differing just at $v$ as in FOREST. Only the entry at $v$ and those at its direct children can change. The packet of $v$ contains none of its children. In a packet containing a group of children, implement a forward telescope by changing the respective pads using $\pi_{v',t,P^0}^{-1}\pi_{v',t,P^1}$ at a child $v'$ with the two parent settings. Implement a backwards telescope by the reverse map at parent state 1. No two changed entries in the packet are direct relatives. No other *entry of the same packet* changes in this implementation of the telescope. This is true even when parents are shared or a descendant several levels below also lies in the packet. Outside the packet the two implementations need not agree. As before we get one child call per direct child, now unrolling into paths. Marginals are uniform by triangularity at every fixed $u$. In particular, every change at a node is an actual permutation of its original pad conditional on earlier original pads. The choice of a node order will only see public indices and the forest of paths.

Here is the replacement for signed orientation. On a public subcube a call has the first seed fixed, and the second equal off the current vertex with at most $K$ options at that vertex. The actual option can depend arbitrarily on $u$. At a heavy step, process the first child from the first endpoint, with no changes of the common pads before the parent subtraction. Give it the *identical* first seed, and change only that child's pad in the second seed, starting at the first parent state. This creates at most $K$ options at **that child**, regardless of how many options there were at the parent. All earlier positions, including the parent, have now been reset. The new variation in its packet is precisely the one wanted. No power of $K$ accumulates along a whole run of heavy steps. Count the direct right answers at each parent on this subcube by $2K$.

At a nonheavy step one can first separate the previous options at cost at most $K$. For counting, retain the whole enclosing subcube after that separation. The actual domain may be an arbitrary subset of it. Fix the controls used for the telescope on each such copy. The new two seeds are constant on each resulting piece. As in FOREST, the number of nonheavy steps along a path is at most $\lfloor\log_2 s\rfloor$. Separating options is **only a cardinality argument**. In the probability argument at fixed $u$ we follow the unconditioned triangular permutations. We do not take a conditional distribution on the pieces.

For completeness the public split can be done in the presence of many packets. Split the control blocks, measured by their still-free positions, into two parts by giving each succeeding block to a lighter side. The difference is at most $k$. Swap names if needed to put the heavy child first on the forward side. In every packet use the same two orders as in FOREST. A child in position $j\ge2$ of the global size order costs at most $kj$ positions within its packet, and at most $(m+k)/2$ from its side of the split. In particular
$$
                     m'/k\ge\max(m/k-j,m/(2k)-2).
$$
The same potential proof works on real $m/k$ as on integers. If using the indicated common-basis version, split a dual basis of the current free affine space and fix the required coordinates of that basis. At path length with $l$ nonheavy steps the pieces have covering mass at most $K^l 2^n$ when charged by the cardinalities of their enclosing cubes. This follows because fixing independent control coordinates partitions an enclosing cube, heavy steps preserve it and an option split makes at most $K$ copies. Each enclosing cube has at least $2^{m_{*,k}}$ points. This proves the count in (1) including the $2K$ direct evaluations per call. The union and database information arguments are unchanged from FOREST.

## Short paths do not need a bound on the pad alphabet

If every directed path out of this root has at most $D$ edges, the factor $K^{1+\lfloor\log_2s\rfloor}$ in (1) may instead be $2^{kD}$, even if the permutations have huge image. At every step of heavy movement the previous option and at most $k$ bits of control determine the next option. After any light step enumerate the previous options and reset, just as above. On a single path to a node, multiply these option counts for completed heavy runs and the last unfinished one. The sum of their lengths is at most $D$. This argument works as well with different alphabet sizes on every edge. Thus at depth $O(a)$, with $k=n^{o(1)}$, short total communication cannot be obtained by merely making the pad permutations carry a large hidden alphabet.

## A small-packet alternative

Drop the block-partition condition entirely. If each control depends on at most $k$ arbitrary positions and each packet contains at most $d$ children of any one parent, losing at most $kd$ positions on any nonheavy step works. Use only the forward order within each packet. Then (1) holds with $m_{*,k}$ replaced by $\max(0,n-kd\lfloor\log_2s\rfloor)$ and without the potential condition. For example, for $kd\log_2 s=o(n)$ and $(1+\log_2 s)\log_2 K=o(n)$ it requires $b\ge 2^{n-o(n)}$ under the same error condition. A long sequence of tiny packets cannot implement the desired compression in this model.

## Where the proof really stops

For two words in consecutive stages consider $V_1=B_1+(-1)^u\alpha$ and $V_2=B_2+(-1)^u(B_1\bmod2)$ with ternary pads and integer representatives. At $u=0$, starting from $\alpha=B_1=B_2=0$, changing $\alpha$ to 1 changes $V_1V_2$ by zero. Realizing the same first-word change by adding one to $B_1$ changes $V_1V_2$ by one. This is an actual example of the missing term when the parent and child are jointly processed. It is a failure of this telescope, not a positive construction or an impossibility result about other ways of treating such a product. A correction using a nonlinear combination of both answers may also escape.
