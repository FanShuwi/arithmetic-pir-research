# Odd cycles of unbounded length still have to pay for the dictionary

This strengthens the restricted obstruction in [VOTING](VOTING.md). We now remove the cycle-length bound. The ambient group's size, exponent, rank, and the number of formal occurrences do not appear in the estimate. The cost of permitting arbitrary cycle lengths is a weaker asymptotic lower bound, still on the scale of the known log communication. The important remaining hypothesis is to test the support **before collecting equal monomials**.

## 1. Statement

In a finite abelian group $G$ take a nonempty leaf dictionary $E$ and output dictionary $H$. Write
$$
 u=\left|\bigcup_{i\ge0}2^i E\right|,\quad h=|H|,\quad
 b=\lceil\log_2(2h)\rceil,\quad
 J=\min\{j\ge0:j(j+1)/2\ge\log_2 h\},\quad
 R=(16u)^{1+\lfloor\log_{3/2} h\rfloor}.
$$
Here $2^i E$ denotes dilation. A leaf has set $\{e\}$ for $e\in E$. At a node whose child sets are $A_0,\ldots,A_{l-1}$ take
$$
               D=\bigcup_{i\bmod l}(A_i+A_{i+1})
$$
for **any odd** $l\ge3$. Any finite tree is allowed. One can also use all the threshold-$r$ majority nodes on $2r-1$ children for $r$ a power of two. Let $T$ consist of the $t$ with *some* root set contained in $t-H$. Then
$$
 \boxed{\displaystyle
       |T|\ \le\ h\big(2+u+(4R+1)h^2\big)^{(4b+2)2^J}.}            \tag{1}
$$
The proof does not require odd order. For the frequency protocol over an odd-order index group with the widths in [VOTING (1)](VOTING.md), $C=2(u+|H^*|)$. In particular $N\le |T|$ implies, with $a=\log_2\log_2 N$,
$$
          a\le\sqrt{2\log_2 C}+O(\log_2\log_2 C),\qquad
          \log_2 C\ge\tfrac12 a^2-O(a\log_2 a).                 \tag{2}
$$
Indeed $2^J\le 2^{\sqrt{2\log_2 h}+1}$ and $\log_2 R=O(\log_2(2u)\log_2(2h))$. This is an order obstruction for these formulas. It gives no restriction on general coupling, general linear decoders or even every solution of the character equations.

It suffices to prove (1) for odd cycle nodes. A majority gate with $r=2$ already is a triangle. For larger $r$, put the children on a circle of length $2r-1$. Form subgates of threshold $r/2$ on consecutive intervals of length $r-1$, visiting their starting points by steps of $r-1$. This visits each one once and forms an odd cycle because $\gcd(r-1,2r-1)=1$. Consecutive intervals in this order are disjoint. A sum from two consecutive subgates uses $r$ different children so the new cycle set is contained in the old majority set. Iterate on the smaller thresholds. Likewise, a formal sum of pair products over any non-bipartite graph can be replaced at the support level by any odd cycle in that graph. In particular this applies to every self-complementary homogeneous quadratic gate in independent variables, since the non-loop degrees must be even, the number of edges odd, and a loop can be treated just as doubling a child. For the loop convention one may also replace a loop by a triangle of three copies of the child, keeping precisely its set of pair sums.

## 2. Bounding coefficients when the group exponent is unknown

Let $E^*=\bigcup_i 2^i E$. For a set $D$ put $\Delta=D-D$. Distance measured in $\Delta$ is the minimum number of elements of $\Delta$ needed to express a difference, with infinity allowed. The metric on a child uses the child's own difference set. It dominates the parent's metric because $A_i-A_i\subset D-D$.

**Metric lemma.** For every node with set $D$, $d=|D|$, each $x\in D$ is at distance at most
$$
                      R_d=(16u)^{1+\lfloor\log_{3/2} d\rfloor}
$$
from some element of $E^*$ in the $D-D$ metric.

First note that if $\Delta$ is a subgroup then one step suffices. Modulo $\Delta$ each descendant set is constant. Around every odd cycle, consecutive child values have one common sum modulo $\Delta$, so those values repeat with period two and are therefore equal. The parent value is twice any child value. Follow any path to a leaf. There is no division by two in this argument.

Proceed by induction on $d$, with the subgroup observation covering singletons. Fix $x\in D$ and choose arbitrary representatives $v_i\in A_i$. Write $r=R_{\lfloor2d/3\rfloor}$ for $d\ge2$. Call a vertex known if $v_i$ is within distance $r$ of $E^*$ in the parent metric. Every vertex with $|A_i|\le2d/3$ is known by induction. Moreover the endpoints of any edge with **both** sizes above $2d/3$ are known: [VOTING (4)](VOTING.md) gives $A_i-A_i=A_{i+1}-A_{i+1}$ a subgroup, and we just proved the one-step assertion for each child. Thus every edge has a known endpoint.

Every unknown vertex is next to a known one. Since $v_i+v_{i+1}\in D$, every $v_i$ lies within $r+1$ of one of the at most $2u$ centers
$$
                           E^*\ \cup\ (x-E^*).                    \tag{3}
$$
The second set is essential. A large, isolated child need not have smaller size by a constant factor, and its own approximation need not be available by induction.

Now $v_i-v_{i+2}\in\Delta$ by subtracting consecutive sums. Stepping by two is connected on an odd cycle. Assign each vertex a center in (3) at distance at most $r+1$. The graph of **used centers**, with edges inherited from this walk, is connected and each of its edges joins centers at distance at most $2r+3$. A simple path through centers uses at most $2u-1$ steps. Hence all the $v_i$ are within $2u(2r+3)$ of one another. Pick any known $i$. Then $x$ is within one step of $v_i+v_{i+1}$, which is within $2u(2r+3)$ of $2v_i$. The latter is within $2r$ of $2e$ for some $e\in E^*$. Since $2e\in E^*$ and $1+2u(2r+3)+2r\le16ur\le R_d$, this proves the lemma.

An alternative formulation of the lemma is a coefficient-size bound. If $D-D$ lies in the combinations of some generators with integer coefficients of absolute value at most two, then every member of $D$ is an element of $E^*$ plus a combination with coefficients of absolute value at most $2R_d$. Merely using membership in the generated subgroup here would introduce an uncontrolled factor depending on the exponent of $G$.

## 3. Terminal sets with small relative growth

Suppose $A+B\subset D$, $|D|=d\le h$, and $|A|,|B|\ge d/K$ with $K\ge1$. Each of $A-A$ and $B-B$ is covered by combinations of at most $2Kb$ generators, with coefficients between $-2$ and $2$. For $A-A$ the generators can be chosen in $A-A$ itself, and likewise for $B-B$.

Here is a proof with the constants used in (1). Take $C=A-a$ for a fixed $a\in A$. Since $|C+B|\le K|B|$, a sum of $s$ copies of $C$ has at most $K^s|B|$ values. For completeness, choose a nonempty $X\subset B$ minimizing $\lambda=|X+C|/|X|$. For any finite $Y$,
$$
                           |Y+X+C|\le\lambda|Y+X|.
$$
Add the translates of $X$ by the elements of $Y$ one at a time. If the old part of the next translate is a translate of $Z\subset X$, all of its corresponding translate of $Z+C$ is already covered after adding $C$. The increase on that side is at most $|X+C|-|Z+C|\le\lambda(|X|-|Z|)$ by minimality. Sum and iterate. This is the argument of [Petridis, Proposition 2.1](https://arxiv.org/pdf/1101.3507v3#page=5).

Take a maximal set of $s_0$ elements of $C$ with all subset sums distinct. Its signed combinations with coefficients $0,\pm1$ cover $C$ by maximality. If $s_0\ge b$, then
$$
      (s_0/b)^b\le\binom{s_0}b\le K^b |B|\le (2K)^b .
$$
The case $s_0<b$ already suffices. Subtract two combinations. This proves the claim. It is the asymmetric additive-dimension estimate of [Sanders, Proposition 3.1](https://arxiv.org/pdf/1002.1552v2#page=4) in the counting form related to [Schoen–Shkredov, Theorems 1 and 13](https://arxiv.org/pdf/1404.2044v1#page=6). We use the elementary count so the generators belong to the specified difference sets.

For two such child sets, the metric lemma now gives any member of $A+B$ as two members of $E^*$ plus at most $4Kb$ multiples of elements of $D-D$, with integer multipliers between $-2R$ and $2R$. This is the step where the lengths of the coefficients matter.

## 4. Choosing the stopping rule

Fix the original root set $D_0\subset t-H$. All descendant difference sets are contained in $D_0-D_0\subset H-H$. Form a common alphabet of group elements
$$
          \mathcal A=\{0\}\cup E^*
            \cup\{c z:z\in H-H,\ c\in\mathbb Z,\ |c|\le2R\}.
$$
An arbitrary subtree with weight set $D$ of size $d\le 2^{j(j+1)/2}$ has **at least one** representative in $D$ which is the sum of at most $(4b+2)2^j$ letters of $\mathcal A$. Prove this by induction on $j$. For $j=0$ a singleton is itself an element of $E^*$ by the subgroup argument. A leaf is also immediate.

For $j\ge1$ color the vertices of the cycle according to whether their sizes are at most $d/2^j$ or larger. Some edge is monochromatic.

* With both small, each child has size at most $2^{(j-1)j/2}$. Use the induction hypothesis on each. Their chosen sum belongs to $D$.
* With both large use Section 3 at $K=2^j$. The expression costs at most $2+4b\,2^j$ letters.

This proves the induction. At the root take $j=J$, pad with zeros and add one element of $H$. The cardinality bound on $\mathcal A$ gives (1). This explains the triangular scale $j(j+1)/2$: either two smaller descriptions are joined, or a relative growth factor of $2^j$ ends the recursion at that node. A uniform stopping threshold over the whole tree would give a weaker exponent.

## 5. Long cycles really add power

The need for a proof beyond the bounded-cycle case can be seen on a single frequency. This is an expressivity separation at fixed dictionaries, not a communication gain for retrieving one bit.

Take an odd integer $B\ge3$, $m=3B$, and
$$
  G=(\mathbb Z/m\mathbb Z)^2\times\mathbb Z/3\mathbb Z,\quad
  t=(0,0,1),\quad
  H=\{(0,0,0),(-1,0,0),(0,-1,0)\}.
$$
In the first two coordinates write $D=\{0,e_1,e_2\}$. Use the lattice path
$$
               (B,0)\to (B,B)\to (-B,B)\to(-B,0)
$$
of $4B$ unit steps, with points $w_0,\ldots,w_{4B}$. Write $w_{i+1}-w_i=b_i-a_i$ with $a_i,b_i\in D$, using one zero and one standard basis vector. Form the cyclic list
$$
       w_0,\ a_0-w_0,\ w_1,\ a_1-w_1,\ \ldots,\
                         a_{4B-1}-w_{4B-1},\ w_{4B}.
$$
Append last coordinate $2$ to every vertex. Let $E$ be the doubling closure of these labels. Consecutive sums in the first two coordinates are $a_i,b_i$, with closing sum zero. The last coordinate of each sum is 1. Thus one odd cycle of length $8B+1$ works. Every leaf, even after closure, has a coordinate equal to $\pm B$ among the first two: one coordinate of the path stays there on each segment, and doubling interchanges the two signs modulo $3B$.

**With the three displayed output labels, every accepted tree needs a cycle of length at least $2B-1$, even allowing arbitrary majority gates.** To prove this, first note that any node of cardinality at most two contains a member of $E$. Replace majority gates within that subtree by the interval construction in Section 1 and argue by induction. Pick a representative in $E$ for each child. Consecutive sums on the odd cycle use at most two colors. If two adjacent sums agree, the corresponding two-step endpoints agree. Remove that backtrack and continue, allowing a final loop. This always terminates at a loop since a two-coloring of the edges of an odd cycle cannot alternate. A loop sum is in $2E\subset E$.

The root set therefore equals $D'=t-H$ since it is contained there and disjoint from $E$. It is aperiodic: no nonzero translation preserves $D'$ (check the three displayed points). Every child has size at most three. If the root is a cycle and a child of size three has no member of $E$, adding either neighbor to this child must give all of $D'$. Aperiodicity forces both neighbors to be the same singleton. Remove the backtrack. The shortened cycle still has all edge sums in $D'$, and a loop on an $E$-value is impossible. Thus one obtains an odd cycle of length no larger than the original, with representatives in $E$ and all sums in $D'$. For its first vertex $v$, $2v$ is the alternating sum of these consecutive sums. In one coordinate this is $\pm B$ modulo $3B$. Each summand in that coordinate is zero or one. A length $l$ odd cycle can give least absolute residue at most $(l+1)/2$. This proves the bound.

For a majority root of threshold $r\ge4$, a child of size three with no $E$ value would force every choice of $r-1$ other child values to give the same translate, by the same aperiodicity. The other children would be equal singletons, so choosing $r$ of them would put a member of $E$ in $D'$ since $r$ is a power of two. Otherwise choose one $E$ value at each child. No value can occur $r$ times, for the same reason. One can then pair $2r-2$ occurrences into $r-1$ unequal pairs: sort equal labels together, omit the last entry and pair positions separated by $r-1$. Take the omitted value and one value from every pair. The sums all lie in $D'$. The first unequal pair gives size two, the second at least three as a two-element set has trivial stabilizer in an odd-order group, and if it gives size three this is a translate of $D'$ with trivial stabilizer. A third unequal pair already gives at least four, impossible. The remaining threshold two is a triangle, already handled.

**Even if both dictionaries are closed under doubling**, one still needs unbounded cycle lengths. There is a much smaller construction for this version. Take $m=2^{2k}-1$ and $B=m/3=\sum_{j=0}^{k-1}4^j$. Use $H^*$ in place of $H$. Travel along the same three segments in $k,2k,k$ steps, respectively, using powers $4^j$ in place of unit lengths and each twice on the middle segment. Define the leaves by the same rule, using $a_i,b_i$ either zero or an axis vector times a power $4^j$. Their doubling closure has size at most $2k(8k+1)$. Again one coordinate of each leaf is $\pm B$. The single cycle of length $8k+1$ succeeds.

Now apply the **representation** at the end of [VOTING Section 4](VOTING.md), rather than its cardinality bound. If cycle lengths are at most $2g+1$, the first two coordinates of $t$ are zero, so the special $\pm B$ coordinate of some element of $E$ must be a sum of at most
$$
                   3+2g\left(1+\lfloor\log_{3/2}(4k+1)\rfloor\right)
$$
signed powers of two. Indeed $|H^*|=4k+1$ and multiplying an individual correction by any power of two preserves its form. At least $k$ terms are needed. The circular binary string of $\pm B$ has $2k$ transitions. Adding a signed power of two modulo $2^{2k}-1$ changes the transition count by at most two, since the carry or borrow flips one cyclic interval. The all-one and all-zero representations of zero have the same count. Thus even with doubling-closed dictionaries the required maximum cycle length is $\Omega(k/\log(2k))$. No height or arity restriction on majority gates was introduced in this argument.

## 6. Checks

Run `python3 -B oddwalks.py | diff -u oddwalks.log -`. The [script](oddwalks.py) checks the interval construction, generator covers for 81,154 ordered pairs of nonempty sets, and both path constructions with all doublings. It also computes the **exact shortest length for one cycle gate** in those dictionaries. Construct an edge between $v,w\in E$ whenever $v+w\in t-H$. Breadth-first search from the even to the odd copy of each vertex in the parity double cover gives the shortest odd closed walk. This enumerates all possibilities for the single gate, including repeated labels, without enumerating trees. For $B=31$ in the first test it gives 247 versus the witness of length 249. For $k=24$ in the second test it gives 187 versus 193. The second exact number must not be used as a lower bound on the maximum gate length in a multi-level formula. The signed-power distances are independently checked by breadth-first search through $k=8$. See the [full output](oddwalks.log).
