# An exact finite test for a homogeneous shift identity

Here both physical replies can use weights depending on the address. This differs from [ODD](ODD.md), whose shifted response is a scalar. Unlike repeated one-sided steps, the test below seeks a single identity with *every* partially shifted coefficient cancelling. It is a sufficient condition on a concrete model. Infeasibility of its linear system rules out only the specified homogeneous family.

## 1. Polynomial criterion

Let $p$ be an odd prime and let $w$ be an address width. Write $B_k=\{t\in\mathbb F_2^w:|t|\le k\}$, $s_*=1^w$ and use the binary characters $\chi_t(x)=(-1)^{t\cdot x}$ in the prime field. Let $\mathcal E$ be the family of multisets $E$ of exactly $p$ entries of $B_k$ with
$$
        \left|s_*+\sigma(E)\right|\le r,\qquad
        \sigma(E)=\bigoplus_{t\in E} t .
$$
Define the matrix $A$ with columns $E$ and rows all possible multisets of $p-1$ entries. Entry $A_{J,E}$ is the number of one-position deletions yielding $J$, modulo $p$. The test is
$$
                  Ac=0,\qquad \sum_E c_E=1.                      \tag{1}
$$
Equivalently $P(Z)=\sum_E c_E\prod_{t\in E}Z_t$ has $P(\mathbf1)=1$ and $\sum_t\partial_tP=0$. In that case
$$
                  P(Z+T\mathbf1)=P(Z)+T^p                        \tag{2}
$$
as a formal polynomial. Its derivative in $T$ is zero, so only degrees 0 and $p$ are possible, and homogeneity gives the top coefficient. Conversely (2) on the prescribed support implies (1). Only formal identities of the indicated degree are tested. A dual certificate of failure is a value $a_J$ for each deleted multiset satisfying $\sum_{j=1}^p a_{E\setminus j}=1$ on all allowed columns.

For each frequency $s$ of the padded database, intersect the entries $t$ with the support of $s$ by bitwise AND, denoted $t\cap s$. Define
$$
   F_s(x,Y)=\chi_s(x)P\big((\chi_{t\cap s}(x)Y_{t\cap s})_{t\in B_k}\big).
$$
If the mask is shifted by $(\chi_t(x))_{t\in B_k}$, every argument of $P$ increases by one, including any repeated arguments. Consequently the difference equals $\chi_s(x)$. The coefficient of each mask monomial depends on $x$ through a character of weight at most $r$, because its frequency is $(s_*+\sigma(E))\cap s$. As in ODD, take $\sum_s\widehat X_s F_s$ for a database over $\mathbb F_{p^e}$. These formulas give a single round with left query $Y$ uniform, right query $Y+\chi(x)$, zero correctness error and both full-view TV distances equal to zero. Each site's deterministic reply is the list of frequency coefficients. The client takes the right list minus the left list and evaluates the characters itself.

Let $u=|B_k|,\ V=|B_r|$. Each site receives $u$ prime symbols and returns $V$ extension words. Separate dense encoding uses $2\lceil u\log_2 p\rceil+2\lceil eV\log_2 p\rceil$ bits. The whole-word format uses $2\lceil u/e\rceil+2V$ words of width $\lceil e\log_2p\rceil$. All preprocessing can be deterministic and public.

A useful stronger implication of (1) follows from [PRIME-PAIRS](PRIME-PAIRS.md). Use the signed address coordinates $h_j=(-1)^{x_j}$ as $m=w$ hidden prime variables. Each address character in the output is their product on at most $r$ positions. Represent the $u$ prime symbols by $u\lceil\log_2 p\rceil$ bits. Before compression the dependence on these bits has degree at most $p$ since the substitution back into each mask variable is linear. Take the same polynomial at both sites with the right-minus-left order. In particular for $w=\lceil\log_2N\rceil$, if $k=O(1)$, $p,e\le w^{O(1)}$, and $r=w^{o(1)}$, the **total** including both uploads after compression would have logarithm $o((\log_2 w)^2)$. This implication is conditional on such a family of solutions. Here we do not have it.

## 2. Two finite tests

For $w=6,k=r=2,p=7$ the system is feasible. [orbit.py](orbit.py) groups columns and rows by permutations of six vertices. An unknown for each column orbit gives the total mass of its orbit. Each such mass can be spread equally since 7 does not divide $6!$. Deletion counts into a given row orbit do not depend on the representative. After the solve the code expands each chosen column orbit and recomputes **all** derivative coefficients without using row orbits. The resulting 51,135 nonzero terms have 62,375 distinct deleted multisets. It also checks the two replies of a dense 64-record example. At target 51 the two contractions are 1 and 3 in $\mathbb F_7$, giving record 2. There are 22 prime symbols in each of the four messages, 248 densely encoded bits or 264 bits in 88 three-bit words. Compression is not advantageous at this size.

For $w=7,k=r=2,p=11$ the system is infeasible. Add one dummy vertex to make eight. Identify a singleton with the edge from that vertex and a two-element label with its ordinary edge. Zero remains a null label. The parity vector now has even weight, and weight at least five on the seven ordinary vertices is equivalent to weight at least six on all eight. Thus one can use the full symmetric group on eight vertices. The fixed file [dual8.txt](dual8.txt) gives the dual values in order of first occurrence of the canonical deleted multiset, one hexadecimal digit per orbit. There are 17,806 such values. The code sums all eleven deletions with multiplicity for each of the 17,243 allowed column orbits. Every sum is 1 modulo 11. An invariant dual certificate works against *all* primal solutions, including non-invariant ones.

For clarity, canonicalization first refines vertex colors by their old color, singleton count and sorted multiset of neighbor colors until stable, assigning successive color indices in sorted order. It considers every ordering inside each color class, with one representative for a class with identical adjacency lists because every permutation of that class fixes the graph. It takes the lexicographically largest sorted tuple of edge indices. Thus canonicalization is independent of the initial labelling and stays inside the orbit. Orbit generation starts with the empty multiset and appends every possible edge, singleton when used, or null entry at each stage. A restriction to allowed support is made only on the last stage. Induction by deleting any entry shows that no orbit can be lost. The order for the dual file and the checksums are reproducible by [orbit.py](orbit.py) and [orbit.log](orbit.log). Only the seven-bit negative example uses the stored dual vector. The six-bit positive example is recomputed from scratch.

These are two distinct primes and parameter points. In particular the second example makes no exclusion for other primes, general affine reconstruction, or other query couplings.
