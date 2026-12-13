# When cancellation beats all formal odd-cycle trees

This gives a genuine finite separation with exactly the same doubled frequency dictionaries, including all the characters paid for by field compression. It also solves a class of dictionaries allowing arbitrary cancellation, by a binary splitting test. There is a 75-bit ordinary PIR with total traffic 40 bits in the example. The same method has an order obstruction, even in a less symmetric setting below. No asymptotic improvement of unrestricted PIR follows.

## 1. The class to be classified

Fix $m_j\ge2$, $1\le j\le l$. Take the frequency group
$$
                      G=\prod_j \mathbb Z/(2^{m_j}-1).
$$
The index group is its character dual. Write $\chi_t(x)$ for the pairing in a binary field $K$ containing the required roots of unity, e.g. of degree $\mathrm{lcm}_j m_j$. The query dictionary $E$ on each axis consists of the $m_j$ positive powers of two, with exponents from zero to $m_j-1$. The number of binary queries per side is $u=\sum_j m_j$. The two names are $Y,Y+\delta(x)$ with $Y$ uniform on
$$
     \mathcal Y=\{Y\in K^E:Y_{2e}=Y_e^2\},
              \qquad \delta(x)_e=\chi_e(x).
$$
As in [VOTING](VOTING.md), each orbit has one uniform subfield element. For the same doubled-closed output dictionary $H$ on both sides allow **all** functions $A_h,B_h$ in
$$
 f(x)=\sum_{h\in H}\chi_h(x)\big(A_h(Y)+B_h(Y+\delta(x))\big)        \tag{1}
$$
on every point $x$ of the full group and every seed. The functions can be different on the two sides and are allowed to depend on the whole database. One can impose $A_h=B_h$ instead. There is no restriction on their degree in the mask bits. For bit values one can also project the field sum to a bit by any fixed binary linear functional. Expanding the functional in Frobenius powers preserves the dictionary since it is doubled-closed.

For $t\in G$ take the least nonnegative representatives in each factor and put $w(t)$ equal to the vector of their binary Hamming weights. Assume first that $H$ consists of all frequencies of given weight vectors in $\mathcal H$, that $\mathcal H$ contains the unit vector on every axis, and that $\mathcal I=\mathcal H\cup\{0\}$ is downward closed in the coordinatewise order. The zero frequency itself can be omitted.

**Theorem.** The space of functions in (1) is the span of exactly the following characters.

* A nonzero $t$ is included if and only if
  $$
     \text{for every }p+q=w(t),\quad p\in\mathcal I
                    \ \text{or}\ q\in\mathcal I                    \tag{2}
  $$
  where the split is into nonnegative integer vectors. This is identical for equal or different endpoint functions.
* At $t=0$ the equal-endpoint criterion is that some axis $j$ supports the weight vector $\lfloor m_j/2\rfloor\,{\bf e}_j\in\mathcal H$. With different endpoints one can in addition use $0\in H$.

Write $T$ for the character set. There is an ordinary bit protocol on $|T|$ independent rows with widths $(u,u,|H|,|H|)$ and zero error and perfect privacy, by independent row selection, interpolation, and the orbit readout in [VOTING Section 1](VOTING.md). Conversely the classification concerns identities on the **full** group. It does not bound arbitrary protocols required to be correct only on a freely chosen subset of rows.

## 2. Reduction to one target and proof of necessity

The squarefree monomials $Y^S$ for $S\subseteq E$ form a $K$-basis of functions on $\mathcal Y$. In each orbit, the independent input ranges over $\mathbb F_{2^{m_j}}$ and the exponents obtained are exactly $0,\ldots,2^{m_j}-1$. Use univariate interpolation and tensor the bases. Put $\sigma S=\sum_{e\in S}e\in G$. In (1) write $Y_e=\chi_e(x)Z_e$. This changes variables bijectively on $\mathcal Y$ at every point. Equating frequency $t$ now gives
$$
        L_t(Z)+R_t(1+Z)=\widehat f(t),\qquad
        [Z^S]L_t,\ [Z^S]R_t\ne0\ \text{only if }t-\sigma S\in H.    \tag{3}
$$
The support restriction applies to each polynomial separately. This is a formal multilinear identity since translation preserves multilinearity and the monomials are independent on $\mathcal Y$. In particular one can test it on **all** binary choices of the formal variables, which need not be valid masks. Conversely summing any collection of these identities with the indicated weights reconstructs (1). Thus we can test a right hand side one. When the two endpoint functions agree, (3) uses the same polynomial on both sides.

Let $W$ be the positions of ones of $t$, considered as a subset of $E$. A useful inequality for any $S$ is
$$
               w(t-\sigma S)\ \ge\ w(W\setminus S)                 \tag{4}
$$
coordinatewise, using the counts in a position set on the right. Indeed, start with the bits in $S$ on an axis, taking all ones as an alternative encoding of zero, and add the individual set bits of $t-\sigma S$. A single power of two added cyclically creates at most one new one outside the original support: a carry clears ones and stops at the first zero. When starting at the all-one word, use zero first. End at the canonical representative. This proves (4) for arbitrary borrow patterns, not just $S\subseteq W$.

For a split in (2) put zeros on the $p$ positions of $W$ and ones on the $q$ positions, and assign all other formal variables arbitrarily. A surviving monomial of $L_t$ must miss all the $p$ positions, so $p\in\mathcal I$ by (4). A surviving monomial on the right must miss the $q$ positions, forcing $q\in\mathcal I$. At least one side contributes. This proves necessity.

For $t=0$, split every axis into two parts as equally as possible. A nonempty monomial contributing on either side uses some nonempty proper portion of one of the axes. On that axis the residue after negation is the bitwise complement and has weight at least $\lfloor m_j/2\rfloor$. The only exception could be a constant term. Constants cancel for equal endpoints and are available otherwise only when $0\in H$.

## 3. Sufficiency and the cost of the dictionary

Suppose $t\ne0$ and $|W|\ge2$. On the Boolean cube of subsets of $W$ choose exactly one member of every complementary pair $S,W\setminus S$, choosing $S$ only when the vector of counts on $W\setminus S$ is in $\mathcal I$. This is possible by (2). Force the full set to be chosen instead of the empty set. Write $P$ for the unique multilinear Boolean polynomial of this indicator. Then $P(Z)+P(1+Z)=1$ formally. The family of subsets permitted to be chosen is upward closed, so a monomial with nonzero coefficient can occur only in this family: the coefficient on $S$ is the parity of the indicator on its subsets. Moreover the full monomial is absent, since there are exactly $2^{|W|-1}$ chosen sets. For every remaining nonzero monomial, $t-\sigma S$ has the ordinary nonzero count vector of $W\setminus S$, hence lies in $H$ even if $0$ was omitted. Use $L_t=R_t=P$ in (3).

For $|W|=1$ use $P=Z_{t/2}$, since the previous power on this axis is in $E$ and in $H$. For the zero-frequency condition on axis $j$ use $W$ equal to all positions on that axis. Choose the larger member of each complementary pair, resolving ties arbitrarily. The same coefficient argument removes the empty and full terms and gives the required support after negation. For unequal endpoints with $0\in H$ the constant can simply be sent.

The criterion has a short counting consequence. Either $t\in H\cup\{0\}$ or choose a minimal subset $S\subseteq W$ whose vector of counts is outside $\mathcal I$. For any $e\in S$ both $S\setminus\{e\}$ and $W\setminus S$ have counts in $\mathcal I$, by minimality and (2). Thus
$$
              |T|\le (u+1)(|H|+1)^2.                             \tag{5}
$$
This is sharp in the exponent of total communication. Take a single large orbit with $H=E$. All weights one through three occur, and no larger ones do, giving $\Theta(u^3)$ characters with $4u$ bits. The count concerns this restricted space of representations.

## 4. A general obstruction without symmetry of $H$

In fact if one keeps these axis queries and arbitrary doubled-closed $H$ with $h=|H|\ge1$, then even for unrelated endpoint functions,
$$
      |T|\le h\sum_{i\le\lfloor\log_2(2h)\rfloor}\binom ui .       \tag{6}
$$
Use the necessary formal identity (3). Color every formal variable independently red or blue with equal probability. Some allowed monomial must be all red or all blue. For any fixed $h'\in H$, the canonical bit set of $t-h'$ is contained in **every** set $S$ with $\sigma S=t-h'$. Indeed, on a nonzero axis there is a unique subset. On a zero axis the only other subset is the full one. Consequently the union bound gives
$$
                  1\le 2\sum_{h'\in H}2^{-|w(t-h')|_1}.
$$
At least one summand before the factor two is at least $1/(2h)$. Count the possible differences to obtain (6). Thus $\log C=\Omega(\sqrt{\log N})$ in this class even when cancellations are completely unrestricted. No symmetry assumption from (2) was used.

The same argument allows extra queries. Suppose one appends $v$ extra formal variables of arbitrary frequencies, with the total set still closed under doubling and still admitting the squarefree basis used in (3). Condition on which subset $J$ of the extra variables a monomial uses. Then the probability contribution for $h',J$ is at most $2^{1-|J|-|w(t-h'-\sigma J)|_1}$. Sum over $J$, using $\sum_J 2^{-|J|}=(3/2)^v$. It follows that
$$
 |T|\le h\,2^v
            \sum_{i\le\lfloor\log_2(2h)+v\log_2(3/2)\rfloor}
                 \binom ui .                                      \tag{7}
$$
For example at subpolynomial communication with $\log C=o((\log n)^2)$, $n=\log_2 N$, one needs $v=\Omega(n/(1+\log_2(u+1)))$ by (7). This is only a barrier to retaining almost exclusively the axis queries. The extra variables can invalidate the unique-subset argument if treated as more ordinary axes.

## 5. Two axes, 75 bits, and a strict separation

Use $G=\mathbb Z/105$, writing $t=7i+15j$ for $i\bmod15,j\bmod7$. Take
$$
 \begin{split}
 E&=\{7,14,15,28,30,56,60\},\\
 H&=\{7,14,15,21,28,30,35,42,56,60,63,70,84\}.
 \end{split}
$$
These are already doubled-closed. The allowed weights in $H$ are $(1,0),(2,0),(0,1)$. On the $15$ by $7$ grid, (2) and the zero rule give exactly the targets with $\min(\mathrm{wt}(i),\mathrm{wt}(j))\le1$. To see this, weights here are at most $(3,2)$. If both counts are at least two, take both parts to have at least one of each. If one count is at most one, failure on both sides would either require two mixed parts, or one mixed part and a pure part already above the bound on its axis, or two inadmissible pure parts. None is possible at those counts. The omitted count is $(15-5)(7-4)=30$, leaving **75** frequencies.

For the twelve frequencies of weight $(3,1)$ the following cubic suffices. Write $a=Z_7,b=Z_{28},c=Z_{56},d=Z_{15}$. At $t=1$ take
$$
                P=d(a+b+c)+abc+abd+acd+bcd.
$$
Under adding one to all four variables the difference of the quadratic part is $1+a+b+c+d$. The four cubics contribute $a+b+c+d$. The seven residues in order are $84,63,35,15,56,28,7$, all in $H$. Double subscripts and target to cover the orbit. A finite linear system using **all** monomials as in (3) gives counts $50,63,75,75,75,75,75$ at successive degree caps $1,\ldots,7$ for equal endpoints.

**Independent exclusion of formal trees.** Temporarily work only with sets of weights before cancellation. Start with the seven singleton leaves. Twice perform this operation: from triples of distinct sets $A,B,C$ currently available add the inclusion-minimal new sets
$$
             (A+B)\cup(B+C)\cup(C+A)
$$
that are contained in some $t-H$ and do not contain an already available set. Keep the old sets as well. This gives a list $\mathcal L$ of 46 sets: 7 singletons, 35 triples and 4 sets of size seven. Exactly 63 of the 105 sets $t-H$ contain a list member. The construction gives a formal witness for each of those 63, but the fact that two iterations happen to work is **not** used to assert closure.

For each of the $105\cdot2^{13}=860,160$ pairs $t,S\subseteq t-H$, remove the cases where $S$ contains a member of $\mathcal L$. For the remaining 557,140 cases form a graph on the 46 entries, joining $A,B$ if $A+B\subseteq S$, including loops. **Every one of these graphs is bipartite**, as verified directly in [cancellation.py](cancellation.py). This finite certificate handles arbitrary heights: every descendant set of an accepted tree lies in some translate of $-H$, by fixing one neighbor value at each ancestor. Inductively each child set contains a list member. If the parent did not contain one, its children would therefore give an odd closed walk in one of the verified bipartite graphs. This proves the induction, with no reliance on an odd-cycle search heuristic. The interval replacement in [ODDWALKS Section 1](ODDWALKS.md) covers all permitted majority gates too. In particular allowing unbounded cycle lengths and depth still stops at **63** here. The missing twelve cubic characters pass the post-cancellation test.

**Actual bit protocol.** Use the 75 consecutive index rows $x=0,\ldots,74$ of the 105-point group. The evaluation matrix at the 75 frequencies is square Vandermonde on distinct roots. Interpolate the prescribed binary word over $\mathbb F_{4096}$ with primitive element $z$ modulo $z^{12}+z^6+z^4+z+1$ and $\omega=z^{39}$. The orbit lengths of $E$ are $4,3$. Send one uniform seven-bit name and its translate. The orbit lengths of $H$ are $4,3,4,2$. Use the constant polynomial-basis bit as the final projection and send 13 bits per reply by [VOTING Section 1](VOTING.md). This gives **$(7,7,13,13)$ bits, total 40**, no retries, zero error and perfect privacy at each fixed database. A server can preprocess all $128\cdot13=1664$ local answer bits or compute them on demand. Interpolation and all certificate searches are local, the client has only database-independent tables. This is a different example from the [63-bit, 40-bit protocol](VOTING.md).

## 6. Reproduction

Run `python3 -B cancellation.py | diff -u cancellation.log -`. The [output](cancellation.log) includes all seven degree caps, the bipartite certificate, the received field-orbit widths, and all $75\cdot128\cdot75=720,000$ scalar database-basis decodes. The script checks the query permutations and the formal difference of each polynomial. The same code tests (2) and the equal-endpoint zero rule against independent elimination for 5,624 target/profile pairs on five grids, including three-axis cases. All computations use Python's standard library. The arguments for the general classification and the counting estimates are outside the finite calculations.
