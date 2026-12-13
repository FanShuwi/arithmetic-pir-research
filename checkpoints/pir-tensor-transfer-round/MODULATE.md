# Relabeling two banks, and a test on the actual two summands

The proposed construction was to use **two tiny banks, both allowed to move**, by random affine relabelings of all the records. The hope was to get the *difference* of two circuit-compressed spectral tables to be a point mass. Here is the exact privacy condition and a negative test. The test ended up not needing either a common bank or affine relabelings. It works on actual decompositions that may be chosen differently on every edge. It requires specific structure of those decompositions. It is not a lower bound against all linear PIR.

Write $N=2^n$, with a replicated bit at each of the binary $n$-tuples. Use two noncolluding servers in one round.

## 1. A small-query attempt

Let $G=\mathrm{AGL}_n(2)$ and let $U,V$ be fixed row spaces of functions on the labels over a chosen field $K$ (binary or ternary below). Look for $T_s\in G$ and $a_s\in U$, $c_s\in V$ for each label $s$ such that
$$
      e_s=a_s+c_s\circ T_s,\qquad s\mapsto T_s s\text{ is bijective}.
$$
Here $e_s$ is the indicator of the singleton $s$. Pick uniform $g\in G$. For index $i$ send $g$ and $h=T_{g i}g$ respectively. Each returns dot products with a basis of its bank precomposed by its query. With $s=g i$ the two contractions add to $X_i$ at **every** seed. For fixed $i$, $g\mapsto h$ is a permutation. From $h i$ recover $s$, then $g=T_s^{-1}h$. In fact bijectivity on labels is necessary for this permutation condition, since the group is transitive. This extra condition matters even when the pointwise identities all hold.

With exact uniform sampling (possible with rejection), the two separate views, including the answer for each fixed database, have TV zero. With $m=\lceil\log_2|G|\rceil$, reduction of $m+j$ fair bits modulo $|G|$ gives sampling TV at most $2^{-j}$. The left view is target-independent and the right view has target-to-target TV at most $2^{1-j}$, with unchanged zero error. The four bit lengths can be taken to be
$$
                 m,\quad m,\quad
                 \lceil\log_2|K|\rceil\dim U,\quad
                 \lceil\log_2|K|\rceil\dim V .
$$
Here $m=O(n^2)$. One can rank and unrank linear parts by selecting an ordered basis column by column, recording the complement of the current span in numerical order. Even listing the $2^n$ choices for each column costs only polynomial time in $N$. Given the data of the proposed identities, online time and storage are polynomial in $N$, with no database-specific setup. There is no efficient construction of suitable short banks here. A Boolean database is embedded in $K$, and all the field-operation costs here are local bit computation.

## 2. Binary replies with low-complexity overlap

Allow **arbitrary** distributions of simultaneous queries, independent of the database. The binary linear answer spaces at a given left and right query can be chosen afresh, with dimensions at most $b_L,b_R$ respectively. The decoder is arbitrary. At a pair serving $i$, consider any decomposition $e_i=a+c$ into one row from each actual bank. Work over $\mathbb F_4$ with $\omega^2+\omega+1=0$. For $\xi\in\{0,1\}^n$, use
$$
   M_i(\xi)=\omega^{\sum_j i_j\xi_j},\qquad
   A(\xi)=\sum_x a_x M_x(\xi),\qquad C(\xi)=\sum_x c_x M_x(\xi) .
$$
The exponent is an **integer sum**, reduced modulo three. These are probes, not group characters of the binary translation group. We do not assume invariance under a change of basis. Write $S_A=[A\ne0]$, $S_C=[C\ne0]$ and $O=S_AS_C$ as Boolean functions. Then
$$
                 O=\operatorname{Tr}_{4/2}(A/M_i)
                   =\operatorname{Tr}_{4/2}(C/M_i).                 \tag{1}
$$
Indeed $A+C=M_i$. The possibilities for $A/M_i$ are $0,1,\omega,\omega^2$, and exactly the last two have trace one and give overlap. Thus **both** rows, after modulation by the label, witness the same overlap function. The probe operations do not cost messages in the test.

For $0\le t\le n$, call a decomposition eligible if either

* $O$ has an inclusion-maximal monomial of size at most $t$ in its multilinear Boolean expansion, or
* $O=0$ identically and either $S_A$ or $S_C$ has such a monomial.

The constant 1 qualifies and the zero polynomial has no monomials. If both supports have degree $\le d$, then $t=\min(2d,n)$ suffices. The test also applies to some very high degree supports. Let $\eta_L,\eta_R$ be the two respective worst pairwise target TV distances of the marginal queries. Define
$$
 E_t(b)=b\sum_{d=0}^t\binom nd 2^d
             \left(2^{\lfloor(n-d)/2\rfloor}+2^{\lceil(n-d)/2\rceil}\right).
$$

**Bound.** With uniform target and its true joint query law,
$$
 \Pr[\text{there is an eligible decomposition}]
             \le \frac{E_t(b_L)+E_t(b_R)}{N}+\eta_L+\eta_R.          \tag{2}
$$

**Proof.** Fix one left query. Sort targets by a witnessing subset $D$ of size $d$ and the bits $i_D$, choosing just one witness per target. Charge a nonzero overlap to the left, and a zero overlap to a side with a witnessing support. The partner query, decomposition and target may all affect the choice. At fixed $D,i_D$, for each charged target choose a witnessing left row. On the outside variables $\xi$ form the matrix
$$
              T_{i,\xi}=\sum_{z\in\{0,1\}^D}
                     \omega^{-\sum_{j\in D}i_jz_j} A_i(z,\xi).
$$
Its row rank over $\mathbb F_4$ is at most $b_L$, since the contraction here is now the same map on the whole left bank. Write $M$ for the matrix $M_{i_{\bar D}}(\xi)$ on these rows. It has full row rank, by the tensor power of the two-by-two matrix with rows $(1,1),(1,\omega)$. The outside labels are distinct.

For the overlap case, summing (1) over $z$ gives one everywhere. A monomial survives this sum only if its support contains $D$, and the only such support present is $D$ itself. Hence, with all powers and products below entrywise,
$$
                1=M^{-1}T+M T^{[2]} .
$$
Split $\bar D=H\sqcup K$ into two parts with sizes differing by at most one and write $M=M_H M_K$. Multiplying the last identity by $M_H M_K^{-1}$ gives
$$
           M_H M_K^{-1}=M_K T+M_H^{-1} T^{[2]}.                   \tag{3}
$$
The left hand side has full row rank by the same tensor argument, using $\omega^{-1}$ on $K$. Frobenius squaring preserves rank, and each entrywise product costs at most the product of ranks by expanding rank-one terms. This gives at most $(2^{|H|}+2^{|K|})b_L$ such targets. In the zero-overlap case $A_i=M_i S_{A_i}$, so $T=M$ directly, with cap $b_L$. If a class contains both types, one may **avoid adding the extra cap** by using a row-dependent coefficient in (3): for the second type use $M_H M_K^{-1}=M_K T$, setting the second term to zero on those rows. The same rank bound applies to the whole class. The proof on the right exchanges $A$ and $C$.

For either side the bound just proved is on the number of labels at a single query for which *some* partner and witness exist. Under a fixed reference marginal this event has probability at most that count divided by $N$. Replacing the marginal by the actual one for each label adds at most its TV from the reference marginal. Summing the two side events gives (2). In particular there is no averaging of independent re-pairings of the two servers. $\square$

For uniform database and mean bit error $\varepsilon$, the probability of **some** exact decomposition is at least $1-2\varepsilon$. If there is none, two inputs differing by a common kernel element flipping the target give the same two answers, so success conditional on the pair is at most $1/2$. This also handles affine answer offsets. Thus, when $\eta_L+\eta_R+2\varepsilon=o(1)$ and a positive constant mass of edges admits eligible decompositions for $t=\lfloor n/16\rfloor$, one needs
$$
        b_L+b_R\ \ge\ 2^{(1/2-H_2(1/16)-1/32)n-O(1)} .
$$
Here $H_2$ is binary entropy and the exponent is positive. For short answers every possible decomposition, on almost every edge with an exact one, has complicated overlap or, when disjoint, complicated individual supports. This is a condition on the **used linear combinations**, not simply the individual transmitted basis vectors. Zero overlap alone does not imply the condition. A transform of a delta and a transform of a constant row have very different support geometry.

For an additional direct check on (1), the coefficient of $\xi^J$ in $O$ equals
$$
 \left[\sum_{j\in J}(-1)^{i_j}\not\equiv0\pmod3\right]
        \sum_{x:\ x_j\ne i_j\ (j\in J)} a_x \pmod2.                \tag{4}
$$
Expand $M_x/M_i=\prod_j (1+(\omega^{x_j-i_j}-1)\xi_j)$. At a differing bit the factor in the coefficient is $\omega^{-(-1)^{i_j}}$, and taking the trace proves (4). Neither this check nor the rank test uses division by the order of a mask group.

## 3. Ternary linear replies, including sparse errors of the support description

Now work over $\mathbb F_3$ and require the two actual contributions of any counted decomposition to sum to $e_i$ over this field. Use the binary group Walsh transform instead of the preceding probes,
$$
      \chi_i(\xi)=(-1)^{i\cdot \xi},\qquad
      A(\xi)=\sum_x a_x\chi_x(\xi),\qquad C(\xi)=\sum_x c_x\chi_x(\xi).
$$
Call the decomposition eligible if each nonzero indicator $S_A,S_C$ agrees, except on at most $e$ of the $N$ points **per side**, with a Boolean multilinear polynomial of degree $\le t$. Unlike Section 2, this property is invariant under any affine relabeling. An invertible affine map on records permutes frequencies by a linear map and multiplies each Walsh value by a sign. Substitution of linear forms does not increase Boolean degree.

Let
$$
     R_t(b)=\left(1+b+\binom{b+1}2\right)^{2^t},
     \qquad E=2^{t+1}e .
$$
If $(2R_t(b)+1)E\le N/2$ for $b=\max(b_L,b_R)$, then
$$
 \Pr[\text{there is an eligible decomposition}]
      \le 8(t+1)\frac{R_t(b_L)+R_t(b_R)}{N}+\eta_L+\eta_R.         \tag{5}
$$

**Proof.** Put $P=\chi_i A$, so $\chi_i C=1-P$. The support bit of $A$ tests $P\ne0$ and the complement of the support bit of $C$ tests $P=1$. Pick approximants as in the hypothesis. Charge a target to the side with a nonzero approximant of maximum degree $d$ among the two, breaking ties arbitrarily. At least one is nonzero since the two supports cover the cube and $2e<N$. Fix a left query and choose one witness for each target that can be charged to it. Group by $d$.

Choose $d$ uniform independent random directions in $\mathbb F_2^n$ (sampled with replacement). The probability that the $d$-fold additive derivative of a fixed degree $d$ Boolean polynomial is constant one is at least $1/4$. Indeed if a polynomial has degree $j\ge1$, the directions for which the first derivative misses degree $j-1$ are the kernel of a linear map whose rank is at least $j$. For a top monomial on $J$, read the coefficients on $J\setminus\{i\}$ in the first derivative, for $i\in J$. Restricting the direction to $J$ gives the identity matrix on these coefficients. Thus successive derivatives succeed with probability at least $\prod_{j=1}^d(1-2^{-j})\ge1/4$, using the sum bound on the factors with $j\ge2$. At $d=0$ the claim is immediate. The $d$-fold derivative of the other approximant is always constant.

Fix the directions and retain targets where the chosen side passed. For every subset sum $h$ of the directions (with multiplicity) use the ternary matrix
$$
               Z_{i,\xi,h}=\chi_i(h) A_i(\xi+h)=\chi_i(\xi)P_i(\xi+h).
$$
For each $h$ its rank is at most $b_L$, since the column permutation is shared and the row sign is harmless. The matrix
$$
                 J_{i,\xi}=\prod_h \Big(1+\frac{Z_{i,\xi,h}^2+Z_{i,\xi,h}}2\Big)
$$
has rank at most $R_d(b_L)$. Indeed entrywise squaring of a rank $b_L$ decomposition uses at most $\binom{b_L+1}2$ distinct products. Each factor in the displayed product is $-1$ precisely for $Z=1$, and otherwise $+1$.

Outside of at most $2^{d+1} e$ columns in each row, all shifted support tests in the product agree with their approximants. There the parity of the number of shifted $P\ne0$ is odd. The parity of the number of shifted $P=1$ is fixed per row by the derivative of the complement of the other approximant. Thus the parities of $P=1$ and $P=-1$ are opposite. Flipping $\chi_i(\xi)$ swaps those two counts in the product for $J$, so on these columns $J_{i,\xi}=\sigma_i\chi_i(\xi)$ with a sign $\sigma_i$ that depends only on the row.

To see the effect of the exceptional columns, take any $r$ distinct Walsh rows. They have full rank over $\mathbb F_3$ by tensoring the two-by-two Walsh matrix. Every translate of one column basis is another such basis by row signs. Deleting $h_0$ columns thus leaves rank at least $r(1-h_0/N)$ by averaging a random translate of that basis. For $r=2R_d(b_L)+1$ rows, the union of exceptions would remove at most $rE\le N/2$ columns. On the rest $J$ would have rank at least $r/2>R_d(b_L)$, impossible. (If $r>N$, the row count is automatic.) Therefore at most $2R_d(b_L)$ rows can pass the direction test. Taking expectations shows there were at most $8R_d(b_L)$ rows at this degree before testing. Sum the degree counts, take the same proof on the right and use the marginal argument of (2). $\square$

Consequently, under vanishing TV and constant probability of such decompositions, with $e\le N^\alpha$ for any fixed $0\le\alpha<1$, one needs
$$
                      2^t\log_2(b+2)=\Omega_\alpha(n).
$$
If the left side were less than a sufficiently small constant times $n$, then $t=O(\log n)$, $R_t(b)\le N^{(1-\alpha)/3}$ and both the exception hypothesis and a vanishing right side of (5) would follow. Thus a putative $\log_2 C=o((\log_2 n)^2)$ implementation via two affine banks with this support description needs
$t\ge\log_2 n-2\log_2\log_2 n+\omega(1)$.

A ternary linear or affine decoder required to return the target bit **as the corresponding field element** has an exact coefficient decomposition on at least $1-2\varepsilon$ of the edges for uniform data and mean error $\varepsilon$. Fixing all but one mismatched input bit shows this. For arbitrary nonlinear decoding of ternary forms on a bit database the implication is not asserted. The estimates only restrict decompositions satisfying the support conditions. They neither turn a high-rank uncompressed table into an answer-length lower bound nor show that every good affine bank has a simple support description.

## Checks

Run `node modulate.mjs` and compare [the output](modulate.log). The check uses exact finite arithmetic. It covers all binary splittings on three label bits, all ternary splittings on two bits, and a small group action including a failed privacy condition. The probability, stability and asymptotic bounds above are mathematical arguments.
