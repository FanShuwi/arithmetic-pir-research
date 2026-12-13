# Two independent answer banks and the low-degree relations of the real shifts

Consider the one-round binary interface
$$
   Y\sim\operatorname{Unif}(\mathbb F_2^m),\quad Z=Y+v_i,\qquad v_i\in S\subseteq\mathbb F_2^m.
$$
The $v_i$ are distinct, $|S|=N$. Both masks are uniform on their entire cubes. For a fixed database $X$ the client can obtain
$$
 \sum_{|A|\le l} v_i^A P_A(Y;X)+\sum_{|B|\le r} v_i^B Q_B(Z;X).              \tag{1}
$$
Here a superscript set denotes a squarefree monomial. The two arrays may be different, nonlinear in $X$, and arbitrary functions of their local masks. The degree conditions are on the **decoder weights**, not on either server. For example a protocol may send the arrays, or compress them, or permit the client to compute just the two indicated scalars from its full seed and the answers. Results below apply whenever (1) is required on all masks. They do not apply to a client free to change these coefficient functions with the mask, unless there is also a representation as in (1).

Put $D_j=\sum_{i=0}^{\min(j,m)}\binom mi$, $d=l+r+1$, and let $\mathcal R_j(S)$ denote the restriction to $S$ of multilinear polynomials of degree at most $j$. Let $\mathcal V$ be the binary vector space of all functions on $S$ expressible by (1) independently of the value of $Y$. Recovering all databases bit by bit requires $\mathcal V=\mathbb F_2^S$. Arbitrary coefficients that are fixed functions of the target in a linear decoder can be appended as additional coordinates of the shifts, ignored as mask coordinates by the servers. That embeds the interface into $l=r=1$ in larger dimension. The geometry of this **enlarged** point set matters.

## 1. Exact collapse on directions determining the low moments

**Theorem.** If $S$ determines all polynomials of degree at most $d$ (equivalently, $\dim\mathcal R_d(S)=D_d$), then
$$
                             \mathcal V=\mathcal R_d(S).
$$
Even independence just through $d-1$ suffices if there is no $(d+1)$-clique of the defect family below. The two answer banks can be redesigned simultaneously. This gives a test for increasingly random-looking shifts, including shifts with no short additive collisions.

**Positive inclusion.** Every $v^T$ with $|T|\le d$ is obtainable by expanding $(Y+Z)^T$. Each term $Y^A Z^B$ has either $|B|\le l$ or $|A|\le r$. In the first case expand $Z=Y+v$ at the left, and in the other expand $Y=Z+v$ at the right. This uses only (1) and proves $\mathcal R_d(S)\subseteq\mathcal V$ without an independence condition. Taking $|S|=D_d$ and the directions of weight at most $d$ gives an actual PIR by triangular interpolation. Its four bit lengths are $m,m,D_l,D_r$. Every seed is correct, and the deterministic answers appended to each uniform query preserve single-server TV zero for fixed $X$. For fixed $l,r$ even naive interpolation and expansion use polynomial time and space. This example is far above the target communication regime.

**Converse.** Substitute $v=Y+Z$ in (1), initially on *independent* $Y,Z$, to get a Boolean polynomial $H(Y,Z)$. Its monomials $Y^A Z^B$ have $|B|\le l$ or $|A|\le r$. Conversely this support condition suffices for (1) by the preceding expansion. In the multilinear reduction of $H(Y,Y+v)$ all nonconstant $Y$ coefficients must vanish as functions on $S$. The coefficients are unique since for each $v\in S$ every $Y$ occurs.

Suppose that $H$ has maximum total degree $t>d$. For an individual set of variables occurring twice $K=A\cap B$ and set occurring once $T=A\triangle B$, with $2|K|+|T|=t$, write $c_U$ for the coefficient of
$$
             Y^{K\cup(T\setminus U)} Z^{K\cup U}\qquad(U\subseteq T).
$$
Its support is the union of the two layers of subsets defined by
$$
                 |U|\le l'=l-|K|\quad\text{or}\quad |T\setminus U|\le r'=r-|K|. \tag{2}
$$
At total degree $t$ after substitution, each twice-used variable must contribute $Y_jv_j$, since $Y_j^2=Y_j$ loses a degree. Hence the coefficient of $Y^{K\cup(T\setminus I)}v^{K\cup I}$ is
$$
                    M_I=\sum_{U\supseteq I}c_U ,\qquad I\subseteq T.             \tag{3}
$$
No other multidegree contributes. When $|K|+|I|\le d$, the $Y$ exponent is nonempty and its entire coefficient has $v$ degree at most $|K|+|I|$. Under the determining hypothesis it vanishes identically. In particular $M_I=0$.

The following elementary interpolation on (2) will also be useful below. If both caps are nonnegative and $|T|>l'+r'+1$, moments through $l'+r'+1$ determine $c$. For zero moments, isolate a maximal nonzero small set $U$ by testing
$$
                   z^U\prod_{j\in J}(1+z_j),
     \qquad J\subseteq T\setminus U,\quad |J|=r'+1.
$$
This kills the entire large side. The result should be zero, a contradiction. To isolate the large side interchange ones and zeros. If one cap is negative, the opposite ball alone needs just its own radius, by the same maximal-set argument. Empty support gives no terms. The argument applies because $|T|>d-2|K|=l'+r'+1$ when both balls occur, and $d-|K|$ covers every required degree. This makes all $c$ zero, contradicting the top degree. Thus $H$ has degree at most $d$, and $Y=0$ proves the assertion.

## 2. Localizing the obstruction to cliques of actual low-degree dependencies

Order subsets of fixed size by lexicographic order on their incidence vectors, with $1>0$. Let $\mathcal E$ consist of those $d$-sets $I$ which are leading monomials of some degree-$d$ relation vanishing on $S$. Use degree first, then this lex order. Write $K_t(\mathcal E)$ for the number of $t$-sets all of whose $d$-subsets belong to $\mathcal E$.

**Dimension refinement.** If $S$ determines degree $d-1$, then
$$
            \dim\mathcal V \ \le\ \dim\mathcal R_d(S)
                                      +\sum_{t=d+1}^m K_t(\mathcal E).           \tag{4}
$$
In particular if $|\mathcal E|\le d$, even a degree $d+1$ contribution is impossible. The test can use every ordering of the mask coordinates.

In the preceding argument moments vanish through $d-1-|K|$. For $K\ne\varnothing$ this still suffices because $d-1-|K|\ge d-2|K|$ and it also covers the larger nonnegative cap. Thus only $K=\varnothing$ survives. In each $T$ the moments through $d-1$ vanish. **All the degree-$d$ moments are equal.** To see this, take disjoint $A,B$ in $T$ with $|A|=l,|B|=r$ and any two distinct $i,j\in T\setminus(A\cup B)$. The polynomial
$$
                 z^A\prod_{b\in B}(1+z_b)(z_i+z_j)
$$
vanishes on (2). On the small side the required $l$ ones exhaust the allowance, on the large side the $r$ zeros do. Summing with weights $c_U$ leaves just the two degree-$d$ moments. The exchange graph of $d$-subsets is connected. Write $\alpha_T$ for their common value. The previous interpolation shows that $c$ in each block is determined by $\alpha_T$.

If $T$ is lexicographically largest with $\alpha_T=1$, take any $d$-set $I\subset T$. The coefficient of $Y^{T\setminus I}$ in $H(Y,Y+v)$ is a relation of degree $d$. Every top monomial in it is $v^{T'\setminus(T\setminus I)}$ for some $T'$ containing $T\setminus I$ with $\alpha_{T'}=1$. Lex order is preserved by removing a common subset. Hence its leading monomial is $v^I$, proving $I\in\mathcal E$. Row reduction of the possible top arrays at each $t>d$ bounds the number of pivots by $K_t(\mathcal E)$. The kernel at this step consists of lower degree polynomials, and degrees at most $d$ contribute output dimension at most $\dim\mathcal R_d(S)$ by $Y=0$. This proves (4) even when some lifts are identically zero on all the honest pairs.

For example if $e=|\mathcal E|$, a lift has total degree at most the largest $t\ge d$ with $\binom td\le e$, or $d$ if none. Therefore $N$ independent outputs require $D_t\ge N$. This is a condition on how the dependencies intersect and on their number, not a statement that the presence of such cliques is sufficient.


## 3. A link test with dependencies in all degrees

Call a subset *standard* if its monomial is independent of all its predecessors on $S$ (degree first, then the same lex order). The family $\mathcal D$ of standard subsets is downward closed. Indeed multiplying a leading relation by a monomial on disjoint indices preserves the leading subset, with any idempotent repetition making a term smaller. Any polynomial of degree $r$ can be replaced by a combination of standard monomials through $r$ on $S$.

For each standard center $C$ of size at most $r$ consider subsets $W$ disjoint from $C$ on which
$$
        C\cup H\notin\mathcal D\quad
                   \text{for all }H\in\binom W{l+1}.                         \tag{5}
$$
Include the vacuous case $|W|<l+1$. Write $z_{r,l}$ for the maximum size of such a $W$. Then
$$
                 \mathcal V\subseteq\mathcal R_{t_*}(S),\qquad
          t_*=\max(d,l+r+\min(z_{r,l},z_{l,r})).                               \tag{6}
$$

To prove this, reduce the weights of both sides of (1) to standard monomials first. In the two arrays before substitution, consider terms $Y^A v^B$ or $Z^A v^B$. Choose a largest total degree $t>d$, if present, and a lexicographically largest multidegree at this degree, counting repeated coordinates twice. Denote the double and single index sets by $K,T$ as before. Let $p_B$ and $q_B$ be the coefficients of the two terms with respective local masks on $K\cup(T\setminus B)$ and controls $K\cup B$ for $B\subseteq T$. Nonzero coefficients require standard controls and the appropriate degree cap. In the expansion at $Z=Y+v$ the leading equations now give
$$
                  p_I+\sum_{B\subseteq I}q_B=0
       \quad\text{if }K\cup I\in\mathcal D,\quad K\cup(T\setminus I)\ne\varnothing. \tag{7}
$$
Indeed the coefficient of this $Y$ monomial is zero on $S$. Any nonzero contribution shown in (7) would be its leading monomial, since the common $Y$ exponent is subtracted from the largest multidegree. Repeated variables losing degree have no effect at this step.

If all $q_B$ were zero then (7) would kill every $p_I$. Take a maximal nonzero $q_B$, put $C=K\cup B,\ W=T\setminus B$. If $|K|>l$ put $h=0$, otherwise put $h=l+1-|K|$. Suppose $H\subseteq W$ has size $h$ and $C\cup H$ is standard. Sum (7) over $I=H\cup B'$ for $B'\subseteq B$. The $Y$ exponents are nonempty: when $K=\varnothing$ this uses $t>l+r+1$. Every $p_I$ is zero by the cap. Only terms containing $B$ survive the sum, and maximality leaves $q_B$, a contradiction. Thus $|K|\le l$ (the case $h=0$ is impossible), and downward closure implies (5). It follows that
$$
                       t=|K|+|C|+|W|\le l+r+z_{r,l}.
$$
The other bound follows by interchanging the two actual masks. At evaluation $Y=0$ one gets (6). This argument does not require the highest terms to contribute to the final output.

A simple example with many dependencies takes $m$ positions partitioned into groups of size at most $g$ and $S$ all words with at most one 1 per group. Then $\mathcal D$ consists exactly of such supports, by triangularity. One can extend any center by one fresh position from each distinct unused group. So $z_{r,l}\le (r+l)g$. This already gives a degree bound independent of the number of groups at fixed $r,l,g$. The test may be very weak for appended, redundant coordinates or for directions lying on a variety with many intersecting dependencies.

## 4. Cost and a comparison with short-cycle tests

Take $N=2^n$, $a=\log_2 n$, $m\ge 4n$. Suppose $\log_2 m=o(a^2)$ and $\log_2 D_l,\log_2 D_r=o(a^2)$. Then $l,r=o(a)$ by $\binom mj\ge(m/j)^j$ at $j=\Theta(a)$. Consequently $\log_2 D_d=o(a^2)$, and the determining case cannot index all $N$ bits. The same conclusion holds whenever $S$ determines just degree $d-1$ and $|\mathcal E|$ is smaller than $\binom td$ for some $d<t$ with $D_{t-1}<N$. The first cost hypothesis refers to the actual masks, the second pair to a full monomial decoder menu. The exact space inclusions hold for compressed answers as well at the same $l,r$.

For independent uniform $m$-bit directions the probability that degree $d$ is not determined is at most
$$
                  2^{D_d}\exp(-N2^{-d}).
$$
A nonzero Boolean polynomial of degree at most $d$ is nonzero on at least a $2^{-d}$ fraction of the cube: fix all coordinates outside a largest monomial, and some assignment on it must work. Take the union bound. Meanwhile the probability of a dependency of any length between 1 and $\lfloor m/(3n)\rfloor$ on distinct indexed directions is at most
$\sum_{j=1}^{\lfloor m/(3n)\rfloor}\binom Nj 2^{-m}$.
Both probabilities go to zero in the displayed cost range. Thus directions can have arbitrarily large binary girth, even high enough to defeat tests based on counting short cycles, while admitting exactly the low-degree space in this simultaneous-readout test. For instance take $m=n^3$. The obstruction uses all masks and exact equality. A model allowing inverse-polynomial error on a much larger seed space needs a separate stability argument.
