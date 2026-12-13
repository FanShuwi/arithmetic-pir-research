# A simultaneous test for all layers of an additive Boolean design

This is a necessary condition on a candidate **after collecting like terms**, across both roles and arbitrarily many source terms. It does not use a bound on the slope of a single pass. A useful feature is that it tests a proposed sparse interaction rule even when a protocol pays only for the union of names, with no charge for the number of terms using those names.

## Exact identity and projected family

Work over $\mathbb F_2$. On $w$ matching bits $x$ let $y$ be a list of independent formal Boolean lookups. Each lookup $e$ has a support $K_e\subseteq [w]$, possibly empty. Require
$$
  L(x,y)+R(x,y+\delta(x))=x^{[w]},\qquad
       \delta_e(x)=x^{K_e}                                        \tag{1}
$$
for all bits. Superscripts denote squarefree products. Use the unique Boolean multilinear expansions of the two functions. On side $b=L,R$ let the maximum degree in $x$ be $r_b<w$. These are degrees in the matching bits alone. The two functions can be different. Repeated lookups denoting the same value must first be identified. If a shift is a sum of such monomials, (1) can first be pulled back along the linear combination map with independent masks. Any sparsity hypotheses below then apply to the pulled back terms. This does not force an implementation to pay for that expansion.

Write $U(I)=\bigcup_{e\in I}K_e$. Keep on side $b$ the terms $x^A y^I$ with $A\cup U(I)=[w]$; then forget $A$ and cancel duplicate sets $I$ modulo two. Call the resulting set family $\mathcal C_b$. Every $I$ in it covers at least $w-r_b$ positions. Put
$$
         f_b(z)=\sum_{I\in\mathcal C_b} z^I .
$$
Substitute $y_e=x^{K_e}z_e$ in (1) and extract the coefficient of $x^{[w]}$. Boolean idempotence gives the exact relation
$$
                      f_L(z)+f_R(z+\mathbf1)=1 .                \tag{2}
$$
The replacement uses only legal masks at each $x$ and tests an identity required for all of them. If a compiler works only on a correlated subset of masks, this step must be justified for it separately.

As $f_L(0)=f_R(0)=0$, both families have odd size. For $J\ne\varnothing$,
$$
    \#\{I\in\mathcal C_R:J\subseteq I\}
                    \equiv [J\in\mathcal C_L]\pmod 2.            \tag{3}
$$
The roles can be interchanged. In particular for any Boolean polynomial $P$ with every nonconstant monomial $z^J$ satisfying $|U(J)|<w-r_L$,
$$
               \sum_{I\in\mathcal C_R}P(\mathbf1_I)=P(0).       \tag{4}
$$
This is stronger than a degree test when the tested keys overlap.

## Shattering and incidence loads

Let $P_0$ be **any** set of more than $r_R$ positions and $T$ the names of keys meeting $P_0$. Each $I\in\mathcal C_R$ meets $T$. Equation (2) at $\mathbf1_T$ shows that there are an odd number of members of $\mathcal C_L$ contained in $T$. Take any inclusion-minimal such member $J$. For each nonempty subset $B\subseteq J$,
$$
          \#\{I\in\mathcal C_R:I\cap J=B\}\equiv1\pmod2.          \tag{5}
$$
Indeed, expand $z^B\prod_{e\in J\setminus B}(1+z_e)$ and use (3); only the entire $J$ contributes. The empty pattern occurs with even parity. Thus in the family obtained by adding the empty pattern the selected $J$ is shattered. The statement also holds for *any* hitting set $T$ of $\mathcal C_R$.

If $|K_e|\le k$ with $k\ge1$, put $d_L=\lceil (w-r_L)/k\rceil$. For every such $P_0$ at least $2^{d_L}-1$ distinct nonempty patterns of the right hand side occur on the incident keys, and some surviving right monomial uses at least $d_L$ of the keys, all meeting this small set of positions. The term and pattern counts cost no bits by themselves.

There is a more precise integer load test. For any nonnegative integers $b_v$ on positions $v$, define $t_v=2^{b_v}-1$. If $\sum_v t_v<d_L$, there is an $I\in\mathcal C_R$ for which
$$
             2^{b_v}\ \mid\ \#\{e\in I:v\in K_e\}
                \quad\text{for every }v.                     \tag{6}
$$
Apply (4) to the product over $v$ of the sums of the elementary symmetric functions of degrees $0,\ldots,t_v$ on the variables incident to $v$. At an incidence vector of load $m$ this sum is $\sum_{j=0}^{2^{b_v}-1}\binom mj$ modulo two. Expand $(1+T)^m=\prod_{i:m_i=1}(1+T^{2^i})$ modulo two, with $m_i$ the binary digits, to see that this sum detects vanishing of all $b_v$ low bits. The product has constant one and degree at most $\sum_v t_v$. Thus an odd number of the right sets pass all the tests at once.

Two immediate consequences follow.

* Suppose each retained right term has total repetition $\sum_{e\in I}|K_e|-|U(I)|\le s$. At most $s+r_R$ positions have even load. Choosing $b_v=1$ on any $s+r_R+1$ positions gives $s+r_R+1\ge d_L$. In particular for disjoint factors one needs $k(r_R+1)\ge w-r_L$.
* If all retained right terms have load at most $h$ per position, then $h(r_R+1)\ge d_L$. This sharper version does not round $h$ to a power of two. Use (4) with the sum of elementary symmetric functions through degree $h$ on each of $r_R+1$ positions. At a positive load $\le h$ the sum is zero. They cannot all be uncovered. More generally if $H$ positions each have a different maximum load $h_v$, the sum of these maxima on **any** $r_R+1$ positions is at least $d_L$, using the same argument.

These restrictions survive arbitrary recombination and use only terms contributing to the full top coefficient. For instance if $k,r_L,r_R=O((\log w)^c)$ then the maximum point load in some retained term has to be $w/(\log w)^{O(1)}$. After deleting any set of $r_R$ positions there is a position where that much load is possible. There is no assertion that the same term maximizes all loads.

## Boundaries

Equation (2) alone has many fake solutions. In a complete graph of two-element keys on $w\ge2$ vertices, let $f(z)$ be the indicator that every vertex meets a 1-edge, with ties relative to the complementary coloring decided by the value on a fixed edge. Explicitly, choose the 1-color if only it covers, reject it if only the 0-color covers, and choose the value on that edge if both cover. One color always covers, since a vertex meeting only 1-edges and a vertex meeting only 0-edges could not be joined. Then $f(z)+f(1+z)=1$. Every monomial in its Boolean expansion is a cover by Boolean inversion, but this does **not** give (1) with $r_L=r_R=0$ for $w>2$. In that case setting $x=0$ gives $L=R$, and invariance under shifts from two-element supports of $x$ makes the common function constant.

The disjoint inequality is sharp at $w=3,k=1,r_L=r_R=1$. With singleton keys and cyclic subscripts use $L=R=\sum_j x_j y_{j+1}y_{j+2}$. The three constant shifts give $3x_1x_2x_3$ and all mixed terms occur twice. Its three retained sets have two keys each. Every two-element selection from these keys exhibits (5).

The argument constrains designs with a full-cube identity, not arbitrary one-round PIR. In particular it is compatible with a dense internal expansion generating few external message bits. It does not rule out fast arithmetic circuits for these high-load polynomials or high reuse of the same key across many terms.
