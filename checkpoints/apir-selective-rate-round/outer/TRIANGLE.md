# Four labels, two equal transforms, three private roles

Let $R$ be a commutative ring in which 2 is invertible. In the bit protocol it will be $\mathbb Z/(2^B+1)$, with no assumption of primality. On four letters $G=\mathbb F_2^2$ write $e_j$ for a coordinate row. Let $J$ be the all-ones $4\times4$ matrix and put
$$
 U_0=U_1=W=J/2-I,\qquad U_2=I.
$$
All three matrices square to the identity. Use $U_s[x]$ for row $x$. Two index digits added below always mean XOR in $G$. Sums of vectors and signs are in $R$.

## 1. A two-private local rule

Given the desired digit $i$, draw $x_0,x_1$ independently uniformly in $G$ and set $x_2=i+x_0+x_1$. Each pair is exactly uniform. The following coefficients give
$$
                    e_i=\sum_{s=0}^2 c_s U_s[x_s].
$$
They can be calculated from $(x_0,x_1,x_2)$ alone since $i=x_0+x_1+x_2$.

| Case, in this order | $(c_0,c_1,c_2)$ |
|---|---|
| $x_0=x_1$ | $(0,0,1)$ |
| $i=x_0$ | $(-1,1,1)$ |
| $i=x_1$ | $(1,-1,1)$ |
| all four letters distinct | $(1,1,-1)$ |

In the first case $x_2=i$. In the next two cases $x_2$ is the other letter and $W[b]-W[a]=e_a-e_b$. Otherwise the remaining two letters are $i,x_2$ and $W[x_0]+W[x_1]=e_i+e_{x_2}$. These are integer identities on multiplying by two. [Local.lean](../formal/Local.lean) verifies the scaled coordinate identity and the three address permutations.

## 2. Tensorization with a public access set

Use $D=4^d$ records $X\in R^D$ and the table $T_t=U_t^{\otimes d}X$ at logical role $t$. Each table takes $D$ cells and $O(dD)$ ring operations to prepare, along one axis at a time. Draw the above masks independently at all digits. The three whole strings $q_t$ have pairwise independent uniform distributions. For a role $t$ define the list
$$
  L_t(q_t)=\{w\in G^d:\ \#\{j:w_j=q_{t,j}\}\ge\lceil d/3\rceil\}.
$$
It is computable from its own query without any other query.

Expand the tensor product of the local identities. Each word $\lambda\in\{0,1,2\}^d$ has a unique winner, its most frequent symbol with ties going to the smallest. For winner $t$, rewrite the entire term in the $U_t$ basis using $U_sU_t^{-1}$. At the at least $\lceil d/3\rceil$ positions with $\lambda_j=t$ the rewriting matrix is the identity. Consequently the term is entirely supported on $L_t$. This proves
$$
       X_i=\sum_{t=0}^2\ \sum_{w\in L_t(q_t)} A_{t,w}(q_0,q_1,q_2)\ T_t[w].
                                                               \tag{1}
$$
The sets are chosen by the local queries. The coefficients in (1) use all three strings.

The exact common list length and exponent are
$$
 K_d=\sum_{j\ge\lceil d/3\rceil}\binom dj3^{d-j}
     =D^{\eta+o(1)},\qquad
 \eta=\tfrac12\big(h_2(1/3)+(2/3)\log_2 3\big)
     =0.98746\ldots <1.
$$
Indeed the count is a binomial tail of success probability $1/4$ times $4^d$. The summand is decreasing in the tail, and the first term has the displayed entropy exponent. A recursively pruned listing takes $K_d\operatorname{poly}(d)$ time because every visited prefix has a completion.

**First protocol.** Three actual servers send those lists, in one round with perfect privacy against any two, using $2d$ fair-bit query coordinates and $K_d$ ring elements in reply per server. The client uses (1). The three query lengths and three answer lengths are deterministic. Online computations can be done in $K_d\operatorname{poly}(d,\log|R|)$ online bit operations when the ring is as above. This protocol alone does not have small communication. It is useful for verifying the privacy budget before changing who sees which query.

## 3. Weight generation without enumerating $3^d$ terms

In the following generating polynomial use **integers**, evaluating the fixed matrices $2U_s U_t^{-1}$ as $2I$ or $J-2I$. Define
$$
 P_{t,w}(Z)=
 \prod_{j=1}^d \left(
   \sum_{s=0}^2 c_{s,j}\,(2U_s U_t^{-1})[q_{s,j},w_j]\, Z_s\right).
$$
Write $a_{t,w}$ for the sum of its coefficients with winning count vector $t$. Then $A_{t,w}=2^{-d}a_{t,w}$ in $R$. Multiplication by one linear polynomial at a time keeps at most $(d+1)^3$ counts, with integer coefficient 1-norm at most $6^d$. This algorithm computes each weight in polynomial time in $d$. All its dependencies on the client are local to the digits of $q_0,q_1,q_2$.

For the compressed version split the digits into $m=\lceil d/b\rceil$ consecutive blocks of at most $b=\lceil\log_2(d+2)\rceil$ digits. The client forms a **bit vector** $v^{(t)}$ containing the signed binary digits of every block coefficient, for every local word $w_{\rm block}$, every count vector, and the public role $t$. For example use separate nonnegative positive and negative parts. Each block has at most $4^b(b+1)^3 O(b)$ bits. This is polynomial in $d$. For any fixed $w$ the coefficient $a_{t,w}$ is the sum of products obtained by choosing one count vector and one signed digit in each block, accepting only winning totals, and multiplying by the corresponding signed powers of two. This costs at most
$$
                      (O((b+1)^4))^m=2^{o(d)}
$$
term visits per $w$. Each product uses one bit per block. Expanding $v_k=(1-(-1)^{v_k})/2$ gives at most another $2^m$ Walsh terms. This is a syntactic expansion. Its recipe is public to any server knowing $q_t$ and $w$, and does not require actual hidden bit values at that server.

For the actual count bound, each individual summand per block has one of three role labels per digit and an integer factor of absolute value at most two. The triangle inequality gives $6^{|\mathrm{block}|}$ even before collecting equal counts. A dictionary padded to $3b+1$ digits per sign and count suffices.

Use representatives $0\le T_t[w]\le 2^B$ of the outer table and ask the pair to evaluate the integer
$$
                       F_t(v)=\sum_{w\in L_t} a_{t,w} T_t[w].       \tag{2}
$$
Its absolute value on honest inputs is at most $D6^d2^B$. It suffices to use a known odd inner modulus above twice this bound, take the centered lift, reduce modulo $2^B+1$ and then multiply by $2^{-d}$. Reduction between *different* residue rings without this bounded integer lift would not justify (1). The [sparse evaluator](../inner/EVALUATOR.md) gives short replies and takes $D^{o(1)}$ work per listed cell, in addition to obtaining the cell. We never compute the full Walsh transform on the exponentially many possible $v$.

## 4. Reuse three physical servers

Assign logical role 0 to physical pair $(A,B)$, role 1 to $(A,C)$ and role 2 to $(B,C)$. Send $q_t$ in the clear to both servers in its pair, and run a fresh two-server evaluation of (2) on that pair. Each server performs its part using its own endpoint alone. All six endpoint queries, including the public $q_t$ values, are sent together. There is no interaction between servers.

Condition on all three outer strings. For a given physical server, each private inner query has the same distribution for **every** bit vector being evaluated. Its law may depend on the public role and local outer query. Use independent randomness for the three pairs. Thus the two inner names received by that server have a product law depending only on the two outer queries it sees. Those two are jointly uniform independent of $i$. This verifies exact privacy of the server's complete query, including the separately processed pieces of the database if independent coins are used. Each pair recovers its integer for **every** realization, so the summed answer is exact. One pair of colluding physical servers would learn all three outer strings and hence $i$. This compressed arrangement is one-private.

There is also a negative check on the inner randomness. If two translated roles on a common server reused the same initial XOR mask, their hidden input difference would be exposed. Individual uniformity of the first masks would not imply the product statement. All calls here are independent.

Server $A$ uses only the $W$ table. Servers $B,C$ need the $W$ and identity views. Keeping both would cost about twice the database length. [Storage](../storage/STORAGE.md) proves the cost of furnishing both views and a separate reduction that makes the maximum persistent size at most the original bit length.
