# The exact address condition for triangular translations with a linear last table

This is a trial construction for the affine experiment in [ISLANDS](ISLANDS.md). It has a simple universal design, real private addresses and a sharp asymptotic **failure**. All operations are binary. The restrictions here are on how the masks enter B's table and how the user updates them, not the time or the complexity of an individual coefficient.

## 1. Rule

Write $P_j$ for the binary functions of $u\in\mathbb F_2^n$ of Boolean degree at most $j$. Work at $n\ge2$. Use a uniform $x$ of $n$ bits, $s$ fresh independent fair bits $y_i$ and one further fair pad $p$. Let $m=n+s+1$. Given the plan, the client computes
$$
 \begin{split}
   u&=x+t,\\
   v_i&=y_i+L_i(u)\qquad(i=s,s-1,\ldots,1),\\
   z&=p+L_0(u).
 \end{split}
$$
Each $L_i\in P_1$ may depend arbitrarily on the database, on $x$ and on $y_{i+1},\ldots,y_s$. For $i=0$ this permits all the $y$ coordinates. Send $(u,v,z)$ to B, get
$$
                    H(u)+\sum_i v_i \theta_i(u)+z ,
$$
and add $p$. The coefficient functions and $H$ can be arbitrary, even specific to this one table $f$. Both servers know the database. For every fixed $f,t$, the address is a permutation of the random seed by inversion in descending order. Each view is perfectly private. Since the address at zero is also a permutation, the deterministic version of the Walsh test in ISLANDS applies after reindexing.

The direct four lengths are
$$
                   (0,m,n+(n+1)(s+1)+1,1).                      \tag{1}
$$
A sends $x$, the affine coefficients and $p$. The broader experiment allows the full affine matrix of all $m$ addresses, hence pays more. For $n=1$ send a uniform translated one-bit input, using one further bit in the plan to cancel the shift in the output for any of the four affine functions. No extra address for $p$ is needed in that case.

## 2. An exact growth problem

Start with $S_0=P_1$. At step $i$ require
$$
                 \theta_i\in S_{i-1},\qquad
                 S_i=S_{i-1}+\theta_i P_1.                         \tag{2}
$$
If a fixed odd-weight table $f$ works at zero error, these conditions are necessary, as is
$$
                                  P_{n-1}\subseteq S_s.             \tag{3}
$$
Conversely (2) and (3) for a single list suffice for **every** table, with $H=f$.

To see necessity compare the identities for two seeds differing only at $y_i$, keeping $x$ fixed. Higher-numbered moves and $L_i$ do not change. Hence $\theta_i$ is a sum of an affine function and affine multiples of the earlier $\theta_j$, proving (2). For each $x$, $f(u+x)+H(u)$ belongs to $S_s$. Adding the $x=0$ version shows that $S_s$ contains every translate difference of $f$. If the weight is odd, all $2^n$ translates form a basis. Indeed the binary convolution square of $f$ is the unit mass at zero, by pairing the two summation indices off the diagonal. The differences therefore span the even-weight space, which is $P_{n-1}$. This argument does not require a protocol linear in the database.

For the positive direction expand $f(u+x)+f(u)$ using (3) in the spaces on the right of (2). Starting at $i=s$, use the affine multiplier of $\theta_i$ for $L_i$. When $y_i\theta_i$ is added, expand it in $S_{i-1}$ by (2). Continue down to the remaining affine polynomial and use it as $L_0$. This constructs exactly the allowed plan, with the stated dependencies. Use fixed linear right inverses in every expansion. In particular for a fixed $x$ the affine coefficients are jointly linear in $f,y$. The client never sees an unmasked evaluation in advance.

## 3. Asymptotics

The optimum number of fresh address bits is
$$
        \boxed{\quad (2^n-n-2)/n\le s_{\min}
                       \le 2^n/n+O(n).\quad}                       \tag{4}
$$
The lower bound follows since (2) adds at most $n$ dimensions. For the upper bound fill $P_k$ successively for $2\le k\le n-1$. In the top homogeneous part, multiplication by the coordinates acts as exterior multiplication, since repeated variables lower degree. Thus it suffices to find $b_k$ elements of $\bigwedge^{k-1}\mathbb F_2^n$ whose products by the linear forms span $\bigwedge^k\mathbb F_2^n$.

Choose these elements independently and uniformly. For a nonzero linear functional $\lambda$ on the latter space, let $r$ be the rank of contraction by a vector in the resulting alternating $k$-form. The form descends to the quotient by the kernel, so $r\ge k$. At a given $r$ there are at most
$$
                            4\,2^{r(n-r)+\binom rk}
$$
choices, by first specifying the kernel and then the alternating form on the quotient. The Gaussian binomial bound follows from the product formula and $\prod_{i\ge1}(1-2^{-i})>1/4$ (take the first three terms, then subtract the sum of remaining deficits from one for the remaining product). Every one of the $b_k$ random candidates must be orthogonal to an $r$-space for this functional to survive, jointly with probability $2^{-rb_k}$. For $3\le k\le n-3$ take
$$
                     b_k=\left\lceil\binom nk/n\right\rceil+1.
$$
For $k\le r<n$,
$$
 \frac rn\binom nk-\binom rk
  \ge \frac rn\binom nk\frac{n-r}{n-1}
  \ge \frac{n-2}{6}r(n-r).
$$
For the first inequality use the ratio of the binomial coefficients with lower index $k-1$ on $r-1,n-1$. Hence the total union bound for $r<n$ goes to zero uniformly in this range of $k$, and at $r=n$ it is at most $4\cdot2^{-n}$. Choose separately for each level. For the remaining at most three levels one may take $b_k=\lceil\binom nk/n\rceil+2n+2$, using just $\binom rk\le(r/n)\binom nk$ in the same bound. This proves (4). Tests and choices are over actual binary tensors, with no transmitted extension-field element.

So the explicit plan cost is $N+N/n+O(n^2)$ where $N=2^n$. Even an unexpected short description of the plan would leave $m=(1+o(1))N/n$ in the request to B. This is a limitation of the specified readout. For instance the determinant in ISLANDS is nonlinear in many of its off-diagonal entries and uses only quadratically many address bits on a singleton.

## 4. Small sharp values

For $n=2,3,4$ the minimum numbers of slots in this model are $0,2,4$, giving $m=3,6,9$. The following lists are in the order of (2).
$$
 \begin{array}{c|l}
 2 & \varnothing\\
 3 & u_1,u_2\\
 4 & u_1,u_2,u_3,\quad Q=u_1u_2+u_3u_4 .
 \end{array}
$$
At $n=4$ the three linear forms give all of $P_2$. The cubic parts of $Q u_j$ are the four distinct squarefree cubic monomials, completing $P_3$. For $n=3$ one nonconstant affine slot adds only two dimensions, not the three required.

Here is the four-variable minimality proof, allowing arbitrary nonlinear $\theta_i$. To reach dimension 15 from 5 with three slots, the first must be a nonconstant affine form $l$, gaining three dimensions. The second is $A+lB$ with $A,B$ affine. Multiplication by $l$ gives nothing new from this slot, so it gains at most three. The last slot must gain four, and $S_3=P_3$ exactly. If $l,B$ have dependent linear parts, the second slot is affine and together the two affine slots gain at most five (choose them as affine coordinates). Exclude that case.

Write $\theta_3=D+lE+(A+lB)F$ with $D,E,F$ affine. It cannot have degree three, since multiplication by a coordinate missing from a cubic monomial would produce degree four. Therefore the linear part of $F$ is in the span of the linear parts of $l,B$, by the vanishing of their exterior triple product. Now $l\theta_3\in S_2$. Indeed the only term needing care is $lAB$, equal to $(A+lB)A+A$. This rules out a gain of four in the last step. The proof leaves open eight address bits for a different table shape in ISLANDS.

## 5. Costs and verification

The search for the lists is public. One may enumerate binary tensors at each level, checking ordinary ranks. There are at most $2^{b_k\binom n{k-1}}$ ordered candidates at that level. Retain at most $2^n$ independent columns for solving (2)–(3). A can store a single elimination with columns ordered by the stage they first appeared. It solves for the seed offsets and higher-mask corrections using this ordering. Each needed solve takes $O(N^2)$ bit operations after $O(N^3)$ preprocessing of a square independent subsystem, and at most $s+1$ solves suffice per plan. Raw function storage for B can be $(s+1)N$ bits. The online client uses $O(n(s+1))$ operations. These estimates separate the public search, the storage and the actual bits. They make no efficiency claim for enumerating a favorable family. There is no rejection sampling and no error.

Run `python3 -B slots.py | diff -u slots.log -`. The script constructs expansions from the displayed lists by binary elimination. It verifies all seeds and inputs for every table at $n=2,3$, and at $n=4$ uses all seeds and inputs on the zero table and a basis. Fixed right inverses make the latter test sufficient for correctness on all 65,536 tables. It checks the entire address marginals, the Walsh divisibility on B's coloring for the odd tables tested, and independent exterior ranks at additional sizes. [ISLANDS](ISLANDS.md) deals with arbitrary affine plans and does not require (2).
