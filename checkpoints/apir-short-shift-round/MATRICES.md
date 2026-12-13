# A private split of the address and a rectangular identity

This is an independent two-server construction with no old mask to reconstruct. It gives a concrete finite result and a new sufficient condition for a smaller order. The condition in growing dimension is open here.

For $2^9=512$ records we use **81 bits up and 10 words down at each server**, with a simultaneous single round and no setup. That is **182 bits** for bit records, or 74 three-bit words and **222 bits** for records in $\mathbb F_8$. In the precise matrix architecture below, nine is the largest address length with affine dependence on the opposite share. The lower bound uses the group cancellation idea of [GLOBAL §2 at c8aaa6b](https://github.com/FanShuwi/arithmetic-pir-research/blob/c8aaa6bb754167e3cfeb634486389d9e20dc95c4/checkpoints/pir-shared-stage-round/GLOBAL.md), here on a rectangle. It puts no constraint on arbitrary linear reconstruction protocols.

## 1. The two-site construction

Let $x\in\mathbb F_2^n$, $n=\lceil\log_2 N\rceil$, be the address. Pad the database with zero records. The client chooses $a$ uniform on $\mathbb F_2^n$, sets $b=a+x$, and draws $n(n-1)$ independent fair bits $C_{ij}$, $i\ne j$, independently of $a$. Send
$$
                 (a,C)\quad\text{and}\quad (b,D),\qquad
                  D_{ij}=C_{ij}+a_i b_j .
$$
For every $x$, $b$ is uniform, and conditionally on $a,b$ the entire right matrix is uniform. In fact the map of the left query to the right one is a permutation. Each side has the same full-view law for every target at fixed database, including all local computations and responses with a fixed schedule. Both TV distances are zero. There is no communication between servers.

For independent binary strings $u,v$ of lengths $p,q$ (the identity is for **all** strings), and a $p$ by $q$ binary matrix $Y$, write
$$
 T G(u,v,Y)=G(u,v,Y+u v^T),\qquad U=u^{[p]},\quad V=v^{[q]}.
$$
Powers by sets denote squarefree products. Say $R(p,q;s,r)$ holds if
$$
            F(u,v,Y)+T G(u,v,Y)=U V,\qquad
                      \deg_v F\le r,\quad \deg_u G\le s.             \tag{1}
$$
Every other dependence is unrestricted. We work with binary-valued functions. Swapping $u,v$ and the two endpoints while transposing matrices proves $R(q,p;r,s)$. If $p\le s$ or $q\le r$, the corresponding endpoint can take the whole product.

**Restriction.** One can set some rows and columns of the address to 1 and keep (1) without paying for fictitious matrix entries. For a missing row put $Y_{ij}=0$ and $(Y+uv^T)_{ij}=v_j$, including at missing columns with $v_j=1$. For a real row and missing column put $Y_{ij}=u_i$ and the shifted entry equal to zero. Each assigned entry is local on its own side, so the opposite-share degree bounds do not increase.

For an equal degree bound $r$ the sufficient condition is
$$
                 R(p,q;r,r)\qquad\text{for every }p+q=n.            \tag{2}
$$
Indeed expand the database function in Boolean monomials,
$$
 X_{a+b}=\sum_S c_S \prod_{i\in S}(a_i+b_i)
       =\sum_{P\cap Q=\varnothing} c_{P\cup Q}\,a^P b^Q .
$$
Coefficients are in any public $K=\mathbb F_{2^e}$, in particular $c_S=\sum_{z:\,\mathrm{supp}(z)\subseteq S} X_z$. Use the restriction above if $|P|+|Q|<n$. For the rectangle of rows $P$ and columns $Q$ all entries $C_{ij},D_{ij}$ exist since $P\cap Q$ is empty. When using the transpose, the right side takes the row role with matrix $D^T$, the left the column role with $C^T$. This works because the same rank-one difference changes one into the other in either direction. Only a fixed public rule chooses between these cases. Different terms reuse entries without any independence requirement in (1).

The left site sums its $c_{P\cup Q}F$ contributions (or the transposed role) into the coefficients of a polynomial in $b$ and the right site does the same in $a$. Each returns its whole coefficient list to the client, who knows both $a,b$ and evaluates and adds. Equation (1) gives exact correctness for every seed. Each site receives $n^2$ bits and returns $V_r=\sum_{i=0}^{\min(n,r)}\binom ni$ original words. The two-site cost is
$$
             2n^2+2eV_r\ \text{bits},\qquad
             2\lceil n^2/e\rceil+2V_r\ \text{native words}
$$
on the respective interfaces, with $e$ bits per native word.

There is also a converse for this precise split, these query matrices and these reconstruction degrees. Use the database with value one at the all-ones label and zero elsewhere. Restrict $a$ to the row positions and $b$ to the disjoint column positions with $p+q=n$. Set all other matrix entries to zero. On both sides these unused entries are now zero. The surviving identity must be (1), since the product of all $a_i+b_i$ reduces to $UV$. All $a,b$ occur for some seed and target. For word-valued formulas one can project onto the prime field fixing one. Thus (2) exactly characterizes this architecture with zero error. No converse is claimed for another decoder.

## 2. A sharp edge of the parameter range

If $q>r$ then a necessary condition is
$$
                            p < (s+1)2^{r+1}.                       \tag{3}
$$
If $p>s$ the symmetric bound is $q<(r+1)2^{s+1}$.

Suppose instead that $p\ge(s+1)2^{r+1}$. Fix $q-r-1$ bits of $v$ at one, and let $z$ denote its other $r+1$ bits. Write $v(z)$ for that full assignment. Assign disjoint row blocks $B_z$ of size $s+1$ to these $2^{r+1}$ choices. Set unused $u_i$ to one. Use a common matrix $Y(u)$ whose row $i$ for $i\in B_z$ equals $u_i v(z)^T$, and whose other rows are zero. Sum (1) over the $z$ with that same matrix. All left terms cancel by their degree bound. At $z$ the right matrix is independent of $u$ on $B_z$, since those rows are zero and other rows use only other variables. Thus the right term misses the full product on $B_z$, even with arbitrary matrix dependence. The target full product of the free coordinates survives exactly once, a contradiction.

For $q=r+1$ this is sufficient too, for **all** $s\ge0$. Put $E=\mathbb F_{2^q}$. Use a common binary basis to pack $v$ as $z\in E$, and pack the rows of $Y$ as $y_i\in E$. The polynomial
$$
                            P(t)=\prod_{i=1}^p(y_i+u_i t)
$$
has degree at most $p$, with coefficient $U$ at $t^p$. At $z$ its Hasse coefficients $[w^j]P(z+w)$ are polynomials of degree at most $j$ in $u$ once the shifted row words are given. Indeed they are coefficients of $\prod_i((y_i+u_i z)+u_i w)$. The coefficients at all $z\in E$ and orders $0\le j\le s$ determine every polynomial of degree $<(s+1)2^q$. The kernel would have each $z$ as a zero of multiplicity at least $s+1$, hence would be divisible by the monic product of exactly that degree. Dimension equality gives invertibility and a fixed linear expression for the coefficient at $t^p$.

Take $G$ to be the contribution at this one $z$ in that expression and apply a binary linear functional on $E$ fixing 1. Its degree in the hidden $u$ is at most $s$. Summing $TG$ over all $v$ then gives $U$. Consequently $F=UV+TG$ has zero coefficient on the product of all $q$ bits of $v$. Its degree in $v$ is at most $q-1=r$, proving (1). The large field in this derivation is local.

For the actual $p=7,q=2,s=r=1$ instance the weight is 1 on every first Hasse coefficient and 0 on values. For $0\le j\le7$ one has $\sum_{z\in\mathbb F_4} [w](z+w)^j=[j=7]$ by summing powers over the three nonzero elements and the zero element. We take $\mathbb F_4=\mathbb F_2[\omega]/(\omega^2+\omega+1)$ and project onto the constant coordinate.

## 3. A smaller finite system for the interior

Let $P_r$ delete terms whose $v$-degree exceeds $r$ and $Q_s$ delete terms whose $u$-degree exceeds $s$. Write functions by their unique squarefree polynomials. The operator $T$ only increases the support in each point block, and $T^2=1$. In particular $P_r T(1-P_r)=0$. Assume $q>r$ and $p>s$. It suffices to find a seed polynomial $M=P_r Q_s M$ with
$$
               (1-Q_s) T P_r T M = UV.                              \tag{4}
$$
Set $F=P_r T M$ and $G=TF+UV$. This gives exactly the degrees and identity needed in (1). Conversely given a solution take $M=P_r TF$. It is in the specified block by $TF=G+UV$ and $q>r$, and $P_r TM=F$. So the reduction loses nothing.

Here is the explicit column used by the search. For one term $Y^E u^A v^B$ of $M$, choose a nonempty edge set $J\subseteq E$ to be shifted in the two applications of $T$, with row and column footprints $R_J,C_J$. The output term is
$$
                  Y^{E\setminus J} u^{A\cup R_J} v^{B\cup C_J}.
$$
It survives only for $|A\cup R_J|>s$. Put $k=r-|B|$ and $c=|C_J|$. If $B$ meets $C_J$, toggling the stage of one such edge pairs the contributions, since it never affects the intermediate column support. Otherwise the coefficient before the row test is $\sum_{j=0}^k\binom cj\bmod2$. Indeed each chosen nonempty set of edges in a given column for the first substitution has an odd total number of choices. For $c\le k$ the sum is zero. For $c>k$ it equals $\binom{c-1}k\bmod2$. This formula greatly reduces the search. It is **not** used by the final identity checker.

## 4. The two finite interior certificates

The master rectangles for $s=r=1$ are $(p,q)=(5,4),(6,3),(7,2)$. Together with the cases $q\le1$, restrictions and transposition they cover every split up to nine. Only the first two need certificates.

Each line of [matrix54.txt](matrix54.txt) or [matrix63.txt](matrix63.txt) is a triple of decimal integers $(E,A,B)$ for an orbit sum of $Y^E u^A v^B$. Bit $qi+j$ in $E$ denotes entry $(i,j)$ using zero-based indices, and the address supports use the same low-index-first convention. Take the sum over every group element, including repeats. For $(5,4)$ rotate the five rows cyclically and independently rotate columns $0,1,2$ fixing column 3. For $(6,3)$ rotate the two row triples separately and rotate the three columns independently. Both group orders are odd. Their orbit sums preserve the target. For an output term in the shorter solved system one can record just its canonical orbit, since summing over a group of odd order counts each member of an orbit an odd number of times.

[find_matrices.py](find_matrices.py) solves (4) over the binary field in these orbit sums and reproduces both files byte for byte. [matrices.py](matrices.py) expands every orbit and substitutes entries one at a time using the direct product rule. It tests both $F+TG=UV$ and $TF+G=UV$ as polynomials, as well as both opposite-variable caps. Thus the check covers every assignment to each master rectangle, regardless of the search implementation.

| $p,q$ | saved representatives | terms of $M$ | terms of $F$ | terms of $G$ |
|---|---:|---:|---:|---:|
| $5,4$ | 133 | 1,995 | 5,715 | 2,805 |
| $6,3$ | 85 | 2,079 | 5,697 | 2,079 |
| $7,2$ | by interpolation | — | 1,143 | 301 |

At ten positions use $p=8,q=2$. Equation (3) excludes the required affine opposite-share formula. At greater lengths fix additional positions, or use $p=n-2,q=2$ directly. This proves the stated threshold within the model.

## 5. Test and a sufficient condition for growing lengths

The network test in [matrices.log](matrices.log) processes the $3^9$ pairs of disjoint sets in the expansion. Both sites compute their own ten packed coefficient outputs for the 512 unit databases, tested on all 512 targets at one sampled full seed each. There are 262,144 unit checks in addition to the exact polynomial verification. For a separate word example take the low three bits of the first SHA-256 byte of the decimal record index as each $\mathbb F_8$ word in a binary basis. For zero-based address 331 the two queries, as hexadecimal integers, are `0acfe83e78ca8dc33caba` and `0ad1c82046f5addc1cbf1`. Bits 0 through 8 form the share and the rest are the off-diagonal entries in row-major order. The replies in octal digits, constant first and then increasing coordinate, are 2564134762 and 2520443137. The two contractions add to 3. All three large master identities, access to both endpoints and padding by missing row/column values are exercised.

If (2) holds with $r\le a^{O(1)}$ for all $n$, where $a=\lceil\log_2(n+2)\rceil$, use [COUPLINGS](COUPLINGS.md) with the two $n^2$-bit inputs and the joint auxiliary vector $(a_{\rm share},b_{\rm share})$ of $2n$ bits. The use of $a$ for the size parameter here is separate from the address shares. Take $D_0=n^2+1$. This would give $\log C=O(a\log a)$ for $e\le n^{O(1)}$. Even $\log r=o(a^{2/3})$ suffices for $\log C=o(a^2)$. Equation (3) requires at least $r\ge\log n-O(\log\log n)$ in this model. The edge theorem with $q=r+1$ handles the most unbalanced nontrivial rectangles, leaving the **interior** unresolved. Neither the certificate for nine nor that edge theorem proves the growing-size condition.
