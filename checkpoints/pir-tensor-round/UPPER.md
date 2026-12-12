# A binary two-server upper bound using an affine chart and ordered errors

[TERMINAL](TERMINAL.md) gives a second terminal schedule with download coefficient $1+o(1)$ and the same leading coefficient for the upload and total.

All logs in this note are base two. $N$ denotes the number of independent database bits, $n=\lceil\log N\rceil$ and $a=\lceil\log(n+2)\rceil$. Write
$$
\gamma=\frac{1}{\log(4/3)},\qquad \frac{\gamma}{2}=1.204710419\ldots .
$$
For all sufficiently large $N$ there is a one-round two-server information-theoretic scheme with replicated databases, two noncolluding roles, private fair client bits, no setup and no preprocessing. If $U,V$ denote the per-server upload and download in **bits**, respectively, then
$$
\log U\le \tfrac{\gamma}{2}a^2+O(a\log a),\qquad
\log V\le \tfrac65 a^2+O(a\log a).
$$
The four messages have fixed widths $(U,U,V,V)$, hence $\log C=\log(2U+2V)\le (\gamma/2)a^2+O(a\log a)$. Each complete local query is perfectly private and every tape is correct. Both responses and reconstruction are binary linear. There is a uniform polynomial-time implementation. For the same leading constants with $O(a(\log a)^2)$ remainder the servers can instead run in $N^{1+o(1)}$ bit operations on a word RAM, with no storage assumption beyond ordinary working space and replicated input.

This improves the explicit $3.77621\ldots$ leading constant of [Ragavan v2, Theorem 5.23](https://hexagonmath.org/pdf/2612.01006v2#page=47), abbreviated R, within the same $\Theta(a^2)$ scale of the displayed bounds. R's Section 12 asks for smaller slope and for $o(a^2)$ separately. The latter remains open here. The proof uses R's cycle lift, the idea of differences along a flag, and the rotation count. The final interpolation proof only needs two groups at each move. An independent [tensor lemma](JETS.md) handles the exceptional slots. Applying the flag identity in an **affine chart** avoids an extra $\log D$ in the cutoff for the final answers. Sections 1 and 2 prove the construction directly, with two local lemmas in [BALANCE](BALANCE.md) and [JETS](JETS.md). The schedule is proved below, including the range outside Proposition 5.21. No claim of priority against all other papers is intended.

## 1. Local pass

Use R's Boolean convention for the arithmetic in this section. A position set $[w]$ has variables $\lambda_j$, and a table entry $y_u$ for each subset $u$. Write $\lambda^u=\prod_{j\in u}\lambda_j$. All identities below are identities of functions of bits, using the unique multilinear representatives. The operator
$$
\Delta F(\lambda,y)=F(\lambda,y+\delta(\lambda))+F(\lambda,y),
\qquad \delta(\lambda)_u=\lambda^u
$$
is linear. A design has $\Delta F=\lambda^{[w]}$. A term $\tau=\lambda^A\prod_{i=1}^D y_{u_i}$ has answer set $A$, query sets $u_i$ and $D$ entries. The case $D=0$ can be deleted since its difference is zero.

**Pass lemma.** Write $J_0\ge64$ for the number of lifts in the schedule (denoted by $J$ there), and let $D,h\ge1$, $r=|A|$. Either sufficient test below allows us to replace $\tau$ with a Boolean polynomial $G$ having the same difference.
$$
\begin{array}{ll}
  \text{intermediate}&r\ge(4+12/J_0)h+\log_{1+1/J_0} D+4J_0+8,\\
  \text{terminal}&r\ge16h+(6/5)\log D+18 .
\end{array}
$$
The replacement controls the answer sets, query sets and entry counts.

1. Every answer set is contained in $A$ and has size at most $r-h$.
2. Each query set is $u_i$ or $u_i\cup\{p\}$ for some $p\in A$.
3. Each term has at most $D+3h$ entries.

No disjointness of $u_i$ from one another or from $A$ is assumed.

**Interpolation.** In dimension $m=r+1$ put
$$
 t=(1,\lambda_A),\qquad e=(1,\mathbf1),\qquad\varphi(t)=t_0,\qquad
 Y_i=(y_{u_i},(y_{u_i\cup\{p\}})_{p\in A}).
$$
Under the query shift, $Y_i$ changes by $\lambda^{u_i}t$. The equality is true even when $p\in u_i$, as $\lambda_p^2=\lambda_p$ on bits.

[The balanced interpolation proof](BALANCE.md) expresses evaluation at $(e,\varphi,\ldots,\varphi)$ on tests of point degree at most $h$ and linear in each of $D$ forms as a sum of evaluations. In each summand at most $h$ form slots are marked. All unmarked forms annihilate the point and have joint rank $\le r-3h+2$. Apply this identity to the test
$$
 t_0 f(t_1,\ldots,t_r)\prod_{i=1}^D\sigma_i(Y_i),\qquad\deg f<h.
$$
Here $t$ is the variable point and $\sigma_i$ are the variable forms. The $Y_i$ are held fixed. Terms with $t_0=0$ disappear. Write the remaining list as $(v;\sigma)$ with point $(1,v)$. Thus
$$
 \sum_{(v;\sigma)} f(v)\prod_i\sigma_i(Y_i)
       = f(\mathbf1)\prod_i y_{u_i}. \tag{1}
$$

**Reusing the coordinates of the first interpolation.** For one tuple denote its marked set by $J$, put $B_i=\sigma_i(Y_i)$, $\epsilon_i=\sigma_i(1,v)$ and $y_i^0=y_{u_i}$. We will replace the point mass $[\lambda_A=v]\prod_i B_i$ with an invariant correction having the same answer degrees above $r-h$. In marked slots expand
$$
 B_i=C_i+\epsilon_i y_i^0,\qquad C_i=B_i+\epsilon_i y_i^0 .
$$
For each $S\subseteq J$ use $C_i$ for $i\in S$ and $\epsilon_i y_i^0$ for $i\in J\setminus S$. Discard zero summands. Put $d'=|J|-|S|$. The affine equations
$$
 \sigma_i(1,\lambda_A)=0\quad(i\notin J),\qquad
 \sigma_i(1,\lambda_A)=\epsilon_i\quad(i\in S)
$$
hold at $v$ with codimension at most $r-3h+2+|S|$. Inside their solution set choose an affine subspace $\Theta$ through $v$ of dimension $l=d'+2(h-1)$. This fits since $|J|\le h$.

Give $\Theta$ coordinates $\mu_p$ for $1\le p\le l$ mapping $v$ to $\mathbf1$. Extend them affinely to the entire space, writing $\mu_p=L_p(1,\lambda_A)$ with linear $L_p$. For $i\in J\setminus S$ let $Z_{p,i}=L_p(Y_i)$. Under a shift $Z_{p,i}$ changes by $\mu_p\lambda^{u_i}$ and $y_i^0$ by $\lambda^{u_i}$. Thus the slots
$$
 W_p=\big(\mu_p,(Z_{p,i}+\mu_p y_i^0)_{i\in J\setminus S}\big)
$$
are invariant. On $\Theta$ all $C_i$ for $i\in S$ and $B_i$ for $i\notin J$ are invariant too.

Use the multilinear functional $L$ from [JETS](JETS.md) for $d'$ bits and $h-1$ exceptions. Expand each $W_p$ as $\mu_p(1,(y_i^0)_i)+(0,(Z_{p,i})_i)$. The unperturbed coefficient is the desired product and every term with between one and $h-1$ exceptional slots is zero, giving
$$
 L((W_p)_p)=\mu^{\mathrm{all}}\prod_{i\in J\setminus S}y_i^0 + R,\qquad
                         \deg_\mu R\le l-h . \tag{2}
$$
If $d'=0$ just use $\mu^{\mathrm{all}}$, including the empty product. Multiply the **whole** expression by
$$
 [\lambda_A\in\Theta]\prod_{i\notin J}B_i\prod_{i\in S}C_i
 \prod_{i\in J\setminus S}\epsilon_i .
$$
The result is invariant everywhere. Its leading part is the desired summand since $[\lambda_A\in\Theta]\mu^{\mathrm{all}}=[\lambda_A=v]$. The error has answer degree at most $(r-l)+(l-h)=r-h$, as membership in $\Theta$ uses $r-l$ affine equations and none of the $Y_i$ depend on $\lambda$ in the unshifted expression.

**Cancellation.** Add these corrections over all $S$ and over all tuples, then add $\tau$ to get $G$. All additions are in characteristic two. This preserves $\Delta\tau$. Up to terms of answer degree at most $r-h$ the result equals
$$
 H=[\lambda_A=\mathbf1]\prod_i y_{u_i}
       +\sum_{(v;\sigma)}[\lambda_A=v]\prod_i B_i.
$$
Equation (1) gives $\sum_{\lambda_A} f(\lambda_A)H=0$ whenever $\deg f<h$. For each $E\subseteq A$ with $|E|>r-h$, use $f=\prod_{j\notin E,\ j\in A}(1+\lambda_j)$. The sum of the values of $H$ on inputs supported on $E$ equals the coefficient of $\lambda^E$ in its Boolean multilinear representative. Hence all such coefficients vanish. This calculation works pointwise for every assignment of the table entries. All new entries extend old sets by at most one position. At most $D-d'+l\le D+2(h-1)$ entries occur in a correction. This proves the three claims. Equal monomials must be cancelled within the full replacement before using the new answer cap.

**Effective construction.** For every $v$ and mask of marks enumerate bases of subspaces of the annihilator of $(1,v)$ of dimension at most $r-3h+2$. Use basis choices in unmarked slots and ambient basis choices in marked slots. Multilinearity preserves (1) under this expansion. Marked slots remain marked even if their new evaluation vanishes. Solve (1) by elimination on at most $2^r m^D$ equations, from monomials $f$ and basis inputs in each $Y_i$. Use a basic solution with at most that many nonzero terms. The $2^{O(m^2+D)}$ extra factor in the column search is scratch work. It does **not** recur in the saved polynomial. The chart, basis extensions and tensor functional use elementary binary elimination. Expanding indicators and affine changes costs at most $2^{O((D+h+r)\log(m+2))}$ per surviving tuple. The cost through all lifts is accounted for below.


## 2. Lifts, scheduling and cost

Use initial width $k=a\lceil\log(a+2)\rceil$ (or $a\lceil\log(a+2)\rceil^2$ in the near-linear version). Start with $y_{[k]}$. Let $J$ be the least nonnegative integer such that $w_J=(k+1)2^J-1\ge n$. Asymptotically $J=a-O(\log a)$, $w_J\le 2n+1$, $2^J=O(n/k)$.

At stage $j$, lift from $w=w_{j-1}$ to $w_j=2w+1$ by the odd cycle of R, Lemma 4.7. If $F_p$ is the copy of the child design on the $w$ consecutive positions following $p$, the lift is $\sum_p\lambda_p F_p F_{p+w}$. In $\Delta$ the two cross sums cancel by moving the pivot by $w$, and the $2w+1$ full products sum to the desired full product. The answer cap $T$ goes to $2T+1$, entry count cap doubles, and query size cap stays the same.

Use $B=J^3$, $M=3J^2+10J+40$, $M_*=\lceil 6J/5\rceil+40$. Start with $T=0$. After each lift, while $T>B$, replace
$$
 T\gets T-\big\lceil J(T-M)/(4J+12)\big\rceil .
$$
At the very end use $T\gets T-\lceil(T-M_*)/16\rceil$ until $T\le M_*$. This description applies for $J\ge64$. Finitely many small lengths may use direct transmission. For a step $T\to T'$ apply [the joint pass](BALANCE.md) to every term with $r>T'$ and $h=r-T'$. For either parameter pair $(A,C)=(4+12/J,M)$ or $(16,M_*)$, $A(T-T')<T-C+A$, so $Ah<r-C+A$. Every entry count $D$ at stage $j$ is at most $4\cdot 2^j$. Indeed its upper-bound update through stage $j$ is
$$
 d_j=2d_{j-1}+3(2T_{j-1}+1-T_j),\quad d_0=1,\ T_0=0,
$$
so $d_j/2^j=1+3(1-2^{-j}-T_j/2^j)<4$. These bounds can first be computed from the numerical schedule alone. For the first test in (B5), $\log_{1+1/J} D\le(J+1)(J+2)$ so $M-A$ covers this plus $4J+8$. For (B6), $M_*-16$ covers $(6/5)\log D+18$. This proves every pass legitimate. The repeated application costs one extra position in the query cap per pass.

Let $\nu_j$ count passes at stage $j$ before the extra final steps, and $P_{\ge j}=\sum_{u=j}^J\nu_u$. Then
$$
 P_{\ge j}\le\gamma(J-j+1)+O(1),\qquad
 \#\text{ extra final steps}=O(\log J).
$$
To check this, follow $T-M$ from just before the first lift in the tail that triggers a pass. At this starting point $T>(B-1)/2$. Each intermediate pass ends at $T>(3/4)B$ (use $M>8$). Consequently before each later lift $T-M\ge B/4$ for large $J$, and at the end before the final steps $T-M>B/2$. Lifts multiply $T-M$ by at most $2+4(M+1)/B=2+O(1/J)$, and a pass multiplies it by at most $1-1/(4+12/J)=3/4+O(1/J)$. The initial excess is at most $B$. Taking logs gives the tail bound, since the cumulative error from replacing the resulting rate by $\gamma$ is $O(1)$ on at most $J$ stages. A tail with no passes needs no estimate. Beyond the intermediate steps the positive integer excess above $M_*$ contracts by $15/16$ until it is zero.

Use a public **superset** of the query-set dictionary. At each lift take all the copies of all the previous sets. At a pass allow the old set and every extension by one position. Let $K=k+\sum\nu_j+O(\log J)=O(k+J)$ bound the largest set. Counting up to rotation, a lift multiplies the number of classes by at most $K$ (the sorted gaps on the smaller cycle are cut at one of at most $K$ gaps), a pass at stage $j$ by at most $w_j+1$, as in R, Lemma 5.19. Restoring rotations costs a factor $w_J$ and the bit table for a set has length at most $2^K$. Thus
$$
\begin{aligned}
 \log U
 &\le \log w_J+K+J\log K+\sum_{j=1}^J \nu_j (j+\log(k+1))
             +O(J\log J)\\
 &\le \gamma J^2/2+O(k+J\log J),
\end{aligned}
$$
using $\sum_j j\nu_j=\sum_j P_{\ge j}$. The public answer dictionary can include all sets of size at most $M_*$. Its per-server cost
$$
 V=\sum_{j=0}^{M_*}\binom{w_J}{j}2^j
 \quad\text{has}\quad \log V\le M_*(1+\log w_J)+\log(M_*+1)\le (6/5)a^2+O(a).
$$

## 3. Two complete queries, every seed, and implementation time

Label the $N$ records by distinct $w_J$-bit strings $z$ and use no records at the unused strings. Each query set $u$ gets a table indexed by $u$-strings. Draw all table bits independently and uniformly for the left query. For target string $i$ the right query flips the entry indexed by $i|_u$ in **every** table, including extra dictionary tables. This is a permutation of all bit strings of length $U$. Both complete name laws are uniform and target-independent. There is no success conditioning.

For one record $z$ use $y_u$ equal to the addressed table bit at $z|_u$. The public design is $\sum_A\lambda^A f_A(y)$. Each server returns, at each $(A,\tau)$ of the answer dictionary,
$$
  \sum_{z:z|_A=\tau} f_A(y(z)) X_z .
$$
The decoder adds both replies on $(A,i|_A)$ over all $A$. For each $z$, let $\lambda_p=[z_p=i_p]$. Its two local vectors differ by $\delta(\lambda)$, and the selected coordinates evaluate exactly $\Delta F=\prod_p\lambda_p=[z=i]$. This proves zero error for every tape and every database.

**Cost of generation and evaluation.** No truth table over the full query space is needed. Use the basis enumeration and sparse solution of Section 1 above. At stage $j$, $m,l,h=O(\min(2^j,J^3)+1)$ because the unlowered cap is at most $2^j-1$ and at most $2B+1$, and $D=O(2^j)$. The tensor system has at most $(h+1)^l$ columns and $2^{O(l\log(h+2))}$ rows. For each input term, a pass costs $2^{O(J^6+2^j\log(a+2))}$ bit operations up to factors polynomial in $w_J$. The number of **output terms** per input term is only $2^{O(2^j\log(a+2))}$, by the basic solution size and the expansion bound. Repeated sets can be merged by sorting. A lift squares the child term count and multiplies by $w_j$. Unroll this recurrence in logarithms. Each pass in stage $j$ adds $O(2^j\log(a+2))$ to log count, subsequently multiplied by at most $2^{J-j}$. The lift overhead sums to $O(2^J\log(a+2))$, since $\sum_j(j+\log(k+1))/2^j=O(\log(a+2))$. There are $O(J)$ passes, hence the total log of the number of terms, and a bound for the log of the work to generate the design (adding the largest scratch log once), is
$$
 O\bigl(2^J J\log(a+2)+a^6\bigr)
     = O\bigl(n J\log(a+2)/k+a^6\bigr).
$$
The client can build the public dictionaries without generating the design, by enumerating each successive superset and sorting duplicates. Intermediate dictionary sizes obey the same rotation estimate. Its work is $2^{O(a^2)}$. The servers can generate the design and evaluate its terms for each of the $N$ actual records with at most polynomial overhead in $w_J$ and the dictionary sizes. In particular the first seed choice gives polynomial time, and the second gives $N^{1+o(1)}$ time even charging uniform generation. A deterministic Boolean circuit family of polynomial size and generation time follows as well. The algorithms need no expensive advice.

For an opaque database over an arbitrary characteristic-two field, use the same known-bit computation of each coefficient and accumulate native values. This keeps the four widths measured now in native symbols and all-tape correctness. It gives no all-characteristic lift of the characteristic-two cancellations.
