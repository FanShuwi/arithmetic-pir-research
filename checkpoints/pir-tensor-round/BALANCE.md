# The joint two-group expansion and a sweep of slope one

All algebra in the interpolation is over $\mathbb F_2$. We use the difference step and the quotient recursion of [Ragavan v2, Section 6](https://hexagonmath.org/pdf/2612.01006v2#page=63). The main improvement is to interpolate **all slots of both groups at once**, and reserve one active slot until the direction is removed.

## 1. The two-group identity

In a binary vector space $V$ of dimension $m$, test by functions $g(x;\rho_1,\ldots,\rho_D)$ of Boolean degree $\le h$ in the point $x$ and linear in each form $\rho_i\in V^*$. Each slot currently holds one dual basis element. A one-group difference is the sum of two evaluations at $x,x+w$, in which $w$ is a primal basis vector. Its active group consists of the $u$ slots holding the dual $\alpha$ paired with $w$. Take a different dual basis vector $\beta$, with primal vector $v$, and write $b$ for its number of slots (possibly zero).

If $u\ge2$, put $n=u+b$ and $s=\lfloor(n+1)/3\rfloor$. We can expand the difference as a sum of one-group differences in new bases with all other groups unchanged. In every summand the old two groups have been replaced by an active group of size $a$ and a stopped group of size $n-a$, with
$$
       1\le a\le n-s,\qquad
       a-1\le \tfrac23(u-1+b). \tag{B1}
$$
The bound on the **active** group is sufficient. The stopped group need not have the same bound.

For the proof, on the $n$ positions write $E_B$ for the ordered tensor holding $\beta$ on the set $B$ and $\alpha$ elsewhere. For $S\subseteq[n]$ put
$$
        T_S=\sum_{B\subseteq S}E_B.
$$
Thus $T_S$ holds $\alpha+\beta$ on $S$ and $\alpha$ elsewhere. In the coordinates indexed by $|B|<s$, the tensors $T_S$ with $s\le |S|\le n-s$ span the whole space. To see this, a row relation is a multilinear polynomial of degree $<s$ zero on these layers. Fix any $s$ variables to one. On the remaining variables all inputs of weight at most $s-1$ now give zero, since $2s-1\le n-s$. The restricted polynomial is zero by triangularity on the Boolean cube. Thus the original polynomial vanishes on every input of weight at least $s$. Passing to complement variables gives zero on the bottom $s$ layers as well, forcing the polynomial to be zero.

Apply this span to the original $E_B$ with $|B|=b$. It equals a sum of balanced $T_S$ and a residue made from $E_{B'}$ with $|B'|\ge s$. None of the terms in the expansion has a coefficient in $E_{[n]}$ since $u\ge2$ and $s>0$. Thus every residue term has between one and $n-s$ active slots in the old basis. For each $T_S$ use the path $x,x+v,x+w$ with basis forms $\alpha,\alpha+\beta$. The two active sizes are $|S|$ and $n-|S|$, both between one and $n-s$. This proves the expansion by multilinearity. Finally $s\ge(n-1)/3$ gives (B1). The extra $1$ in $n=3k+1$ is exactly where charging the active slot as ordinary mass would lose the estimate.

## 2. The sweep

At depth $t$, choose an ordered dual basis with nonincreasing occupancies $n_i$ indexed from $i=0$. Ties and empty places can be ordered arbitrarily. To write a difference between two points, expand along a path using the primal basis. Each path step starts a one-group difference at some position $i_0$. An empty active direction is removed without marking a slot. An active size one is removed with a mark. Otherwise, use (B1), placing the stopped group in the current position and the new active group in the next position. Continue forward on each path. The donors are exactly the subsequent old groups in order, including blank ones. Once the original groups are exhausted the active size strictly decreases to one. Calculations with infinitely many blank positions below only bound the temporary space needed in the actual finite basis.

In the suffix starting at $i_0$, let $a_0=n_{i_0}>0$, $b_j=n_{i_0+j}$ for $j\ge1$, and $a_j$ the active size after $j$ moves, ending at $a_l=1$. Set $d_j=a_j-1$. Then
$$
 d_l=0,\quad 0\le d_j\le \tfrac23(d_{j-1}+b_j),\quad
 c_j=d_{j-1}+b_j-d_j
$$
where $c_j$ is the stopped size. In the quotient obtained by removing the active direction, the new suffix is $c_1,\ldots,c_l,b_{l+1},\ldots$. The omitted slot is now marked.

First use exponential weights $q^i$ with $1<q<3/2$, and write
$$
 T=d_0+\sum_{j\ge1}q^j b_j,\qquad S=\sum_{j=0}^l q^j d_j .
$$
The old relative weight was $T+1$. The new relative weight $P'$ satisfies
$$
\begin{aligned}
 P'&=q^{-1}T+(1-q^{-1})S,\\
 S&\le d_0+\tfrac{2q}3 S+\tfrac23(T-d_0),\\
 P'&\le\frac{T+(q-1)d_0}{q(3-2q)} . \tag{B2}
\end{aligned}
$$
The first equality follows by substituting the $c_j$ and telescoping. All three formulas hold starting at any intermediate active place on the path.

## 3. A flat initial interval removes the large starting group

Let $J\ge64$ be the number of lifts, $x=1/J$, $q=1+x$. Give the ordered groups weights $w_i=q^{\max(0,i-J)}$, and put $P=\sum_i w_i n_i$. We may always sort before each descent, since nonincreasing occupancy minimizes this sum. No reordering in the middle of a sweep is used.

If an active direction is initially empty, deleting it cannot increase $P$. If a sweep stops before index $J$, all changed groups are in the flat interval and the subsequent ones only move earlier. Otherwise put $k=\max(J,i_0)$. In case $k>i_0$, follow the sweep until it reaches index $k$. Up to that point the total weight is unchanged, since all moves have been in the flat interval. At place $k$ the active excess $d$ satisfies
$$
                         w_k d\le 7P/J . \tag{B3}
$$
If $i_0\ge J$, the previous $J$ groups each had occupancy at least $n_{i_0}$ and weight at least $w_{i_0}/q^J>w_{i_0}/3$. Otherwise unroll the recurrence for $d_j$ until index $J$. Contributions from old indices $i<J/2$ cost at most $(2/3)^{J/2}P\le P/J$. Each old index $i\ge J/2$ has $n_i\le2P/J$ by the original sorting. Their coefficients are bounded by $(2/3)^{J-i}$ and sum to at most three. This gives (B3) even if the incoming group is already a singleton.

From $k$ onward the weights are geometric. Apply (B2), multiply by $w_k$, and add the unchanged prefix. We have $q(3-2q)\le1$, so the total weight in the quotient, after sorting, is at most
$$
 G P,\qquad G=\frac{1+7x^2}{q(3-2q)},\qquad
             \log_qG\le 1+12/J . \tag{B4}
$$
Indeed $q^2(3-2q)=1-3x^2-2x^3$, so $G/q\le 1+11x^2$ for $0\le x\le1/64$. Now use $\ln q\ge x/q$.

Initially $P=D$. At depth $t$ all occupied indices are at most $J+\log_q D+t\log_qG$. Temporary indices during the sweep are also controlled. Beyond $k$, $S\le4T$ by (B2). Whenever one needs the next donor the present excess is at least one, hence the current absolute weight is at most $w_k S\le4P$. Thus every donor index is at most
$$
       J+1+\log_q(4D)+t\log_qG .
$$
For an initially empty position that might lie farther out, the operation needs no donor.

## 4. From quotient evaluations to an actual pass

Start with $D$ copies of $\varphi(t)=t_0$ on $V=\mathbb F_2^{r+1}$ and evaluate at $e=(1,\mathbf1)$. At positive remaining point degree, write the evaluation as the one at zero plus a difference. Expand the latter as in Sections 1–2 until the active size is one or zero. Remove its direction $w$ and mark its unique slot if present. The remaining forms belong to $(V/\langle w\rangle)^*$. With the marked form fixed, the sum of the two tests at $t,t+w$ is well defined on the quotient and has point degree one less, since it extracts the coefficient of the bit along $w$. Recurse. A quotient evaluation lifts to the pair of original evaluations, with the fixed marked slot reinstated in both. At remaining degree zero evaluate at zero. Thus the lifted list at every leaf has at most $h$ marks. All its other forms vanish on the lifted point and have rank at most
$$
          1+J+\log_qD+h(1+12/J).
$$
Indeed the leaf has depth at most $h$, unmarked forms at its base evaluate at zero, and pullback through the quotients is injective.

Test the evaluation identity on $t_0 f(t_1,\ldots,t_r)\prod_i\sigma_i(Y_i)$ with $\deg f<h$ as in [UPPER, equation (1)](UPPER.md), using the **whole** answer set. Discard point evaluations with first coordinate zero. The resulting list has the needed moments. By the affine construction in [UPPER, Section 1](UPPER.md) a rank bound $R$ for unmarked forms needs only $R+3h-2$ answer positions. Since $\log_q4\le2(J+1)$ and the ambient dimension at depth $t$ is $r+1-t$, all the temporary donors and the final chart fit under the sufficient condition
$$
    r\ge (4+12/J)h+\log_{1+1/J} D+4J+8 . \tag{B5}
$$
This gives the three pass conclusions of [UPPER](UPPER.md). For effective construction the enumeration of [UPPER, Section 1](UPPER.md) uses the integer rank cutoff $r-3h+2$.

## 5. The final passes

Only the terminal schedule needs a stronger coefficient of $\log D$. For these passes use an alternate move with dyadic splits, in the terminology of Section 1. Write $M$ for the power of two with $M/2<u\le M$. Take $d=M/2$ if $u\ge3M/4$, otherwise $d=M/4$. These are positive integer powers of two on their respective ranges. Put
$$
 F(u)=\min(M/2,u-M/4)=\max(d,u-d).
$$
The move gives active size at least one and at most $F(u)+b$.

Indeed, vary the active slots between $\alpha$ and $\alpha+\beta$ according to bits $z_j$. Each evaluation, and therefore each difference, is multilinear in $z$, its coefficient on a set $S$ of bits being the expression with $\beta$ in precisely those active places and $\alpha$ in the rest. Use the parity list on $2d-1$ bits containing all vectors of weight $d$. A monomial of degree $j<d$ has sum $\binom{2d-1-j}{d-j}$ modulo two, one only at $j=0$ by binary digits. Monomials of degree $>d$ vanish. Restrict to the first $u$ bits if $u<2d-1$, or append zeros if $u>2d-1$. This preserves the preceding low-degree and high-degree evaluations. Thus the evaluation at zero is the sum on this list plus possibly some degree-$d$ coefficient expressions.

* In a coefficient expression keep direction $w$ active. Its new occupancy is $u-d$.
* In a list term the counts of $\alpha,\alpha+\beta$ in the original active places are both positive and at most $F(u)$. Expand each **old donor slot** by $\beta=\alpha+(\alpha+\beta)$ and split the path into directions $v,w+v$ as in Section 1. This proves the bound even if all old donor slots end up active.

Extend $F$ to real $u>0$ with the same dyadic formula and put $F(0)=0$. The function is continuous, nondecreasing and 1-Lipschitz. We have $F^k(u)\le 2^{1-k}u$ by successive dyadic ceilings.

Take ordinary geometric weights $q^i$ with $q=9/5$. Use the actual active sizes $a_j$ and $T=a_0+\sum_{j\ge1}q^j b_j$. The eight-step contraction and Lipschitz bound imply
$$
 a_j\le a_{j-8}/128+\sum_{i=j-7}^j b_i \quad(j\ge8).
$$
Writing $S=\sum_{j=0}^l q^j a_j$, this gives
$$
          S\le\frac{2\sum_{i=0}^7 q^i}{1-q^8/128}\ T < 2048\,T .
$$
Indeed the initial eight terms cost at most $(\sum_{i=0}^7q^i)T$, then sum the eight-step bound and absorb the term with factor $q^8/128<1$. The new relative weight is $q^{-1}T+(1-q^{-1})S-q^l a_l$ by telescoping. Thus each quotient increases the weight by at most $2048$. The initial weight is $D$. Before a donor is used the current size is at least two, so its absolute weight is at most $2048$ times the current total at the start of this depth, as in Section 3. The temporary and final rank tests now follow from $\log_q 2048<13$ and $\log_q D\le(6/5)\log_2 D$ (since $q^6>2^5$), under
$$
                 r\ge16h+(6/5)\log_2 D+18. \tag{B6}
$$
In fact any fixed coefficient strictly above one on $\log_2 D$ can be used with a sufficiently large absolute coefficient on $h$. Take $q<2$ suitably close to two and a fixed length $k$ with $2(q/2)^k<1$ in place of eight. This changes only the constants in the number of terminal passes.
