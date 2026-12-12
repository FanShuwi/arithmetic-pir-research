# Lowering while keeping a whole fiber

Logs are base two unless a base is shown. This proof uses the two-group sweep of [BALANCE, Sections 1–3 and 5](../pir-tensor-round/BALANCE.md) at `b057e6b`. The relevant estimates and the extra property of the marks are derived below to make the dependence explicit. We replace the *pointwise* chart correction of that checkpoint by a different interpolation. The public antecedents for shifts, the odd-cycle lift and quotient differences are [Ragavan v2, Sections 4–6](https://hexagonmath.org/pdf/2612.01006v2). We use the sweep independently of the earlier numerical PIR bound, its terminal cap and its one-term barrier.

## 1. Statement

Use the Boolean ring of functions of $\lambda\in\mathbb F_2^w$ and separate table bits $y_u$ for $u\subseteq[w]$. Put
$$
 \delta(\lambda)_u=\lambda^u,\qquad
 \Delta F=F(\lambda,y+\delta(\lambda))+F(\lambda,y).
$$
For a term $\tau=\lambda^A\prod_{i=1}^D y_{u_i}$ let $r=|A|$, $D>0$. Given $J\ge64$, $h\ge1$, it suffices that
$$
 r\ge (10/3+12/J)h+\log_{1+1/J}D+4J+20.                     \tag{P}
$$
Then there is $G$ with $\Delta G=\Delta\tau$ using only answer subsets of $A$ of size $\le r-h$, only table keys $u_i$ and $u_i\cup\{p\}$ with $p\in A$, and at most $D+3h$ table factors per term. The keys can overlap arbitrarily. We first work with independent rows of formal input bits, and substitute actual table entries only at the end.

Two terminal variants use exactly the same correction. For an integer $s\ge8$ it suffices that
$$
 r\ge (4s+5)h+(1+4/s)\log D+4s+20.                            \tag{T}
$$
For $h=1$ it suffices that $r\ge\lceil\log D\rceil+6$. These variants are used only in the final cleanup.

## 2. Why entire subspaces appear

Write $m=r+1$, take $V=\mathbb F_2^m$ with first coordinate numbered zero, let $\varphi$ read coordinate zero and $e=\mathbf1$. Test evaluation at $(e;\varphi,\ldots,\varphi)$ by all functions of point $t$ of degree at most $h$ and of $D$ forms separately linear in each form. We can write this evaluation as a sum, over a list of triples $(P,\sigma,J')$, of
$$
                  \sum_{t\in P} f(t;\sigma_1,\ldots,\sigma_D).           \tag{F}
$$
Here $P\le V$ is a linear subspace of dimension $\ell\le h$. There are $d=|J'|\le\ell$ marked slots. The unmarked forms vanish on $P$ and have joint rank $R$. The marked forms restricted to $P$ are independent. The bounds needed are
$$
\begin{array}{ll}
{\rm(P)} & R\le 1+J+\log_{1+1/J}D+(1+12/J)\ell,\\
{\rm(T)} & R\le 1+(1+4/s)\log D+4s\ell,\\
 h=1\text{ special case} & R\le 2+\lceil\log D\rceil.
\end{array}                                                            \tag{R}
$$

For clarity we give the construction. Initially all slots are copies of a member of one dual basis. Express a point evaluation as the evaluation at zero plus a difference, and split the difference along a path of primal basis vectors. The difference along $w$ has an active group, the slots holding the dual vector paired to $w$. By the expansions of Section 4 below it is a sum of differences, in possibly changed bases, each with at most one active slot. For each such term remove $w$, marking that slot if present. The unmarked slots belong to the dual of $V/\langle w\rangle$. The sum of the two tests at $t,t+w$ is well-defined on that quotient and has point degree one less, by extracting the coefficient of the direction bit. Recurse there. At degree zero simply use evaluation at zero.

A leaf evaluation at zero, pulled back successively, gives **every point of the preimage subspace once**, with the *same* list of forms. In particular this is a list of (F), not just of unrelated point evaluations. At depth $\ell$ the removed directions, lifted arbitrarily to the original space, form a basis of $P$. The form marked at a particular step takes value one on its direction and zero on every earlier removed direction. Hence the marked minor is triangular with diagonal one. This property is essential. The unmarked forms are pulled back from the last quotient. See Section 4 for the bounds that guarantee enough directions throughout.

## 3. Invariant corrections on entire subspaces

Let $Y_i$ be $m$-bit rows. We require invariance under independently adding $t$ to any row. Fix a leaf (F), abbreviate $B_i=\sigma_i(Y_i)$ and let $U\le V$ be the common kernel of the unmarked forms. It contains $P$ and has dimension $m-R$. Put
$$
 q=h-\ell,\qquad b=\lceil4d/3\rceil+3q .
$$
The space required is $R+\ell+b$. Since $d\le\ell$ it is at most
$$
                    R+3h-2\ell/3+1 .
$$
By (R), the three respective cutoffs suffice. In the middle range this is where the slope becomes $10/3$. Choose $\Theta$ between $P$ and $U$ of dimension $\ell+b$ and forms $L_1,\ldots,L_b$ cutting out $P$ inside $\Theta$. Extend the forms to $V$. On $\Theta$ the point coordinates given by the marked forms and the $L_j$ are independent, since the marked minor is invertible on its selected directions of $P$.

Apply [PACKETS, Section 5](PACKETS.md) with $v_i=\sigma_i(t)$ for the marked indices, $\mu_j=L_j(t)$, and corresponding row inputs obtained by applying **that same list of forms** to $Y_i$. The distinguished diagonal entry at a marked index is $B_i$. A row shift by $t$ is exactly the required point shift in that row. Multiply the resulting invariant by $[t\in\Theta]\prod_{i\notin J'}B_i$. This is invariant everywhere, since the unmarked factors are invariant on $\Theta$ and the multiplier is zero off $\Theta$. For no marks one can use $[t\in P]\prod_i B_i$ exactly. For each leaf the resulting $I$ satisfies
$$
 I=[t\in P]\prod_i B_i+\text{terms of point degree at most }
                 (m-\ell-b)+(b-q-1)=m-h-1 .
$$
The indicator of $\Theta$ uses $m-\ell-b$ linear equations. The correction uses at most $(D-d)+(b+d)=D+b\le D+3h$ row factors.

Now add all $I$ to $[t=e]\prod_i\varphi(Y_i)$. Its terms above point degree $m-h-1$ vanish. Indeed by (F) the leading indicators sum to a function whose pairing with every test of degree at most $h$ is zero. The coefficient on a set $C$ of size at least $m-h$ is the sum of the values supported inside $C$, obtained using the test $\prod_{p\notin C}(1+t_p)$. This argument works for every row assignment, hence for the Boolean polynomial.

Finally set $t=(1,\lambda_A)$ and $Y_i=(y_{u_i},(y_{u_i\cup\{p\}})_{p\in A})$. Under the honest shift each row changes by $\lambda^{u_i}t$, even for repeated keys or $p\in u_i$. The added invariants do not change and the initial indicator term is exactly $\tau$. The surviving point degree is at most $r-h$. This proves all pass assertions. Coefficients must be added before discarding high-degree terms.

## 4. Rechecking the sweep and the terminal thresholds

**Joint two-group move.** Suppose $u\ge2$ active slots hold $\alpha$ and $b'$ slots hold a donor $\beta$. Let $n'=u+b'$, $s'=\lfloor(n'+1)/3\rfloor$. Index the ordered tensors using $\beta$ on $B$ and $\alpha$ elsewhere by $E_B$, and put $T_S=\sum_{B\subseteq S}E_B$. These are the tensors using $\alpha+\beta$ on $S$ and $\alpha$ elsewhere. The restrictions of $T_S$, $s'\le |S|\le n'-s'$, to coordinates $|B|<s'$ span. A row relation would give a degree $<s'$ polynomial vanishing on those layers. Fixing $s'$ ones makes it vanish on the bottom $s'$ layers of the remaining cube, hence everywhere. It then vanishes on all points of weight at least $s'$, and using complement coordinates proves the claim.

Write the original tensor as a sum of those $T_S$ and a residue of $E_B$ with $|B|\ge s'$. The all-$\beta$ word never occurs. In residue terms the new active size is between one and $n'-s'$. For each $T_S$ split the path along the two primal vectors dual to $\alpha,\alpha+\beta$; their sum is the original direction. Both active sizes are in the same range. In particular each new active size $a'$ satisfies
$$
                    a'-1\le\tfrac23(u-1+b').
$$

**Potential.** Sort occupancies in decreasing order at the start of each quotient, starting the indices at zero. Move the active group through subsequent donors, including empty ones, moving the new active group to the next place each time. Stop at a singleton. Remove that direction and slot. If the original active direction is empty, remove it directly. For a moving suffix write $d_j$ for active size minus one after $j$ moves, and $b_j$ for the old occupancy of donor $j$. Thus $d_l=0$ at the end, $d_j\le(2/3)(d_{j-1}+b_j)$, and $d_{j-1}+b_j-d_j$ is stopped at move $j$. For geometric weights $z^i$, $1<z<3/2$, use
$$
 T=d_0+\sum_{j\ge1}z^j b_j,\qquad S=\sum_{j=0}^l z^j d_j .
$$
The new suffix weight after removal is
$$
 z^{-1}T+(1-z^{-1})S\le\frac{T+(z-1)d_0}{z(3-2z)}
$$
by substituting the stopped counts in the order $d_0+b_1-d_1,\ldots,d_{l-1}+b_l-d_l,b_{l+1},\ldots$ and using $(3-2z)S\le d_0+2T$.

Set $z=1+1/J$ and flatten the first weights to $z^{\max(0,i-J)}$. If the starting index is less than $J$, first run to index $J$ or stop earlier. In the flat region the total weight $P_0$ does not increase. Write $P_0$ for the total weight just before this sweep. At $k=\max(J,\text{starting index})$ the weighted active excess is $\le7P_0/J$. For a start at or beyond $J$ this follows from the preceding $J$ sorted occupancies and $z^J<3$. For an earlier start unroll the recurrence at $J$. The contribution from original indices below $J/2$ is at most $(2/3)^{J/2}P_0\le P_0/J$. Each later occupancy is at most $2P_0/J$, and its multipliers sum over indices to at most three. Applying the geometric estimate there gives growth per quotient at most
$$
 G=\frac{1+7/J^2}{z(3-2z)}\le z^{1+12/J}.
$$
Indeed $G/z\le1+11/J^2$ and $\ln z\ge1/(J+1)$ for $J\ge64$. During that suffix $S\le4T$, so every requested donor index is at most $J+1+\log_z(4D)+t(1+12/J)$ at depth $t<h$. Since $\log_z 4\le 2(J+1)$, this fits in dimension $m-t$ under (P). Sorting cannot increase the weight, which starts at $D$. The last occupied index proves the first line of (R).

**Terminal move.** For $M$ the power of two with $M/2<u\le M$, put $F(u)=\min(M/2,u-M/4)$. A move giving active size $\le F(u)+b'$ is available. Choose $d'=M/2$ if $u\ge3M/4$, else $d'=M/4$. Vary the $u$ active slots between $\alpha$ and $\alpha+\beta$ according to a binary word. Use all words of length $2d'-1$ and weight $d'$, truncating or padding with zeros to length $u$. Their parity sum on a monomial of degree $j<d'$ supported in the original positions is $\binom{2d'-1-j}{d'-j}\bmod2$, one for the constant and zero otherwise by binary digits. Padded positive-degree tests involving a padded coordinate give zero. Degrees above $d'$ also vanish. Thus the original term is the sum over this list plus some degree-$d'$ coefficient terms. The latter change exactly $d'$ active slots to $\beta$. In each list term both active labels occur, with each count at most $\max(d',u-d')=F(u)$, since truncation leaves at least $u-d'+1$ ones when shortening. Split donor slots by $\beta=\alpha+(\alpha+\beta)$, then split the path as above.

Extend $F$ continuously to positive reals by the dyadic formula and put $F(0)=0$. It is nondecreasing, 1-Lipschitz and $F^j(u)\le2^{1-j}u$ by dyadic ceilings. For (T), use actual active sizes $a_j$, $z=2(1-1/s)$, $k=2s$, $T=a_0+\sum z^j b_j$, and $S=\sum_{j=0}^l z^j a_j$. We have
$$
 a_j\le 2^{1-k}a_{j-k}+\sum_{i=j-k+1}^{j}b_i\quad(j\ge k),
 \qquad a_j\le a_0+\sum_{i=1}^j b_i\quad(j<k).
$$
Summing gives $(1-2(z/2)^k)S\le2\sum_{j=0}^{k-1}z^j T$, so $S<2^{k+3}T$. The stopped-count formula bounds new weight by the same factor times $T$. Just before a donor is used the active size is at least two, so that donor's weight is at most the same bound too. Now $\log_z(2^{k+3})\le4s$ and $1/\log_2 z\le1+4/s$. This yields (R) and all temporary directions fit under (T).

For a **single** quotient, there is initially just one occupied direction. All donors can be empty. The dyadic rule reaches a singleton after at most $\lceil\log D\rceil+1$ moves. This proves the special bound, including its temporary direction count. It bypasses the large constant on $h$ in (T).

## 5. Effective construction

The binary interpolation (F) can be solved directly rather than retaining all recursion paths. Use the $\sum_{j\le h}\binom mj m^D\le2^m m^D$ tests consisting of point monomials and basis inputs to each form. Enumerate subspaces $P$, their marked indices, and bases for the allowed unmarked spans inside $P^\perp$. For unmarked slots take basis choices. For marked slots first choose a tuple of independent restrictions on $P$, then in each slot choose one fixed lift or that lift plus one basis vector of $P^\perp$. Those choices **span every lift with that restriction** over $\mathbb F_2$ and each keeps the restriction. Separate multilinearity proves that the enumeration suffices. Its size is $2^{O(m^2+D)}m^{O(D)}$. Use the integer bound $1+J+\lceil\log_{1+1/J}D\rceil+\lceil(1+12/J)\ell\rceil$ for unmarked rank in (P), and round the corresponding bound up in (T). The displayed slack suffices, or test $R+\ell+b\le m$ directly.

Keep a basic solution of size at most the number of tests. Per leaf the row degree is $D+O(h)$, all coordinate substitutions are linear and indicators are products of at most $m$ affine forms. Expansion therefore leaves at most $2^{O((D+m)\log(m+2))}$ terms per input term including the basic solution size. Search and elimination take $2^{O(m^2+(D+m)\log(m+2))}$ binary operations, apart from polynomial work on key names. The $m^2$ term is scratch time only. In particular, no assumed oracle for recognition of a good fiber enters the protocol.
