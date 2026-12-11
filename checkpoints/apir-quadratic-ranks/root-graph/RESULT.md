# Whole-matrix bounds on the one-step mod-4 root graph

For a fixed common empty-word component, the right query is a site
$(\alpha,B)$ and the left query is a site $(u,Y)$. The honest edges satisfy
$$
       Y=B+\alpha u^T,\qquad x=\alpha+u,
$$
over the binary mask space, where $x$ is the requested address. Each such edge occurs at an honest seed. Neither the native data alphabet nor the answer functions need to be binary. The bounds below allow arbitrary functions of every bit of the local query and of the entire native database, and an arbitrary decoder varying with the honest edge. They concern this query graph.

## A one-symbol obstruction at sixteen records

If $n\ge4$, both replies cannot have length at most one symbol of the native finite field. For a proof, take the following cycle. Each matrix is bit-packed by columns within rows, so the integers displayed for matrices use only the first row. Each number for a vector is its usual little-endian bit mask.
$$
 R(0,0), L(0,0), R(1,0), L(3,3), R(0,3),
 L(4,3), R(1,7), L(7,0), R(0,0).
$$
Direct substitution into the displayed edge equation gives its colors in order as $0,1,2,3,4,5,6,7$. In particular all eight vertices are distinct. For any $a,b,C$, the bijections
$$
\begin{split}
 R(\alpha,B)&\mapsto R(\alpha+a,B+\alpha b^T+C),\\
 L(u,Y)&\mapsto L(u+b,Y+a u^T+C+a b^T)
\end{split}
$$
transport edges and shift every color by $a+b$. This follows by expanding
$B+\alpha b^T+C+(\alpha+a)(u+b)^T$.
The choice $(a,b,C)=(0,8,0)$ gives a second cycle through $R(0,0)$ with disjoint palette $8,\ldots,15$. The choice $(8,0,0)$ gives that palette through $L(0,0)$. By taking $a=b$ and varying $C$, both palettes can therefore be placed through any prescribed vertex of either side, with their colors preserved.

The eight replies on any one rainbow cycle determine the eight independent database records indexed by its colors, since a decoder for each specific edge reconstructs its record. If the field has size $q$ and each reply occupies at most one fixed symbol, the joint response takes at most $q^8$ values. Distinct eight-record patterns have disjoint nonempty sets of joint responses; there are $q^8$ patterns. Consequently the joint response, and each component, is a function solely of those eight records. At a vertex shared by two cycles of disjoint palettes the local answer must be constant, by independence of database coordinates. This holds at every vertex, which contradicts recovery. The argument applies to every finite native field, nonlinear encoders and nonlinear decoding. Consequently an attainable common padded width of two at $n=5$ is optimal for this graph.

## Growing lower bound without linearity

Put $n=t+k$. Put the right $\alpha$ in a prefix of $t$ dimensions and the left $u$ in the disjoint suffix of $k$ dimensions. Split the latter into $2^t$ coordinate subspaces $U_b$, indexed by the prefix vectors $b$, of balanced dimensions $d_b$ (zero dimensions are allowed). Write $u=\sum_b u_b$, $u_b\in U_b$. For each of the $2^k$ values of $u$, include just the left query with
$$
 Y(u)=\sum_b b u_b^T .
$$
All $2^n$ targets $x=\alpha+u$ appear among the honest edges with right sites
$$
 B(\alpha,u)=\sum_b(b+\alpha)u_b^T .
$$
The right site for fixed $\alpha$ does not depend on $u_\alpha$; different values of any other constituent change disjoint columns with a nonzero multiplier. Thus there are exactly $2^{k-d_\alpha}$ such right sites. If each left and right site returns $w_L,w_R$ native symbols respectively, their joint data determine the entire database. Counting native-field symbols gives
$$
 2^t\le w_L+w_R\sum_\alpha 2^{-d_\alpha}.
$$
For $t+t2^t\le n$, all $d_\alpha\ge t$, and $w_L+w_R\ge2^t$. The maximal such $t$ gives $2^t=\Omega(n/\log n)$, since $n<(t+1)(1+2^{t+1})$ and $t=O(\log n)$. This holds for arbitrary local encoders. It does not reach the scale of the all-characteristic recursive communication upper bounds. It applies to one execution of this particular root graph, not arbitrary PIR queries or compositions whose query includes different correlated side information.

### Optimality of the linear choice of left sites in this cover

Fix the same prefix and suffix. Among all assignments with one left site per $u$ and a matrix $Y(u)$ linear in $u$, the balanced block construction minimizes the number of right sites needed to cover these very edges. For each prefix $\alpha$, write $K_\alpha=\ker(Y(u)+\alpha u^T)$ and $e_\alpha=\dim K_\alpha$. At fixed $\alpha$ the right site count is exactly $2^{k-e_\alpha}$. Project the first $t$ rows of $Y(u)$ onto its suffix columns, and interpret the individual rows as endomorphisms $P_1,\ldots,P_t$ of the suffix space. On $K_\alpha$, operator $P_i$ acts as the scalar $\alpha_i$. If $\sum_\alpha v_\alpha=0$ with $v_\alpha\in K_\alpha$, apply to this equality the ordered product choosing $P_i$ for the ones and $I+P_i$ for the zeros of a prescribed pattern $\gamma$. Each individual summand is a simultaneous eigenvector throughout, without assuming global commutativity. The result is $v_\gamma=0$. Hence the kernel spaces form a direct sum and $\sum_\alpha e_\alpha\le k$. Balancing the dimensions minimizes $\sum_\alpha 2^{k-e_\alpha}$; the displayed block construction attains equality.

The accompanying exact enumeration also permits arbitrary nonlinear $Y$ with $Y(0)=0$ for $k=2$, $t=1,2,3$, and the minimum number of right sites in each instance equals the linear optimum. These small checks do not establish optimality among growing nonlinear covers.

Run `python3 check.py` and compare to `exact.log`.

## Full-answer counting via signed matrices

A standard random-sign trace argument gives a stronger restriction for fixed native field size. It works on any graph in which each target's honest edges include a perfect matching between two query sets of size $Q$. For the full root these are the target matchings themselves and $Q=2^{n+n^2}$. Suppose each fixed-length left and right reply respectively has alphabet sizes $s_L,s_R$; any deterministic function and any seed-dependent (hence edge-specific on the chosen matching) decoder are allowed. Set $d=Q(s_L+s_R)$ and $m=\lceil\ln d\rceil$. Then
$$
  N\ \le\ 2 e m\,s_Ls_R.
$$

Restrict database entries to two native field values, denoted $0,1$. Embed each database $D$ as a unit vector $v_D$ with coordinates indexed by side, query, and possible reply. For each of the $2Q$ side-query pairs, put $1/\sqrt{2Q}$ in the coordinate of its actual reply and zero in its other coordinates. For each target $x$, construct a symmetric operator $A_x$ with two off-diagonal blocks, transposes of each other. In the left-right block fill just the matched query pairs. At each matched pair put the $s_L$ by $s_R$ sign matrix of its decoder, using $+1$ for bit zero and $-1$ for bit one; assign arbitrary signs on reply pairs never occurring on a binary database. After permuting the query groups, the left-right block is block diagonal. Each smaller sign matrix has Frobenius norm $\sqrt{s_Ls_R}$, so $\|A_x\|\le\sqrt{s_Ls_R}$. Correctness gives
$$
 \langle v_D,A_xv_D\rangle=(-1)^{D_x}.
$$
For every choice of signs $\epsilon_x$, take the database with $(-1)^{D_x}=\epsilon_x$. Hence $\|\sum_x\epsilon_x A_x\|\ge N$.

For independent fair signs the expectation of the trace of the $2m$-th power retains only index words in which every index occurs an even number of times. There are at most $(2m-1)!!N^m\le (2mN)^m$ such words, by pairing the slots of each repeated index and then assigning one value to each chosen pair. The absolute trace of any matrix product in this expansion is at most $d(s_Ls_R)^m$. The random sum is real symmetric, so its even trace dominates its operator norm to that power. Combining the two bounds gives
$$
   N^{2m}\le d(2mN s_Ls_R)^m .
$$
Since $d^{1/m}\le e$, the claimed inequality follows. No independence hypotheses on any database-dependent answers are needed.

For fixed native field size $q$, take $s_i=q^{w_i}$. Either $(w_L+w_R)\log_2 q\ge n$ already, or $\ln d=O(n^2)$ and
$$
  (w_L+w_R)\log_2 q \ \ge\ n-2\log_2 n-O(1).
$$
For example, if $n\ge2$ and $(w_L+w_R)\log_2 q<n$, then $d\le 2^{n^2+2n+1}$ and $m\le 3n^2$. Hence the last additive constant can be taken to be $\log_2(6e)$, independent of $q$. This improves the preceding nonlinear cover bound asymptotically in every fixed native field. The counting cover instead gives a $q$-independent field-element bound including when $q$ grows without restriction. Both lower bounds are much smaller than the archived all-field upper bound. The one-symbol obstruction at $n=5$ is exact even for growing fields.

For the classical query/answer-length tradeoff in two-server PIR, see Stephanie Wehner and Ronald de Wolf, [Improved Lower Bounds for Locally Decodable Codes and Private Information Retrieval](https://arxiv.org/abs/quant-ph/0403140). Using every bit of an equally padded reply gives the same asymptotic tradeoff as the fixed-field trace argument above.
