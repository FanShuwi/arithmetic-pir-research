# Removing an entire terminal bank in the full model

Write $n=\lceil\log_2N\rceil$, $a=\lceil\log_2(n+2)\rceil$. The reference lengths are the explicit physical lengths in [the quadratic-upload compiler, §5](../../../quadratic-upload/arithmetic-pir-quadratic-upload.md). This comparison fixes its parameter sequence, including the terminal probe parameter $k=\Theta(a\log a)$ and its admissible constant. It is not a bound on the optimal leading constant or a change in the order of $\log C$.

## A field switch with sublinear overhead on the logarithmic scale

The reference takes two independent branches indexed by $\ell=2,3$, with $f_\ell=\ell-1$. The physical lengths are $(U+1,U+1,W_0,W_0)$ where eventually
$$ W_0=T_2+2T_3-1,\qquad T_\ell=\sum_{0\le j<8 f_\ell k}\binom nj(\ell-1)^j . $$
For small sizes truncate sums at $j=n$. The separate branch correctness, before adding their Bézout combination, is an integer unit-column equation scaled by a public pure power $Q_\ell$ of $\ell$. The binary branch's integer scale $Q_2$ can be built from the archived scaling circuit. The first binary logical answer has length $A_2$, the second exactly $T_2$. Define
$$ U_2=n+w\textstyle\sum_j p_{2j},\quad A_2=\textstyle\sum_j(2p_{2j}+1). $$
The Boolean translations in all its queries form a permutation of the full fair tape for the first site; the second sees the raw tape. Hence this single branch alone is perfectly private without help from the other branch.

Compute $c=[2=0]$ with a native zero gate. If $c=0$, use the binary branch only, multiplying the scaled native output by $1/Q_2$. To implement the whole circuit without dividing by zero on inactive branches use the wire $Q_2+[Q_2=0]$ as the denominator. If $c=1$, use the native binary instance of [the growing-window compiler](../../apir-real-moments-round/window/RESULT.md), with its public parameter ceiling $P=2$. This citation matters for poly($N$) uniformity. The fixed-characteristic compiled tables have construction cost poly($N$); an arbitrary small-communication binary design need not come with this uniform generation bound. Let $U_c$ be the binary table length $T_p$ for $p=2$ in that construction and let $V_c=\sum_{A\in\mathcal A_2}2^{|A|}$. Its two mask vectors are a uniform fair-bit table and its coordinatewise translate by the target indicator. Its coefficient equation in $\mathbb F_2$ holds on each honest table and each unit database. On any characteristic-two extension, the same physical rows, using the embedded constants zero and one, give the very same unit equation. No coordinates in an extension-field basis are requested. Both $\log U_c,\log V_c$ are $O(a^2)$.

One fixed circuit family can compute both branches and multiplex on $c$. Use enough independent fair tape for both private samplers; transmitting only the selected, zero-padded branch is sufficient. The characteristic switch is constant over every fixed native field, hence leaks no target. With a role bit for the odd-field branch, a valid explicit choice of the four lengths is
$$
 1+\max(U_2,U_c),\quad 1+\max(U_2,U_c),\quad
 \max(A_2,T_2,V_c),\quad\max(A_2,T_2,V_c).
$$
Both original compilers and their multiplexing admit deterministic poly($N$) circuit generation. All honest seeds, including padding and unused bits, recover the original native value over every finite field. No native randomness is necessary. In particular the ternary terminal bank is absent also from the worst-case padded interface.

As $n$ grows, $\log A_2,\log U_2,\log U_c,\log V_c=O(a^2)$, whereas $\log T_2=\Theta(a^2\log a)$. Thus each download is eventually $T_2$. For $s_2=8k-1$ and $s_3=16k-1$, which are $o(n)$, $\log_2 T_\ell=s_\ell(\log_2 n-\log_2 s_\ell+O(1))$ by the elementary bounding inequalities for a binomial coefficient and the number of terms. The extra factor $2^{s_3}$ contributes only $O(k)$ to the log. Therefore
$$
 \frac{\log_2 C_{\rm switch}}{\log_2 C_{\rm written\ reference}}\ \longrightarrow\ \frac12 .
$$
This is a $C_{\rm written\ reference}^{1/2+o(1)}$ implementation, not an $o(a^2\log a)$ logarithmic upper bound. The calculation does not claim an order separation between optimal strict and full APIR.

## A change in communication order for a specified family of physical rows

The independent [parameter obstruction](../../apir-cross-field-lower-round/parameter/PARAMETER.md) supplies a complementary test: a full AIS branch can remove native banks altogether, not just replace an integer normalization. Let $N=2d^2$, $u=\lceil\log_2(d^2+1)\rceil$, with independent matrices $x,y$ of size $d$ by $d$. Write $j=(r,c)$ and choose distinct public nonzero names $s_j$ of $u$ bits. Queries for both roles consist of a binary mask, bit label, and native uniform element $t$. For a primary request $x_{rc}$ send $(v,a,t)$ and $(v\mathbin{\mathtt{xor}}e_r,a,t)$. For an auxiliary request $y_{rc}$ replace the second name by $a\mathbin{\mathtt{xor}}s_j$. Here $v,a$ are independent uniform fair strings and $t$ is independent of them. Both complete marginal laws are target-independent by bijectivity. Let $S_v(Z)_c=\sum_i v_i Z_{ic}$.

The two servers run the very same answer function. At name $(v,a,t)$ send
* $S_v(x+t y)$;
* a single bank equal to $S_v(t^2y)$ at $a=0$, and to $S_v(y)$ elsewhere;
* $y_j$ at $a=s_j$, and zero for every unused name.

The two vector blocks each have $d$ entries. Total lengths are exactly
$$d+u+1,\quad d+u+1,\quad 2d+1,\quad 2d+1.$$
All right rows are drawn from the original archive's right bank, where that bank sent four vectors and a scalar. The $p y$ family is completely omitted and two other families occupy the same physical coordinates. The conditional server choice is Boolean on the bit label, so it requires no test on native data.

Let $\sigma=1-2v_r$. A signed query-mask difference of the same table on both sides gives $Z_{rc}$ over the integers. For primary requests both names agree. At nonzero names subtract $t y_{rc}$ using the second bank. At the common zero name use
$$
 h(t)=\frac{1-[t=0]}{t+[t=0]},\qquad
 (x_{rc}+t y_{rc})-h(t)t^2 y_{rc}=x_{rc}.
$$
The denominator is $t$ when nonzero and $1$ otherwise, in every characteristic. For an auxiliary request, if both names are nonzero, take the paired signed difference of the second bank. If either name is zero, the other equals $s_j$ and its last scalar is exactly $y_j$. These are all true seeds including $t=0$, and no characteristic-size tests are used. Integer/Boolean index tables, the two field operations for the safe inverse, and native sums all compile in poly($N$) time.

For comparison, *holding these honest query maps and this right answer function fixed*, a strict division/test-free all-field implementation needs at least $d^2$ left outputs. Indeed at the common honest $(v,a)=(0,0)$ and its $d$ right partners for all primary targets, the latter rows lie in the old obstructed span. The map $t\mapsto\epsilon,\ e_{x_j}\mapsto-\epsilon e_j,\ e_{y_j}\mapsto e_j$ into $(\mathbb F_p[\epsilon]/(\epsilon^2))^{d^2}$ annihilates $e_{x_j}+te_{y_j}$ and $t^2e_{y_j}$. The $d^2$ desired first-order vectors are independent. For $\ell$ remaining left rows with image matrix $A+\epsilon B$, a combination whose constant term vanishes has first-order coefficient in $\mathrm{im}\,A+B(\ker A)$ of dimension at most $\ell$. Strict all-field correctness implies the formal polynomial identity and permits this nilpotent substitution. Thus the fixed-right full-model total is $O(\sqrt N)$ versus an $\Omega(N)$ strict total on this same right function. With free redesign of both responses, straightforward separate masked sums on $x,y$ already attain $O(\sqrt N)$ using strict circuits; this interface test imposes no bound on unconstrained strict protocols.

## Scope of fieldwise decoder design

More generally suppose both response banks are native linear in the database, and the user can generate each true-edge coefficient matrix from its own target and seed by a uniform poly($N$) circuit. The coefficient matrix can for instance be computed on all unit databases. Over each actual field, pointwise membership of $e_i$ in the two banks' combined row span is both necessary for arbitrary decoding (by the kernel test) and sufficient for a common full-AIS arithmetic client. Perform ordinary elimination with zero tests to select pivots deterministically, denominator $h+[h=0]$ for every possibly zero $h$, and fixed-size multiplexed row operations; then apply the computed row combination. The cost is polynomial in the explicit dimensions, with no new physical messages. For affine rows first subtract their publicly recomputable value at the zero database. The decoder need not produce a single integer-polynomial module identity or solve equations modulo nonreduced rings. Conversely this calculation cannot recover a lost unit on an honest edge where the joint row span actually misses it. In particular the all-characteristic finite collision in [the previous joint-readout test](../../apir-common-readout-round/layers/LAYERS.md) survives arbitrary extra decoder gates.
