# An independent integer block-distance protocol with two-adic and three-adic scales

This gives a self-contained growing comparison on a different query family. It attains four lengths with logarithm $O(\sqrt{n\log n})$ for $n=\lceil\log_2 N\rceil$. This recovers a subpolynomial regime, well behind the existing all-field $O((\log n)^2\log\log n)$ log-communication upper bound. It uses a growing residue test computed on all blocks together and native answer rows selected by the entire local mask. It still uses a static low-degree factor on the surviving distances. It is not a solution to the more general mask-adaptive row-space problem.

## Queries and exact marginals

Index the records by $m$ symbols of an alphabet of size $q$ and put $j(x,z)=|\{i:x_i\ne z_i\}|$. For $0\le d\le m$ use the row features $T_d(x)$ indexed by a subset of at most $d$ positions and a specified nonzero symbol on each, with the empty constant included. Their entries are the products of the symbol indicators. Their number is
$$
 D_d=\sum_{h=0}^d\binom mh(q-1)^h.
$$
For any ring, functions of at most $d$ positions and their linear combinations admit expansions in these features. Coefficients are mixed finite differences at the all-zero basepoint. The representation is uniform and valid in small characteristic.

For each $\ell=2,3$ fix a period $P_\ell=\ell^s$, $1\le P_\ell\le m$. For each physical column $z$, there are coefficients $c_{\ell,z}$ over $\mathbb F_\ell$ satisfying
$$
 \langle T_{P_\ell-1}(x),c_{\ell,z}\rangle
     =[P_\ell\mid j(x,z)].
$$
Indeed the coefficient of $t^{P_\ell-1}$ in $(1+t)^{j-1}$ gives $\binom{j-1}{P_\ell-1}$, a function of at most $P_\ell-1$ mismatch indicators after summing products. This includes $j=0$ by the formal expansion of $(1+t)^{-1}$. In $\mathbb F_\ell$, $(1+t)^{P_\ell}=1+t^{P_\ell}$, so the coefficient depends only on $(j-1)\bmod P_\ell$, and equals one precisely when that residue is $P_\ell-1$. For $j=0$ the coefficient is $(-1)^{P_\ell-1}=1$ in the same ring.

Write $D=D_{P_\ell-1}$, $M=\ell^D$, $u=\lceil\log_2 M\rceil$. Each local query is a single $u$-bit slot label $v$; its state $r$ is the base-$\ell$ digit vector of $v\bmod M$. One endpoint receives a uniform slot. The target specifies the **whole vector** $T=T_{P_\ell-1}(x)$, which is nonzero by its constant coordinate. For $\ell=2$, XOR $T$ gives the second slot. For $\ell=3$, consider the three states $r,r+T,r-T$. Order them by their base-three integer ranks, and inside each put its one or two slot labels in increasing order. This gives a cyclic list of length $L\in\{3,4,5,6\}$, common to every slot on that line. Move the current slot forward by $\lfloor L/2\rfloor$ in the list. Every state occupies a consecutive block of length at most $\lfloor L/2\rfloor$, so the new slot has a different state. This is a permutation of all slots, and its state is $r+\epsilon T$ with **one** $\epsilon\in\{1,-1\}$ shared by all coordinates. Only three states and at most six slot labels are inspected; the full state table is never enumerated. Thus for every target each entire query is uniform on its binary slot set. Independent tapes across the two branches give uniform product marginals. Both endpoints run identical circuits on the slots.

## Actual two-endpoint identity

For a branch let $P=P_\ell$, $K=\lfloor m/P\rfloor$, and
$$
 S_\ell=P^K\ell^{v_\ell(K!)},\qquad
 B(j)=S_\ell\,\frac{\prod_{h=1}^K(Ph-j)}{P^K K!}.
$$
All integer inputs have integer outputs: for a prime $t\ne\ell$, every complete block of $t^v$ consecutive $h$ covers all residues of $Ph-j$ modulo $t^v$. The numerator thus supplies at least $v_t(K!)$ factors of $t$. The scale clears all remaining denominators. $B(0)=S_\ell$ and $B(P),\ldots,B(KP)$ are zero. Each column function $B(j(x,z))$ is a sum of functions of at most $K$ blocks; use integer finite differences to obtain integral $b_{\ell,z}$ with
$$
 \langle T_K(x), b_{\ell,z}\rangle=B(j(x,z)).
$$
One need never divide native data by anything.

At local query state $r$, compute the key $k_z=\langle r,c_{\ell,z}\rangle$ in the auxiliary prime field. Return, for each basis index $h$ of $T_K$ and each $t\in\{1,\dots,\ell-1\}$, the native scalar
$$
 A_{h,t}(r)=\sum_z (b_{\ell,z})_h [k_z=t]X_z .
$$
A single response row combines many sets of records and can involve all blocks via its mask. On the honest edge define $t$ to distinguish the target's two keys: choose either nonzero key that differs from the other, as is always possible because $P\mid j(x,x)$. The client knows both keys. Contract the same $t$-bank on each endpoint by $T_K(x)$ and subtract. If $P\nmid j$, the two local keys agree, so the database coefficient cancels between endpoints even when each contribution is nonzero. At nonzero multiples of $P$ the integer factor $B(j)$ vanishes. The only survivor is $\pm S_\ell X_x$, with known sign. Given the two pure-power scales for $\ell=2,3$, public Bezout coefficients produce $X_x$ over the integers, and hence in every finite field with one circuit.

At the common fixed right slot $v=0$ all right keys are zero, so the displayed row identity already places every target in the required sum for that fixed slice. The above argument then proves it for every slot, including nonzero ones where neither individual bank need contain the target. The independent single-branch $\mathbb F_5$ rank witness in the replay exhibits this explicitly. Its two full banks have ranks 18 and 18; adjoining the requested unit increases each separate rank and leaves the joint rank unchanged (see exact.log for exact values).

## Four lengths and uniformity

Let $u_\ell=\lceil D_{P_\ell-1}\log_2\ell\rceil$ and $w_\ell=(\ell-1)D_{\lfloor m/P_\ell\rfloor}$. The four lengths are
$$
 u_2+u_3,\quad u_2+u_3,\quad w_2+w_3,\quad w_2+w_3.
$$
Each upload is in bits encoded as native elements. Each download is in native elements. Sample exactly $u_2+u_3$ fair bits. The query permutations are computed by radix conversion and $O(D_{P_\ell-1})$ small-field operations per candidate state, plus polynomial bit overhead. None of these operations examines the native database. Auxiliary comparisons on received bits can be implemented as Boolean gates arithmetized using $b\oplus c=b+c-2bc$.

For a database of arbitrary length let $b=\lceil\log_2(n+2)\rceil$, $q=2^b$, $m=\lceil n/b\rceil$ and pad to $q^m<2^{n+b}$ labels. For large $m$ take the largest $\ell$-power at most $\sqrt m$, so $P_\ell=\Theta(\sqrt m)$ and $\lfloor m/P_\ell\rfloor=\Theta(\sqrt m)$. The logarithm of each dictionary size is $O(\sqrt m(\log q+\log m))=O(\sqrt{n\log n})$. The lookup expansion can scan every column, basis index and subset of its at most $O(\sqrt m)$ positions, with a number of bit operations polynomial in $N$. Integers in the finite-difference calculation, the scales and Bezout coefficients have polynomial bit length, and packet generation is polynomial in $N$. Small $N$ may use direct retrieval. The explicit dictionaries already cost $2^{\Theta(\sqrt{n\log n})}$ in this parameter regime. This construction therefore stops short of the current goal. There is no new all-field exponent improvement.

Run python3 -B check.py and compare exact.log. The checks verify the whole-slot permutation and every integer target/column/seed on an eight-record packet, and all targets/columns at the common zero slot plus deterministic nonzero slots on the two larger packets.
