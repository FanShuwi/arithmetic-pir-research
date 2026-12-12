# Subpower upload with near-logarithmic answers over every finite field

Here is an upper bound without any field promise. Put $n=\lceil\log_2 N\rceil,\ a=\lceil\log_2(n+2)\rceil$. Use polynomial-time uniform circuits, fair bits only, and just $0,1,+,-,\times$. There are two servers, one round, perfect privacy of the whole query at either site, and zero error for **every** seed over every finite field. The answer is linear in the original native records for each actual query. Each site has the same message lengths $U,V$ and uses a common circuit. Take a polynomial-time computable integer $m\to\infty,\ m\le n/a^3$, and write $\ell=\lceil\log_2(2m)\rceil$. Then
$$
 \log_2 U=O((n/m+a)\ell^2),\qquad
 V\le n\,2^{O(\ell^2)}.                                               \tag{1}
$$
For instance take $m=2^{\lfloor a^{1/3}\rfloor}$. Each upload costs $N^{2^{-\Omega(a^{1/3})}}$ or less and each reply costs $(\log N)^{1+o(1)}$ or less. Taking $m=2^{\lfloor\sqrt a\rfloor}$ gives polylogarithmic downloads with each upload at most $N^{2^{-\Omega(\sqrt a)}}$. These are **asymmetric tradeoffs**. In both examples the upload budget is much larger than in the [previous strict protocol](../../../quadratic-upload/arithmetic-pir-quadratic-upload.md), whose log total was $O(a^2\log a)$. Neither is an improved total over that protocol. The extension-promise result in [RESOLVENT.md](RESOLVENT.md) is separate.

## Two ordinary arithmetic branches

Take independent branches $q=2,3$, both running at every characteristic. Use the block order, values, signs, frequency expansions, paired probes for $q=3$, and schedule of [RESOLVENT.md, Sections 2 and 3](RESOLVENT.md). Here $m$ is the block count directly and $\ell$ is the larger logarithm just specified. Set $b=\lceil n/m\rceil$, $H_*=3m$, $t_*=4096\ell$, $J=16384\ell^2$. Use $f_q=q-1$ coordinates of $O_q=\mathbb Z[\omega_q]$ in the power basis, with $\omega_2=-1,\ \omega_3^2=-1-\omega_3$. First prove the identities in $O_q[1/q]$. Orthogonality and Fourier inversion there follow by summing geometric progressions in the cyclotomic field. Use the integral slot and localized word solutions in [INTEGRAL.md](INTEGRAL.md), and project to the constant coordinate of the power basis **after** forming the separate prefix contributions and terminal linear forms. Hidden letters are bits, so they commute with that projection.

Each early $O_q$-valued pad has $f_q$ independent integer components. A fresh raw component belongs to $[0,2^w)$ with $w=8n$. Its unscaled ordinary translation adds a number from $\{-1,0,1\}$, the corresponding coordinate of $v^{-1}X_\gamma$. Each raw bit spelling supplies the future labels. The terminal pass uses one integer component per raw table pad and shifts by 0 or 1. The client actually performs **all** translations modulo $2^w$. Call a raw tuple regular if no raw component anywhere is 0 or $2^w-1$. On regular tuples every ordinary translation agrees exactly with its integer meaning. Regardless of regularity, both the cyclic translation and the public shift are permutations of the full tuple, by triangular inversion. We repair every nonregular tuple below. No formal polynomial needs to interpret an integer carry.

On regular inputs, the word proof gives the desired cancellation with $H$ increasing by at most $2d$ when $t$ decreases by at least $d+1$, exactly as there. In particular this proof handles arbitrarily long intermediate words within the cap. After these passes the real public variables in each term only occupy $S$ with $|S|<t_*$. Use the final series identity with the integer terminal implementation of [INTEGRAL.md](INTEGRAL.md). Take $M_{*,q}=q^{\min(n,t_*b)}$ covering every required node list. The raw and translated interpolation tables are over **integers** at this point, so a single list of pads can be used for all choices of the auxiliary ring, whose nodes receive only their indicated assignment's pad. The correct nodes for an $S$ are the first $q^{\sum_{B\in S}|B|}$ ordinals. Additional nodes have zero data and zero pad entries. The auxiliary ring does not affect the masks, their number, or the true prefix word choices.

For precision about denominators, the early expansion can be done columnwise as a sum of ordinary contributions plus terminal recipes, linear in the database. The slot tables are integral, the initial Fourier denominator is $q^n$, and each early local word table contributes at most one more denominator that is a power of $q$ per term per step. Factors $v$, projection and bit spellings add none. Let $q^\lambda$ clear every word table used, and use a common scale $D_q=q^{n+J\lambda}$ on **all** contributions in this branch. Each selected path has length at most $J$. Thus the generator can emit integer coefficients term by term, including in all the terminal tables. No multiplication of database entries occurs in this construction. If the terminal interpolation determinants are $D_{q,b'}$, combine their scaled outputs using fixed integers $h_{q,b'}$ with $\sum h_{q,b'}D_{q,b'}=1$. The left site can aggregate the earlier terms and the projected weighted terms into one scalar. The right site gives the per-algebra coefficients and the client evaluates, projects, weights and subtracts them. This returns $D_q X_i$ as an integer identity in the records. After both branches have been made exact at every seed, the client uses fixed integers $c_2,c_3$ with $c_2D_2+c_3D_3=1$. All scales are multiplied in by the circuits, including when returning a record explicitly as described below. Integer identities hold over any native field. In particular all notation with rational denominators is confined to construction of the constants and the proof.

## The repair for all possible wraps

We give all counts. In one branch let $B$ count the raw integer components, and let $D$ be the total number of raw tuples, including $\alpha$. Write $K_0=2^n$. With the labeling above
$$
 D=q^n 2^{wB},\qquad D_{\rm bad}=D-q^n(2^w-2)^B,\qquad
           (1+K_0(N-1)) D_{\rm bad}\le D.                         \tag{2}
$$
Indeed $D_{\rm bad}/D\le 2B/2^w$ and $\log B=o(n)$ as verified below. Use a uniform raw tuple and one independent uniform tag $j\in[0,K_0)$. Number real records from 0 to $N-1$. Reserve the first $K_0(N-1)D_{\rm bad}$ regular tuples in lexicographic order, the same set independently of the target. The following is an **ideal finite sampler**.

* Always send the whole translated tuple to the left, with tag $j$. It returns the ordinary scalar plus one slot containing $D_q X_j$ if the tag names a record, zero otherwise. No predicate about the raw tuple is sent there.
* On a nonregular tuple replace the raw right query with the explicit tag $i$. The right endpoint returns $D_q X_i$ in its first slot. Use that slot. There are $K_0D_{\rm bad}$ copies of this marker.
* On a reserved regular tuple with $j=i$, replace the raw right query by an explicit tag $k\ne i$, partitioning the reserved list into $N-1$ equal parts in the order of the other tags. Use the extra left answer alone. Every other tag thus has precisely $K_0D_{\rm bad}$ copies on the right.
* On all remaining tuples use the ordinary right query and both ordinary answers.

This schedule is correct on every tuple. The left name including its tag is target-independent in law by the whole-tuple permutation. For each fixed raw right name the number of copies left in place is 0, $K_0-1$ or $K_0$, according only to nonregularity and the fixed reserve. All explicit names have equal counts. This proves exact privacy. The tag $j$ must **not** be sent to the right. Checking the reserve and computing $k$ only require mixed-radix rank within the regular tuples, with radix $2^w-2$ per component. All operations are on client bits. Even on a nonregular tape a masked-out left computation can run safely on its ordinary cyclic values.

For $q=2$ this law is dyadic. For $q=3$ use [FAIR.md, Part 1](FAIR.md) with $M=K_0D$ ideal ordinals and the scalar response for an explicit record scaled by $D_3$. That lemma uses just one additional answer slot at each role. Its auxiliary tag is different from the tag $j$ above. It preserves exact privacy of the **whole** named query and correctness at every fair seed. It uses an independent finite uniform fair slot and never rejects. The two branches have independent final bit seeds. Concatenation at the two sites preserves perfect privacy.

## Four lengths and uniformity

For an explicit count put $b_B=|B|$ for block lengths (here the subscript denotes a block), $L_{0,q}=\sum_B q(q^{b_B}-1)$, and let $\mathcal S=\{S\subseteq[m]:|S|<t_*\}$. Allocate ordered block pairs in the ternary branch. Allowing unused variables and slots gives the following counts.
$$
\begin{aligned}
 D_{2,\rm early}&=\sum_B(2^{b_B}-1),\\
 D_{3,\rm early}&=\sum_{B\ne C}(3^{b_B}-1)(3^{b_C}-1),\\
 L_{j+1,q}&=L_{j,q}(1+w f_q D_{q,\rm early}),\\
 B_q&=\sum_{j<J}f_q D_{q,\rm early} L_{j,q}
          +L_{J,q}\sum_{S\in\mathcal S}q^{\sum_{B\in S} b_B}.
\end{aligned}
$$
These $B_q$ are the $B$'s in (2). The bare query plus wrap repair fits $U_q=2n+wB_q+n+1$, allowing two bits per public coordinate, the left tag, and a right marker and its index. Write $B'_q$ for the sum of auxiliary ranks in [INTEGRAL.md](INTEGRAL.md), and $V_q=\max(2,H_*|\mathcal S|B'_q)$, padding the ordinary and the explicit answers. The final four fixed lengths including the fair conversion, a global role bit and equal padding can be
$$
  (U,U,V,V),\qquad U=1+U_2+U_3+n+2,\qquad V=V_2+V_3+1.             \tag{3}
$$
The two left contributions before padding have boundedly many slots. We charge the same larger width on both roles.

The recurrence gives $\log B_q=O((n/m+a)\ell^2)=o(n)$, so (2) holds eventually. The terminal auxiliary rank is $O(1+\log M_{*,q})=O(n)$ and $\log |\mathcal S|=O(\ell^2)$. This gives (1). Tables and local expansions for one word are bounded by $2^{O(m(a+\ell))}$, using $w=8n$ spelling bits per raw letter. Include all $J$ passes by multiplying the branching bounds, giving $2^{O(m(a+\ell)\ell^2)}=2^{O(n)}$. This count expands a particular word, never the set of all stored labels to the power of its length. The bit length of the constants from the integer systems is polynomial in the size of each such system. Taking at most $J$ products, clearing the common powers and summing polynomially many contributions keeps this bound polynomial in $N$. The integer algebras have polynomial bit cost by the terminal lemma. Even direct arrays of length $M_{*,q}$ with schoolbook convolution and all $2^{H_*}$ pad subsets cost polynomial time per retained word. Loops over the initial $q^n$ frequencies, database records, all requested public assignments, probes, and each endpoint monomial therefore still generate $\mathrm{poly}(N)$ gates in polynomial time.

All unranking, modular addition, testing of **bit** strings, tag routing, and finite choices are ordinary Boolean computations on known bits, arithmetized with the strict gates. The mixed-radix slot integers have $O(n+wB_q)$ bits up to a constant factor, including the outer dyadic conversion. Integer multiples are made by doubling, additions and negation. The common server program receives a role bit and can evaluate all inactive polynomials before selection. It uses no zero test or native division. If any finite cap or (2) fails the generator can use a literal database download for that size. This completes the proof of (1).

The scripts [integer.py](integer.py) and [wrap.py](wrap.py) check the two separate issues of simultaneous integer reconstruction and actual named-query balancing. They do not build the full asymptotic circuit.
