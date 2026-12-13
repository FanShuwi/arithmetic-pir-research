# A sharp warning about parity tests on the real query graph

This experiment replaces the elementary abelian shift of [a Boolean design protocol](../pir-shared-stage-round/UPPER.md) by a translation on **one cyclic register**. The controls are the functions of the target used to combine the two messages. Unlike [ORBIT](ORBIT.md), it is the address action that is cyclic here, not the relabeling of the records. See [prior comparisons](PRIOR.md).

The replacement gives a separation. Every exact protocol in the fixed-control model on the cyclic action needs at least a whole database of download. Yet an implementation with essentially the previous **total** bit cost has perfect privacy and extremely small error under precisely that action. There is an equivalent separation for zero error if the marginal distribution can have zeros and there is small statistical leakage. Even when exact recovery is impossible and an honest-edge parity certificate exists, it can need vastly more than a polynomial in the database length many repetitions of **one** label. This does not by itself give a small design on the original elementary abelian group.

## 1. The rank calculation with both answers variable

The two servers each have the $N$-bit database and do not communicate. Right query $r$ is uniform on a finite set $R$. Left query $\pi_i(r)$ is in a set $L$, with $\pi_i:R\to L$ bijective for each target $i$. Both complete local views have TV zero between targets at fixed database. Query lengths are $\lceil\log_2 |R|\rceil$ bits each, with the usual provision of exact sampling. Suppose permutations $S_R,S_L$ satisfy
$$
                     S_L\pi_i=\pi_i S_R\quad (i\in[N]).
$$
Consider first two fixed lists of $b_L,b_R$ field-valued functions on $[N]$, over any field $K$. For each database and each address a server may supply arbitrary coefficients. The client evaluates the two combinations at $i$ and adds. A fixed known offset independent of the database can also be present, as one can subtract the answer tables for the zero database for the impossibility argument. The coefficients need not depend linearly on the database. With one bit per coefficient take $K=\mathbb F_2$.

If every label and seed is correct, then
$$
                  N \ \le\ c(b_L+b_R),\qquad
                    c=\#\{\text{cycles of }S_R\}.                    \tag{1}
$$
In fact allow both controls to vary with the **entire edge**. At a fixed endpoint $z$, parameterize its $N$ incident edges by $i$ (the partner is determined). Let $W_z\le K^N$ contain the possible vectors of contributions of this side on those edges, as the database varies. For each cycle $O$ at either role put $d_O=\dim\sum_{z\in O}W_z$. Then
$$
                       N\le \sum_{O\text{ at either role}}d_O .      \tag{2}
$$
When the controls vary, $d_O$ can be much larger than the message width. Equation (2) charges the span of the controls actually needed along that orbit, not the pointwise rank. A nonlinear encoding that can still supply the two required vectors for all labels is included as a statement about those spans. There is no assertion for an arbitrary nonlinear joint decoder.

**Proof.** Enlarge the space at every address in $O$ to the common space $W_O=\sum_{z\in O} W_z$. Let $D$ be the direct sum of independent copies of these enlarged spaces at all addresses, and $T:D\to K^{[N]\times R}$ send a pair of tables to the sum along every edge. The shift $S$ permuting entries by $S_L,S_R$ on $D$ intertwines with the permutation of $r$ only on the output, by the displayed relation. Write $I=\operatorname{im}T$. Among the outputs fixed by $S$, all $N$ independent unit vectors constant in $r$ must occur by the unit databases. Finite-dimensional rank-nullity and surjectivity give
$$
 N\le\dim\ker((S-1)|_I)=\dim I/(S-1)I
     \le \dim D/(S-1)D = \sum_O d_O .
$$
In the last quotient a cycle leaves one copy, irrespective of whether the characteristic divides its length. Both permutations have $c$ cycles by conjugacy. This proves (1)–(2). No averaging by division is used. For example, single cyclic translations with the fixed controls of (1) satisfy $b_L+b_R\ge N$, even in characteristic two on a register of $2^m$ addresses. Equality is possible by downloading the database. This is a lower bound on the actual download for a bit per coefficient and a fixed linear decoder. Deterministic servers suffice for the positive construction. For zero error the same obstruction allows private coins by fixing successful tables.

## 2. Almost exact cyclic implementation and three different promises

Start with **any** correct binary protocol on an entire cube of masks, with the two queries $Y,Y+v_i$, $v_i\in\mathbb F_2^d$, and a fixed linear decoder using the target but not the queries. If necessary first choose a reference target, subtract its shift from the list, restrict to the span of shift differences and use a basis of this span. Each simulated pair then pulls back to a legal seed, the decoder is unchanged and the uniform marginals on the smaller space remain independent of the target. In this case $d$ is the affine dimension of the shifts. More generally one may keep redundant coordinates. Denote the two answer lengths by $b_L,b_R$ bits.

For $d\ge 2$ choose $h\ge2$, $B=2^h$, modulus $M=2B^{d-1}$, and
$$
         m=\log_2 M=1+(d-1)h,\qquad
         T_i=\sum_{j=0}^{d-1} B^j v_{ij} .
$$
Read the first $d-1$ digits of a residue in base $B$, and the top digit in base two. A deterministic map $P$ retains the low bit of each digit. Send $r,r+T_i\bmod M$ to the first and second server respectively (interchanging role names in Section 1). Each server applies $P$ locally then runs the original answer routine. In all three variants below, the four worst-case lengths are
$$
                           m,\quad m,\quad b_L,\quad b_R
                  \qquad\text{bits}.                             \tag{3}
$$
The two servers are simultaneous and have no common private setup. The client uses the original decoder.

1. With $r$ uniform in the whole ring, both complete views are perfectly private. For every target, unless some lower digit is $B-1$, there are no carries **between** the digits and $P(r+T_i)=P(r)+v_i$. The top bit wraps correctly. Thus at every fixed database and index the error is at most $\eta=(d-1)/B$. There is a *common* set of at least $(1-\eta)M$ seeds working for all databases and targets. No extra decoding bit is sent.
2. Choose each lower digit independently uniformly from $[0,B/2-1]$, and the top bit uniformly. On this support no carry is possible. Correctness holds for every seed. The first server has TV zero, the second has pairwise TV at most $1-(1-2/B)^{d-1}\le 2\eta$, by intersection of the two translated boxes. Addresses are still sent at the same width. The support is no longer the full cycle, an essential change.
3. If both perfect privacy and zero error are required, use uniform $r$ and add the shift **digitwise** modulo the individual radices. This is a permutation, on every digit its reduction to the parity bit is exact, and both TVs are zero. For each target this permutation differs from the cyclic translation on at most $\eta$ of the seeds. Now (1) for the full-cycle action is inapplicable. The original binary protocol is already cheaper.

All samplings have fixed-length fair tapes, and the view estimates include the local answers and any independent tapes at fixed database. Digit arithmetic takes $O(m)$ additional work and storage for each party once the $v_i$ bits used by the source have been generated. A reference shift or change of basis can be built into public generation. In the direct instantiation below deleting the constant digit and adding it back locally does not require finding a large basis.

### Near the baseline with a stronger error requirement

Use [UPPER §§1, 3–5](../pir-shared-stage-round/UPPER.md) with $c=1/100$. The two lengths are $U,U$ for uploads and $V,V$ for downloads. The source has $Y,Y+(i^S)_S$ as its actual masks and the controls of both answers are the monomials in $i$ through the stated cap $J$, evaluated independently of the seed. Set $d=U$ or omit the constant coordinate. For $N=2^n$ the directions on the nonconstant coordinates have affine dimension exactly $U-1$ by independence of the distinct squarefree monomials. This also follows by inclusion inversion. For other $N$ use the full superset. Write $a=\lceil\log_2(n+2)\rceil$ and $\gamma=1/(2\log_2(10/7))+1/100<0.982$. Take
$$
                   h=2^{\lfloor a^2/100\rfloor}.
$$
Then $\log_2 m\le(\gamma+0.01+o(1))a^2$, whereas $\log_2 V=a^2-3a\log_2 a+O(a)$. Consequently $m=o(V)$ and the new total $2m+2V=(1+o(1))(2U+2V)$ has essentially the source cost. The error in variant 1, or TV in variant 2, is at most $2^{-\Omega(h)}$, smaller than any $N^{-c'}$ for fixed $c'>0$. Client time is $2^{O(a^2)}$ and server time $N^{1+o(1)}$ with the source's uniform construction, without extra offline help. This cost comparison uses the cited source upper bound. The general compiler and (1)–(2) are independent of it, and can use [Ragavan, Theorem 4.5](https://hexagonmath.org/pdf/2612.01006v2#page=29) at that theorem's costs instead. None of the three variants improves the total. In particular the large modulus is paid in bits, not as one upload symbol.

## 3. Consequence for repeated-label parity tests

Use variant 1 with $K=\mathbb F_2$ and $b_L+b_R<N$. Fix the decoder weights of this particular protocol and allow complete redesign of **both** tables of answers, with these weights unchanged. Exact identity on the cyclic query graph is impossible by (1). At least one unit database has an inconsistent binary linear system in the unknown answer tables. By linear duality there is an edge subset which annihilates both roles' coefficient tables and has odd sum on that unit database.

Consider **any** such subset, or any parity test detecting any database. Simultaneously adding the same uniform residue to both queries of all its edges gives an equally valid test: each local cancellation is just renamed and each label retained. Evaluate the translated test on the actual approximate answer tables. On every translation, at least one tested edge has to be wrong. An individual edge sees the honest pair law, so the union bound forces
$$
              \#\text{edges}\ \ge\ 1/\eta,\qquad
              \max_i \#\text{edges of label }i\ \ge\ 1/(N\eta).     \tag{4}
$$
In the preceding instantiation both lower bounds are $2^{2^{\Omega(a^2)}}$. This is a different graph from the one in [REPETITION](REPETITION.md). In particular this time existence of a detecting parity certificate is guaranteed while every short one fails. It would be incorrect to use (4) as a communication cost or to transfer it to a fixed elementary abelian action on the original masks.

## 4. Price of simulating the shifts, without a decoder hypothesis

There is also an almost matching upload converse for the natural strategy of **recovering the two original masks** with high probability. Let $G$ be any finite abelian group with $|G[2]|=2^s$, where $G[2]=\ker(2:G\to G)$. Suppose $r$ is uniform in $G$ and for every target, two local maps $P,Q$ to binary strings satisfy
$$
                  \Pr[Q(r+t_i)+P(r)=v_i]\ \ge\ 1-\epsilon.        \tag{5}
$$
The two maps can be different and need not be homomorphisms. Only the prescribed differences are tested. Write $d$ for the affine dimension of the binary list. For every integer $l\ge1$ with $2\epsilon d(2^l-1)<1$, if $d\ge1$,
$$
             \log_2 |G|\ge ld-(l-1)s .                           \tag{6}
$$
For $s>d$ one can simply take $l=1$ when permitted.

**Proof.** Choose a base point $t_0$ and $d$ differences $u_j=t_{i_j}-t_0$ whose binary differences $w_j=v_{i_j}+v_0$ are independent. Applying (5) at $r$ for $i_j$ and at $r+u_j$ for target $0$ gives $P(r+u_j)+P(r)=w_j$ except with probability at most $2\epsilon$. This holds also for a negative step. If two coefficient vectors $c,c'\in[0,2^l-1]^d$ give the same sum of the $u_j$, walk the closed path with increments $(c_j-c'_j)u_j$ expanded into single steps. At most $d(2^l-1)$ steps are used. With a uniform start, there exists a start where all the differences are correct. Summation forces $c\equiv c'\bmod2$. Thus a group sum in this box determines all coefficient parities.

From the sum subtract the indicated parity contribution and take a half in $G$. There are at most $2^s$ choices, one of which is the sum for $\lfloor c/2\rfloor$. This smaller box also has parity uniqueness. Repeat down to one bit. At most $2^{s(l-1)}$ tuples give any sum, proving (6).

For a cyclic $2$-group the result reads $m\ge1+(d-1)l$. In variant 1 with $B=2^h$, $\epsilon=(d-1)2^{-h}$ one can take $l=h-\lceil 2\log_2 d\rceil-2$ for large $h$. Thus the upload simulation cost is sharp to a factor $1+o(1)$ when $\log d=o(h)$ and $d\ge2$. Equation (6) does not require the projected answers to be the original answers, but it does assume (5). It cannot be used as a lower bound if the server decodes a different useful quantity without recovering the translated masks.

## 5. An exact check where the length of the shortest parity test is known

Take three bits with binary masks and directions the three unit vectors. Each server returns their inner product with the database. The cyclic shifts are $1,B,B^2$ on $\mathbb Z/(2B^2)$, with a one-bit XOR decoder. In any detecting subset of edges, write each Euler cycle with alternating plus/minus signs and let $\alpha_j$ count the signs of label $j$ with multiplicity. Both endpoint degrees must be even. Then
$$
        \sum_j\alpha_j=0,\qquad
        \alpha_1+B\alpha_2+B^2\alpha_3=0\bmod 2B^2 .
$$
Parity of each $\alpha_j$ is its label count modulo two. Since $B-1$ is a unit, $\alpha_1=B\alpha_3\bmod2B^2$. Detection forces $\alpha_3$ odd, so $\alpha_1$ is a nonzero multiple of $B$, and $\alpha_2,\alpha_3$ are nonzero. If $|\alpha_1|\ge 2B$ this already costs $2B+2$ edges. Otherwise $\alpha_1=\delta B$ for $\delta=\pm 1$, and $\alpha_3\equiv\delta\bmod 2B$. For $\alpha_3=\delta$ we have $|\alpha_2|=B+1$. Any other choice has $|\alpha_3|\ge2B-1$. In both cases the sum of absolute values is at least $2B+2$. The signed pattern $(B,-(B+1),1)$ realizes this length: alternate forward steps of labels 1 and 3 in the specified numbers with backward steps of label 2. It closes and has odd label counts on 2 and 3. Reducing the walk modulo two gives a detecting subset, with no cancellation possible by the lower bound.

[The check](cycle_check.py) verifies the length independently by a shortest-path search with label parity, exhausts all three promises on all databases and also checks the parity-box inequality for two different local projections. It only tests finite examples. All scaling statements above are on paper.
