# A genuine raw address with many independent correction rows

This is a boundary of the strongest upper construction [RESOLVENT.md](RESOLVENT.md). The metric is how short an **arbitrary replacement right answer** can be if the first site keeps just its computed scalar, and every ordinary tape must work. It allows a new nonlinear right answer and a nonlinear client. It is not a lower bound for redesigning both roles, nor against protocols that are allowed to throw out a rare tape.

Let $N=2^n$ on an unbounded sequence, use odd characteristic, and use the indicated binary public alphabet and initial hidden labels, one $[T_B\cdot\alpha_B=c]$ per occupied block in each term. Use the bit-power encoding of the public nodes, with one bit per public bit (no further encoding), and any successful $g$. Let $P\to\infty,\ \log P=o(a)$. Put $k=\lfloor\log_2 P\rfloor$, choose an odd prime $k<p\le N$, and let the blocks be as in that construction. Every block is nonempty for large $n$. There is a **single supported raw second query** at which any such replacement, if correct on all databases and honest ordinary edges, needs at least
$$
                            D=\binom{m-1}k
$$
native answer symbols in fixed width. Thus its logarithm is $\Omega(\log^2 P)$, matching the order of the displayed scheme's padded log download on the prime window. This statement counts *actual* columns of the database. A bare rank bound on a table of polynomial coefficients would not suffice for this conclusion.

## Constructing the common raw query

Fix $\alpha=0$ and all early raw masks to zero. Mark all sets $S$ consisting of one fixed block and $k$ different other blocks. For each marked set choose a Walsh frequency $T_S$ supported on it with one fixed physical bit per block. These terms see **no early correction**, since $H=|S|=k+1<t_*$. In their initial hidden expansion keep track of the choice of indicator for value 0 in each block. In the terminal transmission for this $S$, only those $H$ raw labels have nonzero pad vectors. Each such pad is a point mass of weight 1. For $H-1$ of the labels put the mass at the zero node, so the series $B$ there is 1. Choose the last mass as follows.

Take as database the Walsh mode $T_S$, with coefficient 1 in the inverse Fourier expansion. This is a legitimate test vector over the native field. The table for the selected hidden word is $f(c)=\chi_{T_S}(c)$. Write its interpolation polynomial as $\sum_\nu f_\nu Z^\nu$. It has degree at least $k+1$ because a mixed difference varying the selected bit in each of the $k+1$ blocks is nonzero on the Walsh function, while it vanishes on polynomials of smaller degree in the linearly encoded node. This also holds if the physical bit positions in the node encoding depend on $S$. In the right correction polynomial the coefficient of the highest possible power $T^k$ comes only from using all $H$ pads. Among the initial words only the selected word can do so. With last mass at $z_c$ this coefficient is
$$
                  (-1)^k\sum_{\nu\ge k} f_\nu z_c^{\nu-k}.
$$
This is nonzero for at least one genuine table node, since the displayed polynomial is nonzero of degree less than the number of nodes. Fix such a node. All other terminal pads vanish. These prescriptions for different $S$ concern separate entries of one raw address and are fixed simultaneously. The choice used a test mode independent of the database actually stored.

This raw address has positive probability, and is not the all-zero anchor of [ANCHOR.md](ANCHOR.md). The successful $g$ can also be held fixed. For every target $i$ the first string is determined by that same raw query under the prescribed permutation. These are genuine legal edges.

## Why the rows survive, including the first answer

Write $R_i$ for the resulting aggregate second correction, evaluated at the public string $u=i$ by the original decoder, as a row on the native database. Write $A_i=e_i+R_i$ for the original first answer. First, the rank of the $R_i$ is at least $D$. Evaluate on the $D$ separate Walsh modes just chosen. Each column is a polynomial of degree exactly $k$ in the node $z_{i_S}$. Take the $k$-fold mixed difference in the selected physical bits of the $k$ variable blocks of a marked set. This kills every other column because it lacks at least one block. On its own column it gives the leading coefficient times $k!$ times the product of the corresponding nonzero bit weights. The choice $p>k$ guarantees nonvanishing. The minor in these row combinations has full rank, so there exist $D$ independent rows at actual indices $I$.

Second, **all** correction rows have Walsh support on frequencies meeting at most $k+1$ blocks of the database. Indeed a terminal contribution from an initial frequency that was never processed needs at least one nonzero terminal pad, hence must use a marked set. In contrast any term produced by an early pass contains a spelling bit from an early raw mask. Expanding $vY=X+v\beta$ shows that a nonconstant character of the chosen probes must use at least one such mask. The mask spelling is a linear combination with zero constant term in its bit variables. Every later retained monomial has this property afresh, including the last one before inactivity. Its indicated bit is zero and so is its entire terminal pad vector. Every term of the right correction for it therefore vanishes. There is no assumption of independence of these spelling bits.

Any nonzero linear combination of these rows has physical support at least $2^{n-(k+1)\lceil n/m\rceil}$. To see this, write it on the binary database-position cube as a multilinear polynomial, using the Walsh expansion. Its degree is at most $(k+1)\lceil n/m\rceil$. Fix a maximum-degree monomial. Each assignment to its complementary bits leaves that top coefficient unchanged, so some assignment in each such fiber has nonzero value. This bound exceeds $D$ for large $n$. Consequently
$$
 \operatorname{span}\{R_i:i\in I\}\ \cap\
             \operatorname{span}\{e_i:i\in I\}=0 .
$$
Independence of the rows on each side now implies that the $D$ requested symbols can vary freely on $\bigcap_{i\in I}\ker A_i$. All the relevant unchanged first answers are zero there. A single second answer at the common raw address must determine those $D$ independent symbols by using the $D$ decoders, even if the second encoding and the new decoders are nonlinear. Counting gives the asserted width.

The example test [real.py](real.py) builds the raw pads and both answer matrices directly over a small extension. It checks the common-kernel conclusion by elimination. The counting proof above is what gives the growth statement.
