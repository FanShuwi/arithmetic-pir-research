# All multiplication depths are visible to a decoder of selected letters

Consider the binary masked lookup in [PRODUCT](PRODUCT.md). Can the parties first mask a large formula and then **sketch the letters**, allowing arbitrary joint compression of all the selected letters at each position, including occurrences from different subtrees and different depths? This is a test of that proposal and of other evaluations of the same masked polynomial on uniform letters. It is not a bound on all DREs, nor on a server that computes a new label from its whole mask tape.

The following calculation charges **all** the nested products in a cut, with a factor of two for each product ancestor. It even allows dialogue between encoders on the two sides. A mixed term in a virtual expansion need not itself cost anything. The proof uses the real sign matrix of the decoding task on the actual letter distribution.

## 1. Experiment, marked coordinates and statement

Fix the database, the index, and the formula over $\mathbb F_2$, with sums, binary products, and scalar leaves. Each input position owns its leaf occurrences. The independent final pad is included as in PRODUCT, so **the tuple of selected letters is uniform on its entire Cartesian alphabet**, for every fixed index. Even the decoder can know the database and formula. It must output $P(Y)$, the masked result, from the communicated data. It does not get the output pad, the random masking transformation, or the unselected alternatives as side information. Uncorrelated public or private randomness is free. Index bits and arbitrary data fixed before sampling $Y$ may be given to both sides in this test.

Give each leaf to side 0, side 1, or to the fixed background. A product $v$ at depth $d_v$ (number of strict product ancestors) is charged if there is a leaf on side 0 in one child and a leaf on side 1 in the other. Fix such representatives in opposite children at **each** charged product. Reuse of a leaf at different depths is allowed. Define
$$
                       K=\sum_{\text{charged }v} 2^{d_v}.
$$
On each representative select those scalar coordinates whose squarefree monomial contains *all* the product symbols strictly below $v$ on its path, omits the symbol of $v$, and has arbitrary factors from strict ancestors of $v$. The deepest omitted symbol is $v$, so the selections do not collide. For **every** fixing of all the unselected scalars, each side has $K$ independent uniform bits left. The $2^K$ by $2^K$ matrix of signs $(-1)^{P(Y)}$ on these variables is Hadamard:
$$
                              HH^{\mathsf T}=2^K I.                    \tag{1}
$$

Consequently an interactive computation with a charged worst-case total of $b$ bits and error at most $\epsilon<1/2$ on the masked distribution needs
$$
                    b\ \ge\ K+2\log_2(1-2\epsilon).                  \tag{2}
$$
As usual all signaling is charged, for instance by using a bit protocol tree. In simultaneous separate sketches, **each side** must send at least the right side of (2). For a fixed-width sketch per input position this applies separately to every singleton cut.

## 2. Orthogonality by descending the formula

At a node with $d$ product ancestors work in
$$
 R=\mathbb F_2[\delta_1,\dots,\delta_d]/(\delta_1^2,\dots,\delta_d^2),
 \qquad \tau=\delta_1\cdots\delta_d.
$$
For any linear functional $L:R\to\mathbb F_2$ with $L(\tau)=1$, the pairing $(a,b)\mapsto L(ab)$ is nondegenerate. For $a\ne0$ take an inclusion-minimal monomial with nonzero coefficient in $a$ and multiply by the complementary monomial. The result is exactly $\tau$. The induction assertion is (1) with the phase $L(P)$ on the subtree, for **all** these functionals, with **any** unselected coefficients fixed. At the root take $L$ to be identity.

The leaf case is scalar. At a sum the sign matrix is a tensor product up to row and column reorderings. At an uncharged product either all nonbackground leaves there have the same side and no selection is made, or a whole child is fixed. With that child's output fixed at $b+\delta b'$, the phase on the other child $a+\delta a'$ is, up to a constant, $L(ab+a')$. It takes value one on the new top monomial $\delta\tau$ and so the induction hypothesis applies. This uses the actual high summand in the decoder.

At a charged product call the children $A,B$ so that the selected side-0 representative is in $A$ and the side-1 representative in $B$. Write their values as
$$
             x+\alpha+\delta\alpha',\qquad y+\beta+\delta\beta',
             \qquad x,y\in R .
$$
Here $x,y$ are exactly this gate's two vectors of selected coordinates. Their effect on the child values is *addition*, with no effect on the high components. Indeed a perturbation at the leaf is a multiple of every intermediate product symbol and passes through the high summand at each of these products. Sums pass it unchanged. The four other quantities in the display are the child values with these two vectors fixed to zero. They may depend nonlinearly on both sides of the descendant selections.

Compare two rows by summing their sign product over columns. Write tildes for the second row, evaluated at the **same** columns. First sum over $y$. Orthogonality of the pairing enforces
$$
                        x+\alpha=\widetilde x+\widetilde\alpha=z.     \tag{3}
$$
This condition depends only on child $A$ and the two row choices. With its column fixed and (3) true, the remaining phase involving child $B$ is the difference of two evaluations of
$$
                   b+\delta b'\longmapsto L(zb+b').
$$
It takes value one on $\delta\tau$. By the induction hypothesis the sum over the columns from $B$ vanishes unless its descendant rows are identical. If identical, the phase from $B$ cancels entirely. The remaining column sum from $A$, up to a common positive factor, is
$$
      \sum_{\mathrm{col}_A}
         [x+\alpha=\widetilde x+\widetilde\alpha]\,
         (-1)^{L(\alpha'+\widetilde\alpha')}.
$$
Insert $[w=0]=|R|^{-1}\sum_{\chi\in R^*}(-1)^{\chi(w)}$, where $R^*$ here means the *linear dual*. For each $\chi$ the child functional on $A$ is $a+\delta a'\mapsto\chi(a)+L(a')$. Again its top value is one. The sum therefore vanishes for any different descendant rows in $A$. If those too are identical, (3) forces $x=\widetilde x$. Thus distinct rows are orthogonal. Every row has squared norm $2^K$. This proves (1). No independence of the *computed* child values is needed.

## 3. From uniform labels to communication

Fix the background and coins. A deterministic $b$-bit conversation partitions the sign matrix into at most $2^b$ rectangles. In a rectangle $U\times V$ the absolute correlation sum is at most $2^{K/2}\sqrt{|U||V|}$ by (1) and Cauchy–Schwarz. The same estimate holds if the final prediction depends on the transcript and one side's input, by signing the corresponding indicator vector. Cauchy–Schwarz over the partition and division by $2^{2K}$ give correlation at most $2^{(b-K)/2}$. Averaging over all fixings proves (2). The one-way bound follows by giving the receiver the entire other input and all coins. In particular, if $\epsilon< (1-2^{-1/2})/2$, integrality forces $b\ge K$. A perturbation of the joint decoder-input experiment by TV $\delta$ costs at most $\delta$ in the error used in (2).

For separate sketches, group all positions but $j$ together and give them to the receiver for free. For each product with variables in both children and at least two distinct owners below it, every owner $j$ occurring there can be opposed to a different owner in the other child, choosing the occurrence of $j$ as needed. Indeed, if an occurrence in one child sees only owner $j$ in the other, choose an occurrence there instead. Let $J_v$ be the set of all owners of variable leaves under such a product $v$. Thus for small error as above the sum of per-owner widths is at least
$$
                             \sum_v 2^{d_v}|J_v|.                    \tag{4}
$$
This statement remains valid if the background leaves include all constants. E.g. on a full binary product of $h=2^d$ distinct input bits (no sums), (4) is $h(h-1)$, against $h^2$ original scalar slots. On a sum of the full $2^n$ monomial list, balanced by recursively splitting each list of variables in halves, the same test costs $\Omega(2^n n^2)$ whenever all monomial occurrences are actually used in this masked decoder. For a monomial of length $h\ge2$, each variable's path gives at least $2^{\lfloor\log_2 h\rfloor}-1$ in (4). At least half the subsets have size at least $n/2$. Deleting unused or zero-coefficient products before masking may change this particular count.

## 4. The obstruction survives choosing the formula per database

A worst-case lookup truth table of length $N=2^n$ still requires $\Omega(N/\log n)$ simultaneous selected-letter bits in this compiler with arbitrary formula choice and fixed widths per choice. Here is a count allowing even the shapes and coefficients to depend on the database.

Collapse variable-free and one-variable subtrees to affine forms and eliminate multiplication by a constant. Flatten sums. What remains can be recorded as an ordered forest of products inside a root sum, with an affine form at that sum and at each of the two operand sums for each surviving product. The products that remain were already products with nonempty variable children and at least two distinct variables, though the simplification may leave smaller supports. If $M$ such products remain and $D$ denotes the original right side of (4), then $M\le D$. Encode the ordered tree in $O(M+1)$ bits. Encode the constants with one bit per sum and the root linear part in $n$ bits. For each operand sum, every variable actually used in its affine part occurs below the corresponding original product. Each pair of a product and one such variable is charged at most twice. Record the lists with their lengths in unary and their entries in $\lceil\log_2(n+1)\rceil$ bits. The total description takes $O(n+1+D\log(n+1))$ bits. Since there are $2^N$ possible lookup tables, this gives the stated bound. Even grouping all owners on the two sides of a single cut and allowing interaction, some cut has $K=\Omega(N/n)$ for worst-case lookup: the coarser $O(n(M+1))$ description and a random bipartition crossing each surviving product with probability at least $1/2$ suffice. This last claim lets the hard cut depend on the formula.

The estimates above allow a decoder knowing $X$ and any fixed information independent of the masked letters. They concern sketches from the selected letters alone and recovery of the masked answer. A first server with access to both alternatives or the random transformation could coordinate a **different** family of selected labels, and a user knowing the pad could use a different goal and decoder. For example at a single product the difference of the two alternative low inputs is known and a high component difference can reveal the opposite mask. Treating a party seeing such alternatives as a function of one selected letter would be invalid. These estimates are neither PIR lower bounds for arbitrary addresses nor limitations on BPP's general randomized encoding.

See [script](hadamard_check.py), [exact log](hadamard.log) and [comparisons](PRIOR.md). The nested three-product check uses every one of the $2^{22}$ actual coefficient vectors. The asymptotic claims use the proof above.
