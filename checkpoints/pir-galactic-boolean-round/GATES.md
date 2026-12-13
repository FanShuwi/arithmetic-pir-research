# Allowing all cancellations inside a gate

The [seven-term cubic](CANCELLATION.md) genuinely exceeds what the [unbounded odd-cycle trees](ODDWALKS.md) can do for fixed dictionaries. This note allows **any** polynomial identities of degree up to $d$ at each node, with no bound on the number of children. This includes the cubic as a primitive. Gate arity, the number of distinct variables in nonzero terms, tree height and reuse of subformulas can all be arbitrarily large.

Two facts make the extension possible. First, a translation identity with nearly constant monomial weights forces a power of two times a variable weight nearby. We prove this in a word metric, with an additional requirement on which variable can be used. Second, the number of expensive children in a single monomial is limited by the growth of the successive sumsets. Counting each child as a full recursive call would lose the leading constant even for degree three.

## 1. Model and bound

Use the dictionaries of [VOTING](VOTING.md) in an additive finite abelian frequency group. Let $E^*=\bigcup_{i\ge0}2^i E$ and $u=|E^*|$, $h=|H|$, both positive. A leaf has weight set $\{e\}$ for $e\in E$. At an internal node take **any formal identity** over a field of characteristic two, with total degree at most $d\ge2$:
$$
                      P(Z)+P({\bf1}+Z)=1 .
$$
Collect like terms in this gate completely. The weight set $D$ at this node is the union over its nonzero monomials $Z^\alpha$ of
$$
                   \sum_i \underbrace{(A_i+\dots+A_i)}_{\alpha_i\ \mathrm{copies}},   \tag{1}
$$
where $A_i$ is child $i$'s weight set and the empty sum is $\{0\}$. Thus assignments in different occurrences can differ. The test overcounts if the polynomial obtained **after plugging in children** has further cancellations. This is intentional. Consecutive layers can instead be contracted into one gate and all cancellations between them used if that resulting gate satisfies the degree bound. Arbitrary power-of-two threshold majority nodes may still be included by their replacement with cycles in [ODDWALKS Section 1](ODDWALKS.md).

Let $T$ consist of all targets $t$ admitting such a tree whose root has $D\subseteq t-H$. Put
$$
 \begin{split}
 b&=\lceil\log_2(2h)\rceil,\quad
 J=\min\{j\ge0:j(j+1)/2\ge\log_2 h\},\\
 L&=(2u+2)^d,\qquad B=L(1+d\lceil\log_2 d\rceil),\\
 A&=(1+d^2)(1+2d B)^d,\qquad R=A^{1+\lfloor\log_{3/2}h\rfloor}.
 \end{split}
$$
Then
$$
     \boxed{|T|\le h\big(2+u+(4R+1)h^2\big)^{4db(J+1)2^J}.}          \tag{2}
$$
In the application, $C=2(u+|H^*|)$ counts the actual bits. For $N\le |T|$, $n=\log_2 N$, $a=\log_2 n$, it follows that
$$
 a\ \le\ \sqrt{2\log_2 C}+O(\log_2(2d)+\log_2\log_2(4C)).
$$
Indeed $\log_2 R=O(d^2\log_2(2u+2d)\log_2(2h))$. In particular, even when the allowed degree per gate is $d=n^{o(1)}$, one needs $\log_2 C\ge(1/2-o(1))a^2$. The argument applies to this construction criterion only. Replacing a whole cancelling circuit by one gate of degree comparable to $n$ may lose all content in the last estimate.

We may discard unused children, remove a gate constant, and replace a gate containing a nonzero linear monomial by the corresponding child. All identities used at parents remain valid and the formal weight sets can only shrink. This reduces the proof to trees where every participating monomial has ordinary degree at least two.

## 2. A local lemma with a designated set of variables

Let $\Delta$ be a symmetric set containing zero and use the minimum number of summands from $\Delta$ to measure distances (possibly infinite). Give each variable of a gate a weight in the group, allowing repeats. The weight of a monomial is the sum with exponents as multiplicities. Suppose:

* the distinct weights number at most $L$,
* some variables are marked and every nonzero monomial contains a marked variable,
* all monomial weights are at distance at most $r$ from $x$.

Then for **some marked variable** with weight $v$, and some $s\ge0$,
$$
                  \operatorname{dist}(x,2^s v)\le r(1+2d B)^d.     \tag{3}
$$
When $r=0$ this assertion is an equality of group elements.

**Binary expansion.** Replace every power by the product of its binary digit variables: $Z_i^{2^j}$ corresponds to a variable of weight $2^j v_i$, marked if $Z_i$ was marked. The resulting polynomial is multilinear and has the same weight property. It still satisfies the translation identity. In fact substitution of the powers back into the translated identity works because $(Z_i+1)^{2^j}=Z_i^{2^j}+1$. Substitution is injective on multilinear polynomials in the digit variables by uniqueness of binary expansion. This step uses a formal identity, even when the ultimate application uses a finite subfield.

**Collapse.** For a multilinear polynomial of current degree $m\ge2$ write $P_m$ for its homogeneous top. Comparing degree $m-1$ in the translation identity gives
$$
                          \sum_i\partial_i P_m=0 .
$$
Join two variables when their weights are within $2r$ of one another. For each fixed monomial $Z^U$ of degree $m-1$, the different variables producing its coefficient in the derivative sum come from monomials $Z^U Z_i$ of $P_m$. Their weights $v_i$ are pairwise within $2r$. Thus the derivative sum is zero **separately in each connected component**.

Identify all variables in each component with one representative, choosing a marked one whenever possible. This is ordinary polynomial substitution. Keep ordinary powers until the next binary expansion. The top part after identification has zero derivative in each new variable by the chain rule. Every exponent in any surviving top monomial is therefore even. The next binary expansion cuts its degree at least in half, while the other terms have degree at most $m-1$. Hence the new multilinear degree is strictly smaller. All surviving monomials retain a mark, since identification preserves a marked occurrence and every surviving term has some preimage. Nonzero powers retain a digit. A zero constant stays zero.

**Cost.** At most $d$ binary expansions are necessary, including the initial one. Each multiplies weights only by powers of two with exponent at most $\lceil\log_2 d\rceil$. Identifications keep existing weights, so throughout the process there are at most $B$ distinct weights. Graph distances inside one component in the original metric are at most $2rB$ by a simple path through distinct weights. Identifying variables increases the current radius bound to at most $(1+2dB)r$. Repeat using this larger radius. At degree one there is a nonzero linear monomial by the identity, and it is marked. Its weight is a power of two times some original marked weight. This proves (3).

The lemma does not follow just by identifying all variables. The translation identity would survive such a substitution, but the identified variable could have a weight far from the original frequency. The degree comparison is what pays for the metric precision.

## 3. From local to whole-tree metric precision

For every node with weight set $D$ of size $p$, and **every** $x\in D$, there is an element of $E^*$ within
$$
                       R_p=A^{1+\lfloor\log_{3/2}p\rfloor}
$$
in the metric of $\Delta=D-D$. Each participating child's difference set is contained in $\Delta$, by varying one occurrence and retaining all other choices.

First, if $\Delta$ is a subgroup, one step always suffices. In the quotient by this subgroup every descendant set is constant. Apply (3) with all variables marked and radius zero, at each gate in succession. If a gate has more than $L$ distinct weights, the same zero-radius assertion uses the actual finite count in place of $L$. Down the selected path the product of the dilations is still a power of two. This proves the assertion for subgroups and in particular for $p=1$.

For the induction let $p\ge2$ and $r=R_{\lfloor2p/3\rfloor}$. Fix an arbitrary representative $v_i\in A_i$ for each child. Call child $i$ known when $v_i$ is within distance $r$ of $E^*$ in the parent metric. All children with $|A_i|\le2p/3$ are known. Any two larger occurrences in the same monomial are also known: fixing the others gives a translate of their sumset inside $D$. By [VOTING (4)](VOTING.md) both child difference sets are subgroups. This includes the case of two copies of one child. It follows that each monomial contains at most one unknown occurrence and, by our pruning, at least one known occurrence.

For each known variable assign a center $c_i\in E^*$ at distance at most $r$ and mark it. For an unknown variable choose any monomial containing it, and assign as its center $x$ minus the sum of the **other** centers in that monomial with multiplicity. This is well defined using the known centers. Its distance from the representative is at most $1+(d-1)r\le dr$ as the sum of all representatives for that monomial lies in $D$. Consequently we have at most $u+\sum_{i=1}^{d-1}u^i\le L$ centers. The weight of every monomial using these centers, including occurrences in other monomials, is within $1+d^2r\le (1+d^2)r$ of $x$. Apply (3). The selected center is marked, so it and every doubling belong to $E^*$. The resulting distance is at most $Ar\le R_p$. This proves the metric precision, including when unknown children never have fewer elements than their parent.

## 4. Paying only for children that expand the sumset

Work with a witness tree of root size at most $h$, whose root weight set lies in $t-H$. Use the common alphabet
$$
       \mathcal A=\{0\}\cup E^*\cup
            \{c z:z\in H-H,\ c\in\mathbb Z,\ |c|\le 2R\}.
$$
The following asymmetric form of [ODDWALKS Section 3](ODDWALKS.md) will be useful. If $X$ is a child's set and $Y$ is **any** nonempty finite set with
$$
                    |X+Y|\le h,\qquad |X+Y|\le 2^j |Y|,
$$
then every element of $X$ is a sum of at most $1+2^{j+1}b\le4b\,2^j$ letters. Indeed $X-X$ is covered by combinations of at most $2^{j+1}b$ generators from $X-X$ with coefficients between $-2$ and 2, using the argument there with $C=X-x_0$, $B=Y$. Only the growth relative to $Y$ is used. Each generator belongs to $H-H$ by descent of the difference sets, and Section 3 supplies the coefficient bound. No representative from $Y$ is needed.

For a node with size $p\le2^{j(j+1)/2}$ we claim that **some** representative costs at most
$$
                     F_j=4db\,(j+1)2^j
$$
letters. Use induction on $j\ge0$, the singleton and leaf cases being immediate. Call a child inexpensive at scale $j$ if some element costs at most $4b\,2^j$, and expensive otherwise. This is a distinction for counting only, independent of any efficient way of finding the representation.

Color the children small or large according to whether $|X|\le p/2^j$ or not. There is at least one monochromatic monomial. Evaluate the formal identity at the Boolean indicator of one color: one evaluation must be nonzero, so a monomial supported on that color exists. Constants have been removed. If this monomial is all large, each occurrence has a *different occurrence* in that monomial with a large set $Y$, possibly another copy of the same variable. Then $|X+Y|\le p<2^j|Y|$. Thus each is inexpensive. The sum costs at most $4db\,2^j$ letters.

Consider instead a pure small monomial. Take its occurrences individually and let $k$ of them be expensive. All inexpensive occurrences together cost at most $4db\,2^j$. If $k=0$ this finishes the step. If $k=1$ that occurrence is small, so its recursive cost is at most $F_{j-1}$.

If $k\ge2$, start with **any** one of the expensive sets $X$ and successively add the other $k-1$ expensive sets to the running sumset. For every partial sum, adding arbitrary fixed representatives from the remaining occurrences embeds a translate into $D$. Hence its size never exceeds $p$. On the other hand every added expensive set multiplies the size by **more than** $2^j$, by the asymmetric bound just proved. Therefore
$$
    |X|\le p\,2^{-j(k-1)}
         \le 2^{(j-k+1)(j-k+2)/2}.                                \tag{4}
$$
Here $k-1\le j$ since $|X|\ge1$, $p\le2^{j(j+1)/2}$ and $j\ge1$. The final inequality follows on subtracting $j(k-1)$ from the triangular number. We can start at each of the $k$ expensive sets. Thus **all** can be priced at the lower scale $j-k+1$. Their total cost is at most
$$
 k F_{j-k+1}
 \le 4db\,j\,2^j,
$$
using $k\le2^{k-1}$ and $j-k+2\le j$. The same last bound holds for the single expensive occurrence. Adding the inexpensive cost gives $F_j$. The selected sum belongs to $D$ by (1). This finishes the induction.

At the root, take $j=J$, pad with zeros and add one element of $H$. The bound on $|\mathcal A|$ proves (2). In particular the degree $d$ multiplies the letter budget only once here, regardless of path length. All arguments that use a partial sumset embedded in a parent would require a separate proof for cancellations **between** gates.

## 5. Reproduction and scope of checks

~~~bash
python3 -B gates.py | diff -u gates.log -
~~~

[Script](gates.py), [record](gates.log). The first test enumerates all Boolean flip functions with $P(0)=0$ on three through five variables, converts to multilinear polynomials by Möbius inversion and checks the formal translation. After discarding polys with a linear term it checks **every** hitting set of marks. The collapse uses only the edges justified by common derivative coefficients, a subgraph of the graph in Section 2. It checks mark provenance, even powers, the identity at each stage and strict degree descent. The cubic from [CANCELLATION](CANCELLATION.md) has its own test, including an equal-weight quotient check. The last routine verifies the scale arithmetic of (4) and the cost recurrence for $1\le j\le100$ at six degree caps. These checks do not enumerate all trees or prove the growth theorem.
