# Two local lists and one pure target

This note gives a way to rule out tensor constructions even when each summand may split the record label differently, the selected combinations depend on both queries, and the two answers need only work together. The finitary algebra lemma is independent of PIR. A fixed order version is enough for the main application. Quantitative bounds for varying order are included to indicate where they stop.

## 1. The local-list lemma

Let $k\ge2$, $V_1,\ldots,V_k$ finite dimensional over **any** field. A tensor with support $S$ belongs to $V_S=\bigotimes_{j\in S}V_j$. Multiplication on disjoint supports means tensor product with the labels restored to their original order. For $|S|\ge2$ its partition rank is the fewest terms, each a product across a nontrivial bipartition of $S$. The cut can change with the term. For $|S|=2$ this is ordinary matrix rank.

Each of two parties has its own list of at most $h$ products on $[k]$, each product using two nonempty proper disjoint supports. Write $A,B$ for the two lists. There is a rule taking **a list alone** to subspaces $W_j$ of the single factors $V_j$, with
$$
       \dim W_j \le [16(k+h+1)]^{40^k},                       \tag{1}
$$
such that
$$
 0\ne x_1\cdots x_k \in \operatorname{span}(A)+\operatorname{span}(B)
 \quad\Longrightarrow\quad
        x_j\in W_j(A)\ \text{or}\ x_j\in W_j(B)
        \quad\text{for some }j.                              \tag{2}
$$
In particular the conclusion uses the **union**, not the sum of the two spaces in a factor. The lists can share high-rank tensors, have hidden dependencies and use incompatible cuts. Exceptional spaces chosen after seeing both lists would not suffice here.

For $k=2$, choose the two spans of the displayed factors at each list. If $x_1$ is outside the first span of $A$, take a functional killing that span but nonzero on $x_1$. Contracting forces $x_2$ into the second span of $B$. In fact these two exceptional spaces alone suffice.

## 2. Three legs, directly

Here is a smaller bound and an illustration of the issue that appears with different cuts. Write each term as a single vector times a matrix. At each leg $j$ and each list $A$, take the span $U_j(A)$ of the displayed single vectors there. In the span of the accompanying matrices on the other two legs, take a basis of the span of all matrices of rank at most $2h+1$, choosing the basis from those matrices. Add **their** column and row spaces to the exceptional spaces of the corresponding other legs. Include the $U_j(A)$ in $W_j(A)$ too. The dimension cost per leg is at most $h+h(2h+1)$. Do this independently at $B$.

In the identity for the target, group terms having singleton $j$ at $A$. Contract them by any functional on leg $j$ killing $U_j(B)$. The resulting matrix has rank at most $2h+1$: all remaining terms on the two legs are rank at most one, including the pure target. It therefore belongs to the product of the two precomputed exceptional spaces at $A$. The same description applies to any functional killing $U_j(A)\cap U_j(B)$, because every such functional is a sum of functionals killing $U_j(A)$ and $U_j(B)$ respectively.

Pass at each leg to the quotient by $U_j(A)\cap U_j(B)$. What remains from $A$ is in the product of its three projected exceptional spaces, and likewise for $B$. A pure target with every $x_j$ outside each separate exceptional space retains this property in the quotients. Kill the first product on leg 1 and the second on leg 2 while keeping the target nonzero. This proves (2) for three legs. The quotient in this *proof* may use both lists; the choices of exceptional spaces do not.

## 3. Local preprocessing in general

We give the general proof because a fixed bipartition can miss all of the savings claimed by a sum of tensor constructions on different cuts.

At each list start a library with the factors of its products. For $j=k-1,k-2,\ldots,2$ let the current bound be $H=H_j$, where $H_{k-1}=16(k+h+1)$ and
$$
                   H_{j-1}=H_j^{10(1+\lfloor k/j\rfloor)} .
$$
For every support $S$ of size $j$ use the current local span $L_S$. Take a basis of
$$
      \operatorname{span}\{f\in L_S:\operatorname{pr}(f)\le H^2\}
$$
from the displayed set. Fix a decomposition of each basis member into at most $H^2$ products and put their factors into the same local library at smaller supports. These choices may be arbitrary but are made without seeing the opposite list or the target. At the end $W_i$ is the span of all singleton entries at $i$. The library size at each stage is at most $H$, since one step adds at most $2H^3$ entries to either library. The exponent in (1) follows from
$$
 \prod_{j=2}^{k-1}10(1+\lfloor k/j\rfloor)
 \le 10^k\prod_{j=1}^k(1+k/j)
 =10^k\binom{2k}k\le40^k.
$$

## 4. Making the high factors formal

Assume a linear identity as on the left of (2), with the pure tensor moved to the same side. Begin with actual tensors. We will turn it into an identity in a polynomial ring. Variables introduced on support $S$ have multidegree $\mathbf 1_S$ in $\mathbb N^k$. Each expression is homogeneous with squarefree multidegree. At intermediate steps, coefficients of formal monomials are *actual* tensors on the complementary support. There are no variables of full support. The operations in this section are for the proof and can use both lists.

Process arities $j=k-1,\ldots,2$. At the start of a step the total number of product terms in the identity is at most $H=H_j$. A product consists of formal variables already introduced and actual factors of arity at most $j$, all on disjoint supports. Keep track of occurrences from the two local libraries separately from other, auxiliary factors. For each $|S|=j$ take the joint space $M_S$ spanned by all current factors there including the local lists. We maintain that the total dimension of these spans is at most $H$. Set
$$
 K_S=\operatorname{span}\{f\in M_S:\operatorname{pr}(f)\le H\},\qquad
 \pi_S:M_S\to M_S/K_S.
$$
Every element of $K_S$ has partition rank at most $H^2$ by taking a basis from the generators. In particular every member of $K_S$ belonging to a local span has a decomposition using the lower entries of that **same** library by Section 3. This is the reason for the two different cutoffs $H$ and $H^2$.

**Substitution claim.** In the current identity one can replace every actual factor $f$ of arity $j$ on $S$ by
$$
                f+\sum_b \pi_S(f)_b Z_{S,b},                  \tag{3}
$$
with a fresh list of independent formal variables for a basis of each quotient. To see this, fix one coefficient identity on the remaining actual tensor legs. Differentiate formally in the sense of extracting the term with one new variable on $S$. For a product of linear functionals on the remaining legs outside $S$, contract the *old* identity. Products containing an actual factor on $S$ give a single combination of such factors. Every other product splits on $S$ into at least two parts, since no active factor can contain $S$ strictly. The use of a product of functionals matters here. Consequently that single combination has partition rank at most the number of old terms, at most $H$. Its image by $\pi_S$ vanishes. Product functionals span the dual, so the coefficient in question vanishes as an actual tensor identity. This new identity still has at most $H$ terms and uses the original factors on a smaller set of legs. Apply the same reasoning for any further disjoint $j$-supports. This covers every coefficient of (3) and proves the claim without assuming independence of products after expanding small factors.

Choose a linear section $s_S$ of $\pi_S$. Translate the new variables by subtracting the actual representatives $s_S(e_b)$. This preserves a zero identity by ordinary multilinear expansion. Each $f$ is now replaced by
$$
             \sum_b\pi_S(f)_b Z_{S,b}
                      +\big(f-s_S\pi_S(f)\big).              \tag{4}
$$
Only the parenthesized element needs expansion into factors of smaller arity.

Here are the bookkeeping details ensuring a **local** conclusion. In each of the two local spans separately, choose a basis adapted to the kernel of $\pi_S$ on that span. Express local factors linearly in that basis. A local kernel member in (4) is expanded entirely in the smaller local library, using at most $H$ precomputed basis members with at most $H^2$ products each. For each complementary basis vector keep its entire expression (4) as a *marker* for that list. Its leading linear part in the variables of support $S$ is independent of the other such leading parts of that list. Its remaining tensor, of rank at most $H^2$, may use arbitrary auxiliary factors. They occur inside the definition of this marker. They are not new generators available to that list. General auxiliary factors in other expressions can be handled directly by (4). Use a fixed substitution for each tagged factor throughout, so repeated appearances of a marker still denote the same expression. The adaptation of bases can depend on both lists. The lower local libraries and thus the exceptional spaces have already been fixed.

For the size bound, in expanding the identity there are at most $H$ basis choices per replaced local factor, each giving at most $H^3+H$ terms. A factor contributes at most $H^5$ new terms, and at most $\lfloor k/j\rfloor$ factors per product are replaced. The local libraries, auxiliary factors introduced by at most $3H$ basis or auxiliary choices with $2H^2$ lower factors each, and the remaining term lists fit in $H_{j-1}$. One may include unused local basis choices. Equivalently, maintain a bound $H$ on the sum of the two library sizes, the number of different auxiliary entries and the number of expanded terms, counting the target among the latter. The same recurrence dominates their sum. This justifies using the stated thresholds throughout.

At arity one express all actual vectors on each leg (including the target factor) in a basis, using independent variables for basis vectors. Equality of tensors is exactly equality of these formal polynomials. Hence we now have
$$
           x_1\cdots x_k=P+Q,\quad P\in\mathcal A,\quad Q\in\mathcal B, \tag{5}
$$
where $\mathcal A,\mathcal B$ are subalgebras generated respectively by their local singleton spans and markers. Every marker of support $S$ is a linear form in the new variables on $S$ plus a polynomial on strictly smaller supports, still of multidegree $\mathbf 1_S$. At each support the leading linear forms are independent **within each list**. This includes singleton generators after taking bases. The terms $P,Q$ still come from products of local generators. A marker need not be a function that either server can compute, and none is used as a new message.

## 5. Elimination in the polynomial ring

The leading independence makes each local set of generators algebraically independent: extend the leading forms to a basis at each support, and change variables in increasing order of arity, an invertible triangular substitution. For an element of squarefree multidegree expressed in a local algebra, the largest variable arity on which it depends equals the largest generator arity actually used in this expression. Indeed, at that largest arity the expression is linear in the generators on a fixed support, and a nonzero coefficient cannot disappear under the independent leading forms. Products on disjoint supports of the same arity do not affect this argument.

If the two algebras have a common nonconstant homogeneous element of squarefree multidegree, take one $w$ of least positive support size. Differentiate in a joint variable of largest arity actually present in $w$ and on which it depends. The derivative is nonzero, also in characteristic two because it is a coefficient of a multiaffine expression. By the preceding observation the derivative belongs to both algebras: it differentiates only the leading linear forms of generators of that arity. By minimality it is constant. Hence $w$ has a nonzero leading linear part at its **entire** support. On each side replace one generator there by $w$, completing its leading form to a local basis change. On the joint variables make the same triangular change and then set the common variable $w$ to zero. The remaining leading forms are still independent on each side in the quotient. Singleton spans are unchanged unless $w$ has singleton support, in which case we quotient that leg by a common line. Any $x_j$ outside each local singleton span stays nonzero and outside each image.

Repeat, removing one variable at a time. In the remaining polynomial ring there is no nonconstant common element of squarefree multidegree. If $P$ or $Q$ in (5) uses any higher variable, differentiate (5) in a variable of maximal such arity with a nonzero derivative on one side. The left derivative vanishes, so the derivatives on the right are negatives of one another. This produces a nonzero common element of positive squarefree multidegree, since all generators are on proper supports. This is impossible. We are left with $P,Q$ in the products of their respective singleton spans. Kill the first product in leg 1 and the other in leg 2, retaining a pure target with all factors outside their separate spans. This contradicts (5) and proves (2). $\square$
