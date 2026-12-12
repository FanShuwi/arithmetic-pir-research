# Joint invariant corrections on a quotient fiber

All polynomials in this file are Boolean functions with their unique squarefree representatives over $\mathbb F_2$. Degree in designated variables is the largest number of distinct variables of that kind in a surviving monomial. Coefficients may be arbitrary functions of the remaining variables. In particular, overlapping multiplications cannot raise degree by more than the sum.

The point of this lemma is to keep *all* the points of one quotient fiber together. The independent coordinates on the fiber become part of the local identity. This is why the fixed-size certificates below can save positions in the pass. It is not obtained by using a smaller threshold for the independent ordered tests in [the earlier jet lemma](../pir-tensor-round/JETS.md).

## 1. Target and three finite identities

There are $d$ marked rows. Use independent point variables
$$
  x=(v_1,\ldots,v_d,\mu_1,\ldots,\mu_b)
$$
and row variables $Y_i\in\mathbb F_2^{d+b}$ for $1\le i\le d$. Write $B_i=Y_{i,i}$, using one-based indexing. We need an invariant $P$, unchanged by replacing any single $Y_i$ with $Y_i+x$, such that
$$
 P=\mu^{[b]}\prod_i B_i+E,\qquad \deg_x E\le b-q-1. \tag{1}
$$
A negative upper bound means zero. The accuracy parameter $q$ is an integer $\ge0$. Row degrees will be charged separately. An invariant for $b$ positions works with more positions by multiplying by the extra $\mu$'s and ignoring the corresponding row coordinates.

Here are three fixed finite lemmas. The coefficients, an exact ANF check and a second full truth-table check are supplied in [local](local/). These files are part of the proof. The existence claims below use exact identities, with no induction on the numerical data in the table.

| $d,b,q$ | Coefficients | Number of surviving terms by degree in $x$ | Maximum row degree (total over rows) |
|---|---|---|---|
| $2,3,0$ | [p20](local/p20.txt) | $35,36,1$ at $1,2,3$ | 4 |
| $2,5,1$ | [p21](local/p21.txt) | $210,380,895,1$ at $1,2,3,5$ | 6 |
| $3,4,0$ | [p30](local/p30.txt) | $8883,57777,52521,1$ at $1,2,3,4$ | 7 |

For reproducibility, each nonnegative integer is a monomial with $d+1$ consecutive masks of $b+d$ bits, least significant first, for $x,Y_1,\ldots,Y_d$, coordinate one at the low end of each mask. For p20 take the listed words. For p21 sum each word over the five rotations of the five $\mu$ coordinates, in **all** masks. For p30 sum over the three simultaneous rotations of the $v$ coordinates and row names, independently over three rotations of the first three $\mu$ coordinates, leaving the fourth $\mu$ fixed. In all cases use XOR including repeated words. The sole mask tuple at $x$-degree $\ge b-q$ is the lead term of (1). For each $i$, the following test gives the empty set.

```text
start with an empty parity set
for each surviving tuple (X, M_1,...,M_d):
    for each nonempty submask D of M_i:
        toggle (X OR D, M_1,..., M_i XOR D, ...,M_d)
```

This is the exact expansion of the difference under $Y_i\mapsto Y_i+x$. The empty submask cancels. OR implements squarefree multiplication even on a repeated position. Thus the table proves (1) and invariance for those three sets of parameters. [verify.py](local/verify.py) is a short complete implementation. [truth.cpp](local/truth.cpp) evaluates the polynomials on every input and checks each generator of the shift group by direct comparison. The largest case uses 28 input bits. The proof uses no solver at execution time.

## 2. One row, all accuracies

Take $d=1,b=2+2q$, $m=1+b$, and write $Y=Y_1$. With $v=x_1$, put
$$
 H=\sum_{\substack{S\subseteq[m]\\ |S|\ge (m+1)/2}}
               \prod_{j\in S}Y_j\prod_{j\notin S}(Y_j+x_j).
$$
Toggling $Y$ interchanges the two sets of slots. Since $m$ is odd, the difference is the sum for all $S$, namely $\prod_j x_j$. The same difference is obtained from $\mu^{[b]}B_1$. Adding them gives the invariant (1), because $\deg_x H\le(m-1)/2=b-q-1$. Row degree is at most $b+1$.

## 3. Shared spare positions

Suppose a first group of rows admits (1) for all accuracies $j\le q$ on $b_0+cj$ positions, and the rest for all accuracies $t\le q$ on $b_1+ct$. Then their union admits (1) at accuracy $q$ on only $b_0+b_1+cq$ positions. Here $c$ is a positive integer.

Use separate base positions and a **single common pool** of $cq$ positions. Denote the product of pool variables numbered $u+1,\ldots,v$ by $M_{u:v}$, with empty product one. Let $P_j$ be the first invariant using the first $cj$ pooled positions. Let $R_{q-j}$ be the second invariant using the remaining positions. Every local row takes the point coordinates for its own subproblem, including that subproblem's allocated pool positions, and ignores the others. All of the following summands are invariant under every full row shift. Put
$$
 D_0=P_0,\qquad D_j=P_j+M_{c(j-1):cj}P_{j-1}\quad (j\ge1),\qquad
 P=\sum_{j=0}^q D_j R_{q-j}. \tag{2}
$$
The two leading terms in $D_j$ cancel for $j>0$, giving $\deg_x D_j\le b_0+cj-j$. This holds for $j=0$ as well. Replacing $R_{q-j}$ by its leading term therefore changes $P$ by degree at most
$$
 b_0+cj-j+b_1+c(q-j)-(q-j)-1=b_0+b_1+cq-q-1.
$$
With that replacement the sum telescopes. Indeed
$\sum_j D_j M_{cj:cq}=P_q$.
The error in $P_q$ now also meets (1). The proof requires no disjointness across *different summands*. Within each product the pooled coordinates used by its two factors are disjoint. Allocating $cq$ new variables to each group separately would lose the improvement.

## 4. All row counts and precisions

The following sizes suffice. Larger sizes are always allowed.

* Two rows at $q=0,1$ use $b=3,5$ from the table. For $q\ge2$ combine two singletons by (2) with $c=2$ and base sizes two. This uses $4+2q\le3+3q$.
* Three rows at $q=0$ use four positions. At $q=1$ use (2) with a pair and a singleton, base sizes three and two, and $c=2$. The table for two rows at both accuracies is needed here. This uses seven positions. At $q\ge2$ use three singletons and $c=2$, giving $6+2q\le4+3q$.
* Partition $d$ rows into triples and at most one pair or singleton. Use (2) with $c=3$ between these groups. The resulting bound, including any padding, is
$$
                  b=\lceil 4d/3\rceil+3q. \tag{3}
$$

The total row degree is at most $b+d$. This holds for each base case. It is preserved by (2), since actual row groups are disjoint and the degree contributions add with the allocated pool widths. Products by unused point variables add no row degree. A group of zero rows needs just the exact product of its position variables.

Expansion and generation take $2^{O(d+b+1)}$ operations up to polynomial factors. To see this, expand the group recursion in a fixed left-to-right order. The allocations of the precision budget to successive groups are bounded by weak compositions of at most $q$ into at most $d$ parts, and each step has at most two choices from $D_j$. Inside a group of size at most three use at most $2^{O(1+j)}$ terms and work for precision $j$. The finite tables cost only an absolute factor per group. Their literal sizes make this a theoretical construction.

## 5. The zero indicator

We also need (1) with $\prod(1+\mu_j)$ in place of $\mu^{[b]}$. Expand it into squarefree monomials. Ignore the terms missing more than $q$ positions as their point degree is already at most $b-q-1$. For a monomial missing $p\le q$ positions, use (1) on the remaining $b-p$ positions at accuracy $q-p$. This fits by (3). The resulting error degree is at most $b-p-(q-p)-1=b-q-1$. Adding gives the claimed invariant with the same degree and asymptotic generation bounds. All statements permit arbitrary linear substitution for point coordinates and the *same* substitution in each referenced row, provided the required row shifts are respected.
