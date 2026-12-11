# Finite dyadic certificates and lower bounds for the two matrix ranks

Let the row and column labels be the same subset of the Boolean cube, of size $M$. Write $K=1+n+\binom n2$. A certificate has Boolean quadratics $q_z$ (degree at most two, including affine terms), $H_{xz}=(-1)^{q_z(x)}$ and
$$
I=L+H\circ R.
$$
The following lower bounds apply even if $L,R$ are arbitrary matrices subject to the stated rank bounds. They concern this particular two-bank equation. A protocol using general query-dependent answers need not have this form.

The companion [FLATS.md](FLATS.md) proves the support-independent polynomial rank lower bound on the full cube, its extension to dense subsets, and the generalization to several jointly cancelling phases.

## Exact upper certificates

Partition the labels into $t$ sets on each of which the degree-at-most-two evaluation vectors are linearly independent over $\mathbb F_2$. For each $z$, choose $q_z$ interpolating its indicator on its set. Write $A_{xz}=1$ if $x,z$ are in the same set, and zero otherwise. Then $A-H\circ A=2I$ over the integers and $A$ has rank $t$. At $n=5$ the two sets are the radius-two balls centered at all zeros and all ones. At $n=6$ the script includes a partition of sizes $22,21,21$. It interpolates the polynomials by elimination and checks every ordered pair over the integers.

## One arbitrary bank of rank one

Over every field of odd characteristic, if one bank has rank one and the other has rank at most $w$, where $w\ge1$, then
$$
M\le K+1+2^{w-1}+3w. \tag{1}
$$

Assume the first bank has rank one. Its zero rows force independent singleton rows in the second bank, so there are at most $w$ of them. The same holds for the zero columns. Delete all such matched row/column indices, losing at most $2w$ labels. By diagonal scalings, the rank-one matrix becomes all ones and the left-hand side becomes a diagonal matrix with nonzero diagonal. All off-diagonal entries in the second matrix now equal $+1$ or $-1$. If its rank is zero, the remaining matrix has size at most one. Otherwise choose $r\le w$ pivot columns spanning its columns and remove their labels from the *row domain for the following argument*, losing at most $w$ more elements. The row vector on the pivots is a sign vector. Split it into the sign of its first coordinate, written $(-1)^{f(x)}$, and its normalized type $t(x)$. There are at most $2^{r-1}$ types. Every column of the second bank is the common row sign times a scalar function of the type.

For each target $z$ in the retained row set, the cancellation on $x\ne z$ fixes $q_z(x)+f(x)$ to a type function there. Its value on a type with an off-diagonal witness is determined because the column scalar on that type is a sign. If the type containing $z$ has such a witness, the same relation at $z$ would give zero on the diagonal, which is forbidden. Thus the diagonal differs by one bit. If the type containing $z$ is a singleton, freely define the type function there to make this relation hold. Hence $e_z=q_z+f+g_z\circ t$ on the retained row set for every such $z$. These unit vectors span the entire coordinate space; the three spaces on the right have total dimension at most $K+1+2^{w-1}$ over $\mathbb F_2$. Restoring the deleted labels gives (1). For a rank-one second bank, entrywise multiply the equation by $H$ and row-scale by the signs on the diagonal to exchange the banks.

At $n=5$, (1) rules out $1+2$ and $1+3$ in both orders because its respective upper bounds on $M$ are 25 and 30. A bank of rank zero requires rank $M$ in the other. Thus total rank four is optimal on 32 labels, and $2+2$ is the only ordered pair attaining four.

## Two arbitrary rank-two banks over $\mathbb F_3$

On the full $n$-cube, if neither bank has a zero row or column and both ranks are at most two, then
$$
2^n\le 16+2K. \tag{2}
$$

Take rank factorizations padded up to dimension two. All row and column factors are nonzero. The pair of projective directions of the two column factors gives at most $4^2=16$ column classes $C$ because the projective line over $\mathbb F_3$ has four points. On each class with at least two columns, the row null set in the first bank is independent of which column in the class is chosen, and likewise for the second bank. The two null sets must be equal since each row is off-diagonal in at least one column in the class. Denote their common value by $E_C$. No element of $C$ lies in $E_C$ since the diagonal entries of the sum are nonzero. Distinct classes with at least two columns have disjoint $E_C$: the nonzero factors of a row can annihilate just one projective direction in each bank. Put $E_C=\varnothing$ for singleton classes.

For columns $z,z'$ in one common repeated class, their first-bank columns are proportional and their second-bank columns are proportional. Both scalars belong to $\{+1,-1\}$. On the complement of $E_C$, both banks are nonzero. There the off-diagonal equation uniquely fixes the sign and the diagonal must reverse that sign. Consequently
$$
q_z+q_{z'}+\epsilon_{z,z'}=e_z+e_{z'}
\quad\text{on } \mathbb F_2^n\setminus E_C
$$
for a constant bit $\epsilon_{z,z'}$. Fix $z'\in C$. The resulting $|C|-1$ quadratics are independent by restriction to $C$, and are supported in $C\cup E_C$.

For every subset $U$ of the full cube, the binary quadratic code shortened to $U$, meaning the quadratics supported entirely on $U$, has dimension at most $K|U|/2^n$. Indeed the weight-at-most-two points form an information set of size $K$ by triangular interpolation. Every translate is again an information set since translation preserves degree. Restriction to each such translate $T$ is injective on the shortened subcode, giving dimension at most $|T\cap U|$. Average over translates. Apply the bound with $U=C\cup E_C$ and sum over all classes. The left side sums $|C|-1$ to at least $2^n-16$; the total sizes of the $U$'s are at most $2\cdot 2^n$. This gives (2).

If either bank has a zero row at $z$, the corresponding partner row is a nonzero singleton at column $z$. Projecting its row space away from column $z$ lowers the partner rank by at least one. Deleting row $z$ as well cannot increase it. A zero column is analogous. The remaining $2^n-1$ matched indices are ruled out by (1) with $w=2$ whenever $2^n-1>K+9$. For every $n\ge6$, both this inequality and $2^n>16+2K$ hold. In particular $2+2$ is impossible on 64 records over $\mathbb F_3$, for unrestricted choices of $L,R,q_z$ in this equation. The dyadic certificate above attains padded width three on 64 records. It follows that padded width three is necessary and sufficient there over the odd-field family including $\mathbb F_3$.

## A degree-eight obstruction when the off-diagonal is dense

Write $N=2^n$, $r=\mathrm{rank}(L)$, $s=\mathrm{rank}(R)$, $n\ge3$, and assume all off-diagonal entries of both banks are nonzero. For any affine 3-flat $T$ of row labels define a vector of length $N$ by
$$
v_T(z)=\prod_{x\in T}L_{xz}-\prod_{x\in T}R_{xz}.
$$
The product of the eight column signs is one since third differences of Boolean quadratics vanish. For $z\notin T$ all eight off-diagonal equations give $v_T(z)=0$. For $z\in T$, substituting the other seven equations and using the diagonal equality gives precisely
$$
v_T(z)=-H_{zz}\prod_{x\in T\setminus\{z\}}R_{xz}.
$$
This is nonzero by hypothesis. Tile the cube by translates of one fixed dimension-three linear subspace. The resulting $N/8$ vectors have disjoint nonempty supports. On the other hand, the eight-fold entrywise products of arbitrary rows of $L$ span a space of dimension at most $\binom{r+7}{8}$, by expanding products using a row basis and counting commutative monomials. The corresponding bound for $R$ gives
$$
N/8\le\binom{r+7}{8}+\binom{s+7}{8}.
$$
The same bound with $N/8$ replaced by the size of any family of disjoint flats applies when each chosen flat contains at least one target whose other seven entries in the flat are nonzero. The block interpolation certificates exploit shared zeros; the displayed dense-case bound by itself imposes no lower bound on their size.

## Reproduction

Run `python3 check.py` and `python3 flat_graph_check.py` from this directory. Both scripts use only the Python standard library.
