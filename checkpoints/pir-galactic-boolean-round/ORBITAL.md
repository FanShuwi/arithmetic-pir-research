# When permuting the relations on a set suffices for private retrieval

All logs in the bounds are binary. This is a sufficient condition for an upper bound, a converse for a *specified representation*, and a finite test. It gives a group-theoretic extremal problem with a known superpolynomial example. No new order of communication for general PIR follows yet.

## 1. A permutation, two local values, one image of a color

On a set $\Omega$ of $M\ge2$ points let $K$ be a transitive permutation group. Give each orbit on **ordered pairs** its own color. Write $\gamma(x,y)$ for the color and $\mathcal C$ for the set of $k$ colors. Each relation has the same positive row sum everywhere, the same positive column sum everywhere, and these sums are equal by counting. In particular $k\le M$. We take $K$ to be **2-closed**, i.e. all point permutations preserving every color separately. Replacing a transitive group by this larger group leaves its colors unchanged.

Let $Q$ consist of the color permutations $q$ for which some point permutation $\pi$ satisfies

$$
                \gamma(\pi x,\pi y)=q(\gamma(x,y))\qquad(x,y\in\Omega).
$$

Then $Q=N_{\mathrm{Sym}(\Omega)}(K)/K$ as a permutation group on $\mathcal C$. A normalizer element permutes the orbits. Conversely a lift conjugates the common color stabilizer to itself. This is about permutations **realized on the points**, not just automorphisms of the intersection numbers. Put $J=|Q|$.

Form the Boolean matrix with rows $q\in Q$ and columns $(c,S)$ for $c\in\mathcal C$, $S\subseteq\mathcal C$, entry $[q(c)\in S]$. Let $d$ be the largest number of columns on which all Boolean patterns occur (shattering dimension).

**Proposition.** There is ordinary simultaneous two-server PIR for $d$ arbitrary bits with zero error, perfect privacy and widths $(m,m,m,m)$ where $m=\lceil\log M\rceil$. Moreover
$$
 \frac{\log J}{\log(1+k\lceil\log k\rceil)}\le d\le\log J.              \tag{1}
$$
The lower bound can be strengthened to $\lfloor\log_p|E|\rfloor\lfloor\log p\rfloor$ for any elementary abelian $p$-subgroup $E\le Q$ and to $\frac12\log |A|$ for any abelian subgroup $A\le Q$.

**Proof.** Fix witnessing columns $(c_i,S_i)$. For each database $X$, choose the first row giving its pattern and the first lift $\pi_X$ in public orders. To read $i$, choose a uniform pair of color $c_i$ and send one point to each server. Each returns its image under $\pi_X$. Apply $\gamma$ to the ordered replies, then test membership in $S_i$. The two marginals are uniform on points. For each fixed database the entire view, including preprocessing and reply, at either server has the same law at every index. One can also fix a perfect matching in each relation and sample just one uniform point. Such a matching exists by the regular bipartite degree count and Hall's theorem.

The upper bound counts rows. For the lower bound, restrict the columns to the $\lceil\log k\rceil$ digits of the name of each color image. These $L=k\lceil\log k\rceil$ columns separate the $J$ rows. A family of binary strings on $L$ coordinates shattering at most $d$ has at most $\sum_{j\le d}\binom Lj\le (1+L)^d$ members. For completeness split at the last coordinate, use the union and intersection of the projected families, and induct. The intersection shatters at most $d-1$ because the omitted coordinate can be restored with either value. This proves (1).

For the abelian assertion take $A_0=A$, successively choose a color $c_i$ moved by $A_{i-1}$, and set $A_i=A_{i-1}\cap A_{c_i}$, using the stabilizer in $A$. Stop at the identity. Given earlier images, the possible next images form a translate of $A_{i-1}c_i$. By commutation it is one orbit of $A_{i-1}$, of size $r_i=[A_{i-1}:A_i]$. Label each such orbit independently with all strings of length $\lfloor\log r_i\rfloor$, using repetitions as necessary. The label can be read without knowing the earlier images. Arbitrary successive labels are feasible by induction. The dimensions sum to at least half the sum of the logs, and at least $\log_p|E|\lfloor\log p\rfloor$ for $E$. In particular an elementary abelian 2-subgroup gives **all** of its independent bits. Its lifts need neither commute nor have order two. $\square$

For any family required to encode the database solely by a row of this matrix and to read each bit by a fixed column, $d$ is also necessary. If only the row is available and arbitrary randomized accesses to it are allowed, then for a uniform database and average bit error $\epsilon\le1/2$ one still needs
$$
                    (1-h_2(\epsilon))N\le\log J .
$$
Indeed the row has at most $\log J$ bits of entropy. Bound conditional bit entropies by binary prediction error and use concavity. This includes a randomized row selected independently of the target. The qualification about access matters. Further information in a point lift need not be determined by the color permutation.

**Resource accounting.** All public choices can be made by finite search using the input coloring. For example, enumerate $M!$ point permutations with $O(M^2)$ color tests per permutation, keep one lift per image, enumerate column choices, and check rows. Even exhaustive search for a coloring is possible at fixed $M$. None of these tables depend on the actual database. Each server can store the selected permutation in $Mm$ bits after preprocessing, do a lookup per request, or recompute it. No lift or advice about $X$ goes to the client beforehand. The client can use public matching and color tables of $O(M^2m)$ bits plus the selected tests of $O(d(k+m))$ bits. The chosen protocol costs exactly $4m$ bits, including uploads. Uniform rejection from $m$ bits for a point takes fewer than two trials in expectation and changes no traffic. For a fixed-time variant reduce an $(m+h)$-bit integer modulo $M$. The distance to uniform is at most $2^{-h}$, the TV between any two full views at either role is at most $2^{1-h}$, and the chosen edge is always correct. Choosing $h\ge1+t\log N$ suffices for $N^{-t}$. Randomness and local work can be very large.

## 2. A converse construction from a short existing protocol

Consider arbitrary maps $F_X:\mathbb F_2^u\to\mathbb F_2^b$, fixed shifts $v_i$ and controls $\beta_i$, satisfying
$$
         \beta_i\cdot(F_X(r+v_i)+F_X(r))=X_i\qquad\text{for every }r,X,i.   \tag{2}
$$
Linearity in the database is unnecessary. The $v_i$ and $\beta_i$ can be assumed to span their respective spaces. Restrict $r$ to the first span and retain a basis of measurements for the second. No $v_i$ or $\beta_i$ can vanish.

On $\Omega=\mathbb F_2^u\times\mathbb F_2^b$ take the common point stabilizer of the following **relations** (each relation is preserved setwise):
$$
  R_{i,c}=\{((r,y),(r+v_i,z)):\ \beta_i\cdot(y+z)=c\},\qquad c=0,1.        \tag{3}
$$
Relations are allowed to overlap. The stabilizer $K$ contains all translations, hence is transitive. It is 2-closed because each relation is a union of its orbitals. The shear $\pi_X:(r,y)\mapsto(r,y+F_X(r))$ interchanges the two relations for $i$ exactly when $X_i=1$. Hence $\pi_X$ normalizes $K$. Products of these shears are again shears and the kernel of their action on the displayed relations is their intersection with $K$. The resulting subgroup of $Q$ is elementary abelian of dimension exactly $N$.

Here is the full calculation for this family. Write $S_f$ for a shear and $\Delta_v f(r)=f(r+v)+f(r)$. Define
$$
 W=\{f:\beta_i\cdot\Delta_{v_i}f=0\ \forall i\},\qquad
 V=\{f:\beta_i\cdot\Delta_{v_i}f\text{ is constant in }r\ \forall i\}.
$$
For a point permutation preserving (3), the first output coordinate at $(r+v_i,z)$ is the first at $(r,y)$ plus $v_i$, for every $y,z$. It therefore depends only on the base point and, by spanning, is $r+t$ for a fixed $t$. For fixed $i,r$, the control $\beta_i$ evaluated on the change to the second coordinate is independent of $y$ by the same pair test. The controls span, so the change itself is independent of $y$. Thus
$$
 K=\{(r,y)\mapsto(r+t,y+w(r)):\ t\in\mathbb F_2^u,\ w\in W\}.
$$
In particular it is a 2-group. Conjugating the base translations shows that $S_f$ normalizes $K$ exactly when every $\Delta_t f\in W$, equivalently $f\in V$. Consequently its entire shear contribution to $Q$ is precisely $V/W$. In general a basis of the coordinate tests on this quotient gives (2) for $\dim(V/W)$ independent bits. Under (2) this dimension is $N$.

Let $T$ consist of all point translations. For $f\in V$ the regular subgroup $S_f T S_f^{-1}$ lies in $K$. Two such subgroups are conjugate **inside** $K$ exactly when their functions differ by $W$ plus an affine map. In fact $S_h$ normalizes $T$ just when $\Delta_t h$ is constant for every $t$, equivalently $h$ is affine. A conjugator in $K$ supplies a shear from $W$ and a base translation. Translating $f$ changes it by an element of $W$ and translations themselves normalize $T$. These observations prove both implications. Hence under (2) these conjugates alone give exactly
$$
       2^{N-\operatorname{rank}\{\beta_i\otimes v_i\}}                  \tag{4}
$$
distinct $K$-conjugacy classes. The exponent subtracts the rank of the map $L\mapsto(\beta_i\cdot Lv_i)_i$.

For a small instance take $u=b=3$, $v=\beta$ running over all seven nonzero vectors. Linear maps supply all evaluations of the six nonconstant squarefree monomials of degree at most two. The additional shear with
$$
              f(r)=(r_2r_3,r_1r_3,r_1r_2)
$$
gives $v\cdot\Delta_v f=v_1v_2v_3$. The seven monomials are independent on the punctured cube (they vanish at the omitted zero). There are two classes in (4).

Section 4 of [the shared-stage upper bound](../pir-shared-stage-round/UPPER.md) gives (2) literally. Take $v_i=(i^S)_S$, $F_X(r)$ the vector of polynomial coefficients returned at $r$, and $\beta_i$ the vector evaluating them at $i$. For $N=2^n$ the two dictionaries use linearly independent monomials on the full cube. With $a=\lceil\log(n+2)\rceil$ this exhibits arbitrarily large $M=2^{u+b}$ with
$$
          \log\log M=a^2-3a\log a+O(a),
\quad \mathrm{rank}_2(Q)\ge N,\qquad
 \#\{\text{classes in (4)}\}\ge 2^{N-ub}.
$$
Here $\mathrm{rank}_2$ means the maximum dimension of an elementary abelian 2-subgroup. In particular $\log J$ grows faster than every fixed power of $\log M$ along these examples. This is a consequence of the existing PIR bound. Passing back via (1) does not improve that bound. For (2) itself the original widths $(u,u,b,b)$ are cheaper than relaying point images.

More generally, if a regular $T\le K$ is present, the normalizer of $K$ acts on the $K$-conjugacy classes of regular subgroups. The stabilizer of the class of $T$, modulo $K$, has order at most $|\mathrm{Aut}(T)|\le M^{\log M}$. Indeed one may adjust by $K$ to normalize $T$. A normalizer element fixing the identity point acts by a group automorphism, and at most $\log M$ generators are needed by repeated subgroup doubling. Thus the orbit of this class has size at least $J/M^{\log M}$. In particular, insisting that every color permutation lift to a map normalizing this one $T$ forces $\log J\le(\log M)^2$. The class count concerns the entire relational structure. It implies no analogous count for a single uncolored Cayley graph.

**Search target.** In this approach a family with $\log J\ge N\log(1+M\lceil\log M\rceil)$ suffices for $N$ bits. An elementary abelian subgroup of order $2^N$ already suffices. Seeking $\log\log M=o((\log\log N)^2)$ is therefore meaningful even without an explicit fast algorithm for the lifts. Searching only regular groups $K=T$, or only changes of generators of a single regular subgroup, fails by the preceding bound. The two-layer shears alone rephrase (2). Outside those hypotheses a large normalizer quotient need not arise from that type of identity.

## 3. A nonlinear choice of lift and an exact eight-point capacity

For $K$ the translations on $\mathbb F_2^m$, the color is the difference vector and $Q=\mathrm{GL}(m,2)$. Store $m(m-1)$ arbitrary binary entries off the diagonal of a square matrix. There is always a diagonal completion giving an invertible matrix. Its determinant as a multilinear polynomial in the diagonal bits contains their full product with coefficient one, so its sum over all diagonal choices is one modulo two. Choose any such completion independently for each database. The image of color $e_j$ gives the entire $j$th column. Thus
$$
                       m(m-1)\le d\le\log|\mathrm{GL}(m,2)|<m^2 .
$$
This is close to the row entropy, even though arbitrary completions need not form a group. For this particular example the off-diagonal protocol works without invertibility as well. The point here is to measure the precise restriction in Section 1.

**Claim.** For $m=3$ the value is six, even with *arbitrary* subsets in the tests. The order $168$ would permit seven by counting.

Suppose seven tests were shattered. Each bit takes either value at least 64 times on the 168 rows. The zero input is fixed. On each nonzero input the seven images occur 24 times each, so after possibly complementing a test its accepting set has size three on the nonzero points. Two tests cannot use the same input, since each joint result must occur at least 32 times, requiring at least two images in each of four disjoint cells. Thus every nonzero point is used once.

For distinct inputs with accepting triples $A,B$ the number accepting both is $4(9-|A\cap B|)$, since the two images are uniform ordered distinct nonzero points. Thus $|A\cap B|\le1$. The seven triples account for $7\binom32=\binom72$ different pairs. Each point occurs three times by counting its six partners. Therefore every two triples meet once (each triple already meets six others), and each pair of tests accepts jointly exactly 32 times. Each further test must split those 32 rows exactly in half.

Fix two inputs $i,j$ and write
$$
 t(C)=\#\{(x,y)\in A\times B:x+y\in C\}.
$$
For the third input $i+j$ this split requires $4t(C)=16$. For an input independent of the first two, the eight possible pairs $x\ne y$ each allow one completion per third image outside $\{x,y,x+y\}$. From $8\cdot3$ possibilities we lose $t(C)$ and the incidences $x\in C$ and $y\in C$. The latter total four if $C$ contains the unique point of $A\cap B$, and six otherwise. Thus $t(C)=4$ or $2$, respectively. At most one of the other five triples contains that intersection point. Including the sum input, the five $t(C)$ therefore total at most $4+4+3\cdot2=14$.

On the other hand the sum over **all seven** triples is $8\cdot3=24$. Each of $t(A),t(B)$ is at most four. For $t(A)$ count ordered pairs of distinct members of $A$ whose sum belongs to $B$. If $A$ is a line of the binary plane the three unordered sums form $A$ itself. Otherwise they form three distinct points outside $A$, only two of which can belong to $B$ since $B$ meets $A$. The proof for $t(B)$ is identical. So the remaining five contribute at least 16, a contradiction.

[orbital.py](orbital.py) checks the diagonal completions through $m=4$ and independently tests all seven-bit candidates surviving the pair condition at $m=3$. There are 30 labeled triple systems and $30\cdot7!/168=900$ assignments after changing the input basis. Place the first two triples at 1 and 2 in binary names, choose which goes at 3, put the first unused triple at 4, then permute the rest. All three chosen basis inputs are independent. At most 114 patterns occur.

## 4. Testing all small Schurian schemes in the published census

I used the correspondence and data of [Lansdown, Theorem 1.1 and Corollary 1.2](https://arxiv.org/abs/2206.08663v2). The enumeration of schemes belongs to that source. [schemes.py](schemes.py) computes **different statistics** on its relation matrices. The full [log](schemes.log) has the following fields in order.

* Degree, number of listed schemes, largest $J$, first one-based data line reaching that order.
* Maximum elementary abelian two-rank of $Q$, number reaching it, how many of these have $k<M$ (nonthin), first line reaching the maximum rank.

| $M$ | schemes | largest $J$ | largest two-rank | attaining | nonthin among those |
|---:|---:|---:|---:|---:|---:|
| 8 | 21 | 168 | 2 | 9 | 4 |
| 16 | 206 | 20160 | 4 | 17 | 10 |
| 24 | 669 | 336 | 4 | 4 | 4 |
| 25 | 32 | 480 | 3 | 1 | 1 |
| 32 | 4261 | 9999360 | 6 | 95 | 74 |
| 48 | 15305 | 40320 | 6 | 7 | 7 |

The two maxima in a row need not come from the same scheme. These are not maxima for arbitrary decoding, much less for PIR.

For a check on the nonthin maximum at 25 take differences on $\mathbb F_5^2$ modulo sign, the orbitals of translations and simultaneous negation. There are 13 colors. On points take the linear maps
$$
           (x,y)\mapsto(2x,-2y),\qquad(y,-x),\qquad(2x,2y).
$$
Their squares are $-I$. The first two anticommute and the third commutes with both. Modulo simultaneous sign their eight products are distinct, so their actions on the colors give three independent involutions. Indeed a linear map fixing all signed vectors is scalar $\pm I$ by testing a basis and its sum. The lifts of the first two involutions do not commute. The [small check](orbital.log) finds three decodable tests and verifies all 600 bit reads using matchings. Among regular groups of order 25, the cyclic one's automorphism group has 2-rank one, and commuting involutions on $\mathbb F_5^2$ are simultaneously diagonalizable, giving at most two. Looking only at regular examples would have missed the maximum of this statistic.

**Algorithm.** Use an undirected vertex-colored graph with four types. Tie the left and right copies of each point by an edge. Add a vertex per ordered pair joined to the left first endpoint, right second endpoint and the vertex for its color. Type-preserving graph automorphisms act identically on both copies and bijectively on the ordered-pair vertices as forced by the two endpoints. Thus their images on color vertices give exactly $Q$. Take the images of the BLISS generators, test each against the matrix, and compute the group order. For the two-rank every elementary abelian subgroup is conjugate into a chosen Sylow 2-subgroup. Form the graph of elements there squaring to one, **including the identity**, with distinct elements adjacent when they commute. A clique generates an elementary abelian subgroup, itself a clique, so the clique number is $2^{\mathrm{rank}_2(Q)}$. The script uses exact branching with a pivot. It can skip ranks strictly below the current maximum by bounding them by the 2-adic order of $J$ and the sum of $\lfloor |O|/2\rfloor$ over $Q$-orbits $O$. For the latter bound a faithful elementary abelian action embeds into the product of its images on its own orbits. Each nontrivial such image is regular of degree $2^r$ and $r\le 2^{r-1}$. Refinement only decreases the sum.

**Reproduction.** The standard-library check has no network dependency. The complete census is a separate test using Python 3.11+, curl, python-igraph, SymPy and about 187 MB of input. The script downloads the raw data only when missing, validates the file sizes and published MD5 values from [the manifest](schemes-manifest.txt), and parses matrix entries as integers. It does not execute the GAP data. The data were supplied by Jesse Lansdown, [Database of small Schurian association schemes](https://doi.org/10.5281/zenodo.8025982), CC BY 4.0. The log contains derived counts and line indices, not copies of the dataset.

~~~bash
python3 -B orbital.py | diff -u orbital.log -
python3 -m venv /tmp/pir-orbital-venv
/tmp/pir-orbital-venv/bin/python -m pip install igraph==1.0.0 texttable==1.7.5 sympy==1.14.0
/tmp/pir-orbital-venv/bin/python -B schemes.py /tmp/pir-orbital-data 8 25
/tmp/pir-orbital-venv/bin/python -B schemes.py /tmp/pir-orbital-data | diff -u schemes.log -
~~~

These calculations use the published classification without redoing it. In particular a numerical search through degree 48 cannot bound the normalizers in Section 2 at large degrees.
