# A one-sided incidence solve for arbitrary two-sided Boolean designs

This is an exact test **after** all terms have been combined. No particular correction, symmetry between the servers, or degree-reduction schedule is assumed. Its computational cost can be substantial.

## 1. Binary directions, including the zero input

Fix $1\le k<w$, $0\le r<w$. Use one mask bit for each nonconstant monomial of degree $\le k$ on $w$ bits and shift by the list $\delta(x)$ of these monomials. We want
$$
        L(x,Y)+R(x,Y+\delta(x))=1[x=0]\qquad
                (x\in\mathbb F_2^w,\ Y\in\mathbb F_2^m).             \tag{1}
$$
Both functions have degree $\le r$ in $x$ at each mask, with unrestricted mask dependence unless specified. This is equivalent to targeting the product of all matching bits. Translate $x$ by the all-ones vector, an invertible change on the nonconstant monomial basis modulo constants, absorb the constant shift into $R$, and change basis on both masks. A list of arbitrary Boolean directions of degree at most $k$ pulls back to this full list by linear maps on $Y$, with constants absorbed as before. Impossibility for (1) therefore covers that version. These arguments require identities at **all** masks. Adding 1 to $L$ interchanges $1[x=0]$ and $1[x\ne0]$.

Put $M=2^w-1$, $K=\mathbb F_{2^w}$ and
$$
 E=\{e:1\le e<M,\ \operatorname{wt}_2 e\le k\},\qquad
 B=\{b:0\le b<M,\ \operatorname{wt}_2 b\le r\}.
$$
Write $b_I=(-\sum_{e\in I}e)\bmod M$ in $[0,M-1]$. Classify nonempty $I\subseteq E$ as ordinary when $b_I\in B\setminus\{0\}$, red when $b_I=0$, and forbidden otherwise.

**Exact criterion.** Use one binary unknown $c_I$ per ordinary or red set. The system is
$$
 \sum_I c_I=1,\qquad
 \sum_{I\supsetneq J}c_I=0
       \quad\text{for every nonempty forbidden or red }J.          \tag{2}
$$
A mask-degree cap $D$ on both endpoints is implemented by retaining just columns with $|I|\le D$. A red set has an unknown **and** a constraint. Omitting the latter loses the test at zero.

**Proof.** Identify $x$ with $t\in K$ by a fixed binary linear basis. The powers indexed by $E$ form a basis over $K$ of the scalar extension of the nonconstant binary degree-$\le k$ monomials. The inclusion follows by the binary digits and Frobenius linearity, independence by interpolation, and the counts agree. Likewise $B$ describes the point-degree space. Change mask coordinates using the nonconstant basis change, so that $\delta_e(t)=t^e$. Their actual domain is
$$
 \mathcal Y=\{Y\in K^E:Y_e^2=Y_{2e\bmod M}\}.
$$
This holds on the images of the spanning vectors $\delta(x)$ and their binary combinations. On a length-$j$ doubling orbit the possible first coordinates form $\mathbb F_{2^j}$ and determine the rest, giving $2^m$ points in total. The squarefree mask monomials $Y^I$ form a basis on this set. Within each orbit these are the powers $0,\ldots,2^j-1$ of the first coordinate, and across orbits take products. The spans through degree $D$ are the scalar extensions of the binary mask-degree spaces, again by inclusion and dimension.

Use $t^M$ as the right hand side. Average the two functions simultaneously under
$$
       (t,Y)\longmapsto (at,(a^eY_e)_{e\in E}),\qquad a\in K^\times .
$$
This respects the identity on actual masks and the odd number $M$ is a unit. Only terms $t^{b_I}Y^I$ with $b_I\in B$ remain. The empty terms are constants, agree at $t=0,Y=0$, and can be removed. In expanding the right role, every strict face $J\subsetneq I$ has coefficient $c_I$ times
$$
                   t^{b_I+\sum_{e\in I\setminus J}e}.
$$
The exponent is **positive**, so this function is $t^{b_J}$ if $b_J\ne0$, and $t^M$ if $b_J=0$. At a red face the own coefficient on either side is constant in $t$ and cannot cancel $t^M$. Thus the strict sum has to vanish. At an ordinary face set the left coefficient to the inclusive sum, at a red face to the own coefficient, and at a forbidden face there is no left coefficient. This gives (2) including the empty-face equation. The system is binary. For descent use a binary linear functional $K\to\mathbb F_2$ fixing 1, both on any $K$-solution of the system and on the final identity. For even $w$ the ordinary trace without a multiplier would not fix 1. $\square$

In the highest positive mask degree $D\ge2$, every forbidden or red $(D-1)$-face must have even coface multiplicity. If the incidence matrix on the allowed $D$-columns is injective, $D$ cannot be the top degree. This check is conclusive only after all larger layers have been excluded.

[The exact check](orbit_check.py) compares (2) with direct truth-table elimination on six small triples. At $(w,k,r)=(5,2,1)$ a five-term solution works on the **actual** $32\cdot2^{15}$ inputs, including zero. At $(6,2,1)$ the highest-face tests exclude **all** degrees 7 to 21. Through degree six the 8,932 columns have rank 8,843 and do not span the empty-face unit. This excludes arbitrary two-sided Boolean designs at these parameters. These finite results, including [the log](orbit.log), do not give a growing lower bound.


## 2. A cyclic version with actual bit weights

Take $M$ odd, positions in $\mathbb Z/M$, $K=\mathbb F_{2^b}$ containing $\zeta$ of order $M$, and $E\subseteq\mathbb Z/M$ closed under doubling. One may include $0$. Let $B\subseteq\mathbb Z/M$ be an arbitrary list of decoder frequencies. Use a single mask $Y\in\mathcal Y$ with the orbit equations above modulo $M$. Put $t=\zeta^i$. For each $h\in\mathbb Z/M$ seek functions $L_h,R_h$ supported on point powers $B$ such that
$$
             L_h(t,Y)+R_h(t,Y+(t^e)_{e\in E})=t^h.                \tag{3}
$$
For $h\in B$ this is immediate. For $h\notin B$ set
$$
             \mathcal A_h=\{I\subseteq E:h-\textstyle\sum_{e\in I} e\in B\}.
$$
There are no red constraints. Require $\sum_{I\in\mathcal A_h}c_I=1$ and zero strict sums on all nonempty $J\notin\mathcal A_h$. The same proof averaging with multiplier $a^{-h}$ over the cyclic group gives equivalence even for arbitrary $K$-valued functions. Equivalently one needs the formal multilinear identity
$$
 f(Z)+g(\mathbf1+Z)=1,\qquad
   \operatorname{supp}(f),\operatorname{supp}(g)\subseteq\mathcal A_h. \tag{4}
$$
This criterion controls the interference terms of every degree at once, at both endpoints.

If all $h$ pass, there is a one-round two-server protocol for $M$ independent bits. Pad $N\le M$ if needed. Send $Y,Y+(t^e)_e$ with $Y$ uniform. Each doubling orbit of length $j$ uses $j$ bits encoding the first coordinate over a public binary basis of the subfield. Both full queries are uniform for every target, so both individual complete views have TV zero at every fixed database. Compute $\widehat X_h=M^{-1}\sum_z X_z\zeta^{-hz}$ at both sites and return the $|B|$ coefficients of the corresponding side of $\sum_h\widehat X_h(L_h+R_h)$, using that site's query in its own summands. The client evaluates at $t$ and adds to obtain $X_i$ by Fourier inversion. Every mask is correct. The four bit counts are
$$
             (|E|,|E|,\ b|B|,\ b|B|).
$$
For $M=2^w-1$ one may take $b=w$. The support of **all** powers computed internally differs from the support of the actual response. Exhaustive linear solves on at most $2^{|E|}$ columns per $h$ and direct tables are finite and uniform, at potentially exponential cost in $|E|$ in time and storage. A sufficiently small pair of lists for all $h$ is missing. This is not yet a subquadratic-log upper bound. The criterion uses a common response list on the cyclic labels and does not cover arbitrary address-dependent lists or interactive schemes.
