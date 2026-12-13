# One simultaneous test for every stage of a masked prefix

The first purpose of this test is to decide whether a more powerful tensor decomposition **inside** the prefix, followed by sending just a small fraction of the public coefficient menu, suffices. The proof charges the actual final decoder functions. It works with arbitrarily many rounds of *internal* symbolic reduction and nonlinear server computation. It does not require correctness of any individual reduction rule, low-degree polynomials in the hidden variables, or control of intermediate word counts.

This section uses one simultaneous pair of physical queries. The limitation is on how the first contribution and the final correction are combined. [BPP v1, §3.2 (9), Theorems 11 and 22](https://arxiv.org/html/2612.15483v1#S3.SS2) are a specific example. We give more than one sufficient condition on the queries, as well as an escape with a genuinely nonlocal correction.

## 1. Setting and result

Let $N=2^n,\ a=\log_2 n$. A bit database $X$ is a function on the $n$-cube. The right query $\rho=(\alpha,\beta)$ is a uniform $n$-bit word and independent auxiliary pads. For target $x$, the left query is
$$
             \tau=(u,V(u,\alpha,\beta)),\qquad u=x\oplus\alpha .
$$
At fixed $u,\alpha$ the map on $\beta$ preserves the given pad law, with the same output law for all $\alpha$. In particular both whole queries, and hence the local views including deterministic replies at each fixed database, have TV zero between any two targets. The hypotheses below can use products of different finite uniform pad alphabets.

Consider the **aggregate** decoder over any field $K$,
$$
          X(x)=L_X(\tau)+R_X(\rho;u).                       \tag{1}
$$
For every $X,x$, its failure probability over $\rho$ is at most $\varepsilon$. A successful output means equality in $K$, using $0,1$ for the two possible bits. We allow arbitrary dependence of $L$ on all left information and of $R$ on the right information, plus $u$. For example the client can compute the left scalar from any number of left replies and the left query. $R_X$ can depend on the entire rule for the protocol. We impose no linearity in the database. We will ask what functions of $u$ must occur on the right. Even if the servers have independent or preshared coins, the proof applies with their entire random tapes included and frozen **together** across auxiliary evaluations, drawn according to the actual law. They must be independent of the client seed.

Call a query system **alignable** here if the following coupling is available. Fix $m\le n$ distinct public words $t_j$, $j\in I\subseteq[n]$, $|I|=m$. Write $h\in\{0,1\}^I$ and extend by zeros. On one probability space take a uniform $\alpha^0$ and $2^m$ right queries
$$
             \rho(h)=(\alpha^0\oplus h,\beta(h)).
$$
Each has the correct marginal distribution. Require
$$
 V(t_j,\rho(h))=V(t_j,\rho(h\oplus e_j))
                  \qquad(j\in I).                           \tag{2}
$$
Here $V(t,\rho)$ abbreviates $V(t,\alpha,\beta)$. We will use conditional uniformity of $\beta(h)$ given $\alpha^0$ in the error estimates, as in both constructions below. Dependence across different $h$ is essential and allowed. No such family is sent by the protocol.

For $k\ge1$ let $m=2^k$ and suppose
$$
            m+k\le n,\qquad m\,2^m\,\varepsilon<1 .          \tag{3}
$$
The following are consequences.

* Suppose that every function $u\mapsto R_X(\rho;u)$ belongs to the sum of arbitrary function spaces on coordinate sets $A\in\mathcal A$. The functions, even the way the symbols are combined **inside a set**, may depend on the whole seed, database and coins. The menu of allowed sets is public and common. Then **each $k$-set of positions is contained in some $A$**.
* In particular a list of $D$ corrections each depending on at most $s$ public bits from a fixed set per correction needs
$$
                 D\ \ge\ {\binom nk}/{\binom sk} .           \tag{4}
$$
This includes summing arbitrarily processed terms with those public dependencies. A nonempty fixed-width symbol sent for each such correction or a coefficient slot paid for each support costs at least $D$ bits. If $\varepsilon\le N^{-1}$ take $k=\lfloor a\rfloor-1$ for large $n$. For $s\le a^{O(1)}$ we obtain
$$
                \log_2 D\ \ge\ a^2-O(a\log a).               \tag{5}
$$
A full local truth table charged at $2^{|A|}$ bits also gives a square-log lower bound unconditionally on $s$ by first separating the case $\max |A|>a^2$. A list of one long character per set does **not** incur the cost of a full table.
* More generally let $C$ be a common $K$-linear space containing the corrections as functions of $u$. Under the stronger error hypothesis in §4, restriction of $C$ to every $k$-dimensional coordinate face is surjective. For a fixed linearly combined list of public decoder functions, its length is at least the dimension of the actual correction span. We give a stronger dual distance test in §4.

The lower bounds (4)–(5) charge a fixed list used by the specified additive readout. They do not charge an arbitrary encoding of that list by its expanded size. They also do not force the same lower bound on a varying list with an unbounded global pool.

## 2. Two alignments

**Separate hidden roots.** Partition $\beta,V$ into $n$ parts. For fixed public $u$, part $j$ of $V$ is a bijection of part $j$ of $\beta$ that can depend on $\alpha_j$ and $u$ but no other hidden part. Draw uniform independent desired part outputs $v_j^*$. In part $j\in I$ invert the bijection at $u=t_j$ and the chosen bit $\alpha_j^0\oplus h_j$ to get $\beta_j(h)$. For parts outside $I$ keep the same uniform independent pads. Each $\beta(h)$ is uniform conditional on $\alpha^0$. When toggling $h_j$, part $j$ has the same output $v_j^*$ at $t_j$ and all other parts have identical inputs, proving (2).

For the BPP pads assign each label to its original mask bit $\alpha_j$. A fresh pad inherits the parent label's root, as do all its digits in later stages. At fixed $u$ the output word in (9) is that pad plus a known signed bit of its own earlier part. Its inverse is computed in stage order. A label can recur with many signs, players, and fresh words. The partition is by **hidden ancestor**, not by public player. This argument uses the actual digits of pads, including any dependencies between digits. It also covers arbitrary dependence on the public prefix and arbitrary nonlinear processing inside each part.

**Dense affine mixing of roots.** Let $\beta$ be uniform in a vector space over any finite field $F$. For fixed $u$ suppose
$$
            V=A_u\beta+B_u\alpha+c_u,\qquad A_u\text{ invertible},
$$
where the bits of $\alpha$ are $0,1$ in $F$, which need not be $K$. For a uniform common $\beta_0$ independent of $\alpha^0$ set
$$
 \beta(h)=\beta_0-\sum_{j\in I} A_{t_j}^{-1}B_{t_j}[:,j]\,
                               (\alpha^0_j\oplus h_j).
$$
This is a uniform translate, and the dependence on the assigned bit cancels at $t_j$. The same argument permits a sum of independent functions of individual bits in place of $B_u\alpha$. Arbitrary nonlinear mixing of multiple hidden roots at once need not admit this alignment. In particular a triangular permutation by itself does not establish (2).

## 3. Simultaneous finite differences

Fix $J\subseteq[n]$, $|J|=k$. Choose $m$ distinct positions $I$ outside $J$. Assign bijectively to them the $m$ words $t_j$ on a translated face in positions $J$. Take the translation outside $J$ uniformly at random. At $t_j,h$ test (1) on the actual target
$$
                x=t_j\oplus\alpha^0\oplus h .
$$
**For nonzero error one must keep the target fixed when invoking correctness.** To do this, instead randomize the entire base word $t^0$ uniformly on the cube, label the face by $t_j=t^0\oplus z_j$ for a fixed enumeration $z_j$ of the $J$-cube, and draw $\alpha^0$ independently. For each fixed $j,h$, $t_j$ is uniform independent of $\alpha^0\oplus h$. Conditional on them the pad is uniform by construction. Thus $x$ is uniform independent of the whole seed. At any fixed database the chance of any failure is at most $m2^m\varepsilon$. If one requires a **particular** fixed face or fixed words, the corresponding bound is instead $2^n m2^m\varepsilon$ in general, by conditioning on $u$. We sharpen the result for a fixed face below where appropriate.

At a successful alignment sum (1) over $h$ with weights $(-1)^{|h|}$. At each $t_j$ the complete left scalar cancels in pairs by (2), in characteristic two as well. This leaves the restriction of a **single** sum of functions of $u$ on the right. If $J$ is missing from the common support menu, its mixed difference on this face is zero since each summand is independent of a coordinate of $J$. For the database
$$
                    X(x)=[x|_{I\cup J}=0]
$$
exactly one pair $(j,h)$ satisfies the condition, regardless of the base and the initial mask. The mixed difference of the signed sum on the target side is therefore $1$ or $-1$. This cannot vanish. This proves the coverage conclusion under (3). The choice of the database uses only $I,J$, not the translation or any sampled seed.

With zero error, for any fixed $J$-face and frozen outside mask, use the $m$ databases $X_b(x)=[x|_I=0][x|_J=b]$, $b\in\{0,1\}^J$. The signed target vectors are a signed permutation of the coordinate basis, hence $C$ is onto. With errors this same statement holds on **every** face if
$$
                    2^n m^2 2^m\varepsilon<1 .               \tag{6}
$$
Indeed apply the union bound just given also over the $m$ databases. Under $m^2 2^m\varepsilon<1$ it holds on at least a $1-m^2 2^m\varepsilon$ fraction of translates for each $J$. The assertion about fixed faces uses this stronger hypothesis, not (3) alone. In particular $\varepsilon\le N^{-5}$ suffices throughout for the displayed choice of $k$.

## 4. No short parity check, even with dense public functions

Let $m\ge1$ satisfy
$$
       m+\lfloor\log_2 m\rfloor\le n,\qquad
       2^n m2^m\varepsilon<1.                               \tag{7}
$$
Any $m$ columns of a generator of $C$ are independent. Equivalently, a nonzero dual word of $C$ must have weight greater than $m$. In particular with zero error, or with $\varepsilon\le N^{-5}$, one may use $m=n-\lceil\log_2 n\rceil$ for large $n$.

Suppose $c$ is a nonzero check on a set $S$ of $m'\le m$ distinct words. Work just on its nonzero support. Starting with $S$, choose any coordinate that splits the current set and restrict to the smaller nonempty side, until one point is left. The chosen coordinates form $J$ of size at most $\lfloor\log_2 m'\rfloor$. Choose $m'$ positions $I$ outside $J$ and assign the words of $S$ to them. Write $w(t)=(-1)^{|t|_I}c(t)$, where the exponent counts ones on $I$. The sums of $w$ on the patterns of $J$ are not all zero because one pattern contains a singleton. Take a minimal subset $J'\subseteq J$ with this property. Then the sums on **every** pattern of $J'$ are nonzero. Indeed adjacent patterns have sums adding to zero by minimality, and the pattern cube is connected. The empty subset is allowed.

Use the one fixed bit database $X(x)=[x|_{I\cup J'}=0]$. At the fixed words the alignment can be chosen successful for this database by (7) and the conditioning bound in §3. Test the signed sum of (1) against $c$. The correction gives zero by the check. For $t\in S$ only $h=(t\oplus\alpha^0)|_I$ can contribute to the target term. The whole target result is
$$
           (-1)^{|\alpha^0|_I}
               \sum_{t:\ t|_{J'}=\alpha^0|_{J'}} w(t)\ne0 .
$$
This is a contradiction. No field-size or nonvanishing determinant assumption enters the proof. For fixed $m$-point sets the error loss $2^n$ in (7) is important. A protocol with $N^{-1}$ error, for instance, might discard all queries at one fixed public prefix.

There is a direct quantitative consequence for a $K$-linear decoder with $K$ finite. Sums of $j=\lfloor m/2\rfloor$ distinct columns with arbitrary nonzero coefficients are all different for distinct supports or distinct nonzero coefficient vectors on a support, since a difference would give a check of weight at most $2j$. If the right sends one field element per fixed decoder function,
$$
       (\text{number of symbols})\,\log_2|K|
               \ \ge\ \log_2\binom{2^n}j+j\log_2(|K|-1).
$$
Thus even an arbitrary dense common linear menu needs $\Omega(n^2)$ **bits** in this interface. This argument does not force $2^{\Omega(a^2)}$ such bits.

## 5. Why the fixed-list and locality clauses matter

The near-linear threshold in §4 is close to sharp for general common spaces. An explicit example uses the terminal identity from [RESOLVENT §2](../apir-two-front-round/upper/RESOLVENT.md) with no preceding reductions. Use $K=\mathbb F_{2^n}$, let $z_u$ be the field element with binary coordinates $u$, and expand
$$
               X(u\oplus\alpha)=\sum_{S\subseteq[n]} f_S(u)\prod_{j\in S}\alpha_j
$$
over the bits $\alpha$. The right query also carries uniform independent **bits** $\beta_{j,c}$ for every $j\in[n]$ and $c\in\{0,1\}^n$. Put $V_{j,c}=\beta_{j,c}+[u=c]\alpha_j$ modulo two. This is a separated-root prefix. For each $j$ define $B_j=\sum_c\beta_{j,c}/(1-z_c Z)$ and similarly $Y_j$ from $V$, working modulo $Z^N$. Then $Y_j=B_j+\alpha_j/(1-z_u Z)$. Define the linear functional $\mathcal L_f$ by $\mathcal L_f((1-z_uZ)^{-1})=f(u)$ for all $u$, possible by the Vandermonde basis. For $H=|S|>0$ let the left scalar contribution be
$$
        \mathcal L_{f_S}\left((1-z_uZ)^{H-1}\prod_{j\in S}Y_j\right).
$$
Its term containing no $B$ is the desired summand. Its other terms together are a polynomial of degree $\le H-1$ in $z_u$, with coefficients known to the right, by expanding the product. The empty $S$ is included on the left. Thus the common correction space has dimension at most $n$, the evaluation code of degree $<n$. It uses $n^2$ bits on the right and $n$ on the left, but **each upload is $n+n2^n$ bits**. All operations are computable in polynomial time in $N$, both marginals are exactly uniform, and all seeds are correct. The correction code can avoid every short check with a very small global list. There is no sub-square-log total upper bound here.

For a right map depending on the seed through a rapidly changing collection of local supports, (4) charges just the **union**. The aligned family can contain $2^{2^k}$ different seeds. Pigeonholing one seed after summing would lose $2^k$ in the logarithm, far too much for $k\asymp a$. Nor do we assert (1) if the client is allowed to reweight the left answer using $\rho$ in a way that is not determined by $\tau$. These distinctions are important when testing a change of protocol.
