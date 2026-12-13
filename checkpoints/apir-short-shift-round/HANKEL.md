# A rank-one moment matrix for two-server lower bounds

This is a separate result on communication. The observations may be arbitrary **dense linear functionals**. Their coefficient matrices as functions of the address need no rank bound. The restrictions on what the two sites do are different in the two applications.

* For a single simultaneous round with affine client reconstruction, a site returns at most $V$ field symbols. Answers may be arbitrary functions of the database. In this case $V$ counts **actual answer symbols**, subject to the error qualification in §5.
* With genuine interaction and any client output, a site uses at most $V$ field-linear measurements of the database along each path, or more generally the local space and affine-leaf condition of §6. Here $V$ counts the dimension available to the site behind its messages, including any untransmitted tests. The measurements, messages and control can be adaptive. All information from preprocessing that affects execution must be covered by the hypothesis.

For $N$ records, $1\le V\le\log_2 N$, and fixed positive success margin as specified below, **both** sites require at least
$$
                \Omega\big(V^2 N^{1/V}\big)                         \tag{1}
$$
expected incoming bits, with strings that encode the respective incoming histories, for simultaneous queries or deterministic interactive servers (also with public coins). For interactive servers with independent private coins the conclusion is on each site's **two-way** transcript bits. See §6 for the reason. In particular this is $\Omega_V(N^{1/V})$ at fixed $V$, uniformly over fields. We also give the other range and an exact finite inequality. All logarithms are binary. The conclusion is not a bound of this size for unrestricted PIR with $V$ short nonlinear replies.

**Scope of the comparison.** [PRIOR](PRIOR.md) distinguishes the three field regimes. [PROJECTIVE](PROJECTIVE.md) derives a stronger linear bound for fixed fields and fixed $V$, and the field-independent scalar case, using the classical matching method. The quantitative gain here concerns growing fields and $V>1$.

**Relation to prior arguments.** [Ragavan v2 §11](https://hexagonmath.org/pdf/2612.01006v2) already gives a moment-curve polynomial method for exact, perfectly private, simultaneous linear reconstruction with arbitrary answers. Lemma 11.3 there has the factor $k(2dk+1)\binom{\ell+k}{k}$, and Theorem 11.9 includes $N\le(a+\ell)^{O(\ell)}$ with $a$ there denoting a logarithm of the number of queries. Our proof uses a matrix of moments and alternating minors. A rank-one update truncates every derivative to first order. A single deletion argument gives simultaneous independence for all derivative orders, using only **two consecutive homogeneous degrees** at a vertex. The resulting factor is of order $(d+k)\binom{\ell+k-1}{k}$ with the notation of that lemma. These changes matter for (1). We make no literature-wide priority claim. The statistical and adaptive conclusions here are proved directly. This argument is independent of the two-server upper bound in [TOTAL](TOTAL.md).

## 1. Finite edge theorem

Use any field $F$. Let a weighted bipartite multigraph have edge labels $t\in[N]$, where $[N]=\{1,\ldots,N\}$. At the two ends of each edge $e$ are vectors $a_{v,e},a_{w,e}\in F^N$ with
$$
                         a_{v,e}+a_{w,e}=e_t .                     \tag{2}
$$
The right hand side is a unit vector. At each vertex $v$ the vectors lie in a subspace of dimension at most $V_i$ on side $i$. The individual vectors may depend on the whole edge. Assume $V_i\ge1$, padding if necessary. Let $p_v\ge0$ with $\sum_{v\text{ on side }i} p_v\le1$ separately. For each $v,t$, the total weight of edges at $v$ with label $t$ is at most $p_v/N$. Write $\rho$ for total edge weight. No regularity or uniform choice of edges within a label is needed.

For integers $h\ge b\ge1$ put
$$
 D_i(j)=\binom{V_i+j-1}{j},\quad
 A_i=D_i(b)+D_i(b-1)+1,\qquad
                     L=h+b .
$$
If
$$
                         \rho N>L(A_L+A_R),                       \tag{3}
$$
then on **each** side with $s_i$ vertices,
$$
                         s_i D_i(b)\ge\binom hb .                  \tag{4}
$$
One can first restrict to any desired subset of one side's vertices, keeping the original $p_v$ and using the retained weight in (3). We prove this for finite graphs. Strict inequality in (3) allows truncation to a finite subgraph of a countable one. Graphs from fixed-length transcripts can be merged on identical labels, vertices and endpoint vectors.

## 2. A deletion lemma for simultaneous independence

A vertex $v$ has incident edges with labels in $[N]$ and a space $W_v$ of scalar functions on these edges of dimension at most $A_i$. Everything up to the introduction of the independent parameters may be done over an infinite extension $F_0$ of $F$. In any subgraph restrict the same functions to the remaining edges, counting their new rank. The following deletions leave a nonempty graph under (3).

At a vertex with current rank $d$, if discarding all edges of some set of $c$ labels would lower its rank to $d'$ with $c<L(d-d')$, discard them. Repeat anywhere until no such choice remains. Charge these deletions only to the initiating vertex. Each deletion lowers an integer rank and restrictions by other vertices cannot increase that rank. The total weight charged to $v$ is at most $p_v L A_i/N$. Summing on both sides proves the claim.

At a final vertex of rank $d$, there are $L$ sets of edges, each giving a basis of the evaluation rows of $W_v$, with **all $Ld$ labels distinct**. Here are details of the selection argument. To each label attach the set of all its evaluation rows placed separately in any one of $L$ disjoint copies of the $d$-dimensional row space. For every subset $S$ of the $N$ labels their span has dimension at least $Ld-(N-|S|)$, by the stopping condition applied to the complementary labels. In particular $Ld\le N$. Add a common new space of dimension $N-Ld$ to all the label sets by allowing a fixed basis of it at every label. Then the span attached to any subset of labels has dimension at least its cardinality.

For this last condition there are independent representatives, one per label. Induct on the label count. If a nonempty proper subset is tight, choose representatives there by induction and quotient by its span. The remaining sets obey the same condition in the quotient by applying the condition to their union with the tight subset. If there is no tight proper subset, fix a nonzero representative at one label and quotient by it. The unit slack on every remaining nonempty subset suffices. The cases of zero and one label are immediate. Thus the $N$ representatives are independent, with exactly $Ld$ from the original spaces since the two ambient dimensions add to $N$. Each of the $L$ copies contributes a basis. Empty label sets before padding are permissible.

Introduce algebraically independent parameters $z_1,\ldots,z_N$ over $F_0$ and work over $\mathcal K=F_0(z_1,\ldots,z_N)$. At every remaining vertex the following implication holds for functions $f_j\in\mathcal K W_v$:
$$
 \left(\ \sum_{j=0}^{L-1} z_{t(e)}^j f_j(e)=0
                 \text{ on every remaining incident edge }\right)
               \quad\Longrightarrow\quad f_j=0\text{ for every }j . \tag{5}
$$
Take an original basis of the restricted $W_v$. The $Ld$ columns given by that basis times the successive powers have a nonzero minor on the rows just selected. Specialize the labels of each of the $L$ bases to one scalar, using $L$ distinct scalars in total. This specialization is consistent because the labels are distinct. The evaluation matrix on each basis is invertible. Then the $L$ different power rows form an invertible Vandermonde matrix. Thus the unspecialized determinant is nonzero. The argument with independent symbols holds simultaneously for every vertex, even if their illustrative specializations differ. The coefficients of the functions $f_j$ may themselves depend on the entire tuple of parameters. The space $W_v$ must have been defined before those parameters.

## 3. The matrix and the two adjacent degrees

Write
$$
 u(z)=(z,z^2,\ldots,z^h)^{\mathsf T},\quad
 v(z)=(1,z,\ldots,z^{b-1})^{\mathsf T},\quad
 H(z)=u(z)v(z)^{\mathsf T},\qquad
                  M(a)=\sum_{t=1}^N a_t H(z_t).
$$
These $h$ by $b$ matrices have constant anti-diagonals. In particular $M(a_{v,e})=H(z_t)-M(a_{w,e})$ on an edge. For a linear combination $R$ of size-$j$ minors and $j\ge1$, define
$$
                       \Delta_z R(X)=R(X+H(z))-R(X).
$$
Because any two changed columns in a minor are proportional, only the single changes survive. Expanding those columns gives a linear combination of size-$(j-1)$ minors with coefficients polynomial in $z$ of degrees between 1 and $h+b-1$. A size-zero minor is one. In particular
$$
      R(H(z)-X)=(-1)^j R(X)+(-1)^{j-1}\Delta_z R(X).              \tag{6}
$$
This computation works in every characteristic, with no division by factorials.

We specify the spaces for §2. Let $B_{v,j}$ consist of the functions on incident edges obtained by evaluating all homogeneous degree-$j$ polynomials on $a_{v,e}$. Its dimension is at most $D_i(j)$ by choosing coordinates on the local subspace. Include constants for degree zero. Choose a linear functional $\lambda_v$ over $F_0$ nonzero on every nonzero incident $a_{v,e}$, possible by avoiding finitely many hyperplanes. Put
$$
    W_v=B_{v,b}+B_{v,b-1}+\langle [a_{v,e}=0]\rangle .
$$
For each $1\le j\le b$ one common, nowhere-zero multiplier on incident edges sends **both** $B_{v,j}$ and $B_{v,j-1}$ into $W_v$. Use $\lambda_v(a_{v,e})^{b-j}$ at nonzero points and 1 at zero. The extra indicator covers the constant case at zero. This normalization is why the rank budget is $A_i$, without a sum over all derivative orders.

If $R(M(a_{v,e}))$ vanishes on all edges at one side, evaluate (6) at the other end of each edge, where $X=M(a_{w,e})$. At the vertex $w$ the constant coefficient as a function of the edge is in $\mathcal K B_{w,j}$, and all the positive-power coefficients are in $\mathcal K B_{w,j-1}$. Multiply by the common multiplier just constructed and apply (5). It follows that $R$ vanishes at the points on the other side as well and, more importantly, **every coefficient of $\Delta_z R$** vanishes there. We may continue with any linear combination of these coefficients, also over further purely transcendental extensions. Equation (5) survives extension of scalars.

## 4. Why vanishing is impossible

Start with the $\binom hb$ formal maximal minors using all $b$ columns. A linear combination with coefficients $c_S$ indexed by the $b$-subsets of rows, evaluated at $M(a_{v,e})$, gives at most $D_i(b)$ linear constraints per vertex for vanishing on all its edges. Indeed the resulting functions lie in $\mathcal K B_{v,b}$. If (4) fails on one side there is a nonzero vector of coefficients giving such a vanishing combination $R$.

Apply the transfer in §3 exactly $b$ times, taking differences at fresh indeterminates $y_1,\ldots,y_b$. The final expression is a constant in the matrix argument and vanishes on a nonempty side. Yet by determinant expansion it equals
$$
 \det\big(v(y_1),\ldots,v(y_b)\big)
 \sum_{|S|=b} c_S\,
             \det\big(u(y_1)|_S,\ldots,u(y_b)|_S\big).             \tag{7}
$$
In fact the repeated differences keep exactly terms using every one of the $b$ increments. There are just $b$ columns, so no original column remains. The maximal minor of the sum of increments factors as in (7), and every term uses all increments. The first determinant is Vandermonde. In the second sum the unordered list of positive exponents on the $b$ distinct indeterminates is exactly $S$, different for every row set. Permutations inside that set give different monomials, even in characteristic two. Thus (7) is nonzero. This contradiction proves (4).

**More general rank budget.** Throughout §§1–4 one may replace $D_i(j)$ by bounds on the actual homogeneous evaluation dimensions, provided one supplies $W_v$ and the nowhere-zero multipliers of §3. For example, if all vectors at a vertex, up to nonzero scalar, are values of one vector of polynomials of degree at most $k$ in each of $m$ parameters, then $D_i(j)\le(jk+1)^m$ for $j\ge1$. Indeed the varying scalars to the power $j$ just rescale rows, and there are at most that many monomials before evaluation. Zero vectors do not increase this rank. The same $\lambda_v$ argument works since the ambient vectors are still in $F^N$. The parameters may be selected separately on each edge without any bound on their arithmetic relation to the target or to the opposite endpoint. For $J$ such descriptions per vertex multiply this dimension bound by $J$. This subsumes a common-denominator rational parameterization, by clearing that denominator into the varying scalar. It is independent of the elementary field-position argument in [CURVES](CURVES.md).

## 5. Simultaneous affine reconstruction

For clarity use $N$ data words over a field $F$ (or bits embedded in $F$), replicated at two sites. For any fixed client tape and target, the output is the sum of two linear combinations of the respective answer lists plus a data-independent offset. The coefficients may depend on **both** queries, target and private client coins, before the answers. Data-independent public preprocessing is fine, and the servers can use any local processing of the database. Write $\epsilon$ for worst-case error and $\eta_i$ for the worst fixed-database TV of the complete local view between any two targets.

For exact correctness, at each query take the answer on the $j$-th unit database minus the answer on the zero database as column $j$ of its matrix. This is [Ragavan Lemma 11.2](https://hexagonmath.org/pdf/2612.01006v2#page=112). The rows span a space of dimension at most the number of answer symbols. Applying the two client coefficient lists gives (2), since the offset disappears. For error, one may use the same procedure on the event of simultaneous correctness on these $N+1$ tests, at cost
$$
                    \xi=(N+1)\epsilon .
$$
The protocol need only be analyzed on these databases. If the total realized output is affine on the data, use $\xi=\epsilon/(1-1/|F|)$ for uniformly random $F$-word data instead. For bit data embedded in any field use $\xi=2\epsilon$, since a nonzero discrepancy with a nonzero variable coefficient agrees with zero on at most one of the two choices of that bit. A nonzero constant discrepancy always fails. These last estimates require affinity on the database, beyond affinity of the client on the two replies. One can also use a smaller set of $N'$ record positions with all other records fixed at zero and get the theorem with $N'$ in place of $N$ throughout this argument.

The following weight accounting applies to both this and the interactive version. Sample a uniform target and all tapes. Suppose that outside an event of probability at most $\xi$ there exist vectors as in (2). Let $\mathcal E$ be any further restriction of the samples, for example a short incoming history on a specified side, possibly combined with a bound on local dimensions on both sides. Use the conditional setup in §6 if database or server tapes have to be fixed. Remove the failures and samples outside $\mathcal E$. For a given vertex marginal $p_v$ before removal, trim any remaining joint mass on $(v,t)$ exceeding $p_v/N$, on both sides. The original TV to uniform times the marginal bounds the loss, because restriction can only decrease the positive excess. Convexity of TV bounds that original distance by the maximum pairwise TV of the local view. This uses all rounds **once** on each side. The remaining mass is at least
$$
                  \Pr[\mathcal E]-\xi-\eta_L-\eta_R                \tag{8}
$$
in expectation if conditioned. For a strict inequality against the threshold (3) one can fix the conditioning data with enough retained mass. The vectors are mathematical witnesses, with no need to send them.

For deterministic simultaneous answers the vertices are just queries. Randomized servers can use whole tapes sampled independently of the client. Fixing these tapes for the tests does not affect the law of the incoming queries. Any shared randomness visible to an endpoint and affecting the interaction must be included in its view and handled as in §6. No hidden random state at a site is being counted as a short upload.

## 6. Interaction and errors

Here assume data consist of independent uniform $F$ words for the analysis, with $F$ finite. The actual error and local privacy conditions hold for every fixed database. Suppose that after fixing all tapes and the target, the executions can be refined into leaves that are affine cells in data space with the client output constant on each leaf. On a leaf the equations have coefficient span $S\subseteq F^N$. Require that at every sample on the leaf,
$$
                         S\subseteq U_L+U_R,                        \tag{9}
$$
where each $U_i$ is determined by its site's **local** information and has dimension at most $V_i$ on the selected event. The spaces may depend on the database. A sufficient condition is a tree of adaptive linear observations whose coefficients are selected from earlier observations, fixed coins and messages. The sites can make nonlinear computations and messages on the observations, and the client can do anything. Use the span of all actual local tests, including those whose outcomes were never returned. Fixing the outcomes on a path gives exactly the indicated affine cell by induction. A restriction on the number of physical reply symbols alone does not imply (9) with small $V_i$.

If $e_t\notin S$, conditional on this leaf the target word is uniform, by translating along a direction in $S^\perp$ with nonzero coordinate $t$. The client then fails with conditional probability $1-1/|F|$. Thus use
$$
                         \xi=\epsilon/(1-1/|F|).
$$
On the remaining samples $e_t$ has a decomposition (2) using (9), chosen in any manner.

**Deterministic local algorithms.** Fix the database and any public randomness, leaving the client private tape free. At these fixed values an incoming history determines all local work, observations and sent messages. Use that incoming history as the vertex. It includes any timing, stop indicators, round choices and boundaries not determined by the fixed information. The TV to uniform target times the respective marginal, averaged over these fixed values, is at most $\eta_i$. This follows by convexity for the target mixture, and then by disintegration since the public coins are visible in the full view and independent of the target and database. Apply the trimming in (8) conditionally and average. It is then legitimate to choose a fixed database and public coins giving strict (3) whenever the lower estimate (8) is strictly above its threshold. No privacy conditional on the client's private choices is asserted.

**Independent private server coins.** In this paragraph take the vertices to be the full local **wire** histories, both incoming and outgoing. Keep the database and public coins fixed as above. Do not condition the privacy assertion at one site on the other site's private coins. Instead, for any two compatible wire histories and fixed target, the set of triples of private tapes realizing the histories is a rectangle. The client's tape must make it act as specified on the prescribed answers, and each server tape must produce that server's sent messages on its own prescribed incoming messages. These three conditions suffice by following the protocol in order. This uses private links to the client, local deterministic behavior given a tape, and histories recording all externally visible control. It allows interleaving the links. Thus conditional on the two wire histories and the target, the server tapes are independent and each has a conditional distribution determined by its **own** history and the fixed information.

Sample just one representative tape per vertex from this distribution, independently across vertices. Each individual edge of the graph of wire histories and labels now has exactly its original conditional server-tape law. The probability that its two spaces admit (2), with the selected local dimensions, is preserved on average. This property only requires existence of the vector decomposition at that edge. The leaf argument already bounds the probability of failure of existence. Apply the TV trimming factors to the wire law, independently of these representative choices. Retain the edges with (2), the specified size event and dimensions. By linearity of expectation one choice achieves (8) in the same strict-threshold sense. Vertices with zero mass may be omitted. Local dimension and length restrictions here can be imposed directly on the sampled spaces and histories. A site with no private coins still needs only its incoming history. Secret correlated server tapes are not covered by this resampling argument.

**Why the distinction matters.** One site can choose a private uniform binary vector of length $N$, send it to the client together with its dot product with the database, and never receive anything. The client sends that vector plus $e_t$ to the other site for the other dot product. There is one linear observation per site, perfect correctness and perfect privacy against each site. The first site has zero upload and a very long reply. Its two-way length, not its upload alone, is what must be large here.

If the observation spaces at both sites are already determined by wire histories and the fixed database, no tape resampling is needed. The representative argument is useful precisely when the choice of the local space uses additional private state.

## 7. Quantiles and optimization

Use $V=\max(1,V_L,V_R)$ and $D=\binom{V+b-1}{b}$, so $A_i\le 3D$. Let $W_i$ denote the number of bits in the history just specified at site $i$. It must have an injective wire encoding when the fixed information used in §5 or §6 is available. Do not use the sum of payload lengths if additional information can be encoded through uncharged timing or boundaries. Put
$$
                   T=\log\binom hb-\log D.
$$
There are fewer than $2^{T-1}$ binary strings of length $<T-2$ for positive $T-2$ (otherwise the event is empty). Equations (3), (4), (8) imply on **either** side
$$
      \Pr[W_i<T-2,\ \text{dimensions within caps}]
       \ \le\ \xi+\eta_L+\eta_R+\frac{6(h+b)D}{N}.                \tag{10}
$$
For example, if $1-\xi-\eta_L-\eta_R\ge\gamma>0$ and the caps always hold, choose parameters with $6(h+b)D/N\le\gamma/2$. Then $\mathbb E W_i\ge(\gamma/2)(T-2)$. With an allowed tail beyond the caps one can subtract its probability from the margin. All constants below can depend on a fixed positive $\gamma$.

Write $n=\log N$ in this section. We give explicit estimates for sufficiently large $N$.

**Few measurements.** First suppose $V\le n$ and $Y=N^{1/V}\ge 2/\alpha$ where $\alpha=\gamma/512$. Take
$$
              b=\lfloor\alpha VY\rfloor\ge 2V,\qquad h=2^V b .
$$
For $V=1$, $D=1$. For $V>1$, $D\le(12 b/V)^{V-1}$ by the binomial bound, since $b\ge2V$. Thus
$$
       6(h+b)D\le V(24 b/V)^V\le V(24\alpha)^V N<\gamma N/2.
$$
We have $\log\binom hb\ge b\log(h/b)=bV$. Also $\log D\le 0.58 bV$ since $\log(12x)/x$ decreases for $x\ge2$ and $(V-1)/V^2\le1/4$. This gives (1) in this range.

**Many measurements.** For $1\le V\le N^{1/256}$ put
$$
          \sigma=\log(2+V/n),\quad
          b=\lfloor n/(64\sigma)\rfloor,\qquad h=\lfloor 2^{n/2}\rfloor .
$$
Then $b\ge n/(128\sigma)$ for large $n$ and
$$
 D\le\binom{V+b}{b}\le(\mathrm e(1+128\sigma 2^\sigma))^b
      \le 2^{12\sigma b}\le 2^{3n/16}.
$$
Here $\mathrm e$ is the base of natural logarithms. Thus the loss term in (10) tends to zero. The estimate $T\ge b\log(h/b)-\log D=\Omega(bn)$ gives
$$
                     \mathbb E W_i=\Omega_\gamma
                          \left(\frac{n^2}{\log(2+V/n)}\right).     \tag{11}
$$
When $V\le n$ and $Y<2/\alpha$, (11) implies the remaining range of (1), since $V^2Y=O_\gamma(n^2)$. The order (11) for perfect simultaneous linear reconstruction is already in Ragavan §11. Our finite inequality also gives it for the specified statistical and interactive cases.

**Wire accounting.** For binary extension records of $e$ bits, each message sent to a site uses its actual encoded size $U_j$ in bits, and each return of $V^{\rm ans}_j$ native words costs $eV^{\rm ans}_j$ bits. Thus the counts are $\sum_j U_j+e\sum_j V^{\rm ans}_j$ bits and $\sum_j\lceil U_j/e\rceil+\sum_j V^{\rm ans}_j$ whole words of $e$ bits. Count any other control data or separate longer field encodings as well. For another field use its actual symbol width. No formal parameter or moment matrix used in this proof is sent. In the simultaneous case with fixed reply format $V_i=V_i^{\rm ans}$, the upload lower bound is added to both actual downloads. In the interactive case with private coins, count a site's two-way bound only once.

For example if each answer word in an interactive protocol uses at most $n^{O(1)}$ linear observations, counting internal tests and all controls, the **expected total bit cost** is $\Omega(n^2/\log n)$ for a constant positive margin. Indeed if expected bits already exceed $n^2$ there is nothing to prove. Otherwise on an event of probability at least $1-\gamma/2$ the total is at most $2n^2/\gamma$ by Markov, hence the dimensions are polynomial in $n$. Use (10) with this tail and the choice in (11). This reasoning does not bound responses computed from unrestricted internal measurements.

## 8. Checks with both kinds of interaction

[hankel.py](hankel.py) and its [output](hankel.log) check (6) on 11,178 minors and (7) on 3,482 entries over $\mathbb F_{16}$ and $\mathbb F_{11}$. For $(h,b)=(7,4)$ the computed alternating matrices have rank 35 in both fields. The deletion and independent-row test covers 4,374 small incidences, including repeated labels. In six cases greedily taking the first basis cannot be continued. The simultaneous selection works. The script also checks 7,109 integer choices for the estimate in §7.

Here is a genuine interactive example with the finite threshold in (3) active. Use $N=120$ bit records. The client sends a uniform binary vector $Y$ to L and receives $X_0$ and $p=Y\cdot X$. At target $t$ (numbered from zero) the client then sends
$$
              Z=e_t+Y+(1+X_0)(t\bmod 2)p\,e_0
$$
to R and receives $Z\cdot X$. The two dot products sum to $X_t$ because $(1+X_0)X_0=0$. At fixed database the change of $Y$ before adding $e_t$ is an involution, since it preserves $p$. Thus the full local TV is zero at both sites and the error is zero. The first reply changes the subsequent query on some inputs. The wire counts are 120 bits up at each site, two bits down at L and one at R, 243 bits in total. These are one-bit native words. This is a test case for the lower bound. With $h=6,b=3$ the two pairs $(D_i(b),A_i)$ are $(4,8)$ and $(1,3)$, and the threshold in (3) is $99<120$. The two query counts each have to satisfy (4) with right hand side $20$. The test samples 357,120 executions here and exhausts 1,216 smaller ones, including the complete view laws.

A second check uses three records and private tapes. L sends the three-bit mask and its dot product, receiving zero bits. R receives the shifted mask and one control bit, the first answer bit blinded by an independent client coin. R sends a private random bit and the second dot product. All the extra coins and control are recorded in the script. The total is ten bits, four from L, four to R and two from R. The first site receives nothing. Conditional on each of 768 database, target and wire-history combinations the program enumerates the private tape rectangle and checks that each server's conditional law depends just on the local history and database. There are 6,144 executions including the unused coins.
