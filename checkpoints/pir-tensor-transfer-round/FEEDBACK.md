# Charging the *unresolved* branches of feedback

Here is one way to get a superlogarithmic lower bound **with interleaved requests**. One server A can answer arbitrarily, even internally querying the entire database many times. The other server B has short affine descriptions of the sets of databases giving each local history. All algorithms may adapt to previous messages. We charge for the mixture that remains when the client and B have to generate the observed stream of **requests to A**. Merely counting how many bits B can send before those requests is sometimes very pessimistic.

In this note $N$ is the number of independent bits, all logarithms are binary and all information quantities are in bits. The fixed public padded schedule has totals $(U_A,U_B,V_A,V_B)$, for requests then answers, $u_s=U_s+V_s$ and $C=u_A+u_B$. All stopping and timing information is charged. The client starts without advice about the database. Tapes are independent and finite. An extra random tape known to both servers, independent of the client and database, can be included by initial conditioning. Use average error $\epsilon$ on a uniform independent database and target, and pairwise TV at most $\zeta_s$ at each server on its **full** view at every fixed database. It suffices that the marginal distances to the target average, averaged also over the database and the extra common tape, are at most $\zeta_s$.

## 1. The condition and result

For every B tape and complete B transcript, feed the recorded requests from the start. Assume that the indicator of reproducing the replies is a nonnegative sum of indicators of binary affine flats of codimension at most $w$. An empty set costs no terms. Fixed-history affine replies give $w=V_B$. Even reading $w$ parities adaptively and sending any nonlinear function of the results qualifies. Here $w$ counts the measurements, not the length of that function's output.

Write $a=(q,y)$ for the A transcript. For an index $i$, force A's outgoing stream to be $y$. Keep just paths where the client sends $q$ to A. Subdivide by client tape, B tape, B transcript and the flat in the preceding decomposition. This gives **marked** atoms
$$
 (\lambda_j,H_j,M_j,z_j),\qquad
 m_i(a,X)=\sum_j\lambda_j1_{H_j}(X).                              \tag{1}
$$
Here $\lambda_j\ge0$ includes the tape probabilities, $M_j$ is the space of equations defining $H_j$, and $z_j$ is the client's guess. The index $j$ includes all its marks even when two flats coincide. The client consistency check against both streams is public. Thus $m_i$ is the probability of this forced incoming stream. None of this imposes privacy on the forced experiment.

Fix A's tape $\alpha$. Put $S_{\alpha,a}=\{X:\text{A gives exactly }y\text{ on }q\}$. On the true experiment, the joint probability at fixed $X,i$ of $\alpha,a,j$ is
$$
          p(\alpha)1_{S_{\alpha,a}}(X)\lambda_j1_{H_j}(X).
$$
This follows from independence and causal consistency. The subdivision is an auxiliary random choice on a genuine B path, depending only on its own tape, transcript and $X$. It can be made with no access to the target.

**Branch condition.** For each $(\alpha,a)$ we may first partition the entire database cube into affine cells $P$ of codimension at most $d$, by a rule independent of $i$. The single cell $P=\mathbb F_2^N$ works in many applications. At fixed $i,\alpha,a,P$, group the actual marked atoms of (1), splitting their weights if needed. For each group $s$, require
$$
       \sum_{j\in s}\lambda_j 1_{H_j}(X)=c_s 1_{P_s}(X)
                             \qquad (X\in P),                      \tag{2}
$$
where $c_s>0$ and $P_s\subseteq P$ is affine. Ignore empty intersections. Only the subdivision **after** choosing $P$ and its groups may depend on $i$. There is no independence assumption between groups, and they can overlap on the same database. The choice of group on splitting an atom is just proportional to the split weights. The right hand sides alone, without (2) for the marked atoms, do not suffice.

Each group is a constant-probability experiment restricted to a flat. For example the rank of a linear map need not be small for a single group to work. If the client's coins are $s$ uniform bits and its incoming stream to A on forced $y$ is
$$
                        q=L X+B r+c
$$
with fixed matrices and offset for this $i,y$, then (1) is $2^{-\operatorname{rank}B}$ times the indicator of $LX\in q+c+\operatorname{im}B$. This is one group, even if most formal streams have probability zero at the given $X$. The actual answers at A can be nonlinear and can change every later matrix in the formula through $y$.

Let $G$ be a bound on the group count. More generally, retain designated lists of at most $G$ groups at each $(i,\alpha,a,P)$, chosen before looking at $X$ within the cell. Allow all other paths, including ungrouped ones, to have true mass at most $\xi$ on average. This relaxation includes retaining likely groups by conditional entropy. If the group index in the true experiment has entropy $h$ conditional on $i,\alpha,a,P$, then lists of size $\lceil2^{h/\xi}\rceil$ suffice for any fixed $\xi>0$, by Markov on posterior self-information (with the evident deterministic case).

**Result.** Suppose $1-2\epsilon-2\zeta_A-\zeta_B-\xi\ge g>0$. Constants below may depend on $g$. Write
$$
             D=d+1+(w+1)G\,(1+C+\log G).
$$
If $\log(D+2)\le c_g\log N$ for a sufficiently small constant $c_g$, then
$$
 \boxed{\quad \min(u_A,u_B)\ \ge\
      \Omega_g\left(\frac{\log^2 N}{\log(2+D/\log N)}\right).\quad}    \tag{3}
$$
Thus, even with unrestricted interleaving, $w,d,G$ polylogarithmic imply $\Omega(\log^2 N/\log\log N)$ total bits. To see this, separate off $C\ge\log^2 N$. The same reasoning gives $\omega(\log N)$ if $w,d,G=N^{o(1)}$. None of these conclusions requires computing (2) efficiently. All publicity here is knowledge of the algorithms and tables independent of the actual database. There is no computational assumption.

Compared with [Ragavan v2 Remark 11.10](https://hexagonmath.org/pdf/2612.01006v2#page=121) this is a different, interactive hypothesis. The [parallel posterior proof](../pir-galactic-boolean-round/POSTERIOR.md) requires $m_i(a,\cdot)$ to be constant on the whole cube even under forcing. That case already works with $G=1$. Here even exponential variation and zeros are permitted under (2). A second sufficient condition below needs no grouping at all.

## 2. Recovering rows on a real trajectory

We first give a useful general bound. Partition each nonempty $S_{\alpha,a}\cap P$ into at most $J$ pieces $T$, not necessarily affine, by a target-independent rule. At each such piece and target, retain any fractions of the marked atoms. The fractions may depend on the piece but not further on $X$. We require a **completion** on $P$,
$$
 \sum_j \lambda'_j 1_{H_j}+\sum_k b_k 1_{F_k}=\Gamma_{i,\alpha,a,P,T}
                           \quad\text{on all of }P.                \tag{4}
$$
Here $0\le\lambda'_j\le\lambda_j$ are the retained weights, $b_k\ge0$, and $F_k$ are affine within $P$ of relative codimension at most $w$. The extra terms are dummy outcomes. We can take $0\le\Gamma\le1$ whenever we simply complete the retained terms by all discarded terms and all failed forced paths. In general assume the chosen completions have $\Gamma\le1$. Define
$$
 \rho=\Pr[\text{a real marked path is retained}],\quad
 W=\mathbb E_i\sum_{\alpha,a,P,T} p(\alpha)\,2^{-N}|T|\,\Gamma_{i,\alpha,a,P,T},
 \qquad B_0=1+u_A+\log J .                                        \tag{5}
$$
This is not a count of possible histories. $W\ge\rho$. The claim is that for each integer $L\ge1$, the simulated A side can supply at most $d+(L-1)(w+1)$ rows, and B at most $w$, with
$$
 \Pr[e_i\text{ is in the sum of their row spaces}]
 \ge \rho-2\epsilon-
          \sqrt{\frac{2\ln(2)}{L}\,W\big(B_0-\log W\big)} .         \tag{6}
$$
At $W=0$ read the product as zero. The query names for the simulated protocol and the privacy accounting are given below.

### The tree at one piece

Use the entropy argument of [POSTERIOR §§2–3](../pir-galactic-boolean-round/POSTERIOR.md), recording also the probability of retained tests. Fix $\alpha,a,P,T$. Start with $R$ the equations of $P$. A node has an ambient affine flat $P'$ with equation space $R$ and the candidate set $T'=T\cap P'$. Its potential is $\Phi=\log(|P'|/|T'|)$. At this node, for each target with $\Gamma>0$, normalize (4) by $\Gamma$ to give a test. A retained outcome $j$ carries $z_j$ and uses the equations of $H_j$. Dummy outcomes have no guess. In the distribution of a test on a uniform point of $T'$ let
$$
 m_i'=\Pr[\text{retained and }e_i\notin R+M_j],\quad
 d_i'=\Pr[\text{same and } z_j\ne X_i],\quad
 g_i'=(m_i'-2d_i')_+.
$$
For $\Gamma=0$ all quantities are zero. Test a target maximizing $(g_i')^2/m_i'$ with $0/0=0$, ties broken publicly. If all scores vanish the node may stay put. The choice is unrelated to the target later used in a real execution.

Intersect with the observed outcome flat, then with the true value of the tested bit. This adds at most $w+1$ equations. Given the outcome, the candidate is still uniform on the intersection, since the test's weight is constant there. The mean potential drop just for intersecting with the flat is the base-two relative entropy of the outcome laws on a uniform candidate and a uniform ambient point. Both laws sum to one by (4), even at impossible histories. For a retained outcome missing the target row the bit is fair on the remaining ambient flat. Its mean extra drop is $1-h_2(\Pr[z_j\ne X_i\mid j])$, at least $(1-2\Pr[z_j\ne X_i\mid j])^2/(2\ln 2)$. For all other outcomes this extra drop is nonnegative. Cauchy gives a total mean drop at least the maximum score divided by $2\ln 2$.

Run the tree on a uniform point of $T$, with that same point used at all nodes. Choose an independent uniform stopping depth among $0,\ldots,L-1$. For each $i$, the stopped averages satisfy
$$
     \mathbb E(m_i'-2d_i')
       \le \sqrt{(2\ln2)\,\mathbb E m_i'\,\log(|P|/|T|)/L}.          \tag{7}
$$
This uses Cauchy and telescoping the maximum score. The next test for $i$ in (7) is hypothetical. Its rows are **not** included at A.

### Returning to the actual distribution

On a real path, take the tree's piece using the virtual database $X$, and independently run its random steps on that same $X$. B uses just the original refinement producing $M_j$, without knowing the grouping, the piece or the test at A. To average (7), use weights
$$
              \omega= N^{-1}p(\alpha)2^{-N}|T|\,\Gamma_{i,\alpha,a,P,T}.
$$
Multiplying by $\Gamma$ cancels the test normalization on every retained outcome. Each real outcome is now counted with precisely its retained weight. In particular, we did **not** assume that $X$ given a real A history is uniform on $S$ or on $T$. Thus $\sum\omega\mathbb E m_i'$ is the retained missing mass, at most one. Its error part is at most $\epsilon$. Also
$$
 \sum\omega\log(|P|/|T|)
 \le W\log\left(\frac{\sum\omega |P|/|T|}{W}\right)
 \le W\log(2^{u_A}J/W).
$$
The last inequality follows from $\Gamma\le1$, the disjoint partition into $P$ for each $\alpha,a$, and at most $J$ pieces per cell. Applying Cauchy to (7) proves (6). This use of $m_i'$ in the denominator is why a factor $W$, rather than $W^2$, suffices in the number of steps.

## 3. Two ways to get small $W$

**Grouped real paths.** Use $\bar m=N^{-1}\sum_i m_i$. Choose small $\eta>0$ and large $K>1$. Discard pieces where $\bar m<\eta 2^{-U_A}$. On the rest partition according to dyadic bins $b\le\bar m<2b$, so $J=O(1+U_A+\log(1/\eta))$. These are target-independent tags calculated only on the virtual database. Keep the listed groups whose $c_s\le 2Kb$. Set $\Gamma=\sum_{\rm kept}c_s$ if that is at most one. The missing terms in (4) are $c_s1_{P\setminus P_s}$. Each nonempty $P_s$ contains at least one positive $P\cap H_j$, so its relative codimension is at most $w$. Partition the complement by the first equation of $P_s$ to fail. These are permitted dummy flats. If the sum exceeds one, use $\Gamma=1$ and all failed and discarded forced paths as fillers. Those paths have the required affine refinements as well.

The discarded low bins have actual average mass at most $\eta$, by summing $p(\alpha)1_S 2^{-N}$ over $a,\alpha,X$, which gives $2^{U_A}$. Under the true path law the event $m_i>K\bar m$ has average probability at most $\zeta_A+1/K$, by first measuring it under the target-average law and then changing measure. On every other positive path all active listed groups are retained, since $c_s\le m_i$. We obtain
$$
 \rho\ge1-\eta-1/K-\zeta_A-\xi,\qquad
 W\le 2KG\sum_{\alpha,a,X} p(\alpha)2^{-N}1_S(X)\bar m(a,X)=2KG.     \tag{8}
$$
In particular one may keep paths grouped differently for every target. No server is asked to identify the group of its real path.

**Arbitrary small backflow.** A sufficient condition independent of (2) is that, at fixed client tape, index and deterministic A strategy, varying B answers gives at most $D_f$ different A transcripts. There need not be a short list independent of the client tape. For instance $f$ bits of B output influencing A requests imply $D_f\le2^f$. Take $d=0,J=1,\rho=1$ and define
$$
 \Gamma_i(a)=\Pr_{\rm client}[\text{some B reply string yields }q
                                      \text{ at fixed }i,y].
$$
To complete to $\Gamma_i(a)$, keep exactly these client tapes and on each of them include **all** B paths, with failures as dummies. For fixed $i,\alpha,X$ we need
$$
             \sum_a 1_{S_{\alpha,a}}(X)\Gamma_i(a)\le D_f .          \tag{9}
$$
A subtlety is that the possible values at different forced $y$ might be different. The condition here holds against one fixed deterministic A strategy at a time, permitting $y$ to vary. Each consistent forced $a$ in (9) can actually be reached with that A strategy by playing its witnessing B string. This gives (9) after averaging the client tape. It holds for a fixed $f$-bit summary of B's answer stream that determines all A requests causally together with the client tape and A replies. It also holds when at most $f$ individual B bits are inspected for these requests, by a decision tree using previous A answers. A list-size bound solely separately for each $y$ is unnecessary and is **not** being used as sufficient. Consequently $W\le D_f$, and the log-squared bound tolerates $f=O(\log\log N)$ actual backflow bits with no restriction on how many other bits B sends. The superlog bound tolerates $f=o(\log N)$.

## 4. Placement, communication and the lower bound

Take $\eta,1/K$ sufficiently small in terms of $g$, and $L=O_g(G(1+C+\log G))$ sufficiently large in (6). Indeed $W\log(1/W)$ is bounded above on $[0,1]$ and $W=O_g(G)$. In the backflow case replace $G$ by $D_f$. After subtracting both TVs, the average covering probability is still $\Omega(g)$.

One fixed choice of public tables suffices **for a lower bound**. Sample one virtual $X$ and, when present, the common server tape. For each A transcript sample a representative tape from its posterior at this virtual database, then its tree and stopping point. For each B transcript sample an independent representative tape and its flat. Conditional on $X,i,a,b$ and the common tape the two original server tapes are independent and constrained only by their own transcript. Thus the expected covering probability is exactly the preceding one. Incoming names in the simulated simultaneous experiment are the original local transcripts on this virtual database, using *fresh* client and private server tapes. The marginals have average TV to their target means at most the original bounds when averaged over $X$ and the common tape. Choose a fixed table maximizing covering probability minus the sum of these two average TVs. This difference stays bounded below by a positive constant. One need not fix private tapes in the experiment itself. The chosen public table can be enormous and contains no information about the real database.

The simulated lengths in bits are
$$
              (u_A,\ u_B,\ d+(L-1)(w+1),\ w).                        \tag{10}
$$
The public names identify the matrices and each server returns its own rows on the real database. A covered pair determines $X_i$ on **every** real database. This statement is about average coverage over indices and simulated queries. It is enough for a lower bound and by itself does not give worst-index success or a fast PIR. Each simulated marginal can be coupled to its target mean, recording a lost pair as uncovered when a name changes. The two changes lose at most the stated **average** TVs. The resulting simultaneous distribution has perfect marginals and still covers a fixed positive fraction of all target–edge mass. The change of measure is on a simulated distribution, never on the original dialogue.

For clarity, let $\delta>0$ be this covered mass and $\ell$ the larger reply width in (10), at least one. The polynomial argument of [Ragavan v2 Lemmas 11.3, 11.6 and the last part of Remark 11.10](https://hexagonmath.org/pdf/2612.01006v2#page=117) applies with $\delta N$ in place of $N$. The starting polynomial vanishes on all the names on the chosen side. Use **only covered edges** at every derivative step. Each covered edge has to make a zero-to-nonzero transition. For each name and step there are at most $(2dk'+1)\binom{\ell+k'}{k'}$ targets making that transition by Lemma 11.6, where here $d$ is the curve dimension and $k'$ the degree. Charge using the unconditional private marginal, not the law conditioned on coverage. This gives, as in Corollary 11.7,
$$
      \log(\delta N)\le
       \frac{\min(u_A,u_B)}{k'}+\log\binom{\ell+k'}{k'}
                                  +7\log(\ell+k')\quad(k'\ge1).
$$
Lemma 11.8, or taking $k'$ a sufficiently small multiple of $\log N/\log(2+\ell/\log N)$ rounded down, gives (3). The original $d$ in (3) is the initial cell codimension. The proof makes no claim of affine reconstruction by the original decoder.

### What the result covers

* A single group suffices for every fixed-stream affine map described in §1. There can be arbitrarily many feedback bits. A mixture of such strategies with a short hidden controller also qualifies, including one whose strategy is chosen by private client coins. The matrices and support flats can differ by target.
* An example with a large range of feedback is B sending $YX$ and the user then sending A the masked pair $(Y+ce_j^\top,YX+ct)$ of the [collision construction](../pir-galactic-boolean-round/COLLISION.md). With fixed nonzero $c$, conditioning on the first matrix fixes $Y$. The random $t$ supplies a uniform affine offset. The entire likelihood for the pair is constant on a flat, even for a matrix with many columns. One can also randomize $c$ in a small list and pay for the list. The particular Walsh-norm argument from that file does not enter this proof.
* Uniformly randomizing every request to make it independent of the real index is not by itself the branch condition. The obstruction and exact calculations below test that distinction.

## 5. Two flats on paper can really cost exponentially many groups

The [local example in POSTERIOR §6](../pir-galactic-boolean-round/POSTERIOR.md) explains the distinction. Here is a quantitative check including arbitrary public cells and tags. Put $k\ge3$, $M=2^{k-2}$ and work on $M$ independent $k$-bit blocks. Write $D=2^k-2$ in this section. Let the piece before conditioning be $S$, the set of inputs with no constant block. Its uniform density is $(1-2^{1-k})^M\ge1/2$.

For a requested position $i$ in block $l$ and a nonconstant word $z$ on this block, include the marked atom of weight $1/D$ testing
$$
                 X_l\in\{z,(1-z_i)\mathbf1\}
$$
and guessing $z_i$. These are affine flats of codimension $k-1$. On $S$ exactly one test holds and it is correct. The **unmarked** forced probability is
$$
          m_i=1/D+(1/2-1/D)\,1_{\{X_l\in\langle\mathbf1\rangle\}} .   \tag{11}
$$
It is a sum of two nonnegative affine terms, and is even constant on $S$.

Fix any initial affine cell $P$ of codimension at most $d$. At most $d$ blocks have nonsurjective projection, because each such block contributes a nonzero independent equation supported there. For a surjective block, any group satisfying (2) that uses a positive part of a marked atom has weight $c_s$ at the corresponding nonconstant word, since no other atom contains that word. At its constant companion the same atom already accounts for all of $c_s$. Hence at most one atom per companion, even with fractional splitting. At least $D/2$ groups are needed for all atoms. Pairing $z$ with its bitwise complement attains this number, since $\{0,\mathbf1,z,z+\mathbf1\}$ is a plane.

Even the more general (4) cannot cheaply retain a substantial mass here. Normalize the real marked experiment locally by drawing $X$ uniformly on $S$ and taking the unique true $z=X_l$. Define $W_{\rm loc}=\mathbb E_{i,X\in S} D\Gamma_{i,P,T}$ and $\rho_{\rm loc}=\mathbb E_{i,X\in S}D\lambda'_{i,P,T,X_l}$. For arbitrary public $P$ and tags $T$ allowed above,
$$
 \rho_{\rm loc}\le
    \frac dM+
    \sqrt{\frac{\ln2}{2}\frac{d+\log J}{M}}+
    \frac{2 W_{\rm loc}}{D}.                                      \tag{12}
$$
Indeed, on a surjective block, test the completion on the two constant block values inside $P$ to get $\sum_z\lambda'_z\le2\Gamma$. For a uniform nonconstant block this bounds the retained fraction by $2\Gamma$. For the true block given the tags, add its conditional TV to uniform since the fractions are in $[0,1]$. The sum over blocks of their mutual informations with $(P,T)$ is at most $H(P,T)\le d+\log J$, by block independence on $S$ and the fact that each $P$ has at least a $2^{-d}$ fraction of the whole cube. Pinsker and Cauchy give (12), including a unit loss on exceptional blocks. Thus even $d+\log J=o(M)$ does not rescue this **local completion**. The normalization in (12) is the analogue of (5) after conditioning on this A event.

This is not a private PIR counterexample. In particular the B record singles out the requested block. It shows why replacing the *marked* branch count by the number of terms of (11), or assuming constancy only where the A response is feasible, would not justify the reduction.

## 6. Finite test with genuine backflow

The [script](feedback_check.py) uses four data bits in a $2$ by $2$ matrix. A sends the AND of the two diagonal bits, choosing whether the matrix is transposed. Call the oriented matrix $X$ and the reindexed target $(j,l)$. B receives that orientation and a uniform binary $2$ by $2$ matrix $Y$, and sends $Z=YX$. Choose an independent nonzero column $c$ with probabilities $(1/2,1/4,1/4)$ and a uniform two-bit row $t$. A receives $R=Y+ce_j^\top,\ d=Z+ct$ and sends two bits indicating zero columns of $RX+d$. The transcript lengths in the order of this note are $(8,5,3,4)$ bits. For each seed $RX+d=c(X_{j,\cdot}+t)$, giving the target by testing column $l$ and using $t_l$. At fixed database the orientation is fixed, B's mask is uniform, and $(R,c,X_{j,\cdot}+t)$ has a product law independent of the index. This proves both full-view TV bounds with value zero.

On forcing A, for fixed $R,d,c$ the coefficient in (2) is $\Pr[c]/64$ and the flat is given by every column of $RX+d$ lying in $\langle c\rangle$. A given actual B query tests $YX=Z$. The three completed tests have total weight $1/64$ at every point. Taking all groups at once without binning gives $W=4$ and retained mass one. In the $2$ by $m$ version the same completion costs $2^m$ but the binned bound (8) uses just three groups. This explains the role of trimming according to a virtual tag. It does not improve square-root PIR.

The [log](feedback.log) counts paths with the unequal $c$ probabilities as weights, not by treating the three values as equiprobable. It checks the actual views, the per-database and per-target marked laws, normalization on both the candidates and the ambient flats during the tree, and the bit constraint when a marked outcome is missing a row. It finds 472 A records with nonconstant likelihood **even on the A fibre**. The last lines test complementary pairs in §5. The asymptotic lower bounds and the minimum over fractional choices in §5 use the proofs above.
