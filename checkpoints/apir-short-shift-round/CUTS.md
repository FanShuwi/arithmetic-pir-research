# An adaptive PIR obstruction from tensor subspaces

This result is about the way servers access an array. It allows any number of interactive rounds, arbitrary client decoding, and a joint distribution of private and shared tapes independent of the database and target. There is no private database advice at the client. There is no hypothesis about additive translations, old masks or termination stages.

**Two examples of the conclusion.** Write $N=m^2$ words as an $m$ by $m$ array over a finite field $K$ of size $q$. Each server computes each answer word through at most $b$ linear measurements of that array, with coefficient matrices of rank at most $k$. All choices can be adaptive, including that of the next measurement. Further local processing and the answer functions can be nonlinear. Let the worst-case probability of a wrong answer be at most $\epsilon$ and the pairwise full-view statistical distances at each fixed database at most $\eta_L,\eta_R$.

* With **any fixed invertible linear recoding** of the database, the expected number $V$ of answer words from the two sites together, under a uniform database and a uniform target, satisfies
$$
                  bk V\ \ge\
             m(1-\epsilon/(1-1/q)-\eta_L-\eta_R).
$$
* With **any fixed bijection** between databases and arrays, including nonlinear maps, for instance if $\epsilon\le1/64$ and $\eta_L+\eta_R\le1/32$, one has
$$
                b^2 k V^2\ \ge\
                  \frac{1-h_2(1/8)}{64}\,m .                       \tag{1}
$$
Here $h_2$ is binary entropy. In particular for $b,k=O(1)$ the latter lower bound on downloaded words is $\Omega(N^{1/4})$. Below we give bounds for other error rates, rectangular sizes and any number of sites.

For $K=\mathbb F_{2^e}$ let the physical uploads have bit lengths $U_j$ and let $V_i^{\rm ans}$ count answer words at site $i$. The actual cost is $\sum_j U_j+e\sum_i V_i^{\rm ans}$ bits, or $\sum_j\lceil U_j/e\rceil+\sum_i V_i^{\rm ans}$ words of $e$ bits with separate upload padding. The inequalities bound the download component, hence give the same bit lower bounds for expected total and worst-case total. For a general field the fixed width is $\lceil\log_2 q\rceil$ bits. For compressed answers the most general statements below bound access dimensions. Converting those to wire bounds requires a justified relation to actual transmitted bits.

The **access bounds** matter. A single answer functional may have a full-rank matrix. A short answer may depend on many untransmitted measurements. A redundant nonlinear data representation need not be bijective. None of these situations is excluded by (1).

## 1. A subspace inequality for tensors

Let $V_1,\ldots,V_s$ be nonzero finite-dimensional vector spaces over $K$, $V=\bigotimes_i V_i$. For $U_i\le V_i$ put
$$
 H(U)=\sum_i V_1\otimes\cdots\otimes U_i\otimes\cdots\otimes V_s.
$$
It is the kernel of the quotient tensor map onto $\bigotimes_i(V_i/U_i)$, as seen in bases extending the subspaces. Call the event $T\in H(U)$ a cover of $T$. All probabilistic statements allow arbitrary correlations between the $U_i$.

**Lemma.** For each $T\ne0$ there are fixed flags of subspaces $W_{ij}\le V_i$ and nonnegative real $a_{ij}$ satisfying
$$
       \sum_j a_{ij}\dim W_{ij}=1\quad \text{for every }i .
$$
For every cover of $T$ one has
$$
                 1\ \le\ \sum_{i,j}a_{ij}\dim(U_i\cap W_{ij}).     \tag{2}
$$
Consequently if for each $i$ the marginal law satisfies
$$
               \mathbb E\dim(U_i\cap W)\le \theta_i\dim W
                         \quad\text{for all } W\le V_i,            \tag{3}
$$
the cover probability is at most $\sum_i\theta_i$. More generally, for any fixed subspace $S\le V$ of dimension $l$,
$$
               \Pr[S\cap H(U)\ne0]\le l\sum_i\theta_i .           \tag{4}
$$
If (3) holds only under reference marginal laws and the true marginal laws are within TV distances $\eta_i$ of those laws, add **$\sum_i\eta_i$ once** to either probability bound.

**Proof of (2).** Choose ordered bases in all modes and a real weight on each basis vector, with the sum of the weights in each nonzero tensor coordinate of $T$ at least one. Minimize the sum of squares of all weights over bases and weights. A minimum exists since the field is finite, the constraints are closed and all weights one are feasible. No optimal weight is negative since clipping it to zero improves the objective. Write $w$ for an optimum and $M=\|w\|_2^2>0$. In each mode keep the nested subspaces spanned by the vectors of weight at least each positive level.

One may change to **any** bases adapted to these flags, giving the new vectors their corresponding level weights. Feasibility persists. Each old vector is a combination of new vectors of at least its old weight, so no expansion generates a coordinate of total weight below one. In each mode in addition adapt to $U_i$. To do so, extend bases of the intersections from the smallest flag subspace to the largest, at each step also completing to a basis of the flag subspace. The new intersection vectors chosen modulo the smaller intersection remain independent modulo the smaller flag subspace. The final step uses $V_i$, with weight zero if needed.

In these bases let $w'$ be 1 on basis vectors of $U_i$ and 0 elsewhere. A cover implies feasibility of $w'$ by the coordinate description of $H(U)$. Optimality along the segment from $w$ to $w'$ gives
$$
                       \langle w,w'\rangle\ge M .
$$
For $w'$ equal to one on a whole single mode and zero on the others, the sum per coordinate is exactly one. The vector $(w+t w')/(1+t)$ is then feasible for both signs of sufficiently small $t$. Differentiation of its squared norm gives $\langle w,w'\rangle=M$. Hence the sum of weights in each mode is $M$. Write the weights as positive level increments times the indicators of the nested threshold subspaces, starting at level zero. Take these increments divided by $M$ for $a_{ij}$. This gives (2) and its normalization. The argument uses real weights only in the optimization.

**Proof of (4).** For $l=0$ it is immediate. For a basis $S_1,\ldots,S_l$ take
$$
         T_*=\sum_{\pi\in{\mathfrak S}_l}\operatorname{sgn}(\pi)
                   S_{\pi(1)}\otimes\cdots\otimes S_{\pi(l)} .
$$
This is nonzero in every characteristic, by extending the given list to a basis. Its image under the $l$ copies of the quotient map is zero precisely when the images of the $S_j$ are dependent, by alternation and the same basis argument. This is a cover of $T_*$ with the same subspaces repeated in $sl$ modes. Apply (2), obtaining (4). For the TV variant, given the true tuple couple each actual marginal to its reference by a maximal coupling, drawing the replacement conditionally on that marginal. With probability at least $1-\sum_i\eta_i$ no subspace changes. Use the replacement tuple in (4), repeating the same replacement in all its $l$ copies. This proves the claimed leakage accounting.

## 2. Access model and a conditioning procedure

Write $m_i=\dim V_i$, $N=\prod_i m_i$. The encoded data $Y\in V^*$ is a fixed bijective public re-expression of $N$ records $X_x\in K$. A pairing $\langle T,Y\rangle$ is a linear measurement. At each target and each fixed joint tape the protocol is deterministic. Assume its executions can be partitioned into leaves with the following properties.

1. Every leaf fixes the output, and its set of encoded databases is exactly an affine coset of $S^\perp$ for some test space $S\le V$ attached to that leaf. Leaves may refine the visible transcript.
2. Along an actual execution there is an assigned subspace $U_i\le V_i$ determined by the **local view at site $i$**, with $S\subseteq H(U)$. The $U_i$ need not be constant on the whole leaf.

For example, refine the computation by all linear test results used in the execution, even those never sent on the wire. When choices are made from the tapes, prior messages and these results, all databases giving those linear values follow the same path and conversely. Their test vectors span $S$. If the test at site $i$ has flattening rank at most $k$ along mode $i$, include its mode-$i$ support in $U_i$. This support is the image of the matrix formed with index $i$ as the row and the remaining indices as the column. Its dimension is at most $k$. With at most $b$ tests per answer word, $\dim U_i\le kbV_i^{\rm ans}$ and $\dim S\le b\sum_i V_i^{\rm ans}$. Any additional data dependence in preprocessing, branching, silence, lengths or timing has to respect the two properties. This model does not make such dependence free.

Let $d_i$ be the mean dimension of $U_i$ and $B$ the mean dimension of $S$, using independent uniform $Y$, uniform target, and honest tapes. Denote the worst-case correctness error by $\epsilon$, and the maximum pairwise TV distance of the full local views of site $i$ at fixed database by $\eta_i$. Put $\eta=\sum_i\eta_i$. For any **fixed distribution on $Y$ independent of the target**, the law of $U_i$ for any one target is within TV $\eta_i$ of its law for the uniform target. This follows by data processing and averaging of the fixed-database bounds. This use of privacy includes every round and the private computations at that site.

Here is an auxiliary procedure used solely for the proof. Fix $\theta_i>0$. Given a uniform distribution on an affine cell having free subspace
$$
               H(A)^\perp=\bigotimes_i A_i^\perp\le V^* ,
$$
work in $\bar V_i=V_i/A_i$. Use bars for projected spaces. If
$$
         \mathbb E[\dim(\bar U_i\cap W)\mid\text{cell}]
                      >\theta_i\dim W                              \tag{5}
$$
for some $i,W\le\bar V_i$, enlarge $A_i$ by $W$ (take its inverse image). Use the uniform target in (5), without looking at the actual requested address. Condition further on the newly determined coordinates of $Y$ on $H(A)$, in a basis extending the previously determined coordinates. Choose each next move by a fixed rule depending only on the cell. Start with $A_i=0$ and stop where there is no violation. At most $\sum m_i$ strict dimension increases occur on a path. Each resulting cell is uniform and affine with exactly the stated free subspace. Let $Z$ denote the final cell.

At an increase by $W$ the projected dimension of $U_i$ in every execution drops by $\dim(\bar U_i\cap W)$. Hence, on the same underlying database and tapes throughout the procedure, the expected drops telescope. Taking expectations of (5) gives
$$
 \mathbb E\dim A_i(Z)\le d_i/\theta_i,\qquad
 \frac{\operatorname{Ent}(Z)}{N\log_2 q}\le
                       \sum_i\frac{d_i}{m_i\theta_i}.               \tag{6}
$$
For the entropy statement use $\operatorname{Ent}(Y\mid Z)=\mathbb E[\prod_i(m_i-\dim A_i(Z))]\log_2 q$ and the union bound on the lost fraction of dimensions. The choices of the spaces depend only on previously exposed values, so no extra description is needed in this entropy calculation. Nothing from this procedure is communicated by the protocol.

On **each** final cell the projected spaces have reference marginals satisfying (3). For a fixed target, only the stated TV loss $\eta$ is needed there. When an affine leaf intersects the cell, its restriction is an affine leaf with test space the projection $\bar S$ of $S$. This follows from restricting the linear equations to the free subspace. Also $\bar S\subseteq H(\bar U)$. If some quotient factor is zero, the projected tensor space is zero and the intersection bound holds trivially.

## 3. Invertible linear recoding

Assume first $X_x=\langle T_x,Y\rangle$ for a basis of tensors $T_x$. Conditional on any fixed target, tapes and leaf, this functional is uniform on $K$ if $T_x\notin S$. Indeed it then takes all values equally often on the affine leaf. The best fixed output has conditional error $1-1/q$. For uniform data at each target,
$$
        \Pr[T_x\in H(U)]\ge 1-\epsilon/(1-1/q).
$$
For this part use the subspace enlargement of (5) **without conditioning on any new data**. Start at zero and always use the unconditional marginals. The same telescoping gives deterministic $\dim A_i\le d_i/\theta_i$ at the end. Put $\rho=1-\epsilon/(1-1/q)-\eta$. If $\sum_i d_i/m_i<\rho$, choose $\theta_i>d_i/m_i$ with $\sum_i\theta_i<\rho$. Every quotient factor is nonzero, so some $T_x$ has nonzero image. The cover probability of this image at that target is at most $\eta+\sum_i\theta_i$ by §1, yet every original cover projects to a cover. This contradicts the last display and proves
$$
                \sum_i d_i/m_i\ge 1-\epsilon/(1-1/q)-\eta .         \tag{7}
$$
This proof also works for a fixed affine recoding by discarding known offsets. More generally one can replace the leaf description in this part by the condition that the output on the actual path is unchanged under all perturbations in $H(U)^\perp$ and that those cosets partition the databases for fixed tapes and target. No bound on $B$ is needed in (7).

## 4. Arbitrary bijective recoding

Use the full conditioning procedure (5). On a final cell and at a fixed target $x$, compare two experiments. Both draw two independent joint tapes of the protocol. The **common-data** experiment runs both on the same uniform encoded database in the cell. The **independent-data** experiment uses independent uniform encoded databases in that cell. Write $\bar S_1,\bar S_2$ for the test spaces of the restricted leaves. Put
$$
        p_{\rm hit}=\Pr_{\rm ind}[\bar S_1\cap\bar S_2\ne0] .
$$
For fixed tapes and two leaves with zero intersection the probabilities of that leaf pair agree in the two experiments. In fact the two affine systems on the cell have independent rows after taking bases, so their joint probability is $q^{-\dim\bar S_1-\dim\bar S_2}$, exactly the product of their probabilities. This remains true for adaptive choices since it is a statement about the completed leaves. Thus the total mass of the exceptional leaf pairs is also the same. The difference in probabilities of any event determined by the tapes and the two leaves is at most $p_{\rm hit}$, after averaging the tapes.

In the independent-data experiment, fix the first execution. By (4) on the second execution and the final-cell property,
$$
 p_{\rm hit}\ \le\ \eta+
       \mathbb E[\dim\bar S_1\mid Z,x]\sum_i\theta_i .
$$
The fixed subspace in (4) is the first projected test space. The second projected test space is contained in $H(\bar U)$ for the second run. Independence at this step is the reason for comparing the two experiments. Averaging over cells and a uniform target gives
$$
                     \mathbb E p_{\rm hit}\le\eta+B\sum_i\theta_i. \tag{8}
$$

Let $p_a=\Pr[X_x=a\mid Z]$ and $e_{Z,x}$ be the conditional error. Guessing the most likely $X_x$ from $Z$ has error
$$
             1-\max_a p_a\le 1-\sum_a p_a^2
                         \le 4 e_{Z,x}+p_{\rm hit}.                \tag{9}
$$
Indeed on independent data the true values differ with probability $1-\sum p_a^2$. The two outputs can change this event with probability at most $2e_{Z,x}$. On common data the outputs differ with probability at most $2e_{Z,x}$. Apply the leaf comparison to the output disagreement event.

A second estimate works even at many constant error rates. Given $Y$ in the cell, let $g(Y)$ be the probability vector of the output over its tapes, and $\bar g$ its mean. The difference in the probabilities of output agreement on common versus independent data is $\mathbb E\|g(Y)-\bar g\|_2^2$, hence at most $p_{\rm hit}$. Assume outputs in $K$, mapping any failure symbol to an arbitrary word first. With $\mathbf e_a$ the real coordinate vector and $p=(p_a)_a$,
$$
 1-e_{Z,x}=\langle p,\bar g\rangle+
  \mathbb E\langle\mathbf e_{X_x}-p,g(Y)-\bar g\rangle
   \le\max_a p_a+\sqrt{(1-1/q)p_{\rm hit}} .
$$
We used Cauchy–Schwarz and $1-\|p\|_2^2\le1-1/q$. These two estimates and (8) show that the mean guessing error is at most
$$
 \begin{split}
  t&=\eta+B\sum_i\theta_i,\\
  \delta&=\min(1-1/q,\ 4\epsilon+t,\ \epsilon+\sqrt{(1-1/q)t}).
 \end{split}
$$

The elementary entropy bound for a guess with error $v$ is $h_2(v)+v\log_2(q-1)$, by first telling whether the guess is wrong and if so specifying one of the other symbols. Apply it conditionally and use subadditivity and concavity. The bound increases through $v=1-1/q$. Since $X$ consists of $N$ independent uniform words and $Z$ is a function of $X$, (6) gives
$$
 \boxed{\displaystyle
       \sum_i\frac{d_i}{m_i\theta_i}\ \ge\
       1-\frac{h_2(\delta)+\delta\log_2(q-1)}{\log_2 q}.}            \tag{10}
$$
This is valid for every positive choice of the thresholds, with no computational restriction.

For $s$ equal dimensions $m_i=m$ and the error parameters of (1), take $\theta_i=1/(32sB)$ if $B>0$. Then $\delta\le1/8$. Also $2v\le h_2(v)$ on $[0,1/2]$ by concavity and $\log_2(q-1)\le2\log_2(q/2)$. Thus the entropy ratio is at most $h_2(1/8)$. For $B=0$ outputs are independent of the data, impossible here. We obtain
$$
            B\sum_i d_i \ge (1-h_2(1/8))m/(32s).
$$
Use $B\le bV$ and $\sum_i d_i\le bkV$ to get (1) when $s=2$. The constants can also be adjusted with the second error estimate in (10). For example it gives a positive constant for each fixed $\epsilon<1-1/q$ with sufficiently small $\eta$.

**Zero error variant.** If the projected leaf dimensions have a worst-case bound $B_*$, take $\eta+B_*\sum_i\theta_i<1/2$. At any final cell with a nonconstant target, choose a least likely target value of positive probability, at most $1/2$. Fix first tapes and a positive-mass leaf returning that value. Under zero error the second execution agrees with it with probability one on a common database drawn uniformly from that leaf. For independent data it agrees with probability at most $1/2$. The same comparison, now conditional on that fixed first leaf, upper bounds the difference by $\eta+B_*\sum_i\theta_i$, a contradiction. Indeed each second leaf disjoint in test space from the first has unchanged probability on conditioning. All targets are therefore constant on each final cell. Bijectivity forces singleton cells and (6) gives $\sum_i d_i/(m_i\theta_i)\ge1$.

## 5. Checks and examples

**The inequality.** [cuts.py](cuts.py) implements (2) for every nonzero binary $2\times2\times2$ tensor. For each fixed coordinate support, let $L$ be the matrix with one row for each nonzero entry. This row has one 1 per mode at its coordinate index. A feasible $w=L^\top c$ with $c\ge0$ and tight constraints on the nonzero entries of $c$ minimizes the norm, since $\langle w,z-w\rangle=\langle c,Lz-Lw\rangle\ge0$ for every feasible $z$. The script finds such a certificate for every support with exact fractions. It takes the minimum over all 216 ordered product bases per tensor. Direct containment is checked by testing against products of annihilating forms for each of the 125 tuples of subspaces. There are 31,875 comparisons including 20,820 covers. See [the output](cuts.log).

**Equality in (7) for two modes.** In the same program take the four nonsingular binary $2\times2$ matrices of row-major little-endian masks $6,7,9,11$. They form a basis, so storing $Y$ with the four original records equal to their pairings is an invertible linear recoding. For requested matrix $M$ take a uniform nonzero column $u$, the unique nonzero $w$ with $w^\top u=0$, and $v=M^\top w$. The two servers get $u,v$ respectively and return $u^\top Y$ and $Yv$. In the quotient by the line of $u$, the coefficient matrix is determined by $w^\top M=v^\top$. Thus $M=ua^\top+bv^\top$ for suitable client-known vectors $a,b$, giving the record. Both marginals are uniform on the three nonzero vectors for every target. At any fixed data all further computations are deterministic, so both full-view TVs are zero. There is no error. Each site's two measurements have a common one-dimensional support along its own mode. Thus $d_1=d_2=1$ and (7) is tight. The cost is two bits up and two down on each side, eight one-bit words overall.

A second run sometimes shortens the right reply after observing the first left answer bit. It sends an additional flag on the right and, if the first bit was 1, requests only the first right answer bit with probability $1/4$. A missing bit is guessed fairly. The program computes the maximum error $1/12$ and the separate TVs $0,1/6$ by enumeration. The total length is eight or nine bits. The flag is visible and the TV test includes it.

**Adaptive nonlinear recoding.** [adaptive.py](adaptive.py) uses a basis of nine invertible binary $3\times3$ matrices $M_i$ with $M_0+M_1$ the indicator of the first entry. The encoded array is $Y$. Write $b=Y_{00}$. The nine requested bits are the nine pairings in this basis, swapping entries 2 and 3 when $b=1$. Numbering starts at zero. From the requested bits at 0 and 1 one recovers $b$ by XOR and can undo the swap. All 512 inputs are tested for bijectivity, and a witness rules out linearity.

L first sends $b$. For the target matrix $M$ determined after this answer, use a uniform nonzero vector $u$ in dimension three and the plane $P=M^\top u^\perp$. L gets $u$ and R gets the first two nonzero vectors of $P$ in numeric order. In the full experiment L returns $u^\top Y$ and R returns $Yv$ for the two plane basis vectors $v$. Since $M$ projects to zero in the joint quotient by the line and plane, the chosen linear tests suffice. Each site also gets one branch flag, a common independent fair bit. The other branch takes just one test from each group and guesses fairly, to include an actual correctness error and pairs of leaves with disjoint test spaces. The worst-case error of this mixture is $1/4$. At each fixed $Y$ the plane is uniform regardless of the chosen matrix, and the left input is uniform. Both full-view distances are zero. There is one initial bit down, then four bits up to L and seven up to R, then three and six bits down or one and one. The totals are 21 or 14 one-bit words. The small instance tests the identities independently of the low-error specialization of (10).

The [log](adaptive.log) checks 64,512 choices of database, target, direction and branch. Exposing the first row as in (5) leaves maximum densities $3/7$ and $2/3$. In each of the eight resulting cells the program compares common and independent inputs at all tape pairs for the measurement choices. Independent final guesses do not affect the partitions. With intersection dimension $j$ each positive common-data pair probability must be exactly $2^j$ times its independent-data probability. The program checks this by direct frequencies, including all 101,376 pairs of leaves in the tests with $j=0$.
