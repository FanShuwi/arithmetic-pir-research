# An adaptive access bound with redundant, nonlinear storage

Extending [CUTS](CUTS.md) to even two extra bits requires care. With seven independent data bits encoded into nine, our example has 2,688 pairs of restricted measurement plans with disjoint test spaces. In **1,344** of those cases the joint leaf distribution on a common array differs from the one on independent arrays. The largest distance is $1/2$. The independence used for a bijection fails here.

The idea is to expose some additional data only in the proof. Whenever a pair of adaptive observation trees detects too much of the redundancy, expose a tensor subspace that specifies their two leaves. Its cost is charged against the decrease in entropy deficit. At all other times one can afford to compare leaf probabilities with those on an unrestricted affine space.

## 1. Statement

Use $s$ servers and the access model of [CUTS §§1–2](CUTS.md), with the following change. The database of $N$ words in $K$ is encoded into the common tensor array $Y$ by a fixed deterministic injection. Write
$$
 q=|K|,\qquad m_i=\dim V_i,\qquad L=\prod_i m_i\ge N,\qquad
 R=(L-N)\log_2 q .
$$
Thus $R$ is redundancy **in bits**, and the map to $L$ symbols can be arbitrarily nonlinear. The access restriction refers to observations of this array. Other stored information used in an execution must be accounted for by the same access model. As before, there is no client advice about the database. All tapes are independent of the database and target. The correctness error bound $\epsilon$ is worst-case. The maximum TV distances between the complete views on different targets at each fixed database are $\eta_i$, with $\eta=\sum_i\eta_i$.

More precisely, for each tape and target there is an affine-leaf partition of the ambient array space, with fixed output per leaf, agreeing on valid arrays. For every actual execution there are spaces $U_i$ determined by each site's local view such that the leaf test space $S$ satisfies
$$
 S\subseteq H(U)=\sum_i V_1\otimes\cdots\otimes U_i\otimes\cdots\otimes V_s .
$$
One may refine an execution to include all of its adaptive linear observations. If only valid inputs are specified, their terminating paths in a deterministic linear observation tree define disjoint ambient affine leaves. Uncovered invalid arrays can each be given a dummy singleton leaf. No privacy, error, cost or access condition is imposed on invalid arrays.

Let $B=\mathbb E\dim S$, $d_i=\mathbb E\dim U_i$ and $d=\sum_i d_i/m_i$, with a uniform database, uniform target and honest tapes. If $\epsilon\le1/64$ and $\eta\le1/32$, then
$$
       (32sB+512R)d\ \ge\ (1-h_2(1/4))\,N/L .                    \tag{1}
$$
Here $h_2$ is binary entropy. This is an **expected** access statement with no maximum depth requirement. For two servers, $L=m^2$, suppose at most $b$ linear tests per answer word, including untransmitted tests, each of matrix rank at most $k$. Choices of tests, messages and outputs can be adaptive and nonlinear subject to the stated access conditions. With $V$ the expected total number of answer words from both sites, $B\le bV$, $d\le kbV/m$. Therefore
$$
      \boxed{(64 b V+512R) k b V\ \ge\ (1-h_2(1/4))\, N/m.}       \tag{2}
$$
In particular, with bounded $b,k$, $L=O(N)$, the download is
$\Omega(\min\{N^{1/4},\sqrt N/R\})$ words, with the second term interpreted as infinite at zero. The $N^{1/4}$ order still holds with $O(N^{1/4})$ extra **bits**. The bound can become trivial with large redundancy, many hidden tests or high ranks. At zero redundancy CUTS gives better constants and a stronger linear case.

For $K=\mathbb F_{2^e}$, per execution write $U_j^{\rm bits}$ for the individual uploads and $V_i^{\rm ans}$ for the actual reply word counts. The raw total is $\sum_j U_j^{\rm bits}+e\sum_i V_i^{\rm ans}$ bits. Full words cost $\sum_j\lceil U_j^{\rm bits}/e\rceil+\sum_i V_i^{\rm ans}$ words of $e$ bits each. In particular the expected total in bits is at least $e$ times any lower bound on $V$ obtained from (2). Storage in excess of the database is a parameter of the lower bound, with no communication credit. There is no automatic conversion of (1) to answer cost in the absence of a relation between access and answer length.

## 2. Two ways to refine a cell

A cell specifies the restriction of $Y$ to $H(A)$ for some tuple of subspaces $A_i\le V_i$. Use the actual conditional distribution $P$ of the encoded data in the cell and the uniform ambient distribution $Q$ on the whole affine cell, valid or invalid. Only positive $P$-mass cells are processed. Work in the quotient by $H(A)$, a tensor product of $V_i/A_i$. A bar indicates projection there. The deficit at the cell is
$$
     D(P\|Q)=\Big(\prod_i(m_i-\dim A_i)\Big)\log_2 q-H_P(Y),
$$
where $D$ is relative entropy in bits. Its initial value is $R$.

Fix $\theta_i>0$ and $\kappa>0$. Start with all $A_i=0$. Make choices of refinements by fixed rules depending only on the current cell. In particular these choices do not depend on the actual target or any actual protocol tapes.

**Direction refinement.** If for some $W\le V_i/A_i$ the true conditional mean at a uniform target satisfies
$$
       \mathbb E[\dim(\bar U_i\cap W)\mid\text{cell}]
                     >\theta_i\dim W ,
$$
increase $A_i$ by $W$ and expose the additional coordinates on $H(A)$, as in CUTS. Immediately continue the procedure in each child. Along a path the projected dimension of $U_i$ drops by the measured intersection. Other refinements can only decrease that dimension. The tower property applied to these drops shows that the expected total increase of $\dim A_i$ from these moves is at most $d_i/\theta_i$.

**Observation refinement.** For a fixed target and two fixed tapes consider the pair of leaves reached on a *common* array. Let $D_*$ be the relative entropy of the two-leaf law under $P$ relative to that under $Q$. Define the cost for this pair of trees by
$$
 c_*=\mathbb E_P \sum_i
       \frac{\dim\bar U_i^{(1)}+\dim\bar U_i^{(2)}}{m_i}.
$$
If $D_*>\kappa c_*$ for any such choice, use one violating choice. For each leaf pair of positive $P$-mass, its intersection in the current cell has projected tests $\bar S_1+\bar S_2$. Choose enlargements of the $A_i$ of minimum summed normalized dimension increase whose additional tensor space contains these tests. Such a choice exists with cost at most the normalized sum inside $c_*$ for **every** actual array following the pair. Indeed one may add the two spaces $\bar U_i^{(1)}+\bar U_i^{(2)}$ at each mode. The minimum can be chosen using just the leaf pair. It does not require $U_i$ to be constant there.

Partition this pair of leaves further by the new tensor coordinates. These coordinates together with the old ones already specify the leaf pair, since they include all its linear tests. Every child is a full ambient affine cell of the stated form, even though different pairs can use different enlargements. The children from different leaf pairs are disjoint by the ambient partition property. For pairs of zero true mass one may complete with dummy singleton cells. Under $Q$, each child has probability $q^{-l}$ where $l$ is the added tensor-space dimension for that child.

The expected normalized increase of mode dimensions is at most $c_*$. The expected decrease of the deficit is the divergence between the child distributions under $P$ and $Q$, by splitting the defining log likelihood ratio into the child ratio and the conditional ratio. Grouping by the leaf pair shows that this decrease is at least $D_*$. This uses nonnegativity of conditional divergence, and applies to direction refinements as a nonnegative decrease as well. An observation refinement has $D_*>0$. If a positive-mass pair needed no new tests, it would fill the whole ambient cell, giving $D_*=0$. Thus along every path followed under $P$ a refinement strictly increases some dimension. There are at most $\sum m_i$ such steps.

Stop when neither refinement applies and denote the resulting cell by $Z$. With the two charges above,
$$
 \mathbb E\sum_i\frac{\dim A_i(Z)}{m_i}
          \le \sum_i\frac{d_i}{m_i\theta_i}+\frac{R}{\kappa}.
$$
Also the conditional entropy of $Y$ given $Z$ is at least the expected full-cell dimension times $\log_2 q$ minus the initial deficit $R$. Subtract from $H(Y)=L\log_2 q-R$ and use $1-\prod(1-a_i)\le\sum a_i$ for $0\le a_i\le1$ to obtain
$$
       H(Z)\le L\log_2 q
                  \left(\sum_i\frac{d_i}{m_i\theta_i}+\frac R\kappa\right). \tag{3}
$$
The choice of the further refinement from the observed pair does not require a separate entropy term. This is why it was important that each child under $Q$ be a whole affine cell.

## 3. Comparing two runs

Fix a terminal cell, target and two tapes. Write $P_c,Q_c$ for the two-leaf laws with common data under $P,Q$ respectively. Write $P_i,Q_i$ for the laws with independent data, that is, the products of the two corresponding marginals. The subscripts $c,i$ in this paragraph indicate common or independent data. Let $E$ be the set of pairs with $\bar S_1\cap\bar S_2\ne0$. On its complement $Q_c=Q_i$ pointwise by the independence of the linear equations in the uniform affine cell. This need not hold for $P$.

Set $\tau=\operatorname{TV}(P_c,Q_c)$. Marginalization and the product triangle inequality give $\operatorname{TV}(P_i,Q_i)\le2\tau$. Summing the positive parts of $P_i-P_c$ separately on $E$ and its complement gives
$$
                  \operatorname{TV}(P_i,P_c)\le P_i(E)+3\tau.         \tag{4}
$$
In particular the exceptional probability here uses the **actual independent** distribution. By Pinsker's inequality $\tau^2\le(\ln2) D_*/2$. For completeness, group the two laws by the set where the first mass exceeds the second. The two resulting Bernoulli parameters differ by $\tau$. Their divergence in natural logs as a function of the first parameter has minimum zero at the second and second derivative at least 4, proving the estimate by convexity and continuity. Grouping cannot increase divergence by the same conditional calculation as in §2.

Average over $Z$, a uniform target and two independent honest tapes. At terminal cells $D_*\le\kappa c_*$. Since $\mathbb E c_*\le2d$, we obtain $\mathbb E\tau\le\sqrt{(\ln2)\kappa d}$. The mean of $P_i(E)$ is at most $\eta+B\sum_i\theta_i$. To see this, keep the target and cell fixed and expose the first actual independent run. The second run's site marginals satisfy the density test up to the specified TV costs relative to a uniform target. This follows by averaging the fixed-database, full-view bounds over the true cell, which was built without using the actual target. Use [CUTS §1, (4)](CUTS.md) on the first projected test space, with the second projected site spaces. A hit requires a nonzero intersection with their tensor cover. Average the first dimension, which is at most $B$ in the overall mean. Thus (4) costs at most
$$
              t=\eta+B\sum_i\theta_i+3\sqrt{(\ln2)\kappa d}
$$
on average. No privacy assumption on the uniform **ambient** data was used.

The leaf comparison from [CUTS §4](CUTS.md) now applies. For example, the two true values disagree on independent data with probability $1-\sum_a p_a^2$ given the cell and target, where $p$ is the conditional target-word law. Replacing truth by the two outputs costs at most twice the conditional error in either experiment. Outputs are determined by the tapes and leaves. Their disagreement probability changes by at most the TV of the leaf laws. Guessing the most likely word from the cell therefore has mean error at most $\delta=\min(1-1/q,4\epsilon+t)$. The covariance version in CUTS allows including $\epsilon+\sqrt{(1-1/q)t}$ in this minimum.

Since all $N$ words are independent and uniform before conditioning, the per-word guessing entropy bound and (3) give
$$
 \sum_i\frac{d_i}{m_i\theta_i}+\frac R\kappa
 \ \ge\ \frac NL
  \left(1-\frac{h_2(\delta)+\delta\log_2(q-1)}{\log_2 q}\right).     \tag{5}
$$
For (1) take $\theta_i=1/(32sB)$ and $\kappa=1/(512d)$. If either denominator is zero the protocol cannot attain the stated accuracy, since almost surely its leaves have no tests. With the given error rates, $4\epsilon+t\le1/8+3\sqrt{(\ln2)/512}<1/4$. The entropy ratio at $1/4$ is at most $h_2(1/4)$ since $\log_2(q-1)\le2\log_2(q/2)$ and $h_2(1/4)\ge1/2$. This proves (1). The parameters in (5) can also be adjusted for other fixed errors and leakages.

## 4. A check with two redundant bits

Use the bijection from [adaptive.py](adaptive.py) on $3\times3$ binary arrays. Number bits starting at zero. From seven independent bits $X_0,\ldots,X_6$ make nine by adjoining $X_7=X_0X_1$ and $X_8=X_2X_3$. Apply the inverse of that bijection to get the stored array. The 128 valid arrays contain zero and span dimension nine, so no restriction to a seven-dimensional ambient linear space describes them. The adapted protocol still uses only targets 0 through 6. It reads the first bit, then makes the same conditional choice of matrix as in CUTS. The branch requesting only two further tests is taken with probability $1/64$, in which case the client guesses fairly. Otherwise the answer is exact. At every fixed database the two views separately have TV zero, and worst-case error is $1/128$.

The initial fixed request costs zero bits and its answer one bit. Subsequent uploads are four bits to the left and seven to the right, including a flag at both. Further downloads are three and six bits or one and one. The totals are 21 or 14 one-bit words. [extra.py](extra.py) tests every valid array and address and both local laws with integer tape weights.

After exposing the first row, the script fixes the conditional choice of matrix and tests two independent observation plans on the same or independent encoded data, comparing with the ambient uniform laws. It uses exact integer counts for independence, rational distances for (4) and floating-point logs with stated tolerances for the entropy checks. Among 10,976 pairs indexed by cell, target and tapes, 2,688 have disjoint test spaces. Half of these have dependent outcomes on actual data. In 3,920 cases the script also constructs the whole additional row and column exposure, compares the entropy deficit before and after refinement, and checks that the mean decrease pays at least the observation divergence. See the [log](extra.log). The example checks the mechanisms, without asserting that the numerical constants of (2) are useful at this size.
