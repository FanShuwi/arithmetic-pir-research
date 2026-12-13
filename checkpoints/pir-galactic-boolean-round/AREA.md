# A sharp entropy bound for real approximate two-query codes

Research note, 13 December 2026. All entropies and unqualified logarithms are in bits. This is an independent result about a restricted geometry that arises when trying to build noisy PIR. It does not prove a lower bound for arbitrary two-server PIR. The argument is a mathematical proof, with no claim about priority or independent peer review.

## 1. The bound

We use [Briët, Dvir, Hu and Saraf, arXiv:1402.6952v1](https://arxiv.org/pdf/1402.6952v1), Definition 1.2, writing $M$ for their blocklength and $d$ for their dimension. Points $v_1,\ldots,v_M\in\mathbb R^d$ may repeat. For each $i\in[d]$, let $E_i$ be a matching of pairs of distinct indices in $[M]$. The matchings for different $i$ need not be disjoint. Put
$$
 w_i(v,w)=\|\operatorname{Proj}_{\operatorname{span}\{v,w\}}e_i\|_2 .
$$
It is the largest possible absolute $i$-th coordinate of a unit vector in the indicated span, with value zero for the zero space.

**Theorem.** For $M\ge1$,
$$
 \boxed{\ \frac2M\sum_{i=1}^d\sum_{\{j,k\}\in E_i}
                  w_i(v_j,v_k)^2\le \log(2M).\ }                 \tag{1}
$$
If one uses the weight of the **difference** instead, one has
$$
 \frac2M\sum_i\sum_{\{j,k\}\in E_i}
     \frac{|v_{j,i}-v_{k,i}|^2}{\|v_j-v_k\|^2}\le\log M,         \tag{2}
$$
where $0/0=0$. No bounded ratio of edge lengths is required.

For a two-query $(\alpha,\delta)$-approximate code in the above definition, $\sum_i |E_i|\ge\delta d M$ and each indicated weight is at least $\alpha$. Hence
$$
        \log(2M)\ge 2\delta\alpha^2 d.
$$
For $M\ge2$ this implies $\log M\ge\delta\alpha^2 d$, the order proposed immediately after Theorem 1.3 in that paper. The comparison is to that specific conjectural dependence, including for small $\alpha$. Theorems 1.3, 1.4 and 1.7 there treat the general case at the square-root scale, large $\alpha$, and simple codes with bounded lengths, respectively.

Both displayed constants are attained. For (2) use the sign cube with the coordinate flips. For (1) take just the $2^{d-1}$ sign vectors with first coordinate $+1$, $d\ge2$. For $i>1$ flip coordinate $i$. For $i=1$ flip every coordinate except the first. The span contains $e_i$ in every case, by a difference or a sum. Thus the two sides in (1) are both $d$.

## 2. Gaussian observation and a matrix

For a finite-valued random vector $X$ in a finite-dimensional Euclidean space, let $G$ be an independent standard Gaussian, $Y_s=\sqrt{s}X+G$. Define the positive semidefinite matrix
$$
 \mathcal A(X)=\frac{1}{2\ln 2}\int_0^\infty
         \mathbb E\,\operatorname{Cov}(X\mid Y_s)\,ds .
$$
Two facts will be used.
$$
 \operatorname{tr}\mathcal A(X)=H(X),\qquad
 \mathcal A(X)\succeq \sum_l \Pr[L=l]\,\mathcal A(X\mid L=l).     \tag{3}
$$
On the right the notation means applying the same construction to the conditional input law, with fresh independent Gaussian noise. Any finite auxiliary label $L$ may be coupled to $X$. In particular it may reveal an unordered pair containing the sampled point. Different coordinates may use different labels, provided that the unconditional law of $X$ is unchanged.

The trace statement is the area form of [Guo, Shamai and Verdú, arXiv:cs/0412108v1](https://arxiv.org/pdf/cs/0412108v1), Theorem 2, (22), with identity channel. Here is a direct verification for the finite case. Let $p_s$ be the density of $Y_s$ and $m_s(y)=\mathbb E[X\mid Y_s=y]$. Differentiating the Gaussian mixture gives, for $s>0$,
$$
 \partial_s p_s=-\frac1{2\sqrt s}\operatorname{div}(p_s m_s),
 \qquad \nabla\ln p_s=-y+\sqrt s\,m_s.
$$
In nats the mutual information is $h(Y_s)-h(G)$. Differentiating the differential entropy and integrating by parts gives
$$
 \frac{d}{ds}h(Y_s)=-\frac1{2\sqrt s}\mathbb E[m_s(Y_s)\cdot\nabla\ln p_s(Y_s)]
 =\tfrac12\left(\mathbb E\|X\|^2-\mathbb E\|m_s(Y_s)\|^2\right).
$$
Here $\mathbb E[m_s(Y_s)\cdot Y_s]=\sqrt s\,\mathbb E\|X\|^2$. All operations on compact positive intervals have Gaussian tails times polynomials as dominators, since the support is finite. At zero the mutual information tends to zero by continuity of the mixture entropy. At infinity it tends to $H(X)$ in bits after conversion, since distinct support points are separated by a positive minimum distance and nearest-point error tends to zero. A singleton is immediate. This proves the trace identity and finiteness of the matrix integral. The other inequality follows by the conditional variance decomposition given $Y_s$, then giving the estimator $L$ as well. The difference of the two expected covariances is positive semidefinite at every $s$.

For an equiprobable pair of distinct points, $\mathcal A$ is the orthogonal projector on their difference line. Indeed all posterior covariance is on that line, and the trace is one. For a singleton it is zero. Another useful case is
$$
 X=c+\sum_{h=1}^k \epsilon_h a_h
$$
with independent fair signs $\epsilon_h$ and pairwise orthogonal $a_h$. In an orthonormal basis along the nonzero $a_h$, the observation splits into independent scalar channels. Conditional covariance is diagonal there, and each nonconstant channel contributes exactly one bit by (3). Therefore $\mathcal A(X)$ is the orthogonal projector onto the span of the nonzero $a_h$. Their lengths can be arbitrarily different.

## 3. Proof of the theorem

For (2) let $J$ be uniform in $[M]$, $X=v_J$, and for coordinate $i$ let $L_i$ reveal which pair of $E_i$ contains $J$, or reveal the unmatched singleton. Apply (3) in the $e_i$ direction. Each edge of mass $2/M$ gives exactly its squared directional weight. Sum over $i$ and use $H(X)\le\log M$.

For (1) first make every vector a unit vector. Normalize each nonzero point. Replace any zero by a fixed unit vector, which only enlarges the relevant spans. Call the resulting vectors $u_j$. Choose an independent fair sign $\sigma$ and let $X=\sigma u_J$. Use the same $L_i$ without disclosing $\sigma$. Given an edge, $X$ has the uniform multiset law on $\{u_j,-u_j,u_k,-u_k\}$. This law equals
$$
 \epsilon_1\,\frac{u_j+u_k}{2}+\epsilon_2\,\frac{u_j-u_k}{2}
$$
with independent fair signs. The two coefficients are orthogonal because the two norms agree. Their span is the span of the two endpoints even if one coefficient vanishes. Thus the conditional matrix from Section 2 is the **entire span projector**. Its $i$-th diagonal entry is at least $w_i(v_j,v_k)^2$. Dropping nonnegative singleton contributions, adding the inequalities for all $i$ and using $H(X)\le\log(2M)$ proves (1). This handles repeated points and parallel or antipodal pairs without any angle cutoff.

## 4. Fractional version for a PIR query

Suppose each target $i$ has an arbitrary experiment producing an ordered pair of vertices, with left and right marginals $p_L,p_R$ independent of $i$. Keep the roles disjoint. For each $i$ pick an edge from its experiment, then choose one of its endpoints with a fair coin. The vertex law $p=(p_L/2,p_R/2)$ is common. Assign one vector to each vertex. Using the edge as $L_i$ and the sign as before gives
$$
 \sum_i \mathbb E_{e\mid i}\, w_i(v_{e,L},v_{e,R})^2
   \le 1+H(p)=2+\tfrac12(H(p_L)+H(p_R)).                       \tag{4}
$$
The difference version has $H(p)$ on the right. If each side has at most $2^u$ names the right side in (4) is at most $u+2$. There is no loss from splitting vertex atoms into artificial equal-weight copies. Both statements allow replacing $e_i$ by mutually orthogonal subspaces and the squared weight by the trace of the corresponding compression of the conditional projector. For difference weights this is the fraction of the squared distance in the specified subspace. To see this, sum (3) over an orthonormal basis of that subspace. The total trace budget is unchanged.

For single-round statistical privacy one can trim the two marginals to fixed reference laws as in [READOUT, Section 2.1](READOUT.md). On the retained subprobability distribution (4) still holds, since the added edges have nonnegative costs. This step does not correct an adaptive protocol.

See [NOISY](NOISY.md) for the distinction between a projection guarantee and the success of an unrestricted Boolean decoder, and [area.py](area.py) for finite checks. No numerical Gaussian integration is used to infer (3).
