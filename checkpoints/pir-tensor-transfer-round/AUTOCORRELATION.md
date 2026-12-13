# An adaptive lookup with a hidden translation of the whole address

All bit costs below are actual worst-case lengths. This is a candidate for **ordinary two-server information-theoretic PIR**. The test rules out a family of implementations. It gives no increase in the general asymptotic lower bound.

## 1. An upper-bound attempt with no prefix or low-degree condition

There are $N=2^n$ independent signs $X_i$, indexed by $G=\mathbb F_2^n$. Consider this two-contact implementation.

* A samples a short object $w$ with a public distribution and uses $X,w$ and possibly extra coins to choose a hidden shift $\tau$ and a mask bit $b_0$. It sends $(w,\tau,b_0)$ to the client.
* At $z=i+\tau$, the client asks B for $(z,\pi_z(w))$. B returns an arbitrary $v$-bit answer, chosen by its own algorithm on $X$ and that request. Apply a public sign-valued function $L_{z,\pi_z(w)}$ to the whole answer and multiply by $(-1)^{b_0}$.

If $w$ takes $l$ bits and the tag takes $u$ bits, the four costs in both directions at A and B are $0,n+u,l+n+1,v$. No setup, time or storage assumption is needed. A's view is independent of the target. B's complete view is private if $\tau$ is uniform **given each individual tag** at fixed database. In particular the projections $\pi_z$ need not have small fibres and can be nonlinearly related. One can imagine coloring an auxiliary space by $\tau_X(w)$ so that every class of each public partition contains all $N$ colors equally often. B evaluates a database-specific table on one class. An adaptive shift permits the table to be fitted to the coloring. Two different tags could even jointly identify the entire object $w$, so a bound requiring only a small list of changed tags is inadequate.

There is a linear obstruction:
$$
                  n+u+v=\Omega(N).                                \tag{1}
$$
It holds even if the error and the TV of B's requests are $o(1/N)$ separately. The length $l$ is immaterial. One reason to test this regime is that the shift need only have $n$ bits. A proof requiring substantially *less* than $n$ bits of uncertainty in the shift could miss precisely this case. The proof below also permits products of decoder signs, rather than the signs, to have reproducible correlations.

## 2. What really has to stay fixed

Use any joint plan sampled independently of the desired position, **possibly depending on the whole database**. For each possible public position $z$ define the tag $t_z$ sent to B, and the vector $d_z$ with sign entries indexed by all hypothetical replies $\beta\in\{0,1\}^v$. The entry is the client's final prediction. All the client's coins may be in the plan. For the actual position $z=i+\tau$ use just this tag and this decoder. They may depend on the hidden shift. B's coins are independent of the plan. The plan need not be transmitted in full. Assume:

1. The error at each database, averaged over an independent uniform target, is at most $\epsilon$.
2. Write $P_z=(t_z,d_zd_z^\top)$. For each $X$ put
   $$
     \eta_z(X)={\rm TV}\big((\tau,P_z),\ {\rm Unif}(G)\times{\cal L}(P_z)\big),
        \qquad N^{-1}\sum_z \eta_z(X)\le\eta.                       \tag{2}
   $$
   Equivalently this is the mean TV to the mixture if B also learns the decoder **up to an overall sign**. Indeed, at given $i$ the mass at $(z,p)$ is $\Pr[\tau=z+i,P_z=p]$ and the mixture mass there is $\Pr[P_z=p]/N$. This follows from ordinary query privacy for an XOR with the one bit returned by B. For a general decoder, (2) is an **additional requirement**. Neither the PIR definition nor a guarantee on each component of a private query implies it.

Here and below we can append an independent uniform shift to the mathematical experiment even if the protocol has no explicit shift. For each $z$ use what the plan would have done for target $z+\tau$. In that test retain the original whole B request as $t_z$. This costs $n$ extra bits in the bound and does not change the real protocol. In particular a simultaneous protocol with identical A query laws admits this experiment: draw a common A query, its response, and for every target a conditional draw of the remaining client experiment. Only the marginal at each target needs to be the actual experiment. The pair tests below are for the chosen coupling.

Put $D_0=2^{u+v}$, with $u$ the tag budget. Let
$$
         w_z=e_{t_z}\otimes d_z,\quad
         G_z=\mathbb E\,w_zw_z^\top,\quad
         M_{zy}=G_z^{\dagger/2}(\mathbb E\,w_zw_y^\top)G_y^{\dagger/2}.
                                                                    \tag{3}
$$
The dagger-half denotes inverse square root on the range, zero on its orthogonal complement. Expectations are for fixed $X$. No positive lower bound on a nonzero eigenvalue is assumed. Define the symmetric operator $K_\delta$ on $ND_0$ coordinates with block $(z,z+\delta)$ equal to $M_{z,z+\delta}$ and other blocks zero. This is a contraction as shown below.

Choose any power of four $d\le N/2$. Write $G=\mathbb F_2\times H\times J$, $|H|=d$, and use $\delta_s=(1,s,0)$ for $s\in H$. Suppose from a fixed list of at most $2^b$ families of real symmetric matrices one can choose, **for each database**, one family $(\widehat K_s)_s$ satisfying
$$
          \left(d^{-1}\sum_s
            \|\widehat K_s-K_{\delta_s}\|_{\rm op}^2\right)^{1/2}
                   \le\rho .                                    \tag{4}
$$
This is a covering number for these normalized operators, not the length of a sample of the plan or of a message. No algorithm for selecting an approximation is required. Then
$$
 \sqrt d\big(\sqrt{8\epsilon}+2\sqrt\eta+\rho\big)\le1/9
 \quad\Longrightarrow\quad
 n+u+v+b\ \ge\ \frac{2d}{81\ln 2}+\log_2(2/7).                    \tag{5}
$$
For the attempt in Section 1, (2) holds with $\eta$ at most B's pairwise TV, since $d_zd_z^\top$ is a public function of $z$ and the tag. If one modifies the decoder to use more of $w$, require the shift also uniform or close to uniform given that extra choice of readout together with the tag. The two decoder signs in (3) cancel the common sign mask, and all remaining factors depend only on $w$. Thus $b=0$ in (4), $\rho=0$, and choosing $d\ge N/8$ proves (1). Other schemes may have completely different high-order laws for the plan at different databases, yet share (3). Only the normalized pair data matter.

## 3. Exact or approximate common eigenvalues

Choose deterministic hypothetical B answers $\beta_{z,t}(X)$ with mean error no larger than the randomized ones. This is possible by minimizing at each request, under a uniform target at this database. This step needs the independence stated in Section 2. Let $r_z$ have a 1 at the chosen reply in each block $t$, zeros otherwise. In the $L^2$ space of the plan at fixed database let
$$
       J_z v=w_z^\top G_z^{\dagger/2}v,\quad
       v_z=G_z^{1/2}r_z,\quad f_z=w_z^\top r_z=J_zv_z .
$$
Indeed $w_z$ is almost surely in the range of $G_z$. The vector $v_z$ has norm one because $f_z$ is a sign. The map $J_z$ is an isometry on that range and zero on the orthogonal complement, so $M_{zy}=J_z^*J_y$ is a contraction. Write $e_z=\Pr[f_z\ne X_{z+\tau}]$. Summing over $z$ instead of $i$ **after drawing the plan** gives $\sum_z e_z\le N\epsilon$.

For $y=z+\delta$, define $D=X_{z+\tau}X_{y+\tau}$ and
$$
             A_\delta(X)=N^{-1}\sum_j X_j X_{j+\delta}.
$$
Then $\|f_y-D f_z\|_2\le 2\sqrt{e_y+e_z}$. For any unit vector $v$ the product $(J_zv)f_z$ is a function of $P_z$ alone, since it involves $w_z$ twice. It has second moment at most one. Therefore
$$
    \big|\mathbb E[(D-A_\delta)(J_zv)f_z]\big|\le 2\sqrt{\eta_z(X)} .
$$
To see this, the $P_z$ marginal is the same in the two laws in (2). In the product law replace $D$ by its mean $A_\delta$. Couple the two laws with discrepancy probability $\eta_z(X)$ and use Cauchy–Schwarz on that event in each law. There is no inverse-probability loss on rare tags. Consequently
$$
        \|M_{zy}v_y-A_\delta v_z\|_2
              \le 2\sqrt{e_y+e_z}+2\sqrt{\eta_z(X)}.
$$
With the *same* unit vector $v_X=N^{-1/2}(v_z)_z$, for every $\delta$,
$$
        \|K_\delta v_X-A_\delta(X)v_X\|_2
                 \le \sqrt{8\epsilon}+2\sqrt{\eta}.              \tag{6}
$$
In the perfect case the conditional projections therefore have exact common eigenvalues carrying the autocorrelations of the database. Knowing only the Rayleigh quotients would not be enough for the next step.

## 4. Making the signals large enough

Take $H=\mathbb F_2^m\times\mathbb F_2^m$. Define $B(x_1,x_2)=(-1)^{x_1\cdot x_2}$. Its distinct translates are orthogonal, since the product at a nonzero shift is a nonconstant linear character times a sign. Thus $O_{s,x}=B(x+s)/\sqrt d$ is orthogonal. Choose independent uniform signs $R_x$, set
$$
         X_{0,x,j}=R_x,\qquad X_{1,x,j}=B(x).
$$
Both orders in the correlation at $\delta_s$ give the same term, so
$$
          A_{\delta_s}(X)=(OR)_s/\sqrt d=:Y_s/\sqrt d .
$$
These are genuine databases. In particular the proof does not require generic uniqueness of binary phase retrieval.

For a symmetric matrix apply $g(t)=\max(-1,\min(1,t))$ by spectral calculus. Make a public block diagonal operator $T_s$ by taking $g(\sqrt d\,\widehat K_s)$ for every description in the list. Its dimension is at most $D'=ND_0\,2^b$. Place $v_X$ in its selected description, obtaining a unit vector $v$. By the scalar 1-Lipschitz bound in an eigenbasis **about the scalar $Y_s$**, (6), (4) and the triangle inequality give
$$
 \left(d^{-1}\sum_s\|T_s v-g(Y_s)v\|_2^2\right)^{1/2}
                 \le\sqrt d\,(\sqrt{8\epsilon}+2\sqrt\eta+\rho)\le1/9 .
$$
No operator-Lipschitz assertion between two matrices is used. Now $\sum_sY_s^2=d$, each $\mathbb E Y_s^2=1$, and $\mathbb E Y_s^4\le 3$ by independence of the $R_x$. For every real $y$, $yg(y)\ge y^2-(4/27)y^4$, by maximizing $(t-1)/t^3$ at $3/2$. Hence
$$
 \mathbb E\,\lambda_{\max}\left(\sum_sY_sT_s\right)
     \ \ge\ \mathbb E\sum_sY_sg(Y_s)-d/9\ \ge\ 4d/9 .
$$
Pointwise this eigenvalue is at most $d$ by Cauchy–Schwarz, so with probability at least $2/7$ it reaches $2d/9$. Write the sum as $\sum_x R_x A_x$ with $A_x=\sum_s O_{s,x}T_s$. Orthogonality gives $\sum_x A_x^2=\sum_sT_s^2\preceq dI$ without any commutativity assumption. [Tropp's matrix Rademacher bound, Theorem 1.2](https://arxiv.org/pdf/1004.4389#page=4), bounds that probability by $D'\exp(-2d/81)$. Taking logarithms proves (5).

## 5. Tests and scope

* A linear cost is possible. Take an independent uniform $N$-bit $w$ and uniform shift $\tau$. Use tag $t_z=w+e_{z+\tau}$, sign pad $(-1)^{w\cdot x}$ for the bit database $x$ with $X_i=(-1)^{x_i}$, and B's parity on $t_z$. The tag is uniform at fixed $\tau$. The signed pair laws are public. This example is in the general pairing test, with the tag itself using the shift. Alternatively put an independent copy of the shift inside $w$ as an additional $n$-bit field and let the chosen shift be that copy. This meets the literal plan in Section 1, where $l=N+n$. Both TVs and the error are zero. The target-dependent quantities can be computed in $O(N+n)$ bit operations.
* Even exact privacy of the tag does not imply (2). Let B return the entire database on a fixed tag and use $d_z(\beta)=(-1)^{\beta_{z+\tau}}$. The decoder up to sign identifies the coordinate, revealing the shift at given $z$. Here all the signed pair matrices can be public.
* A short **sample** from A does not bound $b$. For example, let A send just a single random $k\in G$ and $X_k$. The hypothetical signs $d_z=X_k^{[k=z]}$ can give public tags containing $k$ and a second sign $d_y=1$ at a designated reference position $y$ (omit the rule for $z=y$). Averaging the signed pair at each $z$ still records $X_z$ on its $k=z$ block, of normalized operator magnitude one. This is an illustration of the parameter, not a retrieval protocol.
* (5) requires no ability to list the pair data at protocol time. It still applies if only mathematical descriptions are available. Conversely, on the indicated test databases any successful short plan obeying (2) must exhibit $2^{\Omega(N)}$ pair-operator profiles separated at scale $c/\sqrt N$ in root-mean-square operator norm for sufficiently small $c$. Indeed a maximal separated collection is a cover. This is **not** a bound on the cost of sampling those profiles.
* Changing just the public mixer can defeat this test. In place of $z=i+\tau$, take $z=\pi(i)$ for a uniform 2-transitive action and assume the hidden permutation is independent of each $P_z$. At any two distinct labels the conditional signal then becomes $((\sum_iX_i)^2-N)/(N(N-1))$, independent of the pair. Only the Hamming weight is seen. The affine group on $\mathbb F_{2^n}$ takes only $2n$ bits to describe an element. This failure of the pair statistic does not give a protocol.

[The exact check](autocorrelation_check.py) works with rational unnormalized projections. It exercises the full construction on a small instance, changed decoders at fixed private tags, and the two different actions. The proof of (5) is general.
