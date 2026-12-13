# A restriction test before choosing the right encoding

[The one-bit prefix protocols](PRIOR.md) only give a small right answer when the left answer varies in an appropriate way across hidden shares. There is a simple entropic test of such variations. This also explains why a constant-degree Boolean circuit for the *query* is not the same as a low-degree left *response*.

Let $G=\mathbb F_2^m$, $q=2^m$ independent database bits. Choose uniform $\gamma$ in $G$ and an independent pad $\beta$. Send $(u,V(u,\gamma,\beta))$ and $(\gamma,\beta)$ where $u=i+\gamma$ and, at each $u,\gamma$, $V$ maps the pad law to one fixed law. This is more general than [multiplication by a common scalar](FOLD-TEST.md). In the uniform bit-pad permutation case, the four lengths are $m+\ell,m+\ell,b_L,t$ bits with $\ell$ pad bits and **arbitrary** $b_L$-bit left and $t$-bit right encodings. TV at each complete single-server view is zero by the two marginals. The test only assumes mean bit error $\epsilon$ on uniform data, target and tape. Use deterministic algorithms or condition on independent auxiliary tapes sampled once throughout the test, with all entropies correspondingly conditional. There is no running time or storage assumption.

Fix any $j$-dimensional subspace $D$ of the hidden shares, $s=2^j$. For a uniform coset $C$ of $D$, a uniform $u\in G$ independent of $C,\beta$, and the uniform database, let
$$
    E=\mathbb E_{C,u,\beta} H_X\big(
             (\mathrm{Left}_X(u,V(u,\gamma,\beta)))_{\gamma\in C}
                                  \big).
$$
The entropy is on the whole list of answers **with the same** $u,\beta$ and database. Then
$$
                t\ge \frac qs\big(1-h_2(\epsilon)-E/s\big).        \tag{1}
$$

Indeed, in each coset of $G/D$ choose an independent uniform representative $u$. Collect the $s$ right replies on $C$ using one $\beta$, and the left lists at the $q/s$ representatives. Every target appears exactly once, because the sets $u+C$ partition $G$. Each individual decoder has the actual law on averaging a random target, $C$, the representatives and pad. Even at a fixed target, the coset and representative give the correct uniform hidden share. This is an auxiliary coupling, not a claim about privacy after fixing the common variables. Given these public choices the data still have entropy $q$. The collected answers and the $q$ binary error flags determine them. Conditional subadditivity and concavity of entropy give
$$
              q\le st+(q/s)E+q h_2(\epsilon).
$$
An arbitrary simultaneous compression at the right cannot avoid this inequality.

In particular when the left sends a single bit and $s^2t/q+s h_2(\epsilon)=o(1)$, the mean entropy deficiency of each such list is $o(1)$ bits. When it is linear in the database this also bounds the probability that the list of linear forms is dependent. This is a strong independence requirement along *every* family of parallel flats. It is not sufficient for PIR. For example a left lookup of a shifted coordinate by a translation-equivariant rule can produce lists with entropy exactly $s$ while still requiring linear-size right answers by [the grid calculation](FOLD-TEST.md).

If the left bit as a function of $\gamma$ on each coset, for every $X,u,\beta$, has Boolean degree at most $d<j$, then $E\le \sum_{r=0}^d\binom jr$ by the coefficient count. It follows that
$$
            t\ge q\, 2^{-2j}\sum_{r=d+1}^j\binom jr
                    - q\,2^{-j}h_2(\epsilon).                     \tag{2}
$$
The restriction concerns the **actual** bit as $\gamma$ varies with everything else held fixed. One can even weaken it to membership in a public list of functions of the indicated log cardinality at each coset and each $u,\beta$. No linearity in the database is used. Taking $l=d+1$ and $j=\lceil4l/3\rceil\le m$, the coefficient $\binom jl4^{-j}$ is at least $c\,3^{-l}/\sqrt l$ for an absolute constant $c>0$ by the factorial estimates (or the mode probability for a binomial with parameter $3/4$). Thus when $\epsilon\le q^{-2}$ and $d\le(\log_3 2-\delta)m$ for fixed $\delta>0$, (2) forces polynomial-size actual downloads. The same applies when the output bit has degree at most $d$ in the pad bits at each $u,X$ and $V$ is affine in the hidden share. The test does not follow from affine $V$ alone.

This is the elementary disjoint-coset counting method, strengthened by charging the **joint entropy** of many left replies rather than counting coincident query names. It supplements the field-moment tests. Its high-entropy necessary condition leaves general prefix permutations with high-degree responses untouched.
