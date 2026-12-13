
# Common pad, arbitrary database-dependent permutation

Here the locations need not form a group. In the first attempt of [AUTOCORRELATION](AUTOCORRELATION.md), let A choose **any** permutation by any public description of $l$ bits that lets the user compute it. In the plan for fixed $X$, write $I_z$ for the desired address routed to $z$, $p$ for the common sign mask and $t_z$ for the tag sent with $z$. The tag law can itself depend on $X$. A need not know the desired address. It may specify the tags by a further $s$ bits. With $u$ tag bits and $v$ reply bits the cost is $(0,\lceil\log_2 N\rceil+u,l+s+1,v)$, without charging for unused addresses. A's view is independent of the target. B may use its own coins independent of the plan. Its answer and the user's public reading give a sign $F_z$ determined by the tag, after choosing a best response for each tag as in the preceding proof. Thus arbitrary reply lengths and public readings are allowed. In this test it is essential that after this reading the user only applies the common sign.

Take the average error over targets to be at most $\epsilon$ on each database. For each fixed database put
$$
   \eta_z={\rm TV}\big((I_z,t_z),{\rm Unif}([N])\times{\cal L}(t_z)\big),
   \quad e_z=\Pr[pF_z\ne X_{I_z}].
$$
Averaging over $z$ gives at most B's pairwise TV $\eta$ and at most $\epsilon$ respectively. For the former, the request law at $i$ has mass $\Pr[I_z=i,t_z=t]$ at $(z,t)$, and its average over $i$ has mass $\Pr[t_z=t]/N$. These bounds do not use privacy conditional on the plan.

## Test 1. No common abelian coset system for all Hamming weights

In the real $L^2$ space of the plan let $P_z$ be conditional expectation given $t_z$. Write $c=N^{-1}\sum_i X_i$. Then
$$
  \left\|\left(\sum_z P_z-Nc^2 I\right)p\right\|_2
      \le 2N(\sqrt\eta+(1+|c|)\sqrt\epsilon).                        \tag{1}
$$
Indeed $\|P_z p-cF_z\|_2\le 2\sqrt{e_z}+2\sqrt{\eta_z}$ by conditional Jensen, $F_z^2=1$, and the mean squared conditional bias of $X_{I_z}$ about $c$ being at most $4\eta_z$. Also $\|\sum F_z-Ncp\|_2\le2\sum_z\sqrt{e_z}$ since every location occurs exactly once. Adding proves (1).

If the projections commute, their sum has integer spectrum, by successive splitting into range and kernel. This hypothesis holds for tags given by **any** subcollections of independent letters. It holds as well for any cosets of arbitrary subgroups of a common uniform finite abelian group. Conditional expectations there are averages of commuting translations on the common source and zero on the orthogonal complement of the functions of that source. The tag maps or group may vary with the database.

For $N=2^n$ with $n\ge4$, choose $\sum_i X_i=2^{\lfloor n/2\rfloor-1}$ when $n$ is even and $2^{\lfloor n/2\rfloor}$ when it is odd. Then $Nc^2$ is $1/4$ or $1/2$. Consequently (1) precludes even $\eta+\epsilon=o(N^{-2})$ on all such tables, **regardless of how the permutation and the tags are jointly chosen**. This uses neither the group of locations nor any pairwise law of their images.

The estimate also diagnoses near commutation. With $S=\sum P_z$,
$$
  |1-\exp(2\pi\mathrm i Nc^2)| \le
  2\pi \|(S-Nc^2 I)p\|_2+2\pi^2\sum_{y<z}\|[P_y,P_z]\|_{\rm op}.         \tag{2}
$$
For the first term apply the scalar Lipschitz bound in an eigenbasis of $S$ and use $\|p\|_2=1$. Each $\exp(2\pi\mathrm i P_z)$ is the identity. To bound the difference between the product and $\exp(2\pi\mathrm i S)$, split off one summand at a time. For self-adjoint $D,E$, differentiating $\exp(\mathrm i(t-s)(D+E))\exp(\mathrm i sD)\exp(\mathrm i sE)$ gives derivative of norm at most $s\|[D,E]\|$, by integrating the conjugation of $E$ by $\exp(\mathrm i sD)$. Integrating from $0$ to $t=2\pi$ proves (2). This needs a small *sum* of commutators, not just a small mean.

## Test 2. Balanced padding and two-wise mixing

Embedding the original data into a balanced word voids the fractional-eigenvalue test. In that setting one natural way to try to escape the translation test is to make $(I_z,I_y)$ uniform among distinct pairs even conditional on $t_z$. For a balanced table let $\eta'$ be the average TV from this product law, over ordered pairs. This extra condition is stronger than PIR. Put $\lambda=-1/(N-1)$. Since the mean sign product on distinct pairs equals $\lambda$,
$$
 \|P_z F_y-\lambda F_z\|_2\le 2\sqrt{e_z+e_y}+2\sqrt{\eta'_{zy}}.
$$
Here $F_y$ differs from $F_z X_{I_z} X_{I_y}$ only if at least one decoding fails. Put $\delta_{zy}=2\sqrt{e_z+e_y}+2\sqrt{\eta'_{zy}}$. Commutation gives $P_yP_zF_y=P_zF_y$. Project the inequality onto the kernel of $P_y$, and also use the one in reverse order. This gives
$$
   |\lambda|\,\|(I-P_y)F_z\|_2\le\delta_{zy},\qquad
   \|P_yF_z\|_2\le|\lambda|+\delta_{yz}.
$$
Combining and averaging gives
$$
              1-\frac1{N-1}\le 2N(\sqrt{2\epsilon}+\sqrt{\eta'}).
$$
Hence for growing $N$ the two-wise condition with $\epsilon+\eta'=o(N^{-2})$ is impossible. For $N=2$ the inequality is vacuous. In the exact case this argument also applies to individual pairs with an arbitrary common conditional mean $\lambda_{zy}=\lambda_{yz}$ constant given either tag. It forces $\lambda_{zy}\in\{0,1,-1\}$.

**Limits.** A balanced embedding only needs privacy of one tag in the actual PIR problem. It can have highly nonuniform pair laws, even when tags commute. Also, changing the final pad across locations destroys (1). The commuting hypothesis in Test 1 is substantive. For any fixed $X$, take a uniform permutation and independent fair sign $p$, and tag each $z$ by $p X_{I_z}$. The bit of the tag itself is a correct B readout and the individual tag completely hides the address. Its projections generally do not commute. This is an expensive test plan, requiring giving the user a way to evaluate the whole tagged permutation. It illustrates the quantifiers, without giving any improved communication bound. The [exact finite test](permutations_check.py) uses all permutations of six positions to check both the eigenvector equation and the failure of commutation.
