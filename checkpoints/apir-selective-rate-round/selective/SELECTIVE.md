# The short test in the polynomial alphabet model

Start from [the reviewed baseline](../../apir-short-extension-round/RESULT.md), commit `bea36240dd1b26d4387ec765d1049897e049bb98`. Its $N^\delta$ bound for each **fixed** $\delta>0$ has constants depending on $\delta$. Sending $\delta$ to zero there does not hold the download constant. The [affine barrier](../../apir-short-extension-round/native/LIMITS.md) concerns a structural restriction on the protocol. Here the response maps and joint decoder can be arbitrary, subject to a different restriction on which records are skipped.

## A nonlinear edge that survives independent recoding

Use four independent symbols of $\mathbb F_8$ represented by three bits. Only the additive group is needed. Let $f(x)$ be the symbol with high bit equal to the product of the low two bits and both low bits zero. Encode at even and odd record indices respectively by
$$
 E(x)=(x,f(x)),\qquad O(y)=(y,y+f(y)).
$$
Each of two noncolluding servers receives an even weight length-four mask and returns the sum of the selected encoded pairs. The client draws the left mask with three uniform bits and toggles positions $i,i+1\bmod 4$ to obtain the right mask. This is a permutation of the entire address set for every target. The two uploads are three bits each, the two downloads are two symbols each. This one-round, ordinary bit protocol uses constant work, no setup and no hardness assumption. It can also be realized over the fixed field with a public basis, e.g. by interpolating the fixed function $f$.

Adding the two replies leaves $E(x)+O(y)=(s,t)$ for an even and an odd record. The low two bits of $t$ are those of $y$, so
$$
 y=t+f(t)+f(s+t),\qquad x=s+y.
$$
This is exact on every input and seed.

At target zero with masks 12 and 15, the reply pairs $(a,b)$ fill the entire $64\times64$ grid because the two disjoint even-odd record pairs can vary independently. Pack reply symbols as low and high triples of bits. The desired symbol on the four entries with $a=0,9$ and $b=0,18$ is
$$
 \begin{pmatrix}0&0\\0&4\end{pmatrix}.
$$
In particular this edge cannot be recovered as an additive combination of arbitrary independent endpoint functions, even if the target is put through any fixed injective recoding into an abelian group. The three equal outputs would force the fourth to agree. This also rules out affine decoding of the existing responses on this edge. The obstruction survives changing bases separately at the two endpoints. It does not preclude replacing both responses altogether.

[Exact replay](cycle.py) checks the full marginals, 131,072 database, target and seed combinations, all 4,096 pairs on that edge and the rectangle. The toy alone gives no growing benefit.

## Why low-rank selection masks do not scale this trick

Consider arbitrary one-round information-theoretic protocols for $N$ independent $Q$-ary records with no client side information. For a query $q$ on side $s$ let $D_s(q,j)$ be a public skip certificate over **any auxiliary field**. A nonzero entry requires the whole response at $q$ to be independent of record $j$ as a function, for all other records fixed. It is enough to use some of the actual omissions. Take $k\ge1$ bounding the two ranks. Assume deterministic responses, and use worst-case reply widths $b_s$ in **bits**. Let $\theta$ be the probability at uniform target that at least one role certifies skipping that target on its actual query. Let $\eta_s$ bound each side's pairwise query variation. Suppose each target has error at most $\epsilon$ on a uniform database. For $0<\tau<1-1/Q$ put
$$
 M_0=\frac N2\left(\theta-\epsilon/\tau-\eta_L-\eta_R\right),
 \qquad \lambda=\log_2 Q-h_2(\tau)-\tau\log_2(Q-1).
$$
In the exact case use $\tau=0$ and omit $\epsilon/\tau$. For $M_0>1$,
$$
 \max b_s\ \ge\ \lambda\,\frac{\log M_0}{\log(2k+1)}.
$$

**Proof.** Mark the tapes having error on a uniform database at most $\tau$. At most $\epsilon/\tau$ probability is lost per target. For each direction and each target consider the set of opposite queries which have a marked witness on which the first role skips that target. The two actual opposite-query probabilities sum to at least the probability of a marked skip on at least one side. Replace both laws by the respective reference laws at a fixed target, losing at most $\eta_L+\eta_R$. Average over the targets. In one direction some actual opposite query $z$ therefore has $M\ge M_0$ distinct targets with such witnesses. Fix one whole tape per target. This argument uses marginal privacy before any choice of tape.

Form the $M\times M$ matrix of the skipping role's witness rows restricted to these targets. It has nonzero diagonal and rank at most $k$, with repeated rows allowed. Direct an off-diagonal edge for every nonzero entry. On any induced $b$ vertices the underlying graph has independence number at most $k$ by the diagonal submatrix. The random ordering bound gives independence number at least $b/(1+\bar d)$ for average undirected degree $\bar d$. Some vertex therefore has at least $(b/k-1)/2$ out-neighbors. Select it and continue on its out-neighbors. The resulting ordered list of $t$ targets has the property that each witness skips itself and all later records. The inequality $b\le k(1+2b_{\rm next})$ gives
$$
 M\le k\sum_{h<t}(2k)^h\le (2k+1)^t .
$$

Give the records outside the list for free. Given the earlier true symbols, a decoder can simulate the skipping witness entirely, since ignoring each of the other coordinates implies ignoring them jointly by changing one at a time. One common answer at $z$ then permits decoding the next symbol with error at most $\tau$ averaged over the true database. Chain rule and Fano's inequality give $b_z\ge t\lambda$. No decoder needs to assume a guess of an earlier symbol was correct. $\square$

For affine Boolean selection from $u$ address bits the omitted-record matrix has rank at most $u+1$ over $\mathbb F_2$. This includes XOR selection followed by arbitrary nonlinear processing of the selected records. With a positive constant skip fraction, small errors and small TVs, $\log Q=\Theta(\log N)$ and $u=N^{o(1)}$, the maximum number of downloaded native symbols diverges. Subpolynomially many native uploads still spell only $N^{o(1)}$ bits here. In the four-symbol toy every target is skipped by exactly one side on every tape. In dense designs that read all records, $\theta$ can be zero. An arbitrary nonlinear selection family need not have small $k$. The unrestricted polynomial-alphabet question remains open in this round.
