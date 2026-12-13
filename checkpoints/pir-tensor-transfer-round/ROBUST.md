# What survives passing to a public subdatabase?

The endpoint alignment test in [REINDEX](REINDEX.md) is inexpensive for many feedback laws. The simple lookup in [VOLTAGE](VOLTAGE.md) is expensive on its full word distribution, but a public restriction defeats it. This note gives an explicit replacement. It costs little compared with the base communication, has exact privacy and correctness, and withstands **every** high-entropy word source and every independently fixed high-entropy target source. This includes arbitrary nonlinear embeddings of polynomial-size subdatabases. The distinction between a lower bound on this method and a lower bound on PIR is essential here. One can replace the whole added computation on this example by just retrieving from the original word.

## 1. Quantitative statement

Take $N=2^n$ **bits**, indexed by $\mathbb F_2^n$, and $a=\lceil\log_2(n+2)\rceil$. Fix $k$ a power of two with $n/32< k\le n/16$, $q=2^k$, and an integer $1\le p\le 2^{\lceil\sqrt n\rceil}$ controlling a moment of order $2p$. Use $k<n$ at sufficiently large lengths. Take any base simultaneous PIR for $N-k$ bits with a perfect matching on $V$ slots per target, $V$ a power of two, perfect correctness and deterministic replies of lengths $L_A,L_B$. Use a fixed dummy target for any of the $k$ omitted positions. The constructed protocol has a fixed schedule, two rounds and the following four bit totals across the rounds:
$$
 \big(n+k+\log V+O(n^2),\quad n+k+\log V+O(n^2),\quad
                   L_A+2k,\quad L_B+k\big).                       \tag{1}
$$
All logs in bit costs and entropies are binary. At fixed database the TV of the full view at either role is zero, and every seed is correct. The extra computations use time polynomial in $N,p$ and no client setup.

Let $X$ have any law of min-entropy at least $m2^{\lceil\log_2 m\rceil}+20n$, where $m=2p l$ and $l$ is the least power of two at least $n$, on the $N$ physical bits, and let $I$ be independent on the physical targets with $\max_i\Pr[I=i]=\lambda$. The distributions are fixed before the protocol coins. With a nonuniform target prior or word prior, define all probabilities in the traffic test (3) of REINDEX using those priors. Consider any local site spaces, kernels and public predictor matrices, allowing the tags of [VOLTAGE §3](VOLTAGE.md). Put $M_*=\min(M_B,N M_A)$. Suppose
$$
                        \ln(N q V M_*)\le p .                     \tag{2}
$$
Then
$$
        \boxed{\ (\mathbb E Z^{-1})^2
           \ \le\ 3/q+\lambda+O(\sqrt{p\lambda})+2^{-2k}.\ }     \tag{3}
$$
Here $Z$ is the same traffic ratio, including the index-averaged marginal masses. Its reciprocal is zero on any event where the public weight vanishes.

For example choose $p=2^{\lceil\sqrt n\rceil}$. Any base with $\log V\le 2^{O(a^2)}$ works, including [shared-stage](../pir-shared-stage-round/UPPER.md). In (2) **only the smaller site name** need have $2^{O(a^2)}$ bits, regardless of the implied constant. The whole new seed uses only $O(n^2)$ bits per upload. In contrast, giving both site names the extracted string would take $\Theta(np)$ bits each, beyond this scale.

For every fixed $0<\delta_0\le1$, take any source with min-entropy $\ge N^{\delta_0}$ and $\lambda\le N^{-\delta_0}$. Then
$$
           \Pr[Z\le D]\le D\left(O(2^{-k/2})+
                                   N^{-\delta_0/4+o(1)}\right).
$$
In particular the fraction of paths passing even at $D=N^{o(1)}$ is polynomially small, and the Shannon cost for the posterior predictors is $\Omega_{\delta_0}(\log N)$ by Jensen. For the full uniform priors the reciprocal mean is at most $(\sqrt3+o(1))2^{-k/2}$ and the cost is at least $k/2-O(1)$. A purely linear restriction is not required. Uniform logical inputs carried by any injection into the physical word have the required entropy as soon as there are at least $N^{\delta_0}$ independent bits. Any fixed set of at least that many distinct target positions qualifies. The conclusion is about the physical traffic under those laws, so the target positions need not even decode the independent logical variables to qualify for the obstruction. It does not require one realization of the fresh public seed to work simultaneously for all restrictions.

## 2. Implementing the word masks

Write $e_1,\ldots,e_n$ for the index basis. A public random seed specifies a linear $\beta:\mathbb F_2^n\to\mathbb F_q$ taking $e_1,\ldots,e_k$ to a fixed field basis $\xi_1,\ldots,\xi_k$ and assigning independent uniform images to the rest. For $d\ne d'$,
$$
              \Pr[\beta(d)=\beta(d')]\le1/q .                      \tag{4}
$$
Indeed the difference either has a nonzero coefficient after $k$, or has a fixed nonzero image. Take any nonzero binary linear functional $\theta$ on this field. The map $w\mapsto(\theta(\xi_l w))_{l\le k}$ is bijective since multiplying by a nonzero $w$ permutes the field. Obtain $w(X)$ by setting these bits to $X_{e_l}$. Omit those $k$ positions from the residual
$$
                     Y_d=X_d+\theta(\beta(d)w(X)).
$$
Each omitted value is zero. $Y$ may be formed separately at the servers after the public seed arrives.

The rest of the fresh seed $h$ specifies, independently of $\beta$, the lookup described in §3. Use $c$ for the uniform first request anchor in $\mathbb F_2^n$, to distinguish it from the size parameter $a$. Send the **same** full seed $h$ (including $\beta$) to both, together with $c$ at A and $b=c+d$ at B. A returns the nonzero $k$-bit multiplier $D_c(h,X)$ from §3. Send masks $z,u$ to A and $t=z+\beta(b)D_c,\ v=\pi_d(u)$ to B. As in VOLTAGE the first two masks are fresh uniform, the base permutation is public and both servers answer the base on $Y$. Add the field elements
$$
             (z+\beta(c)D_c)w(X)+r(X),\qquad tw(X)+r(X)
$$
to the two answer streams with any common pad, e.g. the next $k$ stored bits. Adding them, dividing by the known nonzero multiplier and applying $\theta$ gives the requested correction. This proves correctness even on exceptional hash seeds. Conditional on **each** fixed seed $h$ and database, both local streams of requests are individually uniform on their triples. The first reply and final replies are deterministic on the local streams at the fixed word. This proves full-view privacy and a uniform matching, including the common seed coordinate. All arithmetic on field coordinates here is ordinary bit computation.

## 3. A short public seed for many hidden coefficients

Put $l$ equal to the least power of two at least $n$, $m=2pl$, $d_0=4l$, $Q=2d_0$ and $h_0=\lceil\log_2 m\rceil$. Use $1\le p\le 2^{\lceil\sqrt n\rceil}$ throughout. We require a deterministic map $M_h(X)$ with $m$ output bits from $O(n^2)$ public random bits, such that on any source of min-entropy at least $m2^{h_0}+20n$ the conditional laws $\nu_h$ of $M_h(X)$ satisfy
$$
                \mathbb E_h\|\nu_h-\mathrm{Unif}\|_1
                    \le 2^{-3k}.                                 \tag{5}
$$
A direct almost-universal hash with a seed as long as the output would be too costly for this use. Here are the details of a simple [Trevisan extractor](https://arxiv.org/pdf/0912.5514#page=12), giving (5) for all large $n$.

Use a seed of $Q^2$ bits indexed by $\mathbb F_Q^2$ in addition to the independent bits for $\beta$. Take $m$ distinct polynomial graphs of degree at most $h_0$ over $\mathbb F_Q$. The binary coefficient strings suffice to specify them. Each reads $Q$ bits in the public order of the first graph coordinate, and two graphs meet in at most $h_0<Q$ points. Read the $Q$ bits on each graph as $R,U\in\mathbb F_{2^{d_0}}$, and use the sign
$$
             C_X(R,U)=(-1)^{U\cdot\sum_{j=0}^{N-1}X_j R^j}
$$
where the dot is a binary basis inner product, with the physical positions in a public order. Convert the $m$ signs to bits to obtain $M_h(X)$. On uniform $(R,U)$ the inner product of two distinct sign words is at most $N2^{-d_0}$, by the root bound in $R$ and cancellation in $U$.

Suppose (5) fails. Compare the joint law with the seed retained to that with the same seed and independent uniform output bits. Interpolate by using a prefix of true outputs and independent dummy bits for all the rest. At some step a sign predictor of bit $j$ from the seed and the preceding bits has mean correlation at least $\gamma=2^{-3k}/(2m)$. Indeed the one-step $\ell_1$ difference is the expected absolute conditional bias, attained by predicting its sign. Fix all seed bits outside graph $j$ to retain this correlation. For each fixed word, the preceding bits are functions of at most $h_0$ remaining bits apiece, so their combined truth tables use at most $m2^{h_0}$ advice bits. For each possible advice string, composing evaluation of those tables with the predictor produces **one** sign vector on the free $Q$ seed bits. At least $\gamma/2$ of the source mass must have correlation at least $\gamma/2$ with its assigned sign vector. But if $L$ distinct words succeed for a particular vector, Cauchy–Schwarz applied to the sum of the $L$ sign words gives
$$
            L^2\gamma^2/4 \le L+L(L-1) N2^{-d_0}.
$$
As $k\le n/16$ and $\log m=o(n)$, we have $N2^{-d_0}\le\gamma^2/8$ eventually. Thus $L\le8/\gamma^2$. The total success mass is at most $2^{-20n}8/\gamma^2<\gamma/2$ by the min-entropy hypothesis, a contradiction. This proves (5) in average over public seeds, without ever conditioning the source on a favorable seed.

Use the $m$ extracted bits as coefficients of a polynomial of degree $<2p$ over $\mathbb F_{2^l}$. Evaluate it on the distinct field encoding of $c$, project to $k$ bits, and interpret these as an element of $\mathbb F_q$, changing zero to one. This gives $D_c$. With **independent uniform** coefficients the outputs before changing zero are $2p$-wise independent by interpolation. Shifting by a nonzero multiple of a fresh multiplier has individual point probabilities at most $2/q$. We only transfer the norm estimate in §4 from ideal coefficients. The servers do not receive any extracted bits in the public seed. Each can compute the multiplier from the word, seed and anchor. Only A has to do so.

All the fields with extension degrees $k,l,d_0$ can be built by iterated quadratic extensions. Start with a trace-one element $d=1$. Adjoin $u$ with $u^2+u=d$, and replace $d$ by $du$ for the next step. The relative trace of $du$ is $d$. The image of $w^2+w$ is the trace-zero hyperplane, proving irreducibility at each step. Nested binary bases give polynomial-time arithmetic. For the small field of order $Q$, trial over monic polynomials and all possible factors suffices in polynomial time. Even recomputing every sign from scratch takes time polynomial in $N$.

## 4. A matrix estimate on arbitrary target sets

Fix the public seed $h$ for now. In (5) of VOLTAGE the rows at one fixed $h$ are submatrices of the two contractions there, so still contractions even if names combine different seeds. Use Cauchy–Schwarz against the left rows after averaging over the independent target. Write $p_d=\Pr[I=d]$. For a fixed anchor $c$ and multiplier $w$, define the operator $A_c(w)$ from all right rows to a single block of $q V$ vectors by
$$
       (A_c(w) g)_{z,u}
        =\sum_d p_d W_d\,g_{c+d,\ z+\beta(c+d)w,\ \pi_d(u)} .
$$
The input dimension is $NqV M_B$. For concentration reduce it to at most $D_* =NqV M_*$ by restricting every input vector to the joint row span of the $N$ public matrices $W_d$. Indeed $A_c$ vanishes on the orthogonal complement of this direct sum, so all products $A_c^*A_c$ have their range in it. Keep the original nonnegative coordinates for the uncentered estimate. Define $\Pi_c$ on this input as the block diagonal matrix with block $p_d\,\mathrm{Id}$ on $b=c+d$. Thus $\|\Pi_c\|\le\lambda$ and $\sum_c\Pi_c=\mathrm{Id}$. Jensen and the permutations of masks give
$$
      0\le B_c(w)=A_c(w)^* A_c(w)\le\Pi_c,\qquad
      B_c(w)^2\le\lambda\Pi_c.                                     \tag{6}
$$
The bound for the square follows from $B_c^2\le\|B_c\| B_c$. With $\mathbf g$ all the right rows at the given seed stacked, the squared reciprocal mean is at most
$$
 \mathbb E_{X,h}\frac1{NqV}\left\langle\mathbf g,\,
             \sum_c B_c(D_c(h,X))\,\mathbf g\right\rangle .          \tag{7}
$$
We have $\|\mathbf g\|^2\le NqV$. Only the middle operator need be estimated on changing the lookup law.

Use $\bar B_c$ for the mean of $B_c(w)$ with a fresh single multiplier (uniform field element with zero replaced by one). First bound the cost of centering. For independent multipliers put $H_c=B_c-\bar B_c$. By $(D-E)^2\le2(D^2+E^2)$ for self-adjoint matrices and (6),
$$
               \mathbb E H_c=0,\qquad H_c^2\le 4\lambda\Pi_c .
$$
[Matrix Hoeffding](https://arxiv.org/pdf/1004.4389#page=4) on both signs gives a norm tail $2D_*\exp(-t^2/(32\lambda))$. Integrating against $2p\,t^{2p-1}$ yields
$$
        \mathbb E\operatorname{tr}\big(\sum_c H_c\big)^{2p}
                       \le 2D_*^2(32\lambda)^p p!.
$$
The same **trace moment** is exact for $2p$-wise independent multipliers. Each word in its expansion, with matrix factors in their original order, involves at most $2p$ distinct anchors. By (2) its $2p$-th root is $O(\sqrt{\lambda p})$. It bounds the mean of the operator norm. For the actual multipliers use (5) only now. The centered norm is a function of the seed and of the coefficient string alone, bounded by two by (6). Thus its mean increases by at most $2^{-2k}$. This argument allows the rows $\mathbf g$ to know the entire word, not just the coefficient string. Replacing $\mathbf g$ by an independent vector would not be justified.

For the remaining uncentered sum $\sum_c\bar B_c$ freeze $\mathbf g$ at its actual value and expand $A_c^*A_c$. At a pair $d,d'$ with $\beta(d)\ne\beta(d')$ use the substitution from [VOLTAGE (7)–(9)](VOLTAGE.md). Averaging a fresh multiplier makes each relative shift have point mass at most $2/q$. The normalized term is at most $2/q$ because each sum of $q$ rows has norm at most $\sqrt q$. The cost on the remaining pairs is at most one. Averaging the exceptional mass in $h$ gives at most $\sum_d p_d^2+1/q\le\lambda+1/q$ by (4), **regardless** of how the maps and symbols depend on $h$. This proves (3). No lower bound on the number of repeated target differences was used.

## 5. What it rules out

The word source, target set, stochastic relabellings and posterior predictors may all be chosen together in advance. The site kernels then depend on the full word and local records. No low-complexity condition on either endpoint function is imposed. At full uniform inputs the price for the best posterior predictors lies within an additive constant of $k/2$. To see the matching upper bound, include $D_c$ with A's request triple and seed, use the unmodified B stream, and given B and the target assign uniform mass to at most $q$ possible reverse labels. The forward prediction is exact, so $Z\le\sqrt q$. Optimal posterior predictions only improve the mean-log price.

The test addresses preservation of the old paths. For instance if the user and both servers simply discard the shift experiment and instead run the base protocol on $X$, the same logical task is solved without this expense. Also, a construction that changes which positions it requests **as a function of the independent hash seed**, or uses a different encoding after seeing that seed, is not covered by the independence hypotheses above. No impossibility of cheap round elimination by a different method follows.

### Checks

Run `python3 -B robust_check.py | diff -u robust.log -` and `python3 -B trevisan_check.py | diff -u trevisan.log -`. The first uses $\mathbb F_4$ and includes a sparse nonuniform target law. It checks all 786,432 small correction cases and matrix inequalities in dimension 32. The second trace moment is identical for independent and pairwise independent multipliers, $265/324$. Their fourth moments differ. This is a check on the required order of independence. The second script carries out all $2^{16}$ toy seeds, comparing conditional biases in the hybrid, fixed complement and advice reconstruction. The tiny parameters deliberately do not meet the entropy guarantee in (5). Neither script extrapolates a bound.
