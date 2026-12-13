# From a norm on arbitrary amplitudes back to private distributed evaluation

Here is a possible upper-bound route that does not specify a prefix, modular arithmetic, local sketches, a matching graph, or even one decoder that works at every database. It also gives an obstruction to some seemingly stronger geometric approaches. In the ordinary two-server bit model, getting the proposed growth of a **random signed norm**, with the separate positive bound below, is equivalent at the target scale to constructing a new simultaneous PIR. I do not know whether that growth is achievable.

The question behind this test is the converse asked on [p. 6 of Briët](https://arxiv.org/pdf/1611.06385v2#page=6). For scalar inputs this gives a converse **under positive domination**, including the borderline exponents and arrays dominated by plane sub-stochastic forms in Definition 3.4. I do not infer that hypothesis from a bound on a signed operator. For PIR it is important to keep the alphabet inside a block instead of losing a power of its cardinality in distortion. See [prior comparisons](PRIOR.md).

## 1. Data for the test

There are $k\ge2$ roles. Use $k=2$ for the PIR question and keep $k$ fixed. There are $N$ independent message signs. Role $j$ has at most $M$ sites and a finite nonempty alphabet $\mathcal Z_j$ of size $r_j$. Use dummy sites of coefficient zero to equalize sizes. Fix real $1<p_j<\infty$ with
$$
                  \sum_{j=1}^k1/p_j=1,\qquad P=\max_j p_j.
$$
For each $i\le N$ let $T_i(\mathbf a,\mathbf z)$ be a real array indexed by the tuple of sites and the tuple of letters. Put
$$
  R_i(\mathbf a)=\max_{\mathbf z}|T_i(\mathbf a,\mathbf z)|,\qquad
  \sum_{\mathbf a}R_i(\mathbf a)\prod_j u_j(a_j)\le1
       \quad (u_j\ge0,\ \|u_j\|_{p_j}\le1).                         \tag{1}
$$
This is the **positive bound**. For two roles and $p_1=p_2=2$ it is just a spectral norm bound on the matrix of block maxima. In every arity nonnegative arrays with all coordinate marginals bounded by 1 meet it, by Hölder over tuples. In particular each $R_i$ can be supported on a matching with coefficients at most one.

Let $\|T\|$ be the multilinear norm on the spaces $\ell_{p_j}^M(\ell_1^{r_j})$. An equivalent description is to maximize
$$
    \sum_{\mathbf a} T(\mathbf a,\mathbf z(\mathbf a))
                         \prod_j s_j(a_j)u_j(a_j),                    \tag{2}
$$
where each $\mathbf z(\mathbf a)_j=z_j(a_j)$ is a single local choice, $s_j(a_j)\in\{-1,1\}$ and $u_j$ satisfies (1). Indeed, with local $\ell_1$ budgets fixed, maximize a linear form at a signed basis vector in each block. A sign flip on one role absorbs the absolute value. Suppose
$$
           \mathbb E_{Y\in\{\pm1\}^N}
             \left\|\sum_{i=1}^N Y_i T_i\right\|\ge g N,
                          \qquad 0<g\le1.                            \tag{3}
$$
An embedding with $\|\sum c_iT_i\|\ge g\sum |c_i|$ suffices. Only independent random signs are required. A maximizing choice in (2) **including all amplitudes** can vary arbitrarily with the entire word $Y$. Even for a permutation matrix, the optimizer need not be flat.

**Theorem.** Write
$$
   L=(64k/g)^P,\quad B=\max(1,\log_2 M),\quad
   m=\left\lfloor N/(4L^2 B)\right\rfloor,\quad
   \gamma=g/(1024 k L^2).
$$
Assume $m\ge1$. There is a simultaneous private query scheme for $m$ signs. Each role receives a name from $[M]$ and returns **one sign and one letter** from $\mathcal Z_j$. The complete single-role marginals are identical across targets. Its mean signed advantage on a uniform word and a uniform position is at least
$$
                           h=g\gamma^k/(8L).                         \tag{4}
$$
Fixed-length fair user seeds suffice. The reply maps can be deterministic. This is an existence result with finite but potentially enormous public tables. The scalar case $r_j=1$ needs just one bit from each role.

The normalization in (1) is meaningful. If only the signed $\ell_2$ operator norm is bounded then even a scalar orthogonal Walsh matrix divided by $\sqrt M$ has an **absolute-value** matrix of norm $\sqrt M$. Scaling both (1) and (3) to use this bound could destroy the advantage.

## 2. Common name laws

For each $Y$ fix an optimizer in (2) for the signed sum. Denote its letters and signs by $z_j(a,Y),s_j(a,Y)$ and write $u_j(a,Y)$ for the amplitudes. We can make the outer norms one, also when the sum vanishes. Set
$$
 \rho_j(a)=\mathbb E_Y u_j(a,Y)^{p_j},\qquad
 \nu_{ja}(Y)=u_j(a,Y)^{p_j}/\rho_j(a).
$$
Drop sites of zero mass. Each $\rho_j$ is a probability measure, each $\nu_{ja}$ a nonnegative density of mean one. Write
$$
  W_i(\mathbf a)=R_i(\mathbf a)\prod_j \rho_j(a_j)^{1/p_j},
  \qquad V_{\mathbf a}(Y)=\prod_j \nu_{j a_j}(Y)^{1/p_j}.
$$
By (1) the total mass of each $W_i$ is at most one. By Hölder, $\mathbb E_Y V_{\mathbf a}(Y)\le1$ for each tuple. Let $D_i=T_i/R_i$ on the nonzero blocks and zero elsewhere. It takes values in $[-1,1]$. If
$$
 Z_{i\mathbf a}(Y)=Y_i D_i(\mathbf a,\mathbf z(\mathbf a,Y))
                                     \prod_j s_j(a_j,Y),
$$
then (3) is precisely
$$
                 \mathbb E_i\sum_{\mathbf a}W_i(\mathbf a)
                     \mathbb E_Y V_{\mathbf a}(Y) Z_{i\mathbf a}(Y)
                     \ \ge g.                                     \tag{5}
$$

Let $W_{ij}$ be marginal $j$ of $W_i$. By (1), the vector $W_{ij}(a)/\rho_j(a)^{1/p_j}$ has $\ell_{p_j'}$ norm at most one, where $p_j'=p_j/(p_j-1)$. Therefore
$$
       \sum_a W_{ij}(a) (W_{ij}(a)/\rho_j(a))^{1/(p_j-1)}\le1 .
$$
Delete any tuple with $W_{ij}(a_j)>L\rho_j(a_j)$ for some $j$, obtaining $W'_i$. The loss of (5) is at most $\sum_j L^{-1/(p_j-1)}\le g/64$. This trims the **actual site masses**, not just the number of sites.

## 3. Amplitudes that can use the same trial

At a tuple abbreviate $\nu_j=\nu_{j a_j}(Y)$. Discard $\nu_1<1/L$. Otherwise put $\lambda=2^{\lfloor\log_2\nu_1\rfloor}$. Keep only
$$
              \lambda/L\le \nu_j\le 2L\lambda\qquad(j\ne1).          \tag{6}
$$
The loss in absolute expectation per tuple is at most $(2k-1)L^{-1/P}$. For the low first values replace the first factor by $L^{-1/p_1}$ and use Hölder. For $\nu_j<\lambda/L\le\nu_1/L$, replace factor $j$ by $L^{-1/p_j}\nu_1^{1/p_j}$. The exponents of the remaining densities with $\nu_1$ combined still sum to one. For $\nu_j>2L\lambda>L\nu_1$, reverse the replacement. All estimates use only the mean-one property and remain valid under arbitrary correlations of the maximizing amplitudes. The total loss here is less than $g/32$.

The common scales in (6) belong to a finite interval since $\nu_1\le2^N$. At the borderline exponents, keeping only one guessed scale could lose a factor comparable to $\log M$ or worse. Below we keep all scales, with **no scale index sent by a server**.

## 4. Restrict the message before agreeing on a completion

Let $I$ be a uniform $m$-subset of the $N$ coordinates. For a site define
$$
          H_{ja,I}(x)=\mathbb E[\nu_{ja}(Y)\mid Y_I=x].
$$
At a fixed $I,x$ discard this site if $H_{ja,I}(x)>2$. This depends on the new message $x$ and may only affect the local answer. In particular, we do **not** change $W'_i$ according to this decision.

To bound the loss, draw $A_j$ conditional on $Y$ with probabilities $u_j(a,Y)^{p_j}$. For fixed $I$ the density of $Y_I$ conditional on $A_j=a$ is $H_{ja,I}$. By the entropy chain rule, conditioning on all earlier coordinates only decreases each conditional entropy. Thus
$$
 \mathbb E_I I_{\rm bits}(Y_I;A_j)
   \le (m/N) I_{\rm bits}(Y;A_j)\le (m/N) B.
$$
For $z>2$, $z\ln z-z+1\ge z(\ln2-1/2)$, with the corresponding non-strict limit at 2. This function is nonnegative everywhere. Given that each density integrates to one, it follows that
$$
    \mathbb E_I\sum_a\rho_j(a)\mathbb E_Y
                 \nu_{ja}(Y)1[H_{ja,I}(Y_I)>2]\le 4m B/N.           \tag{7}
$$
Here and below $I$ is a mathematical subset, not mutual information unless denoted $I_{\rm bits}$.

Take $i$ uniform **inside** $I$. The mean before discarding these sites, averaged also over $I$, is unchanged from the trimmed value of (5), since $i$ is marginally uniform and $Y$ is still independent. For the loss from role $j$, apply Hölder to $V_{\mathbf a}$ with the bad-site indicator attached to factor $j$, integrated over $I,i,\mathbf a,Y$ with weights $W'_i$. For all other factors the integrated density is at most one. For factor $j$, use $W'_{ij}(a)\le L\rho_j(a)$ for **each** $i$, then (7). The loss is at most
$$
                   (4Lm B/N)^{1/p_j}\le L^{-1/P}.
$$
This use of a common envelope is essential because of the dependence of $i$ on $I$. Summing and combining the three losses leaves at least $3g/4$. Fix such an $I$. The new input has $m$ signs $x$ in these positions. No other part of $Y$ is supplied to either server.

## 5. A local one-letter rounding at the critical exponents

First use randomness to design finite tables for all the local answer functions. It will be fixed before the protocol. For each message $x$ use the following common array of trials, independently of the request.

* For each dyadic $\lambda\ge1/(2L)$ through $2^N$ take $b_\lambda=\lceil2L\lambda\rceil$ trials, indexed by $(\lambda,t)$. One can omit any scale never used by the first role for any message and any of its sites. Each trial independently completes $x$ uniformly to $Y$ with $Y_I=x$. All roles use the same completion at that trial.
* At a site surviving §4, the first role qualifies at this trial if $\nu_1\ge1/L$ and $\lambda\le \nu_1<2\lambda$. Every other role qualifies if it passes its own test (6). Each qualifying site independently marks the trial with probability
$$
                   \gamma(\nu_j/b_\lambda)^{1/p_j}\le\gamma.
$$
The actual decisions at one site use only its identity, $x$, and the design tables. An eliminated site marks nothing.
* For each trial draw independent fair signs for roles $1,\ldots,k-1$ and take their product for the last role. These sign lists are independent across trials and independent of all choices so far. A site marking **exactly one** trial outputs the letter from that trial, and its own optimizer sign times its role's trial sign. Otherwise it outputs a fixed letter and an independent fair sign. Use independent fallback signs for distinct roles and sites.

At a surviving site the expected total number of marks, conditional on $x$, is at most $16\gamma L^2$. Indeed at any completion a qualifying scale satisfies $\lambda\le L\nu_j$ for every role and $b_\lambda\le4L\lambda$. The sum of $b_\lambda$ over those scales is at most $8L^2\nu_j$ by the geometric series. Take conditional expectation and use $H_{ja,I}(x)\le2$. We can sum using a single completion for this estimate by linearity even though trials are independent.

Use the product of the reported signs times $D_i$ on the reported letters as the score. Average first over trial and fallback signs. Any tuple with a fallback has zero expectation. Any tuple using different trials also gives zero: a proper nonempty subset of the $k$ signs in a trial has mean-zero product. This last property includes $k=2$. No client knows or verifies which trial was used. A tuple all using the same trial has sign multiplier one.

For each possible common trial, temporarily ignore other marks. Conditional on its completion, the probability of simultaneous marks there is precisely
$$
       \gamma^k V_{\mathbf a}(Y)/b_\lambda
$$
if all sites survived and qualify, and zero otherwise. This uses $\sum1/p_j=1$. Multiplying by $Y_i=x_i$, summing the $b_\lambda$ trials and using uniqueness of the first role's scale recovers exactly $\gamma^k$ times the trimmed expression of §4. For the true score we must require no marks elsewhere. Given $x$ and everything at this common trial, the other trials are independent of it. Their total interference probability at the $k$ sites is at most $16k\gamma L^2=g/64$. Thus the change in the **signed** mean is at most $\gamma^k g/64$, since $\mathbb E_Y V_{\mathbf a}(Y)\le1$ and $W'_i$ has mass at most one. An uncontrolled change of weights on negative terms would not prove this.

The expected score with the weights $W'_i$ is at least $g\gamma^k/2$. Fix a complete deterministic table attaining this much. A role stores only its final signs and letters for each site and each new word, not a list of trials to reveal to the client. Real probabilities here are used for existence of deterministic tables, not as private shared coins at execution time.

## 6. Generate actual requests with fair bits

For each tuple and target, the real score on the returned letters and signs can be replaced by a deterministic output sign rule with no loss in mean. For example take the better prediction for each possible local answer tuple, under a uniform new word. In the scalar case it suffices to choose the better sign times the product of answers. Divide $W'_i$ by $L$. Its marginals are now at most $\rho_j$ for every $i$. These **active** masses give mean advantage at least $g\gamma^k/(2L)=4h$ on their own, with zero score elsewhere.

One could pad the remaining mass by any coupling of the marginal deficits and output a fair bit on padding. Here is an explicit way to do this exactly with fair bits. Let $T$ be a power of two at least $\max(2M,M^k/h)$. Use $\lfloor T W'_i(\mathbf a)/(2L)\rfloor$ active slots per tuple. The loss from half the previous score is at most $M^k/T\le h$. At each role give its sites common slot totals at least $\lceil T\rho_j(a)/2\rceil$ summing to $T$, possible since $T/2+M\le T$. These totals dominate the integral active marginals at every target. For each role list all missing site copies, and pair the $k$ deficit lists position by position. The user samples one of the $T$ slots, sends each site name to its role and on a padding slot outputs an independent fair sign. It can instead use a best sign on that tuple, since the comparison here is in mean. A server sees only its site name, with the same whole distribution for every target. Its response to that name is fixed by the word. This proves (4), with no database-dependent setup. $\square$

## 7. Consequences and the actual transfer costs

**Two servers.** Set $k=p_1=p_2=2$. If $u=\lceil\log_2 M\rceil$ and $v_j=1+\lceil\log_2 r_j\rceil$, the four widths for the weak scheme on $m$ signs are $(u,u,v_1,v_2)$. The signs are ordinary bits. The inverse advantage $1/h$ and $N/m$ are polynomial in $1/g$ and $1+u$ when $N\ge8 L^2 B$. By [SIMULTANEOUS (1)](SIMULTANEOUS.md), one obtains perfect privacy and zero error for each user tape on $m$ bits. With $n=\lceil\log_2 N\rceil$ and $J=\lceil N/m\rceil$, split the original $N$ bits into $J$ blocks of length $m$, padding by constants. Send **one** query pair for the position inside the desired block. Return the same local answer function evaluated separately on every block. This gives the following bit costs for the original length:
$$
 O(n(u+n)/h^2),\qquad O(n(u+n)/h^2),\qquad
 O(Jn(v_1+1)/h^2),\qquad O(Jn(v_2+1)/h^2).                         \tag{8}
$$
The block number is never sent. Each request has exactly the same distribution for each position in each block. Even on a fixed word the full view is therefore independent of the target. Every honest seed is correct. This is an ordinary one-round two-server protocol. If one only needs a small error, one can instead apply the preliminary average-to-worst construction and ordinary repetition.

The converse direction at the target scale is simple. Start with any simultaneous scheme of small cost and positive constant net mean advantage after subtracting both TV leakages. Use [SIMULTANEOUS](SIMULTANEOUS.md) to obtain uniform permutation queries and deterministic answers. Set $T_i$ on the matching pairs to the actual output sign table for that pair of answers and to zero off the matching. The positive bound is one. For the signed sum use the actual local answers and amplitudes $M^{-1/2}$ on both sides. Every term is correct and the value is $N$. Thus at the scale
$$
        \log_2(2+u+v_1+v_2+1/g)=o((\log_2\log_2 N)^2)
$$
the tensor existence problem with (1) and (3) and the simultaneous PIR problem with the same target for total communication are equivalent. **The tensor problem need not specify a matching, a decoder of low complexity, a flat maximizer, or a working identity on each seed.** Real tensors with arbitrary signs are allowed subject to (1). No conjecture of existence is used to claim an upper bound. An arbitrary interactive PIR need not admit this reduction.

**Scalar forms and local decoding.** For fixed $k,p_j$ and constant $g$, in the scalar case we get a binary $k$-query locally decodable code of length $O_k(M)$ for $\Omega_{k,p,g}(N/B)$ message bits, with constant advantage and corruption tolerance, provided $N/B$ is sufficiently large. Here are the details of the length. Clone a role-$j$ name of request probability $\alpha_a$ into $\lceil M\alpha_a\rceil$ copies, omitting zeros. There are at most $2M$ copies per role, each queried with probability at most $1/M$ by selecting uniformly among the aliases. Store the same bit at each copy. Concatenate all roles. For a codeword length $m_0\le2kM$ any given position is probed with probability at most $2k/m_0$. The mean success probability is at least $1/2+h/2$. Apply [Briët–Dvir–Gopi, Lemma 1.11](https://arxiv.org/pdf/1609.06355#page=7), which gives worst-input local decoding without increasing $m_0$ and retains a constant fraction of the message bits for fixed $k,h$. This argument does not assert linearity, perfect completeness or equal-length dyadic tapes for the resulting LDC. Alternatively an elementary relabelling list costs an additional polynomial factor in length. With the scalar normalization (1), (3) is automatic for a lower $\ell_1$ embedding constant $g$. This answers the restricted geometric converse, not the problem for arbitrary signed forms.

**Computation and storage.** A finite search may enumerate both local and decoding tables and integral slot lists that attain a weakened rational lower bound in (4). With a rational promise on $g$ and the dimensions known, an exhaustive search can use just rational arithmetic for checking final tables. The proof incurs no online real-valued messages, nor even real-valued public coins. The construction can require exponential or larger design work and enormous storage. The eventual local maps can for example be stored by name and full word. No polynomial-time or arithmetic-circuit implementation follows. There is no extra advice about the database at the user. Costs (8) are communication only.
