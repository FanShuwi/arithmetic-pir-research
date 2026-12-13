# All message coordinates at once, even for concentrated norm witnesses

[WEIGHTS](WEIGHTS.md) recovered private queries by retaining only a fraction of the inputs. This note removes that loss. The new part is a simultaneous change of measure over local witnesses. It applies at the critical exponents, costs no additional uploaded letters, and does not enlarge the reply alphabets. It is a reduction between existence questions. It does **not** construct forms of sufficient size to improve the PIR upper bound.

## 1. Statement

Use the data in [WEIGHTS §1](WEIGHTS.md). There are $N$ desired signs and $k\ge 2$ roles, at most $M$ sites at each role, with local alphabets of sizes $r_j$. For fixed $1<p_j<\infty$, set $\theta_j=1/p_j,\ \sum_j\theta_j=1,\ P=\max_j p_j$. On the product of $\ell_{p_j}^M(\ell_1^{r_j})$ let real forms $T_i$ obey
$$
 R_i(\mathbf a)=\max_{\mathbf z}|T_i(\mathbf a,\mathbf z)|,\qquad
 \|R_i\|_{\ell_{p_1}\times\cdots\times\ell_{p_k}}\le1,\qquad
 \mathbb E_y\Big\|\sum_{i=1}^N y_iT_i\Big\|\ge gN,\quad 0<g\le1.       \tag{1}
$$
The $N$ signs in $y$ are independent and unbiased. Positivity is required of the **majorant**, not of $T_i$.

**Theorem.** There is a simultaneous private protocol on **all $N$ bits** with the following guarantees.
* Each role receives one of the $M$ names and responds with one sign and one of its $r_j$ letters. An individual role sees exactly the same distribution at every target, for every word. There is no user-side advice about the word. Finite, fixed-length fair tapes suffice.
* The average signed correlation on uniform inputs and positions is at least $h_*>0$ depending only on $g,k,P$, with $1/h_*=(1/g)^{O_{k,P}(1)}O_{k,P}(1)$. There is no $\log M$ in this loss.
* When $k=2$ and $p_1=p_2=2$, put $n=\lceil\log_2 N\rceil,\ u=\lceil\log_2 M\rceil,\ v_j=1+\lceil\log_2 r_j\rceil$, $N\ge2$. By [simultaneous perfectification](SIMULTANEOUS.md), the ordinary perfectly private protocol correct for every seed can have the following four **worst-case bit** lengths
$$
  O(n(u+n)/h_*^2),\qquad O(n(u+n)/h_*^2),\qquad
  O(n(v_1+1)/h_*^2),\qquad O(n(v_2+1)/h_*^2).                    \tag{2}
$$
The factor $J$ in [WEIGHTS (8)](WEIGHTS.md) disappears. Neither fees nor local evaluation times are assumed for use of precomputed, input-independent tables in this communication statement. They can take exponential or larger time and storage. There is no interaction, server collusion, computational assumption, or reading a field element as bits.
* When each $r_j=1$ and $g$ is fixed, one obtains a binary $k$-query LDC of length $O_k(M)$ for $\Omega_{k,P,g}(N)$ message bits. This uses the final cloning and smooth-code step of [WEIGHTS §7](WEIGHTS.md), including [Briët–Dvir–Gopi Lemma 1.11](https://arxiv.org/pdf/1609.06355#page=7). It gives a converse with linear parameters in the positively dominated case of [Briët's question](https://arxiv.org/pdf/1611.06385v2#page=6). In particular it includes scalar forms dominated by plane sub-stochastic arrays. The ordinary norm bound on signed forms does not imply the hypothesis on $R_i$. There is no inference about the unrestricted signed converse.

We give constants, mostly for checking that the powers are independent of the size parameters.

## 2. A common uniform input law

For each $y$ choose maximizing signs, letters and amplitudes as in [WEIGHTS §1](WEIGHTS.md). Let $u_{ja}(y)\ge0$ be the amplitude at site $a$ of role $j$, $\sum_a u_{ja}(y)^{p_j}=1$. Put
$$
 \rho_{ja}=\mathbb E_y u_{ja}(y)^{p_j},\quad
 P_{ja}(y)=2^{-N}u_{ja}(y)^{p_j}/\rho_{ja},\quad
 W_i(\mathbf a)=R_i(\mathbf a)\prod_j\rho_{j a_j}^{\theta_j}.
$$
Drop zero-mass sites. For fixed $\mathbf a$ abbreviate $P_j=P_{j a_j}$ and
$$
                  F(y)=\prod_j P_j(y)^{\theta_j}.
$$
Write $D_{i\mathbf a}(y)$ for $T_i/R_i$ evaluated on the chosen letters at $y$, times the optimizer signs, with zero at zero blocks. Thus $|D|\le1$, and (1) gives
$$
   \mathbb E_i\sum_{\mathbf a} W_i(\mathbf a)
                    \sum_y F(y)y_i D_{i\mathbf a}(y)\ \ge g.         \tag{3}
$$
For every $i$, $\sum W_i\le1$ by (1). Also $\sum F\le1$ by Hölder.

A site $ja$ has its own law $P_{ja}$ on **all** signs. For each prefix $t$ of length $l-1$ let
$$
             m_{ja,l}(t)=\mathbb E_{P_{ja}}[y_l\mid y_{<l}=t],
$$
using any valid conditional law on a null prefix. Fix $0<c\le1/4$. Produce a word $x$ from $y$ at that site by the product channel
$$
       K_{ja}(x\mid y)=\prod_{l=1}^N
             \frac{1+c x_l(y_l-m_{ja,l}(y_{<l}))}{2}.              \tag{4}
$$
With $y$ drawn from $P_{ja}$, the new word $x$ is exactly uniform. Indeed, at step $l$, given $y_{<l},x_{<l}$ the law of $y_l$ is still its original conditional law, so $x_l$ is unbiased even given this past. Consequently
$$
 Q_{ja,x}(y)=2^N P_{ja}(y) K_{ja}(x\mid y)
$$
is a probability measure for **every site and every $x$**. Equation (4) defines distributions in a probabilistic existence proof. The protocols below never send a bias or use a database-dependent request.

The problem is that different sites use different (4). The next argument controls their joint signed score. High *individual* correlation between old and new words would not suffice.

## 3. The loss from different channels is quadratic in $c$

Use the fixed tuple from §2. At prefix $t$ set $p_j(s)=\Pr_{P_j}[y_l=s\mid y_{<l}=t]$, $s=\pm1$. Write $m_j=\sum_s s p_j(s)$, $\bar m=\sum\theta_j m_j$ and
$$
       G(t)=1-\sum_{s=\pm1}\prod_j p_j(s)^{\theta_j}.
$$
Then
$$
  \operatorname{Var}_{\theta}(m_j)\le 8G(t),\qquad
  \sum_y F(y)\sum_{l=1}^N G(y_{<l})\le 1-\sum_y F(y).              \tag{5}
$$
For the first inequality, weighted arithmetic minus geometric mean at each $s$ is at least the variance of $\sqrt{p_j(s)}$, by applying AM–GM to the square roots. This is at least $\operatorname{Var}_{\theta}(p_j(s))/4$ by the pair formula for variance. Sum over $s$ and use $p_j(s)=(1+sm_j)/2$. For the second, let $F(t)$ be the geometric mean of the prefix probabilities. Its mass loss to its two children is $F(t)G(t)$. The sum of $F$ at descendant leaves is at most $F(t)$. Multiply by $G(t)\ge0$ and sum, telescoping from the root of mass one.

For fixed $y$ let $K_{jl}$ be the binary factor of (4) at $l$ and $\bar K_l=\sum_j\theta_j K_{jl}$. The probability measure $\bar K=\prod_l\bar K_l$ dominates $\prod_j K_{j a_j}(\cdot\mid y)^{\theta_j}$ **pointwise**. The mass difference summed over $x$ is at most
$$
 \begin{aligned}
  \sum_l\left(1-\sum_{b=\pm1}\prod_j K_{jl}(b)^{\theta_j}\right)
     &\le\sum_{l,j}\theta_j\,D_{\rm KL}(\bar K_l\|K_{jl})\\
     &\le 2c^2\sum_l\operatorname{Var}_{\theta}(m_{j a_j,l}(y_{<l})).
 \end{aligned}                                                     \tag{6}
$$
The first step uses $1-\prod_l a_l\le\sum_l(1-a_l)$ for affinities in $[0,1]$, then $1-e^{-u}\le u$ with the weighted log likelihoods under $\bar K_l$. For the last step use natural-log divergence bounded by chi-squared divergence. For binary signs with means $\alpha,\beta$ this latter divergence is $(\alpha-\beta)^2/(1-\beta^2)$ and $|\beta|\le2c$. All channel probabilities are positive.

From (5)–(6), for every tuple and every function $f(x,y)$ of absolute value at most one,
$$
 \left|\sum_y F(y)\sum_x f(x,y)
    \left(\bar K(x)-\prod_j K_{j a_j}(x\mid y)^{\theta_j}\right)\right|
         \le16 c^2(1-\textstyle\sum_y F(y)).                       \tag{7}
$$
Here $\bar K$ depends on $y$ and on the tuple. In particular use $f=x_iD_{i\mathbf a}(y)$. Under $\bar K$, $x_i$ has mean $c(y_i-\bar m_i)$ at the indicated prefix. The desired signal is first order in $c$.

## 4. The centering term costs at most a power of $\ln M/N$

For fixed $j,i,y$ the product $W_i(\mathbf a)F(y)$ equals $2^{-N}R_i(\mathbf a)\prod_s u_{s a_s}(y)$. To bound the loss when replacing $y_i$ by $y_i-\bar m_i$, insert $|m_{j a_j,i}|$ into the $j$-th factor and use (1), then Jensen. This gives
$$
 \mathbb E_i\sum_{\mathbf a} W_i(\mathbf a)\sum_y F(y)|m_{j a_j,i}|
 \le \left(\mathbb E_i\sum_a \rho_{ja}\,
              \mathbb E_{P_{ja}} |m_{ja,i}|^{p_j}\right)^{1/p_j}.   \tag{8}
$$
If $Y$ is uniform, pick $A$ given $Y$ with probabilities $u_{ja}(Y)^{p_j}$. The posterior given $A=a$ is $P_{ja}$. By the entropy chain rule and binary Pinsker,
$$
    \tfrac12 \sum_a\rho_{ja}\sum_i\mathbb E_{P_{ja}} m_{ja,i}^2
        \le I(Y;A)\le\ln M.
$$
For $p_j\le2$ use the quadratic bound directly by monotonicity of probability norms and otherwise use $|m|^{p_j}\le m^2$. As $P\ge2$, all of (8) are at most $(2\ln M/N)^{1/P}$ when $2\ln M\le N$. This bound also works for their $\theta$-weighted sum. The application of the **individual** positive norm in (8) is why the target-dependent tuple weights cannot concentrate the error on a set of specially predicted coordinates.

Suppose first $2\ln M/N\le(g/4)^P$. Set $c=g/128$ and $g_0=cg/2$. Using $\sum_j\theta_j=1$ and the definition of $Q$, the joint score now satisfies
$$
 \begin{aligned}
  &\mathbb E_{i,x}\sum_{\mathbf a} W_i(\mathbf a)
         \sum_y\prod_j Q_{j a_j,x}(y)^{\theta_j}\,
                       x_i D_{i\mathbf a}(y)\\
  &\qquad \ge c(g-g/4)-16 c^2 \ \ge g_0 .                         \tag{9}
 \end{aligned}
$$
The expectation over $x$ is uniform. This is the step that would fail for sites independently completing their words on different probability spaces.

## 5. Returning one letter

We include the use of the rounding argument of [WEIGHTS §§2,3,5,6](WEIGHTS.md) to make the change of variables explicit. Use
$$
 L=(64k/g_0)^P,\qquad \gamma=g_0/(1024k L^2),\qquad h=g_0\gamma^k/(8L).
$$
Cut tuples from $W_i$ if any marginal mass at a site exceeds $L\rho_{ja}$. The loss is at most $g_0/64$ by the marginal norm estimate of WEIGHTS §2, as the geometric mean of the $Q$'s integrates to at most one at fixed $x$. Write the remaining weights $W'_i$. They are independent of the word. At every **fixed** $x$ use the densities
$$
                   \nu_{ja}(y)=2^N Q_{ja,x}(y)
$$
with reference $y$ fully uniform on the $N$-cube. These all have mean one, so **no position restriction** and no posterior cutoff of WEIGHTS §4 is needed. The tuple product of $\nu_{j a_j}^{\theta_j}$ integrated against uniform $y$ is exactly the weight in (9).

For clarity, for each dyadic $1/(2L)\le\lambda\le2^N$ choose $b_\lambda=\lceil 2L\lambda\rceil$ trials. Each trial draws one $y$ uniformly, shared among all roles at design time. The first site must have $\nu_1\ge 1/L$ with $\lambda\le\nu_1<2\lambda$, all others must have $\lambda/L\le\nu_j\le 2L\lambda$. Omitting the other tuples costs less than $g_0/32$ by the mean-one Hölder estimates in WEIGHTS §3. Mark qualifying sites independently with probability $\gamma(\nu_j/b_\lambda)^{\theta_j}$. At each site the total expected number of marks is at most $8\gamma L^2$ by the geometric series and mean one. Use the original letter at its unique marked trial and the optimizer sign times a trial sign. Trial signs are independent across trials, uniform with product one across roles in each trial. A site with zero or multiple marks uses an independent fair fallback sign. The joint score uses the product of reported signs and the block $T_i/R_i$ on the reported letters. No role sends its amplitude or the trial number.

Different trials give zero expected contribution by the sign cancellation of WEIGHTS §5. For the common trial the joint mark probability before enforcing uniqueness is $\gamma^k\prod_j \nu_j^{\theta_j}/b_\lambda$. This recovers the trimmed (9) times $\gamma^k$ upon summing. Other marks change the signed expectation by at most $8k\gamma L^2\gamma^k$ by independence of other trials and Hölder, even if negative scores lose mass unevenly. Choose deterministic tables attaining at least $g_0\gamma^k/2$ weighted correlation. Replace each bounded score by a deterministic output sign of no worse mean on the active answers for that tuple. Divide $W'_i$ by $2L$ and round down on a power-of-two grid of size at least $\max(2M,M^k/h)$. Pad the deficits to target-independent integer site counts by the lists in WEIGHTS §6. Output a fair bit on the padding. This gives advantage at least $h$ with actual fair tapes and complete individual privacy.

If $2\ln M/N>(g/4)^P$, let $b=\min(N,\lfloor\log_2 M\rfloor)$. Use only the first two roles for Hadamard retrieval on the first $b$ bits, sending independent-of-target marginally uniform $b$-bit names with XOR the desired unit vector. For targets beyond $b$ use identical uniform names and predict fairly. Other roles always receive a fixed name. This gives average advantage $b/N\ge (g/4)^P/(4\ln 2)$. Thus $h_*=\min(h,(g/4)^P/(4\ln 2))$ works for all $N,M$. This proves the theorem. $\square$

## 6. Other exponents and limitations

If $\sum_j\theta_j<1$, append an analytical role with one site and one letter and exponent $1/(1-\sum_j\theta_j)$. It does not change either norm. An actual extra server is unnecessary. In the small-$\ln M$ proof the extra role has just one letter and one sign, a deterministic function of the database after fixing the design tables. It always has the same name. The first real server can send that sign as one extra bit. For scalar codes it can instead fold the sign into its own, since the active decoder uses only the product (with a tuple-dependent sign, chosen by the user) and padding is ignored. One can use the same product convention in the block case by randomizing a score in $[-1,1]$ with its sign product, or by selecting the better sign times the product for each **tuple of letters**, without conditioning on the signs. This also removes the extra bit. For the large-$\ln M$ case run the two-server Hadamard step directly on real roles. Constants now depend on the new exponent.

The theorem is not a converse to the bare signed norm question. Also the threshold $g\gg (\ln M/N)^{1/P}$ in the transport proof has a purpose. At $M=2^N$ take diagonal scalar matrices with the $i$-th signs of all possible words on the diagonal. Maximizers can put all mass at the observed word, giving value $N$. At these sites $m_{ja,i}=y_i$ on the whole conditional support, so the centered channel carries **no** signal. The large-name alternative is needed. Neither this observation nor a successful transfer of an assumed set of forms produces the desired small communication by itself. See the [finite checks](transport.log).
