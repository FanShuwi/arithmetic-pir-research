# Nonlinear row functions at just one server

## 1. The restriction and its cost

Use the ordinary simultaneous two-server bit model of [ONE-TABLE](ONE-TABLE.md). Let the independent data be $m$ rows of $l$ bits, $N=ml$. Write $X=(X_1,\ldots,X_m)$ and target $(a,j)$. The first response can be any $v$ bits. No restrictions on queries, coupling between roles, the number of query names, or the client's joint reading. The mean error on independent uniform word and target and the full-view TVs at fixed words satisfy $g=1-2\epsilon-\zeta_A-\zeta_B>0$. Server coins independent of input and client coins can be fixed for the mean score, assuming the bounds below for each realized tape.

At any second site $q$, the response is an arbitrary function of
$$
                         S_q=\sum_{b=1}^m f_{qb}(X_b) .              \tag{1}
$$
Use any abelian group $G_q$, including a product or a group of arbitrary exponent. Only finite supports occur. **Each row function may be an arbitrary lookup table**, varying with the row and site. Subtract its value at the all-zero row and absorb the constant in the postprocessing. Use these normalized functions below. The following three quantities measure the structure, in bits. For a fresh uniform row $Z$ let
$$
 \begin{aligned}
  s_q &=H(\Psi_q(Z)),\qquad \Psi_q(z)=(f_{q1}(z),\ldots,f_{qm}(z)),\\
  d_q &=H(S_q),\\
  R_q &=\log_2\left|\left\{\sum_{b\in J} f_{qb}(\cdot):J\subseteq[m]\right\}\right|.
 \end{aligned}                                                     \tag{2}
$$
Use common upper bounds $s,d,R$ respectively. The last parameter counts distinct subset sums as **functions of a single row**, before any word is inserted. A subscript on $f$ refers to a physical row, even when all those functions are evaluated on the same trial row. We do not assume that $s,d,R$ are bounded by the length of a compressed answer. In particular, writing a tabulated function as an encoding of the entire database in a group sum need not meet this test.

**Theorem.** Put $\rho=g^2/16$, $t=\lfloor v/\rho\rfloor$, $\kappa=\rho^2/32$. Then
$$
 \boxed{\displaystyle
 \frac g2\le
 \frac{8(\ln 2)s}{\rho^2 l}+
 \frac{16(\ln 2)(1+t(d+1))\,t(R+1)}{\kappa^2 m}.}                 \tag{3}
$$
In particular, for constant $g>0$, if $s=o(l)$ then
$$
                      (v+1)^2(d+1)(R+1)=\Omega_g(m).              \tag{4}
$$

**Example with a true download tradeoff.** A site chooses any function $\phi_q:\{0,1\}^l\to G_q$ and arbitrary public integer weights $c_{qb}$, both depending on its entire query. It returns the one group element $\sum_b c_{qb}\phi_q(X_b)$. If $|G_q|\le2^w$, all three budgets are at most $w$. For $R_q$, only the subset sum of the weights modulo the exponent matters. Thus for $m=l=\sqrt N$ and fixed $g$, either $w=\Omega_g(\sqrt N)$ or $(v+1)(w+1)=\Omega_g(N^{1/4})$ (with suitable fixed thresholds). In all cases $v+w=\Omega_g(N^{1/8})$ for large $N$. Here $w$ is the paid width for the raw group value. This remains a statement about the original budgets when the reply is subsequently compressed. The group law itself and the nonlinear map may change at every request. There is no restriction on the other server, including its access to the entire matrix. Privacy is needed only for the two honest marginal query distributions.

More generally $\sum_b\sum_{k\le r} c_{qbk}\phi_{qk}(X_b)$ with $w$-bit group, arbitrary nonlinear functions, and arbitrary weights, has $s,R\le rw$ and $d\le w$. For a vector of $w$ binary parity sums one can also use the **joint** span of the row maps into $\mathbb F_2^w$ for $R$ and the entropy of the tuple of basis functions on one row for $s$. These may be much smaller than the number of rows. In the target communication regime on a balanced rectangle with constant advantage, even $r=N^{o(1)}$ is excluded. The same holds for $1/g=N^{o(1)}$ and all three budgets $N^{o(1)}$. Allowing the local profile to encode an entire row with $s=l$, or giving individual rows unrelated maps with $R$ of order $m$, escapes (3). We make no unrestricted polynomial PIR lower-bound claim.

## 2. A common information bound for different conditionings

Here is the main issue. Different target rows can be tested against different partner sites. Exposing the partner's information separately for each test destroys a direct sum of ordinary conditional information inequalities. We build one classical encoding which **does not use the selected partners**.

Consider fixed row functions $F_b:\{0,1\}^l\to G$ and
$$
 T=\sum_b F_b(X_b),\quad D=H(T),\qquad
 K=\log_2|\{\sum_{b\in J}F_b(\cdot): J\subseteq[m]\}|.
$$
For any function $\psi$ of one row put $C=(\psi(X_b))_{b=1}^m$. For an index $i=(a,j)$ use $b_i(Y)=\mathbb E|\mathbb E[(-1)^{X_{aj}}\mid Y]|$.

**Lemma.** Mark a row $a$ if for some $j$ and some $\psi$,
$$
                      b_{aj}(T,C)-b_{aj}(C)\ge\rho/2 .
$$
The choices of $\psi,j$ may be entirely different for each marked row, without any entropy restriction on $\psi$. At most
$$
                      16(\ln2)(1+D)K/\kappa^2                      \tag{5}
$$
rows are marked. The same map $\psi$ must still be used at all row positions *within* a given test.

### 2.1. One distinguishable shift and few other distinguishable shifts

Fix a marked row and its witness. Conditional on $C$, the rows are independent. Let $P$ be the law of $\sum_{b\ne a} F_b(X_b)$ given $C_{-a}$. Draw $x,x'$ independently from a uniform row conditioned on the **same** random value $C_a$. They are jointly independent of $C_{-a}$. Write $L_zP$ for translation by $z$, and put
$$
 \Delta_b=F_b(x)-F_b(x'),\qquad
 D_b=1-\langle\sqrt P,L_{\Delta_b}\sqrt P\rangle .
$$
The same trial pair is used for every $b$. All expectations in the next two bounds include the conditional data and the trial pair.
$$
              \mathbb E D_a\ge\kappa,\qquad
              \sum_{b\ne a}\mathbb E D_b\le(\ln 2)D.              \tag{6}
$$

For the first bound compare the signed measure on $T$ at fixed $C$ to the product of its marginal and the conditional mean of $(-1)^{X_{aj}}$. The total absolute difference is bounded by the mean $\ell_1$ distance between $L_{F_a(x)}P$ and $L_{F_a(x')}P$, by inserting the independent copy $x'$. This bounds the increase of the optimal bias. The distance is at most $2\sqrt{2D_a}$ by Cauchy–Schwarz on square roots, giving the claim by Jensen.

For $b\ne a$, remove the $b$ term too and denote the remaining conditional law by $P_0$. The original $P$ is a convolution of $P_0$ with the law of $F_b(X_b)$ given $C_b$. Convolution can only increase affinity, by Cauchy–Schwarz or data processing. Thus $D_b$ is bounded by the squared Hellinger deficit between $L_{F_b(x)}P_0$ and $L_{F_b(x')}P_0$. Now $P_0$ does not depend on $C_b$ or $C_a$. We can average the two trial rows using a fresh common condition with the law of $C_b$, since **all rows have the same law**.

For any random family of probability laws $P_x$ with mixture $\bar P$, the expected deficit for two independent draws is
$$
 1-\|\mathbb E\sqrt{P_x}\|_2^2
 \le 2(1-\langle\mathbb E\sqrt{P_x},\sqrt{\bar P}\rangle)
 \le \mathbb E D_{\rm KL}(P_x\Vert\bar P)
$$
with the divergence in nats. The first comparison is squared distance nonnegativity, the second follows by Jensen on the logarithm. Applying this conditionally yields
$$
  \mathbb E D_b\le(\ln2)I(X_b;\sum_{c\ne a}F_c(X_c)\mid C_{-a}).
$$
By conditional independence the sum of these individual informations is at most the information of the entire set of rows other than $a$. This is at most $D$ bits, since removing conditioning and then adding the independent $a$ term cannot reduce entropy. This proves (6).

### 2.2. A common code of subset sums of functions

Independently include every row in $J$ with probability $\alpha=\kappa/(2(1+D))$. Given $J$ draw independent uniform bits $Z_b$ for $b\in J$. Store just the single function
$$
                     R_J(\cdot)=\sum_{b\in J} Z_b F_b(\cdot).
$$
Its entropy at each fixed $J$ is at most $K$. No witness $\psi$, target, trial pair or side information was used to make this encoding. This is an analytical code, never sent in the protocol.

Fix a marked $a$ and condition on $a\in J$. For every realization of $P,x,x'$ from its test consider the vector
$$
 V=\mathbb E_Z(-1)^{Z_a}
              L_{R_J(x)-R_J(x')}\sqrt P.
$$
Each translated vector has norm one. It is a function of the stored codeword with the other choices fixed. By conditioning on $R_J$ and using Jensen and binary Pinsker at this fixed $J$,
$$
          \|V\|_2^2\le
        \mathbb E_Z(\mathbb E[(-1)^{Z_a}\mid R_J])^2
                    \le 2(\ln2) I(Z_a;R_J).                       \tag{7}
$$
For a lower bound let $B_b=(L_{\Delta_b}+L_{-\Delta_b})/2$. Since the translations commute and are isometries, taking the adjoint of the averaging operator in $V$ gives exactly
$$
 \|V\|_2^2 =
  \left\langle\sqrt P,\,
    \frac{I-B_a}{2}
      \prod_{b\in J\setminus\{a\}}\frac{I+B_b}{2}\sqrt P
  \right\rangle
          \ge \frac12\left(D_a-\sum_{b\in J\setminus\{a\}}D_b\right).      \tag{8}
$$
Indeed each factor is a commuting positive contraction, so one loses at most the sum of $I$ minus the factors in the product after the first one. Equivalently expand the difference by telescoping and use the positive contraction bound at each step. For an infinite group use translations on $\ell_2$ of the countable subgroup generated by the finitely many values. No estimate depending on the smallest nonzero angle or the characteristic enters.

Averaging (8) over the witness experiment and $J$ given $a\in J$ gives at least $(\kappa-\alpha(\ln2)D)/2\ge\kappa/4$. Therefore (7) lower bounds the **same** code's expected information about bit $a$, conditional on including it, by $\kappa/(8\ln2)$. At fixed $J$, independence gives $\sum_{a\in J} I(Z_a;R_J)\le H(R_J)\le K$. Average this last bound over $J$. Each marked row costs at least $\alpha\kappa/(8\ln2)$, proving (5).

The use of independent selector bits matters. Directly adding squared Hellinger costs of successive deterministic shifts would fail already on $\mathbb Z/5$. The square root proportional to $(3,2,1,1,2)$ gives deficits $2/19$ and $5/19$ at shifts one and two. Equation (8) is for the averaged operator and avoids that invalid triangle inequality.

## 3. Apply the lemma to actual answer pairs

For any $q$ expose the entire $C_q=(\Psi_q(X_b))_b$, only for the proof. It determines the true answer at $q$. The score for a target $(a,j)$ from $C_q$ alone equals the one for predicting bit $j$ from $\Psi_q$ on one row. For each $q$ mark all columns whose score is $\ge\rho/2$. There are at most $8(\ln2)s/\rho^2$, since the row bits are independent and the sum of their mutual informations with $\Psi_q$ is at most $s$.

For each fixed A name use [the incremental argument of ONE-TABLE §2](ONE-TABLE.md) on all pairs with score at least $g/2$, now appending **the whole sum** $S_h$ and the corresponding target bit at each update. Revealing the whole sum in place of a processed answer only increases mutual information. There are at most $t$ updates. Their joint list $T$ itself has the form $\sum_b F_b(X_b)$ in a product group, with the extra raw bit for each example provided in a binary component by just its own row. Thus $D\le t(d+1)$ by entropy subadditivity. Also $K\le t(R+1)$ since the function subset sums project into at most $2^R$ choices per old sum and two choices per raw bit. Every good edge for this A name satisfies $b_{aj}(T,C_q)\ge\rho$. Outside the marked columns, the row must therefore be among (5), simultaneously for all possible partners of A.

We have a cover of all good edges by a list of exceptional rows at each A name and exceptional columns at each B name. The probability of the first kind is bounded by the row count divided by $m$ plus $\zeta_A$, and similarly for the second kind. This uses the true two marginal laws and a uniform target. On the other hand the probability of good edges is at least $1-2\epsilon-g/2$. Subtract the TVs to obtain (3). No answer has been frozen across changes to the protocol, and the list used at A is not chosen using the realized partner. The proof requires simultaneous requests and the row representation (1) at one role. It is not justified on an adaptive history by conditioning on that history.

In the test of [ONE-TABLE](ONE-TABLE.md) one can use (5) directly on any list of examples without the entropy increment. Replace its answer values by their full sums, gaining information, and take $\rho$ to be the required bias. If the exceptional column and row fractions are each at most $\lambda$, marking the former rules out that test. This is an explicit obstruction to building a short code of the proposed form even if only an unspecified private sampler is sought.

## 4. Checks and limits

[The code](rowprofiles_check.py) uses four independent three-bit rows, nonlinear maps into $\mathbb Z/5$ and four different conditioning maps, one for each desired row. There are 14 distinct stored functions for 16 subsets. It computes exact target gains, certifies outer bounds on the two expectations in (6) by rounding integer square roots outwards, and checks (7)'s first inequality and (8) on 1,848 operator instances using exact integer test vectors. See [the log](rowprofiles.log). The information inequalities, common-code lemma and PIR conclusions are proved above, not numerically inferred. [The comparisons](PRIOR.md) include the earlier coefficient-tensor test [EDGES](EDGES.md) and the linear rank and error hypotheses it used. Here the row functions may have full Boolean degree and need not admit any short parity list. This distinction is essential, as is the dependence on $s,d,R$ in (2).

## 5. The row hypothesis need not supply even approximate parity advice

Take even row length $l=2h$. At each site choose any permutation $\pi_q$ of $h$ bits, and use the bit $x\cdot\pi_q(y)$ on a row $(x,y)$. Take their XOR over all rows. This has $s,d,R\le1$. The row function can have growing degree, for example by adding the product of the last $h-1$ bits into the first bit of $y$ in the permutation.

Every binary Fourier coefficient of the row sign has magnitude $2^{-h}$. Summing over $x$ leaves precisely the unique $y$ with $\pi_q(y)$ equal to the requested $x$-frequency. On the full word, multiplication of the row signs gives magnitude $2^{-N/2}$ at every frequency. Conditional expectation given $r$ parity measurements projects onto their span, so the mean squared conditional bias is at most $2^{r-N}$. Consequently the conditional entropy of the one-bit answer is at least $1-2^{(r-N)/2}$. Polylogarithmically many parities cannot furnish the inverse-polylogarithmic entropy gap required at this role in [Ragavan v2, Remark 11.10](https://hexagonmath.org/pdf/2612.01006v2#page=121). The arbitrary other role need not have such a gap either. This is a separation of **hypotheses**, not an example of a short PIR protocol. For such a symmetric XOR there are simpler obstructions by permutation symmetry. The profile proof also allows arbitrary query-dependent row weights which need have no common symmetry.
