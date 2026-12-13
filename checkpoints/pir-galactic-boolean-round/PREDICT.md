# Two predictions of the same interactive execution

This is a general test for **ordinary two-server PIR**, including interleaved and adaptive protocols. It prices how much the actual law of one entire transcript changes on learning the database, given the other transcript. It also gives a tail bound for any two public attempts to list the opposite transcript. Neither server needs to run these predictors. The bound rules out a reversible update approach even with unlimited preprocessing. It is logarithmic in $N$ when used just to lower-bound total download.

## 1. Statement

All $\log$ are binary. Let $X$ be $N$ independent uniform signs and $I$ an independent uniform target. The client begins without database-dependent advice. Let $A,B$ be the two full local traffic records (all requests and replies) with at most $M_A,M_B$ possible values respectively. Use a public padded schedule with timing and framing accounted for. Allow arbitrary nonlinear algorithms and independent tapes. An extra common tape known to both servers, independent of the inputs and the client, can be conditioned on throughout, using that it belongs to each private view. This argument does not condition on secret correlated tapes unknown to the other server.

Write $\epsilon$ for the average error, $\zeta_A,\zeta_B$ for the pairwise TV bounds on either single-server view at any fixed word, and $\rho=2\epsilon+\zeta_A+\zeta_B$. It suffices to control the average TV between the true transcript marginal and its average over targets at the same word. With a common tape this latter control is also averaged over that tape. Take any analytical advice $Z$ obtained from $X$ alone by a possibly random channel, independently of all protocol coins given $X$. Set
$$
 \begin{split}
 d&=2\min(M_A,M_B),\\
 L&=\frac{N}{2(\ln d+(\ln 2)I(X;Z))}.
 \end{split}                                                       \tag{1}
$$
The advice is used only for the lower bound. Even if its support is huge, only its mutual information in bits enters. It can be constant.

At each $i,z$ choose any two public stochastic kernels $K_i(b\mid a,z)$ and $J_i(a\mid b,z)$, allowing subprobabilities. Write $p=p_{i,X}$ for the true joint transcript law given $i,X$. On an actual pair put
$$
 \Lambda=\log\frac{p(b\mid a)p(a\mid b)}
              {K_i(b\mid a,Z)J_i(a\mid b,Z)},                       \tag{2}
$$
with zero denominator giving $+\infty$.

**Tail bound.** For $D>0$,
$$
 \boxed{\quad
 \Pr[\Lambda\le\log D]\ \le\
 \mathbb E\min(1,D2^{-\Lambda})\ \le\ \rho+\sqrt{D/L}.
 \quad}                                                           \tag{3}
$$
For example if each predictor outputs a list based on its allowed data, use uniform probabilities on the lists. The probability that each list contains the opposite transcript **and** their actual size product is at most $D$ satisfies the same upper bound. This is one execution at one index, not a coupling of requests at two different indices. The test is also valid for long lists given low weight by nonuniform predictors.

**Information bound.** Use the true posterior predictors given $I,Z$ and the indicated transcript, with no $X$ except through this information. Then
$$
 \mathcal I=\mathbb E\Lambda
 = I(X;B\mid A,I,Z)+I(X;A\mid B,I,Z).
$$
For $L\ge1$,
$$
 \boxed{\quad
 \mathcal I\ \ge\ (1-\rho)\log L-4/\ln 2.
 \quad}                                                           \tag{4}
$$
With perfect privacy and zero error we have $\mathcal I\ge\log L$ without the additive loss. For any protocol in this model, $\mathcal I\le I(X;A,B\mid I,Z)\le V_A+V_B$, where $V_A,V_B$ are the total reply budgets. Thus costs counted in (4) must be paid in genuine downloads. This inequality discards information already evident from the other record. For deterministic simultaneous servers without advice, it counts the two conditional entropies of one reply given the other and both queries and the target. Appending independent noise or sending identical extra data on both links cannot be priced as fresh information on both.

A consequence for a proposal that sends a stationary sample from A is given in Section 5. The one-bit version has an even stronger exact bound in [STATIONARY](STATIONARY.md).

## 2. A public matrix test with arbitrary side information

Let $H_i(z)$ be complex $M_A$ by $M_B$ matrices of operator norm at most one. Then
$$
 \mathbb E\left\|\frac1N\sum_i X_i H_i(Z)\right\|\ \le\ 1/\sqrt L.    \tag{5}
$$
Here the norm is Euclidean to Euclidean. We give the elementary proof to keep the dependence on dimensions and side information explicit.

Under an independent $X$ and $Z$ fix $Z=z$, write $H=\sum_i X_i H_i(z)$ and use the smaller dimension for $HH^*$, taking adjoints first if necessary. In the expectation of the trace of its $j$-th power only index strings in which every index occurs an even number of times can contribute. There are at most $(2j-1)!! N^j$ such strings, since their positions can be paired. Each trace has absolute value at most $d/2$ by the operator norms. The same estimate includes $j=0$ with $(-1)!!=1$. Since $e^r\le 2\cosh r$ for $r\ge0$, the series for $\cosh$ gives
$$
 \mathbb E_{\rm ind}e^{\lambda\|H\|}
              \le d\,e^{N\lambda^2/2}\qquad(\lambda>0).
$$
For the true joint law, Jensen applied to the exponential divided by the joint-to-product likelihood ratio gives
$$
       \lambda\mathbb E\|H\|\le\ln d+N\lambda^2/2+(\ln2)I(X;Z).
$$
Optimize $\lambda$ and divide by $N$. This is (5). It requires no postselection of $X$ or loss exponential in the number of advice bits.

## 3. From the interactive law to a separable phase

For each pair of transcripts, force all responses recorded in them into the client, with its true input $i$. Write $r_i(a,b)$ for the chance the requests agree with both records, and $\sigma_i(a,b)\in[-1,1]$ for the conditional expected output sign, taking zero on impossible pairs. Force the incoming requests at server A and let $t_A(a,X)$ be the probability of reproducing its replies, and similarly for B. The independent tape tests and causal consistency give
$$
                    p(a,b)=r_i(a,b)t_A(a,X)t_B(b,X).               \tag{6}
$$
The conditional mean upon a real pair is exactly $\sigma_i(a,b)$. This is the interactive factorization in [DIALOGUE, Section 1](../pir-tensor-transfer-round/DIALOGUE.md). It does not say either stream of requests is independent of the word.

Let $\mu_X(a),\nu_X(b)$ be the two transcript marginals averaged over all targets. Put $k_i(a,b,z)=\sqrt{K_i(b\mid a,z)J_i(a\mid b,z)}$. Every matrix entrywise dominated in modulus by $k_i$ is a contraction. Indeed for unit vectors $u,v$ apply Cauchy–Schwarz over pairs to $|u_a|\sqrt{K_i(b\mid a,z)}$ and $|v_b|\sqrt{J_i(a\mid b,z)}$.

For $\xi\in\mathbb R$, apply (5) to entries
$$
 H_i(z)_{ab}=\sigma_i(a,b)k_i(a,b,z)
       \exp\!\left(\mathrm i\xi\ln\frac{r_i(a,b)}{\sqrt D\,k_i(a,b,z)}\right)
$$
where $r_i k_i>0$ and zero elsewhere. Contract the matrix against two vectors with moduli $\sqrt{\mu_X(a)},\sqrt{\nu_X(b)}$ and phases contributing respectively
$$
        \exp\!\left(\mathrm i\xi\ln\frac{t_A(a,X)}{\sqrt{\mu_X(a)}}\right),
        \qquad
        \exp\!\left(\mathrm i\xi\ln\frac{t_B(b,X)}{\sqrt{\nu_X(b)}}\right).
$$
Use the bilinear pairing or conjugate the first vector accordingly. Put vector entries at zero mass equal to zero. Positive marginal implies positive $t$ there. Both vectors have norm one and are **independent of the target**. In particular the contraction bound still holds if the phases or moduli depend arbitrarily on $X$ in this manner.

Average $\xi$ under the standard Cauchy density $1/(\pi(1+\xi^2))$, whose characteristic function is $e^{-|s|}$ (also by Fourier inversion of the two elementary exponential integrals on the half-lines). On a positive term the combined argument is
$$
        s=\ln\frac{p(a,b)}{\sqrt{D\mu_X(a)\nu_X(b)}\, k_i(a,b,Z)} .
$$
Equation (6) is essential to combining these phases. Multiplying by $\sqrt D$ now gives
$$
 \sqrt{D\mu_X(a)\nu_X(b)}\,k_i e^{-|s|}
   =p(a,b)\min\left(1,\frac{D\mu_X(a)\nu_X(b) k_i^2}{p(a,b)^2}\right).
$$
No impossible pair contributes. Consequently, with expectation on real runs,
$$
 \left|\mathbb E X_I\sigma_I(A,B)
      \min\left(1,\frac{D\mu_X(A)\nu_X(B) k_I^2}{p(A,B)^2}\right)\right|
                         \le\sqrt{D/L}.                            \tag{7}
$$
All complex vectors and integrals are for analysis. No real-valued message, external sampling oracle or quantum server is used.

## 4. Actual privacy and the information cost

The weight inside (7) lies in $[0,1]$. Dropping the sign costs at most $2\epsilon$. Replacing $\mu_X,\nu_X$ by the true target-dependent marginals $p_A,p_B$ can increase the minimum by at most
$$
                   (1-\mu_X(A)/p_A(A))_+
                        +(1-\nu_X(B)/p_B(B))_+ .
$$
Indeed reducing the argument of $\min(1,x)$ by a factor $c\in[0,1]$ costs at most $1-c$. The two terms average to the corresponding TV distances, hence cost at most $\zeta_A+\zeta_B$. Now the weight is exactly $\min(1,D2^{-\Lambda})$, proving (3). In particular the proof never replaces an interactive protocol by a maximal coupling of two separate streams.

Under the posterior predictors the chain rule for information proves the identity for $\mathcal I$ in Section 1. Let $l=\log L\ge0$. By (3) the integral of $\Pr[\Lambda\le l-u]$ over $0\le u\le l$ is at most $\rho l+2/\ln 2$. Also at any fixed $i,X,Z$,
$$
 \mathbb E_{p}2^{-\Lambda/2}
      =\sum_{a,b:p(a,b)>0} \sqrt{p_A(a)p_B(b)}\, k_i(a,b,Z)\le1 .
$$
So the expectation of the negative part is at most $2/\ln2$ by the exponential tail. Subtracting these two losses from $l$ gives (4).

For zero error and perfect privacy use the contraction in Section 3 with no phases, entries $\sigma_i k_i$ on $r_i>0$. The marginals in the vectors are now the true ones. Every positive contribution has $X_i\sigma_i=1$, with no false pairs by (6). This gives $\mathbb E 2^{-\Lambda/2}\le1/\sqrt L$. Jensen yields the assertion without additive loss.

To check the download interpretation, condition on $I,Z$. In the full public schedule a client message, given all previous traffic, carries zero additional information about $X$ by the independent-tape factorization for prefixes. A server's next response given $X$ and all past traffic has the same law as given $X$ and just that server's past. Indeed only this local past constrains its tape. Thus each response contributes at most its contribution to mutual information in the **local** stream: conditioning on the other past can only reduce the first entropy and leaves the second unchanged. Summing, and allowing nonnegative contributions by requests in the local streams, gives
$$
 I(X;A,B\mid I,Z)\le I(X;A\mid I,Z)+I(X;B\mid I,Z)
$$
as well as the direct full-stream bound by $V_A+V_B$. The identity
$\mathcal I=2I(X;A,B\mid I,Z)-I(X;A\mid I,Z)-I(X;B\mid I,Z)$
finishes the check. Subtracting just one local information also gives $I(X;B\mid A,I,Z)\le V_B$ and the analogous A bound. If one uses a common server tape, include it in the conditioning everywhere and allow the predictors to use it. For (5) adjoining that independent tape to $Z$ costs no further information.

## 5. Testing an adaptive reversible computation

Suppose A produces a state $A=(q,f_X(q))$ with $q$ sampled from some word-dependent distribution, and sends it unsolicited. The client makes one transition depending on $i,A$ and private randomness to a new address $r$. B receives $r$ and replies with $f_X(r)$, so $B=(r,f_X(r))$. The state alphabet has size at most $M$, counting both the address and the label. Assume that at each word and target the new state has the same distribution as the old one. This stationarity is stronger than privacy. The view at A is independent of $i$, and at B the law at fixed $X$ is independent of $i$.

A possible construction uses two public actions for each target, one for each bit value. At every state of the word's orbit, the action for the true bit advances to another valid state and preserves the distribution. The two actions must specify the same next address, so the user can compute it, and the returned labels must allow distinguishing the actions. They may be arbitrary functions off the real states. Even injectivity on the whole space is not required.

More generally suppose that given $i,A,r$ the next **label** has at most $d_0$ possibilities over all databases. This covers two deterministic actions, with $d_0=2$. Since $r$ is sampled using $i,A$ alone, $I(X;B\mid A,I)\le\log d_0$. By stationarity $I(X;B\mid I)=I(X;A\mid I)$, so $\mathcal I\le2\log d_0$ without advice. In the perfect case this forces
$$
                        \boxed{\quad N\le2d_0^2\ln(2M).\quad}       \tag{8}
$$
If the table uses addresses of $u$ bits and labels of $w$ bits then $M\le2^{u+w}$ and the actual bill is $(0,u,u+w,w)$. For $d_0$ fixed, even with constant average error $<1/2$ bounded away from $1/2$, (4) still forces $u+w=\Omega(N)$. The stronger exact count for binary labels appears in [STATIONARY](STATIONARY.md).

If stationarity instead holds to TV distance $\eta$ on average over $X,I$, then $\zeta_A=0$ and the average distance from B's marginal to its target average is at most $2\eta$. The difference in the two conditional informations $I(X;B\mid I)$ and $I(X;A\mid I)$ is at most $2(h_2(\eta)+\eta\log M)$ for $0\le\eta\le1/2$, by a coupling at each word, conditioning on whether the states differ, and concavity. Therefore in this variant
$$
  2\log d_0+2(h_2(\eta)+\eta\log M)
   \ \ge\ (1-2\epsilon-2\eta)\log\!\frac{N}{2\ln(2M)}-4/\ln2           \tag{9}
$$
whenever that logarithm is nonnegative. For $\eta\le N^{-1}$ and a fixed positive correctness margin, fixed $d_0$ still needs $\Omega(N)$ bits in these state widths. A general PIR protocol with perfect privacy can have **no** such stationarity between the two local records.

## 6. What this test adds

* [DIALOGUE](../pir-tensor-transfer-round/DIALOGUE.md) already gives logarithmic bounds for interleaved traffic by forced tapes, sampling and a second-moment argument. [Lee, Theorems 4 and 8](https://opencryptology.org/2026/1959.pdf) and [JUMPS](../pir-tensor-transfer-round/JUMPS.md) price simultaneous bit lengths. Here the quantities are the two **actual conditional likelihoods**, measured against arbitrary predictors that can even have side information. The result does not improve their total-length constants.
* [NEIGHBOURS](../pir-tensor-transfer-round/NEIGHBOURS.md) asks whether a coupling of two **different targets** changes the request streams within short lists. [Holmgren–Wu, Lemma 3.1](https://arxiv.org/pdf/2609.18020#page=8) uses common transcripts in decomposable randomized encodings. Formula (3) uses neither a second target nor a shared transcript across input words.
* [Tropp, arXiv:1004.4389, Lemma 4.3 and Theorem 4.1](https://arxiv.org/pdf/1004.4389#page=15) give the matrix Rademacher bounds by exponential moments. Section 2 only needs the contraction case. [SCALES, Section 4 at f58ab32](https://github.com/FanShuwi/arithmetic-pir-research/blob/f58ab32386594adb4b5eea94ee0dc810497f7398/checkpoints/pir-tensor-transfer-round/SCALES.md) uses a common frequency to combine likelihood ratios in an **upper** transfer. Here the Cauchy characteristic function implements a continuous cutoff in a lower-bound observable.

## 7. Reproduction

Run `python3 -B states.py | diff -u states.log -`. For a three-bit word in binary notation the interactive check sends a random three-bit vector $q$ to A, receives $a=q\cdot X$ with optional word-dependent noise, then sends $(q+e_i,d=a+t)$ to B with $t$ fair. B replies $b=(q+e_i)\cdot X+d$. A receives $z=b+t+h$ and echoes $z+a$ in the final contact. The client returns $b+t$. The auxiliary coin $h$ is either fair or has probability $3/8$ of one. Thus the test varies real privacy on the complete A stream. It also compares including $X_1$ in the analytical predictors. The four runs enumerate all paths and check the clipping identity, the TV replacement and posterior likelihoods. Probabilities use exact fractions and the logarithmic phase calculation and entropy display use floating point. The small parameters test the identities, not tightness of the asymptotic bound.

The same script enumerates every update of the parity construction in STATIONARY for $2\le N\le8$ and checks its Gram components. For $N=3$ and uniform laws on four and five addresses, normalize the first word to all zeros by public column flips. Enumerate every unordered binary code meeting the distance test (2) there and all assignments of the remaining seven words. At four addresses all 5,040 assignments fail even the local transition conditions, including (4) there. At five addresses none passes the distance requirement. At six addresses the construction works.
