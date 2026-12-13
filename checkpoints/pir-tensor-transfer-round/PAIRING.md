# A row-and-column sampling test for translations

The new issue in the one-bit proposal is the **actual** answer length at each seed. A right server can change its whole readout space with its address. The union of the coefficient lists over the seeds can have dimension $N$ even if each individual rank is tiny. No common list, bound on its dimension, or bound on the rate of change of these spaces will be used here. Even nonlinear compression is allowed. This result does not require the previous upper bound, the table reduction used there, or an argument over the complex numbers.

All logarithms are to base two unless marked otherwise. Each application is to one simultaneous pair of queries, two replicated noncommunicating servers, and a bit database. Write $M=2^w$. The $M$ labels used in a test can be a subcube of a larger database. Set all other bits to constants. The right query is a uniform $r$ in a finite abelian group $G$, the left query is $r+v(x)$ for $x\in\mathbb F_2^w$. These are the actual query names, not addresses obtained by projecting away other parts visible to a server. Each complete single-server view at any fixed database has TV zero between any two targets. This follows from translation and local processing. Fair-bit uniform sampling is exact with fixed tape length for 2-groups. No complexity bound on local computation, public tables or storage is needed for the lower bounds.

## 1. Statement

The right sends $b$ bits, with padding if necessary. At every left address $p$ suppose the client can use one of $P$ scalar bits $H_{p,c}(X)$ of the left answer, $1\le c\le P$. They may be arbitrary functions of that answer, with different definitions at different $p$. The choice $c(r,x)$ is determined from the query edge, before looking at the answers. We first assume the recovered bit has the form
$$
         H_{r+v(x),c(r,x)}(X)\ \oplus\ g(r,x,\text{right answer at }r).
                                                                \tag{1}
$$
The estimate will allow errors, and we remove the additive decoder hypothesis altogether when the left sends just **one bit**. We also give the consequence for two arbitrary binary linear banks with any decoder. Additional random tapes independent of the client seed can be drawn once and fixed for the argument using mean error on uniform data, target and seed. This includes preshared server coins independent of the client. Any extra client randomness conditional on the edge can be fixed as an independent tape used to sample its conditional law. In the palette case the choice must still have the stated dependence. The test does not assume that fixing arbitrary portions of an address leaves a private protocol.

For directions $d_j\in\mathbb F_2^w$ let
$$
    v_D(x)=\sum_{A\subseteq [j]}v(x+\sum_{i\in A}d_i),
      \qquad D=(d_1,\ldots,d_j).
$$
These are **positive sums** in $G$. For a bit table $X$, use the same notation $X_D$ with addition modulo two. The empty list gives the original function. Let $1\le L\le w$. Suppose $v_D$ is constant in $x$ for every list of $L$ directions. In particular this holds for a binary elementary abelian shift of degree at most $L$, including its top derivative. Let
$$
                    \epsilon_* = 2^{-9}16^{-L}.
$$
If (1) has average bit error $\le\epsilon_*$, then
$$
 \boxed{\displaystyle
       w \le 2^L\left(\log(b+1)+16+5L+(L+1)\log(4P)\right).
       }                                                       \tag{2}
$$
Nothing is asymptotically optimized in the small constants. Section 5 allows the last shift to have a small image instead of being constant. Unlike a union bound over all inputs at all stages, the error hypothesis here only costs $O(L)$ bits of reliability.

**One arbitrary left bit.** For any decoder of this bit and any $b$-bit right answer with mean error $\varepsilon\le 1/2$, (2) holds with $P=1$ if
$$
                    \varepsilon+b/M+H_2(\varepsilon)\le\epsilon_*,
                                                               \tag{3}
$$
where $H_2$ is binary entropy. Indeed, write $Y$ for the right answer. At fixed $r,x,Y$ the decoder either uses the left bit up to a complement, or is constant as a function of it. In the first case set $g$ to its value on input zero. In the second, (1) might fail. For fixed $r,x$, let $\rho_{rx}$ be the probability of this second case and $\varepsilon_{rx}$ the conditional mean error, both over the uniform $X$. Then
$$
 H(X_x\mid Y,r)\ \le\ 1-\rho_{rx}+H_2(\varepsilon_{rx}).
$$
In the constant case the error bit together with $Y,r,x$ determines $X_x$. In the other case charge one bit. The target $x$ here is an index of a random database coordinate, fixed in the entropy. At each $r$ the sum over $x$ of $1-H(X_x\mid Y,r)$ is at most $H(Y\mid r)\le b$, by independence of the bits. Averaging gives $\mathbb E\rho_{rx}\le b/M+H_2(\varepsilon)$. This proves (3), including the possibility that the client ignores the bit selectively depending on the database through $Y$.

**Binary linear banks.** If the left has $l$ bits and both answers are binary linear or affine in the database, an arbitrary decoder with average error $\varepsilon$ can be replaced on uniform data by (1) with $P\le2^l$ and error $\le\varepsilon$. On each edge, if the target is in the joint row span, choose a representation. Otherwise the two answers leave the bit uniform by pairing along a common kernel vector, so any fixed output has the same average error. Constants can be absorbed in $g$. If the left contraction is chosen among a shorter list, use that actual palette size in (2). For example, allowing only $t$ selected bits out of $l$ costs at most $\sum_{j\le t}\binom lj$ choices for XOR. The theorem is much weaker for unrestricted choice from a wide bank.

## 2. The sampling step with missing entries

The following elementary fact is useful over bits rather than just for linear ranks. Let $A\subseteq [M]\times[M]$ be a public domain. At positions in $A$ let $F(x,y)$ be required bits that may depend arbitrarily on a random database. Suppose each row has a public codebook of at most $2^B$ possible predictor vectors on that row, and each column also has such a codebook. There are choices, depending on the database, giving row and column predictors $R,C$ with respective expected errors $e_R,e_C$ on $A$, **normalized by $M^2$**, not by $|A|$. Then the entire partial matrix has a public predictor codebook of log size at most $tB$, with expected error on $A$ at most
$$
              3e_R+2e_C+\frac{8(B\ln2+1)}{t} .                \tag{4}
$$
Here $t$ is any positive integer. There is no assumption of independent corruptions or linear codebooks.

Choose $t$ rows independently and uniformly with replacement. The predictor records their $R$ codewords. In each column choose from its own codebook a word that minimizes the fraction of sampled rows disagreeing with these observations on $A$, with a deterministic tie rule. Outside $A$ count zero loss. For fixed data, column and candidate word, write $p$ for its fraction of disagreements with $R$ over all $M$ rows, and $\widehat p$ for the empirical fraction. By the binomial lower-tail inequality,
$\Pr(\widehat p\le p/2)\le\exp(-tp/8)$ for $p>0$. Thus the expected maximum of $(p-2\widehat p)_+$ over the column codebook is at most $8(B\ln2+1)/t$, by a union bound and integrating the tail. The chosen word has empirical loss no greater than the specific $C$ word, whose expected loss against $R$ averages to at most $e_C+e_R$. Add the loss of $R$ against the truth. This proves (4) in expectation, so one public sample of rows, fixed independently of the database, works. The chosen codewords need not be supplied by an actual protocol to an observer. The argument bounds the number of possible approximants for a counting contradiction. No new queries occur in the PIR.


## 3. Turning independent labels into a repeated difference

Let $\delta_j=2^{-8}16^{j-L}$ and $\mu_j=2/(4P)^{2^j}$. For uniform $X$ prune all $(r,x)$ of conditional error $>\delta_0$. At least half the pairs remain by the hypothesis. Keep one color of density at least $1/(2P)=\mu_0$ in the original measure. Absorb its index into $H$. One could choose the most frequent surviving color separately at each left address instead. The preserved domain is independent of the database.

Inductively, for each $D,r$ at stage $j$ there is a public set $A_{D,r}$ of indices, and a public codebook of size at most $2^{b_j}$ whose selected word, as a function of $X$, predicts
$$
                 X_D(x)+H_{r+v_D(x)}(X)                          \tag{5}
$$
at every $x\in A_{D,r}$ with probability of error at most $\delta_j$ over $X$. The mean density of these sets over independent uniform directions and seed is at least $\mu_j$. For $j=0$ take $b_0=b$, using the right answer and the functions $g$. To make the induction unambiguous, choose a single encoder per $D,r$ giving a whole word simultaneously, with the indicated individual error bounds. At later steps the selected word need not be computable from any original single answer.

Fix $D,r$. On pairs of labels $(x,y)$ set the required bit to
$$
              F(x,y)=X_D(x)+X_D(y)+H_{r+v_D(x)+v_D(y)}(X).
$$
Use the domain
$$
 \mathcal A=\{(x,y):y\in A_{D,r+v_D(x)},\
                         x\in A_{D,r+v_D(y)}\}.
$$
Each row is predicted by the word at $r+v_D(x)$, plus the bit $X_D(x)$. Columns use the opposite choice. This step uses commutativity. Each codebook needs $B=b_j+1$ bits. The probability of error at every included pair is at most $\delta_j$ on either prediction, regardless of dependence.

Let $\rho$ be the mean density of $\mathcal A$. In averaging, put $p=r+v_D(x)+v_D(y)$. Conditional on $D,p$, the pair $x,y$ is still independent uniform. Membership is precisely the conjunction of two copies of
$$
                       x\in A_{D,p-v_D(x)}
$$
at these two independent labels. Their mean joint probability is at least $\mu_j^2$ by the mean-square inequality, so $\rho\ge\mu_j^2$. This change of variables is made in the proof, with **no** statement of privacy after adversarial conditioning on a seed.

Apply (4), choosing for each $D,r$ a suitable fixed sample with
$$
             t_j=\left\lceil\frac{8((b_j+1)\ln2+1)}
                                   {\delta_j\mu_j^2}\right\rceil .
$$
Averaged over $D,r$ the error normalized by the whole square is at most $5\delta_j\rho+\delta_j\mu_j^2\le6\delta_j\rho$. Within $\mathcal A$ discard any pairs whose conditional error over $X$ exceeds $16\delta_j$. The discarded mass is at most $6\rho/16$. Thus the remaining domain has density at least $\rho/2\ge\mu_{j+1}$ and per-entry error at most $\delta_{j+1}$.

Now change variables **after** the matrix approximation, setting $d=x+y$. For uniform $x,y$ the label $x$ and direction $d$ are independent uniform. On the diagonal $y=x+d$ the required expression is exactly (5) for the longer list $(D,d)$. Each such diagonal is obtained by restriction of the same predictor codebook. This proves the induction with
$$
             b_{j+1}=t_j(b_j+1).
$$
Sampling only on the diagonal at the outset would not prove this. A matrix can encode independent bits on a diagonal with rank one in every vector-valued row and column.

Writing $u_j=\log(b_j+1)$ gives
$$
 u_{j+1}\le2u_j+13+4(L-j)+2^{j+1}\log(4P).
$$
Indeed $b_{j+1}+1\le32(b_j+1)^2/(\delta_j\mu_j^2)$. Dividing by $2^{j+1}$ and summing gives
$$
     \log(b_L+1)\le 2^L\big(\log(b+1)+13+4L+L\log(4P)\big).       \tag{6}
$$

## 4. The remaining independent data

The probability of a linearly dependent list $D$ is $<2^{L-w}$ by exposing directions in order. If $2^{L-w}>\mu_L/2$, then $w<L+2^L\log(4P)$ already implies (2). Otherwise some independent $D$ and some $r$ retain at least $M\mu_L/2$ labels. Take one per occupied coset of the $L$-dimensional space spanned by $D$. This gives at least $M\mu_L/2^{L+1}$ independent unbiased bits $X_D(x)$, since each is the parity on a disjoint nonempty coset. The common last $H$ can be sent as one extra bit. The predictor word and this bit permit estimating each parity with error $\le2^{-8}$. For $k$ independent unbiased bits each predictable from a message with this individual error, the message has entropy at least $(1-H_2(2^{-8}))k>k/2$ by conditional subadditivity. Hence
$$
        b_L+1\ \ge\ 2^{w-L-2}\mu_L .
$$
With (6) and the expression for $\mu_L$, this proves (2).

## 5. Extensions and limits

* **Small remaining image.** If the final $v_D(x)$ has at most $R$ possible values per $D$ instead, send at most $R$ bits for the remaining $H$ terms. In the independent-list case $b_L+R\ge 2^{w-L-2}\mu_L$. This also works if an exceptional set of direction lists, including the dependent ones, has measure at most $\mu_L/2$. For example one may have a high-degree perturbation in any $c$ binary coordinates at cost at most $R=2^c$. This is a bound on an auxiliary encoding only.
* **Carries.** When $G$ is abelian of exponent dividing $2^h$, a sum of arbitrary functions of at most $k$ input coordinates each has constant $v_D$ at $L=k+h-1\ge1$. Expand functions in squarefree integer monomials with coefficients in $G$ by Boolean inversion. In $f(x)+f(x+d)$ a monomial of positive degree $j$ contributes to its own degree with multiplier $1+(-1)^{|\operatorname{supp}d\cap J|}$, either 0 or 2, using $1-x_i$ for a flipped bit. All other terms drop degree. In $k+h-1$ steps any nonconstant term has stayed at the same degree at least $h$ times. This kills it. For the elementary binary case $h=1$. No division by the order is involved.
* **Components of the seed.** If the client also sends independent public randomness used to choose the displacement table, one can fix such a component by averaging before the argument provided the same label test and degree bound work for each component. For commuting permutation shifts, restrict to a common orbit and use the abelian action modulo a point stabilizer. This requires the actual displacements in that quotient to satisfy the test. Uniformity on the original space is a mixture of uniform laws on its orbits. Conjugating each server's entire query alphabet by a fixed bijection leaves the calculation unchanged.
* **Correctness quantifier.** A per-database, per-index guarantee transfers directly to the subcube test. If only a global mean guarantee is assumed, its restriction to that subcube must be justified. The theorem above uses mean error on the tested database distribution, not a guarantee for individual seeds. In particular it applies to zero error and to $N^{-5}$ per-input error with a large tested subcube and $L=O(\log\log N)$.
* **Model.** The estimates do not apply to arbitrary permutations, interactive messages determined by earlier database answers, or an unrestricted collection of data-dependent left contractions. Even with linear answers, using $P=2^l$ for a bank of $l$ left bits can make (2) weak. For an arbitrary nonlinear multi-bit left answer a choice among its Boolean functions depending on the right answer is not a public domain. The single-bit reduction in Section 1 avoids precisely this issue.
