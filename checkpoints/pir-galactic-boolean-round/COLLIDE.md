# Cancelling a first-acceptance denominator with one sign

This proves (3) of [CHANNEL](CHANNEL.md) for $k=p_1=p_2=2$. Given the score (8) of that note, with $F(\tau)\ge h>0$, we obtain **actual** signed mean advantage $\Omega(h^2/\log(2/h))$. Replies still consist of one letter and one sign at each role. The proof uses an exact correction. In particular it does not require nonnegative correlations at the individual tuples or words.

## 1. Budget both sources of imbalance together

Let $p=Q_A(y\mid x),q=Q_B(y\mid x)$ at sites $a,b$, suppressing those sites in the notation. For positive products let
$$
 d=\lfloor-\log_2 q\rfloor-\lfloor-\log_2 p\rfloor,\quad
 L_d=2^{|d|/2},\quad
 D_i(a,b)=\max\left(1,W_{iA}(a)/\rho_A(a),W_{iB}(b)/\rho_B(b)\right).
$$
Here $D_i$ denotes an overload; write $Z_{iab}(y)$ for the signed optimizer score denoted $D_{i\mathbf a}(y)$ in CHANNEL. Zero products never contribute. Then
$$
 \sum_{a,b}W_i(a,b)D_i(a,b)\le3,\qquad \sum_y\sqrt{pq}\,L_d\le2\sqrt2 .
$$
The first follows from CHANNEL (5). For the second use $\sqrt{pq}L_d\le\sqrt2\max(p,q)$. Discard terms with $D_i L_d>32/h$. The absolute loss is at most $6\sqrt2 h/32<h/2$. There are at most $J=1+2\lfloor 2\log_2(32/h)\rfloor$ remaining values of $d$. Fix one of them with signed contribution
$$
 \mathbb E_{i,X}\sum_{a,b:D_i L_d\le32/h} W_i(a,b)
             \sum_{y:\text{offset }d} \sqrt{pq}\,X_i Z_{iab}(y)
                   \ge h/(2J).                                    \tag{1}
$$
For this fixed $d$, the retained pairs depend on $i$ and the sites alone. The restriction on $y$ will be implemented inside the local tables.

## 2. A first common acceptance

Assume $d\ge0$ by exchanging roles if needed. At fixed $x$ give $(y,l)$ mass $2^{-l}$ for the finite range of nonnegative $l$ from CHANNEL `5. Use acceptance probabilities
$$
 \begin{split}
 f_a(y,l)&=\tfrac12 1[\lfloor-\log_2 p\rfloor=l]\sqrt{2^l p},\\
 f_b(y,l)&=\tfrac12 1[\lfloor-\log_2 q\rfloor=l+d]\,2^{-d}\sqrt{2^{l+d} q}.
 \end{split}
$$
Take zero at zero probabilities. Each function is in $[0,1]$ with integral at most one by the bucket inequalities. Pad the integrals to one on disjoint role-specific dummy atoms of mass one. Set $C_{ab}=\int f_a f_b\in[0,1]$. For any $y$ the mass of common acceptance is
$$
       \sum_l2^{-l} f_a(y,l) f_b(y,l)
             = 1[\text{offset }d]\,\frac{\sqrt{pq}}{4L_d}.           \tag{2}
$$

Use a common iid list drawn proportionally to mass, with independent coins at the sites for each trial. Each site takes its first accepted trial, uses the optimizer letter and sign at that $y$ (arbitrary values on a dummy), and multiplies the sign by a shared fair trial sign independent across trials. Different trials cancel. The probability that both sites select a given common real atom is its mass times the two acceptance probabilities divided by $2-C_{ab}$, by summing a geometric series for the first trial with at least one acceptance. This is the first-hit mechanism in correlated sampling; compare [Bavarian et al., arXiv:1612.01041v3, `4](https://arxiv.org/pdf/1612.01041v3#page=11). Here the desired coefficients involve a signed sum. Keeping the denominator could change even its sign.

## 3. An exact local multiplier

Independently of those trials we can give each site a sign $\sigma$ such that
$$
                 \mathbb E\sigma_a\sigma_b=(2-C_{ab})/(2+\pi)       \tag{3}
$$
**simultaneously** for every cross pair. This uses Krivine's tensor-power construction, see [Braverman–Makarychev–Makarychev–Naor, arXiv:1103.6161v3, `2](https://arxiv.org/pdf/1103.6161v3#page=6). Here are the constants and proof.

Use the functions $f$ as vectors in $L_2$ of the atom mass measure. Their norms are at most one since $f^2\le f$. Their cross inner products equal $C_{ab}$. Pad to unit vectors by orthogonal coordinates separate between roles. For the coefficients $c_l$ of $\sin(t/2)$ use the orthogonal direct sum of tensor powers of these vectors with weights $\sqrt{|c_l|}$ on side A and $\operatorname{sgn}(c_l)\sqrt{|c_l|}$ on side B. The squared norms are $\sinh(1/2)<1$. Pad again as above. Now cross inner products equal $\sin(C_{ab}/2)$. The finite family spans a finite-dimensional real space. A common Gaussian hyperplane gives signs with pair expectation $(2/\pi)\arcsin(\sin(C_{ab}/2))=C_{ab}/\pi$ by rotational symmetry in the plane of the vectors. With probability $2/(2+\pi)$ use constant $+1$ signs on both sides, and otherwise take these hyperplane signs with one role negated. This proves (3).

Multiply the sign from `2 by $\sigma$ before storing the reply. The expectation of the product of replies' signs times $T_i/R_i$ at the reported letters is now exactly
$$
                  \frac{1}{4 L_d(2+\pi)}
                       \sum_{y:\text{offset }d}\sqrt{pq}\, Z_{iab}(y).
$$
In particular the user needs no trial labels or extra multiplier bits, and does not need to know $x$.

## 4. Turn the score into requests

Use active masses $W_i(a,b)hL_d/32$ on the retained pairs and zero elsewhere. Their marginals are at most $\rho_A,\rho_B$ by the retained overload inequality. Averaging the design and using (1) gives signed mean advantage at least
$$
                b_0=h^2/\big(256(2+\pi)J\big)
$$
with zero score on unused mass. Some deterministic sign-and-letter tables attain this much. Apply CHANNEL `5.1 to obtain exact common marginals with finite fair slots and advantage at least $b_0/4$. Since $h\gtrsim g/\log(2/g)$ in CHANNEL (14), this proves (3) there.

The multiplier alone would not turn arbitrary vector answers into one-letter answers. First acceptance aligns the letter choices. The independent sign only restores the correct relative weights. The two-sided Hilbert assumption enters the overload estimate and the square roots in the profile test.

## 5. A sign reversal

Consider two site pairs with weights $8/25,17/25$. In the first pair both laws are uniform on the same two points, with score $-1$. In the second they are uniform on two-point sets sharing exactly one point, with score $+1$. The offset is zero on every common point. Thus $C=1/4,1/8$ respectively, and the weighted score in (2) is $1/200$. After first acceptance alone it is $-1/2625$. The independent multiplier restores $1/(200(2+\pi))$. This example tests the local rounding step, without an assertion that the laws are globally optimal for some tuple of tensors.

Run `python3 -B channel.py | diff -u channel.log -` in this directory. The script checks this reversal with exact fractions, 44,800 ordered pairs of laws and offsets including zeros and negative offsets (floating-point square roots), and the normalization, path estimate and first derivative of the channel on small examples including unequal exponents. These finite tests supplement the proofs.
