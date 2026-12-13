# A formal-arc test for batching the query and the reply over an extension field

This is a negative result about one way of replacing a long list of Boolean keys by coefficients of a polynomial. Both replies may change, including their nonlinear local functions of the complete mask. The relevant degree is in the argument left for the client. It is not a degree bound in the database or in a random variable.

## 1. A two-server bit interface

Let $K=\mathbb F_q$, $q=2^n$, with $q$ independent data bits $X_z$ labeled by $K$. Put $t=i+z$. The equality bit is $1+t^{q-1}$. For a public map $\delta=(\delta_1,\ldots,\delta_m)$ on $K$, consider a design
$$
       P(t,Y)+Q(t,Y+\delta(t))=t^{q-1}                      \tag{1}
$$
for all $t$ and all $Y\in K^m$, with point degrees at most $R_P,R_Q$ in $t$ for each fixed second argument. Adding 1 to one side handles equality. The two functions can be different and can mix all coordinates arbitrarily.

For example, if $\deg \delta_j\le D$, send independent uniform masks for the coefficients of polynomials $Y_j(z)$ of degree $\le D$ on the left, and the same coefficients translated by those of $\delta_j(i+z)$ on the right. At any fixed record all $Y$ occur. Each server expands its sum against the database in a formal target $I$ in place of $i$ and sends coefficients. A single one-round execution uses
$$
    \big(nm(D+1),\ nm(D+1),\ n(R_P+1),\ n(R_Q+1)\big)
$$
bits, counting the 1 in the appropriate constant coefficient. Correctness would be exact for every seed by (1), and each complete view for any fixed database would have TV zero across targets by translation of the entire uniform query tape. This is ordinary information-theoretic PIR with noncommunicating servers. Coefficient repetition can be shared, for example one may mask the *span* of the shift tables; any such variant using (1) with all local $Y$ must still pass the test below. Arbitrary finite functions can be tabulated with unbounded computation, with a possible $q^{m+1}$ entries per local function. These costs and hypotheses specify the test bed, not a new upper bound.

## 2. The barrier

Write $M=q-1$. Absorb constants in the second argument of $Q$. Suppose the directions are linear combinations over $K$ of powers $t^d$, $d\in D_0\subseteq[1,M]$. Then
$$
       D(R_P+1+S)+R_Q\ \ge\ M,
       \qquad
       D(R_Q+1+S)+R_P\ \ge\ M,                              \tag{2}
$$
where $D=\max D_0$, $S=\sum_{d\in D_0}d$. The empty set of directions requires $\max(R_P,R_Q)\ge M$. One can first combine exponents in a binary Frobenius orbit and take the least positive representative of each orbit. One can also first change $t$ by any power permuting $K^\times$, reducing positive exponents modulo $M$ to $[1,M]$, if the two point-degree caps are adjusted to the transformed supports.

In particular the full coefficient-table interface with $\max(D,R_P,R_Q)\le B$ needs $B=\Omega(q^{1/3})$, even with completely unrestricted local mask dependence. This rules out batching by short contiguous power ranges. It does not convert the degree of a sparse power into a communication lower bound. High powers with small binary weight or sparse support are a genuinely different case.

**Proof.** It is enough to treat independent masks and directions $(t^d)_d$. Indeed an identity for linear images pulls back along the linear map on masks. The same argument applies to additive maps involving binary Frobenius powers, since the map is applied to $Y$ and to $\delta(t)$ separately and the point degrees at each fixed mask are unchanged. We can assume $R_P,R_Q<M$. Interpolate coefficients in the mask variables separately with degrees $\le M$ in each; the point-degree caps persist. This is a representation of functions on the finite field.

For $t\ne0$ substitute $Y_d=t^d U_d$ and average over $K^\times$. A term $t^e Y^k$ survives exactly when
$$
                 e+\sum_d d k_d=hM .
$$
The right-hand side becomes 1. The two scalar constants with $k=0$ cancel by (1) at $t=0,Y=0$. Every remaining term has $k\ne0$ and $1\le h\le S+1$. The result is
$$
 \sum p_{e,k}U^k + \sum q_{e,k}(1+U)^k =1 .                 \tag{3}
$$
This is now an identity of **formal** polynomials. The individual degrees on both sides are at most $M<q$, because translation by 1 does not increase them. No such formal claim was made for (1) before averaging.

Set $U_d=(1+Z)^d$ in (3). Each term of the second sum vanishes to order at least
$$
           \sum_d k_d\ \ge\ (M-R_Q)/D
$$
at $Z=0$. Work modulo $Z^b$ for $b=\lceil(M-R_Q)/D\rceil\le q$. In this ring $(1+Z)^q=1$, and each term of the first sum becomes
$$
          (1+Z)^{hM-e}=(1+Z)^{-h-e}.
$$
Multiplication by $(1+Z)^B$, $B=R_P+1+S$, leaves on the left a polynomial of degree at most $B-1$ and on the right $(1+Z)^B$. If $b>B$, the coefficient of $Z^B$ contradicts (3). This proves the first inequality. Swapping the roles by translating $Y$ proves the second. Since $S\le D(D+1)/2$, the stated consequence follows. $\square$

The test is a simultaneous obstruction. There is no need to identify individual source terms that a reduction is meant to preserve. It does use the pointwise equality, full mask support, the fixed power description and the two point-degree caps. In particular it gives no obstruction to unrestricted encodings, interaction, a design correct only on some masks, or a different query coupling.
