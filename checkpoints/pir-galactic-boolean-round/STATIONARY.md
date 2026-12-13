# The exact cost of a stationary update with a one-bit table

This is a failed adaptive construction for ordinary two-server PIR. It permits the database to determine the *whole distribution* of the first message. There is no condition on the time, storage, group size or formula size. The obstruction is to reusing a single short state description at the two ends. It does not apply to general PIR.

## 1. Experiment and exact numbers

The input is a word $X\in\{\pm1\}^N$. For each word store a table $f_X:Q\to\{\pm1\}$ and a probability law $\pi_X$ on $M$ possible addresses in $Q$.

1. A receives nothing, draws $q\sim\pi_X$ and sends $(q,s)$ with $s=f_X(q)$.
2. At target $i$ the client uses this pair and its own randomness to choose $r\in Q$ and a decoding rule. B receives $r$ and returns $f_X(r)$. The output rule may depend on the entire client experiment.
3. Require the law of $r$ to be $\pi_X$ at every fixed $X,i$. Require zero error.

Stationarity gives perfect privacy for every single server's full view. The random transition from $(q,s)$ need not be a permutation or be known to B. The decoder can ignore the final bit. This is an additional requirement beyond ordinary privacy, which does not ask for equality of the two endpoints' address laws or reply tables.

**Theorem.** The exact minimum of $M$ is
$$
 \begin{array}{c|c}
 \text{allowed address laws} & M_{\min}\\ \hline
 \text{arbitrary, depending on }X & 2^{N-1}\\
 \text{one common law for all }X,\quad N\ge2 & 2^N-2 .
 \end{array}                                                     \tag{1}
$$
For $N=1$ one address works in both cases. For a common law the same bound holds for deterministic transitions and arbitrary word-dependent laws of **common full support**: for each $X,i$ the induced map on that support is onto, hence a permutation, so one can use the uniform law. This last observation alone does not handle stochastic transitions.

The bit widths at $M$ names in the prescribed format are $(0,\lceil\log_2 M\rceil,\lceil\log_2 M\rceil+1,1)$ in order of the uploads and then the downloads. A direct full-word download may of course be shorter. There are also robust versions at exponential order for small errors and statistical leakage, see [PREDICT](PREDICT.md).

## 2. The constructions

* Allow word-dependent laws. Set $q$ deterministically to the first $N-1$ signs of $X$, and $s$ to the last one. Keep the address unchanged. The whole word went through A. This demonstrates why it matters to distinguish a database-dependent address law from a table under a common sampler.
* For $N\ge2$ take all subsets of $[N]$ except $\emptyset$ and a fixed $L$ with $|L|\ge2$. Use the uniform law and $f_X(S)=\prod_{j\in S}X_j$. At target $i$ use the permutation $S\mapsto S\triangle\{i\}$ wherever its image is present. The two unpaired sets are $\{i\}$ and $L\triangle\{i\}$. Interchange these. On ordinary pairs use the product of the two signs. On the exceptional pair one of them already equals $X_i$. Thus the same table and address law at both ends attain the second bound.

In the second example, a server need only form one parity, taking $O(N)$ elementary operations, or can precompute $M$ bits. To draw a uniform address exactly one can reject unused strings in batches of $\lceil\log_2 M\rceil$ independent fair bits on A's private tape. The success probability per draw exceeds $1/2$ unless it is one. The tape is local, no timing channel is used, and there are no message retries. One may define any fixed output on an infinite rejection tape of probability zero. The sharp count in (1) uses unrestricted finite probability laws. Under a strict fixed-length fair-tape requirement, one can use all $2^N$ subset addresses in the second construction, giving the same bit widths for $N\ge3$. The cases $N\le2$ already have power-of-two counts.

## 3. Overlap can only move to disagreement

Write $K_{i,q,s}$ for the stochastic kernel on the next address. If two words $X,Y$ have opposite $i$-th signs and admit a common initial state $(q,s)$ with positive probability, then for **every** $r$ of positive transition probability from it,
$$
                             f_X(r)\ne f_Y(r).
$$
The same client experiment conditioned on this transition is possible in both cases. Identical second answers would violate zero error. The argument permits random decoding rules.

Define unit vectors
$$
                   u_X(q)=\sqrt{\pi_X(q)}\, f_X(q).
$$
For distinct $X,Y$ choose a differing target. Write $E=\{q:f_X(q)=f_Y(q)\}$, $D=Q\setminus E$. Then
$$
 \begin{split}
 \sum_{q\in E}\sqrt{\pi_X(q)\pi_Y(q)}
  &=\sum_{r\in D}\sum_{q\in E}\sqrt{\pi_X(q)\pi_Y(q)}
                                         K_{i,q,f_X(q)}(r)\\
  &\le\sum_{r\in D}\sqrt{\pi_X(r)\pi_Y(r)} .                       \tag{2}
 \end{split}
$$
Use Cauchy–Schwarz for each $r$, followed by stationarity. Therefore distinct vectors have nonpositive inner product.

Here is the elementary Gram argument, including the equality information that will be needed. Connect words if their inner product is strictly negative. For a connected component $C$ its Gram matrix is positive semidefinite with off-diagonal entries at most zero. Its nullity is at most one. Indeed replacing a null vector by its coordinatewise absolute value can only decrease the quadratic form and must again give a null vector. A zero in a nonnegative null vector forces zeros at all neighbors, then everywhere. Two independent null vectors could be combined to have a zero coordinate. Consequently each singular component has at least two vertices, and has a positive dependence
$$
                         \sum_{X\in C} c_X u_X=0,\qquad c_X>0.       \tag{3}
$$
Different components are orthogonal. The total rank is $2^N$ minus the number of singular components, hence at least $2^{N-1}$. This proves the first bound.

## 4. Rigidity of a common address law

Remove zero-probability addresses. Now $u_X(q)=\sqrt{\pi(q)}f_X(q)$ on one and the same positive measure. In particular (3) is a relation among the unweighted $f_X$ as well.

If $X,Y$ from different components differ in bit $i$, (2) is tight and $\pi(E)=\pi(D)=1/2$. Under **the transitions for $Y$**, $E$ is sent entirely into $D$. This uses up all incoming mass of $D$. By full support, every positive transition on $Y$ from $D$ must go to $E$. Hence at any positive transition $q\to r$ for $Y$,
$$
                   f_X(r)f_Y(r)=-f_X(q)f_Y(q).                     \tag{4}
$$
This conclusion even holds when the starting signs differ and the two transition rules can be different.

For a singular component $C$ form the function
$$
                      h_C(q)=\sum_{X\in C} c_X X_i f_X(q).
$$
It is nonzero as a function whenever bit $i$ varies inside $C$, since otherwise the two null vectors $(c_X)$ and $(c_XX_i)$ are independent. For any $Y$ outside $C$, (4) holds on the part of $C$ with $X_i\ne Y_i$. By (3) the sum defining $h_C$ is $-2Y_i$ times the weighted sum of $f_X$ on just that part. Thus
$$
                h_C(r) f_Y(r)=-h_C(q)f_Y(q)                        \tag{5}
$$
for every positive transition of $Y$ at target $i$.

If $h_C(q)\ne0$, then for words outside $C$ the bit $Y_i$ is determined by $f_Y(q)$. Otherwise two outside words with the same sign there and opposite $i$-th bits use a common positive transition to some $r$. Equation (5) makes their signs at $r$ equal, a contradiction. In particular if $i$ varies outside $C$, there is a single sign $\delta_q$ for which
$$
                  f_Y(q)=\delta_q Y_i\qquad(Y\notin C).             \tag{6}
$$

Suppose there are two singular components $C,C'$ and a word outside both. There exists a bit $i$ varying both inside $C$ and outside it. Indeed $C$ contains at least two words. If every bit varying in $C$ is constant outside, take one such bit. Then $C$ contains a full half cube with the other value of that bit, so **all** bits vary in $C$. This would leave at most one word outside, impossible.

Fix such $i$ and any $q$ with $h_C(q)\ne0$. Equation (6) makes $h_{C'}(q)=\delta_q\sum_{Y\in C'}c'_Y\ne0$. Apply (6) with $C'$ as well, since bit $i$ varies in $C$. The two signs agree on a word outside both components. It follows that
$$
                     f_Y(q)=\delta_q Y_i\qquad\text{for all }Y.     \tag{7}
$$
The argument proves (7) at **every** address with $h_C\ne0$. Now take $Y$ outside $C$ and $X$ in $C$ with $X_i\ne Y_i$. At a positive transition $q\to r$ for $Y$, (5) gives $h_C(r)\ne0$. Equation (7) makes the products at both endpoints $-1$, contrary to (4).

Thus if there are two singular components, they exhaust the word set. In particular there are never three. The Gram rank is at least $2^N-2$, proving (1). The exclusion of two missing parities in the construction realizes this rank exactly. No permutation hypothesis was used in this proof.
