# Multiplication tests on the record labels

A way to try for short uploads is to move the database labels by fast-to-describe permutations and send evaluations of a few global moments. This file gives an obstruction that does not prescribe the permutation at the other endpoint, require a particular basis for the replies, or divide an algorithmic batch bound by the batch size. It also gives a criterion applicable without any field-power notation.

## 1. A two-sided simulation test

There are $N$ independent data bits with labels in a set $Z$. A one-round client chooses both queries before the replies. Assume private independent server coins, if any, and no side communication. A public test space $V\le\mathbb F_2^Z$ has dimension $d>0$. Write $v_z$ for its column of evaluations in a fixed basis. We assume the elementary balance property
$$
  \dim\langle v_z:z\in S\rangle \ge d |S|/N \quad(S\subseteq Z). \tag{1}
$$
For example this holds if a transitive permutation group preserves $V$. Apply a uniform such permutation to any information set of $d$ positions. Its expected intersection with $S$ is $d|S|/N$, and each intersection gives independent columns.

A left address $q$ can return **any function** of linear measurements with row span $A_q$. Set
$$
 M(a)=\sum_z a_z v_z v_z^{\mathsf T},\qquad
 L_q=\bigcap_{a\in A_q}\ker M(a)\ \le V
$$
in the coefficient basis. Equivalently $g\in L_q$ iff $gh\in A_q^\perp$ for every $h\in V$, with pointwise products. No condition is placed on the right answer apart from a width of $b$ bits. Let $\eta_L,\eta_R$ bound the per-server TV distances for any two target indices. Let $\varepsilon$ bound the error for every database and target. These apply to full views; the proof only needs the query marginals. Fix one reference index. Allow a reference probability $\beta$ of left queries with $\operatorname{codim} L_q>D$.

**Bound.** For any $0<\tau<1/2$ and $\alpha=1-\beta-\eta_L-\eta_R-\varepsilon/\tau-D/d>0$,
$$
           b \ \ge\ (1-H_2(\tau))\,
                    \left\lceil\frac{\alpha d}{D+1}\right\rceil . \tag{2}
$$
$H_2$ is binary entropy. For exact correctness take $\tau=0$ and omit $\varepsilon/\tau$. Fixed widths are used; a variable-length answer capped at $b$ costs at most $b+1$ bits in this argument.

**Proof.** Use a uniform target and a uniform independent database. For a good left address, the fraction of positions $i$ on which every member of $L_q$ vanishes is at most $D/d$ by (1), since $v_i$ then belongs to a subspace of dimension at most $D$. The marginal left query given the target differs from the reference by at most $\eta_L$. Thus except with probability $\beta+\eta_L+D/d$ the left endpoint is good and some $h\in L_q$ has $h(i)=1$. By Markov, except with additional probability $\varepsilon/\tau$ the client seed has error at most $\tau$ averaged over databases and server coins. In the zero-error case all seeds are good.

For each $i$, keep the right addresses reached by at least one such seed satisfying **both** tests. Replacing the true right marginal by its reference costs at most $\eta_R$. Thus there is a single right address serving at least $\alpha N$ distinct targets by such seeds. This does not use conditional privacy after fixing a left query. Choose one full seed and its corresponding left address for each of these targets.

Greedily select target indices $i_1,\ldots,i_k$ from this set. At step $\ell$, for every previous index impose on $g\in V$ the conditions
$$
    g\in L_{q_j},\qquad g(i_j)=0\quad(1\le j<\ell).
$$
Their common solution has codimension at most $(\ell-1)(D+1)$. While this is less than $\alpha d$, (1) supplies a new eligible $i_\ell$ and $g$ with $g(i_\ell)=1$. Choose $h\in L_{q_\ell}$ with $h(i_\ell)=1$. The data direction $w_\ell=gh$ has value 1 at $i_\ell$, value 0 at the previous targets, and belongs to **all** the first $\ell$ left kernels. For the earlier rows use the condition on $g$, for the current row use the one on $h$. This gives $k=\lceil\alpha d/(D+1)\rceil$ directions.

Let $X_0$ be a uniform offset known to a hypothetical decoder. Put $X=X_0+\sum_\ell B_\ell w_\ell$ for independent uniform bits $B_\ell$. The right answer $Y$ at the selected address is used once. With $X_0$ and the true preceding bits, the decoder of $B_\ell$ simulates the appropriate left answer because the remaining directions are in its kernel. The target bit of $X$ equals $B_\ell$ plus known data. The database seen by each selected seed is uniform, so its error is at most $\tau$. Simulation of fresh independent local coins is sufficient. The chain rule and the binary error bound give
$$
 b\ge I(B;Y\mid X_0)\ge\sum_\ell(1-H_2(\tau)).
$$
For clarity, in each term $H(B_\ell\mid X_0,B_{<\ell},Y)\le H_2(\tau)$ by encoding the binary error of an optimal decision given that information. This argument uses the true preceding bits and incurs no cumulative error. At zero error one can instead fix the offset and count distinct answer strings. $\square$

The test is symmetric in the ability to choose either endpoint as the tested one. It does not freeze an answer of an earlier protocol: both answers can be redesigned subject to the stated low defect on one side. Nor does it require polynomial server time or linear decoding. If $L_q=0$ typically, (2) can be vacuous. In particular it is not a general PIR lower bound.

## 2. A second test for edge-dependent choices

Suppose the right answer consists of $b$ binary linear measurements. The client may decode nonlinearly. For each edge with the target in the joint span, allow the choice of **any** split $e_i=a+c$ with $a$ available from the left and $c$ in the right span. No low defect is assumed of the whole left bank. Suppose for this edge there is a $g$ drawn from a public space $U$ of dimension $u$, with $g(i)\ne0$ and $ag\perp V$ for a test space $V$ satisfying (1). Work over any common scalar extension when convenient. Then
$$
              g(i)v_i=\sum_z c_z g(z)v_z.
$$
For a fixed right address these right sides lie in a single space of dimension at most $bu$, by expanding in bases for the right span and $U$. At most $bu N/d$ distinct target positions can occur there. Consequently the probability for uniform target and honest queries that such a split exists is at most $bu/d+\eta_R$. When both answer banks are linear, the probability that no split is available is at most $2\varepsilon$ by pairing databases in a common kernel. For example, the test rules out low ratios $bu/d$ if the proposed mechanism asserts the displayed orthogonality at every spanning edge.

This second version lets the multiplier depend on the entire pair. Its requirement $u/d$ small is different from the large common annihilator used in (2).

## 3. Sanity checks and scope

The argument is on the **data label** domain. The [older recovery-degree tradeoff](../apir-strict-lower-round/RESULT.md) limits degree in the **client random seed**, a different condition. There is no control of a full interactive transcript by simply applying (2) to an adaptive query. The marginal selection proof needs one-round queries independent of the data, and the decoder must use the same right answer for all the selected indices. The fixed right query in this proof is obtained from the actual distribution of a protocol meeting the two-view privacy guarantees.
