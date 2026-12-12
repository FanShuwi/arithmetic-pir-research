# Binary answers with arbitrary decoding and a joint graph test

We use the bit PIR model and (5) of [LOWER](LOWER.md), including pairwise TV $\zeta_s$ for the entire query, without any restriction on the computation of a name. Here the lists are $b=b_L+b_R$ **binary** measurements. Each actual answer is any function of its local list. These can be the actual answer bits themselves. All coefficients below are from the unique squarefree algebraic normal form over $\mathbb F_2$. No hypothesis on the degree of the joint decoder is used. This is a sufficient structural condition for a lower bound, with a quantitative obstruction to discarding the condition.

## 1. A criterion even when both local lists have high degree

Trim the tapes for each target using a reference name law on each side, as in [LOWER, Section 2](LOWER.md). These trimmed measures are supported on real edges, dominated in each marginal and lose at most $\zeta_L+\zeta_R$ in mass. Use the original scale, averaging over a uniform target. Suppose on at least $\mu$ mass one can take an XOR of measurements of the two lists giving
$$
       c+\ell\cdot x+Q_A(x),\qquad Q_A(x)=\sum_{j<k}A_{jk}x_jx_k
$$
with no higher terms. Here $A$ is symmetric with zero diagonal. Require

* absolute correlation against the target sign at least $2^{-w}$ under uniform bits,
* a set $S$ of at most $s$ positions **excluding** $i$, with $Q_A(z)=0$ whenever $Az=0$ and $z|_S=0$.

The XOR, the set $S$, and even the witnesses for the rank calculation can all depend on the tape, including its partner. Higher terms may cancel between the servers.

Then (5) holds with
$$
          t\le b+\lceil2w\rceil+3,\qquad D=2,
          \qquad \delta\ge\frac{\mu}{8(s+1)}.                     \tag{B}
$$
For instance if $\mu=\Omega(1)$, $s\le N^{1-\alpha}$ for some fixed $\alpha>0$, and $b+w=O(\log N)$, both uploads cost $\Omega(\log^2 N)$ bits. For polylogarithmic $b+w$ they each cost $\Omega(\log^2N/\log\log N)$. These conclusions follow by substituting $\delta N$ in (5). Further processing can only reduce the actual download, so interpretations in terms of transmitted bits use the actual measurements or explicit bounds on their number.

**Proof.** The squared correlation is exactly
$$
   2^{-N}\sum_{z:Az=0}(-1)^{Q_A(z)+(\ell+e_i)\cdot z}.
$$
Indeed multiply the signs at $x,x+z$ and average first over $x$. This gives $\operatorname{rank} A\le 2w$. The exponent in the sum is linear on the radical, so nonzero correlation forces it to vanish there. Thus the second hypothesis implies
$$
          e_i=\ell+Ah+u,\qquad \operatorname{supp}u\subseteq S .    \tag{C}
$$
This is also necessary for that hypothesis on a correlated quadratic.

Take $\lceil2w\rceil+2$ common uniform probes in $\mathbb F_2^N$. For a fixed tape their images span the image of $A$ with probability at least $3/4$ by the dual union bound. Independently take a set $J$ of positions at rate $1/(s+1)$ (the full set at $s=0$). With probability at least $1/(4(s+1))$, it contains $i$ and misses $S$. Fix both choices retaining the average mass in (B). After keeping only coordinates in $J$ and zeroing the others, $u$ is gone. At each local name use the linear and quadratic coefficients of the local list to form
$$
        Z_q(\lambda_q,\theta)
          =\left.\left(\ell_q(\lambda_q)
                    + A_q(\lambda_q)\sum_j H_j\theta_j\right)\right|_J .
$$
These are degree-two maps. The $H_j$ are the fixed probes. Both $\ell_q,A_q$ are linear in the local XOR coefficients $\lambda_q$, even for high-degree entries. The sum of the maps on a retained tape can give $e_i$ by (C). This proves (B). Neither server needs to identify a successful XOR.

**Graph interpretation.** If the support graph of $A$ becomes bipartite off $S$, the second hypothesis holds. For a radical word zero on $S$, the induced graph on its support is Eulerian. Counting its edges on one side of the bipartition gives even parity. More generally it suffices for the graph off $S$ to have no odd cycle of length $\le\lfloor 2w\rfloor+1$. A shortest odd cycle is chordless. The binary adjacency matrix of a chordless odd cycle of length $k$ has rank $k-1$, since the kernel equation makes the coordinates 2-periodic. This contradicts the rank bound if $k>2w+1$.

## 2. When the certificate is automatic

For quadratic local lists, consider a tape whose error on a uniform database is at most $\tau<1/2$. Fourier expansion of the sign decoder on the $b$ observed bits and Parseval give a correlated XOR as above with
$$
                   w=b/2+\log_2(1/(1-2\tau)).
$$
Consequently (B) applies with $\mu\ge1-\epsilon/\tau-\zeta_L-\zeta_R$ if the union of the two lists' quadratic support graphs on each genuine edge satisfies the deletion and odd-cycle condition. The coloring and the exceptional set can vary from edge to edge. The condition on this union may be replaced by the condition on **one** of the correlated XORs per good tape. This distinction allows the graph of each list alone to be arbitrarily dense and nonbipartite.

Examples include arbitrary gates after dense bilinear observations between two groups, even if the partition is only available per edge. The high-degree case in Section 1 also includes shared arbitrary Boolean terms cancelled in the chosen parity. A condition only on individual lists being bipartite with unrelated colorings would not, by itself, give the assertion about the joint graph.

## 3. Local ANF counts for arbitrary-degree replies

Here is one checkable condition on actual answer bits. It needs worst-database error $\epsilon$ for every target. Fix the reference query distributions $\pi_L,\pi_R$ used for trimming. For a local name let $m_k$ count the **distinct** degree-$k$ sets occurring in any of its list bits. Write $M_k=\sum_s\mathbb E_{\pi_s}m_k$. Pick a coordinate sampling rate $0<\theta\le1$ and a fixed $\tau\in(0,1/2)$. Use $w$ as above. On the trimmed joint tapes let $B_k$ count the mean number of simple odd cycles of length $k$ in the union of the two degree-two support graphs. Here the mean includes the uniform target and uses the original mass scale. Define
$$
 \begin{aligned}
 E_H&=\sum_{k=3}^N M_k\left(\theta^k+\frac{k}{N}\theta^{k-1}\right),\\
 E_G&=\sum_{\text{odd }3\le k\le2w+1} B_k\theta^{k-1},\\
 \Gamma&=1-\epsilon/\tau-\zeta_L-\zeta_R-E_H-E_G .
 \end{aligned}
$$
If $\Gamma>0$, (5) holds with $t\le b+\lceil2w\rceil+3,\ D=2,\ \delta\ge\theta\Gamma/2$. This does not assume that the measurements are given by sparse circuits. Counts refer to the functions themselves.

To see this, take a random $J$ as before, now of rate $\theta$, and set all other bits to **zero**. Test tapes with $i\in J$. Their mean trimmed mass is at least $\theta(1-\zeta_L-\zeta_R)$, and those with error above $\tau$ on the uniform restricted cube have expected mass at most $\theta\epsilon/\tau$ by worst-database correctness. To bound the loss to surviving degree-$k$ monomials, for each role and $i$ first dominate by $\pi_s$. A given monomial survives the sampling together with $i$ with probability $\theta^k$ if it contains $i$ and $\theta^{k+1}$ otherwise. Averaging over all $i$ costs at most $\theta E_H$ in total. For a mixed odd cycle no common target-independent pair law is assumed. Simply bound survival together with $i$ by $\theta^k$, costing at most $\theta E_G$. Zeroing coordinates does not shorten monomials into new lower-degree terms.

Fix a $J$ retaining mass at least $\theta\Gamma$. Each such tape on this cube now has quadratic lists and a correlated parity with bipartite support by the odd-cycle argument. Apply the probe step with no exceptions, extending the coefficient rows by zero outside $J$. The original target-independent dominating measures suffice.

In particular suppose $M_k\le N^{(1-\alpha)k}$ for $k\ge3$ with fixed $0<\alpha<1$, the joint degree-two support graph is bipartite on every real edge, and $\epsilon,\zeta_s=o(1)$. Taking $\theta=N^{-1+\alpha/2}$ gives $E_H=o(1)$ by a geometric sum and $E_G=0$. Thus polylogarithmic answer lists force each upload to have $\Omega(\log^2N/\log\log N)$ bits. If the same count bound holds also for $k=2$, simply include that level in $E_H$ and discard every surviving quadratic. No assumption on the graphs is then needed.

## 4. A large defect on an exact edge

Use three disjoint groups of $m$ variables disjoint from target $i$ and write $a,b,c$ for their parities. Take
$$
           x_i+a+ab+ac+bc,\qquad a+b,\qquad a+c .
$$
XOR of the first bit with the product of the other two gives $x_i$ for all inputs. In particular this is compatible with a list on each side and nonlinear joint decoding on the edge. It is not a construction of a whole private query graph.

A parity with any nonzero target correlation must use the first bit. Its quadratic graph is complete tripartite of rank two. The image of $A$ consists of group indicators of even parity (select zero or two groups). The linear part after removing $e_i$ is exactly an **odd** selection of group indicators, since the two remaining bits change it only by even selections. Hence every possible $u$ in (C) has weight at least $m$. This holds simultaneously for all the biased choices even though there are only three measurements and the polar rank is two. It defeats the small-defect inference from a local recovery identity. It is also the reason for distinguishing odd-modulus quadratic measurements in [ODD](ODD.md) from arbitrary binary ones.

The exact checks in `binary_check.py` expand the squarefree forms, compute every parity bias and minimize the defect for the small blow-up. They also test the graph criterion and its first excluded odd-cycle length.
