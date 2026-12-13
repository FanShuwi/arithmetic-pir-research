# How many coefficient probes does the common-slope proof need?

This is a limit on a *method* in [FOLD](../pir-galactic-boolean-round/FOLD.md), separate from the [new actual-reply bounds](FOLD-TEST.md). Use $q=2^m$, $M=q-1$, $b$ masks, $v\in K^b$ and any function $P$ on $K^b$. Use the unique polynomial of degree $<q$ in each variable for functions on finite grids. For any $1\le e\le M$ consider extracting
$$
                  [\gamma^e]P(v\gamma)                           \tag{1}
$$
by looking at coefficients
$$
          [\beta^\alpha\gamma^t]P(\beta+v\gamma),
                      \qquad \alpha\ne0,\quad 0\le t\le M.        \tag{2}
$$
An index $\alpha$ may get every $t$ for free. This extraction would let one control an aligned term without contamination by a target function independent of $\beta$. It must work for **all** $P$. Coefficients in a final linear combination may depend on $v$. A lower bound on (2) need not bound the dimension of a product span in the variable $u$, or the cost of sending the actual right message.

## Exponential necessity even with adaptive coefficient choices

Set $v=\mathbf 1$ and let $r$ be a power of two, $2r-1\le b$. Choose $1\le e'\le M$ with $re'\equiv e\bmod M$. For each $(2r-1)$-subset $S$ of the channels use the function
$$
             P_S(V)=\sigma_r(V_j:j\in S)^{e'} .
$$
By the elementary symmetric parity in [Ragavan, Lemma 6.29](https://hexagonmath.org/pdf/2612.01006v2#page=63), or directly by the binomial computation in [§4](FOLD-TEST.md),
$$
       P_S(\beta+\mathbf1\gamma)
                    =\big(\sigma_r(\beta_j:j\in S)+\gamma^r\big)^{e'}.
$$
Therefore (1) is 1. Every nonconstant $\beta$ monomial uses at least $r$ distinct channels, all in $S$. Reducing a positive exponent modulo $M$ with representatives in $1,\ldots,M$ cannot remove a channel. Thus every tested index can detect nonzero data for at most $\binom{b-r}{r-1}$ choices of $S$. The probes along the zero-input execution of any exact algorithm using only (2) must distinguish all these tests from zero. This requires at least
$$
                \frac{\binom b r}{\binom{2r-1}r}
$$
different indices. For $b\ge4$, take $r$ the largest power of two at most $b/4$ to get at least $2^r$ indices for **each** $e>0$, even if the algorithm chooses a favorable exponent. The test says nothing about an algorithm that is told a description of $P$ instead of probing it. For $v=\mathbf1$ the actual common slope makes the query easy to lower bound by a separate argument. It is chosen here to make the cost of probing the *raw* coefficients explicit. The same count holds for any $v$ with no zero coordinates by rescaling the channels.

## A matching exponential order for a particular exponent

Suppose $1\le b\le M$. Put $e=b$. For each $1\le d\le b$ sum over all $\alpha$ of weight $|\alpha|=d$ the coefficients (2) with $t=b-d$, multiplied by $v^\alpha$. When $d=b$ **also** include $t=M$ with the same multipliers. The total equals (1). In particular at most $\binom{2b}b-1$ distinct indices suffice, without rounding $b$ up to a power of two.

To verify, use one monomial $V^J$, with $0\le J_i\le M$. The proposed sum receives contributions only if $|J|=b+kM$ with $0\le k\le b-1$. Here $|J|=0$ cannot contribute. For such a $J$, at $d=b$ the remaining degree is either exactly zero or a **positive** multiple of $M$ and both cases have to be accepted. For each $d$ the contribution is $v^J\binom{|J|}d$, by the binomial theorem. Modulo the least power of two strictly larger than $b$, $|J|$ has residue $b-k$ in $1,\ldots,b$. Thus $\sum_{d=1}^b\binom{|J|}d$ is odd, by the binary submask rule. This proves the extraction, including $b=M$.

For the fixed $K$-space $W$ hypothesis of FOLD, (2) evaluated as a function of $u$ lies in $W$. The aligned coefficient of the target is in $W$ plus the sum of the $v^\alpha W$. On target powers $(u+\gamma)^l$ with $l$ containing all the bits of $b$, the coefficients at $e=b$ are the independent powers $u^{l-b}$. Consequently
$$
               \frac{q}{2^{\operatorname{wt}(b)}}
                    \le\dim W\,\binom{2b}b .
$$
This only charges the specified common-space representation. It is a minor variant of the earlier cap, useful for identifying the scale of the coefficient-extraction argument. It neither rules out query-specific coding nor improves the total communication of the existing protocol.
