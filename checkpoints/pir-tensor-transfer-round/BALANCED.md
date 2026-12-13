# Paired half-cubes remove the exponent restriction

The target of this test is an actual implementation of the one-bit proposal. **Any finite abelian group** is permitted, of any exponent, including an arbitrarily large prime. No bound on a common span of readout coefficients over the seeds is needed. The decoder may be completely nonlinear for one bit on the left. For a larger left answer the test allows signed or scaled field-valued comparisons and an edge-selected palette. The proof uses both halves of a cube of labels. Testing just one half by positive sums would retain a modulus restriction in [PAIRING](PAIRING.md).

## Statement

There are $M=2^w$ tested independent database bits with labels $x\in\{0,1\}^w$. Other bits, if any, are fixed. The right query is $r$ uniform on a finite abelian group $G$, the left query $p=r+v(x)$. The right returns a total of $b$ bits. In the one-bit version the left sends a single arbitrary bit and decoding is unrestricted. More generally, for a palette of size $P$, suppose correct decoding implies
$$
           a(p,x) X_x + H_{p,c(p,x)}(X) = g_{r,x}(Y_r),               \tag{1}
$$
where $Y_r$ is the right answer, $a(p,x)\ne0$ in a field $K$, $c(p,x)\in[P]$, and $H$ is computed from the local left answer and its address for each palette entry. The palette index and coefficient are determined without looking at the answers. All quantities may be different at different seeds. The functions of the answers need not be linear, and there is no charge for the size of the field in the proof. An arbitrary nonzero scalar in front of $H$ can be divided out. The information measured here is **bits of the actual right answer**. We may include auxiliary independent tapes and fix them by averaging as in PAIRING, including sampling a conditional client tape. Write $\epsilon$ for the mean error over a uniform tested database, target and seed.

Suppose $v$ is a sum, in the actual group, of arbitrary functions of at most $k$ coordinates each. Set $L=k+1$. Assume $k\ge0$. For (1) require $\epsilon\le 2^{-9}16^{-L}$. For one arbitrary left bit take $P=1$ and require $\epsilon\le1/2$ and $\epsilon+b/M+H_2(\epsilon)\le 2^{-9}16^{-L}$ instead. The conversion in PAIRING Section 1 gives (1) in this case. Then
$$
 \boxed{w\ \le\ 32\cdot 4^L
      \left(\log_2(b+1)+20+5L+(L+1)\log_2(8P)\right).}             \tag{2}
$$
As usual per-input error on a larger database suffices on any such test. Uniform translation has zero TV at each complete single-server view. With a pair law within TV $\tau$ of this uniform translation law at each label, add $\tau$ to the initial error before using the result. For example, reducing a uniform $(\lceil\log_2|G|\rceil+j)$-bit seed modulo $|G|$ gives this with $\tau\le 2^{-j}$ and TV at each server at most $2\tau$ between targets. Near equality of the two single-server marginals by itself would not imply a near-translation pair law.

## 1. Paired approximants indexed by the *same left address*

All logs below are binary except $\ln$. At step $j$ the free positions form a set $W$ depending on the history. Each label $x$ on the free positions stands for a list of $2^j$ original labels, one for each corner of a cube obtained by flipping $j$ pairwise disjoint sets of frozen bits. The values on the frozen bits and these sets are in the history. Let $C^+(x),C^-(x)$ be the lists of labels from even and odd corners, respectively, counting multiplicities. Put
$$
 v^\pm(x)=\sum_{z\in C^\pm(x)}v(z),\qquad
 T^\pm(p,x)=\sum_{z\in C^\pm(x)} a(p,z) X_z .
$$
Here $v^\pm$ are *both positive sums in the seed group*, and $T^\pm$ are sums in $K$. For the empty history the lists are $(x)$ and empty. Keep one palette index after the initial pruning, and denote the corresponding left function by $H_p$.

Write $\delta_j=2^{-8}16^{j-L},\ \mu_j=4(8P)^{-2^j}$. Maintain a public domain $D\subseteq G\times\{0,1\}^{W}$ for each history, with density **averaged over histories** at least $\mu_j$. For $(p,x)\in D$, we require two approximants
$$
  T^+(p,x)+H_p(X),\qquad T^-(p,x)+H_p(X) .                       \tag{3}
$$
Each has per-entry error at most $\delta_j$ over the database. For the plus sign, one word from a public list of at most $2^{b_j}$ words at each fixed seed $r$ must predict all entries at $(p,x)$ with $p=r+v^+(x)$. For minus, use its own word at $r=p-v^-(x)$ instead. There is a single choice of each whole word for each database, history and seed. The list and domain cannot depend on the database. These are auxiliary counting objects, not messages in the real protocol.

Initially prune entries of error greater than $\delta_0$ over the database. At least half remain, and one color has density at least $1/(2P)$. The plus claim holds with $b_0=b$ by (1). **We do not need an initial minus word** containing $H_p$, whose alphabet might be large.

## 2. Why the two signs can be kept simultaneously

For each fixed history sample two independent uniform labels $x,y$ on $W$. Freeze the differing positions $D_*=\{i:x_i\ne y_i\}$, with anchor values taken from $x$. Retain the equal positions as the new free cube. Conditional on this history update, the common free bits are uniform. For a new free word the plus list is the concatenation of the old plus list at $x$ and minus list at $y$. The minus list is the concatenation for the reversed pair. The domain before pruning consists of $(p,\text{new word})$ with
$$
                            (p,x),(p,y)\in D.                    \tag{4}
$$
Its average density $\rho$ is at least $\mu_j^2$, by conditioning on the history and $p$ and using the second moment of the fiber density. At the first step the plus word at $r$ just uses its old entry at $x$, and the minus word its old entry at $y$. Thus both have $b_1=b$, and (4) already suffices.

At any later step, at fixed $r$, approximate the partial matrix
$$
 F_r(x,y)=T^+(p,x)+T^-(p,y)+H_p(X),\quad p=r+v^+(x)+v^-(y),
$$
on (4). On a row, use the minus word at seed $r+v^+(x)$, and the at most $2^j$ data bits in the plus list at $x$. These suffice despite the possibly varying $a(p,z)$ since $p$ is public for every matrix entry. On a column use the opposite choice at $r+v^-(y)$. Hence the log list size per line is at most $B_j=b_j+2^j$. The mean density, including uniform $r$, remains $\rho$ since $p$ is a translate of $r$. Apply the row sampling argument of PAIRING Section 2 with
$$
             t_j=\left\lceil\frac{8(B_j\ln 2+1)}
                                      {\delta_j\mu_j^2}\right\rceil .
$$
That argument uses only disagreements, so works for any alphabet. The error normalized by the full square, averaged over histories and $r$, is at most $6\delta_j\rho$ with log list size $b_{j+1}=t_jB_j$. Fix the sample at every history and seed. Restricting to the new free word gives a plus prediction. For minus use precisely the same procedure with the transposed pair and **its own** seed $p-v^+(y)-v^-(x)$. The same error bound holds, since the original labels are exchangeable and $p$ uniform. We cannot require both predictions at a common right seed at this stage.

Return to the common left indexing (4). Prune any entry with either error greater than $16\delta_j$. This loses at most $12\rho/16$. The good mass is at least $\rho/4$. Since $\mu_{j+1}=\mu_j^2/4$, both predictions satisfy the induction claim.

With $u_j=\log(b_j+2^j)$, the list size satisfies
$$
 u_{j+1}\le 2u_j+13+4(L-j)+2^{j+1}\log(8P).
$$
Indeed $b_{j+1}+2^{j+1}\le32 B_j^2/(\delta_j\mu_j^2)$, including the cheaper first step. After division by $2^{j+1}$ and summation,
$$
        u_L\le2^L(\log(b+1)+13+4L+L\log(8P)).                  \tag{5}
$$
Keeping the common left address through the pruning step avoids paying for all possible sets of $2^L$ unrelated color witnesses. In particular the initial good color can depend on the tested database distribution but **not** on the actual database.

## 3. Final cancellation and entropy

After $L=k+1$ steps each summand of $v$ misses an entire flip set. Exchanging the two corners on that axis pairs its contributions exactly. Thus $v^+=v^-$ **at each remaining label**, on every history. This is an integer multiplicity pairing, so no assumption on the exponent of $G$ was made. The common value can still vary with the label. Now at a fixed right seed, **both** words of (3) apply to each retained label at its corresponding left address. Subtract them in $K$ to cancel the left function. Conditioning on the same right seed at an earlier stage would not have given (4).

If $w\le 32\cdot4^L(1+L+\log(8P))$ there is nothing to show. Otherwise the number of final free positions is binomial with mean $m=w/2^L$, since each position survives independently with probability $2^{-L}$. The probability it is below $m/2$ is at most $\exp(-m/8)$. The probability some flip set is empty is at most $L2^{-m}$ because a given position joins flip set $i$ with probability $2^{-i}$. Under the numerical assumption their sum is below $\mu_L/2$. There is a history avoiding both failures and a fixed right seed with at least $2^{m/2}\mu_L/2$ retained labels. Their leaf lists are internally distinct because the nonempty flip sets are disjoint. Lists for different labels are disjoint by the free positions.

The two words have total entropy at most $2b_L$. Their predicted differences are sums with nonzero coefficients on disjoint sets of independent bits. Reveal all but one bit in each such sum as side information. The unrevealed bits are still independent unbiased bits, each decoded with error at most $2^{-7}$ using the two words and this side information. Conditional subadditivity and the binary error bound imply
$$
                   2b_L\ge 2^{m/2}\mu_L/4.
$$
With (5) this gives (2). This conditional argument also explains why cancellations on coincident original labels in the same list would have been a problem.

## 4. Consequences and scope

Write $N=2^n,\ a=\log_2 n$. Under per-input effective error $\le N^{-c_0}$ for any fixed $c_0>0$, suppose $v$ is a sum of $S$ arbitrary functions of at most $n^{o(1)}$ positions each with
$$
       \log_2(2S)\le(\gamma+o(1))a^2,\qquad 0\le\gamma<1/8.
$$
Then
$$
      \log_2(b+1)+O(a\log_2(2P))
               \ \ge\ n^{1-2\sqrt{2\gamma}-o(1)}.               \tag{6}
$$
For one arbitrary left bit put $P=1$ and the second term is unnecessary in this asymptotic expression. Choose $w=\lfloor n^{1-\theta}\rfloor$ free positions with $0<\theta<1$ so that all supports meet them in at most $k=\lceil\kappa a\rceil$ bits, where $\theta\kappa>\gamma$. The union bound is as in [KEYS](KEYS.md). Then $w/4^L=n^{1-\theta-2\kappa-o(1)}$. In the arbitrary-bit case split off $b\ge2^{w/2}$ before using the entropy conversion. Approach the optimum $\theta=\sqrt{2\gamma},\ \kappa=\sqrt{\gamma/2}$ from above, taking arbitrarily small positive parameters if $\gamma=0$. The unbounded-width conjunction and the small-depth circuit versions of KEYS work with the same change of the two exponents in their last restriction. For exponent $2^{o(a)}$ the earlier constant $1/4$ from KEYS is better. Here even the number and the sizes of the prime factors are unrestricted.

In particular a claimed total bill $C$ with $S\le C\,2^{o(a^2)}$ and $\log P=n^{o(1)}$ must satisfy $\log_2 C\ge(1/8-o(1))a^2$. This tests the actual bank cost, not just the nominal degree. It does not charge hypothetical expansion terms. The communication comparison is for a single simultaneous pair of messages, with no restriction on server time or storage. Arbitrary permutations with no such translation description, broad target-dependent pricing of many left components, and interaction can all escape the test.
