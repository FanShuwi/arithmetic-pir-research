# Approximate cyclic recovery as a normal form, with no bound on individual moduli

## 1. Which problem is equivalent at the scale under study?

The scale is $\log_2 C=o((\log_2\log_2 N)^2)$ for **all** sufficiently large bit database lengths. Use simultaneous two-server information-theoretic PIR with unbounded local computation, ordinary bit messages and no advice about the database. There is an equivalence at this scale:

1. One reply can be arbitrary. At the other server the database can be measured by an **adaptive tree of additive sketches in arbitrary finite abelian groups**, then processed arbitrarily. The total *available* group information on each path, $h=\max\sum\lceil\log_2|G|\rceil$, is of the stated small scale as is the actual communication. The groups and sketch coordinates may change with the query and with all previous test outcomes. Lists of conditional real sign tests as in [THRESHOLDS](THRESHOLDS.md), with total degree $D\le N^{1/2-\alpha}$ on any leaf for fixed $\alpha>0$, are also allowed after the sketch. The output can be much shorter than $h$. Worst-index, worst-database error $\epsilon$ and the two full-view TV leakages $\zeta_A,\zeta_B$ may be nonzero, with $g=1-2\epsilon-\zeta_A-\zeta_B$ bounded below by a positive constant.
2. Both servers each send **one integer linear combination of the bits modulo the same power of two**, as a fixed-length bit string. The client, given the two requests, uses one integer multiplier per server and a test of distance from zero modulo one. There is a constant gap. The two requests are uniform and paired by a permutation after padding their name slots. Privacy is perfect and recovery is exact on every fair seed.

Only the forward implication requires a proof. The transformation can shrink $N$ by a polynomial power, with polynomial changes in the bit costs. It proves neither that the desired scale is achievable nor that a general nonlinear reply admits a short additive sketch. It removes a particular issue with **very large primes, powers and mixtures** in the bit model. It does not need a polynomial-time translation. A one-scalar phase equation **before** rounding would be far more restrictive than 2.

A group node takes a sum of one public group element for each database bit that is 1, with an optional shift. All subsequent instructions, including which node to use, depend on this value and earlier ones. Trivial groups cost nothing and can be contracted. Each fixed query and fixed tape specifies a finite tree. On writing all formulae, extend branch choices on unreachable outcomes by any terminal action without increasing the path bound. At B after the tree, only the list of signs and the path enter postprocessing. Fixed user and server tapes are independent of the database and the server tapes are independent of the user. The servers may share randomness. There is no requirement that they choose the same depth or same alphabet. The original four lengths in bits are $u_A,u_B,v_A,v_B$.

## 2. Why a large-enough target frequency exists

Let $x$ be uniform on $m$ bits. Consider one adaptive tree of group tests as above with path budget $H$, observing the whole leaf $C$. Fix a target $i$. Along a leaf collect the tests in their direct product group $G_C$. This identifies a single fibre of a group sum with columns $g_{Cj}$ and right side $b_C$. For a character $\chi$ write
$$
 \chi(g_{Cj})=\exp(2\pi\mathrm i\theta_j),\qquad
       \theta_j\in\mathbb T=\mathbb R/\mathbb Z,\quad
       \|t\|=\operatorname{dist}(t,\mathbb Z).
$$
For $0<g\le1$ put
$$
   R=H+\lceil\log_2(64/g)\rceil,\qquad \gamma=g/64 .
$$
Call a leaf good if some character on its path satisfies
$$
           \|\theta_i\|\ge\gamma,\qquad
                \sum_{j\ne i}\|\theta_j\|^2\le R .                 \tag{1}
$$
Then
$$
 \Pr[C\text{ good}]
 \ \ge\
   \mathbb E_C\left|\mathbb E[(-1)^{x_i}\mid C]\right|-g/8 .       \tag{2}
$$

The usual choice of a single nonzero Fourier coefficient can give target separation as small as $2^{-H}$. That would be useless here. The proof controls a whole translated sequence.

Replace $x_i$ by an **integer** $t$, keeping the other bits independent and fair. Run the virtual tree literally, taking integer multiples in its groups. If $P_C(t)$ is the leaf probability, then $\sum_C P_C(t)=1$ at every integer $t$. The virtual outcome for $t\notin\{0,1\}$ is not an online request or a correctness requirement. Character orthogonality gives
$$
 P_C(t)=\frac1{|G_C|}\sum_{\chi\in\widehat G_C}
   \overline{\chi(b_C)}\,e^{2\pi\mathrm i\theta_i t}
             \prod_{j\ne i}\frac{1+e^{2\pi\mathrm i\theta_j}}2 .
$$
The factor in the product has magnitude $|\cos(\pi\theta_j)|\le\exp(-2\|\theta_j\|^2)$, for instance by the concavity bound $\sin(\pi s)\ge2s$ on $[0,1/2]$ and $1-z\le e^{-z}$. Remove all terms violating the second inequality of (1), with uniform error per leaf at most $\exp(-2R)$. The tree has at most $2^H$ leaves by induction on the branching, including any added terminal branches. In particular any signed sum over bad leaves incurs error at most $2^H\exp(-2R)\le g/64$.

On each bad leaf put sign $\operatorname{sgn}(P_C(0)-P_C(1))$. Their signed sum has magnitude at most one at **every integer argument**, by the tree property. After truncation it is a trigonometric polynomial $T$ of frequencies in $(-\gamma,\gamma)$, taking the centred representatives and extending continuously in $t$. All frequencies have a common finite denominator, without any bound on its size. By [Bernstein's trigonometric inequality, Theorem 2 here](https://jordanbell.info/LaTeX/mathematics/bernstein-nikolsky/bernstein-nikolsky.pdf), rescaled by this denominator,
$$
 \|T'\|_\infty\le2\pi\gamma\|T\|_\infty,\qquad
 \|T\|_\infty\le1+g/64+\tfrac12\|T'\|_\infty .
$$
The latter uses the nearest integer. Hence
$$
 \tfrac12\sum_{C\text{ bad}}|P_C(0)-P_C(1)|
 \le\frac{\pi\gamma(1+g/64)}{1-\pi\gamma}+g/64<g/8 .
$$
The left side is exactly the contribution of bad leaves to the mean posterior absolute bias. A good leaf contributes at most its probability, proving (2).

No division by a small posterior density is used. A collection of disjoint fibres **on the binary cube alone** need not be disjoint under virtual integer shifts. For instance each of the $2^{p-1}$ singleton cells of $p-1$ bits can be defined by Hamming distance zero to that singleton modulo $p$. At $x_i=2$ one can satisfy several of these equations at once. This is why the adaptive **tree**, or another certificate of a bounded sum for every integer, is part of the hypothesis.

## 3. Extracting both sides on the same requests

We include details because applying (2) to a path chosen separately on each edge need not give a legitimate reply.

Use [THRESHOLDS §2](THRESHOLDS.md) with
$$
     q=\max(1,\lceil(64D/g)^2\rceil),\qquad m=\lfloor N/q\rfloor .
$$
We need $m\ge1$. The switch proof there applies to an arbitrary group at each adaptive node. Conditional on the path and each block's individual contributions to that path, the product of the allowable block sets is still the exact leaf with those contributions fixed. Fix a block, outside bits and server tapes. If $D=0$ take the whole database. In either case there are subprobabilities on the original seed edges for these $m$ target positions, with marginals dominated by common $\pi_A,\pi_B$, of average signed success score at least $3g/4$. Here correct and incorrect cost $+1,-1$ and the score averages a uniform input on the block. Only the B path is now used at B, including the conditional most likely reply for discarded sign information. The marginal domination comes from trimming the original seeds, **not** from conditioning privacy on a measurement. Outside bits in a measurement are absorbed into its shift.

Put $L=\max(1,\lceil128\ln(2)v_A/g^2\rceil)$ and $H=L(h+1)$. Normalize the preceding subprobability experiment with uniform target to a probability law and draw an A name $a$ from it. Given $a$, take $L$ independent tests from the conditional law, each specifying a target, a B request and the original decoding data. These are independent of **one shared** uniform virtual binary database $x$ on the block. Let $M$ be the arbitrary A answer at $a$ on this database. Let the history after a test include the test itself, its B path and the requested bit of $x$. At step $t$ expose the new test and its B path, but not the new requested bit. By the chain rule, the sum over $t$ of the conditional mutual informations between $M$ and the next bit at this point is at most $v_A$.

For $t$ uniform among the $L$ steps, the absolute change in the conditional mean of the target sign on learning $M$ is on average at most $\sqrt{2\ln(2)v_A/L}\le g/8$ by Pinsker. Using $M$ permits the modified original decoder, of mean score at least $3g/4$. Without $M$, the mean posterior absolute bias is therefore at least $5g/8$. For each choice of $a,t$ and the test names up to $t$, **before drawing their outcomes**, the relevant observations are an adaptive tree. It consists of previous B paths and their bit tests (group of order two), then the current B path. Its path budget is at most $H$. The test choices do not reweight the virtual input. Applying (2) and averaging gives probability at least $g/2$ of a good path.

Sample the shared $x$ once. At each A name preselect the stopping time and the preceding tests from its conditional law. The A dictionary stores the group measurements of those **preceding** paths, including their target-bit probes. The B dictionary on each name stores its path at the same $x$. Neither dictionary depends on the current partner. Only the measurement **coefficients** thus chosen are used on a future physical database, not instructions to follow the future path or test an unknown outcome. On a fresh normalized test edge the distribution seen in these tables equals that just analysed. Rescale by the retained mass, at least $3g/4$. Some public realization of the tables therefore retains average mass at least $3g^2/8$ with (1). The available log group orders per entry are bounded by
$$
                         H_A=(L-1)(h+1),\qquad H_B=h .
$$
In particular both groups on an edge are fixed locally. The **character** chosen on their product can depend on the full edge. Its two restrictions define additive phases on the two local measurements. The affine constants do not enter (1).

## 4. From energy to a simultaneous statement on every input

The target separation in (1) permits an elementary random restriction. For $m\ge2$ take a uniform subset of size
$$
 K=1+\left\lfloor\frac{\gamma}{64}\sqrt{(m-1)/R}\right\rfloor .
$$
Given that $i$ is retained, the expected sum of the circular distances of all retained off-target coefficients is bounded by
$$
        \frac{K-1}{m-1}\sqrt{(m-1)R}\le\gamma/64 .
$$
Thus for at least three quarters of these choices it is at most $\gamma/16$. Fix the subset so that the average over retained targets of the original certified mass with this property is at least $9g^2/32$. Delete any targets below $\delta=g^2/8$. At least $\delta K$ remain since the mass at each target is at most one. Pad all other positions by zero. The resulting $N'$ target positions are independent database bits. The observations at both ends are sums on the new bits. For a certified pair and any binary input $X$ on these positions, the sum of the two chosen character phases is within $\gamma/16$ of $X_i\theta_i$.

Apply [MATCHING (1)](MATCHING.md) on these $N'$ targets with the displayed $\delta$. Every new physical name is a list of ordinary measurement tables, containing at most
$$
     25B\ \text{at A and }B\ \text{at B},\qquad
     B=2^{\lceil\log_2(2^{15}\ln(4N')/\delta)\rceil}.
$$
Each physical seed has a known certified pair. Use zero multipliers on all other entries. This supplies the perfect matching of query slots **before** implementing the single integer replies. No independent coin is needed to discover success. All quantities can use rational lower bounds on $g$ in the construction.

## 5. One power of two and one scalar per role

Let $J=\max(1,25BH_A,BH_B)$, so the product group at either endpoint has order at most $2^J$. Write that product as cyclic factors of orders $m_l\ge2$, at most $J$ of them, by the structure theorem for finite abelian groups. Write $d_{lj}$ for the entry of bit $j$ in factor $l$, represented in $[0,m_l)$; a chosen character uses integer coefficients $0\le c_l<m_l$. Thus the local phase for a bit is $\sum_l c_l d_{lj}/m_l$ modulo one. Put
$$
 \begin{aligned}
 T&=\left\lceil\log_2(256 J N'/\gamma)\right\rceil,\qquad
 b_l=\lceil\log_2 m_l\rceil+T,\qquad s_l=\sum_{k<l}b_k,\\
 W&=J(2+T),\qquad
 z_j=\sum_l 2^{W-s_l-b_l}\left\lfloor 2^{b_l}d_{lj}/m_l\right\rfloor ,
 \qquad c=\sum_l c_l2^{s_l}.
 \end{aligned}
$$
Here $\sum b_l\le W$ since the sum of the log orders is at most $J$. The server returns only
$$
                   Y=\sum_j z_jX_j\bmod 2^W .
$$
The column coefficients $z_j$ do **not** depend on the character. In $cz_j/2^W$ the terms using multiplier $c_k$ with $k>l$ are integers. Terms with $k=l$ have error at most $2^{-T}$ each. For $k<l$ the entire earlier multiplier part is at most $2^{1-T}2^{s_l}$ by a geometric sum. Its contribution from term $l$ is at most $2^{1-T}$. Thus the total circular error is at most $3J2^{-T}$ per bit on one side, at most $6JN'2^{-T}<\gamma/32$ for both sides and all bits. This applies to coefficients too, so a perturbation of an unused entry cannot depend on the unknown target bit.

Put $a_s$ equal to the edge's corresponding $c$ for each role. The user computes
$$
             \left\|\frac{a_AY_A+a_BY_B}{2^W}\right\|
$$
and answers 1 exactly when it is greater than $\gamma/2$. For a zero target bit the distance is less than $3\gamma/32$, for a one bit it exceeds $29\gamma/32$. These bounds hold for **all** inputs and matched pairs.

The four lengths in bits are at most
$$
                   (u_A,\ u_B,\ W,\ W) .                         \tag{3}
$$
The two outgoing names can be padded to equal length so that one is a permutation of the other on fair slots. If padded, charge $(u,u,W,W)$ with $u=\max(u_A,u_B)$, extending the permutations to extra uniform labels if needed. Alternatively keep the widths from MATCHING and sample its larger slot size. Each view includes its whole local packet name and the one deterministic answer, hence has TV zero between any two targets for a fixed database. Construction can enumerate the public tables, virtual databases, good characters and matchings. The physical answer table requires at most $2^{u_s}N'W$ bits per side without padding, and a public matching and two multipliers for each target and slot suffice for decoding. The server may perform $N'$ modular additions of $W$-bit numbers. The client does two modular multiplications, a sum and a comparison after lookups. Public design and storage may be enormous and no hidden client data or computational privacy is used.

If $h$ and all original costs are $2^{o((\log\log N)^2)}$, so are $H,R,W$. Under the gap in §1 we have $m=\Omega_g(N^{2\alpha})$ and $N'\ge N^{\alpha-o(1)}$ (one can take $\alpha\le1/2$). To implement every new size, start on a sufficiently large fixed polynomial power of it, retain that many independent coordinates and pad the others with zero. The change in $\log\log N$ is bounded. This proves the equivalence.

## 6. A test that rules out a shortcut

The raw integer sketch on one side can use arbitrarily large prime powers here. If all active nonzero frequencies were separated from zero by $\rho$, then (1) would imply support at most $1+R/\rho^2$ and yield exact sparse isolation as in [THRESHOLDS](THRESHOLDS.md). For the new model $\rho$ can be exponentially small in the sketch bit length. The torus argument keeps a large target without demanding large interfering coordinates.

Here is a stronger reason to distinguish rounding from exact recovery of a phase. Start with any scheme of form 2 on $N'\ge3$ and append $t$ low bits to both integer column rows, replacing $z_{Aj},z_{Bj}$ by
$$
           2^t z_{Aj}+r_j,\qquad 2^t z_{Bj}+s_j .
$$
Use the three pairs $(r_j,s_j)=(1,0),(0,1),(1,1)$ cyclically. With $2^t>128 N'/\gamma$ the additional joint phase error is less than $\gamma/64$ for every input (each original multiplier is less than $2^W$). The old rounding rule still works, including on every seed. But the $\mathbb F_2$ span of the two raw rows now has minimum nonzero weight at least $2\lfloor N'/3\rfloor$. Even allow arbitrary **2-adic** multipliers and take a nonzero sum of the two rows. Its first nonvanishing digit is one of these same three dense patterns, by dividing by the smaller multiplier valuation and using independence of the residues. In particular one cannot get $e_i$ by taking a 2-adic initial form of the reweighted **two actual rows**. More generally, the wrapped integer combination cannot equal an exact single target half phase for all databases. This includes large families obtained from existing short binary-linear protocols. In the latter case the construction in §5 can just be applied to their original parity answers, with target separation $1/2$ and no initial off-target error. The example says nothing adverse about **changing** the replies or reading high bits.

The [exact scalar theorem](../pir-galactic-boolean-round/CIRCLE.md) and [the non-Archimedean bound](../pir-galactic-boolean-round/VALUED.md) thus have genuinely different premises. The normal form offers a target for an upper bound or lower bound, not an order improvement in itself.
