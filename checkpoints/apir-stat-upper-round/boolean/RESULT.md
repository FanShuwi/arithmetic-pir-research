# Testing a statistical compression of the Boolean table queries

This test concerns a proposed modification of [the ternary construction, §4](../../apir-char3-round/codes/TERNARY.md) on Boolean records. It changes how the client describes the two endpoints. A server expands its shorter query into one table, or a small menu of tables. The client can select **different slots at the two servers after seeing the entire edge**. Biased mask distributions, unequal endpoint laws, omission of some shifts, and adaptive choices of shift magnitude are allowed. No new communication order results from this modification when a large antichain is retained and its target cells are still changed with constant probability.

## What one would transmit

Take $N=2^n$ and a fixed family of position sets. Each table address $Y$ consists of arrays $Y[A,c]$ indexed by $c\in\{0,1\}^A$. Suppose one exact design uses $B$ reply bits per endpoint (including any bit simulation). Each $u_s$-bit physical query specifies at most $M$ candidate addresses locally, with default entries added if needed. Send a reply for each candidate and let the client choose any pair. The physical lengths would be
$$
 (u_L,u_R,MB,MB).
$$
The client can choose its slots using any information. For the unmodified difference identity it suffices that the chosen pair be related by the required translation on a proportion $1-\epsilon_{\rm tab}$ of trials per target. The resulting worst-case error is at most $\epsilon_{\rm tab}$. A protocol using other identities on other trials might do better. The following test limits compression of these translated trials. It does not derive their mass from the protocol's error rate.

Let $\delta_s$ bound pairwise TV on the **whole physical query** to site $s$. Take any antichain $\mathcal A$ of sets actually included and put $r=|\mathcal A|$. For a uniform target $i$ and a uniform independent $A\in\mathcal A$, consider the event that some pair of candidate addresses meets both conditions below.

* their entries at $(A,i|_A)$ differ, and
* for every $B'\in\mathcal A$ they agree on all cells except possibly $(B',i|_{B'})$.

Write $\rho$ for its probability. Full valid translation on a $1-\epsilon_{\rm tab}$ fraction implies $\rho\ge 1-\epsilon_{\rm tab}$. This event even allows a different choice of candidate pair for each $A$, arbitrary changes on target cells, arbitrary behaviour outside the antichain, and any cell alphabet. The necessary bit budget is
$$
 \frac{u_L+u_R}{2}+1+\log_2 M
 \ \ge\ \frac rM\,(\rho-\delta_L-\delta_R). \tag{1}
$$

## Why bias and menu selection do not save the exponent here

For each background $b\in\{0,1\}^n$ project an address to the $r$ cells $(A,\overline{b|_A})$. Test the physical edge for target $i_A=b\oplus\mathbf 1_A$. The cell indexed by $A$ is a target cell. For $B'\ne A$ the antichain ensures $B'\setminus A\ne\varnothing$, so its selected cell is not a target cell. Every pair witnessing the event projects to two words agreeing off coordinate $A$ and differing there. Write $\rho_{b,A}$ for its probability. Averaging over $b,A$ yields $\rho$.

At fixed $b$, choose a uniform target, a uniform side, the honest query on that side, and an independent uniform slot among the $M$ addresses. Let $Z$ be the resulting projected word. For each $A$ fix a maximum-success predictor of $Z_A$ from $Z_{-A}$ in this distribution. For an honest edge at $i_A$ with a witnessing pair, at least one endpoint has **some** candidate on which this predictor errs. Existence of such an error among a site's candidates is a local query event. Sum the two event probabilities and transfer them from target $i_A$ to the target average, losing at most $\delta_L+\delta_R$. This uses convexity of TV and does not condition on which slot was selected. A uniform side and slot now have error at least $(\rho_{b,A}-\delta_L-\delta_R)/(2M)$.

For any variable with largest atom $p_*$ its bit entropy is at least $2(1-p_*)$. For $p_*\ge 1/2$ use binary entropy and the chord from $1/2$ to 1. Below $1/2$ use $-\log_2 p_*\ge2(1-p_*)$. Apply conditionally to each predictor. The chain rule then gives
$$
 1+\log_2 M+(u_L+u_R)/2 \ge H(Z)
 \ge\sum_A H(Z_A\mid Z_{-A})
 \ge \sum_A(\rho_{b,A}-\delta_L-\delta_R)/M .
$$
The first inequality uses the local deterministic expansion of a physical query. Averaging over $b$ proves (1).

For a literal menu containing all $k$-sets with $k=\lfloor c\log_2 n\rfloor$ for fixed $c>0$, $\log_2 r=c(\log_2 n)^2-O_c(\log n\log\log n)$. If $\epsilon_{\rm tab},\delta_L,\delta_R\le N^{-\kappa}$ for any fixed $\kappa>0$, (1) has factor $1-o(1)$ on $r/M$. Even paying only one bit per candidate, the total $C$ would satisfy $C(C+1+\log_2 C)\ge (1-o(1))r$, so $\log C=\Omega((\log n)^2)$ within this proposed implementation. The same test applies if a physical query of this size in a binary field is counted in native elements. An argument about compressed messages on large fields alone cannot remove this case.

This test makes **no claim** that every optimized design contains that entire family of sets. Count the actual antichain before applying it. It also does not cover implicit linear combinations of a huge number of candidates computed from few transmitted replies, a sampled collection with a vanishing fraction of target cells changed, or a replacement translation that changes many non-target cells. No general APIR lower bound is implied.

## Exact checks

Run the adjacent check.py with Python 3.10 or later. It constructs actual two-bit tables on the binary cube using all degree-at-most-two monomial coordinates. The slot menu lists possible values for one omitted monomial coordinate. The right slot depends on the target, so its law alone need not be private. A biased distribution for a different transmitted mask bit exercises nonzero TV. The checks verify all honest translations and background projections. The last step uses exact rational counts of maximum-prediction errors underlying (1). This is a check of endpoint compression and carries no new decoding claim.
