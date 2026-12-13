# Training just a row basis on a random lift

Use the two experiments of [LIFTS](LIFTS.md). This companion argument prices **exact algebraic witnesses on a fraction of the edges**, over a specified finite field $K$ of cardinality $q$. It needs no description bound on the two matrices at the endpoints. The experimental randomness is in the public graph and the query pair. The graph is fixed for all words.

## A finite training code

Attach to each A site $v$ rows of length $N$ over $K$, and to each B site $w$ rows, entirely at will. Put $d=v+w$, $s=Md$, and assume $1\le d\le N/2$. For an edge $(a,b,i)$ success means that $e_i$ belongs to the sum of its two local spans. The rows, linear combinations and choice of good edges may all be selected after the matchings are known.

For every successful edge choose one witnessing coefficient vector supported in the $d$ slots of $a,b$, as a row of length $s$. There exists a **single** $s$ by $N$ matrix $R$ with
$$
                             z_e R=e_i
$$
for all chosen witnesses $z_e$. Take a basis of their left-hand sides from among the successful edges. There are at most $s$ basis edges. Specify just their $(a,i)$ addresses and **their own** $d$ local coefficients. Expose their partners in the random graph. Solve the displayed equations on this basis by any canonical rule. If the equations are inconsistent ignore this description. Otherwise *every* solution satisfies every original successful edge equation, because the original simultaneous solution makes the right-hand sides respect the same dependencies.

Thus a bank doing at least as well is determined by the exposed entries and one of at most
$$
          H=\sum_{j=0}^{s}\binom{NM}j q^{dj}
               \le \left(\frac{\mathrm e N}d\right)^{Md}q^{Md^2}     \tag{1}
$$
training descriptions. One uses the binomial tail bound for $d/N\le 1/2$. There is no factor $\log M$ inside the cost per basis edge. An exact affine combination of arbitrary answer functions on **every database** gives the same criterion by subtracting the zero word and evaluating on the unit words. In particular only a fraction of pairs need this property. It is not a transfer for a weakly correct affine combination of arbitrary functions.

For each description fixed before exposures, let the weights on all possible triples be the membership tests for the **new** spans. Conditional on the exposed images these weights are now fixed even though the initial spans were optimized. The swap argument in [LIFTS §5](LIFTS.md) shows that except with probability $H\exp(-\eta^2 NM/8)$ every fraction $\rho$ of recoverable matching edges gives, at the **same** widths, a fraction at least
$$
                            \rho-2d/N-\eta
$$
of recoverable product pairs. The edgewise membership test determines the decoder, which guesses fairly on the others. In the ordinary lift, choose one copy per base site to retain at least this fraction on the base matching.

## One independent random permutation per label

For a fixed positive $\rho\le1$, with probability $1-2^{-\Omega_\rho(NM\log N)}$ every solution on a $\rho$ fraction in the one-cell experiment satisfies
$$
                      d^2\log_2 q=\Omega_\rho(N\log_2 N).            \tag{2}
$$
Here $q$ is fixed before sampling and can grow. To see the extra logarithm over direct concentration, assume $d\le\rho N/4$. Among the $NM$ entries, drop all colours with more than $M/2$ exposures, and also the individually exposed edges in the other colours. This drops at most $2Md$ entries. Hence there are $t=\lceil\rho NM/2\rceil$ remaining successful edges. At each of the $M^2$ pairs there are at most $d$ possible labels, since distinct coordinate rows are independent. A specified consistent set of $t$ such unexposed triples occurs with probability at most $(2\mathrm e/M)^t$: the fraction for $j$ specified edges in a remaining permutation of size $m\ge M/2$ is $1/(m)_j\le(\mathrm e/m)^j$, using $(m!)^{1/m}\ge m/\mathrm e$. Thus a union bound gives
$$
  H\binom{M^2d}t (2\mathrm e/M)^t
       \le H\left(\frac{4\mathrm e^2d}{\rho N}\right)^t .
$$
For $d^2\log_2 q\le c_\rho N\log_2 N$ the logarithm of the factor after $H$ is at most $-(\rho/4-o(1))NM\log_2 N$, while (1) costs at most $(c_\rho+o(1))NM\log_2 N$ bits. For instance take $c_\rho=\rho/16$ and union bound over the admissible widths.

For binary linear answers on uniform bits, at a pair with $e_i$ outside the span the posterior bit is exactly fair, even under an unrestricted decoder: translate by a vector in the common kernel with coordinate $i$ set. Hence (2) gives **$\Omega_\rho(\sqrt{N\log N})$ actual download bits** on these random queries under that hypothesis. This remains a measurement lower bound for postprocessed sketches or for $d$ binary parity probes along two adaptive decision paths. In the latter case fix the virtual word on which the average fraction of paths with the span property is at least the advantage. On each pair the two paths form an affine fibre on the cube, so the fair-bit argument applies to the entire pair of paths. Fixing the word selects one row list at every local name simultaneously. This does not imply that the paths on a future database are unchanged. For bit inputs at other characteristics we use only the algebraic membership hypothesis, not a fair-bit implication.

If there are nonlinear answers and no exact linear certificates, use [LIFTS](LIFTS.md) when its individual-cell condition holds. This result does not imply that arbitrary PIR, or purposeful choices of the matchings, must pay (2).
