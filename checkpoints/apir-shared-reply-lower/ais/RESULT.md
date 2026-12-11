# Fixed AIS line queries: independent audit

The original [AIS paper, §5.2, p.21](https://opencryptology.org/2026/1224.pdf#page=21) takes distinct, nonzero nodes λ_L,λ_R over a finite field with more than two elements. For a triple S and v uniform in F^m it sends e_S+λ_L v and e_S+λ_R v. Each endpoint returns the value and all m partial derivatives of the homogeneous squarefree cubic whose coefficients store the database. Thus the published four widths are m,m,m+1,m+1. The lower bound below keeps the two queries unchanged and allows arbitrary deterministic reply functions and seed-dependent joint decoding, correct on every honest seed. It applies directly in F3. The size-two variant in the AIS footnote has different queries.

For κ=λ_R/λ_L, the exact physical support condition is r=κl+(1-κ)e_S. Take a D-regular simple graph G on [m], with E=mD/2 edges and τ triangles. Left endpoints are (1-κ^{-1})e_a, one per vertex. Right endpoints are (1-κ)(e_b+e_c), one per edge. They recover precisely the triples containing a chosen edge. Indeed every disjoint singleton and pair give the true seed (l-e_S)/λ_L. Conversely equality with a triple indicator forces the labels to be disjoint (over every characteristic a vector supported on fewer than three coordinates cannot equal e_S). Swapping the sites and using the inverse ratio gives the same captured family in the opposite layout; this also covers nonsymmetric alphabets of responses.

On the full layer the exact number of distinct targets captured is

    h = E(m-2) - m binom(D,2) + τ = E(m-D-1)+τ.

This follows by inclusion-exclusion on the selected edges of each triple. A pair correction counts exactly its incident selected edge pairs, and all remaining triple corrections are graph triangles. For any N physical triples, let θ=N/binom(m,3). A random permutation of the diagram catches exactly θh physical targets in expectation. Freeze one permutation realizing at least that many. Each caught coordinate can be read from replies in the two named endpoint sets alone after fixing one public honest witness seed. The distinct caught database symbols can be varied independently, so alphabet counting gives m d_L+E d_R>=θh. Swapping yields E d_L+m d_R>=θh, whence

    d_L+d_R >= 2θh/(E+m).

When m is minimal, θ>(m-3)/m. Choose an even integer D within O(1) of sqrt(m) for large m; a D/2-neighbour cyclic graph in each direction exists. This gives d_L+d_R>=2m-O(sqrt(m)); for equal widths d>=m-O(sqrt(m)). Individually d_R>=θ(m-D-1)-2d_L/D and the reversed bound holds. A very large opposite download need not force each width to be near m. Including the two unchanged uploads, the total lower bound is 4m-O(sqrt(m)). The padding, reversed witnesses, unequal widths and original gradient packet all agree with the checkpoint.

One can close the upper endpoint of the fixed-field bracket from m+1 to m. Euler's identity for the homogeneous cubic gives

    sum_j q_j ∂_jF(q) = 3 F(q).

In characteristic different from three, drop the value F(q) and reconstruct it from the full gradient. In characteristic three, drop the first gradient coordinate with q_j nonzero and reconstruct it by the relation; retain F(q). If q=0, the cubic and its whole gradient vanish. Each endpoint and the client know q as needed. The original decoder is then unchanged. For F3 the computation is uniform and needs only polynomially many gates (q_j^2 is the nonzero flag, q_j is its own inverse when nonzero). These constructions assert an upper bound for each fixed field; they do not supply a single field-oblivious pivot selector and do not give a general-model lower bound.

Run python3 -B check.py and compare with exact.log. The independent F3 replay uses every witness in the two named endpoint tables for three distinct six-vertex graphs, both ordered node choices, and every coordinate permutation for an incomplete physical layer. It independently tests the Euler packet on every one of the 729 actual queries against 20 unit databases. Linearity in the records gives the claimed packet identity for arbitrary databases; the asymptotic claims follow analytically.
