# Whole-query privacy collapses globally aligned local multipliers to two phase groups

Let each honest edge $e$ for target $x$ specify the two local queries $q_1(e),q_2(e)$. At each endpoint the support of the query distribution is the same for every target. This follows from the required exact marginal privacy.

Take a collection of banks $h$, each assigned to one endpoint $j(h)$. Suppose the bank's local column multiplier $s_h(q_{j(h)},z)$ is everywhere nonzero. To transfer a formal coefficient identity with public phases $H_h(x,z)$ into a per-seed physical identity, consider the following particular alignment condition: at every honest edge for every target $x$, there are nonzero scalars $\lambda_h(e)$ and a common nowhere-zero column multiplier $g(e,z)$ such that on **every** column
$$
 s_h(q_{j(h)}(e),z)=\lambda_h(e)\,g(e,z)\,H_h(x,z).
$$
The scalars allow separate seed-dependent client normalizations of whole banks. Then all the phases of the same endpoint differ only by row and column scalings.

Indeed fix two banks $h,k$ on the same endpoint, and choose any query $q_*$ in that endpoint's support. For each target $x$ choose an honest edge $e_x$ with that query, as privacy guarantees. Dividing the two identities gives
$$
 \frac{H_h(x,z)}{H_k(x,z)}
  =\frac{\lambda_k(e_x)}{\lambda_h(e_x)}
    \frac{s_h(q_*,z)}{s_k(q_*,z)} .
$$
The first factor depends only on the target row; the second depends only on the physical database column. Consequently in any formal joint identity $\sum_h H_h\circ A_h=I$ one may combine all banks of a given endpoint after invertible diagonal scalings of their $A_h$. The resulting ordinary rank on that side is at most the sum of the original ranks on that side. There are at most two surviving phase groups. If all phases are signs of Boolean columnwise quadratics, multiplying through by one surviving phase and scaling the diagonal reduces it to the signed two-bank problem, with the same quadratic degree. Thus the full-cube polynomial width obstruction for two banks remains even with an unbounded number of banks satisfying the global alignment hypothesis.

This implication uses neither linearity of the query nor independence of any individual mask bits. It assumes a common factor for each individual bank on every physical column before the banks are added. When zeros of the bank coefficients allow only partial alignment, when coefficients themselves vary with the seed, or when the decoder cancels several unaligned terms prior to taking a common factor, the argument need not apply. The criterion is a check on proposed implementations, not an impossibility result for arbitrary other local readouts.
