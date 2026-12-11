# One native field sample covers unbounded extension degrees in every polynomially bounded characteristic

Fix $N\ge2$ and any uniformly computable fixed polynomial cap $P(N)$; in particular take $P=N$ to combine with a large-characteristic branch. Identify each possible characteristic $p\le P$ by native zero testing of public prime constants. Let $n=\lceil\log_2 N\rceil$ and $a\asymp\log_2(n+2)$. All databases here are arbitrary native elements. In *every extension* of each eligible characteristic one common uniformly polynomial-size AIS protocol has four physical message widths

$$
1+\max(2,U),\quad 1+\max(2,U),\quad \max(1,1+2b),\quad \max(1,1+2b).
$$

Here $U,U,1+2b,1+2b$ are the [previous bounded-degree compiler's](../../apir-full-ais-round/frobenius/RESULT.md) widths for cap $R=2N$, including its role tag. Its two upload and two answer width logarithms are $O(a^2)$. The extra upload element above selects a mode in one common answer circuit. The complete single-server privacy is **perfect**, and each database and target has failure probability at most $2^{-N}$ with one native uniform sample. There is no independent security parameter.

## Selecting and unpacking the query

The client draws a single independent $t$ uniformly in $F$. Test whether $t^{p^j}=t$ for any $1\le j<N$, iterating the known $p$th power; call the test a failure if there is such a $j$. Thus success means that the minimal polynomial degree of $t$ over the prime field is at least $N$. Conditional on success, put $\beta=(1,t,\ldots,t^{N-1})$, sample $N$ independent fair bits $r_j$, and send $(t,\sum_jr_j\beta_j)$ to the first site and $(t,\sum_j(r_j\mathbin{\mathrm{xor}}[j=i])\beta_j)$ to the second. Append the same success-mode flag to each and pad to the fixed interface. Conditional on each exact $t$, either entire pair of coordinates at a single site has a target-independent law: flipping the specified bit permutes the uniform mask. This still holds after mixing over $t$.

The powers in $\beta$ are $\mathbb F_p$-linearly independent. To extract a vector $u$ from its packed value $z$, solve the Moore system

$$
\sum_j \beta_j^{p^k} u_j=z^{p^k},\qquad 0\le k<N.
$$

A dependence among the equations would give a nonzero linearized polynomial of degree at most $p^{N-1}$ vanishing on the entire $p^N$ element span, so the system is invertible. Its unique solution is the honest bit vector by Frobenius. Each site sends its one dot product $A=\sum_j u_jX_j$. The client multiplies the second-minus-first difference by $1-2r_i$, whose square is one in every finite field. This gives $X_i$ identically on every successful high-degree sample and every fair tape.

On test failure the client instead sends, on fresh independent fair bits, the two queries from the bounded-degree compiler for $R=2N$ and supplies the same failure-mode flag to each. The fully padded fallback uses a deterministic, bounded implementation on every input, including a dummy answer if its rank cap is exceeded. Both parties discover the same mode from the flag and the mode distribution is target-independent; the fallback queries themselves have perfect complete-query privacy. In a native extension of degree $e\le 2N$ the database's Frobenius span has dimension at most $2N$, so the fallback is correct on every one of its seeds. In the successful mode the extension degree and the field size can be arbitrarily large. Neither client nor server needs a field presentation or a calculation of $e$.

For $e>2N$ the failing samples belong to the union of the elements of degree $j<N$ in the algebraic closure of the prime field. Its cardinality is at most $\sum_{j=1}^{N-1}p^j <p^N/(p-1)$. Over $\mathbb F_{p^e}$ the single-sample probability is at most $p^{N-e}/(p-1)\le2^{-N}$. Thus the probability budget is uniform over fields and adversarial data. The scheme may still succeed on many failed tests through the bounded-degree route. The uniform generator enumerates primes up to $P$, uses $O(N\log P)$ native gates for the test in each active $p$ branch, and polynomially many Frobenius powers, row operations and safe nonzero-pivot divisions for the Moore solve. A fixed prescribed implementation guards all inactive denominators by $y+[y=0]$. Mask packing, unpacking and both compilers are polynomial in $N$ for any fixed polynomial $P$.

The short widths on this domain cover unbounded extension degrees even where the entries generate a field of arbitrarily high degree, or their Frobenius span has arbitrarily large dimension. One cannot count the high-degree dot-mode widths alone, since bounded fields simultaneously need real messages of the fallback widths. The random field coordinate lets the client construct a short, shared dictionary for *query bits*, regardless of the database. The dictionary does not purport to span the native records. This is the reason the previous common-database-dictionary obstruction does not apply.

The accompanying finite check exhausts all target, fair-mask and native-generator seeds in its three concrete fields, solves the Moore equations on the actual transmitted high-mode values, compares the two complete-query marginals (including flag and native generator) and checks the fallback probabilities. On the small parameters the bounded-degree fallback is calibrated with the simpler direct database answer; its general short implementation and its independent tests are in the linked baseline.
