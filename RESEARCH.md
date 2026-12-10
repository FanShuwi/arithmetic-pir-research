# From the quartic to the cubic exponent

Put $n=\lceil\log_2 N\rceil$ and $a=\lceil\log_2(n+2)\rceil$.

The quartic construction combines cyclotomic branches at 2 and 3. They yield integer identities scaled by coprime powers, so an integer Bézout combination recovers the native field element without choosing the characteristic. Its explicit query allocation grows across $\Theta(a)$ layers; the logarithm of the complete block dictionary at one layer is $\Theta(a^3)$.

The cubic construction splits each ordered hidden word into groups and assigns each block a short list of tests on group products. Together with the threshold polynomial, this lowers frequency support by a constant fraction while increasing individual word length by at most a constant factor at each layer. The block width falls to $\Theta(a)$ and the log dictionary size to $\Theta(a^2)$. The word length is distinct from the number of available labels; the latter still expands by the full dictionary at each of $\Theta(a)$ layers. Ordered matrix products give uniform evaluation without explicit expansion into all hidden words.

## What to try next

Can we replace the full dictionary at every label by a smaller, publicly determined set of reachable successors? The relevant cost is the cumulative branching over the recursion, together with all four messages; a smaller table for one layer or a smaller terminal download does not suffice. Any changed allocation and mask distribution must preserve exact privacy for the complete marginal, including cross-layer correlations, and cannot reveal the actual target-dependent path. Keep the construction uniform and the worst-case zero-error statement.

A dictionary required to hit every $r$-element support with an $s$-element block has size at least $\binom ns/\binom rs$. For $s=\Theta(a)$ and $n^{1/3}\le r\le n^{2/3}$ this forces $\Omega(a^2)$ bits in the log of that dictionary. This is an obstruction to universal coverage, not a lower bound on arithmetic PIR or on history-dependent allocations. The separate Ragavan full-rank obstruction in the cubic report only applies to the specified local decoder, query support, and schedule; it does not rule out other lifts. No quadratic-exponent claim is made here.
