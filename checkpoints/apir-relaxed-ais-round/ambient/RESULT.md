# What a large native field does to a small-field query graph

## An unconditional lower bound with both relaxations

Specialize the single all-field circuit to the native binary field. Every seed coordinate is now a fair bit, every communicated native symbol occupies one bit, and the original complete query and answer lengths are unchanged. In the symmetric AIS interface denote the upload to each site by $t$ and the download by $\ell$. If the worst correctness error is $\delta_N$ and the pairwise marginal TV is $\eta_N$, Lee's Definition 5 applies with success bias $1/2-\delta_N$ and statistical privacy. For sufficiently large $N$ one can use constant promised parameters (e.g. bias $1/4$, privacy $1/16$, which also absorbs a factor of two if the privacy metric is written as $\ell_1$). Theorems 6 and 8 and Corollary 2 then give, in original native widths,

$$
C=2(t+\ell)\ \ge\ 6\log_2 N-6\log_2\log_2 N-O(1).
$$

Indeed $t=\Omega(N/2^\ell)$ and $t\ge 2\log_2(N/\ell)-O(1)$ with these constant parameters. If $C<6\log_2 N$, each of $t,\ell$ is $O(\log N)$; the preceding inequalities imply $\ell\ge\log_2 N-\log_2\log_2N-O(1)$ and $t\ge 2\log_2N-2\log_2\log_2 N-O(1)$. No linearity or exact seed identity is needed. This charges the symmetric physical widths in the question; padding an arbitrary asymmetric scheme and then treating its padded sum as its original sum would be unjustified. [Lee, Sections 5.3 and 6.3](https://opencryptology.org/2026/1959.pdf#page=11)

## A simultaneous counterexample on a growing collection of base fields

Fix arbitrary uniformly computable polynomial caps $P,D\ge2$. Take any perfectly correct, perfectly private AIS protocol from the previous round, including its full-Walsh universal upper. Wrap it using $m=\lceil\log_2(N+2)\rceil^2$ further independent native random elements $r_1,\ldots,r_m$ on the client. Test $p=\operatorname{char}(F)\le P$ by the prime constants up to $P$. For such a characteristic define

$$
S_p(F)=\{x\in F:\ x^{p^j}=x\ \text{for some }1\le j\le D\}.
$$

The client sends the original queries, with the same extra bit $b$ on both sides. Set $b=1$ when $p\le P$ and all $r_h\in S_p(F)$, and set $b=0$ otherwise. The bit is independent of the target and original query, so the joint distribution of this bit with the full original query on either side remains perfectly private. At $b=0$, give the original answers. At $b=1$, run the same answer functions, but replace every database entry $x$ by $x\,[x\in S_p(F)]$. Run the old decoder on the resulting answers. Only the extra flag is sent. The four new lengths are $u_L+1,u_R+1,d_L,d_R$. Repeated Frobenius powering, bounded membership tests, and compiling all candidate prime branches take polynomial time and size in $N,P,D,m$. Division is not used by the wrapper.

If $F=\mathbb F_{p^f}$ has $p\le P$ and $f\le D$, then $S_p(F)=F$. Every honest query in this field has flag one, and correctness is still exact on every input and seed. If $f>D$, all elements of $S_p(F)$ lie in proper subfields of $F$. The union of those subfields has density at most $1/2$. For $f=2,3$ this follows from the prime degree; for $f\ge4$ the number of elements in the union is at most $\sum_{j\le f/2,\ j\ge1}p^j\le 2p^{\lfloor f/2\rfloor}\le p^f/2$. (For $f=1$ the union is empty.) Hence chance of flag one is at most $2^{-m}$, regardless of the target and database. At $p>P$ the original protocol always runs. The whole scheme has perfect statistical privacy and error $\delta_N\le 2^{-m}$ uniformly over all finite fields. No independent security parameter or upload of the $m$ coins is needed.

Now choose **any** of the fields with $p\le P$ and $f\le D$ as the base from which to take honest names, keep those names, and genericize the database in the algebraic closure of that characteristic. There is a nonempty open set where every coordinate avoids all the finitely many roots of $\prod_{j=1}^{D}(T^{p^j}-T)$. All retained queries have flag one. At generic data the sanitizer therefore produces the identically zero database at both sites, for every name and every edge. Every local database Jacobian at the generic branch is zero. Thus the set of good generic unit-row edges has total mass **zero simultaneously on all these base fields**. Taking $P=D=N^c$ precludes this recovery on every fixed prime, all prime fields of polynomial order within the chosen cap, and all extensions up to the chosen polynomial degree there. This refutes the transfer inference even if one may choose a modest growing native base in place of $\mathbb F_2$, and even for a wrapper whose widths closely match the useful original upper bound. It does not imply the absence of a linear scheme on the abstract query graph, or contradict a possible stronger lower bound by a different proof.

Run the adjacent check.py. Its finite calibration uses a two-bit-mask/two-record characteristic-two dot product as the inner PIR. It checks every database, target and mask, groups the independent native coins by their exactly enumerated flag multiplicities, compares complete query marginals, and checks exact union-of-subfields sizes separately for 8,192 triples. The growing counterexample and width accounts are proved above.
