# Fair bits for an entire ideal sampler, and unbounded multiples of a degree

There are two separate uses of the explicit-query schedule from [BALANCE.md](BALANCE.md). In the first, every ordinary query keeps its original bit spelling or native vector. No Moore packing is needed.

## 1. Removing exact-sampling denominators with one extra record per reply

Let a perfectly private, every-seed correct one-round protocol use a uniform seed from $M$ possibilities with a polynomial-length ordinal and a uniform map from ordinals to the two queries and client state. The algorithm may have independent extra randomness if conditioning on a uniform ordinal still gives the required **unconditioned** complete marginal privacy after averaging that randomness. Only uniformity of the sampler on its domain and correctness on the chosen tapes matter. The two uploads $U_s$ and replies $W_s$ can use arbitrary alphabets encoded in native field elements. Write $n=\lceil\log_2 N\rceil$.

Take $F_0$ a power of two at least $4N^2 M$, $A=M\lfloor F_0/M\rfloor$. Uniformly sample one slot in $[0,F_0)$. On slots below $A$ use its residue modulo $M$. Conditional on success this is exactly uniform. Otherwise mark failure. More generally one can use any recognized valid fraction $A/F_0$ with integer counts of polynomial bit length, private conditional success marginals and $(N^2-1)(F_0-A)\le A$. This includes the capped odd-mask sampler in [PACKED.md](PACKED.md).

Independently sample another fair slot of range a power of two $H\ge 2A$, choosing the least such power for efficiency. Set $c=A\lceil H/(2A)\rceil$ and $u=c(F_0-A)/A$. On failure use the explicit schedule $(i,i),(i,\bot),(\bot,i)$ of sizes $2c-H,H-c,H-c$. On success use the positive schedule of [BALANCE.md](BALANCE.md) with $u$ slots per mismatched tag, interpreting "packed" throughout as **ordinary logical protocol**. Its cost is $(N^2-1)u\le H$. On the remaining slots both queries are ordinary with dummy tags. There is no need to test a degree.

Indeed for each endpoint the count of the explicit tag $i$ is $(F_0-A)c$, and the count of each explicit tag $j\ne i$ is $Au$. These are equal. The explicit dummy count is fixed. For each target and each successful first slot the ordinary part at a given site contains $(N-1)u$ copies of each possible nondummy tag, and a fixed number with dummy tag. The second slot is independent. Conditional privacy on the first-slot success set gives privacy even after attaching the ordinary name and the tag together. On a mixed edge the ordinary role's extra slot returns $X_i$, on a double-explicit edge some visible tag is $i$, and on a double-ordinary edge the old decoder is correct. Empty or inactive inputs of a local circuit can be bypassed safely by protected arithmetic in the full AIS model.

A flag bit, the padded original query and $n+1$ bits for a tag suffice at each site. Every site adds **one** answer coordinate for the tagged record or zero. Thus the four widths are
$$
          U_L+n+2,\quad U_R+n+2,\quad W_L+1,\quad W_R+1 .
$$
For a bit-only sampler, the selection, comparison, arithmetic on ordinals and tag routing use only Boolean logic on bits and can also be arithmetized without division or zero tests. If all old gates are strict polynomials, execute them on a fixed default input where necessary and mask the unused results. The construction need not be a permutation of the original query graph. In particular it does not claim that a nontrivial uniform distribution on an odd number of points is itself dyadic.

Applied to the [earlier slot implementation](../../apir-bpp-revision/SLOTS.md), one may keep every original logical shift multiplier equal to one on ordinary pairs. All hidden histories of **scale guesses** disappear. For its prime-symbol transmission variant, the costs $1+n+S'$ and $2^R\max(1,V)$ per site can be replaced by $1+n+S'+n+2$ and $\max(1,V)+1$, with exact privacy and correctness. The gross factor $2^R$ saved in answer count was already below the upload leading term in that example. No improved worst-field order follows. The same argument applies to the ideal masks of [LOCAL.md](LOCAL.md) and uses an index-independent extra finite tape. This variant has no rejection probability left.

## 2. A uniform protocol on an infinite set of extension degrees

Take the exact logical query from Part 1. Let $Q\ge16n$ be a common bound on its bit spelling length including the new tags, as well as its role. Take any publicly computable $r\ge Q$ polynomially bounded in $N$. Assume only that **$r\mid e$**. No upper bound on $e$ is needed. In (1) of [BALANCE.md](BALANCE.md) take the new answer width, so for the unbalanced protocol the lengths become
$$
                 n+3,\quad n+3,\quad W+2,\quad W+2 .
$$
The result is perfect privacy and every-seed correctness simultaneously on this promise. The extra slot of the outer schedule is separate from that of the inner schedule.

For the outer generation no fair-tape failures remain. Let $M_j$ be as in [BALANCE.md](BALANCE.md). Use a finite set of correction degrees
$$
 \mathcal D=\{\operatorname{lcm}(j,r):1\le j<Q\},\qquad
 s_d=\sum_{\substack{j<Q\\\operatorname{lcm}(j,r)=d}} M_j .
$$
All $d\in\mathcal D$ lie in $[Q,rQ]$. For every permitted $e$,
$$
       \sum_{d\in\mathcal D,\ d\mid e}s_d
        =\sum_{j<Q,\ j\mid e} M_j=B_e.
$$
This uses only the implication $r\mid e$. Also $s_d\le2p^{d/2}$ since all contributing $j$ are proper divisors of $d$. Take $A=F_0=1$ for this outer scheduling, keeping the inner independent tape intact, and $G=\prod_{d\in\mathcal D} M_d$. Use the same count $c$ as in [BALANCE.md](BALANCE.md), and its positive schedule with $u_d=c s_d/M_d$. This fits by the same bound on $M_d$. For a good sample of any other degree use the ordinary paired queries, both extra tags dummy. The complete marginal equality (3) holds with the displayed sum over $\mathcal D$. It suffices to test powers through $rQ$, with no dependence on $e$ in generation or size.

For instance take $r=\lceil2^{n/P}\rceil$ after increasing the finite prefix if necessary. The promised degrees include arbitrarily large multiples, some much greater than any polynomial in $N$. This is compatible with descent since a fixed $h$ not divisible by $r$ cannot have $r\mid h l$ for infinitely many distinct primes $l$.

## 3. Quantitative descent

For fixed $p,h,N$, let the client use $z$ independent native samples and $b$ fair bits. If exact privacy holds on degrees $hl$ for a set of different primes $l$, the proof at the end of [BALANCE.md](BALANCE.md) shows that every discrepancy in the smaller-field query counts is an integer divisible by their product. Its absolute value is at most $2^b p^{hz}$. Thus
$$
                      \sum_l\log_2 l > b+hz\log_2 p
$$
already implies perfect privacy in degree $h$. If every-seed correctness holds on any one of these extensions, correctness descends too. This is a restriction on the randomness used by a protocol exploiting a field promise. It also explains why counting all the locally generated fair bits in the **size**, though not in the communication, matters. It does not say that a large random tape by itself supplies a protocol.
