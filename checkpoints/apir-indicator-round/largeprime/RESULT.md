# Growing-prime test on real address orbits

This is a restricted result about designs, with a positive local polynomial. It does not provide an all-field PIR. Set n=ceil(log2 N). Use the padded full database N=2^n for the necessary statement.

## An honest-line obstruction to changing the table characteristic

Use the previous design dictionary, with arbitrary public subsets A for the replies and u for the table names. Let a native p-valued translation design have F(λ,y)=Σ_A λ_A H_A(y), λ_A=∏_{j∈A}λ_j, and δ(λ)_u=λ_u. The inputs λ are Boolean record/target agreement bits; every λ∈{0,1}^n actually occurs. Each H_A is any polynomial representing that server's design weights on the actual p-ary lookup contents. Take as representative the reduced polynomial with degree ≤p−1 in each table variable. Suppose the +translation coefficient is prescribed as a constant λ_[n], for every possible whole table. Then **some monomial** λ_A∏_u y_u^{k_u} with nonzero coefficient has

* A∪(∪_{u:k_u>0}u)=[n], and
* Σ k_u>0 and Σ k_u≡1 modulo p−1.

Proof: at target i choose as the first physical query q=tδ(i). Every such entire address is an honest possible address under a full-support sampler. For each record z its selected table values are tλ_u(z). The difference identity on the line gives F(λ,tδ(λ))−F(λ,0)=tλ_[n] for every t∈F_p, by telescoping. With a ± sampler, if one only assumes correctness on oriented pairs, it suffices that the undirected graph of actually used shifts connects this entire orbit and orientation is sign-correct. This is automatic if the algebraic design is required for all unit translations; full-support marginals alone need not impose it for p>3. Reduce the identity using λ_j²=λ_j and t^p=t. The monomial tλ_[n] on the right has coefficient one. In the reduced, unique table polynomial on F_p×{0,1}^n, the monomials contributing to it are precisely the ones specified. No bound on off-orbit queries was needed if the telescoping identity is separately known for those honest orbits.

If max |A|+max |u|<n, every such term has Σk_u≥p and uses at least ceil((n−max |A|)/max |u|) distinct table inputs (for nonempty dictionaries). Thus a naive change of prime in the earlier uniform macroblock construction while keeping its bound O(n/(log n)²) on the number of entry factors fails for p well above this bound. This holds under arbitrary choices of coefficients in that template. In characteristic zero, if unwrapped additive shifts are required throughout a formal line, the linear coefficient comes only from one factor, so even the existence of a short-lookup polynomial design of this specified form fails. The same conclusion holds when there are more honest consecutive integer evaluations on the line than its ordinary degree, enforcing the linear identity. The integral indicator approach specifically uses a trit table, nonconstant signed gaps, and a target-dependent readout; this lower bound does not rule it out. A large-field arithmetic protocol may also avoid polynomial translation designs entirely.

## A more efficient local polynomial for odd p, and the multientry failure

For a single real trit replaced by a general b∈F_p define
[
 P(Z)=sum_{cin F_p}c(1-(Z-c)^{p-1})(1-(Z^p-c)^{p-1}).
]
This has formal degree ≤p²−1 and P(b)=b. Around each b, every nonconstant monomial has base-p exponent digit sum at least p−1. To see this, first regard the two shifts as independent U,V. For the summand c=b the only nonconstant terms have ordinary total degree at least p−1. For c≠b the two factors have zero constant and a term U^k V^l can occur only for 1≤k,l≤p−1. Its coefficient summed over c≠b is
[
 (-1)^{k+l}sum_{d
e0}(b-d)d^{-(k+l)}.
]
This vanishes unless k+l=0 or 1 modulo p−1, hence never contributes below p−1. Now substitute U=Z,V=Z^p; the two digits k,l do not carry. This gives gap p−1 with only two Frobenius slots, useful when the number of active binary blocks is on the order of p. It is not by itself a growing protocol.

Already for two factors P(Z₁)P(Z₂) and centers b₁=b₂=0, choose digits (k,l)=(p−1,1) on the first and (1,p−1) on the second. Both coefficients are −1, and their product is 1. Their total exponent p²+p has digit sum 2. Thus for p≥5 the naive direct product fails the claimed gap. Disjoint Frobenius digit ranges for all factors avoid that particular carry but increase log_p(degree) linearly with the number of factors; this does not supply the required multivariate lowering.

The script verify.py computes full formal expansions directly via ordinary binomial coefficients for the listed primes and all shifts. It uses no conjectured rank or untested cancellation. Command: python3 -B verify.py.

## Why simply using balanced q-ary Fourier powers does not repair BPP

For M=2^k>D and formal variables z=Σ_{j≤s} ξ^{u_j}, choose bounded balanced coefficients β_j of total D and project to frequency β. The desired Dth power has projected coefficient D!/∏β_j!; this is a unit in characteristic p>D. The power z^e times a character supported on at most d sites has zero projection when e<D−d ceil(D/s), because untouched coordinates require at least their β_j contributions. Algebraically this avoids the Gram determinants for this local test. But unlike the public binary cube, two full-support q-ary modes T,J can differ at all s sites. The test on T−J is therefore not restricted to d sites when J is a high-support undesired mode. Even z^0 multiplied by a full-support target character times the projection character gives a surviving full-support frequency T−β if each T_j and T_j−β_j is nonzero. For example, take M≥4,T=(2,…,2),β=(1,…,1),D=s. This is an explicit failure of the proposed moment-to-support inference, not a bad actual protocol parameter in the archived binary scheme. If one pays ordinary total digit mass instead, the projected error decreases that mass whenever T_j≥β_j throughout; there is no closure proof ensuring the next hidden degree fits all surviving parent masses. No large-prime protocol is claimed from these q-ary moments. For the public binary calculation see BPP §3.5, specifically the Fourier coefficient after (26), and §§4.1–4.5: https://arxiv.org/html/2612.15483v1 .
