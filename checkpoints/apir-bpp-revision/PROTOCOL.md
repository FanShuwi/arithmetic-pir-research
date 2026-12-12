# An exact native branch for every characteristic above a logarithmic cutoff

This uses the [periodic correlation lemma](PERIODIC.md), the BPP flat extension and truncated evaluator, Wang's binary cuts, and a shrinking public partition in the spirit of the [earlier characteristic-specific compiler](../apir-asymmetric-round/COMPILER.md). Set
$$
n=\lceil\log_2 N\rceil,\qquad a=\lceil\log_2(n+2)\rceil,\qquad
b_0=2^{\lceil\log_2 a^2\rceil},\quad m_0=\lceil n/b_0\rceil,\quad L=6m_0 .
$$

**Theorem.** One polynomial-time uniform polynomial-size arithmetic protocol works unchanged over all finite extensions of all primes $p>L$, with two replicated servers, one round, perfect complete-query privacy per server and zero error on every fair-bit tape. Both uploads and both downloads have native lengths $2^{O(a^2)}$. Its replies are database-linear. The protocol uses only rational constants with denominators supported on primes at most $L$. In a full AIS dispatcher use guarded divisions. No native element is converted to digits.

## 1. Public frequencies and hidden labels

Pad the database by zero to a function $f$ on $n$ bits. Let $\alpha$ be a uniform bit vector, $u=i\oplus\alpha$. Let $\chi_W$ be the parity sign of subset $W$. Write $\hat f(T)=2^{-n}\sum_z f(z)\chi_T(z)$. Initially partition the $n$ positions into $m_0$ successive blocks of size at most $b_0$, using cuts of a padded grid and ignoring empty blocks. For every nonempty subset $W$ of a block use the hidden bit $X_W=\operatorname{parity}(\alpha_W)$. These are derived labels, not extra random inputs. For a frequency $T$, use the coefficient
$$
C_T(X)=\hat f(T)\prod_{W\in\mathcal W(T)}(1-2X_W)
$$
where $\mathcal W(T)$ is the set of its nonempty block intersections. Then $f(i)=\sum_T\chi_T(u)C_T(X)$. At any subsequent partition the **physical frequency** remains a subset of $[n]$. Its size for progress is $t=|\mathcal W(T)|$. The signs on these $t$ nonempty subsets involve disjoint variables. The initial hidden degree is at most $m_0$.

At a pass let $\mathcal W$ list all nonempty subsets of individual current blocks. Write $h_j$ for the number of existing bit labels, $P_j=h_j|\mathcal W|$. For each $(W,\gamma)\in\mathcal W\times[h_j]$ sample a fresh uniform $w=a^4$ bit word $\beta_{W,\gamma}$. With $M_0=2^w$, send
$$
 y_{W,\gamma}=\beta_{W,\gamma}+\chi_W(u)x_\gamma\bmod M_0
$$
to the first server, and the raw words to the second, where lower-case $x_\gamma$ is the honest label value. Also send $u$ to the first, $\alpha$ to the second. In each pass choose the least $c_j\in[0,2P_j]$ absent from all $\beta$ and all $(\beta+1)\bmod M_0$. We check $M_0>2P_j$. The lift $L_c(b)=b+M_0[b<c]$ then obeys $L_c(y)=L_c(\beta)+\chi_W(u)x_\gamma$ even across either wrap. Add to the hidden labels all fresh raw bits and the flag $[\beta<c_j]$ for every word. The formal $B_{W,\gamma}(X)$ is the linear combination of these bits with coefficients $2^v$ and of the flag with coefficient $M_0$. Flags are local deterministic labels of the second server.

The second query is the uniform seed. For each fixed target the first query is a permutation of that entire seed. Recover $\alpha$ from $u$, then invert the translations pass by pass, reconstructing the cut, all flags and all derived labels after each pass. Thus privacy holds jointly for each site's whole transmission, including the fixed role, with no characteristic-dependent random field encoding. The client knows the same cuts. The first server tries all current candidates. No previous cuts are sent.

## 2. One pass, including formal evaluation

Freeze any active frequency $T$, with $t\ge t_*$. Use the first $s$ of its nonempty intersections from the periodic lemma, denoted $W_1,\ldots,W_s$, and $T_0=T\setminus\bigcup_i W_i$. Write $\eta_i=\operatorname{parity}(u_{W_i})$. Then $\chi_T(u)=\chi_{T_0}(u)\chi_{[s]}(\eta)$. For $\tau\in\{0,1\}^s$ form
$$
Y^\tau_\gamma(c)=\sum_i\theta_i(-1)^{\tau_i}L_c(y_{W_i,\gamma}),\qquad
V^\tau_\gamma(X)=\sum_i\theta_i(-1)^{\tau_i}B_{W_i,\gamma}(X).
$$
At the true cut $Y^\tau=z(\eta\oplus\tau)x+V^\tau(x)$ on the old labels. $V^\tau$ is independent of the virtual public argument.

For completeness use the scalar polynomial
$$
\phi_d(y)=\sum_{k=d+1}^{2d+1}\binom{2d+1}k y^k(1-y)^{2d+1-k}
=\sum_{e=0}^d(A_e+B_e y)(y^2-y)^e
$$
by successive monic divisions. The lower jet through order $d$ at either bit is constant, equal to the bit. For each degree-$m$ monomial of $C_T$, take the product over its $m$ occurrences, retaining only total index $\sum e\le d$, and homogenize to degree $D=m+2d$ with $z$. Sum with the monomial coefficients and call the result $P_m[C_T]\big(z;Y)$. On a Boolean center, discarded products vanish to order at least $d+1$ since each $y^2-y$ vanishes. Hence
$$
P_m[C_T]\big(z;zx+V)=z^D C_{T,m}(x)
+\sum_{d<|\nu|\le D}g_\nu(x)V^\nu z^{D-|\nu|}.
$$
This polynomial identity also handles $z=0$ and repeated labels. There is no division by $z$.

The first server's contribution is
$$
G_{T,c}=\chi_T(u)\sum_{\tau,m}
\mu_D(\eta\oplus\tau) P_m[C_T]\big(z(\eta\oplus\tau);Y^\tau(c)).
$$
The second server's formal recurrence uses for each $J'\subseteq[s]$
$$
H_{T,J'}(X)=2^{-s}\sum_{\xi,\tau,m}
\chi_{[s]\setminus J'}(\xi)\mu_D(\xi\oplus\tau)
P_m[C_T]\big(z(\xi\oplus\tau);z(\xi\oplus\tau)X+V^\tau(X)).
$$
In the last vector the term multiplied by $z$ takes just the old coordinates. On honest labels this is the $J'$ Walsh coefficient after removing $\chi_{T_0}$. The leading part contributes $C_T(x)$ at $J'=[s]$ and zero elsewhere because the $\tau$ sum of $\mu_D z^D$ is one. In the error terms fix $\tau$ and change $\xi$ to $q=\xi\oplus\tau$. When $|[s]\setminus J'|\le d$, the character has degree at most $d$, and the power on $z$ is less than $D-d$. The periodic lemma kills the error. Thus on every seed
$$
\chi_T(u) C_T(x)=G_{T,c_j}
-\sum_{|J'|\le s-d-1}\chi_{T_0\cup\bigcup_{i\in J'}W_i}(u)H_{T,J'}(x).
$$
Retain the negative formal polynomials in this sum at their indicated physical frequencies and add contributions to equal names. Copy inactive coefficients. Splitting blocks later changes only how the same physical frequency is read. For a retained edge, hidden degree increases by at most $2d$ and active block count drops by at least $d+1$. The discarded high Walsh terms agree as required **only on true bits**. Never impose $X^2=X$ on the retained formal polynomials.

## 3. Schedule, scale and actual messages

For each block width $b_0,b_0/2,\ldots,2$, do $32768$ passes, then split each block along the next grid. At width 1 do $32768a$ passes. In an epoch starting with at most $v$ nonempty blocks there are at most $\max(t_*,v/4)$ at the end, since $d+1\ge t/8192$ in an active pass. Consequently the starting counts satisfy $v_j\le m_0 2^{-j}+2t_*$. For large $n$, $4t_*\le m_0$, and the recurrence $v_{j+1}\le 2\max(t_*,v_j/4)$ keeps every count at most $m_0$. The final count is below $t_*$ since a perpetually active path would have count at most $m_0 e^{-4a}<1$.

On any path the total $\sum(d+1)$ over active passes is at most the initial count plus all increases at splits, hence at most
$$
m_0+\sum_{j<\log b_0}(m_0 2^{-j}/4+t_*)\le 3m_0/2+t_*\log b_0.
$$
Include a possible last active **public** evaluation by allowing a fictitious child with the tested $s$ blocks removed. Thus every needed $m+2d$ is at most $m_0+2(3m_0/2+t_*\log b_0)\le L$ for sufficiently large $n$. The generator checks this and the other numeric bounds and computes a structural maximum degree per reachable frequency by propagating the bounds. It skips empty levels and degrees above those maxima in the evaluations, avoiding spurious large denominators. One can keep the full address lists even at unused passes.

With $h_0=\sum_{\text{initial blocks}}(2^{|B|}-1)$ and $h_{j+1}=h_j+(w+1)P_j$, each pass at width $b$ multiplies $h_j$ by at most $1+(w+1)n2^b$. The sum of all widths $b$ over passes is $O(b_0+a)$ by geometric decay followed by the final singleton epoch. The number of passes is $O(a)$. Thus $\log h_{\rm final}=O(a^2)$, proving also the needed cut budget for large $a$. The same analysis bounds time for computing the public bit parities.

Let
$$
U=1+n+w\sum_jP_j,\qquad
A=\sum_j(2P_j+1),\qquad B_*=\sum_{t<t_*}\binom nt,\qquad V=\max(A,B_*).
$$
In one round send $(U,U)$ and receive $(V,V)$ actual native coordinates: one role bit per upload, deterministic common response circuit, zeros in unused output positions. The left answer sums all active $G_{T,c}$ for each pass and each candidate $c$. The right answer evaluates all terminal coefficients at the actual hidden vector. The client adds the selected pass sums to the Walsh-weighted terminal answer using $u$. Telescoping proves exact recovery. $\log U,\log V=O(a^2)$ including both uploads, not just the correction list.

## 4. Circuit size and generation

Use BPP section 6 and Wang equation (14) at each node. For a commutative algebra of current values, substitute for old label $\gamma$ the element
$$
Z\sum_{e\le d}(A_e z+B_e Y_\gamma)(Y_\gamma^2-zY_\gamma)^e E^e
$$
in the algebra extended by $Z,E$ modulo $Z^{L+1},E^{d+1}$. Multiply extracted $[Z^m E^e]$ by $z^{2(d-e)}$ and sum over $e$ to give $P_m[C_T]$. This evaluates every homogeneous part in a single call, even for virtual inputs, with occurrence multiplicities. Reverse evaluation follows only retained paths. A forward path description uses the initial $n$ bits, stage indices, deterministic splits and copies, and $O(t)$ bits per active choice of child, Fourier point and shift. The sum of $t$ is $O(m_0)$ by the loss bound. Thus even the number of reverse path prefixes per output is $2^{O(n)}$. Scanning potential parents costs $2^{O(n)}$ per node, without recursing on rejected edges. Coefficient arrays have dimension $(L+1)^{O(a)}=2^{O(a^2)}$, including all nested truncations. Ordinary coefficient multiplication and Boolean table lookups on known bits suffice. The rational constants of the periodic lemma and the flat extension are uniformly generated within $2^{O(n)}$ bit time. All sums with native values are built as gates, not expanded symbolic numbers. Even with all cuts, queries and columns this is $2^{O(n)}=\operatorname{poly}(N)$ for both size and deterministic generation. All query computations use known bits. A guard $v+[v=0]$ on denominators makes inactive branches total.

The result does not imply a zero-error all-prime bound with these four widths. It removes the high end of the exception interval for a single uniform circuit. See [the checkpoint](RESULT.md) for the remaining cases.
