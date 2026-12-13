# What if every possible use of one reply is charged only once?

All logs are binary. Two simultaneous queries. No input-independent restriction on the time, preprocessing at the servers, or coding of replies. Both servers have the whole $N$-bit database. No client hint. The four fixed bit lengths are $U_A,U_B,V_A,V_B$, sum $C$. Write $v=\max(1,V_A,V_B)$ and $u=\max(U_A,U_B)$. The database $X$ and index $i$ are independent uniform. Maintain an entire-query pairwise TV bound $\zeta_s$ at each server, measured for each fixed database. The decoder may use its complete coins, the requested index, and both answers. For independent or shared server tapes independent of the client, first fix tapes of no worse than average error. Both query laws are unchanged. For the structural conclusions impose the structural hypothesis on the resulting functions, for instance by having it for every fixing. There is no such fixing argument here for feedback.

The two tests below use the **union over both roles, all names and all partners**. Rank of one joint decoder matrix is not the parameter. Neither conclusion assumes the messages actually list the readings. Their dimensions can exceed the number of bits sent.

## 1. Real readings, arbitrary joint decoder

Use the thinning in [UNSAMPLED §1](UNSAMPLED.md). Let $p,q$ be common probability upper bounds for the respective marginals of the retained measures $\nu_i(a,b)$ on pairs of names. Take any real tests $f_{iab}(\alpha,\beta)$ of absolute value at most one on the product of the two local answer ranges, such that
$$
 \mathbb E_{X,i}(-1)^{X_i}\sum_{a,b}\nu_i(a,b)
               f_{iab}(A_a(X),B_b(X))\ge g>0 .                   \tag{1}
$$
For ordinary average bit error $\epsilon$ one can use $g=1-2\epsilon-\zeta_A-\zeta_B$ if positive. In fact one can average the decoder given the pair. The tests can be chosen differently, even completing them on pairs of reply values never realized together, so long as the bound on the product and (1) hold.

At $a$ put all functions $X\mapsto f_{iab}(A_a(X),\beta)$ with $\nu_i(a,b)>0$ and $\beta$ any answer possible at $b$. At $b$ use all functions obtained by fixing $\alpha$. Include the constant one at each name. Let $D$ be the dimension over the reals of the **single** span of all these functions. Then
$$
                    Dv(1+u)\ \gtrsim_g\ N^2                        \tag{2}
$$
Thus no $N^{o(1)}$-cost protocol can meet (1) with $D\le N^{2-\Omega(1)}$. This is a requirement on possible representations of a successful protocol. It does not prove that a protocol has such a representation.

**Giving expensive names to the verifier.** Choose a positive integer $r$. As long as a name has local rank greater than $r$ on the set of databases still possible, record that name's answer and restrict to its fibre. Use a deterministic rule for picking the name. On every child of the current node the entire space for this name restricts to constants, so the global rank decreases by at least $r$. Thus the reply record needs at most $\lfloor D/r\rfloor v$ bits including padding. Its value specifies a leaf. Query probabilities do not change on a leaf. The labels and the record are not transmitted in the original protocol.

**One simultaneous embedding at each name.** The next normalization is also used in [the parallel READOUT §§2.2–2.4](../pir-galactic-boolean-round/READOUT.md). We give the details to specify its use on a database-dependent leaf and under average rather than worst-case error. On a fixed leaf the dimension $m_a$ of the original dictionary restricted to this leaf is at most $r$. It is at least one. Write $z_\alpha\in\mathbb R^{m_a}$ for basis evaluations on each answer possible on this leaf. These span. Choose a probability law $\pi$ maximizing the determinant of $H=\sum_\alpha\pi_\alpha z_\alpha z_\alpha^\top$. It is positive definite. Differentiating $\log\det$ at the maximum towards mass one at $\alpha$ shows $z_\alpha^\top H^{-1}z_\alpha\le m_a$. Use $s_{a,\alpha}=H^{-1/2}z_\alpha/\sqrt{m_a}$. Each vector has norm at most one and
$$
                  \mathbb E_{\pi} ss^\top=I/m_a.
$$
Make the same choice on B, giving $t_{b,\beta}$. For a pair, the matrix of $f_{iab}$ on the two leaf alphabets has its column and row spaces inside the two respective evaluation spaces. Multiplying by left inverses of the two evaluation matrices gives a real matrix $M_{iab}$ with
$$
  f_{iab}(\alpha,\beta)=s_{a,\alpha}^{\top}M_{iab}t_{b,\beta},
  \quad
  \|M_{iab}t_{b,\beta}\|^2\le m_a,\quad
  \|M_{iab}^{\top}s_{a,\alpha}\|^2\le m_b .                      \tag{3}
$$
For instance, average the square on the left over the law at A while holding $\beta$ fixed. This needs a bound on the entire product. Taking a separate low-norm factorization for each edge would not give a common encoding.

**Information cost.** Give a hypothetical quantum random access decoder the classical record and copies of the unit state
$$
 \frac1{\sqrt2}\left(\bigoplus_a\sqrt{p_a}\,s_{a,A_a(X)}
              \ \oplus\ \bigoplus_b\sqrt{q_b}\,t_{b,B_b(X)}\right).
$$
Here and below pad each local vector to norm one using one unused coordinate and pad all matrices by zero. Unused names use dummy vectors. Its qubit length is at most $u+\lceil\log(r+1)\rceil+2$. Given $i$ and the record, take the spectral measurement of a symmetric matrix with zero diagonal blocks and off-diagonal blocks
$\nu_i(a,b) M_{iab}/\sqrt{p_aq_b}$, omitting zero denominators. The expectation is the sum inside (1). The second moment is at most $r$. Indeed the squared norm on the first side is at most
$$
 \frac12\sum_a \frac{\sum_b\nu_i(a,b)}{p_a}
       \sum_b\nu_i(a,b)\|M_{iab}t_{b,B_b(X)}\|^2\le r/2
$$
and similarly on the other. This uses the two marginal dominations. No norm bound on an arbitrary spectral outcome was assumed.

Average the outcomes on $\lceil4r/g^2\rceil$ copies and clip to $[-1,1]$. By the second moment the expected absolute difference from the true mean is at most $g/2$. Using the clipped number as a randomized sign expectation gives average bit advantage at least $g/2$ in correlation. Write $k=\lceil4r/g^2\rceil$. The $k$ identical pure copies lie in a symmetric space of dimension $\binom{2^{u+1}(r+1)+k-1}k\le 2^{k(u+3)}$, using $k\ge4r$ and the standard binomial estimate. They can be reversibly represented there before decoding. The entropy bound for random access codes therefore gives
$$
 (1-H_2(1/2-g/4))N\le
 \lfloor D/r\rfloor v+k(u+3).                \tag{4}
$$
For clarity, the independent bits have total sum of mutual informations with the encoding at most its qubit length by the chain rule, strong subadditivity and the Holevo bound. Fano and concavity give the left side. The record is sent **once**, not with every copy. This uses Lee's second-moment approach, see [PRIOR](PRIOR.md). The PIR is still classical.

Take $r=\lfloor c_gN/(1+u)\rfloor$ for a sufficiently small positive constant. If $r\ge1$, (4) proves the claim. Otherwise $1+u=\Omega_g(N)$ and $Dv=\Omega_g(N)$ follows directly by recording one name after another until all local ranks equal one. The resulting record determines every test, hence a random access code, using at most $Dv$ bits. This also proves the claim in the remaining case.

## 2. Binary readings, additive use on part of the support

Take any subprobabilities on real tapes with common marginal domination as above, average retained mass $\delta>0$. Suppose for every retained tape
$$
 X_i=F_{iab}(A_a(X))+G_{iab}(B_b(X))\quad\text{for every }X       \tag{5}
$$
over $\mathbb F_2$. Notation allows dependence on the remaining tape. Any local nonlinear recoding per edge is permitted. Use the binary dimension $D_2$ of the global span of the two sets of functions of $X$ appearing in (5), together with one. In this section $\delta$ is fixed.

Take $r=\max(1,\lceil 4D_2v/(\delta N)\rceil)$. Repeat the record procedure over $\mathbb F_2$. There is a leaf of size at least $2^{N-\delta N/4}$. Take $x_0$ in it. The differences from $x_0$ in this leaf span a space of dimension $M\ge N-\delta N/4$. Keep $M$ distinct coordinates forming an information set, discarding at most $\delta N/4$ total mass summed over targets. Evaluate every local scalar on $M$ chosen leaf points forming a basis of differences, adding its value at $x_0$. Equation (5) now gives on every retained edge a sum of local rows equal to the corresponding row of an invertible $M\times M$ matrix. Right multiply all rows by its inverse. The local dimensions have not increased. Neither conditioning on a query nor conditioning the tape on a different database was needed.

Applying [the parametrized curve lemma (5)](../pir-tensor-round/LOWER.md) with linear maps gives for **each** role $s$ and all integers $d\ge k\ge1$
$$
 \binom dk>2^{U_s}\binom{r+k}k
 \quad\Longrightarrow\quad
 \tfrac34\delta N\le k(2dk+1)\binom{r+k}k.                         \tag{6}
$$
In particular if $r=N^{o(1)}$, each upload is at least
$$
      \Omega_\delta\!\left(\frac{\log^2 N}{\log(2+r+\log N)}\right).
$$
For example take $k=\lfloor c\log N/\log(2+r+\log N)\rfloor$ with small absolute $c$ and $d=\lfloor N^{1/4}\rfloor$. Then $(r+k)^k\le N^{1/8}$, so (6)'s premise must fail. Hence $U_s=\Omega(k\log N)$. When $r=O(\log N)$ one may take $k=c'\log N$ with a sufficiently small constant, using $\binom{r+k}k\le(e(1+r/k))^k$.

**Difference from imposing linear replies.** In particular if $D_2=N^{1+o(1)}$ and $v=N^{o(1)}$, both uploads are superlogarithmic. The lift may use far more dimensions than bits in any answer. A shared list of nonlinear functions, for instance a different global parity of the raw monomials at each reading, qualifies if the dimension test holds. Additional arbitrarily complex answer bits are harmless. A dimension bound for a specially chosen representation suffices. A large dimension for one arbitrary representation cannot exclude another one. [POWER](POWER.md) checks this distinction. A separate [bounded-degree lemma](DEGREERANK.md) will remove the global dictionary restriction in a different model.
