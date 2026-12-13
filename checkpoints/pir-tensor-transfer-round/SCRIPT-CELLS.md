# A direct bound for arbitrary feedback with quadratic local certificates

## 1. Result

[Lower bound for simultaneous quadratic measurements](../pir-tensor-round/LOWER.md) uses two fixed lists on an edge. Here lists can change between successive steps on both sides, even following **hidden** internal branching. At the reference word each name must still induce one local list shared by all its partners. Recording all the branches as extra upload would change the bound. Applying [the translated-cube compiler](CUBES.md) first would increase the measurement count. We do neither.

Take two noncommunicating replicas of $N$ independent bits, no database-dependent client advice, any number of interleaved messages, costs $U_s,V_s$ in bits sent to and from $s=A,B$ across the entire schedule. Pad the protocol and charge all framing, timing and stops. The client and both servers have independent finite private tapes. An additional independent tape known to both servers is allowed. Write $\epsilon$ for the mean error on a uniform word and uniform target and $\zeta_s$ for the maximum whole-view TV over two indices at any one fixed word. Put
$$
 g=1-2\epsilon-\zeta_A-\zeta_B>0,\qquad
 u_s=U_s+\mathbf1_{\{\text{private randomness at }s\}}V_s .
$$
The common tape is not private randomness here. Assume it is visible as part of each view. We use no computational restriction. Fix an odd prime $p$.

**First version.** The only access to the database by each server during its execution is through at most $b_s$ values of arbitrary degree-at-most-two polynomials over $\mathbb F_p$ on the database bits. This counts even the values that are never sent. All choices, postprocessing and feedback are unrestricted functions of the local context. Write $b=b_A+b_B$ and $H=1+b+\log_2(1/g)$.

**Wider version.** For each fixed server tape and local script (all incoming and outgoing messages), let $E$ be the set of words producing those replies when fed those requests. It suffices that
$$
               1_E=\sum_\alpha w_\alpha 1_{E_\alpha},\qquad
       w_\alpha\ge0, \quad E_\alpha=\{W:P_\alpha(W)=c_\alpha\}.       \tag{1}
$$
Each list $P_\alpha$ has at most $b_s$ quadratic or affine tests. Finite sums, unbounded length, overlaps and nonintegral weights are allowed. Equality is pointwise on the **whole** bit cube. The measured protocols give such a representation by their disjoint internal leaves. In (1), computation of the responses can itself be arbitrary. It is the certificate complexity of the script that enters the bound.

**Conclusion.** There are $t=O_p(H)$ and $\delta=\Omega_p(g/H)$ such that for each $s$ and integers $d\ge k\ge1$ with $L=\binom{t+2k}{2k}$,
$$
        \binom dk>2^{u_s}L\quad\Longrightarrow\quad
                      \delta N\le k(2dk+1)L .                        \tag{2}
$$
For fixed positive $g$, bounded $b$ forces each $u_s\ge N^{\Omega_p(1)}$, $b=O(\log N)$ forces each $u_s=\Omega_p(\log^2 N)$ and polylogarithmic $b$ forces each $u_s=\Omega_p(\log^2 N/\log\log N)$. The constants can depend on the fixed bounds. With deterministic servers these constraints apply to the two actual uploads separately. With private coins they apply to the indicated local totals. They do not bound the communication of unrestricted PIR by the same expressions.

One may instead use an **expected** budget $\bar b$ for the sum of selected list lengths at a uniform word, target and tapes, selecting local certificates with the weights in (1) on this word. In that case take $H=1+\bar b/g+\log_2(1/g)$. For the ordinary measurement tree this is the expected number of actual field observations.

**Zero error at every seed.** Fix any single reference word $Y$. It suffices, at each reachable local script and tape there, to have a list of $\le b_s$ equations true at $Y$ whose satisfaction implies that script. This only requires a certificate at $Y$. There is no need for a partition of other inputs. Use $H=1+b$ in this case. The distinction is essential in the presence of error.

## 2. Select the local lists without revealing the branches

Fix a target, client tape and server tapes including the common tape. For every consistent transcript, the words following it form the intersection of its two local sets $E_A,E_B$. Indeed a first deviation would contradict one of the two local tests or the deterministic client's next step. The intersections partition the cube. Multiplying (1) for the two roles on each transcript gives weighted sets $F$ with nonnegative weights $w_F$ adding to one **at each word**. Multiple copies of a set can be retained. Each $F$ is a simultaneous list of equations and has a constant client output sign $a_F$ on that copy.

Under the uniform word $W$ write $m_F=\Pr(W\in F)$ and
$\beta_F=|\mathbb E(-1)^{W_i}1_F(W)|$. Ignore empty sets. The signed advantage at these tapes and target is
$$
              \sum_F w_F a_F\,\mathbb E(-1)^{W_i}1_F(W).
$$
Discard sets with $\beta_F<(g/4)m_F$. This costs at most $g/4$ **in signed contribution**, since $\sum_F w_Fm_F=1$. Draw a uniform reference $Y$, run the actual protocol on it and select the two local certificates independently with probabilities $w_\alpha1_{E_\alpha}(Y)$. This draws copy $F$ with probability $w_Fm_F$. Hence the mean mass retained is at least $1-2\epsilon-g/4$. For the expected-budget version also discard lists with combined length $>4\bar b/g$, losing at most $g/4$ by Markov (zero budget needs no discard). Neither step assumes correctness conditioned on a script.

At each $Y$ and common tape, project each local view to a name. For deterministic servers given the common tape use just the incoming script. For a server with private coins use the whole external script. There are at most $2^{u_s}$ names. Take the local marginal laws $\pi_s$ for one fixed reference index at this $Y$ and common tape. Thin the law for any target, multiplying by the two local ratios
$$
      \min(1,\pi_s(q)/\Pr_i(q\mid Y,\text{common tape})).
$$
Only positive denominators are used. The resulting subprobability has each marginal dominated by $\pi_s$. The mean loss over common tapes is at most $\zeta_A+\zeta_B$ because the tape itself is seen. Multiplication can be done before any list-dependent selection. The retained mean mass is at least $3g/4$ or $g/2$ in the expected-budget version.

We need the lists to be fixed by the names, despite hidden branches. Conditional on $Y$, the common tape, target, client tape and a consistent pair of external scripts, the two private server tapes have the independent posterior laws obtained by **replaying each local request stream and conditioning just on its own outgoing stream**. The likelihood is a product of the two consistency indicators times a client consistency factor that is already one. Therefore at fixed $Y$ and common tape we can sample a *table*, once per local name, of this posterior tape and the local certificate chosen at $Y$. The law used on a realized pair of scripts is the same as before, including the selected lists. Names of zero probability need no list. Deterministic servers recompute their outgoing stream on $Y$. This step uses independent private tapes, and does not hold in this form for hidden correlated randomness.

Averaging fixes one $Y$, common tape and the two tables with the asserted mean mass over indices. Decisions about good sets can still depend on the entire edge. Each regular list, however, is now fixed at its own endpoint. At over-budget names use empty lists and drop incident over-budget edges. Thinning and subsequent drops preserve marginal domination. There is no claim of privacy conditional on successful selection.

For every retained pair, $m_F\ge 2^{-2(p-1)b}$, with $b$ replaced by the cutoff in the expected case. In fact the indicator is represented over $\mathbb F_p$ by $\prod_j(1-(P_j-c_j)^{p-1})$, of degree at most $2(p-1)b$. After reduction by $X_j^2=X_j$ it is nonzero. Fix arbitrary bits outside a highest monomial. Its coefficient stays nonzero, so at least one assignment inside the monomial is a nonzero evaluation. This proves the density bound even if the list was specified using the reference word.

For the zero-error version skip randomizing $Y$, the weights and the bias discard. For each local script and compatible tape use any one of the promised certificates at this $Y$. The joint equations have a solution $Y$ and force $W_i=Y_i$ by correctness on every word and the fixed tapes. Thus $\beta_F=m_F$. Use the same thinning and posterior tables, keeping mean mass at least $g$.

## 3. The two endpoint maps

For a retained pair concatenate its fixed lists as $P=(P_A,P_B)$ with right side $c$. With $\chi(z)=\exp(2\pi\mathrm i z/p)$,
$$
          1_F(W)=p^{-|P|}\sum_\lambda \chi(\lambda\cdot(P(W)-c)).
$$
The expansion has coefficient absolute sum one. Consequently there is a $\lambda$ with
$$
     |\mathbb E_W(-1)^{W_i}\chi(\lambda\cdot P(W))|
                \ \ge\ \beta_F\ \ge\ 2^{-O_p(H)}.                 \tag{3}
$$
This is a statement about the list of polynomials along **one** path, evaluated formally on all words. No assumption was made that the protocol tests the same polynomials outside that path.

Apply [LOWER, sections 3–4](../pir-tensor-round/LOWER.md) from (3). To clarify the dependence on the list lengths, write the phase polynomial on signs as a constant plus $\ell^\top\sigma+\sigma^\top A\sigma/2$ with symmetric zero-diagonal $A$. Both $\ell$ and $A$ split into the two linear functions of the respective local multipliers. The disjoint-minor bound from (3) gives maximum invertible disjoint minor size $O_p(H)$ and completion by a diagonal change to rank $O_p(H)$. Either $e_i$ is generated by columns other than $i$, or the diagonal can be chosen so those columns span the image. In the latter case Fourier expansion of the completed phase on the full field, then evaluation on signs, gives a vector in $\ell+\operatorname{im}(A_{\rm completed})$ of support $O_p(H)$ nonzero at $i$. In either case only $O_p(H)$ coordinates other than $i$ need to be avoided as pivots and support.

Keep a common random subset $J$ of density $\asymp_p 1/H$ and $O_p(H)$ common uniform field probes $h_j$. Retain edges whose target survives but whose avoided coordinates do not, and for which the probes restricted to $J^c$ map onto the column space of $A_{J,J^c}$. The latter event has constant probability since that matrix has rank $O_p(H)$. Averaging fixes these choices retaining mean mass $\delta=\Omega_p(g/H)$. The disjoint block removes every diagonal modification. The two local maps, embedded by zeros outside $J$, are
$$
 Z_q(\lambda_q,\theta)=\theta_0\ell_q(\lambda_q)|_J+
       (A_q(\lambda_q))_{J,J^c}\sum_j\theta_j h_j|_{J^c}.
$$
They have degree at most two in $O_p(H)$ variables. With the respective local parts of $\lambda$ and common suitable $\theta$ on the pair, their sum equals $e_i$. The actual names still have the original sizes. [LOWER, §1, (5)](../pir-tensor-round/LOWER.md), the parametrized version of [Ragavan v2, Lemmas 11.3–11.6](https://hexagonmath.org/pdf/2612.01006v2#page=117), gives (2). For the stated asymptotics use $d=\lceil 2k\,2^{u_s/k} L^{1/k}\rceil$. Then $\log_2(\delta N)\le u_s/k+(1+1/k)\log_2L+O(\log(k+2))$. Take $k$ a sufficiently small constant times $\log N$ or $\log N/\log\log N$ respectively. For constant $H$ take $k=u_s+1$ and $L=(u_s+2)^{O_p(1)}$.

## 4. A linear simultaneous replacement, separate from the cost of the lower bound

Expand each local map into the list of its vector coefficients. This uses $O_p(H^2)$ rows. A server can return their inner products with the bit database in $\mathbb F_p$. Every retained edge now has a linear readout valid on all words. These auxiliary answers were **not** charged in (2).

To cover all $N$ targets, select $L'=O(\log(2N)/\delta)$ cyclic relabellings independently uniformly. The mean retained mass after relabelling is at least $\delta$ at each requested index. By multiplicative Chernoff for variables in $[0,1]$ and a union bound, some common list of that size gives mass at least $\delta/2$ for every index. Include its uniform list index in both names and relabel the database accordingly. The dominating measures include the same independent list index. The relabelling need not appear as an actual shared random tape in the final protocol.

Apply [MATCHING, (1)](MATCHING.md) to these certified subprobabilities. Packet replies are still linear over $\mathbb F_p$ and the decoder uses a certified pair, choosing coefficients before seeing the answers. The four maximum bit lengths, uploads followed by downloads, are at most
$$
       u_A+O(\log L'),\quad u_B+O(\log L'),\quad
       O_p(H^2\log(2N)/\delta),\quad O_p(H^2\log(2N)/\delta).
$$
The resulting one-round PIR uses finite fair coins, has zero error on every word and seed and whole-view TV zero at both replicas. Public tables may be very large. This statement does not bound construction time or storage. In particular, in the target regime $\log_2(C+H+1/g)=o((\log_2\log_2N)^2)$ the replacement also has subquadratic communication logarithm. This rules out a separation **from such simultaneous linear protocols** by these particular interactive protocols at that scale. We have not proved that the simultaneous linear protocols cannot attain it.

For binary affine measurements the character step directly finds a linear combination giving the coordinate, by orthogonality. For binary quadratic measurements the sparse-frequency step above has no such justification, see [BINARY, §4](../pir-tensor-round/BINARY.md). [CUBES](CUBES.md) and [CERTIFY](CERTIFY.md) still remove interaction under their hypotheses but need not produce a linear PIR.

## 5. Scope of the check

[Exact check](cells_check.py) and [log](cells.log) use three binary positions, $p=3$ and the order A, B, A. The requests to B and back to A include independently masked feedback. The last two field sums share a nonlinear term $X_0X_2+X_1X_2$. The noiseless version cancels it on all executions. Another version suppresses one sum on a branch. The check partitions words using the actual sequence of four field observations, verifies each formal system on all words, tests that the local lists at each reference are independent of the partner, and computes the character magnitudes in the Eisenstein integers. It also tests a fractional overlapping cover. The proof of (2) and the packet conversion are mathematical arguments, not consequences of the three-bit check.
