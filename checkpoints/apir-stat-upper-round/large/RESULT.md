# Can powers of a single public pad table replace successive masking stages?

This was an upper-bound attempt for the large-characteristic branch. The answer for one local layer is sharp. Its direct iteration by reusing the same masked table fails, even when small errors and statistical privacy are allowed. The stopping test below only applies to the stated decoder and query structure.

## Proposed compression and interface

Work over an odd-characteristic field $F$. Use $s$ bits, $N=2^s$, $v=t\oplus\alpha$ where $t$ is the target and $\alpha$ is uniform. Write $\chi_J(v)=(-1)^{\sum_{i\in J}v_i}$. The singleton-probe stage in the [large-characteristic recursion](../../apir-relaxed-ais-review/recursive/RECURSION.md) introduces a fresh table of pad entries indexed by public rows and previous hidden labels. Instead try a short table $y=w+F_\alpha(v)$ and derive every later array from the same table. For instance one column can use $y_i=w_i+\chi_{\{i\}}(v)b(\alpha)$ with a secret bit $b$. Expanding tensor powers of the received column offers terms involving powers of old masks without transmitting new arrays. For $r$ columns of native masks this would use only $s+sr$ entries per query before a role bit. If the residual were a sum of all Walsh characters of order at most $d$, one left scalar and $\sum_{j\le d}\binom sj$ right coefficients would suffice. At $d=o(\log s)$ the proposed fixed widths with $r=\mathrm{poly}(s)$ would have logarithm $o((\log s)^2)$.

Here is the precise class tested. The right query contains $(\alpha,w)$ where $w$ has an arbitrary distribution $\mu_\alpha$ independent of the target and $v$ given $\alpha$. The left observes the whole $(v,y)$ with $y=w+F_\alpha(v)$ in a finite abelian group. Additional derived arrays are computed from these local values. Let $U,V$ partition the $s$ positions and write $v=(u,z)$. For one fixed odd-weight flip $\Delta$, put $\alpha'=\alpha\oplus\Delta$. Require
$$
 F_\alpha(u,z)-F_{\alpha'}(u,z)=g_\alpha(u)+h_\alpha(z).
$$
This holds for singleton shifts, block-local shifts and even shared group coordinates with additive shifts from both blocks. The right marginal is perfectly private. Write $\delta$ for the maximal TV distance on the **whole** left query. A uniform additive pad gives $\delta=0$. For independent integer pads in intervals of width $B$ and shifts of size at most one in absolute value per entry, the union bound on translated intervals gives $\delta\le 2sr/B$ under nonwrapping evaluation. For the latter implementation one needs room in the field for the transmitted integers. The proof uses the actual TV and does not assume interval pads.

Consider a fixed database $X$. Require the decoded scalar to have the form
$$
 A_X(v,y)+R_X(\alpha,w;v)
$$
with arbitrary $A_X$, and $R_X$ of Walsh degree at most $d$ in $v$ at each fixed $(\alpha,w)$. This includes arbitrary nonlinear preprocessing and powers of the same left table. A coefficient on the left using extra hidden information outside $(v,y)$ is excluded. Unsupported right names can be assigned the zero polynomial. Suppose the maximum error over targets on the parity database $X_t=\chi_{[s]}(t)$ is at most $\epsilon$. An all-database protocol would in particular need this.

## Statistical check using two blocks

For $d<\min(|U|,|V|)$ put
$$
 B(m,d)=2^{-m}\sum_{j=0}^{\lfloor(m-d-1)/2\rfloor}\binom mj .
$$
Then
$$
 \boxed{2\epsilon+3\delta\ \ge\ B(|U|,d)B(|V|,d).}
$$

**Coupling.** Draw a uniform target as an analysis device, so $\alpha$ and $v$ are independent uniform. Compare targets $t$ and $t\oplus\Delta$ at the same left address $v$. Their respective hidden masks are $\alpha$ and $\alpha'$. Averaging the full left TV over $t$ gives
$$
 \mathbb E_{\alpha,u,z}\operatorname{TV}(\nu_u,\nu'_z)\le\delta,
 \qquad
 \nu_u=\mu_\alpha+g_\alpha(u),\qquad
 \nu'_z=\mu_{\alpha'}-h_\alpha(z).
$$
Indeed the compared distributions at each $v$ are the two translated local laws and the common weight of $v$ is $2^{-s}$. The notation $\mu+g$ denotes translation of a law. No individual conditional TV bound was imposed.

At fixed $\alpha$ draw a common anchor $a$ from $\bar\nu=\mathbb E_u\nu_u$ independently of the actual $u,z$. Use
$$
 w=a-g_\alpha(u),\qquad w'=a+h_\alpha(z).
$$
The two left inputs coincide exactly. By convexity the average cost of replacing $\nu'_z$ by $\bar\nu$ is at most $\delta$. The average cost of replacing $\nu_u$ by $\bar\nu$ is at most $2\delta$, by the triangle inequality through $\nu'_z$. These costs include averaging over $\alpha$. Consequently the union of the two decoding failures in this experiment has probability at most $2\epsilon+3\delta$. The genuine error of each marginal before translation is bounded by $\epsilon$ since both compared targets are uniform and the original tapes have their honest laws.

**Residual.** Fix $\alpha,a$ with failure fraction no larger than this bound. Subtract the two decoded scalars and divide by $2\chi_{[s]}(\alpha)$. Outside the failure set the difference equals $\chi_{[s]}(v)$. The left contributions have disappeared. The resulting function $H$ is a sum of two terms, one of degree at most $d$ on $V$ for each $u$, the other of degree at most $d$ on $U$ for each $z$. This follows from the dependence of $w$ only on $u$ and of $w'$ only on $z$.

**Error support.** Let $E(v)=\chi_{[s]}(v)H(v)-1$. Its constant coefficient is $-1$, with all other possible frequencies having weight at least $|U|-d$ on $U$ or $|V|-d$ on $V$. Take the family $\mathcal J$ of subsets having at most $\lfloor(|W|-d-1)/2\rfloor$ entries on each block $W$. Then
$$
 \left(2^{-s}\sum_v E(v)\chi_I(v)\chi_J(v)\right)_{I,J\in\mathcal J}=-I_{|\mathcal J|}.
$$
For $I\ne J$ the symmetric difference is nonempty and avoids both possible frequency ranges. Each nonzero value $E(v)$ contributes at most rank one. Therefore at least $|\mathcal J|$ addresses are failures. The division by $2^s$ is valid over every odd-characteristic field. Dividing the **integer** count by $2^s$ gives the probability inequality.

For $s=2m$ and $d<m$, the central-binomial entropy estimate gives
$$
 B(m,d)^2\ge 2^{-s(1-H_2(j/m))}(m+1)^{-2},
 \qquad j=\lfloor(m-d-1)/2\rfloor .
$$
For example, the lower bound on $\binom mj$ follows by evaluating the mass of the mode in a binomial distribution of parameter $j/m$. If $\epsilon,\delta\le N^{-\kappa}$ with any fixed $\kappa>0$, this forces either $d\ge m$ or
$$
 1-H_2(1/2-d/s)\ge\kappa-o(1).
$$
In particular $d=\Omega_\kappa(s)$, with the required fraction at least of order $\sqrt{\kappa}$ for small $\kappa$. Balanced odd sizes give the same asymptotic conclusion. For $\epsilon=\delta=0$ the conclusion is $s\le 2d+1$ exactly. If the residual is communicated by the proposed full list, $d=\Omega_\kappa(s)$ makes its logarithm $\Omega_\kappa(s)$. This does not bound arbitrary compressed representations of that list.

## Matching local identity

For a single parity term on $S$ with $|S|=s$ and $d<s\le2d+1$, use the secret bit $b=(1-\chi_S(\alpha))/2$. Query $y_i=w_i+b\chi_{\{i\}}(v)$ with $s$ independent uniform native pads. Put $\ell=s-d-1\le d$ and
$$
 P(v,y)=\sum_{\substack{I\subseteq S\\ |I|\le\ell}}
 \binom{-d-1}{\ell-|I|}\chi_I(v)\prod_{i\in S\setminus I} y_i .
$$
The coefficients are integers interpreted before reduction, with $\binom{-d-1}{j}=(-1)^j\binom{d+j}{j}$. At $b=0$ the Walsh degree is at most $d$. At $b=1$, the coefficient of $\chi_J(v)$ after substitution is
$$
 \left(\prod_{i\notin J}w_i\right)
 \sum_{k=0}^{\ell}\binom{|J|}k\binom{-d-1}{\ell-k}
 =
 \left(\prod_{i\notin J}w_i\right)
 \binom{|J|-d-1}{\ell}.
$$
The coefficient identity follows by multiplying the two formal binomial series. It is zero for $d<|J|<s$, one for $J=S$. Hence an exact left term is $\chi_S(v)-2P(v,y)$ and the right polynomial is $2(P(v,w+b\chi(v))-b\chi_S(v))$, where $\chi(v)$ here is the vector of singleton signs. Their sum equals $\chi_S(t)$ at every seed and the right degree is at most $d$. Uniform additive translation gives full-query perfect privacy. With one role slot per upload, the local test has widths
$$
 1+2s,\quad 1+2s,\quad \sum_{j\le d}\binom sj,\quad \sum_{j\le d}\binom sj
$$
after reply padding. Enumeration and coefficient extraction take $2^{O(s)}$ operations. This is sharp for the one-term test, not a short PIR. Replicating a separate hidden parity column for every $S$ already costs $\sum_S |S|=s2^{s-1}$ mask entries. The unrestricted recursive protocol has fresh layers whose changes of variables need not factor into $g_\alpha(u)+h_\alpha(z)$, and a general joint decoder need not have the additive form above.

Run the adjacent Python script with assertions enabled to reproduce [exact.log](exact.log). It verifies the integer polynomial, the full query laws and a biased-mask coupling, and the finite rank identities. The asymptotic estimates follow from the proof.

## Can the same cheap gate start with a constant error and then vote?

For the same interface with correctness for every database, the answer is still negative on large fields. In the coupling above retain the random $\alpha,a$, independent of a uniform database $X\in F^N$. Set $\beta=2\epsilon+3\delta$. The difference of the two residuals, without the parity normalization, lies in a fixed space of dimension at most
$$
 r=2^{|U|}\sum_{j\le d}\binom{|V|}j+2^{|V|}\sum_{j\le d}\binom{|U|}j.
$$
Choose a coordinate $c$ with $\Delta_c=1$ and an independent uniform bit $b$. Restrict to the $M=N/2$ points $v_c=b$. Conditional on $\alpha,a,b$, the vector with entries
$X_{v\oplus\alpha}-X_{v\oplus\alpha\oplus\Delta}$ is uniform in $F^M$, since these pairs partition the database. The restricted residual difference disagrees with this vector at an expected total of at most $M\beta$ positions, averaging also over $\alpha,a,b$. The vector is specified by the residual difference, a binary error mask and the field values at masked positions. Conditional entropy in bits thus gives
$$
 M\log_2|F|\le r\log_2|F|+M+M\beta\log_2|F|.
$$
For $|F|>N$, $\epsilon\le 1/2-\gamma$ for fixed $\gamma>0$, and $\delta=o(1)$, we obtain $r/M\ge 2\gamma-o(1)$. With balanced blocks this forces $d\ge s/4-O_\gamma(\sqrt{s})$ by a binomial tail bound (even Chebyshev suffices). A low-degree implementation of this form therefore cannot be the cheap constant-advantage trial in an independent majority scheme. This test allows arbitrary nonlinear dependence on the database inside both residuals. It still requires the additive decoder and separable change of masks.
