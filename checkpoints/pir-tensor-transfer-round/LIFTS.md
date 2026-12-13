# What can actually be gained by secretly pairing the unused coordinates?

This is a test of a **method for constructing queries**. Both reply banks and every decoder may be chosen after seeing every matching. There is a description bound on individual **output cells** at *one* bank of measurements. There is none on the other bank or on any decoder. The result does not apply to every simultaneous PIR, or to general interaction.

## 1. Two experiments with exactly the same one-server laws

There are $N\ge2$ positions and $M$ possible names on each side. Before any randomness, for each $i$ partition the two sides into corresponding cells $L_{ij},R_{ij}$ of equal positive cardinalities. Partitions for different $i$ can overlap arbitrarily. Compare these experiments at target $i$:

* **Independent within cells.** Sample a uniform A name $a$. Given $a\in L_{ij}$ draw a uniform B name in $R_{ij}$.
* **Matched within cells.** For every $i,j$ choose independently a uniform bijection $L_{ij}\to R_{ij}$. Fix all choices to form the public query graph $G$. Draw uniform $a$ and take its assigned partner under $i$.

Each complete query is uniform at the receiving side for every $i$ and every fixed $G$. A word $X$ of $N$ independent fair bits is present at both honest noncommunicating servers. We score a decoder by its **mean signed advantage**, success probability minus error probability, over the word, the uniform target and the actual request pair. In particular a worst-word, worst-target advantage implies this mean advantage. Uploads are $\lceil\log_2 M\rceil$ bits each. For exact fixed-length fair-coin sampling of these laws one may take $M$ and cell sizes powers of two. With arbitrary finite probabilities the conversion at the end also gives fair bits.

Here is the main finding.

> At the communication scale of interest, a typical random completion of the unused coordinates **cannot supply the missing advantage**. Decoding even weakly on the completed matching implies decoding with nearly as much mean advantage *inside the corresponding product cells*, with at most polynomial changes to the answer bit counts. This holds even if one whole bank is arbitrary and the other bank, selected after seeing the graph, has up to $N^{2-\delta}$ **bits of description for a single level set at each site** for any fixed $\delta>0$. The latter may be nonlinear. The number of sites need not be polynomial, or even subexponential. The statement is a high-probability implication about each fixed public realization, not just a comparison of expectations for preselected replies.

For a single cell per colour, the product experiment is target independent even **jointly**, so it cannot work. For ordinary lifts of an existing matching, the extra coordinates can be discarded. In the interlocking packet experiment of [SIMULTANEOUS](SIMULTANEOUS.md), each colour keeps some real dependent coordinates. The proof below tells us to produce the weak advantage there, before trying to exploit unused-coordinate matching. The latter is useful for worst-word correction, a separate question.

## 2. Finite statement

Write $n_+=\lceil\log_2(N+1)\rceil$. Fix $0<\eta<1$, two bit widths $v,h\ge 1$, and integers
$$
 k=\left\lceil\frac{2v}{\eta^2}\right\rceil,\quad
 l=\left\lceil\frac{2h}{\eta^2}\right\rceil,\quad
 r=\left\lceil\frac{2(v+h)}{\eta^2}\right\rceil,\quad
 t=\min\left(M,\left\lfloor\frac{Mkr}{\eta N}\right\rfloor\right).
$$
A public class of dictionaries is specified before choosing the matchings. One may choose a common index in at most $2^{L_0}$ ways. This specifies at most $2^L$ **subsets** of the Boolean cube at each B name $b$. At that name choose any $h$-bit measurement $Y_b$ provided every nonempty level set $\{X:Y_b(X)=y\}$ belongs to its dictionary. The partition, order, postprocessing and all choices can depend on the realized graph. There is no restriction on the complexity of evaluating predicates in the dictionary. For example allow all cosets given by $h$-row binary matrices ($L=(N+1)h$), circuits with $s$ bounded fan-in Boolean gates and $h$ output wires ($L=O((s+h)\log_2(N+s+2))$ including the output value), or arbitrarily large adaptive trees whose individual paths are short to describe. In the latter case record path tests and outcomes. No descriptions of other paths need be stored. The database and the requested index are not inputs to the choice of dictionary or measurements. The selected functions themselves can do data-dependent computation on the whole database. The actual B reply can be **any** function of the measurement and the name. It need not send the measurement. A can use any $v$-bit function $A_a(X)$ at each name.

Put
$$
 B_* = L_0+tL+M(k+l)(n_++1),\qquad
 c=k(h+1),\qquad f=l(c+1).
$$

**Theorem.** Except with probability at most
$$
                    2^{B_*}\exp(-\eta^2 NM/8)                     \tag{1}
$$
over $G$, the following implication holds *simultaneously* for all of those local functions and all edge-dependent decoders. If the matched experiment has mean signed advantage $g$, then on the independent-within-cells experiment there are deterministic local answers of $c$ and $f$ bits with mean signed advantage at least
$$
                       g-4\eta-2(k+l)/N.                         \tag{2}
$$
No name lengths change. Random server coins independent of user and inputs can be frozen jointly for at least the mean score, provided their fixed functions fall in the class. User decoder randomness does not improve the optimum. If the actual answer $B_b$ is only approximately explained by the measurement, subtract a further
$$
          \sqrt{2 M^{-1}\sum_b H(B_b\mid Y_b)}
$$
on the right, using deterministic representatives. The entropies are in bits. More generally, just subtract the *mean loss of optimal edge advantage* when using $Y$ in place of $B$ if this is smaller. The two roles may be interchanged. A union bound pays for that choice.

For example, take $v,h,1/g=N^{o(1)}$, $L\le N^{2-\delta}$, $L_0=N^{o(1)}M$, and $\eta=g/16$. The failure probability is at most $\exp(-N^{1-o(1)}M)$, and the conclusion in the exact measurement case has advantage at least $g/2$. If $v,h,1/g$ and $\log_2 M$ are each at most $2^{o((\log_2\log_2 N)^2)}$, the new four lengths and the inverse new advantage have that same bound. Applying [SIMULTANEOUS](SIMULTANEOUS.md) gives the same target scale even for worst-word, perfectly private, simultaneous and zero-error communication. No statement of polynomial runtime for that last conversion is intended.

## 3. An information test on individual edges

For any records $P,Q$ that are functions of $X$, write
$$
  W_i(P,Q)=\mathbb E|\mathbb E[(-1)^{X_i}\mid P,Q]|.
$$
This is exactly the best mean sign correlation at one edge, including nonlinear decoders. For any record $T$ we have
$$
\begin{split}
  0\le W_i(T,P)-W_i(T)&\le\sqrt{2I(X_i;P\mid T)},\\
  \sum_i W_i(T)^2&\le 2 H(T).                                      \tag{3}
\end{split}
$$
For the first, use the conditional triangle inequality on posterior means and then Pinsker for the two conditional Bernoulli laws. The squared difference of means is four times squared TV. Averaging and using $\ln 2\le 1$ gives the bound in bits. The second follows by using the empty record, independence of the $X_i$ and the chain rule. The additional approximation cost in (2) follows from (3) with $T=(A_a,Y_b),P=B_b$, then averaging using the uniform B marginal.

## 4. Learning the first bank from a small shared selection of the other

This part holds for **every fixed graph**. Use $Y_b$ instead of the B message. Start each A name $a$ with an empty record $C_a$. Mark an actual edge $e=(a,b,i)$ if
$$
               W_i(A_a,Y_b)-W_i(C_a,Y_b)>\eta.                   \tag{4}
$$
For the same two endpoints at most $r$ labels can be marked by (3), including in a multigraph. Inserting $(X_i,Y_b)$ into $C_a$ on any marked edge raises the potential $I(A_a;C_a)$ by more than $\eta^2/2$. Indeed, conditioning on $(C_a,Y_b)$, the additional availability of $A_a$ improves signed advantage by more than $\eta$. Thus
$$
 I(A_a; X_i,Y_b\mid C_a)\ge I(A_a; X_i\mid C_a,Y_b)>\eta^2/2.
$$
This permits at most $k$ insertions at that name despite completely arbitrary truth tables at A.

As long as more than $\eta NM$ edges are marked, some B name touches **more than $\eta N/r$ distinct A names** on marked edges. Select that B site and insert one marked pair at each such A name. Recompute the marks. There are at most $Mk$ local insertions in total. The number of distinct B sites ever selected is therefore at most $t$, allowing a site to be selected more than once. This entire selection is based on the distribution of all words, prior to the actual word. The A records now cost at most $c$ bits each. On average across the matched edges their loss is at most $2\eta$, since a fraction at most $\eta$ remain marked.

Replace the other side as well. At each B name start an empty $D_b$ and, while an incident label has
$$
              W_i(C_a,Y_b)-W_i(C_a,D_b)>\eta ,
$$
insert $(X_i,C_a)$ into $D_b$. Applying (3) to $I(Y_b;D_b)$ permits at most $l$ insertions per site. All the $C_a$ are frozen during this step. The new records with widths $c,f$ achieve mean score at least $g-3\eta$ on the matched graph. Each is a function of its **own name and the word** using only the selected B measurements and the specified training labels. The servers can evaluate each other's recorded instructions on their replica, with no access to the partner in the actual execution.

The key is the size of the description of all **cells through one word** after a few real edges of the graph have been exposed. Fix any $x$ for the moment. Record, in insertion order at each A site, the labels of its at most $k$ training edges. At each B site record the analogous list of at most $l$ labels. Pad with nulls. Expose only the matching entries at these addresses and colours, forward for A and inverse for B. These entries specify the partners without spending a bit per identifier. Record the common dictionary index and the set $\{X:Y_b(X)=Y_b(x)\}$ at just the distinct selected B sites in name order, padded to $t$. Each training edge also requires the bit $x_i$ at its label. The sets $\{X:C_a(X)=C_a(x)\}$ and $\{X:D_b(X)=D_b(x)\}$ are now completely determined by intersections, including these bit conditions. The total list and dictionary cost is $B_*$. In particular no truth table at A and no full list of $M$ chosen B functions has to be counted.

## 5. The remaining randomness

Fix any one of the $2^{B_*}$ possible strings **before** exposing entries. Inside any cell the exposed constraints are a fixed collection of images and preimages. Conditional on any consistent outcome, the remaining bijection on the unused names is uniform, independently across cells and colours. Ignore invalid descriptions. Write $P_a,Q_b$ for the two sets at $a,b$ reconstructed from that string and the exposed entries. The matrices of weights
$$
       w_i(a,b)=\left|\mathbb E[(-1)^{X_i}\mid X\in P_a\cap Q_b]\right|\in[0,1]
$$
are now fixed for this description (use zero for an empty intersection). In particular we do **not** condition the remaining law on the fact that the optimizer or training algorithm actually chose this string.

The product-cell mean $\mu$ of these weights is the expected score of a fresh unconditioned matching. Write $T$ for the sum of the $NM$ weights in the partially exposed matching when its remaining entries are filled in. Each revealed constraint can change the expected sum by at most two. Couple a uniform permutation to one conditioned to send a given input to a given output by swapping just that output into place. This produces the required uniform conditional distribution. Iterate on unused names. Thus
$$
         \mathbb E[T\mid\text{exposed}]\le NM\mu+2M(k+l).
$$
Now expose the rest one match at a time. For any two possible images in a step the same swap couples the completions, so the conditional expected totals differ by at most two. The bounded difference martingale inequality gives
$$
 \Pr\{T>NM(\mu+\eta)+2M(k+l)\mid\text{exposed}\}
                   \le \exp(-\eta^2 NM/8).
$$
This is uniform in the exposed data. Integrate and take the union bound on the **strings**, including training lists which may themselves be optimized after the graph is known. For a graph outside the exceptional event the comparison holds for the descriptions obtained at **every** $x$. For the fixed optimizer and its fixed training records, average these comparisons over uniform $x$. At each pair the average of $w_i(a,b)$ is exactly $W_i(C_a,D_b)$ by the definition of the two level sets. Thus the product score uses a genuine joint posterior decoder based on the records, not a decoder given $x$. The descriptions are only used to count possibilities. There is no union bound over $2^N$ databases. Together with the $3\eta$ loss above this proves (1)–(2).

The holding probability is meaningful also for distributions on completions with density at most $2^b$ times uniform, at an extra factor $2^b$ in (1), or a public collection of $2^b$ candidate partitions with random completion of each. A special, very low probability deterministic realization is not excluded.

## 6. Consequences and a diagnostic

**A. Random matching queries**. Take one cell of size $M$ for each colour, so the original experiments use one independent uniform permutation per label. In the product experiment, the joint request is independent of the target. Therefore, averaging (3) over a uniform pair gives
$$
             g\le 4\eta+2(k+l)/N +\sqrt{2(c+f)/N}                 \tag{5}
$$
except with probability (1), for every choice in the exact measurement class. This rules out even an inverse-subpolynomial mean advantage with subpolynomial widths and the above subquadratic description allowance on **one** side. For a *fixed positive* advantage, $L=O(Nh)$ and $L_0=O(M)$, there is a positive constant $\alpha$ such that with probability $1-\exp(-\Omega(NM))$ one must have
$$
                      (v+1)h(v+h+1)>\alpha N.                   \tag{6}
$$
Indeed set $\eta$ to one sixteenth of the desired advantage. If the opposite inequality holds, $c+f=O_\eta((v+1)h(v+h+1))$ and $t L=O_\eta(M(v+1)h(v+h+1))$. Moreover $v+h=O(\sqrt{N})$ in this range, so the cost of the training lists is $o(NM)$. Choose $\alpha$ sufficiently small in (1) and (5). This works over the polynomially many budgets in (6) by taking a union bound. In particular when B is sending $h$ ordinary parities or any postprocessing of $h$ of them, an arbitrary opposite role cannot keep both $v,h=o(N^{1/3})$. More generally this prices paths of $h$ adaptive binary parity tests however large their effective tree. If only the output of a very wide measurement is short, (6) prices that measurement width and need not be a download bound. If the B function itself uses $O(Nh/\log N)$ Boolean gates and sends $h$ bits, (6) is an actual download bound. In the subpolynomial-width consequence one can allow much larger circuits, even $N^{2-\delta}$ gates by adjusting $\delta$ in the description exponent.

**B. Ordinary lifts.** Fix one base permutation per label on $m_0$ endpoints on each side. Make $s$ copies of each endpoint, matching the corresponding sets of copies at random. Here $M=sm_0$. The product experiment can fix a single public alias for each vertex of the base graph: independently choose one copy for every A vertex and one for every B vertex. Expected score on the resulting protocol is the product score. Some such choice attains it. Thus a typical efficient-on-one-side lift does not improve the asymptotic target over the **original matching graph** even when both reply banks may change. The converted weak protocol needs only $\lceil\log_2 m_0\rceil$ bits per upload and $c,f$ answer bits. For target-dependent, overlapping cells the aliases need not admit this deterministic removal. There (2) concerns the full product experiment, not a smaller common quotient.

**C. Separation from the partner list test.** Let $M\ge N^4$. In a fixed graph take a uniform A site and two ordered, distinct, uniform labels $i,j$. Show only the two B names. For a random graph, with probability $1-O(N^2/M)$ over graph and experiment there is only one explanation $(a,i,j)$. Indeed the two B names coincide with probability $1/M$. Given their different values, an alternative at the *same* A site requires at least one of $N-2$ additional uniform images to hit one of them. At each other A site and ordered pair of distinct labels the probability of matching the observed pair is at most $(M-1)^{-2}$ by independence between labels, also conditional on the two revealed entries. The union bound proves the estimate. By Markov, typical fixed graphs pass this two-arm test even with list size one. They can nevertheless fail (5) by a polynomial factor. Conversely, an entirely fresh A site for each arm would not test the property in [BATCH](BATCH.md).

**D. Quantifiers.** These conclusions concern a public graph selected **once** for all databases. For (6) the four actual bit counts when B sends its measurements are $(\lceil\log_2 M\rceil,\lceil\log_2 M\rceil,v,h)$, the joint query can depend arbitrarily on the target through the matching, and the TV at each of the two honest servers is zero. The decoding rules can depend arbitrarily on the graph, label and both actual queries. The bound uses mean correctness without requiring a single all-word exact edge. Altering the actual edge law at each target by at most $\delta$ TV changes any signed score by at most $2\delta$, and whole-query TV between two targets at either role by at most $2\delta$ starting from these perfect marginals. Merely having small **marginal** TV does not ensure closeness of the joint laws.

For finite descriptions, optimal scoring and training can be done by evaluating all $2^N$ words and optimizing over the finite choices. The new answers evaluate the selected measurement functions at the supplied word, at most $k$ per A record and $kl$ per B record. The client can use public decoding tables. There is no assumption about efficient design, storage of the graph or user preprocessing of the database. The concentration proof does not cover unconstrained truth tables **at both ends**. The cost $tL$ could then be exponential in $N$. Nor does it rule out deliberately correlated lifts, repeated use of an optimized permutation, or adaptive protocols.
