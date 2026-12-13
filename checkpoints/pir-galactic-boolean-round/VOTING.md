# Majority trees for the two local evaluations

A cancellation-free support test for the following formulas gives a small real PIR instance. The same test has an obstruction even with no bound on tree height, arity of the majority gates, amount of reuse of a queried value, preprocessing or client work. Here "cancellation-free" means **checking each occurrence before collecting equal terms**. The polynomial identity itself uses characteristic-two cancellations.

## 1. A format for an actual protocol

Use an odd cyclic group of size $M$ for the index set, and write its frequency group $G=\mathbb Z/M\mathbb Z$ additively. Let $K$ be a binary field containing a primitive $M$-th root $\omega$, for example of degree $\operatorname{ord}_M(2)$ over $\mathbb F_2$ for $M>1$. Use $\chi_t(x)=\omega^{tx}$. Fix two nonempty frequency dictionaries $E,H$. Write $U^*=\bigcup_{i\ge0}2^i U$.

For each desired frequency $t$ seek a polynomial $P_t(Z_e:e\in E)$ such that

* $P_t(Z)+P_t({\bf1}+Z)=1$ identically over $K$,
* for every surviving monomial $Z^\alpha$, $t-\sum_e \alpha_e e\in H$.

For the protocol alone it suffices to check the second condition **after** cancellation. Let $T$ be the set of frequencies handled. If $T=G$ there is a zero-error perfectly private protocol for $M$ arbitrary bits, with upload and download widths
$$
                          (|E^*|,|E^*|,|H^*|,|H^*|).              \tag{1}
$$
Even a partial set $T$ gives a protocol for $|T|$ bits by restricting to $|T|$ independent rows of the matrix $(\chi_t(x))_{x\in G,t\in T}$. For prescribed bits solve the resulting system over $K$ for the database coefficients $c_t$. This extension need not be binary outside the chosen rows. The matrix has full column rank by character orthogonality. For all rows use $c_t=\sum_x X_x\omega^{-tx}$, since $M=1$ as a field element.

Here is the bit-level implementation. Choose a uniform $Q$ with $Q_{2e}=Q_e^2$ on $E^*$. An orbit of length $l$ uses one element of $\mathbb F_{2^l}$, hence exactly $l$ independent fair bits. Server A gets $Q$ and B gets $Q+(\chi_e(x))_{e\in E^*}$. This is a translation of the same finite space, so the two complete views at every fixed database have the required individual independence. On receipt of $R$ each server forms
$$
       B_h(R)=\sum_{\substack{t,\alpha\\t-\sum \alpha_e e=h}}
                         c_t[Z^\alpha]P_t\ R^\alpha .
$$
Take a binary linear functional $\rho:K\to\mathbb F_2$ with $\rho(1)=1$. For an orbit of $h$ of length $l$, send the $l$ values of
$$
              v\longmapsto\rho\left(\sum_{i=0}^{l-1}
                             v^{2^i}B_{2^i h}(R)\right)
$$
on a public binary basis of $\mathbb F_{2^l}$, with missing $B$ entries zero. The client evaluates at $v=\chi_h(x)$ and adds the bits from both sides and all orbits. In the field before projection, each frequency contributes
$$
 c_t\chi_t(x)\big(P_t((Q_e/\chi_e(x))_e)
            +P_t((Q_e/\chi_e(x)+1)_e)\big)=c_t\chi_t(x).
$$
This proves (1). All basis conversions are public. Preprocessing may include solving the interpolation system and caching $2^{|E^*|}|H^*|$ answer bits per server. Alternatively evaluate on demand, with work proportional to the expanded formulas times the cost of monomial and field operations, in addition to interpolation. No part of the prescribed table is furnished to the client. This uses the frequency method of [SINGER](SINGER.md) and [NECKLACE](NECKLACE.md), with a different certificate for the available frequencies.

## 2. Composable gates

Use variables as leaves, allowing repeats. A gate with $2r-1$ inputs, $r=2^j$, $j\ge1$, returns their elementary symmetric polynomial of degree $r$. On binary inputs this is majority, since $\binom wr$ is odd exactly when $w\ge r$ in the range $0\le w\le2r-1$. Its formal polynomial changes by one when all inputs change by one: the coefficient of a fixed size-$i$ subset in the translated polynomial is $\binom{2r-1-i}{r-i}$, odd at $i=0,r$ and even for $0<i<r$. For the last assertion the binary addition of $r-i$ and $r-1$ has a carry. This works **as a polynomial identity**, including at nonbinary leaves.

Also allow a gate on an odd cycle of length $2g'+1\ge3$ which returns $\sum_i z_i z_{i+1}$, with cyclic subscripts. Each linear term appears twice under translation and the constant changes by one. The triangle is ternary majority. Every such formula, even with shared subformulas expanded as a tree, passes the first test of Section 1.

Associate to each node its set $D$ of formal weights. A leaf $e$ has set $\{e\}$. At a majority node take the union over all choices of $r$ distinct children of the sum of their sets. At a cycle node take the union of sums for adjacent children. No term is deleted, even if it occurs repeatedly. We accept a formula for $t$ if
$$
                                  D\subset t-H                   \tag{2}
$$
at the root. This suffices for the second test of Section 1.

## 3. An exact small instance

Take $M=63$,
$$
 E=\{1,2,4,8,9,16,18,32,36\},\qquad
 H=\{3,6,9,12,18,21,24,33,36,42,48\}.
$$
Both are closed under doubling. Leaves handle 56 frequencies by $E+H$. Ternary majority of $9,18,36$ adds frequency zero. Exhausting all single ternary gates with repeated leaves leaves out just the orbit of $31$. Write $V$ for ternary majority. The tree
$$
                  V(Z_2,Z_8,V(Z_1,Z_4,Z_{16}))
$$
has weight set $\{7,10,13,19,22,25,28\}$ contained in $31-H$. Double every subscript to handle the rest of that orbit. Alternatively the **single** seven-input gate with indices $1,1,1,4,4,4,16$ has exactly this weight set. The height-one separation concerns ternary gates only.

The [script](voting.py) uses $\mathbb F_2[z]/(z^6+z+1)$, checks the generator's order and uses the constant polynomial-basis coefficient for $\rho$. For each response bit it computes a 63-bit row of coefficients on all database basis vectors. It verifies all $63\cdot512\cdot63=2,032,128$ scalar decodes, and every query permutation. Thus there are exactly 9 bits per upload and 11 bits per download, total **40**, no failure or tail. The server lookup version needs 5,632 database-dependent bits per server. This is a test of the formulas, with no asymptotic claim.

## 4. An obstruction independent of height

Let $g\ge1$ bound $(\text{cycle length}-1)/2$ at cycle gates. **There is no arity bound for the majority gates.** Put $h=|H|$ and $L=\lfloor\log_{3/2} h\rfloor$. If $T$ is the set of all targets admitting (2), using arbitrary finite trees with those gates, then
$$
           |T|\ \le\ |E^*|\, h^{\,3+2g(L+1)}.                    \tag{3}
$$
In particular for majority gates alone take $g=1$. If $N$ distinct frequencies are to be used, the dictionary cost in (1) then satisfies $\log_2 C=\Omega(\sqrt{\log_2 N})$, already much worse than the known unrestricted upper bound. The argument concerns these particular dictionaries and the pre-cancellation test, and does not rule out compressions in a different representation.

Here and below $kU$ as a dilation means $\{ku:u\in U\}$ and $U+V$ means a set of pairwise sums. We will need the following elementary small-sum fact. If $A+B\subset D$ and $|A|,|B|>2|D|/3$, then
$$
                A-A=B-B=K_0\quad\text{is a subgroup}.             \tag{4}
$$
Indeed for $x\in A-A$ two translates of $B$ in $D$ show $|B\cap(B+x)|\ge 2|B|-|D|>|B|/2$. Thus $A-A\subset B-B$, and exchanging $A,B$ gives equality. For $x,y\in A-A$ the two indicated large subsets of $B$ intersect, so $x-y\in B-B$. This proves (4), a special small-doubling observation for which no general sumset theorem is needed.

**Descent step.** For any non-leaf set $D$ choose two nonempty sets $A,B$ with
$$
                 A+B\subset D,\qquad
                 b-a\in\underbrace{(D-D)+\cdots+(D-D)}_{g}
                      \quad(a\in A,\ b\in B).                   \tag{5}
$$
They will be weight sets of simpler trees. In particular $A-A,B-B\subset D-D$.

* At a cycle gate take adjacent child sets. Fix representatives around the cycle with $a,b$ at these two consecutive vertices. If the consecutive sums starting at $(a,b)$ are $s_0,s_1,\ldots,s_{2g'}$, then $b-a=s_1-s_2+\cdots+s_{2g'-1}-s_{2g'}$. Pad with zero differences.
* At a majority gate partition all but one of the $2r-1$ children into two groups of $r-1$. For each group use the threshold-$r/2$ majority node on that group, using just the child when $r=2$. Their formal weight sets are $A,B$. Each pair of choices uses disjoint sets of $r/2$ children and therefore $a+b\in D$. Choose the **same** $r/2$ further children outside that pair, possible because there are $r-1$ left. Filling them identically gives two elements of $D$ differing by $b-a$. This also works for repeated labels, since formal occurrences are retained.

The artificial nodes in the second case have strictly smaller syntax trees. Choose the smaller of $A,B$, say $A$, and descend. If the chosen node is to return $a\in A$, the parent can return $a+b=2a+(b-a)$. Thus the doubled child value only needs the adjustment in (5), irrespective of the size of a majority gate.

**Counting.** Fix a target and a witness, with root set $D_0$. Follow the smaller child choices above. Before the first step where both child sizes exceed $2|D|/3$ there are at most $L$ descent steps, since $|D_0|\le h$. In the exceptional step, (4) applies. All **further** adjustments at deeper steps belong to this one subgroup $K_0\subset D_0-D_0$ because difference sets only shrink under descent. Thus all of these further adjustments, including their powers of two, sum to one element of $D_0-D_0$. The exceptional step itself still pays (5). This explains why a bound on the number of gates or on the length of a chain of equal-sized sets is unnecessary.

Choose representatives from the final leaf upwards. Since $D_0-D_0\subset H-H$, the target can be written as a sum of

1. a single element of $E^*$, from doubling the leaf as many times as necessary,
2. one element of $H$ to move from a root value to the target,
3. one element of $H-H$ for the merged subgroup term,
4. for each $0\le i\le L$, a sum of $g$ elements of the dilation $2^i(H-H)$.

Unused terms can be zero. This proves (3). The same proof works for frequency groups that are finite abelian groups of odd order, using their dual index groups.

## 5. Limits and reproduction

If terms are allowed to cancel **before** the support test, the containment $A+B\subset D$ at the required nodes may be lost. For example, $V(Z_1,Z_1,Z_2)=Z_1^2$ in characteristic two. Its formal sum set includes $1+2$ even though no such term survives. Large odd cycles introduce a different possible loss in (5). Neither issue is absorbed into (3). The zeros of the complete linear system in [SINGER](SINGER.md) are not characterized by majority trees.

Run `python3 -B voting.py | diff -u voting.log -`. The [output](voting.log) also tests the formal flip coefficients up to threshold 512, and (4) on all nonempty pairs of subsets in cyclic groups of orders 5, 6 and 8. No external data are needed.
