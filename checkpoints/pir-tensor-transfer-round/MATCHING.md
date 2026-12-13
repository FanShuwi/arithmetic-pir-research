# Turning a fraction of certified pairs into perfect two-server PIR

This is a change of protocol. It permits arbitrary answers and reconstructions. A certificate is a **decoding rule for every database on the specified pair**, not an indication of high average success at that pair. The proof uses neither erasure advice from a server nor a test on the unknown bit. The [literature comparison](PRIOR.md) distinguishes both directions of the usual smooth-code correspondence.

## 1. Statement

There are $N$ requested bits, two noncolluding servers, one simultaneous round, and no database-dependent advice. The two public dictionaries have at most $m_s=2^{u_s}$ names each, each specifying an arbitrary fixed function from databases to $v_s$ bits. The codes on the two sides need not agree. Fix common upper marginal laws $\pi_A,\pi_B$. For target $i$, assume a subprobability $\mu_i$ on pairs with a rule correct on all databases, of mass at least $\delta>0$, satisfying
$$
        \mu_i^A\le\pi_A,\qquad \mu_i^B\le\pi_B
$$
pointwise. Multiple decoding rules on a pair do not cost multiple names. The rules and their proofs of correctness can be supplied as part of the protocol design.

**Theorem.** Perfect privacy of each complete server view and zero error on **every** fair-bit string are possible. Each physical reply is the concatenation of a public list of ordinary replies fixed by that server's physical request. Only one entry per server needs to be read for each retrieval. With
$$
    D=2^{\lceil\log_2(2^{15}\ln(4N)/\delta)\rceil},\qquad
    b_s=\min(D,2m_s),\qquad k_s=\log_2(2m_s/b_s),
$$
the four worst lengths, uploads first, are at most
$$
                  (k_A,\ k_B,\ 25 b_Av_A,\ b_Bv_B) .                \tag{1}
$$
Interchanging A and B is allowed. In particular neither upload has to increase. A stronger asymmetric form holds if $\delta\ge 1-1/(65536N^2)$. The lengths can be taken to be
$$
                        (u_A+4,\ u_B,\ 175v_A,\ v_B).               \tag{2}
$$
Here B's query and answer alphabets and its actual reply algorithm are unchanged. The constants are loose. The comparison in (2) is for high certified success and includes $\delta\ge1-N^{-5}$ for sufficiently large $N$. In (1) the fair seed length is $\max(k_A,k_B)$. Both constructions are nonuniform with no bound on local computation.

A simultaneous statistically private scheme with a seed event of probability at least $\gamma$ at each target on which every input decodes correctly suffices with $\delta=\gamma-\zeta_A-\zeta_B>0$. Take $\pi_s$ from fixed reference targets. Proportionally trim first the excessive A mass and then the excessive B mass. At each step the lost mass is at most the corresponding TV distance, since the subdistribution before trimming is dominated by the true distribution for the target. This covers certified erasures on the **seed**, not erasures depending on the unknown database. A lower bound on the uniform average over targets of certified mass $\delta$ gives at least $\delta N/2$ targets with mass at least $\delta/2$; other bits can be padded publicly. On a full cube with a uniform advantage and a linear measurement model one can sometimes create the prerequisite certificates by a separate argument.

## 2. A packet lemma

For two collections of bins, let there be $K$ on one side and $H$ on the other, both powers of two. Each bin is a list of original names. A nonnegative flow supported on bin pairs that contain a certified pair for target $i$ has the sum of entries in each row in $[.85\lambda/K,1.05\lambda/K]$ and each column in $[.85\lambda/H,1.05\lambda/H]$, with any $\lambda>0$. These bounds may also be replaced by $[.90,1.10]$ times the respective base scales. Only the ratio of the endpoints being less than $3/2$ matters. The flow can change at each target.

Augment only the first side. There is one fixed directed graph on the $K$ bins given by the identity and 24 permutations such that any set $S$ of at most half the bins, in either direction, has at least $3|S|/2$ neighbours. Indeed take independent uniform permutations. For $s=|S|\ge1$, $x=s/K\le1/2$, $t=\lfloor3s/2\rfloor$, failure in one direction at size $s$ has probability at most
$$
 \binom Ks\binom Kt(t/K)^{24s}\le
 \left[(\mathrm e/x)^{5/2}(3x/2)^{24}\right]^s .
$$
For the reverse direction the inverse permutations have the same law. The bracket increases up to $x=1/2$, where it is below $1/10$ (even $\mathrm e<3$ suffices). Summing the two geometric series gives less than 1. For $K=1$ use repeated identity.

For a first-side request $z$ send all ordinary answers in its out-neighbour bins $\Gamma(z)$. For a second-side request send just the answers in that bin. In the new relation between requests, a first-side set $S$ of fraction $x\le1/2$ reaches at least fraction $x$ on the second side. Indeed the original flow out of $\Gamma(S)$ must fit on those second bins, and $(3/2)$ times the minimum load factor exceeds the maximum. For $x>1/2$, put $U=[K]\setminus \Gamma(S)$. By identity, $|U|\le K(1-x)$, and by reverse expansion $|U|\le (2/3)K(1-x)$. The second bins **not** reached must draw all their flow from $U$, so their fraction is at most $1-x$. The argument requires no relation between the flows for different targets.

Copy each bin on the smaller side equally often so both sides have $M=\max(K,H)$ slots. Any set of copies represents at least its own fraction of distinct bins on that side, with the obvious interpretation for the side without copies. The fractional neighbourhood test just proved gives Hall's condition from the first side. Fix one perfect matching per target. Sample one uniform first-side slot with $\log_2 M$ bits, use its matched slot across, and send only the two bin names. This makes each marginal uniform on its bins, although individual ordinary names inside the bins can be very nonuniform. The decoder, knowing the matching and the bins, chooses a certified pair and its rule. Request selection and reply computation are independent of whether a particular database happens to be easy. At a fixed database the server sees its own query and the corresponding entire deterministic reply, so its full view has pairwise TV zero. There is no failure event, public online randomness or omitted communication.

## 3. Balanced packets of size independent of upload length

First make all $\mu_i$ have mass exactly $\delta$ by scaling. At each side use $M_s=2m_s$ slots, giving every positive-probability name $q$ at least $\lceil m_s\pi_s(q)\rceil$ copies; round up first and give spare copies to positive names. In each flow split proportionally between all copies of a name, independently on the sides. In units of $1/M_s$, each slot has weights in $[0,2]$ for $N$ targets, with mean $\delta$ in each coordinate.

At each side partition the slots into bins of $b_s$ slots so that the average in **each** bin and target lies in $[.90\delta,1.10\delta]$. If the whole side is a single bin there is nothing to do. Otherwise bisect recursively. At a node with $2l$ slots, arbitrarily pair them, and pick independently by a fair coin which of each pair goes to the first daughter. For a target with parent mean $\mu\ge\delta/2$, set
$$
                    \alpha_l=\sqrt{12\ln(4N)/(l\delta)} .
$$
By the multiplicative Chernoff bounds for independent variables divided by 2 to place them in $[0,1]$, either daughter's average differs from $\mu$ by more than $\alpha_l\mu$ with probability at most $2\exp(-\alpha_l^2l\mu/6)\le1/(2N)$. The two absolute deviations are equal. Thus one split works simultaneously for all $N$ targets. On any root-to-leaf path
$$
            \sum_l\alpha_l\le\frac{\sqrt{12/2^{15}}}{1-2^{-1/2}}<.07 .
$$
The products of $1\pm\alpha_l$ are therefore between $.90$ and $1.10$, justifying the mean hypothesis at every level. Choose each successful split **at its own node**. There is no union bound over the number of queries. The two sides can be partitioned separately. Aggregate the split flows, use §2 with $\lambda=\delta$, and pad the lists as needed. This proves (1).

## 4. Keeping a whole side unbundled for small erasure

Keep the $\mu_i$ as supplied and put $\tau=1/(65536N^2)$. Discard on side B any positive name $q$ whose reference weight is below $1/(4096 N m_B)$ or whose load $\mu_i^B(q)$ falls below $(31/32)\pi_B(q)$ at **any** target. Include zero-weight names in the discard. The total B reference mass discarded is at most
$$
             \kappa=1/(4096N)+32N\tau<1/(1024N).
$$
Restrict all flows to the remaining B names. For A the set of names with load at least $(31/32)\pi_A$ at all targets now has reference mass at least $1-32N(\tau+\kappa)>.968$ by another union bound. Call these names eligible. No A names have yet been deleted.

Create $K=16m_A$ first bins. Allocate one piece of reference mass $.90/K$ from an eligible name to each bin. This is possible because
$$
 \sum_{\rm eligible}\lfloor\pi_A(q)K/.90\rfloor\ge .968 K/.90-m_A>K .
$$
Split **all** remaining A reference weights into pieces of size at most $.02/K$. There are at most $5K+m_A\le6K$ such pieces, since the remaining total is $.10$. Put up to six pieces in each bin, in any order. A name may have pieces in many bins. Split the flows in proportion to these reference pieces. Each A bin has load at least $.90(31/32)/K$ and at most $1.02/K$ for each target.

Use
$$
                  H=m_B\,2^{\lceil\log_2(2^{17}N)\rceil}
$$
second bins. Assign them singly to retained B names by rounding $H$ times the normalized retained B reference law, with errors less than one and sum $H$. Each positive number to round is at least 32. The resulting law relative to the original B reference on retained names is between $31/32$ and $(33/32)/(1-\kappa)\le1.04$. Split the surviving flow at each B name equally among its bins. Thus their loads are at least $(31/32)/(1.04H)$ and at most $32/(31H)$. Apply §2 with $\lambda=1$. The client keeps B's bin number locally and sends the name in the bin. This proves (2), with $\log_2\max(K,H)$ fair bits. If several bins for B send the same name they still induce identical responses.

## 5. Uses, costs and a lower test for the packet approach

The table of ordinary target-specific decoders can be found by enumerating inputs and checking whether the pair of symbols determines the requested bit. This alone can take time exponential in $N$. The flows, if not supplied, can be searched with finite linear programming at rational feasible parameters. Everything in (1) or (2) after the flows are supplied is finite: one can search for successful bisections, count neighbours of all subsets for the graph, and use bipartite matching on the copied bins. The first two searches may be exponential even in the number of slots. Public tables can store the two packet lists at each name, $N$ matchings with $M$ entries each, and indices of certified pairs and original decoding rules. Only database-independent material is public. Online, the user can sample and perform table lookup, the servers can run the indicated ordinary algorithms once per slot in their packets, and no message encodes their computation times or the unused names. There is no polynomial-time generation assertion.

* Applied after [THRESHOLDS §3](THRESHOLDS.md), (1) turns its certified mass on the retained subdatabase into **zero** error rather than a negative power erasure. Compared with repetition for high confidence this avoids multiplying uploads by $\Theta(\log N)$, and gives a perfect protocol even at actual finite lengths. The two answers then remain linear because they are just concatenated. The same applies to other results giving dominated mass on universal certificates, including [ONEQUAD §4](../pir-galactic-boolean-round/ONEQUAD.md).
* For any additive or arbitrary answer code, a two-query perfectly correct smooth decoder of smoothness $c$ gives such mass of order $1/c$ under uniform reference capacities by scaling. A list of $\Omega(M)$ disjoint correct pairs per target among $M$ coordinates suffices as well, by using two copies of the dictionary. This gives one two-server protocol without the need to make the original answer per coordinate depend on which partner was selected. Conversely a simultaneous protocol with all pairs certified already gives the hypothesis at $\delta=1$. The packet conversion is not a compiler preserving binary **answer alphabets**.
* The $\log N$ dependence at constant $\delta$ is necessary for the general method which insists on selecting one of the **given** certified pairs inside each packet. Use $2t$ raw A slots and one label for each $t$-subset. For that label the supplied pairs are the identity pairs on the subset with mass $1/(2t)$ apiece. Thus $\delta=1/2$ and both upper marginals are uniform. Every positive A packet must intersect every $t$-subset and so has size at least $t+1=\Omega(\log N)$. For a realization with no hidden database randomness, let A give all bits whose labels contain its slot and B a constant. Then the full decodable relation is enlarged to include all B slots but the required A hitting number is unchanged. This tests the packet method, not arbitrary changes to the answers.
