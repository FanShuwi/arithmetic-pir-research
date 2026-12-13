# Sending a program to the user before the private lookup

The model is ordinary bit PIR. Each of two noncommunicating servers holds the entire database $X$. Write $n=\lceil\log_2 N\rceil$ and $f_X(i)=X_i$ on the valid $n$-bit addresses, padding with zeros. There are no secret keys or initial hints, no computational privacy, and no assumption of privacy against the user. Messages and traffic rules are public. All local preprocessing is allowed and its cost must be reported separately. See [PRIOR](PRIOR.md) for the relevant comparisons.

## A universal two-contact protocol from shared-randomness encodings

Consider a decomposable randomized encoding (DRE) of the $(n+1)$-bit function
$$
                         f_X(i)\oplus b .
$$
The objects needed at the servers are a joint law of pairs of labels $(L_{j,0},L_{j,1})$, one pair for each input position, and a deterministic decoder $D_X$ of the selected labels. Both may depend arbitrarily on $X$. Each label for position $j$ takes $s_j$ bits, $s=\sum_j s_j$. Assume that on each fixed input the selected transcript has error at most $\epsilon$ for $D_X$ and that any two inputs **of equal output** have selected transcripts at TV distance at most $\eta$. If distances are measured to common reference laws use twice that distance in place of $\eta$.

1. Server A takes a fresh independent fair bit $b$ and one sample of the **entire joint law**. It sends both labels for each of the $n$ address bits, the single label $L_{n+1,b}$ and $b$ itself to the client. No first request is needed.
2. The client submits the selected labels, including the last label but omitting $b$, to B. B returns $D_X$ on this tuple. The client XORs it with $b$.

The bit counts $(U_A,U_B,V_A,V_B)$ are
$$
                  (0,s,2s-s_{n+1}+1,1).                           \tag{1}
$$
The second request is adaptive. A's complete view is target independent. For a fixed $X$ and two targets pair the two values of $b$ so the output of the masked function agrees. This is a coupling of two **uniform bits**, so B's complete view including its answer differs by at most $\eta$ in TV. The worst-case bit error for each database and target is at most $\epsilon$ by averaging over $b$. One cannot encode $f_X$ and then merely flip the bit **after** the selected labels were exposed to B. The two output classes can have disjoint supports.

A can evaluate both alternatives using the same randomness, at most doubling the per-owner work, and B can use the original decoder. The client copies $O(s)$ bits. This construction needs no prefix bijection and no linear decoder. Any finite rational joint law can be sampled exactly with expected finite fair-bit time by rejection, with the same fixed traffic. With a worst-case cap, replacing the law on $M$ atoms by the reduction of a uniform $h$-bit integer according to rounded cumulative probabilities changes it by at most $M/2^h$ in TV. Alternatively sample integer weights by reducing the random integer modulo their total $W$, losing at most $W/2^h$. The TV bound per server increases by at most twice the sampling error and retrieval error by at most the sampling error. Rounding supported probabilities using successive cumulative floors never creates new support, so it preserves zero error. The cost of computing a law can be prohibitive. The general transfer does not give efficient generation from a nonuniform existence assertion. With [BPP Theorems 1 and 12, §6](https://arxiv.org/pdf/2612.15483v1) as the source, the work is polynomial in $N$ and the log communication stays $O((\log n)^2)$, with no gain over their direct simultaneous PIR.

A partition of the address into symbols of $r_j$ bits also works with all $2^{r_j}$ alternatives transmitted at A. This changes the cost by at most $2^{\max r_j}$, so symbols of length $o((\log n)^2)$ do not by themselves spoil a putative $\log C=o((\log n)^2)$ bound.

## Converse for an affine choice by the client

Suppose A sends a plan $H$ sampled independently of the requested address, the client computes $z=P_H(i)$ of $u$ bits, B replies by one arbitrary bit $D_X(z)$, and the client XORs it with $Q_H(i)$. Local client randomness independent of $i$ may be included in $H$. For fixed $X$ suppose B's view is $\eta$-private and the error is at most $\epsilon$ on every address. The distribution of
$$
                          (P_H(i),Q_H(i))
$$
is within TV $\epsilon$ of $(P_H(i),f_X(i)\oplus D_X(P_H(i)))$. Thus on two addresses of the same value these pairs have TV distance at most $2\epsilon+\eta$, and the decoder $D_X(z)\oplus q$ has error at most $\epsilon$. This part is a randomized encoding, with no decomposability conclusion yet.

If both $P_H$ and $Q_H$ are affine in the address bits for every fixed plan, write the pair as $a_0+\sum_{j=1}^n a_j i_j$ over the binary field. Independently choose uniform additive pads $r_1,\ldots,r_n$ summing to zero. At owner $j$ use labels $r_j+a_j i_j+[j=1]a_0$. Conditional on the pair the tuple is uniform on its sum fibre, so **all** the preceding probabilities are preserved. This gives a statistical DRE of length $n(u+1)$. The conclusion extends to arbitrary public Boolean features in place of the bits as a promise problem on their image. It does not convert a feature to a separate owner for each of its underlying bits.

In particular the worst-case scale $\log C=o((\log n)^2)$ for perfect protocols of this affine-choice type is equivalent to the corresponding communication question for perfect DRE on arbitrary Boolean functions. In (1) both the user's selection and the output pad are affine given the plan. In the converse the encoders can sample a plan locally because they know the function and the user algorithm. No computational equivalence is asserted. More generally a family with nonuniform rational choices can be turned into a common exhaustive algorithm at prescribed finite sizes by enumerating the finite decoders and checking the linear probability constraints. This may require very large time and storage. There is no equivalence here for general adaptive PIR.

## Positive finite check and an upper-bound candidate

Let $G$ act by permutations on each alphabet $\Omega_j$. Select two marked letters $v_{j,0},v_{j,1}$ in each. Suppose the orbit relation on the marked transversals $(v_{j,x_j})_j$ is exactly equality of the output of a function $f$. This is enough for a perfect DRE. Use a single uniform element $g$ of $G$ and the two alternatives $g v_{j,b}$ at owner $j$. The conditional distribution is uniform on the orbit. No requirement to extend other partial maps or preserve structure outside these orbits is imposed. Conversely the uniform-action implementation with perfect privacy and exact decoding requires precisely this relation. In fact if pairwise TV is $<1$ for equal outputs the orbit must be common, and if correctness error is $<1/2$ for unequal outputs, a common orbit is impossible. This latter assertion uses the **uniform** action law.

For calibration use the eight-element group of upper unitriangular binary $3$ by $3$ matrices. For $A(x)=I+xE_{12}$, $B(y)=I+yE_{23}$ and $Z=I+E_{13}$,
$$
                     A(x) B(y) A(x) B(y)=Z^{xy}.
$$
Inserting $Z^b$ and hiding the four intermediate states by independent uniform group elements gives a DRE for $xy\oplus b$. In fact all sixteen two-input truth tables work by adding the constant and the two linear terms to the first two gates, multiplying the $x$-input of the commutator by the quadratic coefficient. For a fixed tuple of unmasked gates with product $Z^c$, the masked tuple is uniform among all tuples with that product, as one reconstructs each successive mask from a prefix. The underlying coordinate action on the alternatives is a permutation. This is a calibration of the standard branching-program method of Kilian, not an improvement for general databases. [routing_check.py](routing_check.py) checks all coins and full views, with the failed late pad as a control.

The issue for scaling up is whether very large permutation groups can encode an arbitrary truth table in these **two** orbits at small bit cost. The order of the group alone is not communication. [TRANSVERSALS](TRANSVERSALS.md) treats the marked orbit test. [NEIGHBOURS](NEIGHBOURS.md) applies even without a group or an XOR decoder, under a restriction on the possible changes to actual requests.
