# A negative result for arbitrary fixed-increment scalar cyclic bucket scores

Suppose a single score in Z/m is prescribed for every address and record, the same score at both roles, and its change on each target translation is independent of the address. The columns may depend arbitrarily on *all* monomials, including the overlapping ones. At each endpoint allow the entire vector of database sums in the score buckets, followed by any query-dependent operation, and allow arbitrary joint decoding. One can refine the buckets by an arbitrary fixed target-independent public H-valued hash of the label, where H below denotes its number of values. No restriction on the size of the hash's Boolean circuit is needed. This theorem concerns unweighted bucket sums. The accompanying HAMMING.md handles extra, possibly dense column weights for the more specific weighted-Hamming score. Arbitrary query-dependent integer row banks are open.

Write m=2^ell. For any such successful scalar score on the genuine moment torus with N labels and r moment coordinates one must have

    N ≤ H product_{j=1}^ell 2(r(8·2^{3j}+2)+2).

In particular log₂(N/H)=O(ell log₂(r+1)+ell²). When m is the smallest power of two above r and log₂ r=O(a²), the right side is O(a⁴), whereas log₂ N is of order 2^a. Thus even taking a bounded-budget fixed hash cannot enable this independent-of-address shift rule to recover from its scalar score buckets on every true edge. The obstruction is an integer data vector with target coefficient one and vanishing complete bucket sums at both endpoints; the very same two databases (the vector and zero, reduced in the native field) contradict all finite fields.

## Reduction to an abstract integer matrix

The directions v(1_B), B in the downward closure Δ, give a unit-triangular Boolean zeta matrix in containment order. Hence they generate (Z/m)^r. For fixed z, the displacement being independent of x implies S_x(z)−S_0(z) is a homomorphism: follow a generator path and telescope, using the assumed single-valued function to respect every relation. It follows that S_x(z)=b_z+x·f_z, where f_z is an arbitrary vector over Z/m. Choose integer lifts and put B_{iz}=v(i)·f_z over Z, of rational rank at most r. Restrict both target and database indices to a largest single public hash class J, of size at least N/H. For t in (Z/m)^J, take the *legal* address x=sum_{j in J}t_j v(j). Translating t by the standard vector e_i translates x by v(i). Thus every following edge is genuine. Duplicates of x cause no issue; no lower bound uses a query outside the support. The bin of z in J is

    b_z + sum_{j in J} t_j B_{jz} mod m.

We prove the product bound for this abstract model for every square integer B indexed by J with rational rank ≤r, and for all integer b_z, with no monomial assumption needed after this step. At modulus one, two distinct retained labels give parallel edges with identical buckets, and their difference gives the desired witness. Thus success requires |J|≤1 there.

## The many-pattern branch

At a current modulus M=2^h>1, take the different nonzero vectors B_{J,z} mod 2; let K be their number and T=8M³+2. A subset of at most r of the actual target rows determines all such patterns, since rank_F2 B≤rank_Q B≤r for this integer matrix. If K>1+rT, some one of those target rows i has more than T distinct nonzero patterns of each parity. Indeed otherwise discard at most T minority patterns for each selected row. The remaining patterns agree on all determining rows, so at most one remains. For each of the two parity classes choose one column per distinct pattern, excluding the target column if selected. In each class there is a single exact displacement d mod M with at least T/M>8M² such distinct off-target columns. The two selected residues d_0,d_1 have opposite parity.

Take t uniform in (Z/M)^J. For each of the two groups, the left bins of its selected columns are pairwise independent uniform residues. A nonzero pattern gives a unit coefficient. Two different nonzero binary patterns are independent over F₂, so a 2-by-2 minor is odd. It is a unit mod M, giving joint surjectivity and therefore uniformity even after the fixed b offsets are added. For k independent-in-pairs hits, the number in a fixed bin has mean k/M and variance at most k/M. By Chebyshev, the chance of a missing specified bin is at most M/k. A union bound over both groups and all M left bins is less than one. Fix one legal t for which all these bins occur.

View an actual off-target column as its edge from a left bin to its right bin. These edges include, over the full cyclic group, every edge of both matchings j→j+d_0 and j→j+d_1. Their union is connected, because d_1−d_0 is odd and generates Z/M. Choose a simple path of true off-target columns from the target's left bin to the target's right bin. Its odd number of edges can include a single parallel copy. Giving the target weight 1 and the path alternating weights −1,+1,...,−1 makes *each* left and right bucket sum zero over Z. The indices used in the path are distinct. No choice of decoder can distinguish these data from zero.

## Descent at a small number of patterns

Otherwise the number of patterns including zero is at most rT+2. Refine the classes by b_z mod 2. Some nonempty J' has size at least |J|/[2(rT+2)]. Pick z_0 in J'. Subtract its score from the bin numbering, separately at each endpoint, and restrict targets and database to J'. The integer offset and matrix of the smaller model are

    b'_z=(b_z−b_{z_0})/2,
    B'_{jz}=(B_{jz}−B_{jz_0})/2,       j,z in J'.

These are actual integers. Form them on the original lifts, never by first taking unrelated entrywise residue representatives of B. Column subtraction, restriction and rational division by the scalar two cannot increase rational rank. The new integer matrix therefore retains rank at most r and its binary rank is bounded by r at the *next* descent as well.

For a purported bad edge t'→t'+e_i over M/2, lift the left t' coordinates arbitrarily to Z/M and set coefficients outside J' to zero. Use the genuine positive shift at the right. At each endpoint, for every retained column the old bin minus the reference bin is twice its smaller-model bin mod M. Thus equality of reduced buckets is exactly equality of old buckets on the retained records after the endpoint's own bin permutation. This remains true if the right representative wraps at M/2. Any integral witness on this reduced edge extends by zero and is a witness on that *same* true old edge. Composing the lift from the bottom up gives one true seed in the original torus; the reduction does not presume independently selectable endpoints or use an edge-dependent server response. Therefore success implies a successful reduced instance on J'. Induction, multiplying the displayed class losses, proves the claimed bound.

If the original integer-count support is used with these projected score replies, apply the established dense box to a residue representative of the final x in Q0+[0,m−1]^r, prescribing the target absent; insertion realizes the actual neighbor x+v(i). Any additional local query dependence after the bucket sums have been formed cannot distinguish the two certified databases.

## Exact replay

Run 'python -B cyclic_check.py'. The example uses all 32,768 labels of the genuine 15-bit singleton-plus-empty dictionary (r=16,m=32). The score has nonzero baseline and common coefficient offset. All integer columns collapse three bit levels through the reference operation; at modulus four the 16 determining test rows distinguish 32,768 binary patterns. A real left query and its true target-zero shift have complete displacements 2 and 3 on off-target records in the reduced model, while the target has reduced displacement zero. Thus the target has no parallel copy in these classes. The recovered three-edge path gives the data vector {0:1,1:−1,2:1,3:−1}; the program directly verifies all 32 original bins at both servers have zero sum. cyclic.log records the resulting addresses, complete populated groups and concrete path. This replay tests the nonparallel path and repeated descent; the growth conclusion follows from the general proof above.
