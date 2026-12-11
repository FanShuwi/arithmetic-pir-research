# Specialization against bounded-order additive polynomials

Write σ(x)=x³. Let H be a known polynomial in N. The poles or nonvanishing tests in a univariate endpoint certificate may include products of factors of either of these forms:

* arbitrary nonzero P(T) over F₃ of ordinary degree ≤ H;
* c+L(σ)T, with c∈F₃ and nonzero L∈F₃[Z] of degree ≤ H.

There need not be one list of factors common to all addresses. No bound on the number of factors over the whole query graph is necessary. Each endpoint and decoder still has to implement its row algorithm in poly(N). The second class allows ordinary degrees as large as 3^H. Mere nonzero formal polynomials outside these classes are not covered by this lemma.

**Deterministic native parameter lemma.** From the shared native database generate either its entire subfield of degree ≤ H+1, or θ with θ,σθ,…,σ^{H+1}θ independent over F₃. The procedure uses poly(N,H) native arithmetic gates and zero tests with no bound on the ambient extension degree. In the second case θ avoids every listed factor simultaneously. The Frobenius iterates lie in F₃(θ), so its ordinary degree exceeds H+1. An affine additive factor vanishing at θ would yield ((Z−1)L)(σ)θ=0, impossible for a nonzero polynomial of degree ≤ H+1.

**Proof.** Put h=H+1. Starting with 1, maintain a basis consisting of products of database entries. Process each basis word once and try multiplying by each database entry. Add the result exactly when it is outside the current F₃-span. Stop at dimension h+1. If the queue instead empties, the span is stable under each generator, contains 1 and contains all their products and linear combinations. It is the finite subalgebra they generate and hence a field. In the other case retain the h+1 independent elements b_j. All native independence and coordinate tests use Moore matrices: the matrix of the first k iterates of k independent elements is invertible since a nonzero linearized polynomial of ordinary degree ≤3^{k-1} cannot vanish on a k-dimensional F₃-space. Solving against that matrix and testing whether the candidate coefficients lie in F₃ decides span membership. Work is capped by h+1 even for an arbitrarily large ambient field.

For each b_j find its first linear dependence among b_j,σb_j,…,σ^h b_j; if none, it is already θ. Otherwise the first dependence gives its monic annihilator m_j(Z), of degree ≤h. The least common multiple of the m_j has degree >h, because its linearized action kills a space of dimension h+1. While merging, maintain v with monic annihilator P equal to the current lcm. For the next element w with annihilator Q, put M=lcm(P,Q). At the first threshold crossing deg M≤2h. No factorization oracle is necessary: write
[
  M_2=gcd(M,(M/P)^{deg M}),qquad M_1=M/M_2.
]
These are coprime; M₁ divides P and M₂ divides Q. This follows prime by prime: M₂ takes the full M-multiplicity of each prime for which Q has strictly greater multiplicity than P and no other primes. The vector
[
 v'=(P/M_1)(σ)v+(Q/M_2)(σ)w
]
has annihilator M: the summands have annihilators M₁, M₂, and their cyclic submodules intersect trivially by Bézout. The zero vector is represented by annihilator 1. Stop as soon as deg M>h. The evaluation only uses ordinary cubing and addition. Polynomial operations for this merge have polynomial time in h, using modular powering for the gcd argument. Loops can be unrolled with bounds poly(N,H); zero tests and guarded divisions are allowed in the AIS model. Both servers choose the same θ on the same database independent of their address. It may be sent as one response coordinate plus a branch flag. Given an endpoint row family meeting the above pole conditions and an appropriate small-subfield fallback, all its honest edge identities specialize simultaneously. This is a separate conditional compiler; the new ternary main construction needs no parameter.

**Exact sanity test.** In F₃[X]/(X⁶+X+2), six elements of ordinary degree six are killed by (σ+1)². Thus testing that an element has ordinary degree above two does not suffice for all order-two forms. At h=2 the test tries every one-record database, exercises all three branches, and checks all nonzero order-at-most-two operators on the returned values. A two-record native example checks target/seed reconstruction and complete one-server distributions. See check.log. This script imports the field evaluator in the previous local audit and does not transfer any of its test enumeration to the proof.

Replay from this private workspace: python3 -B /workspace/apir-char3-round/frobenius/check.py
