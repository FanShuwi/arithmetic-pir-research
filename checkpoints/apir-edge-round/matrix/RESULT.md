# Query-dependent edge readout on the entire honest support

Throughout this note the database dimension N counts independent bits. All bounds on a full arithmetic protocol are applied in the native field F₂. Let n=log₂N, a≈log₂n. Treat left and right physical queries as distinct vertices, even if the encodings agree. An edge occurrence consists of the target and one honest client seed. Parallel occurrences, including the same address pair with different targets, are retained. For target i let p_e be the mass of occurrence e in its coupling; exact one-site privacy means that its left vertex v and right vertex w have the same respective marginals μ_v and μ_w for every i. Zero-margin vertices can be removed. No uniform vertex distribution or unique representation of an address is needed below.

## 1. Exact graphic criterion with an integer lift

A port at a physical address is a single scalar answer that may be selected by the client. Consider a pair of port choices, one per end of every edge occurrence. First require that on F₂ their XOR equals the target, with each port linear in the database. Split each physical vertex into its distinct ports and join the chosen copies for each edge e of colour i. Write H for the binary matrix whose column e is the i-th unit vector. There are such binary port functions **if and only if**

    Z₁(split graph; F₂) ⊆ ker H.

Indeed, assigning rows x_v to the port vertices requires x_left + x_right = e_i. Summing around a cycle gives necessity. Conversely choose root row zero in each connected component and integrate the prescribed unit labels along any path. A difference between paths is a binary cycle, so the row is well defined. This checks fundamental cycles, including the two-edge cycle made by distinct parallel edges. Several honest representations of one physical address must use its same list of port functions. Different seeds may choose different members of this list.

There is an integral consequence which does not use any division. Take componentwise 0/1 representatives of the integrated rows. Rows joined by an i-edge differ in the single i-coordinate over the integers, so their difference is exactly +e_i or −e_i. The client knows its sign from the edge and these public rows. Native field sums against the same rows, followed by signed subtraction, work in every finite field. Thus this graphic certificate directly provides an integer construction whenever the public port assignments, rows and signs can be generated efficiently. An enumeration of an exponentially large physical graph is not a polynomial-time construction merely because BFS is linear in the graph size. The lift applies to the port equations: an arbitrary dimension-W binary vector code may use exponentially many combinations as separate ports, with no automatic width-W integer lift.

A small check distinguishes this integral conclusion from rank tests. Let two integer rows be (1,2) and (0,4), with target (1,0). In characteristic two the first row equals the target. In every other field subtract one-half of the second row from the first. Over the integers the first coefficient must be 1 and the second must solve 2+4b=0, which is impossible. Thus passing every residual-field rank test does not justify an integer linear decoder with that row dictionary. For a concrete general dictionary the Smith form tests exact membership, including prime-power divisibility.

## 2. An elementary full-support obstacle

Suppose on all honest edges the chosen two binary rows differ by the i-th unit vector. A physical address v can have a public menu of P_v distinct rows (including zero if it is available). For side s define m_s(x) as the sum of μ_v over all ports with label x. Repeated labels only increase this capacity. More sharply one may charge max_i Pr(v, port selected | i) for that individual port. With the first convention put

    m=m_L+m_R,  Z=Σ_x m(x)=Σ_v μ_v P_v,
    D=number of all available port vertices.

For each i the selected port pairs provide one unit of transport along the direction x→x⊕e_i. Their left load at x is at most m_L(x) and the right load at x⊕e_i is at most m_R(x⊕e_i). Therefore

    1 ≤ Σ_x min(m_L(x),m_R(x⊕e_i))
      ≤ Σ_x min(m(x),m(x⊕e_i)).

Normalize m to a probability π and give its random bit vector the name V. For a fixed value of all other bits with masses u,v, the binary entropy inequality (u+v) h₂(u/(u+v)) ≥ 2min(u,v) follows by concavity. Summing over all such values gives H(V_i|V_{-i})≥1/Z. The classical entropy chain rule now yields

    N ≤ Z Σ_i H(V_i|V_{-i}) ≤ Z H(V) ≤ Z log₂ D.

This also holds with N replaced by Σ_i θ_i if only a set of edge occurrences of total mass θ_i for target i uses such a menu and the remaining occurrences are unrestricted. In that version, define m from just the menus for the inspected events. The proof uses mass θ_i in the transport inequality. This is a bound on a whole private support; an individual unweighted induced sample can behave differently.

For a linear decoder on F₂, if no more than d rows are used at each side of an occurrence, unfold each local XOR of at most d rows as a virtual port. With maximum reply width W, P_v≤Σ_{j≤d}binom(W,j). This argument works either with actual parity rows or with coordinatewise integer rows subsequently reduced modulo two. If the two uploads have length ≤U bits, log₂ D≤U+1+log₂ P, Z≤2P. Thus the fraction of all target-uniform honest pairs whose two decoding rows both have weight ≤d is at most

    2P(U+log₂P+1)/N.

At U,W≤2^{O(a²)} and d=o(n/a²), this is N^{-1+o(1)}. There is also an absolute positive constant c depending only on the constants in these two communication bounds such that taking d=floor(c n/a²) makes this fraction at most N^{-Ω(1)}. Consequently almost every target-uniform honest occurrence has a witness endpoint that needs a genuinely dense parity. This bounds access to a specified representation of the replies, not their dimension when all linear combinations can be taken freely.

## 3. Arbitrary local Boolean functions and adaptive local readout

The corresponding restriction for general Boolean servers belongs to the quantum lower-bound method for two-query LDC/PIR. Wehner and de Wolf already give a sharp relevant all-events bound for query-dependent, nonadaptive b-bit reads. See their definition and proof of Theorem 4 and the two-server PIR application: https://arxiv.org/abs/quant-ph/0403140 . Here is a direct weighted form to specify what can be inferred from strictly partial honest-edge coverage and database-adaptive bit choices.

Let the available port values f_a(X) be arbitrary signs ±1 of the whole database, and include a constant +1 port at each physical vertex in the count. Let Q be a register with a distinct coordinate for every port a, D its dimension, and μ_a the marginal probability of its physical address. Put Z=Σ_a μ_a. Encode, for the lower-bound argument only, a uniform random N-bit database X into the unit quantum state

    |ψ_X⟩=Σ_a sqrt(μ_a/Z) f_a(X)|a⟩.

For each covered honest occurrence e of target i, assume we can choose two ports a,b at its physical endpoints and a sign s_e such that

    E_X [(-1)^{X_i} s_e f_a(X) f_b(X)] ≥ β > 0.

The choices depend on the seed, target and functions, and are made before drawing X. Parallel edge occurrences may use different choices. For each i use the following measurement effects, separately indexed by every selected occurrence and a sign ±,

    (p_e/2) (|a⟩/sqrt(μ_a) ± |b⟩/sqrt(μ_b))
            (⟨a|/sqrt(μ_a) ± ⟨b|/sqrt(μ_b)).

The sum of the two signs cancels the off-diagonal terms. The total diagonal coefficient at any port a is the weight of occurrences using that port divided by μ_a, hence at most one. The residual effect, identity minus this sum, is the erasure outcome. For fixed X,e, the sign equal to f_a(X)f_b(X) has probability 2p_e/Z and the other sign has probability zero. Thus if covered mass for target i is θ_i, non-erasure has probability 2θ_i/Z independent of X. Upon non-erasure multiply the observed sign by s_e. Its average error in decoding X_i is ≤(1−β)/2. The mutual information between X_i and the measured record is ≥ (2θ_i/Z)(1−h₂((1−β)/2)) by binary Fano; the measurement can depend on i. Data processing, the independence of the X_i, strong subadditivity, and the Holevo dimension bound give Σ_i I(X_i;Q)≤I(X;Q)≤log₂D. Hence

    [2(1−h₂((1−β)/2))/Z] Σ_i θ_i ≤ log₂D.            (*)

If the client chooses just one returned bit per side based on the edge then applies *any* Boolean function, extend the truth table to all four inputs. Its Walsh coefficients have ℓ₂=1 and ℓ₁≤2. Its correlation with the target sign is 1, so one character has correlation at least 1/2 in absolute value. Each character is a product of a local port or its constant dummy on each side. This proves (*) with β=1/2. It covers general database-dependent bit functions with no linearity or group-symmetry assumption.

For d-bit reads per side, add all products of ≤d of the W local signs as virtual ports. Their count P≤Σ_{j≤d}binom(W,j), including the empty product. If positions are prescribed by the seed, the Walsh ℓ₁ of an arbitrary function on ≤2d bits is ≤2^d. If later positions are chosen adaptively from the bits read previously, assume the whole deterministic decoding tree for this honest occurrence uses ≤d per side on every database. Trim impossible branches and extend the tree by outputting an arbitrary sign wherever an impossible branch would first occur. This preserves the budgets on all full Boolean transcripts: whenever the tree queries a new position, that query occurs on some reachable database and its budget is already charged. A full tree of depth ≤2d has ≤2^{2d} leaves. Each leaf event is a conjunction of signed bit literals whose Fourier ℓ₁ norm is at most one; repeated literals can be merged and impossible paths ignored. Therefore the tree's signed output has ℓ₁≤2^{2d}; every monomial uses at most d signs from either side. One virtual port pair correlates by ≥2^{-2d}. The same proof applies if only a θ_i mass of honest occurrences has such a uniformly bounded tree. Equation (*) and 1−h₂((1−β)/2) ≥ β²/(2 ln 2) give

    Σ_i θ_i ≤ (ln 2) 2^{4d} Z log₂D.

In particular the N^{-1+o(1)} rare-occurrence conclusion for d=o(n/a²) above remains valid. This last statement counts honest occurrences whose **worst-database per-side depth** is bounded. It does not count individual fast database/seed transcripts. It leaves open short server messages whose proper joint reading involves many returned bits. None of these estimates proves a communication lower bound for unrestricted PIR.

## 4. Reproducible finite certificate

Run python check.py in this directory. The script uses the entire honest family of integer counts for the two singleton coordinate tables on four labels, every one of 16 seeds, every one of four targets, and both distinct physical roles. There are 15 physical query addresses per side and exactly one collision. Raw seed 6 can be changed into 9 by walking the four distinct colours, returning to the same physical address and role. The resulting circuit in the port graph has nonzero syndrome 1111. With the seed's position in its size-at-most-two query fibre as the selected local port, the entire split support integrates. These integrated port answers obey all 46,208 signed unit-target identities counted on every database over F₂,F₃,F₅. This calibrates the graph criterion, including the collision; the asymptotic bound is proved independently above. A synthetic two-edge cycle checks distinct parallel-target handling. The protocol that always unfolds seed fibres can need an enormous number of ports on general address tables.

No Lean claim, no remote write and no changes to the paper. For the stated quantum-chain bounds see also Kerenidis and de Wolf, https://arxiv.org/abs/quant-ph/0208062 ; the weights, fraction of covered physical events and graphic integer lift are given explicitly to support local checking.
