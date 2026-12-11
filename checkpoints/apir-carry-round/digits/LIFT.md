# The actual integer residual and a sharp finite-precision correction

On a common nonwrapping cut, write the compiled terminal coefficient as
H(i,z,q)=Σ_A λ_A h_A(q,z) in F_3, where λ_A=[i|A=z|A]. Choose the 0,1,2 representatives of each grouped trit h_A, and let S(i,z,q) be their ordinary integer weighted sum. These are genuine endpoint rows: one sends the integers [z|A=c]·h_A(q,z) contracted against the native database, and the client selects c=i|A. The coefficient of the difference is

    S_R−S_L=[i=z]+3E(i,z,x),     E ∈ Z.

In particular any inactive selector contributes exactly zero. Every selected group with equal integer trits on both sides also contributes zero. Even when some individual terms move, the total on an off-target column may vanish integrally or be a nonzero multiple of three. Define u=S mod 3 in {0,1,2} and C=(S−u)/3 at each endpoint. Then

    S_R−S_L = 3(C_R−C_L) + u_R−u_L.

At an off-target u_R=u_L; its entire integer error is precisely the change of C, times three. On the target u_R−u_L is 1 or −2. These are statements about coefficients, before multiplying any opaque database values. The archived four-record true-edge replay here has 768 off-target coefficients: 532 are zero, 116 are −3, and 120 are +3. All 256 target coefficients are 1 or −2. No sampling conclusion about a growing compiler uses these proportions.

**A positive finite-precision check on these same cross-block coefficients.** For b in {0,1,2} put f_b(s)=[s≡b mod 3], a_{j,b}=(Δ^j f_b)(0), with shift T and Δ=T−1. For t≥1 define the integer-valued polynomial

    J_(b,t)(s)=Σ_{j=0}^{2t} a_{j,b} binom(s,j).

On all nonnegative integers it equals f_b(s) modulo 3^t. Its degree 2t is optimal among integer-valued rational polynomials valid as this one-variable test on 0,…,2t: the true difference of order 2t is nonzero mod 3^t. Indeed T³=1 on f_b, hence Δ³=−3TΔ. Consequently Δ^{2j+1}=(-3)^j T^j Δ, Δ^{2j+2}=(-3)^j T^j Δ² on period-three functions. The values of Δ²f_b are 1,−2,1 in cyclic order. Thus a_(2t,b) has 3-adic valuation t−1, and all differences above degree 2t vanish mod 3^t. Finite Newton expansion on 0,…,s proves the assertion. The degree claim concerns this scalar test on a full interval. It gives no lower bound for an arbitrary selector bank on the actual edge graph.

To implement, expand binom(S,j) by Vandermonde. Each multi-index (e_A)_A with Σ e_A=j contributes a product of binom(h_A(q,z),e_A) times the indicator of target equality on the union of the A with e_A>0. The constant e_A=0 is 1; for positive e_A an inactive selector makes the term zero. Thus each factor is a known-address integer and never requires division in the native field. Use one row per union and key after merging with the coefficients a_(j,b). The client chooses b=u_R on its target and subtracts the two selected rows. This yields EXACTLY e_i modulo 3^t, for every seed; equivalently the unreduced integer coefficient vector is e_i+3^t E_t with integral E_t.

If the terminal selector names have size ≤d and number u, one endpoint can send at most 3 (r+1) binom(u+2t,2t) 2^{min(2td,n)} native symbols on the dyadic graph, keeping both original uploads r log₂m. The r+1 factor lets the client select a good cut; both whole actual query marginals remain uniform. The product-and-union list and the original native coefficient algorithm give uniform poly(N) generation at each fixed t, also as long as the bound on enumerating this list is polynomial in N. For fixed t the new download lengths still have log O(a²). The statement for higher powers concerns rings of characteristic 3^t and integer divisibility; a field has prime characteristic. In a field of characteristic other than three an off-target multiple of 3^t can survive. This procedure neither produces an exact nonzero integer target multiple nor establishes an all-field improvement. An edge may stop earlier when its actual values of S have a smaller range.
