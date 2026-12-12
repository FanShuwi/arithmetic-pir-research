"""Local exact checks. Python 3.10+, no dependencies, no floating point."""
from collections import Counter
from functools import reduce
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import product


def mul(u, v):
    a = [0]*(len(u)+len(v)-1)
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            a[i+j] += x*y
    return a


def bit(i, x):
    return (x >> i) & 1


def sign(mask, x):
    return 1-2*((mask & x).bit_count() % 2)


def stencil(D, periods):
    a = [1]
    for _ in range(D):
        a = mul(a, [-1, 1])
        for m in periods:
            a = mul(a, [1]*m)
    return [F(x, (-2)**D * factorial(D) * prod(periods)**D) for x in a]


# A deliberately small nonasymptotic choice. d0=0, two raw triples,
# one allowed exposed group, d=1, D=3. Unlike the theorem's large
# parameters, here each group may occupy half the raw bits.
M = 35
raw_weights = [21, 7, 14, 15, 30, 25]
assert all((v % 5, v % 7) == (1 << j, 0)
           for j, v in enumerate(raw_weights[:3]))
assert all((v % 5, v % 7) == (0, 1 << j)
           for j, v in enumerate(raw_weights[3:]))
theta = raw_weights + [-M]*6
c = sum(theta)
nu = [dict() for _ in range(M)]
for x in range(64):
    W = sum(v*bit(i, x) for i, v in enumerate(raw_weights))
    carry, r = divmod(W, M)
    assert 0 <= carry < 6
    size = sum(u % 5 == r % 5 for u in range(8))*sum(u % 7 == r % 7 for u in range(8))
    for y in range(64):
        if y.bit_count() == carry:
            q = x + (y << 6)
            assert sum(v * sign(1 << i, q) for i, v in enumerate(theta)) == c-2*r
            nu[r][q] = F(1, size * comb(6, carry))
assert all(sum(d.values()) == 1 for d in nu)


def combine(a):
    assert len(a) <= M
    return {q: w*v for r, w in enumerate(a) for q, v in nu[r].items() if w}


def defects(mu):
    assert sum(w * sum(v*sign(1 << i, q) for i, v in enumerate(theta))**3
               for q, w in mu.items()) == 1
    out = {}
    for e, h in product(range(2), [-1] + list(range(12))):
        moment = sum(w * (1 if h == -1 else bit(h, q))
                     * sum(v*sign(1 << i, q) for i, v in enumerate(theta))**e
                     for q, w in mu.items())
        if moment:
            out[h, e] = moment
    return out


ordinary = defects(combine(stencil(3, [])))
st = stencil(3, [5, 7])
mu = combine(st)
assert len(st) == 34 and ordinary and not defects(mu)
print("CRT 5,7: ordinary bad moments / 26 =", len(ordinary),
      "example (bit, exponent)", next(iter(ordinary.items())))
print("corrected stencil degree", len(st)-1, "support points", len(mu),
      "rational top=1, bad moments / 26 = 0")
for p in (11, 13, 17, 19):
    assert all(w.denominator % p for w in mu.values())


def fwht(a):
    a = list(a)
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2*h):
            for j in range(i, i+h):
                a[j], a[j+h] = a[j]+a[j+h], a[j]-a[j+h]
        h *= 2
    return a


# All public arguments, both true centers. P^h(z,Y)=3 z Y^2 -2Y^3.
# The shift tau=q xor eta changes the sign on each lifted word.
# Use xor convolution for the sums over q of mu(q)*z(q)^j * Y(q xor eta)^k.
# Evaluate the original public formula with Y depending on eta by expansion
# into z(q)*x + V(q xor eta). Also check the unexpanded public formula directly.
p = 11
B = [0, 63, 1, 3, 5, 8, 9, 15, 17, 31, 33, 45]
cut = next(v for v in range(25) if all(v not in (b, (b+1)%64) for b in B))
lift = lambda b: b+64*(b < cut)
U = 1 << 12
z = [sum(v*sign(1 << i, q) for i, v in enumerate(theta)) for q in range(U)]
V = [sum(v*sign(1 << i, q)*lift(B[i]) for i, v in enumerate(theta)) for q in range(U)]
W = {q: (w.numerator*pow(w.denominator, -1, p)) % p for q, w in mu.items()}
pieces = []
for e in range(4):
    L = fwht([W.get(q, 0)*z[q]**(3-e) for q in range(U)])
    R = fwht([v**e for v in V])
    pieces.append([x//U % p for x in fwht([l*r for l, r in zip(L, R)])])
for x in [0, 1]:
    # x*x=x ONLY at the actual center.
    public = [(x*pieces[0][eta] + (3-6*x)*pieces[2][eta] - 2*pieces[3][eta]) % p
              for eta in range(U)]
    coeff = fwht(public)
    assert coeff[0] % p == U*x % p and all(coeff[1 << i] % p == 0 for i in range(12))
    assert any(coeff[i] % p for i in range(1, U))
    for eta in (0, 1, 2, 6, 100, 2047, 4095):
        lifted = [lift((b+x*sign(1 << i, eta)) % 64) for i, b in enumerate(B)]
        direct = 0
        for q, w in W.items():
            Y = sum(v*sign(1 << i, eta ^ q)*lifted[i] for i, v in enumerate(theta))
            assert Y == x*z[q] + V[eta ^ q]
            direct += w*(3*z[q]*Y**2 - 2*Y**3)
        assert public[eta] == direct % p
print("mod 11: cut", cut, "both centers x 4096 public arguments, top OK,",
      "12 near-top zeros, nonzero low remainder, direct checks 14")

# Repartition all physical frequencies. A nonempty parent block with an
# intersection may split into two without changing the underlying sign.
def parts(T, width, n):
    return [T & (((1 << width)-1) << i) for i in range(0, n, width)
            if T & (((1 << width)-1) << i)]


splits = 0
for T in range(1 << 9):
    for d in (8, 4, 2):
        big, small = parts(T, d, 9), parts(T, d//2, 9)
        assert sum(big) == sum(small) == T and len(small) <= 2*len(big)
        for x in (0, 13, 179, 511):
            assert prod(sign(W, x) for W in big) == prod(sign(W, x) for W in small) == sign(T, x)
        splits += 1
print("split identities:", splits, "frequencies/width cases")


# Exact joint inverse with derived bit, cut flag, changing parity masks.
def prefix(i, seed):
    alpha, b, d = seed
    u = i ^ alpha
    y = (b + sign(3, u)*((1-sign(3, alpha))//2)) % 8
    c0 = next(c for c in range(3) if c not in (b, (b+1)%8))
    v = (d + sign(1, u)*int(b < c0)) % 8
    return u, y, v


all_seeds = set(product(range(4), range(8), range(8)))
for i in range(4):
    assert {prefix(i, seed) for seed in all_seeds} == all_seeds
print("full prefix permutations: 4 targets x", len(all_seeds), "seeds")

# A direct scalar moment contradiction in F_5 with d=1,D=5: top equals
# the forbidden degree-one test at e=0, point by point.
assert all(pow(v, 5, 5) == v % 5 for v in z)
print("characteristic 5 scalar obstruction:", len(z), "pointwise identities")

# Check BPP-style scalar extension in F_4 = F_2[t]/(t^2+t+1)
# via binary basis tables, with two genuinely non-prime-field symbols.
for X in product(range(4), repeat=4):
    for i, mask in product(range(4), range(16)):
        dot = lambda m: reduce(int.__xor__,
                         (x for j, x in enumerate(X) if bit(j, m)), 0)
        assert dot(mask) ^ dot(mask ^ (1 << i)) == X[i]
print("binary linear scalar-extension sanity: 16384 dot-product edges (not Theorem 28 end-to-end)")

# Integer-only asymptotic schedule checks, not protocol simulations.
for a in (256, 512, 131072):
    n = (1 << a)-2
    ell = 1 << ((a*a-1).bit_length())
    m0 = (n+ell-1)//ell
    L = 6*m0
    J = (4*a+a.bit_length()-2)//(a.bit_length()-1)
    b = 8*(a*a).bit_length()
    H = sum(comb(b, i) for i in range(b//256+1))
    t0 = 4*J*b
    assert H*(b+H.bit_length()) < L.bit_length()-1
    assert L*(1+(1 << J)*(a*a)**(J//8)) < 1 << (4*a)
    assert 4*t0 <= m0 and 4*m0+2*t0*(ell.bit_length()-1) <= L
    print("schedule a", a, "b", b, "J", J, "D cap bits", L.bit_length())


# BPP (44)-(45) with d=1, s=2, r=1, t=3.  F_4 is an auxiliary BIT
# computation, irrespective of whether the database contains a copy.
def gf4(a, b):
    out = 0
    for _ in range(2):
        if b & 1:
            out ^= a
        b >>= 1
        a = (a << 1) ^ (7 if a & 2 else 0)
    return out


cases = 0
for gamma in product(range(2), repeat=2):
    for indices in [(0, 1), (0, 0), (0, 1, 0), (), (1,)]:
        for beta in product(range(4), repeat=2):
            residual = []
            for u in range(4):
                z = u ^ 3
                v = [b ^ (g*z) for g, b in zip(gamma, beta)]
                out = reduce(gf4, [z]*(3-len(indices)) + [v[i] for i in indices], 1)
                residual.append((out & 1) ^ ((u == 3)*prod(gamma[i] for i in indices)))
            assert reduce(int.__xor__, residual) == 0  # no u_1 u_2 coefficient
            cases += 1
print("BPP (44)-(45) F4 word, all true arguments incl. repeated labels:", cases)

# Exact row-translation obstruction, t=3, d=1. Construct the two
# linear combinations of honest constraints as sparse integer vectors.
c0, c1, c2, c3 = (0, 0), (1, 1), (0, 1), (1, 0)


def matrix_certificate(inner, outer):
    # At the exceptional sign condition the Walsh weight is 1+r*v_i,
    # making the signed sum twice the conditional sum with that sign fixed.
    columns = Counter()
    rhs = 0
    for arow in product(outer, repeat=3):
        for brow in product(inner, repeat=3):
            b = max(inner, key=brow.count)
            changed = [i for i in range(3) if brow[i] != b]
            assert len(changed) <= 1
            for r in (-1, 1):
                beta = [tuple(4 + x + r*(y-z) for x, y, z in zip(a, c, b))
                        for a, c in zip(arow, brow)]
                assert all(3 <= x <= 6 for row in beta for x in row)
                rhs += 4*prod(b)
                for v in product((-1, 1), repeat=3):
                    if changed and r != v[changed[0]]:
                        continue
                    Y = tuple(tuple(x+s*z for x, z in zip(row, b))
                              for row, s in zip(beta, v))
                    columns[v, Y] += 1 if changed else F(1, 2)
    return columns, rhs


left, target_l = matrix_certificate((c0, c1), (c2, c3))
right, target_r = matrix_certificate((c2, c3), (c0, c1))
assert left == right and target_l-target_r == 256
print("unrestricted readout on honest interior pads: equal LHS, RHS gap",
      target_l-target_r, "distinct input names", len(left))

# Small check of the degree-loss argument of LIMITS part C.
for p in [3, 5]:
    P = p
    d = 2
    for i, j in product(range(2*P+1), repeat=2):
        if i+j >= d*P:
            continue
        assert sum(s*t*comb(P+P*s, i)*comb(P+P*t, j)
                   for s, t in product((-1, 1), repeat=2)) % p == 0
print("aggregate-table top character invisible below 2p for p=3,5")


# DIGITS toy row jet: all four ideal rows equal one hidden bit.
# At a zero center all four are zero. Threshold 3 of 4.
# phi(X) = 3X^2 - 2X^3, J = sum triple products -3 times fourfold.
def digit_sum(k, p):
    total = 0
    while k:
        k, e = divmod(k, p)
        total += e
    return total


f = Counter()
for degrees in product([0, 2, 3], repeat=4):
    active = sum(k != 0 for k in degrees)
    if active < 3:
        continue
    k = sum(e*(5**j) for j, e in enumerate(degrees))
    f[k] += (1 if active == 3 else -3)*prod(3 if e == 2 else -2 for e in degrees if e)
assert len(f) == 48 and max(f) == 468
for x, expected in [(0, 6), (1, 4)]:
    expansion = [sum(c*comb(k, i)*x**(k-i) for k, c in f.items() if k >= i) % 5
                 for i in range(max(f)+1)]
    assert expansion[0] == x
    orders = [i for i in range(1, len(expansion)) if expansion[i]]
    gap = min(digit_sum(i, 5) for i in orders)
    assert gap == expected and max(digit_sum(624-i, 5) for i in orders) == 16-gap
    print("threshold-jet F5 toy: center", x, "min digit weight", gap)
