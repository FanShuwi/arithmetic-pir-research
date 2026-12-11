"""Exact full-offset two-histogram counterexample and projected seed test."""
from itertools import product, combinations


def parity(v):
    return v.bit_count() % 2


def sign(t):
    return 1 - 2 * t


def directions(size, deg):
    return [sum(1 << j for j in s)
            for t in range(deg + 1)
            for s in combinations(range(size), t)]


def row_rank(rows, p):
    basis = {}
    for row in rows:
        a = [j % p for j in row]
        for i, pivot in sorted(basis.items()):
            if a[i]:
                v = a[i]
                a = [(x - v * y) % p for x, y in zip(a, pivot)]
        if any(a):
            i = next(i for i, x in enumerate(a) if x)
            inv = pow(a[i], -1, p)
            basis[i] = [(x * inv) % p for x in a]
    return len(basis)


N_BITS = 9
MOD = 16
# Frequency has a fixed core of three positions, optionally positions 0,1,3.
core = sum(1 << j for j in [2, 4, 5])
u, alpha = 1, 2
dictionary = []
for j, k in product(range(N_BITS), repeat=2):
    a = (alpha >> j) & 1
    u_k = (u >> k) & 1
    c_jk = int(j == 2 and k == 3)
    beta = (2 * c_jk - a) % MOD
    y = (beta + a * sign(u_k)) % MOD
    b = y % 2
    cc = (((beta + a) % MOD - b) // 2) % 2
    ll = ((y - b) // 2) % 2
    assert cc == c_jk and ll == c_jk ^ (a * u_k)
    dictionary.append((j, k, ll, cc))

left, right = [0] * 4, [0] * 4
untwisted = twisted = separated = 0
weights = {}
for a, q, c in product(range(2), repeat=3):
    eta = core | a | (q << 1) | (c << 3)
    h = sign(a + q & 1)
    weights[eta] = h
    assert 2 < eta.bit_count() < N_BITS - 2
    computed = []
    for x in [2, 3]:
        computed.append(sum(row[x] * ((eta >> row[0]) & 1)
                            * ((eta >> row[1]) & 1) for row in dictionary) % 2)
    l, cc = computed
    assert (l, cc) == (c ^ (a * q), c)
    left[2*a+l] += h
    right[2*q+c] += h
    untwisted += h * sign(a ^ q)
    twisted += h * sign(c ^ a ^ q)
    separated += h * (sign(c ^ q) + (sign(a) - 1) * sign(l))
assert left == right == [0, 0, 0, 0] and untwisted == 8
assert twisted == separated
data = [sum(h * sign(parity(eta & x)) for eta, h in weights.items()) % 3
        for x in range(1 << N_BITS)]
assert data[u ^ alpha] == (untwisted % 3) == 2
print("Honest full singletons on all 81 positions at modulus 16. Middle input Walsh weights",
      len(weights), "native F3 target", data[u ^ alpha],
      "left/right four signed histogram sums", left, right)

D, k, j = 5, 3, 1
words = directions(D, k)
changed = [w for w in words if (w >> j) & 1]
rows = [[sign(parity(v & w)) - sign(parity((v ^ (1 << j)) & w))
         for w in words] for v in range(1 << D)]
assert row_rank(rows, 3) == len(changed) == 11
print("F3 projected two-seed difference at 5 tail bits, degree 3:", len(changed))

degrees = directions(6, 2)
chirp = [[sign(parity(a & b)) for b in degrees] for a in degrees]
assert row_rank(chirp, 3) == len(degrees) == 22
print("Six pair positions, cutoff 2: honest bilinear twist restricted rank", len(degrees))
