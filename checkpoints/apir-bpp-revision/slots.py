"""Exact bounded fair tapes and a two-stage scaled correction, standard library."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import prod


def digits(x, p, m):
    v = []
    for _ in range(m):
        x, z = divmod(x, p)
        v.append(z)
    assert not x
    return tuple(v)


def number(v, p):
    return sum(x*p**j for j, x in enumerate(v))


def tape(p, m):
    return 1 << (p**m-1).bit_length()


def rotate(p, v, seed):
    v = tuple(e % p for e in v)
    m = len(v)
    G, M = p**m, tape(p, m)
    assert 0 <= seed < M
    b = digits(seed % G, p, m)
    if not any(v):
        return seed, 1, b, b
    line = [number([(x+t*y) % p for x, y in zip(b, v)], p) for t in range(p)]
    u = line.index(min(line))
    line = line[u:]+line[:u]
    ring = [x for j in line for x in (j, j+G) if x < M]
    shift = 1 + (len(ring) > p)
    out = ring[(ring.index(seed)+shift) % len(ring)]
    y = digits(out % G, p, m)
    lam = (line.index(out % G)-line.index(seed % G)) % p
    assert lam in (1, 2) and all((a+lam*t) % p == c for a, t, c in zip(b, v, y))
    return out, lam, b, y


def sign(x):
    return 1-2*(x.bit_count() & 1)


def sample_graph(p):
    # All signs, independent plus zero positions, all projected names.
    for m in [1, 2, 3]:
        slots = range(tape(p, m))
        for v in product((-1, 0, 1), repeat=m):
            assert sorted(rotate(p, v, s)[0] for s in slots) == list(slots)
    m, k = 2, 2
    seeds = list(product(range(4), range(tape(p, m)), range(tape(p, k))))
    full = Counter((z, i % (p**m), j % (p**k)) for z, i, j in seeds)
    history = Counter()
    for target in range(4):
        raw, shifted, hidden = Counter(), Counter(), set()
        for alpha, i, j in seeds:
            u = target ^ alpha
            x = alpha.bit_count() % 2
            v = (x*sign(u & 1), x*sign(u & 2))
            l, f, b, y = rotate(p, v, i)
            v2 = (sign(u & 2)*(b[0] & 1), sign(u & 1)*(b[1] & 1))
            h, g, c, z = rotate(p, v2, j)
            hidden.add((u, l, h))
            history[f, g] += 1
            raw[alpha, number(b, p), number(c, p)] += 1
            shifted[u, number(y, p), number(z, p)] += 1
        assert raw == shifted == full and len(hidden) == len(seeds)
    print("complete joint query, 4 targets, TV=0 both sides", p, len(seeds),
          "tapes per target", sorted(history.items()))


for prime in (3, 5):
    sample_graph(prime)


# Actual scaled recursion toy, prime 5. Old parent is chi_[6](u) times
# one parity bit x of alpha. Three blocks of two positions split once.
# First d=1,m=1,D=3 with mu(chi)=prod(chi)/48. The public flat polynomial
# equals sum_i v_i y_j y_k - 2 y_0 y_1 y_2, via signed twisting.
p = 5
pairs = list(product((-1, 1), repeat=2))
zs = [a+2*b for a, b in pairs]
assert len(set(z % p for z in zs)) == 4
mu = {}
for u, z in zip(pairs, zs):
    c = [1]
    for h in zs:
        if h == z:
            continue
        c = [((c[i-1] if i else 0)-h*(c[i] if i < len(c) else 0))*pow(z-h, -1, p) % p
             for i in range(len(c)+1)]
    mu[u] = c
for i, j in product(range(4), repeat=2):
    assert sum(mu[v][i]*z**j for v, z in zip(pairs, zs)) % p == int(i == j)


def masked(v, b, x, l):
    return tuple((a+l*s*x) % p for a, s in zip(b, v))


def gate1(v, y, l):
    z = [a*pow(l, -1, p) % p for a in y]
    return (sum(v[i]*z[(i+1) % 3]*z[(i+2) % 3] for i in range(3))-2*prod(z)) % p


def scale_mask(row, l):
    # Formal substitutions of the three bits of each first-pass raw pad.
    # The entries in the row need not be Boolean.
    return [sum(row[1+3*i+j]*(2**j) for j in range(3))*pow(l, -1, p) % p
            for i in range(3)]


def gate2(i, v, table, l, g):
    # Degrees 2 and 3 of the formal child (2*x-1) B_j B_k,
    # B from scale_mask. Do not reduce virtual arguments to Boolean bits.
    out = 0
    for a, b in pairs:
        virtual = [(a*t+2*b*u)*pow(g, -1, p) % p for t, u in zip(*table)]
        z = scale_mask(virtual, l)
        w = mu[v[0]*a, v[1]*b]
        out += z[(i+1) % 3]*z[(i+2) % 3]*(2*virtual[0]*w[3]-w[2])
    return prod(v)*out % p


def public(u, y, Y, l, g):
    signs = [sign(u & (3 << (2*i))) for i in range(3)]
    left = gate1(signs, y, l)
    for i in range(3):
        v = tuple(sign(u & (1 << (2*i+j))) for j in range(2))
        left += gate2(i, v, Y[2*i:2*i+2], l, g)
    return left % p


@lru_cache(maxsize=None)
def terminal(data, raw, l, g):
    # Derive the public correction from the right query alone.
    beta = scale_mask(data, l)
    constant = 2*prod(beta)
    linear = []
    for i in range(3):
        row = {}
        for v in pairs:
            A = [tuple((b+g*s*x) % p for b, x in zip(pads, data))
                 for pads, s in zip(raw[2*i:2*i+2], v)]
            row[v] = gate2(i, v, A, l, g)
        high = sum(prod(v)*value for v, value in row.items())*pow(4, -1, p) % p
        assert high == (2*data[0]-1)*beta[(i+1) % 3]*beta[(i+2) % 3] % p
        constant -= sum(row.values())*pow(4, -1, p)
        for j in range(2):
            linear.append(-sum(v[j]*z for v, z in row.items())*pow(4, -1, p) % p)
    return constant % p, linear


def as_rows(flat):
    return tuple(flat[10*i:10*i+10] for i in range(6))


hist = Counter()
wrong = 0
# Exact selection, not an exhaustion of the 60-coordinate second table.
for alpha, u, s1, s2 in product((0, 1), range(64), (0, 1, 2, 4, 9, 48, 62, 125),
                                (0, 1, 7, 123456, 5**60-1, 5**60, tape(5, 60)-1)):
    x = alpha
    v = [sign(u & (3 << (2*i)))*x for i in range(3)]
    _, f, beta, y = rotate(5, v, s1)
    data = (x,) + sum((digits(c, 2, 3) for c in beta), ())
    v2 = [sign(u & (1 << i))*a for i in range(6) for a in data]
    _, h, b, z = rotate(5, v2, s2)
    hist[f, h] += 1
    # Both endpoints compute all four guesses, including incorrect ones.
    for l, g in product((1, 2), repeat=2):
        left = public(u, y, as_rows(z), l, g)
        c, a = terminal(data, as_rows(b), l, g)
        result = (left+c+sum(sign(u & (1 << j))*w for j, w in enumerate(a))) % p
        match = result == (sign(u)*x) % p
        if (l, g) == (f, h):
            assert match
        elif not match:
            wrong += 1
assert len(hist) == 4 and wrong > 0
print("scaled two-pass decoding F5, all public arguments, selected real tapes",
      sorted(hist.items()), "failed wrong guesses", wrong)
