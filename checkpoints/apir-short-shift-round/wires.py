"""Transmit packed words and actual GF(8) records. Python 3.10+, stdlib."""
from itertools import product
from random import Random
from reciprocal import Series, bits, client, length, server, shifted, terms, xor


# GF(8) = F2[g]/(g^3+g+1). Words use coordinates 1,g,g^2 in low-to-high order.
def mul(a, b):
    c = 0
    for _ in range(3):
        if b & 1:
            c ^= a
        a <<= 1
        if a & 8:
            a ^= 11
        b >>= 1
    return c


def pack(r, rows):
    value = sum(1 << (r.P*j+i) for j, row in enumerate(rows)
                for i, index in enumerate(r.indices) if index in row)
    return tuple((value >> j) & 7 for j in range(0, r.P*(r.n+1), 3))


def unpack(r, words):
    assert all(0 <= v < 8 for v in words)
    value = sum(v << (3*j) for j, v in enumerate(words))
    assert value.bit_length() <= (r.n+1)*r.P
    return tuple(frozenset(k for i, k in enumerate(r.indices)
                           if value >> (r.P*j+i) & 1) for j in range(r.n+1))


def slots(r, levels):
    D = 1 << (levels-1)
    return [(S, (k,)+c)
            for S in range(1 << r.n) if S.bit_count() <= D-1-r.t
            for k in range(D)
            for c in product(range(k*(r.B-1)+1), repeat=r.h)]


def respond(r, q, db, records, coords):
    # Server never receives x. Use the actual record values as coefficients.
    Y = unpack(r, q)
    weighted = [(a, b, key, xor(db[j] for j in bits(v))) for a, b, key, v in records]
    raw = server(r, weighted, Y)
    assert raw.keys() <= set(coords)
    return tuple(raw.get(name, 0) for name in coords)


def weights(r, x, coords):
    # Independent multinomial expansion via binary digits of k.
    H = {}
    for k in set(k for S, (k, *c) in coords):
        coeffs = {}
        for v in product(tuple(bits(x)), repeat=k.bit_count()):
            c = tuple(sum((1 << bit) * r.digits[i][j]
                          for bit, i in zip(bits(k), v)) for j in range(r.h))
            coeffs[c] = 1 ^ coeffs.get(c, 0)
        H[k] = coeffs
    return [int(S & x == S) * H[e[0]].get(e[1:], 0) for S, e in coords]


def readable(w):
    return ''.join(map(str, w))


def check(n, t, h, levels, seed, detailed):
    r = Series(n, t, h)
    D = 1 << (levels-1)
    rng = Random(seed)
    coords = slots(r, levels)
    V, U = length(r, levels), r.P*(n+1)
    assert V == len(coords)
    records = terms(n, t, levels)
    db = tuple(rng.randrange(8) for _ in range(1 << n))
    rows = tuple(frozenset(i for i in r.indices if rng.getrandbits(1))
                 for _ in range(n+1))
    left = pack(r, rows)
    assert rows == unpack(r, left)
    a = respond(r, left, db, records, coords)
    assert len(left) == (U+2)//3 and len(a) == V
    print("GF(8) n,t,h,D", n, t, h, D, "per site", U, "upload bits", len(left),
          "packed words", V, "reply words")
    print("both sites bits using raw queries", 2*U+6*V, "padded words",
          2*(len(left)+V), "padded bits", 6*(len(left)+V))
    print("database", readable(db), "left query", readable(left), "left reply", readable(a))
    for x in range(1 << n):
        right = pack(r, shifted(r, rows, x))
        b = respond(r, right, db, records, coords)
        assert len(right) == len(left) and len(b) == len(a)
        w = weights(r, x, coords)
        out = xor(mul(k, i ^ j) for i, j, k in zip(a, b, w))
        decoded = [client(r, D, x, dict(zip(coords, vec))) for vec in (a, b)]
        assert out == xor(decoded) == db[x]
        if detailed or x == 5:
            print("x", x, "right query", readable(right), "right reply", readable(b),
                  "weights", readable(w), "parts", *decoded, "result", out)
    print("all", 1 << n, "labels passed")


if __name__ == "__main__":
    assert all({mul(a, b) for b in range(8)} == set(range(8)) for a in range(1, 8))
    check(2, 1, 1, 2, 2026, True)
    check(3, 2, 2, 3, 1213, False)
    check(5, 2, 3, 3, 23, False)
