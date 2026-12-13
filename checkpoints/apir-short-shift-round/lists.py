"""One-hot shifts and list interpolation. Python 3.10+, standard library only."""
from itertools import product, combinations
from collections import Counter
from functools import reduce
from operator import xor
from hashlib import sha256
from math import comb
from random import Random
from sys import argv


def gf(x, y, modulus):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x *= 2
        if x.bit_length() == modulus.bit_length():
            x ^= modulus
    return z


def subs(m):
    v = m
    yield v
    while v:
        v = (v - 1) & m
        yield v


def test(n, trials):
    # The short code is over GF(4). It uses evaluations of degree <= 1 (n=4)
    # or degree <= 2 plus the two extra coordinates of the hyperoval (n=6).
    k = n // 2
    assert n in (4, 6)
    N = 1 << n
    q = 4
    mod = 19 if n == 4 else 67
    mul = [[gf(i, j, mod) for j in range(N)] for i in range(N)]
    inv = [0] + [r.index(1) for r in mul[1:]]
    mt = [bytes(row + [0] * (256-N)) for row in mul]

    def scale(a, y):
        return int.from_bytes(y.to_bytes(N, "little").translate(mt[a]), "little")

    def code(a):
        x, y, z = a % 4, (a >> 2) % 4, a >> 4
        vals = tuple(x ^ gf(y, t, 7) ^ gf(z, gf(t, t, 7), 7) for t in range(4))
        return vals if n == 4 else vals + (z, y)

    words = [code(a) for a in range(N)]
    assert len(set(words)) == N
    for I in combinations(range(n), k):
        assert len({tuple(w[j] for j in I) for w in words}) == N
    full = {}
    for z in product(range(q), repeat=n):
        full[z] = [a for a, w in enumerate(words)
                   if sum(i == j for i, j in zip(z, w)) >= k]
    d = max(map(len, full.values()))
    count = Counter(map(len, full.values()))
    print("n =", n, "k =", k, "q =", q, "list size histogram", sorted(count.items()))
    print("left words", sum(comb(n, i) for i in range(k)), "right words", d,
          "upload/site", n*q, "bits/word", n,
          "total bits", 2*n*q+n*(d+sum(comb(n, i) for i in range(k))), flush=True)
    xs = [1 << (8*i) for i in range(N)]  # independent unit columns

    def evaluate(poly, a):
        y = 0
        for c in reversed(poly):
            y = scale(a, y) ^ c
        return y

    def fit(labels, M):
        # Newton interpolation without any assumption on the order.
        p = [0] * d
        prod = [1]
        for a in labels:
            delta = M[a] ^ evaluate(p, a)
            factor = inv[evaluate(prod, a)]
            delta = scale(factor, delta)
            for i, y in enumerate(prod):
                p[i] ^= scale(y, delta)
            prod = [mul[y][a] ^ x for x, y in zip([0]+prod, prod+[0])]
        for a in labels:
            assert evaluate(p, a) == M[a]
        return p

    for S in range(N):
        assert set(subs(S)) == {i for i in range(N) if i & S == i}
    pre = []
    incidences = 0
    for S in range(N):
        if S.bit_count() < k:
            continue
        I = [j for j in range(n) if S >> j & 1]
        M = [reduce(xor, (xs[a ^ z] for z in subs(S))) for a in range(N)]
        B = {}
        for z in product(range(q), repeat=len(I)):
            labels = [a for a, w in enumerate(words)
                      if sum(w[i] == t for i, t in zip(I, z)) >= k]
            assert len(labels) <= d
            B[z] = fit(labels, M)
            incidences += len(labels)
        pre.append((I, B))
    print("exact coefficient interpolations verified", incidences, "x", N, "columns", flush=True)
    options = {bits: [j for j in range(q) if bits >> j & 1] for bits in range(1 << q)}

    def reply(v):
        p = [0]*d
        for I, B in pre:
            for z in product(*(options[v[j]] for j in I)):
                for l, x in enumerate(B[z]):
                    p[l] ^= x
        return p

    def ctr(db, v):
        return reduce(xor, (mul[x][y] for x, y in zip(db, v.to_bytes(N, 'little'))))

    def complete(wire, u):
        out = []
        for j in range(n):
            bits = (wire >> (3*j)) & 7
            parity = (bits.bit_count() ^ (u >> j)) & 1
            out.append(bits | (parity << 3))
        return tuple(out)

    def encode(bits):
        return sum((x & 7) << (3*j) for j, x in enumerate(bits))

    table = {}
    if trials == 0:
        # Each right query is used for all a, so table it once.
        for u, t in product(range(N), range(1 << (3*n))):
            v = complete(t, u)
            y = reply(v)
            table[v] = [evaluate(y, a) for a in range(N)]
    rng = Random(20261213)
    example = False
    cnt = 0
    db = [sha256(str(i).encode()).digest()[0] % N for i in range(N)]
    for a in range(N):
        seeds = range(1 << (3*n)) if not trials else [rng.randrange(1 << (3*n)) for _ in range(trials)]
        for t in seeds:
            beta = complete(t, 0)
            V = []
            vals = []
            for u in range(N):
                v = tuple(b ^ ((u >> j & 1) << words[a][j]) for j, b in enumerate(beta))
                assert v == complete(encode(v), u)
                assert tuple(w ^ ((u >> j & 1) << words[a][j]) for j, w in enumerate(v)) == beta
                Y = table[v][a] if not trials else evaluate(reply(v), a)
                vals.append(xs[a ^ u] ^ Y)
                V.append(v)
            coef = vals.copy()
            for j in range(n):
                for s in range(N):
                    if s >> j & 1:
                        coef[s] ^= coef[s ^ (1 << j)]
            assert all(c == 0 for I, c in enumerate(coef) if I.bit_count() >= k)
            for u in range(N):
                left = reduce(xor, (coef[I] for I in subs(u) if I.bit_count() < k))
                assert left == vals[u]
                cnt += N
                if not example and a == 3 and u == 5:
                    right = evaluate(reply(V[u]), a)
                    A = ctr(db, left)
                    B = ctr(db, right)
                    assert A ^ B == db[a ^ u]
                    print("sample index", a ^ u, "L", (a, t), "R", (u, encode(V[u])),
                          "contractions", A, B, "record", db[a ^ u], flush=True)
                    example = True
    print("unit checks", cnt, "all seeds" if not trials else "sampled pads", flush=True)


if __name__ == "__main__":
    test(4, 0)
    if "short" not in argv:
        test(6, 1)
    print("PASS")
