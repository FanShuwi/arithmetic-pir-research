"""Finite checks for ORBITAL.md. Standard library, no table lookups."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, prod


def apply(cols, x):
    out = 0
    for i, y in enumerate(cols):
        if x >> i & 1:
            out ^= y
    return out


def gl(m):
    def build(cols, span):
        if len(cols) == m:
            yield cols
            return
        for a in range(1, 1 << m):
            if a not in span:
                yield from build(cols+(a,), span | {y ^ a for y in span})
    yield from build((), {0})


def off(cols):
    return tuple(v & ~(1 << j) for j, v in enumerate(cols))


def test_gl(m):
    d = {}
    count = 0
    for c in gl(m):
        count += 1
        d.setdefault(off(c), c)
    n = m*(m-1)
    assert len(d) == 1 << n
    size = 1 << m
    assert count == prod(size - (1 << j) for j in range(m))
    reads = 0
    for db, p in d.items():
        image = [apply(p, x) for x in range(size)]
        assert len(set(image)) == size
        for j in range(m):
            pair = list((r, r ^ (1 << j)) for r in range(size))
            assert sorted(y for x, y in pair) == list(range(size))
            for x, y in pair:
                rec = (image[x] ^ image[y]) & ~(1 << j)
                assert rec == db[j]
                reads += m-1
    print("GL", m, "order", count, "databases", len(d), "reads", reads)


def seven():
    pts = tuple(range(1, 8))
    group = [tuple(apply(c, i) for i in pts) for c in gl(3)]
    triples = list(combinations(pts, 3))

    def rec(prev, used):
        if len(prev) == 7:
            yield prev
            return
        for t in triples:
            if prev and prev[-1] >= t:
                continue
            pairs = set(combinations(t, 2))
            if not pairs & used:
                yield from rec(prev+[t], used | pairs)

    def patterns(sets):
        cells = [(1 << len(group))-1]
        for j, s in enumerate(sets):
            b = words[j, s]
            cells = [z for x in cells for z in (x & b, x & ~b) if z]
        return len(cells)

    words = {(j, s): sum(1 << k for k, p in enumerate(group) if p[j] in s)
             for j in range(7) for s in triples}
    planes = list(rec([], set()))
    # Normalize the input labels by GL(3,2). First two tests at 1,2.
    # One of the other five goes to 3. First remaining test goes to 4.
    hist = Counter()
    for plane in planes:
        for j in range(2, 7):
            rem = [s for t, s in enumerate(plane) if t >= 2 and t != j]
            for perm in permutations(rem[1:]):
                hist[patterns(plane[:2]+[plane[j], rem[0]]+list(perm))] += 1
    assert len(planes) == 30 and sum(hist.values())*168 == 30*factorial(7)
    assert max(hist) == 114
    print("Fano candidates", len(planes), "orbits", sum(hist.values()),
          "patterns min/max", min(hist), max(hist))


def minus():
    pts = list(product(range(5), repeat=2))

    def color(x):
        return min(x, tuple(-z % 5 for z in x))

    def add(x, y):
        return tuple((a+b) % 5 for a, b in zip(x, y))

    def sub(x, y):
        return tuple((a-b) % 5 for a, b in zip(x, y))

    def move(v, w):
        x, y = w
        if v & 1:
            x, y = 2*x, -2*y
        if v & 2:
            x, y = y, -x
        if v & 4:
            x, y = 2*x, 2*y
        return (x % 5, y % 5)

    colors = sorted({color(x) for x in pts})
    Q = [{c: color(move(i, c)) for c in colors} for i in range(8)]
    assert len(colors) == 13 and len({tuple(q.values()) for q in Q}) == 8
    for i, j, c in product(range(8), range(8), colors):
        assert Q[i][Q[j][c]] == Q[i ^ j][c]
    # Find three independent linear tests determined by a single image each.
    tests = {}
    for chi in range(1, 8):
        for c in colors:
            d = {Q[i][c]: (chi & i).bit_count() % 2 for i in range(8)}
            if all(d[Q[i][c]] == (chi & i).bit_count() % 2 for i in range(8)):
                tests[chi] = (c, d)
                break
    basis = next(p for p in combinations(tests, 3) if p[0] ^ p[1] != p[2])
    enc = {tuple((z & i).bit_count() % 2 for z in basis): i for i in range(8)}
    assert len(enc) == 8
    reads = 0
    for db, i in enc.items():
        for j, chi in enumerate(basis):
            c, dec = tests[chi]
            assert {add(x, c) for x in pts} == set(pts)
            for x in pts:
                y = add(x, c)
                assert dec[color(sub(move(i, y), move(i, x)))] == db[j]
                reads += 1
    print("signed differences F5^2", "colors", len(colors), "tests", basis, "reads", reads)


def shear():
    # F2^2 base, F2^2 fibre. All spanning triples of nonzero controls.
    cases = Counter()
    for beta in product(range(1, 4), repeat=3):
        if len(set(beta)) == 1:
            continue
        tests = list(zip((1, 2, 3), beta))
        image = {}
        for f in product(range(4), repeat=4):
            word = [tuple((z & (f[x] ^ f[x ^ v])).bit_count() % 2 for x in range(4))
                    for v, z in tests]
            if any(len(set(w)) > 1 for w in word):
                continue
            out = tuple(w[0] for w in word)
            image[f] = out
        W = [f for f, v in image.items() if not any(v)]
        assert len(image) == len(W)*len(set(image.values()))
        for f in product(range(4), repeat=4):
            cond = all(tuple(f[x] ^ f[x ^ t] for x in range(4)) in W for t in (1, 2))
            assert cond == (f in image)
        cases[len(W), len(set(image.values()))] += 1
    print("shear (kernel, quotient):", sorted(cases.items()))


def quadratic():
    # F2^3 base. Check all 128 lift representatives and all target-seed pairs.
    def rank(rows):
        p = {}
        for a in rows:
            while a:
                j = a.bit_length()
                if j in p:
                    a ^= p[j]
                else:
                    p[j] = a
                    break
        return len(p)

    def q(r):
        return sum(1 << j for j in range(3) if r | (1 << j) == 7)

    kernel = []
    scalar = []
    for v in range(1, 8):
        row = [(v << (3*r)) ^ (v << (3*(r ^ v))) for r in range(8)]
        kernel += row
        scalar += [w ^ row[0] for w in row]
    assert rank(kernel) == 18 and rank(scalar) == 11
    lifts = []
    for j in range(3):
        for k in range(j+1):
            lifts.append(tuple(((r >> j) & 1) << k for r in range(8)))
    lifts.append(tuple(q(r) for r in range(8)))
    seen = set()
    seen_linear = set()
    for code in range(128):
        f = [apply(tuple(w[r] for w in lifts), code) for r in range(8)]
        word = tuple((v & f[v]).bit_count() % 2 for v in range(1, 8))
        seen.add(word)
        if code < 64:
            seen_linear.add(word)
        for v in range(1, 8):
            for r in range(8):
                assert (v & (f[r] ^ f[r ^ v])).bit_count() % 2 == word[v-1]
    assert (len(seen_linear), len(seen)) == (64, 128)
    print("quadratic", "kernel dim", 24-rank(kernel), "affine", len(seen_linear),
          "total", len(seen), "reads", 128*7*8)


if __name__ == "__main__":
    for m in (2, 3, 4):
        test_gl(m)
    seven()
    minus()
    shear()
    quadratic()
