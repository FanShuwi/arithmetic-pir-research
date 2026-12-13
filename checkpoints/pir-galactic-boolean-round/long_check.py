"""Finite tests for LONG. Uses the independently tested field in packing.py."""
from collections import Counter
from itertools import combinations, product
from math import comb
from random import Random
from packing import Field, add

f = Field(0b111)


def subsets(a):
    mask = a
    while a:
        yield a
        a = (a-1) & mask
    yield 0


def evaluate(p, z):
    def term(a, c):
        while a:
            j = (a & -a).bit_length()-1
            c = f.m[c][z[j]]
            a ^= 1 << j
        return c
    return add(term(a, c) for a, c in p.items())


def anf(vals):
    a = list(vals)
    n = len(vals).bit_length()-1
    assert len(vals) == 1 << n
    for i in range(n):
        for j in range(1 << n):
            if j >> i & 1:
                a[j] ^= a[j ^ (1 << i)]
    return {i: x for i, x in enumerate(a) if x}


def periods(n, ps):
    vals = [[add(p.get(j, 0) for j in subsets(i)) for i in range(1 << n)]
            for p in ps]
    ok = {}
    for v in range(1 << n):
        if all(all(b[j] ^ b[j ^ v] == b[0] ^ b[v]
                   for j in range(1 << n)) for b in vals):
            ok[v] = tuple(b[0] ^ b[v] for b in vals)
    return ok


def eliminate(n, ps, ok):
    nonbinary = 0
    steps = 0
    while any(j.bit_count() > 1 for p in ps for j in p):
        d = max(j.bit_count() for p in ps for j in p)
        mat = []
        for p in ps:
            for idx in combinations(range(n), d-1):
                i = sum(1 << a for a in idx)
                mat.append([0 if i >> j & 1 else p.get(i | (1 << j), 0)
                            for j in range(n)])
        reduced = f.eliminate(mat, n)
        piv = {next(j for j, y in enumerate(row) if y): row for row in reduced}
        assert len(piv) >= d
        free = [j for j in range(n) if j not in piv]
        sub = []
        for z in range(1 << len(free)):
            w = [0]*n
            for j, pos in enumerate(free):
                w[pos] = z >> j & 1
            for i, row in piv.items():
                w[i] = add(row[j] for j in free if w[j])
            nonbinary += any(y > 1 for y in w)
            sub.append(w)
        short = {}
        for v, label in ok.items():
            z = sum(((v >> pos) & 1) << j for j, pos in enumerate(free))
            assert all((v >> j & 1) == sub[z][j] for j in range(n))
            short[z] = label
        ps = [anf([evaluate(p, w) for w in sub]) for p in ps]
        assert all(j.bit_count() < d for p in ps for j in p)
        n, ok = len(free), short
        new = periods(n, ps)
        assert all(new[w] == y for w, y in ok.items())
        steps += 1
    for v, label in ok.items():
        assert tuple(add(p.get(1 << j, 0) for j in range(n) if v >> j & 1)
                     for p in ps) == label
    return steps, nonbinary


def test_periods():
    # Every scalar Boolean polynomial on four mask bits (including constants).
    hist = Counter()
    for word in range(1 << 16):
        ps = [{i: 1 for i in range(16) if word >> i & 1}]
        ok = periods(4, ps)
        if len(ok) == 1:
            continue
        s, b = eliminate(4, ps, ok)
        assert not b
        hist[s] += 1
    print("four-bit tables with a nonzero linear structure", sorted(hist.items()))
    # GF(4) examples with known periods, radical substitutions and multiple stages.
    rng = Random(110242)
    hist = Counter()
    out = 0
    for j in range(240):
        n = 7
        v = rng.randrange(1, 1 << n)
        ps = []
        for i in range(1 + j % 3):
            b = [rng.randrange(4) for _ in range(1 << n)]
            label = rng.randrange(4)
            for a in range(1 << n):
                if a < a ^ v:
                    b[a ^ v] = b[a] ^ label
            ps.append(anf(b))
        if j % 2:
            # Disjoint high and lower components, leave two free coordinates.
            ps = [{0b00111: 1, 0b01011: 2, 0b110000: 3, 0b1000000: 1}]
        s, b = eliminate(n, ps, periods(n, ps))
        hist[s] += 1
        out += b
    print("GF(4) tests by elimination steps", sorted(hist.items()),
          "nonbinary evaluation points", out)
    assert out > 0 and max(hist) > 1


def test_straighten():
    n, r = 7, 2
    rng = Random(772535)
    family = [j for j in range(1 << n) if j.bit_count() <= r]
    # Powers of two are positive separating weights in this finite check.
    total, largest = 0, 0
    for u in range(2, 11):
        l = max(j for j in range(n+1) if comb(j, r) <= u)
        for _ in range(10):
            pts = rng.sample(range(1 << n), u)
            rows = {a: [int((x & a) == a) for x in pts] for a in family}
            piv = {}
            rewrite = {}
            for a in family:
                row = rows[a][:]
                c = {a}
                while any(row):
                    i = row.index(1)
                    if i not in piv:
                        piv[i] = row, c
                        break
                    b, p = piv[i]
                    c ^= p
                    row = [x ^ y for x, y in zip(b, row)]
                else:
                    rewrite[a] = c - {a}
                    assert all(b < a for b in rewrite[a])
            reduced = {}
            for m in range(1 << n):
                if m.bit_count() <= l:
                    reduced[m] = {m}
                else:
                    a = next(s for s in subsets(m) if s in rewrite)
                    c = set()
                    for b in rewrite[a]:
                        assert (m ^ a) | b < m
                        c ^= reduced[(m ^ a) | b]
                    reduced[m] = c
                assert all(b.bit_count() <= l for b in reduced[m])
                for x in pts:
                    assert int((m & x) == m) == add(int((b & x) == b)
                                                   for b in reduced[m])
                    total += 1
                largest = max(largest, len(reduced[m]))
    print("straightening equality checks", total, "largest output support", largest)


def test_pairs():
    for mod in [0b111, 0b1011, 0b10011, 0b100101]:
        k = Field(mod)
        # Canonical affine interpolation. The off-diagonal divided differences
        # are fixed. On the diagonal take the derivative of the trace polynomial.
        slope = [[k.m[k.tr[x] ^ k.tr[y]][k.inv[x ^ y]] if x != y else 1
                  for y in k.elements] for x in k.elements]
        const = [[k.tr[x] ^ k.m[x][slope[x][y]] for y in k.elements]
                 for x in k.elements]
        assert all(const[x][y] ^ k.m[y][slope[x][y]] == k.tr[y]
                   for x in k.elements for y in k.elements)
        print("trace interpolation q", k.q, "ranks of slope and constant",
              len(k.eliminate(slope, k.q)), len(k.eliminate(const, k.q)))


def test_powers():
    k = Field(0b1011)
    rng = Random(9117)
    # Divide directly, including cases with collisions and repeated columns.
    checked = 0
    for m in (1, 2, 3, 4):
        for w in (1, 2, 3, 4):
            q = k.q
            p = [rng.randrange(q) for _ in range(q)]
            for cols in product(k.elements, repeat=m):
                r = list(p)
                mod = [1]
                for c in cols:
                    z = k.power(c, w)
                    out = [0]*(len(mod)+w)
                    for j, a in enumerate(mod):
                        out[j] ^= k.m[a][z]
                        out[j+w] ^= a
                    mod = out
                while len(r) >= len(mod):
                    j = len(r)-len(mod)
                    a = r[-1]
                    for i, b in enumerate(mod):
                        r[i+j] ^= k.m[a][b]
                    assert r.pop() == 0
                assert len(r) <= m*w
                for c in set(cols):
                    assert k.value(r, c) == k.value(p, c)
                checked += 1
            powers = [[k.power(c, w*l) for c in k.elements] for l in range(1+(q-1)//w)]
            if w & (w-1) == 0:
                assert len(k.eliminate(powers, q)) == len(powers)
    print("remainder checks including repeated columns", checked)


if __name__ == "__main__":
    test_periods()
    test_straighten()
    test_pairs()
    test_powers()
