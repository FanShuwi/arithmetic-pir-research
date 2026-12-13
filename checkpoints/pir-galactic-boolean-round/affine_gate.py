"""Coverage and 2-adic elimination are separate checks. Standard Python 3."""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb


def words(w, r):
    for piv in combinations(range(w), r):
        free = [(k, j) for k, i in enumerate(piv) for j in range(i+1, w) if j not in piv]
        for bits in range(1 << len(free)):
            b = [1 << i for i in piv]
            for z, (k, j) in enumerate(free):
                b[k] ^= (bits >> z & 1) << j
            yield b


def flats(w):
    for r in range(w+1):
        for b in words(w, r):
            C = [0]
            for a in b:
                C += [x ^ a for x in C]
            radius = max(min((y ^ x).bit_count() for x in C) for y in range(1 << w))
            yield b, radius


def val(z):
    def two(n):
        return (n & -n).bit_length()-1
    return two(z.numerator)-two(z.denominator)


def sat(monomials, A):
    # Eliminate over Q, normalizing a minimal-valuation entry. Every pivot
    # row has 2-integral entries and a unit pivot. Reduce only after this step.
    basis = []
    for s in monomials:
        row = [Fr(int((x & s) == s)) for x in A]
        for j, u in basis:
            if row[j]:
                row = [y-row[j]*z for y, z in zip(row, u)]
        if any(row):
            j = min((i for i in range(len(A)) if row[i]), key=lambda i: val(row[i]))
            basis.append((j, [z/row[j] for z in row]))
    for _, row in basis:
        assert all(z.denominator % 2 for z in row)
        yield sum((z.numerator % 2) << x for x, z in zip(A, row))


def put(B, w):
    while w:
        k = w.bit_length()-1
        if k not in B:
            B[k] = w
            return
        w ^= B[k]


def translate(w, t):
    z = 0
    while w:
        i = w.bit_length()-1
        w ^= 1 << i
        z |= 1 << (i ^ t)
    return z


def check(n):
    possible = [[[False]*(n+1) for _ in range(n+1)] for _ in range(n+1)]
    counts = []
    for w in range(n+1):
        num = 0
        for b, d in flats(w):
            num += 1
            for r in range(len(b), n+1):
                for k in range(d, n+1):
                    possible[k][r][w] = True
        counts.append(num)
    print("linear subspaces tested at each length:", counts)
    for k in range(n+1):
        mono = [s for s in range(1 << n) if s.bit_count() <= k]
        B = {}
        actual = []
        for r in range(n+1):
            for b in words(n, r):
                H = [x for x in range(1 << n) if not any((x & a).bit_count() % 2 for a in b)]
                rows = list(sat(mono, H))
                for t in range(1 << n):
                    for z in rows:
                        put(B, translate(z, t))
            w = max(i for i, ok in enumerate(possible[k][r]) if ok)
            assert len(B) == sum(comb(n, j) for j in range(w+1))
            if r == 1:
                assert w == min(n, 2*k+1)
            actual.append(len(B))
            if len(B) == 1 << n:
                actual.extend([1 << n]*(n-r))
                break
        print("k =", k, "saturation ranks by r:", actual)


def protocol():
    # H is a parity class. Both classes use floor(L/2) mod 2.
    X = range(8)
    cols = []
    for S in X:
        for s in (0, 1):
            a = [(1-s)]+[S >> j & 1 for j in range(3)]
            c = [-s]+[S >> j & 1 for j in range(3)]
            truth = 0
            for x in X:
                m = (x & S).bit_count()
                g = (1-s+m) % 2
                assert not g or (m-s) % 2 == 0
                truth |= (g*((m-s)//2 % 2)) << x
            cols.append((a, c, truth))
    cols.extend([([1, 0, 0, 0], [2]+[0]*3, 255)])
    cols.extend([([1, 0, 0, 0], [0]+[2*int(j == i) for j in range(3)],
                  sum((x >> i & 1) << x for x in X)) for i in range(3)])
    B, keep = {}, []
    for a, c, z in cols:
        m = len(B)
        put(B, z)
        if len(B) != m:
            keep.append((a, c, z))
    assert len(B) == 8
    def dot(c, y):
        return sum(t*r for t, r in zip(c, y))
    def pack(a):
        return sum((z % 2) << i for i, z in enumerate(a))
    def answer(y, weights):
        res = 0
        for j, (a, c, z) in enumerate(keep):
            if (weights >> j & 1) and (dot(c, y) % 4 >> 1):
                res ^= pack(a)
        return res

    names = list(product(range(4), repeat=4))
    queries = [[tuple((r+z) % 4 for r, z in zip(y, [1]+[x >> j & 1 for j in range(3)]))
                for y in names] for x in X]
    assert all(set(q) == set(names) for q in queries)
    seen, count = set(), 0
    for W in range(256):
        D = 0
        for j, (_, _, z) in enumerate(keep):
            if W >> j & 1:
                D ^= z
        seen.add(D)
        table = {y: answer(y, W) for y in names}
        for x in X:
            for i, y in enumerate(names):
                z = table[queries[x][i]] ^ table[y]
                assert (z & (1+2*x)).bit_count() % 2 == D >> x & 1
                count += 1
    assert len(seen) == 256
    print("8-bit protocol, all database/target/seed checks:", count)


def odd_classes():
    for k in range(1, 20):
        for m in range(2*k+9):
            assert comb(m//2, k) % 2 == comb(m, 2*k) % 2
            assert m*comb(m, 2*k) % 2 == comb(m, 2*k+1) % 2
    print("parity-class binomials through k = 19 verified")


if __name__ == "__main__":
    check(5)
    odd_classes()
    protocol()
