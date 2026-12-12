"""Finite tests for TRANSLATIONS.md. Python 3.10+, no dependencies."""
from itertools import product, combinations
from math import comb
from random import Random


def rref(rows, width, p):
    basis = {}
    for raw in rows:
        row = [x % p for x in raw]
        assert len(row) == width
        for i in sorted(basis):
            x = row[i]
            if x:
                row = [(u-x*v) % p for u, v in zip(row, basis[i])]
        if any(row):
            i = next(i for i, x in enumerate(row) if x)
            a = pow(row[i], -1, p)
            row = [x*a % p for x in row]
            for j, q in list(basis.items()):
                x = q[i]
                if x:
                    basis[j] = [(u-x*v) % p for u, v in zip(q, row)]
            basis[i] = row
    return basis


def kernel(rows, width, p):
    b = rref(rows, width, p)
    out = []
    for j in range(width):
        if j not in b:
            z = [0]*width
            z[j] = 1
            for i, row in b.items():
                z[i] = (-row[j]) % p
            out.append(z)
    return out


def rank(rows, width, p):
    return len(rref(rows, width, p))


def powers(H, p, n):
    prev = [[1]*n]
    for _ in range(p):
        prev = list(rref(([x*y % p for x, y in zip(u, v)]
                          for u in prev for v in H), n, p).values())
    return prev


def all_functions(p, n, H, delta):
    # Eliminate A by requiring A(y+delta(x))-A(delta(x)) in H for every y.
    # Its possible images at y=0, plus H, span every admissible f.
    u = len(delta)
    G = list(product(range(p), repeat=u))
    index = {g: j for j, g in enumerate(G)}
    orth = kernel(H, n, p)
    def positions(y):
        return [index[tuple((d[x]+v) % p for v, d in zip(y, delta))] for x in range(n)]
    first = positions(G[0])
    rows = []
    for y in G[1:]:
        dest = positions(y)
        for z in orth:
            row = [0]*len(G)
            for i, j, w in zip(dest, first, z):
                row[i] += w
                row[j] -= w
            rows.append(row)
    A = kernel(rows, len(G), p)
    possible = H+[[a[i] for i in first] for a in A]
    bound = powers(H, p, n)+delta
    dim = rank(bound, n, p)
    assert rank(bound+possible, n, p) == dim
    return rank(possible, n, p), dim


def product_test(p, d):
    # Work in F_p[M_1,...,M_d]/(M_i^p), with all p^d evaluation labels.
    labels = list(product(range(p), repeat=d))
    n = len(labels)
    H = [[1]*n]+list(map(list, zip(*labels)))
    ann = kernel(powers(H, p, n), n, p)
    assert ann
    rng = Random(1107+p)
    samples = ann+[[sum(t*u for t, u in zip(v, coord)) % p for coord in zip(*ann)]
                   for v in [[rng.randrange(p) for _ in ann] for _ in range(25)]]
    for z in samples:
        f = {(0,)*d: 1}
        for x, m in zip(labels, z):
            for _ in range(m):
                g = dict(f)
                for powers_at, a in f.items():
                    for j, c in enumerate(x):
                        if c and powers_at[j]+1 < p:
                            e = list(powers_at)
                            e[j] += 1
                            e = tuple(e)
                            g[e] = (g.get(e, 0)+a*c) % p
                f = {k: v for k, v in g.items() if v}
        assert f == {(0,)*d: 1}
    print("product", p, d, "coefficients", n, "annihilator", len(ann), "tests", len(samples))


def exhaustive_binary():
    # All 2-bit directions on 6 named points up to a common translation.
    # Arbitrary A, all 16 truth tables, are covered by the linear-system test.
    n = 6
    H = [[1]*n, [0, 1, 0, 1, 0, 1]]
    rows = [[0]+list(b) for b in product(range(2), repeat=n-1)]
    cases = {}
    for d1 in rows:
        for d2 in rows:
            pair = all_functions(2, n, H, [d1, d2])
            cases[pair] = 1+cases.get(pair, 0)
    print("all binary pairs (actual dimension, bound) and counts", sorted(cases.items()))
    assert sum(cases.values()) == 4**(n-1)


def random_tests():
    rng = Random(342)
    for p, u, n in ((2, 5, 17), (3, 3, 19), (5, 2, 27)):
        def rand():
            return [rng.randrange(p) for _ in range(n)]
        cases = []
        for _ in range(35):
            H = [[1]*n, rand(), rand()]
            ds = [rand() for _ in range(u)]
            cases.append(all_functions(p, n, H, ds))
        print("full kernels p,u,points", p, u, n, "trials", len(cases),
              "largest actual", max(a for a,b in cases), "largest bound", max(b for a,b in cases))


def sharpness():
    for b in (3, 4, 5, 6):
        labels = [x for x in product(range(2), repeat=b) if sum(x) <= 2]
        n = len(labels)
        delta = list(map(list, zip(*labels)))
        H = [[1]*n]+delta
        actual, upper = all_functions(2, n, H, delta)
        assert actual == upper == n == 1+b+comb(b, 2)
        print("quadratic equality", b, "dimension", n)


def six_bits():
    # A one-sided halving witness in degree four, using only pair directions.
    # Rows correspond to the public x monomial and the unshifted mask monomial.
    w = 6
    E = [sum(1 << j for j in edge) for edge in combinations(range(w), 2)]
    target = (1 << w)-1
    def cover(mask):
        z = 0
        while mask:
            i = mask & -mask
            z |= E[i.bit_length()-1]
            mask ^= i
        return z
    normal = {(target, 0): 0}
    basis = {}
    variables = []
    solution = None
    for d in (3, 4):
        for indices in combinations(range(len(E)), d):
            c = sum(1 << i for i in indices)
            if cover(c) != target:
                continue
            t = c
            u = 0
            while t:
                z = cover(t)
                if z.bit_count() > 3:
                    u ^= 1 << normal.setdefault((z, c^t), len(normal))
                t = (t-1) & c
            v = 1 << len(variables)
            variables.append(c)
            while u:
                i = u.bit_length()-1
                if i not in basis:
                    basis[i] = u, v
                    if i == 0:
                        solution = [row for j, row in enumerate(variables) if v >> j & 1]
                    break
                a, b = basis[i]
                u ^= a
                v ^= b
            if solution:
                break
        if solution:
            break
    assert solution
    # Independent check by all 2^15 masks and 2^6 targets, bit parallel along mask axis.
    length = 1 << len(E)
    ones = (1 << length)-1
    Y = [ones//((1 << (1<<i))+1) << (1<<i) for i in range(len(E))]
    values = []
    for x in range(1 << w):
        shift = [a ^ (ones if x & e == e else 0) for a, e in zip(Y, E)]
        f = ones if x == target else 0
        for term in solution:
            tmp = ones
            for j, col in enumerate(shift):
                if term >> j & 1:
                    tmp &= col
            f ^= tmp
        values.append(f)
    for bit in range(w):
        for x in range(1 << w):
            if x >> bit & 1:
                values[x] ^= values[x ^ (1<<bit)]
    cap = max(x.bit_count() for x, a in enumerate(values) if a)
    assert cap == 3
    print("six-bit directions (bit masks)", E)
    print("six-bit ANF (monomial masks)", solution)
    print("six-bit pairs checked", length*(1<<w), "residual degree", cap)


if __name__ == "__main__":
    for p, d in ((2, 5), (3, 3), (5, 2)):
        product_test(p, d)
    exhaustive_binary()
    random_tests()
    sharpness()
    six_bits()
    print("PASS")
