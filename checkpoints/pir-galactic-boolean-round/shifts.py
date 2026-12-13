"""No nonstandard dependencies. Entries and database indices start at zero."""
from collections import Counter
from itertools import combinations, product
from math import log2


def ones(x):
    while x:
        y = x & -x
        yield y.bit_length()-1
        x ^= y


def action(p):
    tab = [0]
    for i in p:
        tab += [s | (1 << i) for s in tab]
    return tab


def translations(m):
    return [action([i ^ j for i in range(m)]) for j in range(m)]


def affine(m):
    for tup in product(range(1, m), repeat=m.bit_length()-1):
        v = [0]
        for x in tup:
            if x in v:
                break
            v += [c ^ x for c in v]
        else:
            for j in range(m):
                yield action([i ^ j for i in v])


def spaces(m, k):
    for H in combinations(range(m), k):
        free = [[x for x in range(h) if x not in H] for h in H]
        options = [[(1 << h) | sum(x << i for x, i in zip(t, L))
                    for t in product(range(2), repeat=len(L))] for h, L in zip(H, free)]
        for gen in product(*options):
            rows = [0]
            for f in gen:
                rows += [x ^ f for x in rows]
            assert rows == sorted(rows)
            yield tuple(rows)


def orbit(vs, moves):
    avail = set(vs)
    for v in vs:
        if v not in avail:
            continue
        orb = set(tuple(sorted(t[j] for j in v)) for t in moves)
        assert orb <= avail
        avail -= orb
        yield v, len(orb)
    assert not avail


def match(edges, m):
    columns = {}
    rows = [(edges >> (m*i)) & ((1 << m)-1) for i in range(m)]

    def augment(i):
        for j in ones(rows[i]):
            if j not in seen:
                seen.add(j)
                if j not in columns or augment(columns[j]):
                    columns[j] = i
                    return True
        return False

    for i in range(m):
        seen = set()
        if rows[i]:
            augment(i)
    return len(columns)


def census():
    m = 8
    T = translations(m)
    L = list(affine(m))
    assert len(L) == 1344
    for a, b, goal in [(1, 1, 2), (1, 2, 4), (2, 2, 6), (2, 3, 8)]:
        left = list(orbit(list(spaces(m, a)), L))
        right = list(orbit(list(spaces(m, b)), T))
        hist = Counter()
        for u, x in left:
            neighbours = [0]*(1 << m)
            for i, j, f in product(range(m), range(m), u):
                v = (1 << j) ^ T[i ^ j][f]
                assert T[i][f] ^ T[j][v] == 1
                neighbours[v] |= 1 << (m*i+j)
            cache = {}
            for v, y in right:
                E = 0
                for s in v:
                    E |= neighbours[s]
                if E not in cache:
                    cache[E] = match(E, m)
                hist[cache[E]] += x*y
        assert max(hist) == goal
        print((a, b), "orbits", len(left), len(right), "pairs", sum(hist.values()),
              "best", max(hist), "histogram", sorted(hist.items()))


def square():
    m = 8
    T = translations(m)

    def conv(u, v):
        z = 0
        for j in ones(u):
            z ^= T[j][v]
        return z
    rows = range(1 << m)
    C = [[conv(u, v) for v in rows] for u in rows]
    tests = 0
    for u, x, s in product(rows, range(m), range(m)):
        v = T[s][u ^ (1 << x)]
        for mask in range(m):
            f = sum(1 << j for j in range(m) if j & mask == mask)
            test = f ^ (255 if (f >> x) & 1 else 0)
            z, w = test & u, T[s][test] & v
            assert z == T[s][w]
            assert C[z][w] == (z.bit_count() % 2) << s
            if z.bit_count() % 2:
                assert v ^ C[u][C[z][w]] == 1 << (s ^ x)
                tests += 1
    print("isolating products", tests)


def two_cells(n):
    m = 1 << n
    # W has dimension n-1. Two invertible maps L and I+L.
    # L = multiplication by T in F2[T]/(T^(n-1)+T+1).
    def apply(j):
        z = j << 1
        if z >= m//2:
            z ^= (m//2) | 3
        return z
    assert len(set(map(apply, range(m//2)))) == m//2
    assert len({j ^ apply(j) for j in range(m//2)}) == m//2
    # x and y are the local target positions.
    rows = [(0, 0, 0, ()), (1, 1, 1, ())]
    for j in range(1, m//2):
        p, q = 2*j, 2*apply(j)+1
        rows.extend([(p ^ q, p, 0, (p, q)), (p ^ q ^ 1, q, 1, (p, q))])
    assert len(rows) == m
    assert len({y for x, y, u, v in rows}) == len({x for x, y, u, v in rows}) == m
    checks = 0
    for x, y, u, v in rows:
        for i in range(m):
            row = 1 << (i ^ x ^ u)
            for z in v:
                row ^= 1 << (i ^ y ^ z)
            assert row == 1 << i
            checks += 1
    print("m", m, "widths", (n, n, 2, m//2-1), "all edges", checks)


def exponents():
    def H(p):
        return -p*log2(p)-(1-p)*log2(1-p)
    for j in (3, 2):
        lo, hi = 0, .5
        for _ in range(70):
            t = (lo+hi)/2
            if j*H(t) < 1-t:
                lo = t
            else:
                hi = t
        print(f"root {t:.12f}  exponent {(1-t)/(3 if j == 3 else 4):.12f}")


if __name__ == "__main__":
    square()
    for n in [3, 4, 5, 8, 10]:
        two_cells(n)
    census()
    exponents()
