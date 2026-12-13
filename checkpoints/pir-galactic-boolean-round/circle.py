"""Finite, exact checks for CIRCLE. Python 3.10+, no external dependencies."""

from fractions import Fraction
from itertools import product


def rank(rows, mod=0):
    if not rows:
        return 0
    a = [[x % mod if mod else Fraction(x) for x in row] for row in rows]
    k = 0
    for j in range(len(a[0])):
        p = next((r for r in range(k, len(a)) if a[r][j]), None)
        if p is None:
            continue
        a[p], a[k] = a[k], a[p]
        scale = pow(a[k][j], -1, mod) if mod else 1/a[k][j]
        a[k] = [b*scale for b in a[k]]
        for r in range(k+1, len(a)):
            if a[r][j]:
                row = [x-a[r][j]*y for x, y in zip(a[r], a[k])]
                a[r] = [x % mod for x in row] if mod else row
        k += 1
    return k


def four():
    left = [(2, 2, 2, 1), (2, 1, 2, 3), (0, 2, 0, 1), (0, 1, 0, 3)]
    right = [(0, 2, 2, 1), (2, 1, 0, 3), (2, 2, 0, 1), (0, 1, 2, 3)]
    rows, targets, lifted = [], [], []
    tests = 0
    for s, t in product(range(4), repeat=2):
        i = (s+t) % 4
        a, b = [(1, -1), (2, 2), (1, -1), (2, 0) if s % 2 == 0 else (0, 2)][i]
        q = [0]*8
        q[s], q[4+t] = a, b
        rows.append(q)
        z = [a*x+b*y for x, y in zip(left[s], right[t])]
        unit = [int(j == i) for j in range(4)]
        assert [x % 4 for x in z] == [2*j for j in unit]
        targets.append(unit)
        lifted.append([x//2 for x in z])
        for d in product((0, 1), repeat=4):
            l = sum(x*y for x, y in zip(d, left[s])) % 4
            r = sum(x*y for x, y in zip(d, right[t])) % 4
            assert (a*l+b*r) % 4 == 2*d[i]
            tests += 1
    r = rank(rows)
    assert rank([x+y for x, y in zip(rows, lifted)]) == r
    assert rank([x+y for x, y in zip(rows, targets)], 2) > rank(rows, 2)
    print("actual database/edge tests", tests)
    print("rank Q(A), Q(A|lift), F2(A), F2(A|J)", r,
          rank([x+y for x, y in zip(rows, lifted)]),
          rank(rows, 2), rank([x+y for x, y in zip(rows, targets)], 2))
    possible = 0
    for x, y in product(range(16), repeat=2):
        if all(any((1 << t) in (x, z, x ^ z)
                   and (1 << ((1+t) % 4)) in (y, z, y ^ z)
                   for z in range(16)) for t in range(4)):
            possible += 1
    print("binary candidates on the first two left rows", possible, "of", 16**2)
    assert possible == 0


def tree(p, exp, n):
    q = p**exp
    zero = (0,)*n

    def mul(x, a):
        return tuple((a*j) % q for j in x)

    def sub(x, y):
        return tuple((a-b) % q for a, b in zip(x, y))

    vectors = list(product(range(q), repeat=n))
    node = {x: min(mul(x, k) for k in range(1, q) if k % p) for x in vectors}
    nodes = set(node.values())
    parent = {c: node[mul(c, p)] for c in nodes if c != zero}
    path = {}
    pivot = {}

    def normalize(c):
        v = tuple(x//(q//p) for x in c)
        j = next(i for i, x in enumerate(v) if x)
        return j, tuple(x*pow(v[j], -1, p) % p for x in v)

    for c in nodes:
        seq = [c]
        while seq[-1] != zero:
            seq.append(parent[seq[-1]])
        path[c] = seq[::-1]
        pivot[c] = normalize(seq[-2])[0] if c != zero else None

    labels = {}
    for c in nodes:
        ch = sorted(w for w in parent if parent[w] == c)
        if not ch:
            continue
        if c == zero:
            for a in ch:
                labels[a] = normalize(a)[1]
        else:
            j, w = normalize(path[c][1])
            zs = [next(x for x in vectors if node[x] == a and mul(x, p) == c)
                  for a in ch]
            for a, x in zip(ch, zs):
                d = [y//(q//p) for y in sub(x, zs[0])]
                labels[a] = tuple((l-d[j]*h) % p for l, h in zip(d, w))
        assert len({labels[a] for a in ch}) == len(ch)

    exceptions, cuts = 0, 0
    for x in vectors:
        for i in range(n):
            delta = tuple((q//p)*int(j == i) for j in range(n))
            y = sub(x, delta)
            # x,y are already the multiplied vectors. Check all extensions
            # to possible original cyclic vertex groups by the path property.
            u, v = node[x], node[y]
            if i in (pivot[u], pivot[v]):
                exceptions += 1
                continue
            assert u != v and parent[u] == parent[v]
            assert [j for j, (l, r) in enumerate(zip(labels[u], labels[v]))
                    if l != r] == [i]
            cuts += 1
    print("p, exponent, coordinates", p, exp, n, "nodes", len(nodes),
          "pivot", exceptions, "coordinate cuts", cuts)


def packing(b):
    q = 1 << (16*b+1).bit_length()
    den = 2*q**(b-1)
    high = 0
    for y in product((0, 1), repeat=b):
        phase = sum(t*q**(b-1-j) for j, t in enumerate(y))
        for coeff in product((0, 1), repeat=b):
            a = sum(t*q**j for j, t in enumerate(coeff))
            expected = sum(l*r for l, r in zip(y, coeff)) % 2
            residue = (a*phase - expected*(den//2)) % den
            high = max(high, residue)
    assert high*32 < den
    print("b,Q,fractional bits,max one-side tail", b, q,
          den.bit_length()-1, Fraction(high, den))


if __name__ == "__main__":
    four()
    for params in [(2, 3, 3), (3, 2, 3), (5, 2, 2)]:
        tree(*params)
    packing(5)
    packing(8)
