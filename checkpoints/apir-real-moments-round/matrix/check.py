from itertools import product
from math import comb


def binary_basis(rows):
    pivots = {}
    for v in rows:
        while v:
            p = v.bit_length() - 1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                break
    return pivots


def contained(v, basis):
    while v:
        p = v.bit_length() - 1
        if p not in basis:
            return False
        v ^= basis[p]
    return True


def check_dirty():
    m = 8
    directions = [(1, 1, 2), (2, 1, 3), (1, 4, 1)]
    odd_off = sum(d[w] % 2 for j, d in enumerate(directions)
                  for w in range(3) if w != j)
    tested = dirty = 0

    def nuisance(w, t):
        return ((w + 2) * (t + 1) ** 2 + (t >> 2)) % 13

    for q in product(range(m), repeat=3):
        for j, d in enumerate(directions):
            sign = 1 if q[j] % 2 == 0 else -1
            for w in range(3):
                start, end = q[w], (q[w] + d[w]) % m
                a = nuisance(w, end) - nuisance(w, start)
                b = a + (w == j) * ((end % 2) - (start % 2))
                assert sign * (b - a) == (w == j)
                if w != j and a:
                    dirty += 1
                tested += 1
    assert odd_off == 3 and dirty
    for j, d in enumerate(directions):
        for w, h in enumerate(d):
            f = [int(w == j) * (t % 2) for t in range(m)]
            if j != w and h % 2:
                assert all(f[(t+h) % m] == f[t] for t in range(m))
                assert f[1] == f[0]
            assert (d[w] % 2) * (f[1] - f[0]) == (j == w)
    print(f"dirty joint rows: {tested} column checks, {dirty} nonzero off-target nuisance terms; {odd_off} odd off-target pairs")
    # Cyclic telescoping distinguishes the coefficient rings.
    differences = [((t+1) % m) % 2 - t % 2 for t in range(m)]
    assert sum(differences) == 0 and len(set(differences)) == 2
    assert {x % 2 for x in differences} == {1}
    print("constant unit difference over F2 on an 8-cycle; integer cycle sum 0")


def check_precision():
    u = 3
    targets = list(product(range(4), repeat=u))
    indexes = [e for e in product(range(5), repeat=u) if sum(e) <= 4]
    assert len(indexes) == comb(7, 4)
    def coefficient(b, e):
        return all(x & y == y for x, y in zip(b, e))
    def asbits(fun):
        return sum(int(fun(b)) << i for i, b in enumerate(targets))
    basis = binary_basis(asbits(lambda b: coefficient(b, e)) for e in indexes)
    table_count = 0
    for c in product(range(4), repeat=u):
        for s in product(range(2), repeat=u):
            def state(b):
                x = sum(bi*ci for bi, ci in zip(b, c)) % 4
                y = sum(bi*si for bi, si in zip(b, s)) % 2
                return 2*x+y
            # Point indicators span all arbitrary tables on both residues.
            points = [0]*8
            for i,b in enumerate(targets):
                points[state(b)] |= 1 << i
            for p in points:
                assert contained(p, basis)
            table_count += len(points)
    print(f"low precision: {table_count} joint point tables on {len(targets)} targets, feature rank {len(basis)} <= {len(indexes)}")


def check_adaptive_slices():
    # The four affine parity columns are triplewise independent. Exhaust every
    # nonempty possible fixed-mode event in one target's genuine root slice.
    m = 4
    columns = [(1, x, y) for x, y in product(range(2), repeat=2)]
    roots = [(0, x, y) for x, y in product(range(m), repeat=2)]
    fibers = []
    packed = []
    for c in columns[1:]:
        packed.append(sum(v << k for k, v in enumerate(c)))
        fibers.append([sum(1 << i for i, q in enumerate(roots)
                           if sum(v*t for v,t in zip(c,q)) % m == r)
                       for r in range(m)])
    for event in range(1, 1 << len(roots)):
        missed = [i for i, parts in enumerate(fibers) if any(not event & f for f in parts)]
        e = len(missed)
        assert event.bit_count() * (e+m-1) <= len(roots)*(m-1)
        independent = len(binary_basis([1] + [packed[i] for i in missed])) - 1
        assert event.bit_count() * m**independent <= len(roots) * (m-1)**independent
    print(f"adaptive selection: all {(1 << len(roots)) - 1} nonempty events on a genuine dyadic target slice satisfy both exceptional-column bounds")


def check_even_scales():
    # The archived 11-subset clean gate has target 32 in its binary arm.
    # Compare the odd-unit and valuation-sensitive conclusions without
    # materializing the enormous matrices. The factors depend only on overlap.
    b = 40
    feature_u = comb(b, 3)
    feature_g = sum(comb(b, i) for i in range(3))
    labels = comb(b, 11)
    for t in range(11):
        shift = comb(t, 3)
        gate = (t-3)*(t-7)
        assert shift % 2 == 0 or gate == 0
        assert shift**6 * gate % 64 == 0
    assert comb(11, 3) % 2 and (11-3)*(11-7) == 32
    assert comb(11, 3)**6*32 % 64 == 32
    assert feature_u*feature_g < labels <= feature_g*comb(feature_u+5,6)
    print(f"even-scale example: K={labels} > ug={feature_u*feature_g}, valuation 5; lifted power 6 isolates the diagonal modulo 64")


if __name__ == "__main__":
    check_dirty()
    check_precision()
    check_adaptive_slices()
    check_even_scales()
