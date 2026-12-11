"""Independent exact checks for native characteristic-three endpoint rows."""
from itertools import combinations, product

from sympy import GF, Poly, symbols
from sympy.polys.matrices import DomainMatrix

t = symbols("t")
k = GF(3)
kt = k.frac_field(t)


def elementary_rank(matrix):
    a = [row[:] for row in matrix]
    pivots = 0
    for j in range(len(a[0])):
        v = next((v for v in range(pivots, len(a)) if a[v][j] % 3), None)
        if v is None:
            continue
        a[pivots], a[v] = a[v], a[pivots]
        inv = pow(a[pivots][j] % 3, -1, 3)
        pivot = [x * inv % 3 for x in a[pivots]]
        for v in range(pivots + 1, len(a)):
            z = a[v][j]
            a[v] = [(x - z * y) % 3 for x, y in zip(a[v], pivot)]
        pivots += 1
        if pivots == len(a):
            break
    return pivots


def make_gains(count):
    gains = []
    for degree in range(1, count + 1):
        for digits in product(range(3), repeat=degree):
            f = Poly(t**degree + sum(a * t**i for i, a in enumerate(digits)),
                     t, modulus=3)
            if f.is_irreducible:
                gains.append(f)
                if len(gains) == count:
                    return gains


def graph_rank(vertices, edges):
    parent = list(range(vertices))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for u, v in edges:
        parent[find(u)] = find(v)
    components = {find(v) for v in range(vertices)}
    return sum(min(sum(find(v) == c for v in range(vertices)),
                   sum(find(left) == c for left, _ in edges)) for c in components)


def verify_gains():
    # The extra edge is parallel, so two-cycles also occur.
    edges = [(a, b + 2) for a, b in product(range(2), range(3))] + [(0, 2)]
    gains = make_gains(len(edges))
    gains_kt = [kt.from_sympy(f.as_expr()) for f in gains]
    deg = max(f.degree() for f in gains)
    counts = [0, 0]
    for mask in range(1, 1 << len(edges)):
        ids = [i for i in range(len(edges)) if mask >> i & 1]
        current = [edges[i] for i in ids]
        symbolic_rows = [
            [gains_kt[i] if v == edges[i][0] else
             kt.one if v == edges[i][1] else kt.zero for i in ids] for v in range(5)]
        rank = DomainMatrix(symbolic_rows, (5, len(ids)), kt).rank()
        assert rank == graph_rank(5, current)
        expanded = [[int(gains[i].nth(d)) % 3 if edges[i][0] == v else 0 for i in ids]
                    for v in [0, 1] for d in range(deg + 1)]
        expanded.extend([[int(edges[i][1] == v) for i in ids] for v in [2, 3, 4]])
        exp_rank = elementary_rank(expanded)
        for j in range(len(ids)):
            good = rank > graph_rank(5, current[:j] + current[j + 1:])
            e = [int(i == j) for i in range(len(ids))]
            exp_good = elementary_rank(expanded + [e]) == exp_rank
            assert not good or exp_good
            counts[0] += good
            counts[1] += exp_good and not good
    print("F3(T) symbolic-rank check, all 127 nonempty subgraphs of K2,3 + one parallel edge")
    print("target-edge tests:", sum(i.bit_count() for i in range(1, 128)),
          "symbolic coloops:", counts[0], "additional coefficient-expansion successes:", counts[1])


def honest_table(n, edges, left, cover_l, cover_r):
    right = sorted(set(range(n)) - set(left))
    left = sorted(left)
    assert all(g in cover_l or j in cover_r
               for j, g in edges if j in right and g in left)
    # c is an interior raw modular pad. No wrap occurs.
    c, modulus = 94, 256
    left_queries, right_queries = {}, {}
    for target in product(range(2), repeat=n):
        alpha = tuple(target[j] if j in left else 0 for j in range(n))
        u = tuple(target[j] if j in right else 0 for j in range(n))
        beta, y = [], []
        for j, g in edges:
            delta = (1 - 2 * u[j]) * alpha[g]
            # Fix y=c where possible, in particular if u_j is known on right.
            pad = c - delta if j in left or j in cover_r else c
            beta.append(pad)
            y.append((pad + delta) % modulus)
            assert (y[-1] - pad) == delta
        pair = ((u, tuple(y)), (alpha, tuple(beta)))
        x = tuple(target[j] for j in right + sorted(cover_l))
        z = tuple(target[j] for j in left + sorted(cover_r))
        assert left_queries.setdefault(x, pair[0]) == pair[0]
        assert right_queries.setdefault(z, pair[1]) == pair[1]
        assert tuple(a ^ b for a, b in zip(u, alpha)) == target
    return len(set(left_queries.values())), len(set(right_queries.values()))


def verify_tables():
    # Include arbitrary cross edges from left row to right mask: they cost nothing.
    n = 6
    left, right = set(range(3)), set(range(3, 6))
    fixed = [(i, i) for i in range(n)] + list(product(left, right))
    cross = list(product(right, left))
    trials = 0
    for xl_bits, xr_bits in product(range(8), repeat=2):
        xl = {j for j in left if xl_bits >> j & 1}
        xr = {j for j in right if xr_bits >> (j - 3) & 1}
        edges = fixed + [(j,g) for j,g in cross if g in xl or j in xr]
        sizes = honest_table(n, edges, left, xl, xr)
        assert sizes[0] <= 2**(3 + len(xl)) and sizes[1] <= 2**(3 + len(xr))
        trials += 1
    print("honest-address table check:", trials, "covers x 64 targets")
    for desc, edges, xl, xr in [
        ("diagonal", [(i, i) for i in range(n)], set(), set()),
        ("mixed cover", fixed + [(3,0),(4,0),(5,1)], {0}, {5}),
        ("full", fixed + cross, left, set())]:
        print(desc, "actual named projection-table sizes:", honest_table(n,edges,left,xl,xr))


if __name__ == "__main__":
    verify_gains()
    verify_tables()
