"""Finite audits of INTERACTION.md. Python 3.10+, no dependencies."""
from collections import Counter, defaultdict
from itertools import product


def vectors(p, n):
    return list(product(range(p), repeat=n))


def dot(u, v, p):
    return sum(a*b for a, b in zip(u, v)) % p


def check(p, n):
    xs = vectors(p, n)
    tests = missed = 0
    for x in xs:
        h = (x[1] + dot(x[::2], x[1::2], p)) % p
        for i in range(n):
            left, right = Counter(), Counter()
            for r in xs:
                tests += 1
                q0 = tuple((a+(j == i)) % p for j, a in enumerate(r))
                q = ((q0[0]+h) % p,) + q0[1:]
                a = dot(r, x, p)
                b = (dot(q, x, p) + q[0]) % p
                left[(h, r, a, x[0])] += 1
                right[(q, b)] += 1
                assert (b-q[0]-a-h*x[0]) % p == x[i]
                # Local first-order responses at the simulated queries.
                dh, da, dx1 = x[1], dot(r, x, p), x[0]
                local_b = dot(q0, x, p)
                dq1 = dh
                db = (local_b + dq1) % p
                assert (db-dq1-da-0*dx1-dh*0) % p == x[i]
                missed += (local_b-dq1-da) % p != x[i]
            if i == 0:
                ref = left, right
            assert ref == (left, right)
    assert p*missed == tests*(p-1)
    print(f"F_{p} N={n}: cases={tests} omitted-feedback errors={missed}")


def private():
    # One private mask and one unused coin at each server.
    # L sends r, <r,X>+s, then s. R sends <q,X>+t, then t.
    # There is an extra client mask c. L is given c and forms r=m+c.
    n = 3
    xs, bits = vectors(2, n), range(2)
    paths = views = 0
    for x in xs:
        histories = defaultdict(set)
        for i in range(n):
            left, right = Counter(), Counter()
            for c, m, s, t, u, v in product(xs, xs, bits, bits, bits, bits):
                r = tuple(a ^ b for a, b in zip(m, c))
                q = tuple(a ^ (j == i) for j, a in enumerate(r))
                a, b = (c, r, dot(r, x, 2) ^ s, s), (q, dot(q, x, 2) ^ t, t)
                assert (a[2] ^ a[3] ^ b[1] ^ b[2]) == x[i]
                left[a, m, s, u] += 1
                right[b, t, v] += 1
                histories[i, a, b].add((c, (m, s, u), (t, v)))
                paths += 1
            if i == 0:
                ref = left, right
            assert ref == (left, right)
        tables = ({}, {})
        for (i, a, b), cells in histories.items():
            factors = [set(column) for column in zip(*cells)]
            assert set(product(*factors)) == cells
            for d, name in enumerate((a, b)):
                assert tables[d].setdefault(name, factors[d+1]) == factors[d+1]
            views += 1
    print(f"private tapes: executions={paths} conditional rectangles={views}")


if __name__ == "__main__":
    for params in [(2, 8), (3, 4), (5, 2)]:
        check(*params)
    private()
