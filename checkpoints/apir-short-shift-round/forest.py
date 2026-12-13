"""Construct FOREST by the induction. Then check by independent subgraph counts."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import comb, prod


# Trees are tuples of their children. A forest is a sorted tuple of unrooted types.
@cache
def marks(tree):
    def run(t, up):
        yield tuple(sorted(t + up))
        for i, v in enumerate(t):
            yield from run(v, (tuple(sorted(t[:i] + t[i+1:] + up)),))
    return tuple(run(tree, ()))


@cache
def canonical(t):
    return min(marks(t))


E = canonical(((),))


def construct(p, limit):
    half = pow(2, -1, p)

    def powers(u, n):
        # Coefficients of (1+X)^u.
        a = [1]
        for i in range(1, n+1):
            a.append(a[-1] * (u-i+1) * pow(i, -1, p) % p)
        return a

    c = powers(half, limit)
    H = (limit-1)//2
    sqrt_minus_s = [0, -half] + c[2:]

    def mul(a, b):
        return [sum(x*y for j, x in enumerate(a) for k, y in enumerate(b)
                    if j+k == i) % p for i in range(H+1)]

    def add(pol, f, value):
        pol[f] = (pol[f] + value) % p

    def collect(pol, table, u):
        for v, part in zip(u, table):
            if v:
                for f, weight in part.items():
                    add(pol, f, v*weight)

    def effect(j, r):
        return (-1)**(j-r) * comb(j, r)

    def attach(poly, j):
        out = Counter()
        for f, w in poly.items():
            for k, comp in enumerate(f):
                for v in marks(comp):
                    for r in range(j+1):
                        t = canonical(v + ((),)*(2*r))
                        g = f[:k] + f[k+1:] + (E,)*(j-r) + (t,)
                        add(out, tuple(sorted(g)), w * effect(j, r))
        return out

    def direct(poly, j):
        out = Counter()
        for f, w in poly.items():
            for r in range(j):
                t = canonical(((),)*(2*r+1))
                g = f + (E,)*(j-1-r) + (t,)
                add(out, tuple(sorted(g)), w * effect(j-1, r))
        return out

    # Expand sqrt(1+z)-1 in z^h and sqrt(1+z) z^(h-1), h even.
    a, b, residual = {}, {}, c.copy()
    for h in range(2, limit, 2):
        beta = residual[h-1]
        b[h] = [(beta*x) % p for x in powers(1-h, H)]
        for i in range(h-1, limit+1):
            residual[i] = (residual[i] - beta*c[i-h+1]) % p
        a[h] = [(residual[h]*x) % p for x in powers(half-h, H)]
        residual[h] = 0

    P = {1: [{(E,): 1}]}
    for m in range(3, limit+1, 2):
        A, B = {}, {}

        def correct(out, u, offset):
            for h in range(2, m-offset, 2):
                collect(out, A[h+offset], mul(u, a[h]))
                collect(out, B[h+offset], mul(u, b[h]))

        for j in range(m-1, 0, -2):
            l = m-j
            B[j] = [direct(poly, j) for poly in P[l]]
            A[j] = []
            for basis in range(len(P[l])):
                g, poly = [], Counter()
                for i in range(len(P[l])):
                    tail = sum(2*t*g[t]*sqrt_minus_s[i-t+1] for t in range(1, i))
                    g.append(((basis == i) - tail) * pow(2*l-i, -1, p) % p)
                collect(poly, P[l], g)
                out = attach(poly, j)
                correct(out, [-2*i*v for i, v in enumerate(g) if i], j)
                A[j].append({f: w for f, w in out.items() if w})

        P[m] = []
        for basis in range((m+1)//2):
            out = Counter()
            if basis == 0:
                out[(E,)*m] = 1
            u = []
            for i in range(1, (m+1)//2):
                v = (i == basis) - (basis == 0)*comb(m, i)
                v += sum(x*sqrt_minus_s[i-j] for j, x in enumerate(u))
                u.append(2*v % p)
            correct(out, u, 0)
            P[m].append({f: w for f, w in out.items() if w})
    return P


# Verification has no series, induction or linear solver. Count every retained
# edge subset by its isomorphism type, omitting isolated vertices.
@cache
def odd(t):
    return len(t) % 2 + sum(odd(v) + 1 - 2*(len(v) % 2) for v in t)


@cache
def subroot(t):
    parts = Counter({((), ()): 1})
    for v in t:
        update = Counter()
        for (a, f), w in parts.items():
            for (b, g), z in subroot(v).items():
                keep = tuple(sorted(a + (b,)))
                update[keep, tuple(sorted(f + g))] += w*z
                drop = (canonical(b),) if b else ()
                update[a, tuple(sorted(f + g + drop))] += w*z
        parts = update
    return parts


@cache
def sub(f, threshold):
    if not f:
        return {(): 1}
    ans = Counter()
    if len(f) == 1:
        for (r, g), w in subroot(f[0]).items():
            h = tuple(sorted(g + ((canonical(r),) if r else ())))
            if sum(map(odd, h)) <= threshold:
                ans[h] += w
    else:
        for a, w in sub(f[:1], threshold).items():
            left = threshold - sum(map(odd, a))
            for b, z in sub(f[1:], left).items():
                ans[tuple(sorted(a+b))] += w*z
    return ans


def check(p, limit):
    for m, table in construct(p, limit).items():
        steps, types = 0, set()
        for i, poly in enumerate(table):
            counts = Counter()
            for f, w in poly.items():
                assert sum(map(odd, f)) == sum(len(marks(t)) for t in f) == 2*m
                steps += 2**(2*m-len(f))
                for g, v in sub(f, m-1).items():
                    counts[g] += v*w
                    types.add(g)
            assert {g: v % p for g, v in counts.items() if v % p} == {(E,)*i: 1}
        print('p', p, 'width', 2*m, 'basis', len(table), 'support(f=1)', len(table[0]),
              'subsets with multiplicity', steps, 'low types', len(types))


def small(p):
    # Independent labelled expansion of the six-vertex example. Bit positions
    # stand for graph vertices. Each edge is stored as a two-bit integer.
    n = 6
    weights = Counter()
    for v in permutations([1 << i for i in range(n)]):
        for d, w in [(5, 3*pow(8, -1, p)), (3, -pow(8, -1, p)), (1, 5*pow(12, -1, p))]:
            graph = [v[0] | v[j] for j in range(1, d+1)]
            graph += [v[j] | v[j+1] for j in range(d+1, n, 2)]
            weights[tuple(sorted(graph))] = w % p
    assert len(weights) == 81
    sums = Counter()
    for f, w in weights.items():
        for j in range(len(f)+1):
            for b in combinations(f, j):
                sums[b] += w
    def boundary(edges):
        x = 0
        for edge in edges:
            x ^= edge
        return x
    assert sums[()] % p == 1
    assert all(boundary(f) == 63 for f in weights)
    residual = {b: w % p for b, w in sums.items() if b and w % p}
    assert all(boundary(b).bit_count() >= 4 for b in residual)

    X = range(1 << n)
    labels = [u for u in X if u.bit_count() <= 2]
    def sign(u, x):
        return (-1)**((u & x).bit_count() % 2)
    database = [(i**3 + i*5 + (i*17 % 13)) % p for i in X]
    coeff = [sum(v*sign(u, j) for j, v in enumerate(database))*pow(64, -1, p) % p for u in X]
    for seed in range(2):
        y = {u: ((u+5)**(seed+1) + 11*u + 3*seed) % p for u in labels}
        groups = Counter()
        for u in X:
            for b, w in residual.items():
                groups[u & ~boundary(b)] += w*prod(y[e & u] for e in b)*coeff[u]
        assert set(groups) <= set(labels)
        for x in X:
            z = {u: (v+sign(u, x)) % p for u, v in y.items()}
            reply = sum(c * sum(w*prod(z[e & u] for e in f) for f, w in weights.items())
                        for u, c in enumerate(coeff))
            assert (reply - sum(sign(u, x)*v for u, v in groups.items())) % p == database[x]
    print('labelled p', p, 'nonzero terms', sum(bool(w) for w in weights.values()), 'remaining terms', len(residual),
          'actual decodes', 128, 'native', 3*len(labels)+1, 'width', (p-1).bit_length(),
          'bits dense', 3*(p**len(labels)-1).bit_length()+(p-1).bit_length())


if __name__ == '__main__':
    check(1009, 9)
    check(19, 9)
    for prime in (5, 7, 17):
        small(prime)
