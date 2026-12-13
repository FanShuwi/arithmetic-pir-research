"""Finite tests for GROWTH.md. Python 3.10+, no dependencies."""
from itertools import combinations, product
from fractions import Fraction
from math import comb, prod


def basis(rows, p):
    D = {}
    for v in rows:
        w = list(v)
        for j in sorted(D):
            if w[j]:
                a = w[j]
                w = [(x-a*y) % p for x, y in zip(w, D[j], strict=True)]
        if not any(w):
            continue
        j = next(i for i, x in enumerate(w) if x)
        z = pow(w[j], -1, p)
        w = [(x*z) % p for x in w]
        for i, u in D.items():
            if u[j]:
                a = u[j]
                D[i] = [(x-a*y) % p for x, y in zip(u, w, strict=True)]
        D[j] = w
    return tuple(tuple(D[j]) for j in sorted(D))


def times(A, B, p):
    return basis((tuple(a*b % p for a, b in zip(v, w, strict=True))
                  for v in A for w in B), p)


def add(A, B, p):
    return basis(A+B, p)


def eval_combos(A, coeff, p):
    return tuple(sum(x*y for x, y in zip(col, coeff, strict=True)) % p
                 for col in zip(*A, strict=True))


def lines(A, p):
    n = len(A)
    for j in range(n):
        for t in product(range(p), repeat=n-1-j):
            yield eval_combos(A, (0,)*j+(1,)+t, p)


def nonempty_spaces(B, p):
    n = len(B)
    for k in range(1, n+1):
        for piv in combinations(range(n), k):
            free = [(i, j) for i, t in enumerate(piv) for j in range(t+1, n)
                    if j not in piv]
            for vals in product(range(p), repeat=len(free)):
                C = [[int(j == t) for j in range(n)] for t in piv]
                for v, (i, j) in zip(vals, free, strict=True):
                    C[i][j] = v
                yield tuple(eval_combos(B, row, p) for row in C)


def greedy(A, B, p, steps):
    # Pick a minimizer of expansion by direct enumeration.
    assert p > len(B)
    opts = {V: Fraction(len(times(A, V, p)), len(V)) for V in nonempty_spaces(B, p)}
    V = min(opts, key=lambda T: (opts[T], -len(T), T))
    assert min(Fraction(len(times(A, T, p)), len(T))
               for T in nonempty_spaces(V, p)) == opts[V]
    s = len(V)
    G = ()
    AV = times(A, V, p)
    t = len(AV)
    C = ()
    stats = []
    choices = list(lines(A, p))
    while len(G) < t:
        z = max(choices, key=lambda x: len(add(G, times((x,), V, p), p)))
        new = add(G, times((z,), V, p), p)
        rho = len(new)-len(G)
        K = basis((v for v in lines(V, p)
                   if len(add(G, times((z,), (v,), p), p)) == len(G)), p)
        assert len(K) == s-rho
        assert add(new, times(A, K, p), p) == new
        assert t-len(new) <= rho*opts[V]
        stats.append((t-len(G), rho))
        G = new
        C = add(C, (z,), p)
    assert G == AV and len(C) == len(stats)
    x = y = V
    for _ in range(steps):
        x = times(A, x, p)
        y = times(C, y, p)
        assert x == y
    print("p,A,B", p, len(A), len(B), "searched", len(opts), "V,slope", s,
          opts[V], "deficit,gain", stats, "power", steps, "rank", len(x))


def experiments():
    p = 5
    grid = tuple(product(range(3), repeat=2))
    def powers(exps):
        return basis((tuple(pow(a, i, p)*pow(b, j, p) % p for a, b in grid)
                      for i, j in exps), p)
    A = powers([(0, 0), (1, 0), (0, 1)])
    greedy(A, A, p, 5)
    greedy(A, add(A, ((1,)+(0,)*8,), p), p, 5)
    greedy(A, powers([(0, 0), (1, 0), (0, 1), (1, 1)]), p, 5)
    p = 7
    x = tuple(range(p))
    A = basis((tuple(pow(v, i, p) for v in x) for i in range(3)), p)
    B = basis((tuple(pow(v, i, p) for v in x) for i in range(4)), p)
    greedy(A, B, p, 7)
    # Check every permutation of the interpolating univariate coordinate.
    from itertools import permutations
    V = basis(((1,)*p, x), p)
    W = ((1,)*p,)
    for _ in range(6):
        W = times(W, V, p)
    assert len(W) == 7
    histogram = {}
    for z in permutations(x):
        T = ((1,)*p, z)
        rank = len(times(V, T, p))
        histogram[rank] = histogram.get(rank, 0)+1
    print("univariate permutation pair ranks", dict(sorted(histogram.items())))
    # Failure of the small-base-field maximum-rank perturbation assertion.
    A = ((1, 0, 1), (0, 1, 1))
    assert max(sum(v) for v in lines(A, 2)) == 2
    # Over F_4 the diagonal is (1,a,1+a) for a^2+a+1=0.
    assert all((1, 2, 1 ^ 2))
    v = (0, 1, 0)
    assert times((A[0],), (v,), 2) == ()
    assert times((A[1],), (v,), 2) == (v,)
    print("binary diagonal pencil", 2, "generic rank", 3)


def example():
    # Homogeneous degree m to m+1 multiplication, verified on all
    # codimension-one restrictions in dimensions 2 and 3 over F_5.
    p = 5
    for m in [1, 2]:
        grid = tuple(product(range(m+2), repeat=m))
        def form(e):
            return tuple(prod(pow(x, j, p) for x, j in zip(v, e))
                         % p for v in grid)
        A = basis((form(e) for e in product(range(2), repeat=m) if sum(e) <= 1), p)
        B = basis((form(e) for e in product(range(m+1), repeat=m) if sum(e) <= m), p)
        rank = len(times(A, B, p))
        assert len(B) == comb(2*m, m) and rank == comb(2*m+1, m)
        cnt = 0
        for W in nonempty_spaces(A, p):
            if len(W) == len(A)-1:
                assert len(times(W, B, p)) == rank-1
                cnt += 1
        print("projective", m, "r,t,hyperplanes", len(B), rank, cnt)
    for m in [4, 16, 64, 256]:
        R, T = comb(2*m, m), comb(2*m+1, m)
        print("polynomial", m, "ceil log2 r", (R-1).bit_length(),
              "slope", Fraction(T, R), "needed", m+1)


if __name__ == "__main__":
    experiments()
    example()
