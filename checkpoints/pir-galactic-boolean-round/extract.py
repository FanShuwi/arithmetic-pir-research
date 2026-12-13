"""Small exact wire tests for ONEQUAD.md. No imports outside Python stdlib."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log2


def conditional_entropy(x, y):
    """Compute using multiplicities, evaluating the logarithms at the end."""
    denominator = 1
    numerator = 1
    for n in Counter(y).values():
        numerator *= n**n
    for n in Counter(zip(x, y)).values():
        denominator *= n**n
    return (log2(numerator)-log2(denominator))/len(x)


def cat(*columns):
    return list(zip(*columns))


def matrix_solve(rows, target, p):
    pivots = {}
    m = len(rows)
    for j, row in enumerate(rows):
        x = list(row)+[int(l == j) for l in range(m)]
        for k in range(len(target)):
            if x[k] == 0:
                continue
            if k in pivots:
                x = [(a-x[k]*b) % p for a, b in zip(x, pivots[k])]
            else:
                pivots[k] = [a*pow(x[k], -1, p) % p for a in x]
                break
    y = list(target)+[0]*m
    for k in range(len(target)):
        if y[k]:
            if k not in pivots:
                return None
            y = [(a-y[k]*b) % p for a, b in zip(y, pivots[k])]
    return [(-x) % p for x in y[len(target):]]


def dot(a, b, p):
    return sum(x*y for x, y in zip(a, b)) % p


def protocol(n=6, p=3):
    # Sign interaction with a common bit. The first answer has full degree.
    db = list(product(range(2), repeat=n))
    signs = [tuple(1-2*z for z in d) for d in db]
    bits = list(zip(*db))
    unit = [tuple(int(j == i) for j in range(n)) for i in range(n)]
    names = list(product(range(p), repeat=n-1))

    def shift(q, i):
        return tuple((a+(j == i)) % p for j, a in enumerate(q, 1))

    # The second participant's two measurements.
    def second(r, s):
        return dot(r, s[1:], p)*s[0] % p, s[0] % p

    def bayes_loss(y, t):
        table = Counter(zip(y, t))
        return sum(min(table[u, 0], table[u, 1]) for u in set(y))

    def restricted_rows(r, mask, probe):
        # sigma_0, then the off-block of the quadratic form applied to probe.
        lin = tuple(int(j == 0 and j in mask) for j in range(n))
        a = [[0]*n for _ in range(n)]
        for j in range(1, n):
            a[0][j] = a[j][0] = r[j-1]
        out = tuple(sum(probe[k]*a[j][k] for k in range(n) if k not in mask) % p
                    if j in mask else 0 for j in range(n))
        return [lin, out]

    observations = {r: [second(r, s) for s in signs] for r in names}
    for i in range(n):
        assert Counter(shift(q, i) for q in names) == Counter(names)
    mistakes = Counter()
    erase = 0
    lengths = Counter()
    gains = []
    min_gamma = 1
    checks = 0
    full = set(range(1, n))
    for no, q in enumerate(names):
        # Exactly one database gets perturbed for each q.
        bad = no % len(db)
        first = [(y[0]+(j == bad)) % p for j, y in enumerate(observations[q])]
        assert sum((-1)**sum(d)*x for d, x in zip(db, first)) % p
        chosen = []
        info = [()] * len(db)
        gamma = 0.75
        for i in range(n):
            r = shift(q, i)
            pair = cat(first, observations[r])
            assert bayes_loss(pair, bits[i]) <= 1
            for j, (ans, (b, s0)) in enumerate(pair):
                estimate = s0 if i == 0 else (b-ans)*s0 % p
                if int(estimate != 1) != db[j][i]:
                    mistakes[j, i] += 1
            h1 = conditional_entropy(bits[i], pair)
            min_gamma = min(min_gamma, 1-h1)
            assert 1-h1 >= gamma
            h2 = conditional_entropy(bits[i], cat(info, observations[r]))
            assert abs(1-h2-gamma/2) > 1e-6
            if 1-h2 < gamma/2:
                old = conditional_entropy(first, info)
                chosen.append((i, r))
                info = cat(info, bits[i], observations[r])
                gain = old-conditional_entropy(first, info)
                gains.append(gain)
                assert gain > gamma/2
        lengths[len(chosen)] += 1
        for i in range(n):
            r = shift(q, i)
            assert 1-conditional_entropy(bits[i], cat(info, observations[r])) >= gamma/2

            def obtain(pairs):
                rows = []
                for mask, probe in pairs:
                    for j, t in chosen:
                        rows.extend(restricted_rows(t, mask, probe))
                        rows.append(tuple(b*(l in mask) for l, b in enumerate(unit[j])))
                    rows.extend(restricted_rows(r, mask, probe))
                return rows, matrix_solve(rows, unit[i], p)

            # One small projection need not cover every good edge.
            if obtain([(full, unit[0])])[1] is None:
                erase += 1
            rows, coefficients = obtain([({j}, unit[0]) for j in range(n)])
            assert coefficients is not None
            for d in db:
                answers = [dot(row, d, p) for row in rows]
                assert dot(coefficients, answers, p) == d[i]
                checks += 1
    print("private n", n, "p", p, "seeds", len(names), "raw worst error",
          Fraction(max(mistakes.values()), len(names)), "full degree per first name")
    print("minimum edge information %.6f" % min_gamma,
          "entropy steps", sorted(lengths.items()), "min gain %.6f" % min(gains))
    print("one projection erasures", erase, "/", n*len(names),
          "complete list verified database decodes", checks)
    assert erase > 0 and 0 < max(mistakes.values()) < len(names)/10


def ternary_restriction():
    # A single sum does not span one coordinate. Public masks isolate it.
    for p in (3, 5, 7):
        n = p
        rows = [tuple([1]*n)]
        assert matrix_solve(rows, [1]+[0]*(n-1), p) is None
        lift = [tuple(pow(j, t, p) for j in range(n)) for t in range(n)]
        for i in range(n):
            target = [int(j == i) for j in range(n)]
            c = matrix_solve(lift, target, p)
            assert c is not None
            for d in product(range(2), repeat=n):
                assert dot(c, [dot(r, d, p) for r in lift], p) == d[i]
        print("Vandermonde", p, "rows", n, "checked", n*2**n)


if __name__ == "__main__":
    protocol()
    ternary_restriction()
