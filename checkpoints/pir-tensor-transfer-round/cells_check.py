"""Three contacts, both directions of feedback, no table of all formal branches."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

n = 3
words = list(product(range(2), repeat=n))
tapes = list(product(words, range(2), range(2)))
lambdas = list(product(range(3), repeat=4))


def dot(a, x):
    return sum(u*v for u, v in zip(a, x)) % 3


def sign(x):
    return 1-2*x


def obs(a, b, t, r, erase, hidden, x):
    """The polynomial list with the *selected* internal branch held fixed."""
    c, d = x[0]*x[1], x[1]*x[2]
    q = x[0]*x[2] + x[1]*x[2]
    w = 0 if erase and not hidden else (dot(b, x)+q+t*d) % 3
    z = (dot(a, x)+q+r*c) % 3
    return c, d, w, z


def phase_sq(i, values, ell):
    # 64 times the squared magnitude, in Z via 1+w+w^2=0.
    s = [0, 0, 0]
    for x, y in zip(words, values):
        s[dot(ell, y)] += sign(x[i])
    a, b, c = s
    return a*a+b*b+c*c-a*b-a*c-b*c


def run(erase):
    views = defaultdict(Counter)
    paths = defaultdict(list)
    errors = cells = zeros = 0
    keep = Counter()
    actions = {}
    for i, (a, u, v), x in product(range(n), tapes, words):
        b = tuple(s ^ (j == i) for j, s in enumerate(a))
        # A receives a, returns c. B receives b,t and returns d,w.
        # A then receives r, returns z. u,v are only known to the client.
        c, d = x[0]*x[1], x[1]*x[2]
        t, r = u ^ c, v ^ d
        h = obs(a, b, t, r, erase, d, x)
        _, _, w, z = h
        y = (sign(a[i])*(w-z-t*d+r*c)) % 3
        if not erase:
            assert y == x[i]
        errors += int(bool(y) != x[i])
        views[0, x, i][a, c, r, z] += 1
        views[1, x, i][b, t, d, w] += 1
        paths[i, a, u, v, h].append(x)
    for s, x, i in product(range(2), words, range(n)):
        assert views[s, x, i] == views[s, x, 0]
    g = 1 - 2*F(errors, n*len(tapes)*len(words))
    assert g > 0
    for (i, a, u, v, h), fibre in paths.items():
        cells += 1
        c, d, w, z = h
        b = tuple(s ^ (j == i) for j, s in enumerate(a))
        t, r = u ^ c, v ^ d
        vals = [obs(a, b, t, r, erase, d, x) for x in words]
        assert [x for x, y in zip(words, vals) if y == h] == fibre
        if not erase:
            ell = (r, -t, 1, -1)
            assert all(sign(a[i])*dot(ell, y) % 3 == x[i]
                       for x, y in zip(words, vals))
        bias_num = abs(sum(sign(x[i]) for x in fibre))
        if not bias_num:
            zeros += 1
        if F(bias_num, len(words)) >= g/(4*3**4):
            assert max(phase_sq(i, vals, ell) for ell in lambdas) >= bias_num**2
            for x in fibre:
                keep[x] += 1
                # Local quadratic lists at the public reference x can be
                # fixed without the partner, even with data-adaptive d.
                for name, val in [((0, x, a, r), [(j[0], j[3]) for j in vals]),
                                  ((1, x, b, t), [(j[1], j[2]) for j in vals])]:
                    assert actions.setdefault(name, val) == val
    avg = F(sum(keep.values()), n*len(tapes)*len(words))
    best = F(max(keep.values()), n*len(tapes))
    assert best >= avg >= 3*g/4
    print("erasure branch", int(erase), "executions", n*len(tapes)*len(words),
          "TVs 0 0", "error", (1-g)/2, "cells", cells, "zero bias", zeros,
          "mean retained", avg, "best common reference", best)
    if erase:
        assert zeros and errors


run(False)
run(True)

# A non-tree, overlapping fractional certificate on two bits. Hamming
# distance 0 mod 3 singles out every word. Also split by parity, a single
# quadratic. All certificates together represent 1, each with weight 1/2.
pairs = list(product(range(2), repeat=2))
for a in pairs:
    parts = [sum(x != y for x, y in zip(a, b)) % 3 == 0 for b in pairs]
    parts += [(a[0]+a[1]-2*a[0]*a[1]) % 3 == j for j in (0, 1)]
    assert sum(parts) == 2
print("six overlapping 1-equation cells, total weight 3, pointwise weight 1")
