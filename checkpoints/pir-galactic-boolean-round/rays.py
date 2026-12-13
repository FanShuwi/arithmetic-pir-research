"""Exact finite tests for RAYS and FLAGS. Python >=3.10, standard library."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations


def bit(x, i):
    return (x >> i) & 1


def dot(a, b):
    return (a & b).bit_count() & 1


def check(columns, A, B, match, b):
    n = len(columns)
    assert len(A) == len(B)
    answers = {}
    for name in set(A + B):
        vals = []
        for data in range(1 << n):
            z = 0
            for j, v in enumerate(columns):
                if bit(data & name, j):
                    z ^= v
            vals.append(z)
        answers[name] = vals
    ntests = 0
    for i in range(n):
        edges = [(a, match(i, a)) for a in A]
        assert Counter(y for x, y in edges) == Counter(B)
        for x, y in edges:
            ok = [t for t in range(1, 1 << b) if all(
                (bit(x ^ y, j) & dot(v, t)) == (i == j)
                for j, v in enumerate(columns))]
            assert ok
            for data in range(1 << n):
                assert dot(ok[0], answers[x][data] ^ answers[y][data]) == bit(data, i)
                ntests += 1
    return ntests


def tight(b, m, split):
    columns = [v for v in (1, 2)[:b] for _ in range(m)]
    embed = lambda z: z if b == 1 else z | (z << m)
    odd = lambda z: z.bit_count() & 1
    A = [embed(z) for z in range(1 << m) if not split or not odd(z)]
    B = [embed(z) for z in range(1 << m) if not split or odd(z)]
    return check(columns, A, B, lambda i, a: a ^ embed(1 << (i % m)), b)


def balanced(points, r=4):
    size = len(points) // r
    if r == 1:
        yield dict.fromkeys(points, 4 - r)
        return
    for a in combinations(points, size):
        for rest in balanced([x for x in points if x not in a], r - 1):
            yield rest | dict.fromkeys(a, 4 - r)


def varying(d):
    nall = ngood = strict = every = 0
    first = None
    for w in balanced(list(range(1 << d))):
        if w[0] != 0:
            continue
        nall += 1
        S = [{w[x] ^ w[x ^ (1 << i)] for x in w} for i in range(d)]
        if any(3 in changes for changes in S):
            continue
        ngood += 1
        strict += any({1, 2} <= changes for changes in S)
        if all({1, 2} <= changes for changes in S):
            every += 1
            if first is None:
                first = tuple(w[x] for x in range(1 << d))
    print("balanced", d, nall, ngood, strict, every)
    if d == 2:
        assert (nall, ngood, strict, every) == (6, 2, 0, 0)
        return
    assert (nall, ngood, strict) == (630, 24, 12)
    assert first == (0, 1, 2, 0, 1, 3, 3, 2)
    A = [x | (c << d) for x, c in enumerate(first)]
    classes = {c: [x for x in A if x >> d == c] for c in range(4)}

    def match(i, a):
        if i < d:
            return A[(a & ((1 << d) - 1)) ^ (1 << i)]
        c = a >> d
        return classes[c ^ (1 << (i - d))][classes[c].index(a)]

    columns = [1] * d + [2, 3]
    fixed = []
    for i in range(d+2):
        # Independent of our choice of coupling. Equality of projected laws
        # after the target flip is necessary and sufficient.
        ctrls = []
        for t in range(1, 4):
            mask = sum(dot(t, v) << j for j, v in enumerate(columns))
            if bit(mask, i) and (Counter(x & mask for x in A)
                                 == Counter((x & mask) ^ (1 << i) for x in A)):
                ctrls.append(t)
        fixed.append(ctrls)
    assert fixed == [[], [], [], [2], [2]]
    print("map", first, "fixed", fixed, "decodes", check(columns, A, A, match, 2))


def optimal(b):
    rows = range(1, 1 << b)
    masks = [sum(dot(t, v) << (t-1) for t in rows) for v in rows]

    @cache
    def dp(candidates, remaining):
        if not candidates or not remaining:
            return 0
        best = 0
        for j, v in enumerate(masks):
            if bit(remaining, j):
                rest = candidates & v
                best = max(best, rest.bit_count() + dp(rest, remaining ^ (1 << j)))
        return best

    full = (1 << len(rows)) - 1
    val = F(dp(full, full), 1 << (b-1))
    assert val == F(b+1, 2)
    print("prefix optimum", b, val, "states", dp.cache_info().currsize)


def fano():
    rows = set(range(1, 8))
    faces = {t: frozenset(j for j in rows if dot(t, j)) for t in rows}
    lines = {t: rows - face for t, face in faces.items()}
    checked = 0
    for j in rows:
        for t, face in faces.items():
            if j in face:
                a, b, c = sorted(face - {j})
                assert a ^ b ^ c == j
                options = [u for u in rows if dot(u, j)
                           and all(dot(u, x) for x in (a, b, c))]
                assert options == [t]
                checked += 1
            else:
                a, b = sorted(lines[t] - {j})
                assert a ^ b == j
                assert all(dot(u, a) + dot(u, b) == 1 for u in rows if dot(u, j))
    # Check the explicit rational overestimate divided by p.
    ratio = (F(662, 2048) + 325 * F(29, 2 * 8192) + F(12, 16384)
             + F(28, 2**25) + 104 * F(51, 2 * 2**24))
    assert ratio < F(9, 10)
    print("Fano faces through a point", checked, "ratio", ratio)


def mixtures():
    # For binary Z, the flagged part has equal counts for each bit.
    # Exact h(p) >= 4p(1-p) in integer powers on every grid up to 64.
    count = 0
    for m in range(1, 65):
        for z in range(m + 1):
            den = z**z * (m-z)**(m-z)
            assert (m**m)**m >= den**m * 2**(4*z*(m-z))
            for e in range(0, 2*min(z, m-z)+1, 2):
                assert min(e, m-e)*m <= 2*(4*z*(m-z)-m*e)
                count += 1
    print("binary conditional counts", count)


if __name__ == "__main__":
    for b in (1, 2):
        for split in (False, True):
            print("tight", b, split, sum(tight(b, m, split) for m in range(1, 5)))
    varying(2)
    varying(3)
    for b in range(1, 5):
        optimal(b)
    fano()
    mixtures()
