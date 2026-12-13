"""Exact small checks for ANCHORS and OPERATORS. Python 3.9+, no packages."""
from collections import Counter
from itertools import permutations, product


def all_edges():
    # Eight equally likely databases. Counts in units of 1/8.
    # Labels are symmetric, so we fix bit zero for the one-edge test.
    points = range(8)
    vals = range(3)
    truth = tuple(x & 1 for x in points)
    threshold = 2                    # gamma = 2/8
    tables = list(product(vals, repeat=8))
    exceptional = set()
    for f in tables:
        ss = 0
        for a in vals:
            for i in range(3):
                bias = sum(1 - 2 * ((x >> i) & 1) for x in points if f[x] == a)
                ss += bias * bias
                if i == 0 and abs(bias) > threshold:
                    exceptional.add(f)
        assert ss <= 8 ** 2
    hashes = list(product((-1, 1), repeat=3))
    for i, j in product(vals, repeat=2):
        assert sum(h[i] * h[j] for h in hashes) == len(hashes) * (i == j)
    normalized = {(r, t, u): (u - r) * pow(t - r, -1, 3) % 3
                  for r, t, u in product(vals, repeat=3) if r != t}
    patterns = [truth]
    for x in points:
        for y in vals:
            if y != truth[x]:
                patterns.append(truth[:x] + (y,) + truth[x+1:])
    cases = skipped = retained = zero = pairs = trials = bad_digit = 0
    for z in patterns:
        good = [[x for x in points if z[x] == truth[x] == y] for y in (0, 1)]
        p = sum(map(len, good))
        delta = p - 4
        assert delta > threshold
        for a in tables:
            cases += 1
            b = tuple((z[x] - a[x]) % 3 for x in points)
            if a in exceptional or b in exceptional:
                skipped += 1
                continue
            retained += 1
            modes = [max(Counter(a[x] for x in g).values()) for g in good]
            assert sum(modes) <= 4 + threshold
            count = 0
            for g in good:
                for y, t in product(g, repeat=2):
                    assert (a[t] == a[y]) == (b[t] == b[y])
                    if a[t] == a[y]:
                        zero += 1
                        continue
                    count += 1
                    score = 0
                    for x in points:
                        ra = normalized[a[y], a[t], a[x]]
                        rb = normalized[b[y], b[t], b[x]]
                        eq = ra == rb
                        assert eq == (z[x] == truth[y])
                        score += (1 - 2 * (truth[x] ^ truth[y])) * eq
                        trials += 1
                        bad_digit += z[x] == 2
                    assert score >= delta
            assert count >= sum(len(g) * (len(g) - m)
                                for g, m in zip(good, modes))
            assert count >= delta * (delta - threshold)
            pairs += count
    assert skipped and retained and zero and bad_digit
    assert cases == 3**8 * 17 == skipped + retained
    print("F3 tables", len(tables), "patterns", len(patterns), "edges", cases,
          "excluded", skipped, "kept", retained)
    print("correct same-bit reference pairs: zero denominator", zero,
          "accepted", pairs, "current-value checks", trials, "third value", bad_digit)


def small_pir():
    # Uniform query Y and e_i-Y, local rescaling and nonlinear cancellation.
    q, n = 5, 3
    queries = list(product(range(q), repeat=n))
    def scale(v):
        return 1 + sum(v) % (q-1)
    def offset(v):
        return (v[0] * v[-1] + 1) % q
    def reply(v, x, sign):
        plain = sum(a * b for a, b in zip(v, x)) + sign * x[0] * x[1]
        return (scale(v) * plain + offset(v)) % q
    def undo(v, a):
        return (a - offset(v)) * pow(scale(v), -1, q) % q
    checked = 0
    for x in product(range(q), repeat=n):
        for i in range(n):
            left, right = Counter(), Counter()
            for y in queries:
                z = tuple(((j == i) - y[j]) % q for j in range(n))
                a, b = reply(y, x, 1), reply(z, x, -1)
                assert (undo(y, a) + undo(z, b)) % q == x[i]
                left[y, a] += 1
                right[z, b] += 1
                checked += 1
            if i == 0:
                reference = left, right
            assert (left, right) == reference
    w, u = (q-1).bit_length(), (q**n-1).bit_length()
    print("F5 PIR targets", n, "cases", checked, "TV=(0,0) error=0",
          "per side up bits", u, "down words 1 width", w,
          "total bits", 2*(u+w), "padded words", 2*((u+w-1)//w+1))
    # With just one anchor the two local differences need not agree.
    zero, x = (0, 0, 0), (0, 1, 0)
    # Unequal scales for the two sides and a zero target difference.
    y, z = (1, 1, 0), (0, q-1, 0)
    da = (reply(y, x, 1) - reply(y, zero, 1)) % q
    db = (reply(z, x, -1) - reply(z, zero, -1)) % q
    assert da != db and da and db and (da + db) % q
    assert (da * pow(scale(y), -1, q) + db * pow(scale(z), -1, q)) % q == 0
    print("one-anchor raw differences at equal target", da, db)


def group_and_permutations():
    # b = g(y) a in S3. Checking a(Y)^-1 a(X) = b(Y)^-1 b(X).
    group = list(permutations(range(3)))
    def mul(g, h):
        return tuple(g[j] for j in h)
    def inv(g):
        return tuple(g.index(j) for j in range(3))
    cases = wrong_order = 0
    for a, c, g, h in product(group, repeat=4):
        b, d = mul(g, a), mul(h, c)
        assert (mul(inv(a), c) == mul(inv(b), d)) == (g == h)
        wrong_order += (mul(c, inv(a)) == mul(d, inv(b))) != (g == h)
        cases += 1
    assert wrong_order
    print("S3 left multipliers", cases, "failures for reversed test", wrong_order)
    for n in (2, 3, 7):
        labels = range(1 << n)
        for i in range(n):
            j = (i + 1) % n
            images = [[x if ((x >> i) & 1) == bit else x ^ (1 << j)
                       for x in labels] for bit in (0, 1)]
            assert all(len(set(image)) == len(labels) for image in images)
            for x in labels:
                assert images[0][x] != images[1][x]
                assert (images[1][x] == x) == bool((x >> i) & 1)
        print("disjoint permutations N", n, "U=(0,0) total bits", 2*n)


def moments():
    # Integer rectangular example. Row and column absolute sum bounds
    # for the two symmetric Gram matrices suffice for sigma^2.
    def tr(a):
        return list(zip(*a))
    def mm(a, b):
        return [[sum(x*y for x, y in zip(row, col)) for col in tr(b)] for row in a]
    def add(terms):
        return [[sum(v) for v in zip(*rows)] for rows in zip(*terms)]
    def weighted(a, sign):
        return [[x * sign for x in row] for row in a]
    def norm_bound(s):
        return max(sum(map(abs, row)) for row in s)
    def gram(a):
        return mm(a, tr(a))
    matrices = [
        [[1, 0, 1, 0, 0], [0, 1, 0, 0, 0]],
        [[0, 1, 0, 0, 0], [0, 0, 1, -1, 0]],
        [[0, 0, 0, 1, 0], [-1, 0, 0, 0, 1]],
        [[1, 1, 0, 0, 1], [0, 0, -1, 0, 0]],
    ]
    gl = add([gram(a) for a in matrices])
    gr = add([gram(tr(a)) for a in matrices])
    sigma2 = max(norm_bound(gl), norm_bound(gr))
    d = min(len(gl), len(gr))
    sums = [0]*6
    for signs in product((-1, 1), repeat=len(matrices)):
        a = add([weighted(m, s) for m, s in zip(matrices, signs)])
        gram_a = gram(a)
        h = [[int(i == j) for i in range(d)] for j in range(d)]
        for p in range(1, len(sums)):
            h = mm(h, gram_a)
            sums[p] += 2 * sum(h[i][i] for i in range(d))
    total = 1 << len(matrices)
    assert sums[1] <= total * 2 * d * sigma2
    for p in range(2, len(sums)):
        assert sums[p] <= (2*p-1)*sigma2*sums[p-1]
    print("rectangular 2x5 sigma^2 upper", sigma2,
          "trace sums over", total, "sign vectors p=1..5", *sums[1:])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    all_edges()
    small_pir()
    group_and_permutations()
    moments()
