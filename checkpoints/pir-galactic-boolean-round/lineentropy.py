"""Independent finite checks for LINES-ENTROPY and NAMES. Standard library."""
from collections import Counter
from itertools import combinations, product
from math import comb, factorial, fsum, log2, sqrt, ceil, floor
from functools import lru_cache
from statistics import mean


@lru_cache(None)
def H(*rv):
    if not rv:
        return 0.0
    c = Counter(zip(*rv))
    n = len(rv[0])
    return log2(n) - fsum(v*log2(v) for v in c.values())/n


def given(w, s):
    return H(w, *s)-H(*s)


def info(r, c, s):
    return H(*r, *s)+H(c, *s)-H(*s)-H(*r, c, *s)


def array_test(power, t):
    # Uniform database on four bits. Nonlinear line variables of 2 bits.
    coordinates = list(product(range(2), repeat=power))
    w, lines = {}, {}
    for x in coordinates:
        i = sum(a << l for l, a in enumerate(x))
        w[x] = tuple(((d & (i+1)).bit_count() ^ ((d >> 2) & d)) & 1
                     for d in range(16))
        for r in range(power):
            p = x[:r]+x[r+1:]
            m = sum(a << l for l, a in enumerate(p)) + 3*r + 1
            lines[r, p] = tuple(((d*m) ^ ((d >> 2)*d)) % 4 for d in range(16))
    assert all(H(b) <= 2+1e-10 for b in lines.values())
    tests = 0

    def solve(prefix):
        nonlocal tests
        axis = len(prefix)
        rest = list(product(range(2), repeat=power-axis))
        eta = sum(mean(given(w[prefix+x], (lines[r, prefix+x[:r-axis]+
                                                    x[r-axis+1:]],))
                       for x in rest) for r in range(axis, power))
        if axis+1 == power:
            return (lines[axis, prefix],)
        rows = [solve(prefix+(i,)) for i in range(2)]
        cols = list(product(range(2), repeat=power-axis-1))
        samples = []
        for l in range(t):
            inc, err = [], []
            for z in product(range(2), repeat=l):
                s = sum((rows[i] for i in z), ())
                vals, pred = [], []
                for i in range(2):
                    r = rows[i]
                    for j in cols:
                        c = lines[axis, prefix+j]
                        a = w[prefix+(i,)+j]
                        v = info(r, c, s)
                        assert given(a, s) <= given(a, r)+given(a, (c,))+v+1e-10
                        tests += 1
                        vals.append(v)
                        pred.append(given(a, s))
                inc.append(mean(vals))
                err.append((mean(pred), s))
            samples.append((mean(inc), mean(e for e, _ in err), min(err)))
        assert mean(v for v, _, _ in samples) <= 2/t+1e-10
        assert mean(e for _, e, _ in samples) <= eta+2*(power-axis-1)/t+1e-10
        error, best = min(rec for _, _, rec in samples)
        assert len(best) <= t**(power-axis-1)
        assert H(*best) <= 2*t**(power-axis-1)+1e-10
        assert error <= eta+2*(power-axis-1)/t+1e-10
        return best
    best = solve(())
    print("axes", power, "t", t, "inequalities", tests,
          "summary_entropy", round(H(*best), 6),
          "mean_residual", round(mean(given(w[x], best) for x in coordinates), 6))


def synergy():
    a = (0, 1, 0, 1)
    b = (0, 0, 1, 1)
    c = tuple(x ^ y for x, y in zip(a, b))
    v = [mean(info((r,), c, pre) for pre in product([a, b], repeat=l)
              for r in [a, b]) for l in range(3)]
    assert v == [0, .5, .25]
    print("XOR increments", *v)


def rank(seq):
    p = {}
    for row in seq:
        while row:
            l = row.bit_length()-1
            if l not in p:
                p[l] = row
                break
            row ^= p[l]
    return len(p)


def mul(cols, y):
    z = 0
    while y:
        bit = y & -y
        z ^= cols[bit.bit_length()-1]
        y ^= bit
    return z


def check_names(k):
    d = [1 << i for i in range(k)]
    edges = [a ^ b for a, b in combinations(d, 2)]
    cols = d+edges
    d += [0]
    n = len(cols)
    # Q(v_i) for singleton is e_i, for edge is e_i plus its endpoints.
    def dq(t):
        h = t
        for i, e in enumerate(edges, k):
            if t & e == e:
                h ^= (1 << i) ^ e
        return h
    assert all(dq(v) == 1 << i for i, v in enumerate(cols))
    answers = [dq(t) for t in range(1 << k)]
    replies = []
    max_rank = 0
    for s, q in enumerate(answers):
        linear = [dq(s ^ a) ^ dq(a) ^ q for a in d[:-1]]
        r = rank(linear)
        max_rank = max(max_rank, r)
        assert r <= k-1
        for v in range(1 << k):
            assert mul(linear, v) == dq(s ^ v) ^ dq(v) ^ q
        replies.append(linear)
    names, a_rows, b_rows = [], {}, {}
    a_diff, b_diff = [], []
    for y in range(1 << n):
        l = y.bit_count()
        j = l//2 % (k+1)
        z = mul(cols, y) ^ (l % 2)*d[j]
        names.append((z, j))
        a_diff.append(y ^ a_rows.setdefault(z, y))
        b_diff.append(y ^ b_rows.setdefault((z, j), y))
    assert rank(a_diff) == rank(b_diff) == n
    # Any period is in the fiber at zero. Eliminate candidates explicitly.
    periods = [v for v in range(1, 1 << n) if names[v][0] == names[0][0]]
    for y, (z, j) in enumerate(names):
        periods = [v for v in periods if names[y ^ v][0] == z]
        if not periods:
            break
    assert not periods
    reference = Counter(z for z, _ in names)
    for i, v in enumerate(cols):
        observed = Counter()
        for y, (z, j) in enumerate(names):
            a, _ = names[y ^ (1 << i)]
            observed[a] += 1
            s = a ^ v
            assert (s ^ z) in (d[j], d[j-1])
            # Verify a row identity for all databases simultaneously.
            assert answers[a] ^ answers[s] ^ mul(replies[s], v) == 1 << i
        assert observed == reference
        # B is independent of i by construction.
    print("k", k, "N", n, "pairs", n << n, "ranks", max_rank,
          rank(a_diff), rank(b_diff), "names", len(a_rows), len(b_rows),
          "queries", k, k+k.bit_length(), "answers", 1, 2*k)


def h(e):
    return -e*log2(e)-(1-e)*log2(1-e) if e else 0.


def sizes(n, b):
    t = n*(b+1)
    r = floor((n-sqrt(n))/log2(t))
    low = 1-(comb(r, 2)+4*r*(b+1)*t**(r-1))/(1 << n)
    low -= 4*(2*r*(2*h(n**-2)+b/(1 << n)) + (r-1)*(b+1)/t)
    assert low > 0
    v = sum(comb(4*b, i) for i in range(min(4*b, r-1)+1))
    print("substitution n", n, "b", b, "eps=n^-2 r", r, "p", round(low, 6),
          "name entropy bounds", floor(low*(r*n-log2(factorial(r)))-1),
          floor(low*((r-1)*n-log2(factorial(r-1)*v))-1))


if __name__ == "__main__":
    synergy()
    for axes in (2, 3, 4):
        array_test(axes, 5)
    for size in (4, 5):
        check_names(size)
    for size in (256, 1024, 8192):
        sizes(size, size)
