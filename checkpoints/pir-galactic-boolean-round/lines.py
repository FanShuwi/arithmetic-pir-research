"""Checks for LINES.md. Finite geometry, with no external dependencies."""
from collections import Counter
from itertools import product
from math import comb


def all_lines(q, d):
    pts = list(product(range(q), repeat=d))
    if q == 4:
        # F4 = F2[z]/(z^2+z+1).
        def add(a, b):
            return a ^ b

        def mul(a, b):
            w = a*(b & 1) ^ ((a << 1) if b & 2 else 0)
            return w ^ (7 if w & 4 else 0)
    else:
        def add(a, b):
            return (a+b) % q

        def mul(a, b):
            return a*b % q

    point = {p: 1 << i for i, p in enumerate(pts)}
    lines = set()
    for u in pts:
        for v in pts[1:]:
            w = sum(point[tuple(add(a, mul(t, b)) for a, b in zip(u, v))] for t in range(q))
            assert w.bit_count() == q
            lines.add(w)
    assert len(lines)*q*(q-1) == len(pts)*(len(pts)-1)
    return sorted(lines)


def core(q, d):
    lines = all_lines(q, d)
    n = q**d
    full = (1 << n)-1
    hist = Counter()
    small = None
    for bits in range(1 << (n-1)):
        pairs = []
        for line in lines:
            a = line & bits
            if a.bit_count() == 1:
                pairs.append((a, line))
            elif (line ^ a).bit_count() == 1:
                pairs.append((line ^ a, line))
        remain = full
        while True:
            now = 0
            for anchor, line in pairs:
                if not line & ~remain:
                    now |= anchor
            if now == remain:
                break
            remain = now
        hist[remain.bit_count()] += 1
        if remain:
            ok = [(a, l) for a, l in pairs if not l & ~remain]
            if small is None or remain.bit_count() < small[0]:
                small = remain.bit_count(), bits, remain, ok
    print("cores", q, d, sorted(hist.items()))
    if small is not None:
        size, colors, remain, pairs = small
        # Check whether uniform on this core suffices for the selected rule.
        edges = {a: l ^ a for a, l in pairs}
        indeg = [sum(bool(w & v) for w in edges.values()) for v in edges]
        assert len(edges) == size
        print("witness", format(colors, "x"), "support", format(remain, "x"), "indeg", sorted(indeg))


def geom():
    for q in range(5, 401):
        assert 2*(q*q-3*q+3) > q*q
    core(3, 1)
    core(3, 2)
    core(4, 1)
    core(4, 2)
    core(5, 1)


def irreducibles(q, d):
    # For d<=5 a monic polynomial is irreducible iff there are no linear
    # factors and (if d>=4) no irreducible quadratic factor.
    assert 2 <= d <= 5
    allval = [[tuple(pow(t, i, q)*a % q for t in range(q))
               for a in range(q)] for i in range(d+1)]
    squares = {i*i % q for i in range(1, q)}

    def good(pair, f):
        a, b = pair
        u, v = 1, 0
        for c in reversed(f):
            u, v = (c-a*v) % q, (u-b*v) % q
        return u or v

    pairs = [p for p in product(range(q), repeat=2)
             if (p[1]**2-4*p[0]) % q not in squares | {0}] if d >= 4 else []
    # Substituting X+a gives a unique representative with no X^(d-1)
    # if d is invertible. Reinsert the q rotations on the sign word.
    norm = d % q != 0
    multiplicity = q if norm else 1
    words = set()
    count = 0
    full = (1 << q)-1
    one = None
    witness = {}
    for raw in product(range(q), repeat=d-int(norm)):
        f = raw+(0,) if norm else raw
        cols = [allval[i][a] for i, a in enumerate(f) if a]+[allval[d][1]]
        vals = [sum(col) % q for col in zip(*cols)]
        if 0 in vals or not all(good(p, f) for p in pairs):
            continue
        count += multiplicity
        t = sum(1 << j for j, a in enumerate(vals) if a in squares)
        for r in range(multiplicity):
            right = min(t, t ^ full)
            words.add(right)
            if q <= 7:
                witness.setdefault(right, (f, r, right != t))
            if right == 1 and one is None:
                one = f, r
            t = (t >> 1) | ((t & 1) << (q-1))
    assert count == (q**d-q**(2 if d == 4 else 1))//d
    print("q,d", q, d, "irred", count, "nonconstant", len(words-{0}), "/", (1 << (q-1))-1,
          "singleton", one)
    ok = len(words-{0}) == (1 << (q-1))-1
    if ok and q <= 7:
        decode(q, d, witness)
    return ok


def decode(q, d, wit):
    # The database-dependent multiplication rule is used by the servers
    # alone. Client uses only the public vector coordinates.
    vectors = list(product(range(q), repeat=d))[1:]
    square = {}
    checks = 0
    for bits, (f, a, neg) in wit.items():
        if not bits:
            continue
        if f not in square:
            colors = set()
            for v in vectors:
                t = [0]*(2*d-1)
                for i, x in enumerate(v):
                    for j, y in enumerate(v):
                        t[i+j] += x*y
                for i in range(2*d-2, d-1, -1):
                    for j, c in enumerate(f):
                        t[i-d+j] -= c*t[i]
                colors.add(tuple(y % q for y in t[:d]))
            assert 2*len(colors) == len(vectors)
            square[f] = colors
        for j in range(q):
            seen = set()
            for v in vectors:
                # x=(a-root)*v
                x = tuple((a*v[t] - (v[t-1] if t else 0)+v[-1]*f[t]) % q for t in range(d))
                y = tuple((s+j*z) % q for s, z in zip(x, v))
                seen.add(y)
                b = int(y in square[f])
                mask = int(v not in square[f]) ^ int(neg)
                assert b ^ mask == (bits >> j & 1)
                assert b ^ mask ^ 1 == 1-(bits >> j & 1)
                checks += 2
            assert seen == set(vectors)
    print("q", q, "d", d, "nonconstant all-tape reads", checks)


def gap_checks():
    cases = 0
    for d in (2, 3, 5, 9):
        for s in (1, 2, 17):
            for n in [8*d*d, 8*d*d+1, 40*d*d]:
                for q in (s*n, s*n+1, 50*s*n):
                    T = n*(q-s)-1
                    U = q*(n-1)+d*(q-1)
                    assert T > 0 and U-T <= d*q
                    assert n*(comb(U+d, d)-comb(T+d, d)) <= 4*d*d*comb(T+d, d)
                    for k in range(1, d+1):
                        assert comb(T+k, k) <= q**k*comb(n+k-1, k)
                        cases += 1
    print("Hilbert gap integer checks", cases)


if __name__ == "__main__":
    geom()
    gap_checks()
    for p in [3, 5, 7, 11, 13, 17]:
        for degree in range(2, 6):
            if irreducibles(p, degree):
                break
