"""Finite checks for MOMENTS and MULTIPLIERS, standard library only."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, fsum, log2


def B(n, k):
    return sum(comb(n, j) for j in range(min(n, k)+1))


@lru_cache(None)
def degrees(n, k):
    return tuple(i for i in range(1 << n) if i.bit_count() <= k)


@lru_cache(None)
def nu(x, n, k):
    return sum(1 << i for i, s in enumerate(degrees(n, k)) if x & s == s)


def tens(x, y, width):
    return sum(y << (j*width) for j in range(x.bit_length()) if x >> j & 1)




def rank(seq):
    p = {}
    for q in seq:
        while q:
            a = q.bit_length()
            if a in p:
                q ^= p[a]
            else:
                p[a] = q
                break
    return len(p)


def H(counts):
    n = sum(counts)
    return log2(n) - fsum(x*log2(x) for x in counts if x)/n


def column_check():
    d, k, length = 4, 2, 3
    # Combine both prefix and new bit columns, use arbitrary 2-bit amplitudes.
    target = [s for s in degrees(d, k)]
    indices = [[target.index(s | (1 << j)) for s in degrees(j, k-1)]
               for j in range(d)]
    partial, records = {}, {}
    n = 0
    ranks = 0
    for amps in product((1, 2, 3), repeat=length):
        for x in product(range(1 << d), repeat=length):
            n += 1
            m = 0
            for v, a in zip(x, amps):
                m ^= tens(nu(v, d, k), a, 2)
            records.setdefault(amps, Counter())[m] += 1
            for j, ids in enumerate(indices):
                z = tuple(v % (1 << j) for v in x)
                key = j, z, amps
                if key not in partial:
                    labels = [nu(v, j, k-1) for v in z]
                    cols = [tens(t, a, 2) for t, a in zip(labels, amps)]
                    r = rank(cols)
                    assert r >= rank(labels)
                    values = []
                    for pat in range(1 << length):
                        y = 0
                        for i, col in enumerate(cols):
                            if pat >> i & 1:
                                y ^= col
                        values.append(y)
                    assert set(Counter(values).values()) == {1 << (length-r)}
                    partial[key] = r, values
                r, values = partial[key]
                ranks += r
                b = sum(((v >> j) & 1) << i for i, v in enumerate(x))
                assert values[b] == sum(((m >> (2*t)) & 3) << (2*i)
                                         for i, t in enumerate(ids))
    h = fsum(H(c.values()) for c in records.values())/len(records)
    assert h+1e-10 >= ranks/n
    for d in range(1, 11):
        for k in range(1, 11):
            assert sum(B(m, k-1) for m in range(d)) == B(d, k)-1
    print("moments", n, "ordered systems", len(partial),
          "mean rank sum", round(ranks/n, 6), "entropy given amplitudes", round(h, 6))


def mixed():
    # Every subset of two independent blocks of length two, all with a leading 1.
    rows = [tens(1+2*x, 1+2*y, 3) for x in range(4) for y in range(4)]
    profile = Counter()
    for mask in range(1 << len(rows)):
        r = rank(rows[i] for i in range(len(rows)) if mask >> i & 1)
        if r < 4:
            profile[r] = max(profile[r], mask.bit_count())
            assert mask.bit_count() <= 8  # two blocks and s=2
    print("mixed subsets", 1 << len(rows), "prefix maxima", sorted(profile.items()))


def graph():
    # N=4.  At A the auxiliary h is uniform, at B it is known.
    d, k, rad = 2, 2, 4
    nbits = 3*B(d, k)
    count = 1 << nbits
    def change(r, h):
        return tens(nu(h, d, k), r ^ rad, 3)
    def fun(db, z, h):
        return 0 if z == rad else (db >> (z ^ h)) & 1
    pairs = 0
    for i in range(rad):
        aa, bb = set(), set()
        for r in range(rad):
            h = i ^ r
            assert all(fun(db, r, h) ^ fun(db, rad, h) == (db >> i) & 1
                       for db in range(1 << rad))
            for a in range(count):
                b = a ^ change(r, h)
                aa.add((r, a))
                bb.add((h, b))
                for rr in range(rad):
                    if rr == r:
                        continue
                    a2 = b ^ change(rr, h)
                    assert a ^ a2 == tens(nu(h, d, k), r ^ rr, 3)
                    # Use a 2-bit projection.  Reconstruction from the B name,
                    # h and the projected A amplitude uses no extra list.
                    mask = sum(3 << (3*j) for j in range(B(d, k)))
                    assert (a & mask) == ((b & mask) ^ tens(nu(h, d, k), r, 3))
                    pairs += 1
        assert len(aa) == len(bb) == rad*count
    assert pairs == count*rad*rad*(rad-1)
    print("private graph edges", count*rad*rad, "nonzero two-step", pairs,
          "guess A,B", Fraction(1, rad), 1, "retained", Fraction(rad-1, rad))


def poly_prod(a, b):
    p = 0
    while b:
        if b & 1:
            p ^= a
        a <<= 1
        b >>= 1
    return p


def expansion():
    checks = 0
    for m in range(2, 8):
        base = 1 << (m-1).bit_length()
        for h in range(1 << m):
            coeff = [1]
            for _ in range(1+base):
                coeff.append(poly_prod(coeff[-1], h))
            test = [0]*(1 << m)
            test[0] = 1
            for i in range(m):
                test[1 << i] = (coeff[1] >> i) & 1
                for j in range(m):
                    v = (coeff[base+1] >> (i+base*j)) & 1
                    assert v == ((h >> i) & (h >> j) & 1)
                    test[(1 << i) | (1 << j)] = v
            for s in degrees(m, 4):
                positions = [i for i in range(m) if s >> i & 1]
                a = sum(1 << i for i in positions[:2])
                b = s ^ a
                assert test[a]*test[b] == (h & s == s)
                checks += 1
    print("two-layer monomial checks", checks)


def multiply(x, y):
    return [[sum(a*b for a, b in zip(w, z)) for z in zip(*y)] for w in x]


def trace(x):
    return sum(y[i] for i, y in enumerate(x))


def matrix():
    # Rectangular signed matrices scaled to integers.
    r = [[1, 0], [0, 1], [1, -1]]
    mats = [r, [[0, 1], [1, 0], [0, -1]], [[1, -1], [1, 1], [0, 0]]]
    sym = []
    for a in mats:
        z = [[0]*5 for _ in range(5)]
        for i, row in enumerate(a):
            for j, x in enumerate(row):
                z[i][3+j] = z[3+j][i] = x
        sym.append(z)
    def combine(ls, c):
        return [[sum(y*a[i][j] for y, a in zip(c, ls)) for j in range(5)]
                for i in range(5)]
    variance = combine([multiply(z, z) for z in sym], (1, 1, 1))
    vs = max(sum(map(abs, row)) for row in variance)
    ev = [0]*6
    for signs in product([-1, 1], repeat=3):
        z = combine(sym, signs)
        a = [[int(i == j) for j in range(5)] for i in range(5)]
        for i in range(len(ev)):
            a = multiply(multiply(a, z), z)
            ev[i] += trace(a)
    assert ev[0] <= 8*4*vs
    for j in range(1, len(ev)):
        assert ev[j] <= (2*j+1)*vs*ev[j-1]
    print("trace variance upper", vs, "eight-sign sums", *ev)


def constants(n, k):
    # Assume u <= B(n,k), g=1/2, K=1.  All estimates are integer bounds.
    cap = B(n, k)
    cut = (cap+n+1).bit_length()+12
    assert cut < n and 8*(cap+n+1)*512 <= 1 << cut
    # Thus lambda >= 1/2 - 1/16, rho >= 1/8 and log2 D >= n-cut-3.
    s = (B(n, k-1)*(n+2)).bit_length()+7
    p = s
    d = n-cut-3-2*s
    assert d > s and d <= 1 << s
    length = B(d-s, k-1)
    assert length*(d+2)*128 <= 1 << s
    # delta <= 2^-s, eta <= 1/128, h_2(delta)+d delta <= 2.
    w = 127*(B(d-s, k)-1)//128-length*(p+2)
    lower = w-(n-cut)-p
    assert cap >= lower > 0
    print("n", n, "k", k, "d,s", d, s, "min upload lower", lower,
          "fraction", round(lower/cap, 6))


if __name__ == "__main__":
    column_check()
    mixed()
    graph()
    expansion()
    matrix()
    for n, k in [(4096, 12), (65536, 16), (1048576, 20)]:
        constants(n, k)
