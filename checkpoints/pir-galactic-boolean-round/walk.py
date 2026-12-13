"""Exact checks for WALK and FLATS. Python 3.10+, standard library only."""
from itertools import product
from math import comb
from collections import Counter


def xor_all(rows):
    s = 0
    for u in rows:
        s ^= u
    return s


def basis(rows):
    leaders = {}
    for x in rows:
        while x:
            b = x.bit_length()
            if b not in leaders:
                leaders[b] = x
                break
            x ^= leaders[b]
    return tuple(leaders.values())


def span(rows):
    s = [0]
    for x in basis(rows):
        s += [y ^ x for y in s]
    return s


def check_paths(n):
    """Compute all virtual replies as rows, so equality tests all DBs at once."""
    m = 1 << n
    marg = [[Counter() for _ in range(n + 1)] for _ in range(m)]
    total = zeros = 0
    for seed in product(range(m), repeat=n):
        shifts = [0]
        final = [0] * m
        for i in range(m):
            marg[i][-1][seed] += 1
        for j, s in enumerate(seed):
            zeros += len(set(shifts)) < len(shifts)
            for i in range(m):
                marg[i][j][seed[:j] + (i ^ s,)] += 1
                final[i] ^= xor_all(1 << (i ^ s ^ h) for h in shifts)
            shifts += [h ^ s for h in shifts]
        t = xor_all(1 << h for h in shifts)
        assert all((z ^ t) == 1 << i for i, z in enumerate(final))
        total += m
    assert all(a == marg[0] for a in marg)
    print("virtual n", n, "targets*seeds", total, "zero prefix sums", zeros,
          "marginals", [len(c) for c in marg[0]])


def all_flats(n):
    m = 1 << n
    layer = {(0,)}
    while layer:
        nxt = set()
        for u in sorted(layer):
            unseen = set(range(m))
            while unseen:
                j = min(unseen)
                h = tuple(sorted(j ^ x for x in u))
                unseen.difference_update(h)
                yield h
                if j:
                    nxt.add(tuple(sorted(u + h)))
        layer = nxt


def support(a):
    while a:
        b = a & -a
        yield b.bit_length() - 1
        a ^= b


def pairing(v, w, h, d):
    out = [0] * d
    for i in h:
        for j in support(w[i]):
            out[j] ^= v[i]
    return out


def check_flats(n):
    m = 1 << n
    flats = list(all_flats(n))
    ks = Counter(len(h).bit_length() - 1 for h in flats)
    for s in range(n + 1):
        ix = [j for j in range(m) if j.bit_count() <= s]
        v = [sum(1 << b for b, a in enumerate(ix) if a & i == a)
             for i in range(m)]
        assert len(basis(v)) == len(ix)
        found = set()
        for flat in flats:
            k = len(flat).bit_length() - 1
            r = len(basis(pairing(v, v, flat, len(ix))))
            assert r == sum(comb(k, j) for j in range(max(0, k-s), min(k, s)+1))
            found.add((k, r))
        assert len(found) == n + 1
        assert max(r for k, r in found) <= comb(2*s, s)
        if n == 5:
            print("n=5, s", s, "d", len(ix), "rank by flat dimension",
                  [r for k, r in sorted(found)])
    print("affine flats n", n, "counts", [ks[k] for k in range(n+1)],
          "checks", (n+1) * len(flats))


def check_frequency():
    # Different left and right columns in F_2^3, including a repeated column.
    v = (4, 5, 6, 7, 1, 2, 3, 4)
    w = (3, 7, 4, 6, 5, 1, 2, 5)
    n = len(v)
    # Check balance by inspecting every subset of the column indices.
    for z in (v, w):
        for h in range(1 << n):
            sub = [z[j] for j in support(h)]
            assert n*len(basis(sub)) >= 3*len(sub)
    cols = [pairing(v, w, support(a), 3) for a in range(1 << n)]
    rows = [pairing(w, v, support(a), 3) for a in range(1 << n)]
    # A low test on one side does not have to be low in both orientations.
    left = (0b10000001,)
    right = (0b10010000,)
    sl = basis(t for c in left for t in cols[c])
    sr = basis(t for c in right for t in rows[c])
    assert len(sl) == len(sr) == 1
    hits = Counter()
    for a in range(1 << n):
        for i in range(n):
            x = v[i] in span(sl+tuple(cols[a]))
            for c, d in product(span(left), span(right)):
                b = a ^ c ^ d ^ (1 << i)
                y = w[i] in span(sr+tuple(rows[b]))
                hits[int(x), int(y)] += 1
                assert x or y
                assert len(basis(rows[b])) <= len(basis(cols[a])) + 3
    assert all(hits[z] for z in [(0, 1), (1, 0), (1, 1)])
    print("frequency edges", sum(hits.values()), "only L, only R, both",
          [hits[z] for z in [(1, 0), (0, 1), (1, 1)]])


def check_joint():
    # N=d=7, M(a)=diag(a), one free bit per name. Two equiprobable
    # query names on each side, coupled by the parity of the target.
    # Put an AND of the two locally corrected letters into the sign.
    n, m = 7, 8
    vecs = [tuple(1 if j == h else 0 for j in range(m)) for h in range(m)]
    def apply(X, f):
        H, V = [0]*m, [0]*m
        for i in range(n):
            for q in (0, 1):
                r = 2+(q ^ (i & 1))
                a, b = (X >> q) & 1, (X >> r) & 1
                B = [[(-1)**(((z ^ a) & (t ^ b)) ^ (i & b) ^ a)
                      if (z or a or not t) else 1 for t in (0, 1)] for z in (0, 1)]
                u = [sum(B[j][t]*f[2*r+t] for t in (0, 1)) for j in (0, 1)]
                v = [sum(B[t][j]*f[2*q+t] for t in (0, 1)) for j in (0, 1)]
                for j in (0, 1):
                    H[2*q+j] += (-1)**((X >> i) & 1) * u[j]
                    H[2*r+j] += (-1)**((X >> i) & 1) * v[j]
                    V[2*q+j] += sum(B[j][t]*v[t] for t in (0, 1))
                    V[2*r+j] += sum(B[t][j]*u[t] for t in (0, 1))
        return H, V  # both multiplied by n
    def rank_support(values):
        a = values[:]
        for h in (1 << j for j in range(n)):
            for j in range(len(a)):
                if not (j & h):
                    x, y = a[j], a[j ^ h]
                    a[j] = [u+v for u, v in zip(x, y)]
                    a[j ^ h] = [u-v for u, v in zip(x, y)]
        return max((j.bit_count() for j, x in enumerate(a) if any(x)), default=0)
    heights = [0]*3
    for f in vecs:
        hv = [apply(X, f) for X in range(1 << n)]
        powers = [apply(X, [8*x-y for x, y in zip(H, V)])
                  for X, (H, V) in enumerate(hv)]
        tests = [[H for H, V in hv], [V for H, V in hv],
                 [[8*x-y for x, y in zip(H, V)] for H, V in powers]]
        heights = [max(a, rank_support(b)) for a, b in zip(heights, tests)]
    assert all(x <= y for x, y in zip(heights, (3, 2, 6)))
    cases = 0
    for s in range(10):
        for h in (0, 1, 2, 3):
            aa = bb = cc = 0
            for X in range(1 << n):
                f = [sum((1-2*((X & i).bit_count() & 1)) *
                         ((i*i+(j+1)*(s+1)*(i+2)) % 11-5)
                         for i in range(1 << n) if i.bit_count() <= h)
                     for j in range(m)]
                H, V = apply(X, f)
                aa += sum(x*x for x in f)
                bb += sum(x*y for x, y in zip(f, H))
                cc += sum(x*y for x, y in zip(f, V))
            # Clear the denominators in (8) before squaring.
            assert max(0, abs(bb)-2*(1+h)*aa)**2 <= 4*(1+h)*aa*cc
            cases += 1
    print("joint decoder, max Walsh ranks H, V, (8H-V)^2", heights,
          "quadratic inequality checks", cases)


def finite_bounds():
    # Numerical examples for affine measurements. No uploads are dropped.
    from math import log2
    for n in (100, 300, 1000, 3000, 10000):
        s, u, ell = n//5, n**2, n**2
        d = sum(comb(n, j) for j in range(s+1))
        r = ell*comb(2*s, s)
        def first_t(local):
            for t in range(n+1):
                if local:
                    k = (694*(u+2+t)+999)//1000
                    rhs = 144*(1 << t)*(r+(2*r+1)*k)
                else:
                    # Equivalent ceiling with very large square roots, rounded
                    # upward using integer arithmetic and ln 2 <= 694/1000.
                    from math import isqrt
                    scaled = isqrt((2 << t) * 10**12) + 1
                    k = (scaled*694*(8+u+1+3*t)+10**9-1)//10**9
                    rhs = 20*(1 << t)*(r+(2*r+1)*k)
                if d < rhs:
                    return t
            raise AssertionError
        print("n", n, "log2(d / central binomial)", round(log2(d)-log2(comb(2*s, s)), 4),
              "necessary extra bits, joint / product", first_t(False), first_t(True))


if __name__ == "__main__":
    for n in (1, 2, 3):
        check_paths(n)
    for n in (1, 2, 3, 4, 5, 6):
        check_flats(n)
    check_frequency()
    check_joint()
    finite_bounds()
