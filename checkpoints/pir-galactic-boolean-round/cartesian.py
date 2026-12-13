"""Generalized weights of square-free Cartesian evaluations, Python 3.10+."""
from itertools import product, combinations_with_replacement
from math import comb, prod


def count(m, h, b, equal=False):
    # Count integers less than b with at most (or exactly) h one bits.
    assert 0 <= b <= 1 << m
    val = 0
    for i in range(m, -1, -1):
        if h < 0:
            break
        if b >> i & 1:
            val += (comb(i, h) if equal else sum(comb(i, j)
                                                for j in range(min(h, i) + 1)))
            h -= 1
    return val


def limit(m, h, L, equal=False):
    lo, hi = 0, (1 << m) + 1
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if count(m, h, mid, equal) <= L:
            lo = mid
        else:
            hi = mid
    return lo


def weight(sizes, b):
    # First digit is least significant and has largest alphabet.
    val, seen = 0, 1
    for i in range(len(sizes), -1, -1):
        if b >> i & 1:
            val += seen * prod(sizes[:i])
            if 0 < i < len(sizes):
                seen *= sizes[i] - 1
    return val


def cap(sizes, h, L, equal=False):
    sizes = tuple(sorted(sizes, reverse=True))
    m = len(sizes)
    b = limit(m, h, L, equal)
    val = weight(sizes, b)
    if equal:
        assert len(set(sizes)) == 1 and h > 0
        for j in range(h):
            val += (sizes[0]-1)**j * (comb(m, j) - count(m, j, b, True))
    return val


def hierarchy(sizes, h, equal=False):
    m = len(sizes)
    k = count(m, h, 1 << m, equal)
    return [prod(sizes)-cap(sizes, h, k-r, equal) for r in range(1, k+1)]


def ideals(m):
    if m == 0:
        return [0, 1]
    layer = ideals(m-1)
    return [p | (q << (1 << (m-1))) for p in layer for q in layer
            if q & ~p == 0]


def check_ideals():
    pairs, total = 0, 0
    for m in range(1, 6):
        downsets = [[x for x in range(1 << m) if M >> x & 1] for M in ideals(m)]
        layers = [[sum(x.bit_count() <= h for x in fam) for h in range(m+1)]
                  for fam in downsets]
        for sizes in combinations_with_replacement((11, 5, 3, 2), m):
            w = [prod(a-1 for i, a in enumerate(sizes) if x >> i & 1)
                 for x in range(1 << m)]
            ps = [0]
            for z in w:
                ps.append(ps[-1] + z)
            assert ps == [weight(sizes, b) for b in range(1+(1 << m))]
            for p in range((1 << m)+1):
                for q in range(1+min(p, (1 << m)-p)):
                    assert ps[p] + (sizes[-1]-1) * ps[q] <= ps[p+q]
                    assert ps[-1]-ps[-1-q] >= (sizes[-1]-1)*(ps[-1-p]-ps[-1-p-q])
                    pairs += 1
            hist = [[-1] * (1 + count(m, h, 1 << m)) for h in range(m+1)]
            eq = [[-1] * (1 + comb(m, h)) for h in range(m+1)]
            same = sizes[0] == sizes[-1]
            for fam, low in zip(downsets, layers):
                z = sum(w[j] for j in fam)
                assert z <= ps[len(fam)]
                for h, L in enumerate(low):
                    hist[h][L] = max(hist[h][L], z)
                    if h > 0 and same:
                        r = L-low[h-1]
                        eq[h][r] = max(eq[h][r], z)
                total += 1
            for h, vals in enumerate(hist):
                assert vals == [cap(sizes, h, L) for L in range(len(vals))]
                if same and h:
                    assert eq[h] == [cap(sizes, h, L, True) for L in range(1+comb(m, h))]
    print("weighted intervals", pairs, "weighted down-sets", total)


def insert(B, v, p):
    v = list(v)
    for i, row in B:
        if v[i]:
            v = [(x-v[i]*y) % p for x, y in zip(v, row)]
    if not any(v):
        return B
    j = next(i for i, x in enumerate(v) if x)
    a = pow(v[j], -1, p)
    v = tuple(x*a % p for x in v)
    rows = [(i, tuple((x-u[j]*y) % p for x, y in zip(u, v))) for i, u in B]
    return tuple(sorted(rows + [(j, v)]))


def brute(sizes, h, p, equal=False):
    # Enumerate all flats of the actual evaluation matroid, without a footprint bound.
    grid = [tuple((i+j+1) % p for i in range(a)) for j, a in enumerate(sizes)]
    if equal:
        grid = [range(a) for a in sizes]
    mons = [s for s in range(1 << len(sizes))
            if (s.bit_count() == h if equal else s.bit_count() <= h)]
    rows = [tuple(prod(x for i, x in enumerate(t) if s >> i & 1) % p for s in mons)
            for t in product(*grid)]
    flats, sizes_of_closures, val = {()}, [], 0
    for j in range(len(mons)+1):
        nxt = set()
        best = 0
        for B in flats:
            cnt = 0
            for row in rows:
                new = insert(B, row, p)
                if new == B:
                    cnt += 1
                else:
                    nxt.add(new)
            best = max(best, cnt)
            val += 1
        sizes_of_closures.append(best)
        assert best == cap(sizes, h, j, equal)
        flats = nxt
    print("flats", sizes, "h", h, "homogeneous", equal, "count", val,
          "max closures", sizes_of_closures)


if __name__ == "__main__":
    check_ideals()
    for sizes, h, p, eq in [((2, 3), 1, 5, False), ((3, 2, 2), 2, 5, False),
                            ((2, 2, 4), 2, 5, False), ((3, 3, 3), 1, 3, False),
                            ((3, 3, 3), 2, 3, True), ((2, 2, 2, 2), 2, 2, True)]:
        brute(sizes, h, p, eq)
    for sizes, h in [((2, 3, 5, 7, 11), 2), ((3,)*5, 2), ((2,)*4, 1)]:
        print("weights", sizes, "h", h, hierarchy(sizes, h))
    print("projective square-free cubic m=6 q=4",
          [w//3 for w in hierarchy((4,)*6, 3, True)])
    vals = [prod(w for j, w in enumerate((4, 4, 2, 2, 2)) if x >> j & 1)
            for x in range(32) if x.bit_count() == 3]
    assert sum(vals[:3]) == 80 and sum(sorted(vals)[-3:]) == 96
    print("unequal exact degree counterexample", sum(vals[:3]), sum(sorted(vals)[-3:]))
    print("first rank deficit at m=512 h=8 alphabet=4",
          4**512 - cap((4,)*512, 8, count(512, 8, 1 << 512)-1) == 3**8 * 4**504)
