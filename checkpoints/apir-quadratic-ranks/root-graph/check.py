"""Checks on the complete one-step outer-product PIR query graph; Python 3."""
from collections import Counter
from itertools import product


def outer(a, b, width):
    return sum((b << (width * j)) for j in range(width) if (a >> j) & 1)


def translate(site, a, b, c, n):
    side, v, m = site
    if side == 'R':
        return side, v ^ a, m ^ outer(v, b, n) ^ c
    return side, v ^ b, m ^ outer(a, v, n) ^ c ^ outer(a, b, n)


def check_cycle(sites, n):
    assert len(sites) == 8 and len(set(sites)) == 8
    colors = []
    for j, v in enumerate(sites):
        w = sites[(j + 1) % 8]
        r, l = (v, w) if v[0] == 'R' else (w, v)
        assert (r[0], l[0]) == ('R', 'L')
        assert r[2] ^ outer(r[1], l[1], n) == l[2]
        colors.append(r[1] ^ l[1])
    assert len(set(colors)) == 8
    return colors


def rainbow():
    cycle = [('R', 0, 0), ('L', 0, 0), ('R', 1, 0), ('L', 3, 3),
             ('R', 0, 3), ('L', 4, 3), ('R', 1, 7), ('L', 7, 0)]
    for n in range(4, 10):
        assert check_cycle(cycle, n) == list(range(8))
        for a, b, anchor in [(0, 8, 'R'), (8, 0, 'L')]:
            shifted = [translate(v, a, b, 0, n) for v in cycle]
            assert (anchor, 0, 0) in shifted
            assert check_cycle(shifted, n) == list(range(8, 16))
            for v, m in [(0, 0), (3, 5), ((1 << n) - 1, (1 << (n*n)) - 1)]:
                # Both origin anchor types translate to coordinate v.
                c = m if anchor == 'R' else m ^ outer(v, v, n)
                for chosen in (cycle, shifted):
                    moved = [translate(site, v, v, c, n) for site in chosen]
                    assert (anchor, v, m) in moved
                    assert check_cycle(moved, n) == check_cycle(chosen, n)
    print('rainbow: disjoint palettes 0..7 and 8..15 through both anchors; n=4..9')


def cover(n, t):
    k, m = n-t, 1 << t
    lengths = [k//m + (j < k % m) for j in range(m)]
    masks, start = [], t
    for length in lengths:
        masks.append(((1 << length) - 1) << start)
        start += length
    rights = [set() for _ in range(m)]
    colors = set()
    for ubar in range(1 << k):
        u = ubar << t
        y = 0
        for alpha, mask in enumerate(masks):
            y ^= outer(alpha, u & mask, n)
        for alpha in range(m):
            color = alpha ^ u
            assert color not in colors
            colors.add(color)
            b = y ^ outer(alpha, u, n)
            rights[alpha].add(b)
            assert b ^ outer(alpha, u, n) == y
    counts = [len(row) for row in rights]
    assert len(colors) == (1 << n)
    assert counts == [1 << (k-d) for d in lengths]
    return 1 << k, sum(counts)


def small_maps(t, k):
    """Enumerate all functions Y with Y(0)=0 for small t,k, including nonlinear."""
    entries = 1 << k
    matrices = 1 << (t*k)
    m = 1 << t
    def prefix_outer(a, u):
        return sum(u << (k*j) for j in range(t) if a >> j & 1)
    table = [[prefix_outer(a, u) for u in range(entries)] for a in range(m)]
    best, best_linear = entries*m+1, entries*m+1
    hist = Counter()
    for rest in product(range(matrices), repeat=entries-1):
        y = (0, *rest)
        cost = sum(len({p ^ q for p,q in zip(y, row)}) for row in table)
        best = min(best, cost)
        hist[cost] += 1
        linear = all(y[s^u] == y[s]^y[u] for s in range(entries) for u in range(entries))
        if linear:
            best_linear = min(best_linear, cost)
    d, rem = divmod(k,m)
    predicted = (m-rem)*(1 << (k-d))
    if rem:
        predicted += rem*(1 << (k-d-1))
    assert best_linear == predicted
    print(f'one-left-per-u t={t}, k={k}, functions={sum(hist.values())}, '
          f'least right vertices (all maps/linear maps)={best}/{best_linear}')


if __name__ == '__main__':
    rainbow()
    for n, t in [(4,1),(5,2),(10,2),(13,2),(16,3)]:
        print(f'cover n={n}, t={t}, (left,right)={cover(n,t)}')
    for t, k in [(1,2),(2,2),(3,2)]:
        small_maps(t, k)
