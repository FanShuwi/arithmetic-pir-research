"""Finite checks for ISLANDS. No third-party modules."""
from itertools import combinations
from functools import lru_cache


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def bits(points):
    return sum(1 << j for j in points)


@lru_cache(None)
def shift(mask, t):
    return bits(x ^ t for x in members(mask))


def all_flats(n):
    """All positive-dimensional affine flats, stored as bit sets."""
    spaces = {1}
    for _ in range(n):
        spaces = {u | shift(u, v) for u in spaces
                  for v in range(1, 1 << n) if not (u >> v) & 1}
        yield from sorted({shift(u, v) for u in spaces
                           for v in range(1 << n)})


def slice_search(n):
    m = 1 << n
    all_labels = (1 << m) - 2
    # Since the edge differences span the whole slice, an affine basis of
    # the vertex set can be sent to these marked points.
    basis = 1 | bits(1 << j for j in range(n))
    outside = list(members(all_labels & ~basis))
    flats = tuple(all_flats(n))
    visits = 0

    def dfs(unfixed, labels, options):
        nonlocal visits
        visits += 1
        if not unfixed:
            return labels == 0
        # Every remaining label must be an edge between two unfixed vertices.
        if labels.bit_count() * 2 > sum(max(B.bit_count() for B in opt)
                                        for opt in options.values()):
            return False
        x = min(options, key=lambda y: len(options[y]))
        rest = unfixed ^ (1 << x)
        for B in options[x]:
            used = shift(B & rest, x)
            if used & ~labels:
                continue
            avail = labels ^ used
            child = {}
            for y in members(rest):
                child[y] = [C for C in options[y]
                            if ((C >> x) ^ (B >> y)) & 1 == 0
                            and not shift(C & rest, y) & ~avail]
                if not child[y]:
                    break
            else:
                if dfs(rest, avail, child):
                    return True
        return False

    candidates = 0
    for size in range(n + 1, m // 2 + 2):
        for extra in combinations(outside, size - n - 1):
            pts = basis | bits(extra)
            if any(not (pts & shift(pts, j)) for j in range(1, m)):
                continue
            candidates += 1
            # At y, B_y is affine. Its parallel flat through y contains
            # no other vertex of T (it is F_y intersected with the slice).
            cells = [B for B in flats if not B & ~pts]
            options = {y: [B for B in cells if not (B >> y) & 1 and
                           shift(B, y ^ next(members(B))) & pts == 1 << y]
                       for y in members(pts)}
            if all(options.values()) and dfs(pts, all_labels, options):
                assert n == 2
                print("slice", n, "possible", size)
                return
    assert n in (3, 4)
    print("slice", n, "impossible", candidates, "spanning sets tested", visits, "nodes")


def det(rows):
    rows = rows[:]
    for j in range(len(rows)):
        i = next((k for k in range(j, len(rows)) if rows[k] >> j & 1), -1)
        if i < 0:
            return 0
        rows[i], rows[j] = rows[j], rows[i]
        for k in range(j + 1, len(rows)):
            if rows[k] >> j & 1:
                rows[k] ^= rows[j]
    return 1


def reflected(n):
    m = n * (n + 1) // 2
    addresses = [set() for _ in range(1 << n)]
    for coins in range(1 << m):
        p = coins & 1
        U = (coins & ((1 << n) - 1)) | 1
        R = [1 << i for i in range(n)]
        for k, (i, j) in enumerate(combinations(range(n), 2), n):
            R[i] |= (coins >> k & 1) << j
        linear = []
        for t in range(1 << n):
            rows = [R[i] * (1 ^ (t >> i & 1)) ^ (R[i - 1] if i else p << (n - 1))
                    for i in range(n)]
            for i in members(U ^ 1):
                rows[0] ^= rows[i]
            assert det(rows) ^ p == int(t == 0)
            for i, r in enumerate(rows):
                assert r & ((1 << i) - 1) == ((1 << i) >> 1)
            name = sum(row << (n * j) for j, row in enumerate(rows))
            addresses[t].add(name)
            linear.append(name)
            if t:
                bit = t & -t
                assert name == linear[t ^ bit] ^ linear[bit] ^ linear[0]
    assert all(len(S) == 1 << m and S == addresses[0] for S in addresses)
    print("determinant", n, "width", m, "input-coin pairs", 1 << (m+n))


if __name__ == "__main__":
    for length in range(2, 5):
        slice_search(length)
    for length in range(1, 5):
        reflected(length)
