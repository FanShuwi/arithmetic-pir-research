"""Independent integer checks; replay from this directory with Python 3."""
from collections import Counter, defaultdict
from itertools import product

PIVOT = (2, 1, 0, 1, 2, 0, 0, 0)


def left_tables(right, target):
    return tuple(tuple(v ^ (s != i) for s, v in enumerate(row))
                 for row, i in zip(right, target))


def pattern(tables, record):
    return sum(row[s] << j for j, (row, s) in enumerate(zip(tables, record)))


def parity_means_zero(right, target, alternatives):
    """Compute both physical banks for EVERY possible choice of the pivot."""
    left = left_tables(right, target)
    totals = [Counter(), Counter()]
    for signs in product(range(2), repeat=len(target)):
        z = tuple(b if flip else a for a, b, flip in zip(target, alternatives, signs))
        x = (-1)**sum(signs)
        for bank, q in zip(totals, (left, right)):
            a = pattern(q, z)
            for pivot, symbol in enumerate(z):
                bank[(a, pivot, symbol)] += x
    assert all(value == 0 for bank in totals for value in bank.values())


def four_axes():
    archival = ((0, 1), (0, 1), (0, 0), (0, 0))
    target = (0, 0, 0, 0)
    assert left_tables(archival, target) == ((0, 0), (0, 0), (0, 1), (0, 1))
    parity_means_zero(archival, target, (1, 1, 1, 1))
    print("Archived nonzero mask: all 256 possible tagged-by-role, pattern, pivot and symbol rows vanish; target = 1")
    q = ((0, 0, 1, 1),) * 4
    for target in product(range(4), repeat=4):
        alt = tuple(next(j for j in range(4) if j != x and (q[k][x] != q[k][j]) == (k < 2))
                    for k, x in enumerate(target))
        parity_means_zero(q, target, alt)
    print("One fixed nonconstant right address with even parity on each axis: separately for all 256 targets, "
          "one signed 16-record face annihilates both complete all-pivot banks")


def compressions(tables):
    """Construct the actual packed reply, retaining the local data needed for decoding."""
    return sorted((j, s, a) for a, j in enumerate(PIVOT)
                  for s, bit in enumerate(tables[j]) if bit == (a >> j & 1))


def make_cut(b):
    """Construct independent cuts in the 32-vertex graph, without using archived hex masks."""
    edges = defaultdict(set)
    for flips in range(1, 8):
        for a in range(8):
            if (a ^ b) & ~flips:
                continue
            c = a ^ flips
            u = (0, a, not ((flips >> PIVOT[a]) & 1))
            v = (1, c, not ((flips >> PIVOT[c]) & 1))
            edges[u].add(v)
            edges[v].add(u)
    connected = {(0, b, True)}
    queue = list(connected)
    while queue:
        unseen = edges[queue.pop()] - connected
        connected.update(unseen)
        queue.extend(unseen)
    assert (1, b, True) not in connected
    return connected


def states(m):
    """Use parity characterization, independent of the archive's chosen GF(2) basis."""
    all_rows = list(product(range(2), repeat=m))
    return [(role, tables) for role in range(2) for tables in product(all_rows, repeat=3)
            if all(sum(t) % 2 == role * ((m-1) % 2) for t in tables)]


def packet(st, z):
    r, tables = st
    p = pattern(tables, z)
    j = PIVOT[p]
    return r*4*len(tables[0]) + compressions(tables).index((j, z[j], p))


def toggle(st, target):
    return 1 - st[0], left_tables(st[1], target)


def pooled():
    m, M = 2, 3
    words = list(product(range(m), repeat=3))
    possible = states(m)
    assert len(possible) == 2**(3*m-2)
    for a, mask in possible:
        assert len(compressions(mask)) == 4*m
    points = [(j, z) for j in range(M) for z in words]
    masks = tuple(possible[::5])
    assert len(masks) == 4
    public_cut = [make_cut(b) for b in range(8)]
    cases = count = orientations = 0
    side_counts = Counter()
    for active in range(M):
        for y in words:
            # Verify that the full honest query support is permuted, using the product structure.
            assert {toggle(st, y) for st in possible} == set(possible)
            # Independently vary the active complete state; idle tables have unequal raw masks.
            for raw in possible:
                q = [masks[(j+active) % len(masks)] for j in range(M)]
                q[active] = raw
                qp = q[:]
                qp[active] = toggle(raw, y)
                by_role = sorted([raw, qp[active]], key=lambda st: st[0])
                b = pattern(by_role[0][1], y)
                orient = 1 if raw[0] == 0 else -1
                decoder = []
                for role, child_mask in by_role:
                    for key, symbol, p in compressions(child_mask):
                        decoder.append(orient * int((role, p, symbol==y[key]) in public_cut[b]))
                for j, z in points:
                    got = decoder[packet(q[j],z)] - decoder[packet(qp[j],z)]
                    assert got == int((active,y) == (j,z))
                    count += 1
                side_counts[orient] += 1
                cases += 1
    assert sorted(side_counts.values()) == [cases//2]*2
    print(f"Pooled M={M}, m={m}: {cases} named edge tests ({cases//2} per orientation), {count} exact "
          f"unit coefficients at physical row indices; four lengths {M*(3*m-2)},{M*(3*m-2)},{8*m},{8*m}")


if __name__ == "__main__":
    four_axes()
    pooled()
