"""Full fair-mask experiment. Coordinates represent the empty and singleton raw tables."""
from collections import Counter


def run(n):
    N = 1 << n
    directions = [(1, *((i >> j) & 1 for j in range(n))) for i in range(N)]
    zero = (0,) * (n + 1)
    counts = [zero]
    for d in directions:
        counts += [tuple(a + b for a, b in zip(q, d)) for q in counts]
    addresses = set(counts)
    # Two radius-one balls partition the first three bits; for n=4 use one copy per slice.
    groups = [(off + center, [off + (center ^ (1 << j)) for j in range(3)])
              for off in range(0, N, 8) for center in (0, 7)]
    slots = {label: slot for slot, (c, leaves) in enumerate(groups) for label in [c] + leaves}
    assert len(slots) == N

    def bank(q):
        total, *ones = q
        rows = []
        for center, leaves in groups:
            coeff = [0] * N
            for j, z in enumerate(leaves):
                coeff[z] = total - ones[j] if center & (1 << j) else ones[j]
            coeff[center] = total - sum(coeff)
            rows.append(tuple(coeff))
        return rows

    menus = {q: bank(q) for q in addresses}
    # One pass through all N * 2^N actual seed occurrences. Multiplicity is preserved.
    edges = Counter()
    q_distribution = Counter(counts)
    for i in range(N):
        right_distribution = Counter()
        for s, q in enumerate(counts):
            r = counts[s ^ (1 << i)]
            edges[q, r, i] += 1
            right_distribution[r] += 1
        assert right_distribution == q_distribution
    for (q, r, i), mult in edges.items():
        assert edges[r, q, i] == mult
        lrow, rrow = menus[q][slots[i]], menus[r][slots[i]]
        sign = r[0] - q[0]
        assert abs(sign) == 1 and all(sign * (b-a) == int(i == z) for z,(a,b) in enumerate(zip(lrow,rrow)))

    # Complete public cover: every target (x,y) has a real edge between two small fixed tables.
    dx = n // 2
    mx, my = 1 << dx, 1 << (n - dx)
    base = (1 << mx) - 1   # every (x,0) is included, other y absent
    cover_left, cover_right = set(), {}
    for x in range(mx):
        s = base ^ (1 << x)
        l = counts[s]
        cover_left.add(l)
        for y in range(my):
            i = x + mx*y
            assert not s & (1 << i)
            r = counts[s ^ (1 << i)]
            assert (l, r, i) in edges
            assert cover_right.setdefault(y, r) == r
    assert len(cover_left) == mx and len(set(cover_right.values())) == my
    print(f'n={n} records={N} fair_seeds={len(counts)} addresses_per_role={len(addresses)} '
          f'oriented_labelled_edges={len(edges)} honest_seed_target_occurrences={sum(edges.values())} '
          f'max_same_oriented_edge_multiplicity={max(edges.values())} integer_width={len(groups)} '
          f'joint_recovery_cover={mx}+{my} labels={N} min_width_at_least={(N+mx+my-1)//(mx+my)}')


if __name__ == '__main__':
    run(3)
    run(4)
