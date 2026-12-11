"""Independent finite checks of the physical matrix sampler and weighted Gram calculation."""
from collections import Counter
from itertools import combinations, product


def audit_sampler(p):
    mats = [q for q in product(range(p), repeat=4)
            if p == 2 or (q[0] * q[3] - q[1] * q[2]) % p != 0]
    n = len(mats)
    slots = 1 << (n - 1).bit_length()
    rank = {q: j for j, q in enumerate(mats)}
    directions = [((1, 0), (0, 1)), ((0, 1), (1, 0)), ((1, 1), (1, -1))]
    for u, v in directions:
        def at(q, t=1):
            a, b, c, d = q
            x, y = a * u[0] + b * u[1], c * u[0] + d * u[1]
            return tuple(k % p for k in (a+t*x*v[0], b+t*x*v[1], c+t*y*v[0], d+t*y*v[1]))

        if p == 2:
            perm = [rank[at(q)] for q in mats]
        else:
            seen = set()
            perm = [None] * slots
            for q in mats:
                if q in seen:
                    continue
                orbit = [at(q, t) for t in range(p)]
                assert len(set(orbit)) == p and rank[q] == min(map(rank.get, orbit))
                seen.update(orbit)
                groups = [list(range(rank[x], slots, n)) for x in orbit]
                shift = max(map(len, groups))
                line = sum(groups, [])
                for j, slot in enumerate(line):
                    other = line[(j + shift) % len(line)]
                    actual_q, actual_r = mats[slot % n], mats[other % n]
                    assert actual_q != actual_r
                    assert any(at(actual_q, t) == actual_r for t in range(1, p))
                    perm[slot] = other
        assert sorted(perm) == list(range(slots))
        assert Counter(mats[j % n] for j in range(slots)) == Counter(mats[j % n] for j in perm)
    print(f"p={p}: {n} complete matrix states, {slots} fair slots, 3 full slot permutations")


def audit_gram():
    # For the six weight-two words the degree-one slice projector is
    # P_zw = |z intersect w|/2 - 1/3 (X^t X = 2 I + J).
    # Work with 6P in integers. Its diagonal is 4 and its rank is 4.
    words = [sum(1 << j for j in pair) for pair in combinations(range(4), 2)]
    six_p = [[3*(x & y).bit_count()-2 for y in words] for x in words]
    assert all(sum(six_p[i][k]*six_p[k][j] for k in range(6)) == 6*six_p[i][j]
               for i in range(6) for j in range(6))
    total = 0
    for r, s in product(range(16), repeat=2):
        # Distinct frequency names may have the same realized value on a particular Q.
        masks = [0, r, s]
        for f in range(3):
            for g in range(3):
                if f == g:
                    continue
                h = masks[f] ^ masks[g]
                signs = [(-1)**((h & z).bit_count() % 2) for z in words]
                total += sum(six_p[i][j]**2 * signs[i] * signs[j]
                             for i in range(6) for j in range(6))
    assert total == 36 * 256 * 16
    print("Weighted Gram: 256 binary matrices, slice size 6, degree-one rank 4, 3 frequencies, exact mean-square error 16")


if __name__ == "__main__":
    for prime in (2, 3, 5):
        audit_sampler(prime)
    audit_gram()
