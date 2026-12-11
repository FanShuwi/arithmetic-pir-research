"""Exact tests of two-end marginal coupling and large-field extraction."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product


def tv(first, second):
    return sum(abs(first.get(x, 0) - second.get(x, 0))
               for x in first.keys() | second.keys()) / 2


def marginal(law, side):
    result = Counter()
    for edge, mass in law.items():
        result[edge[side]] += mass
    return result


def maximal_kernel(source, dest):
    """Conditional law of the new endpoint, given the old one."""
    joint = defaultdict(Counter)
    shared = {x: min(source[x], dest[x]) for x in source.keys() | dest.keys()}
    gap = 1 - sum(shared.values())
    for x in source:
        joint[x][x] += shared[x] / source[x]
        if gap and source[x] > shared[x]:
            for y in dest:
                if dest[y] > shared[y]:
                    joint[x][y] += ((source[x] - shared[x])
                                    * (dest[y] - shared[y]) / (gap * source[x]))
        assert sum(joint[x].values()) == 1
    return joint


def coupling():
    n = 3
    laws = []
    for i in range(n):
        law = Counter()
        for r, flag in product(range(1 << n), range(8)):
            # The tag leaks i on one eighth of seeds. A different eighth
            # deliberately leaves the mask unflipped (uncertified).
            tag = i + 1 if flag == 0 else 0
            good = flag != 7
            partner = r ^ (1 << i) if good else r
            law[((r, tag), (partner, tag), good)] += F(1, 8 << n)
        laws.append(law)
    marginals = [[marginal(law, s) for s in range(2)] for law in laws]
    common = [Counter() for _ in range(2)]
    for local in marginals:
        for side in range(2):
            for name, mass in local[side].items():
                common[side][name] += mass / n
    noncert = F(1, 8)
    worst = max(tv(marginals[i][s], marginals[j][s])
                for i, j, s in product(range(n), range(n), range(2)))
    assert worst == F(1, 8)
    rescued = []
    for i, raw in enumerate(laws):
        kernels = [maximal_kernel(marginals[i][s], common[s]) for s in range(2)]
        transformed = Counter()
        retained = F(0)
        for (u, v, good), mass in raw.items():
            for x, mx in kernels[0][u].items():
                for y, my in kernels[1][v].items():
                    w = mass * mx * my
                    transformed[(x, y)] += w
                    if good and x == u and y == v:
                        assert x[0] ^ y[0] == 1 << i
                        retained += w
        assert all(marginal(transformed, s) == common[s] for s in range(2))
        deficit = sum(tv(marginals[i][s], common[s]) for s in range(2))
        assert retained >= 1 - noncert - deficit
        rescued.append(retained)
    print(f"two-sided coupling: pairwise TV={worst}, "
          f"original bad mass={noncert}, retained={rescued[0]} for each target; "
          "both resulting marginals identical")


def large_field():
    # The native characteristic is 2. Only xor and membership in {0,1}
    # are used. Thus polynomial-basis labels work for every tested field.
    m, n = 3, 2
    for q in (2, 4, 8, 16):
        bad_mass = F(2, q) ** m
        largest_error = F(0)
        for db in product(range(q), repeat=n):
            for i in range(n):
                failed_red = 0
                for mask in range(1 << n):
                    partner = mask ^ (1 << i)

                    def dot(r):
                        out = 0
                        for j, x in enumerate(db):
                            if r >> j & 1:
                                out ^= x
                        return out

                    x, y = dot(mask), dot(partner)
                    assert x ^ y == db[i]
                    red_x, red_y = x if x < 2 else 0, y if y < 2 else 0
                    failed_red += ((red_x ^ red_y) != db[i])
                largest_error = max(largest_error, bad_mass * failed_red / (1 << n))
        assert largest_error == (0 if q == 2 else bad_mass)
        # Green and red row systems: green mask differences always equal
        # the requested unit. Red rows all vanish as rational functions.
        print(f"q={q}, native-coin trials={m}, all Boolean names: "
              f"generic bad-names mass={bad_mass}, worst pointwise error={largest_error}")


if __name__ == "__main__":
    coupling()
    large_field()
