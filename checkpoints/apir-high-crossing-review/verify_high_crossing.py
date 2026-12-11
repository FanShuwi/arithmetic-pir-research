#!/usr/bin/env python3
"""Private exact examples for high-origin arithmetic PIR. Python 3.10+, stdlib.

The first two matrices are synthetic orbit models illustrating the proved
projections. They are not transcripts computed by an end-to-end PIR compiler.
"""
from itertools import product
from math import prod
from random import Random


def masks(width, max_weight=None):
    return [s for s in range(1 << width)
            if max_weight is None or s.bit_count() <= max_weight]


def included(s, container):
    return (s & container) == s


def walsh(s, x):
    return -1 if (s & x).bit_count() % 2 else 1


def rank(matrix, prime):
    """Exact row rank over the indicated prime field."""
    pivots = {}
    for source in matrix:
        row = [x % prime for x in source]
        for j, value in enumerate(row):
            if not value:
                continue
            if j not in pivots:
                inverse = pow(value, -1, prime)
                pivots[j] = [entry * inverse % prime for entry in row[j:]]
                break
            for col, entry in enumerate(pivots[j], j):
                row[col] = (row[col] - value * entry) % prime
    return len(pivots)


def check_orbit_ranks():
    n, high_cut, terminal_cut, alpha = 5, 2, 2, 0b10101
    high = [s for s in masks(n) if s.bit_count() > high_cut]
    low = masks(n, terminal_cut - 1)
    # Synthetic high-to-low matrix with parent containment.
    residual = [[int(included(t, s)) for s in high] for t in low]
    desired = [[walsh(s, u ^ alpha) for s in high] for u in masks(n)]
    error = [[sum(walsh(t, u) * residual[j][b] for j, t in enumerate(low))
              for b in range(len(high))] for u in masks(n)]
    public = [[d - e for d, e in zip(rd, re)] for rd, re in zip(desired, error)]
    high_transform = [
        [sum(walsh(t, u) * public[u][j] for u in masks(n)) % 3
         for j in range(len(high))] for t in high]
    expected = [[(1 << n) * int(t == s) * walsh(s, alpha) % 3
                 for s in high] for t in high]
    assert high_transform == expected
    # A different synthetic orbit: a fixed public reply, for varied targets.
    fixed = [(11 * s + s.bit_count()) % 3 for s in high]
    fixed_first_tail = [[v - fixed[j] for j, v in enumerate(row)] for row in desired]
    results = [rank(mat, 3) for mat in (residual, public, fixed_first_tail)]
    assert results == [6, 16, 16]
    return results


def factor(ell, address, j):
    return ell - 1 if not ((address >> j) & 1) else -1


def support_word(ell, i, support, n):
    return prod(factor(ell, i, j) for j in range(n) if (support >> j) & 1)


def database_coefficient(ell, z, support, n):
    return walsh(support, z) * (ell - 1) ** (z & ~support & ((1 << n) - 1)).bit_count()


def check_centers():
    n, radius = 4, 2
    checked = 0
    for ell, i, z in product((2, 3), masks(n), masks(n)):
        for center in masks(n):
            by_h = [0] * (radius + 1)
            ones = (i & center).bit_count()
            zeros = center.bit_count() - ones
            raw = 0
            for toggle in masks(n, radius):
                support = center ^ toggle
                coeff = database_coefficient(ell, z, support, n)
                raw += coeff * support_word(ell, i, support, n)
                removed = toggle & center
                h = (removed & ~i).bit_count()
                signs = (-1) ** (removed.bit_count() - h)
                outside = support_word(ell, i, toggle & ~center, n)
                by_h[h] += coeff * signs * outside
            centered = (-1) ** ones * sum(
                (ell - 1) ** (zeros - h) * by_h[h]
                for h in range(min(zeros, radius) + 1))
            assert centered == raw
            checked += 1
        full = sum(database_coefficient(ell, z, s, n) * support_word(ell, i, s, n)
                   for s in masks(n))
        assert full == ell ** n * int(i == z)
    return checked


def check_planted_low_cancellation():
    n, core_width, radius = 5, 3, 2
    core = (1 << core_width) - 1
    checked = 0
    for ell, i, tail in product((2, 3), masks(n), masks(n - core_width)):
        low_total, high_total = 0, 0
        for z_core in masks(core_width):
            z = z_core | (tail << core_width)
            lows = [prod(ell * int(((i ^ z) >> j & 1) == 0) - 1
                         for j in range(n) if (s >> j) & 1)
                    for s in masks(n, radius)]
            low = sum(lows)
            sign = walsh(core, z)
            low_total += sign * low
            high_total += sign * (ell ** n * int(i == z) - low)
        goal = ell ** n * walsh(core, i) * int(i >> core_width == tail)
        assert low_total == 0 and high_total == goal
        assert all((high_total - goal) % p == 0 for p in (2, 3, 5, 7))
        checked += 1
    return checked


def check_slice_grid():
    # Abstract slice evaluation matrix only. Its physical zero-table condition
    # and the seed-independent integer lift are established in the proof.
    left, right = masks(3, 2), masks(4, 2)
    labels = list(product(left, right))
    grid = [[int(included(a, i) and included(b, j)) for a, b in labels]
            for i, j in labels]
    results = [rank(grid, p) for p in (2, 3, 5)]
    assert results == [77, 77, 77]
    return len(left), len(right), results



def check_deleted_address_rank(ell, prime):
    """Finite Laurent-matrix instance: remove the all-zero logical address."""
    k, h_max = 5, 3
    root = next(x for x in range(2, prime) if pow(x, ell, prime) == 1)
    rng = Random(20261211)
    phases = [rng.randrange(1, prime) for _ in range(k)]
    if ell == 2:
        phases = [v * v % prime for v in phases]
    addresses = list(product(range(ell), repeat=k))
    modes = [e for e in addresses if sum(x != 0 for x in e) < 2]
    matrix = []
    for g in addresses:
        if not any(g):
            continue
        phase = prod(pow(v, digit, prime) for v, digit in zip(phases, g)) % prime
        modulations = [pow(root, -sum(x*y for x, y in zip(g, e)) % ell, prime)
                       for e in modes]
        matrix.append([(pow(phase, h, prime) * weight) % prime
                       for h in range(h_max + 1) for weight in modulations])
    obtained = rank(matrix, prime)
    assert obtained == len(modes) * (h_max + 1)
    return obtained


def check_same_parity_witness():
    """Exercise the parity-fixed actual local offsets and the slice's difference."""
    n, modulus, modes = 7, 64, masks(7, 3)
    for alpha, u in product(range(2), repeat=2):
        raw = 4 + alpha
        y = (raw + alpha * (-1) ** u) % modulus
        assert y % 2 == 0
        unshifted = (raw + alpha) % modulus
        assert y == (unshifted - 2 * alpha * u) % modulus
        if u == 0:
            assert (y >> 1) & 1 == alpha
    differences = [[walsh(t, u) - walsh(t, u ^ 1) for t in modes] for u in masks(n)]
    actual = rank(differences, 3)
    assert actual == sum(1 for t in modes if t & 1) == 22
    return actual


if __name__ == "__main__":
    print("Synthetic F3: terminal coefficient / fixed-second public / fixed-first tail ranks:",
          check_orbit_ranks())
    print("Integer support-center comparisons, n=4 R=2 ell=2,3:", check_centers())
    print("Integer signed-core contractions, n=5 |P|=3 R=2:", check_planted_low_cancellation())
    print("Two-block slice grid: local label counts and ranks in F2,F3,F5:",
          check_slice_grid())
    for ell, prime in product((2, 3), (97, 193)):
        print("Deleted-zero-address columns, branch and prime:", ell, prime,
              check_deleted_address_rank(ell, prime))
    print("Same-parity terminal slice model, difference rank:", check_same_parity_witness())
