"""Exact arithmetic checks for the signed two-bank denominator argument."""

from math import comb


def truncated_sign(count, depth):
    return sum((-2) ** j * comb(count, j) for j in range(min(count, depth) + 1))


def integer_multilinear(values, n):
    """The Boolean lattice Moebius transform, over Z."""
    coeff = list(values)
    for i in range(n):
        bit = 1 << i
        for mask in range(1 << n):
            if mask & bit:
                coeff[mask] -= coeff[mask ^ bit]
    return coeff


def check_all_phases(n=3):
    monomials = [m for m in range(1 << n) if m.bit_count() <= 2]
    phase_count = 1 << len(monomials)
    max_degrees = [0] * 4
    for q in range(phase_count):
        terms = [m for j, m in enumerate(monomials) if q >> j & 1]
        counts = [sum((m & x) == m for m in terms) for x in range(1 << n)]
        for v in range(4):
            column = [truncated_sign(c, v) for c in counts]
            assert all((t - (-1)**c) % (1 << (v + 1)) == 0
                       for t, c in zip(column, counts))
            coeff = integer_multilinear(column, n)
            degree = max((m.bit_count() for m, value in enumerate(coeff) if value), default=0)
            max_degrees[v] = max(max_degrees[v], degree)
            assert degree <= 2 * v
    print(f"n={n}, {phase_count} independent degree-two phases; maximum truncation degrees {max_degrees}")


def check_two_balls(n=5):
    labels = range(1 << n)
    full = (1 << n) - 1
    supports = [m for m in labels if m.bit_count() <= 2]
    centers = [0 if x.bit_count() <= 2 else full for x in labels]
    assert all(centers.count(c) == 16 for c in (0, full))
    terms_by_label = [[m for m in supports if (m & (z ^ centers[z])) == (z ^ centers[z])]
                      for z in labels]
    # Row scaling preserves both bank ranks, which equal 2. This tests different
    # local diagonal valuations without making the comparison phases row-dependent.
    for exponents in ([0] * len(labels), [x % 3 for x in labels]):
        for v in range(4):
            low = [x for x in labels if 1 + exponents[x] <= v]
            for x in labels:
                for z in labels:
                    A = 1 << exponents[x] if centers[x] == centers[z] else 0
                    y = x ^ centers[z]
                    t = sum((m & y) == m for m in terms_by_label[z])
                    scale = 1 << (1 + exponents[x])
                    exact = A * (1 - (-1)**t)
                    assert exact == scale * (x == z)
                    approx = A * (1 - truncated_sign(t, v))
                    assert (approx - exact) % (1 << (v+1)) == 0
                    if x in low and z in low:
                        assert approx % scale == 0 and (approx // scale) % 2 == (x == z)
            dim = sum(comb(n, j) for j in range(min(n, 2*v) + 1))
            assert len(low) <= 2 + 2*dim
    print("n=5, two width-two integer banks; 1024 entries, mixed valuations 1,2,3 checked")


if __name__ == "__main__":
    check_all_phases()
    check_two_balls()
