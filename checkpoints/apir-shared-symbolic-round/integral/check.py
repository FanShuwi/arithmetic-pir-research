"""Exact checks for the common-weight and integral-wrapper arguments."""
from collections import Counter
from fractions import Fraction
from itertools import product

N = 6
NAMES = range(1 << (N - 1).bit_length())
TAGS = Counter(frozenset(j for j in triple if 1 <= j < N)
               for triple in product(NAMES, repeat=3))
MASKS = range(1 << N)


def odd(x):
    return x.bit_count() % 2


def contraction_at_zero(s):
    # Actual right mask zero. Contract its zero-tag row e_N.
    return sum(1 << (j - 1) for j in s)


def main():
    # For each block of two, send a row dot(w,D_block). Only the target
    # block's mask changes; the client multiplies that difference by its sign.
    weights = Counter()
    for mask in MASKS:
        for start in range(0, N, 2):
            row = mask & (3 << start)
            if row:
                weights[row] += Fraction(2, len(MASKS))
    masses = {(h, sum((w for row, w in weights.items() if odd(h & row)),
                       Fraction())) for h in range(1, 1 << N)}
    assert min(w for h, w in masses) == 1
    assert sum(weights.values()) == Fraction(9, 2)
    original = Counter((mask, s) for mask in MASKS for s in TAGS)
    for mask, s in original:
        original[mask, s] = TAGS[s]
    checked = 0
    for i in range(N):
        marg = Counter()
        for mask in MASKS:
            right = mask ^ (1 << i)
            for s in TAGS:
                marg[right, s] += TAGS[s]
                # Evaluate on database units. All operations in X are linear.
                for j in range(N):
                    D = [int(j == z) - int(j == N - 1) for z in range(N)]
                    J = sum(D[z - 1] for z in s)
                    other = int(j == N - 1) - J
                    start = 2 * (i // 2)
                    indices = range(start, start + 2)
                    lval = sum(D[z] for z in indices if (mask >> z) & 1)
                    rval = sum(D[z] for z in indices if (right >> z) & 1)
                    sign = 1 - 2 * ((mask >> i) & 1)
                    assert sign * (rval - lval) + J + other == int(i == j)
                    checked += 1
        assert marg == original
    points = {contraction_at_zero(s) for s in TAGS if s <= {1, 2, 3}}
    assert points == set(range(8))
    lines = sum(a ^ b in points for a in range(1, 8)
                for b in range(a + 1, 8)) // 3
    assert lines == 7
    print("integer unit-column identities:", checked)
    print("complete marginal laws agree for", N, "targets;",
          len(original), "distinct (mask,reduced tag) addresses per side")
    print("all full name triples have target-independent exact multiplicity",
          "because right mask is a target-dependent permutation at each triple")
    print("ordered triples:", sum(TAGS.values()), "supported reduced tags:", len(TAGS))
    print("direct sum K3 catalog: rank", N, "elements", len(weights),
          "total expected rank", sum(weights.values()),
          "minimum functional-support weight", min(w for h, w in masses))
    print("real zero-mask contraction gives seven Fano points and", lines, "lines")


if __name__ == "__main__":
    main()
