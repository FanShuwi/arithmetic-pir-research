"""Exact probability, whole-query and generic-branch checks for the cutoff wrapper."""
from collections import Counter
from fractions import Fraction
from itertools import product


def packet_filter(p, f, degree_cap):
    """Elements in the union of the relevant subfields, counted by exact degree."""
    exact_degrees = {}
    for d in range(1, f + 1):
        if f % d == 0:
            exact_degrees[d] = p**d - sum(n for k, n in exact_degrees.items() if d % k == 0)
    return sum(n for d, n in exact_degrees.items() if d <= degree_cap)


def mul(a, b, modulus):
    total = 0
    while b:
        if b & 1:
            total ^= a
        b >>= 1
        a <<= 1
        if a.bit_length() == modulus.bit_length():
            a ^= modulus
    return total


def simulate_binary(f, modulus, cap, m):
    q = 2**f
    def in_set(x):
        y = x
        for _ in range(cap):
            y = mul(y, y, modulus)
            if y == x:
                return True
        return False
    flags = Counter(all(in_set(v) for v in samples) for samples in product(range(q), repeat=m))
    small = tuple(v if in_set(v) else 0 for v in range(q))
    count = packet_filter(2, f, cap)
    assert count == sum(map(in_set, range(q))) and flags[True] == count**m
    # Two-record bit-mask PIR uses four local names, independently of the native flag coins.
    targets = 2
    masks = tuple(product(range(2), repeat=targets))
    marginals = []
    worst = Fraction()
    for target in range(targets):
        left, right = Counter(), Counter()
        for mask in masks:
            other = tuple(b ^ (j == target) for j, b in enumerate(mask))
            for flag, multiplicity in flags.items():
                left[mask, flag] += multiplicity
                right[other, flag] += multiplicity
        marginals.append((left, right))
        for db in product(range(q), repeat=targets):
            wrong = 0
            for mask in masks:
                partner = tuple(b ^ (j == target) for j, b in enumerate(mask))
                for flag, multiplicity in flags.items():
                    x, y = (tuple(small[v] for v in db) if flag else db)
                    l = (x if mask[0] else 0) ^ (y if mask[1] else 0)
                    r = (x if partner[0] else 0) ^ (y if partner[1] else 0)
                    wrong += (l ^ r != db[target]) * multiplicity
            worst = max(worst, Fraction(wrong, len(masks)*q**m))
    assert marginals[0] == marginals[1]
    pred = Fraction(count, q)**m if count < q else Fraction()
    assert worst == pred
    print(f"F_2^{f}, cap={cap}, m={m}, flagged={count}/{q} per sample, exact worst failure={worst}, queries TV=0")


def main():
    for f, mod in ((1, 0b11), (2, 0b111), (3, 0b1011), (4, 0b10011)):
        simulate_binary(f, mod, cap=2, m=3)
    cases = 0
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        for f in range(1, 65):
            for cap in range(1, 17):
                count = packet_filter(p, f, cap)
                assert (count == p**f if f <= cap else 2*count <= p**f)
                cases += 1
    print(f"Exact degree enumeration verified the density bound for {cases} parameter triples.")


if __name__ == "__main__":
    main()
