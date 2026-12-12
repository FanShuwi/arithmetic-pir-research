"""Exact certificates for the number of digit places and for the flag splitter."""

from collections import Counter
from itertools import product
from math import comb, prod


def digit_sum(value, p):
    total = 0
    while value:
        value, digit = divmod(value, p)
        total += digit
    return total


def words_case(p, h, blank_cap, positions, q):
    # Build the annihilator as an explicit combination of permitted marginals.
    colors = len(positions)
    dimension = colors * (q - 1) + blank_cap + 1
    assert digit_sum(q, p) == 1 and dimension < h * q
    linear_combination = Counter()
    for assignment in product(range(-1, colors), repeat=dimension):
        counts = Counter(assignment)
        if any(counts[color] % q for color in range(colors)):
            continue
        order = (dimension - counts[-1]) // q
        if not 1 <= order < h:
            continue
        exponent = sum(counts[color] * p**pos for color, pos in enumerate(positions))
        assert 1 <= digit_sum(exponent, p) < h
        linear_combination[assignment] = (-1)**(order - 1)
    checked = 0
    for word in product(range(-1, colors), repeat=dimension):
        if word.count(-1) > blank_cap:
            continue
        counts = Counter(word)
        coarse = sum(counts[color] // q for color in range(colors))
        assert 1 <= coarse < h
        value = sum(linear_combination[pattern] for pattern in product(
            *((-1,) if color == -1 else (-1, color) for color in word)
        ))
        assert value % p == 1
        checked += 1
    print(f"p={p}, h={h}, blanks<={blank_cap}, positions={positions}, q={q}: "
          f"{len(linear_combination)} zero marginals sum with signs to 1 on all {checked} words")


def larger_count_case(p, h, blank_cap, colors, q):
    dimension = colors * (q - 1) + blank_cap + 1
    assert dimension < h * q and digit_sum(q, p) == 1
    # These univariate checks imply each product identity by multiplication.
    for count in range(dimension + 1):
        for order in range(h):
            assert (comb(count, q * order) - comb(count // q, order)) % p == 0
    for coarse in range(1, dimension // q + 1):
        value = sum((-1)**(k-1) * comb(coarse, k) for k in range(1, h))
        assert value == 1
    print(f"p={p}, h={h}, blanks<={blank_cap}, places={colors}, q={q}: "
          f"all Lucas factors through D0={dimension}, coarse count range 1..{dimension // q}")


def splitter_value(p, q, direction, slots):
    x, y = direction
    coefficients = [1] + [0] * q
    for a, b in slots:
        coefficients = [a * coefficients[0] % p] + [
            (a * coefficients[j] + b * coefficients[j-1]) % p for j in range(1, q+1)
        ]
    return (x * coefficients[0] + y * coefficients[q]) % p


def splitter_case(p, q):
    assert digit_sum(q, p) == 1
    width = 2 * q - 1
    tested = 0
    # The witness is permutation invariant. Homogeneous scaling covers the
    # projective lines. A basis for each free slot gives all multilinear tests.
    for x, y in [(1, z) for z in range(p)] + [(0, 1)]:
        annihilator = (y, -x)
        for free_slots in product(((1, 0), (0, 1)), repeat=q-1):
            slots = [annihilator] * q + list(free_slots)
            assert splitter_value(p, q, (x, y), slots) == 0
            tested += 1
    assert splitter_value(p, q, (1, 0), [(1, 0)] * width) == 1
    print(f"p={p}, q={q}, split width {width}: {tested} contraction tests vanish "
          f"at <{q} detectors, desired value 1")


def digits(value, p, m):
    return tuple((value // p**j) % p for j in range(m))


def verify(p, m, h, q, variables):
    core = m * (q-1) + 1
    assert variables >= core and h > m
    entry_cap = variables + (h-m)*q + m - 2
    radix = p**m
    digit_vectors = [digits(i, p, m) for i in range(radix)]
    # coefficient of the mixed Boolean difference on a given monomial support
    differences = {}
    for support in product(range(2), repeat=variables):
        differences[support] = sum(
            (-1)**(variables-sum(center)) * prod(value**present
                for value, present in zip(center, support))
            for center in product(range(2), repeat=variables)
        )
        assert differences[support] == int(all(support))

    constraints = []
    for beta in product(range(radix), repeat=core):
        place_counts = [sum(digit_vectors[b][j] for b in beta) for j in range(m)]
        if any(count % q for count in place_counts):
            continue
        order = sum(place_counts) // q
        if 1 <= order < h:
            assert 0 < sum(digits(sum(beta), p, m + variables)) < h
            constraints.append((beta, (-1)**(order-1)))

    # Expand each Hasse coefficient directly in ordinary exponents.
    # beta has zero entries past the first 'core' coordinates.
    values = {}
    for beta, weight in constraints:
        choices = [
            [(a, comb(a, b) % p) for a in range(1, radix) if comb(a, b) % p]
            for b in beta
        ]
        for sequence in product(*choices):
            gamma = tuple(a for a, _ in sequence)
            values[gamma] = values.get(gamma, 0) + weight * prod(c for _, c in sequence)

    tested = full = 0
    for gamma in product(range(radix), repeat=variables):
        support = tuple(int(g != 0) for g in gamma)
        if all(support) and sum(sum(digit_vectors[g]) for g in gamma) > entry_cap:
            continue
        # At b, b^beta times the beta Hasse coefficient on X^gamma
        # contributes b^gamma times its ordinary binomial factors.
        rhs = differences[support] * values.get(gamma[:core], 0)
        assert (differences[support] - rhs) % p == 0
        tested += 1
        full += int(all(support))
    print(f"p={p}, m={m}, q={q}, h={h}, D={variables}, W<={entry_cap}: "
          f"{len(constraints)} forbidden shifts, {2**variables} centers, "
          f"{tested} monomials ({full} full support)")


if __name__ == "__main__":
    verify(2, 2, 3, 2, 3)
    verify(2, 2, 3, 2, 4)
    verify(3, 2, 3, 3, 5)
    verify(2, 2, 3, 4, 7)
    words_case(2, 3, 2, (0, 3), 2)
    words_case(2, 4, 3, (0, 1, 2), 2)
    words_case(3, 3, 2, (0, 2), 3)
    words_case(3, 4, 3, (1, 2), 3)
    larger_count_case(7, 18, 38, 8, 7)
    larger_count_case(19, 40, 100, 11, 19)
    larger_count_case(101, 48, 48, 6, 101)
    for prime, power in ((2, 4), (3, 3), (3, 9), (5, 5), (7, 7)):
        splitter_case(prime, power)
