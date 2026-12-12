"""Check selected-cell projections, complete marginal TV and Bayes error."""
from collections import Counter
from fractions import Fraction
from itertools import product


def run(n, omitted, bias):
    size = 1 << n
    sets = [s for s in range(size) if s.bit_count() <= 2]
    family = [s for s in sets if s.bit_count() == 2]
    # Work over F2. Boolean monomials as basis of the full 2-position tables.
    def encoding(i):
        return sum((int(s & i == s) << j) for j, s in enumerate(sets))
    forms = {(a, c): sum((int(c & s == c and s & a == s) << j)
                         for j, s in enumerate(sets))
             for a in family for c in range(size) if c & a == c}
    def read(addr, form):
        return (addr & form).bit_count() % 2
    for i in range(size):
        for (a, c), form in forms.items():
            assert read(encoding(i), form) == int(i & a == c)
    w = len(sets) - omitted
    slots = 1 << omitted
    count = 1 << w
    # Bias mass 1/size on the first pair coordinate, or exactly uniform.
    weights = [size + (1 if (q >> 3) % 2 == 0 else -1)*bias for q in range(count)]
    total = sum(weights)
    endpoints = []
    for i in range(size):
        shift = encoding(i)
        right = Counter()
        for q, weight in enumerate(weights):
            other = q ^ (shift % count)
            # For all honest masks the omitted-coordinate extension recovers
            # exactly the desired translated address. The table map is linear.
            right[other] += weight
            for slot in range(slots):
                left_full = q + count * slot
                right_full = other + count * (slot ^ (shift // count))
                assert left_full ^ right_full == shift
        endpoints.append(right)
    delta = Fraction(max(sum(abs(a[j] - b[j]) for j in range(count))
                         for a, b in product(endpoints, repeat=2)), 2*total)
    assert delta == Fraction(bias, size)
    ref = [size * weights[q] + sum(d[q] for d in endpoints) for q in range(count)]
    errors = []
    for b in range(size):
        projection = [forms[a, a & ~b] for a in family]
        def project(full):
            return sum(read(full, form) << j for j, form in enumerate(projection))
        for j, a in enumerate(family):
            assert project(encoding(b ^ a)) == 1 << j
        hist = Counter()
        for q in range(count):
            for slot in range(slots):
                hist[project(q + count * slot)] += ref[q]
        for j in range(len(family)):
            wrong = sum(min(hist[v], hist[v ^ (1 << j)])
                        for v in range(1 << len(family)) if not (v >> j) & 1)
            err = Fraction(wrong, sum(hist.values()))
            assert err >= (1 - delta) / (2*slots)
            errors.append(err)
    print(f"n={n}, family={len(family)}, query bits={w}, slots={slots}, "
          f"TV=(0,{delta}), translated mass=1, min prediction error={min(errors)}")


if __name__ == "__main__":
    for omitted, bias in product((0, 1), repeat=2):
        run(4, omitted, bias)
