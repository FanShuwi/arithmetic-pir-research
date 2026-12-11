"""Exhaust the degree-three target predicate for root characters on three bits."""
from itertools import product


def anf(values):
    coefficients = values.copy()
    for bit in range(3):
        for mask in range(8):
            if mask >> bit & 1:
                coefficients[mask] ^= coefficients[mask ^ (1 << bit)]
    return coefficients


degrees = [0, 0, 0, 0]
for t in product(range(4), repeat=3):
    for quadratic in range(8):
        vals = []
        pair = [(0, 1), (0, 2), (1, 2)]
        for x in range(8):
            bits = [x >> k & 1 for k in range(3)]
            high = sum(bits[i] * bits[j] for k, (i, j) in enumerate(pair)
                       if quadratic >> k & 1)
            direct = (sum(c * b for c, b in zip(t, bits)) + 2 * high) % 4
            low_terms = [b * (c & 1) for b, c in zip(bits, t)]
            high += sum(b * (c >> 1) for b, c in zip(bits, t))
            high += sum(low_terms[i] * low_terms[j] for i, j in pair)
            assert direct == (sum(low_terms) % 2) + 2 * (high % 2)
            vals.append(direct)
        assert max([i.bit_count() for i, c in enumerate(anf([v & 1 for v in vals]))
                    if c] or [0]) <= 1
        assert max([i.bit_count() for i, c in enumerate(anf([v >> 1 for v in vals]))
                    if c] or [0]) <= 2
        for z in range(8):
            coeff = anf([int(v == vals[z]) for v in vals])
            degrees[max(i.bit_count() for i in range(8) if coeff[i])] += 1
assert sum(degrees) == 4096 and degrees[3] > 0
print('Quaternary characters on three bits: all 512 exponent templates, 4096 targets.')
print('Exact degree counts for full character-equality predicate:', degrees)

# The original two-dimensional root representation on the identity-right slice.
degrees = [0, 0, 0, 0]
for s, t in product(range(8), repeat=2):
    def matrix(x):
        swap = (x & t).bit_count() % 2
        negate = (x & s).bit_count() % 2
        return (0, (-1)**negate, 1, 0) if swap else (1, 0, 0, (-1)**negate)
    for z in range(8):
        vals = [int(matrix(x) == matrix(z)) for x in range(8)]
        coeff = anf(vals)
        degrees[max(i.bit_count() for i in range(8) if coeff[i])] += 1
assert degrees[3] == 0
print('Actual two-dimensional matrices: 512 targets; degree counts:', degrees)
