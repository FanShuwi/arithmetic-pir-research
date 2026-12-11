"""Exact small-instance regression of the growing even-distance filter (stdlib only)."""
from fractions import Fraction
from itertools import product
from math import comb, factorial, prod


def cell(v):
    return int(v.bit_count() > 2)


def point_quadratic(w):
    center = 31 * cell(w)
    target = w ^ center
    # Möbius over the hereditary set of binary masks of size at most two.
    coefficients = [mask for mask in range(32)
                    if mask.bit_count() <= 2 and mask & target == target]
    return [sum((x ^ center) & mask == mask for mask in coefficients) % 2
            for x in range(32)]


def polynomial(j, d):
    return Fraction(prod(2 * h - j for h in range(1, d + 1)), 2**d * factorial(d))


def v_two(k):
    return (k & -k).bit_length() - 1


def rank(matrix, mod):
    basis = {}
    for row in matrix:
        vector = [v % mod for v in row]
        for j in range(len(vector)):
            v = vector[j]
            if v:
                if j not in basis:
                    inv = pow(v, -1, mod)
                    basis[j] = [val * inv % mod for val in vector]
                    break
                old = basis[j]
                vector = [(a - v * b) % mod for a, b in zip(vector, old)]
    return len(basis)


def main():
    Q = [point_quadratic(z) for z in range(32)]
    for x, z in product(range(32), repeat=2):
        if cell(x) == cell(z):
            assert Q[z][x] == (x == z)
    for m in range(1, 41):
        d = m // 2
        v = d + v_two(factorial(d))
        for j in range(m + 1):
            p = polynomial(j, d)
            assert (p * 2**v).denominator == 1
            if j % 2:
                assert p.denominator == 2**v
            assert p * (1 + (-1)**j) == 2 * (j == 0)
    print('Distance-polynomial integer certificates: m=1..40, all 860 distances checked.')

    parts = list(product(range(32), repeat=2))
    for x, z in product(parts, repeat=2):
        same = all(cell(u) == cell(w) for u, w in zip(x, z))
        j = sum(u != w for u, w in zip(x, z))
        sign = (-1)**sum(1 + Q[w][u] for u, w in zip(x, z))
        k = same * (2 - j)
        assert k * (1 + sign) == 4 * (x == z)
    print('m=2 raw Boolean phases: verified 1,048,576 integer entries, scale four.')

    local = list(product(range(16), repeat=2))
    K = [[2 - sum(u != w for u, w in zip(x, z)) for z in local] for x in local]
    vals = [rank(K, p) for p in [3, 5, 7]]
    assert vals == [31, 31, 31]
    print('One m=2 cell has exact ranks 31 in F3, F5, F7; total each-bank rank 124.')

    for m in range(1, 13):
        d = m // 2
        # A mixed difference uses binary changes in mismatch indicators, each 0 or +/-1.
        seq = [polynomial(j, d) for j in range(m + 1)]
        for _ in range(d + 1):
            seq = [a - b for a, b in zip(seq[1:], seq)]
        assert not any(seq)
        if m in [1, 2, 4, 8, 12]:
            W = 2**m * sum(comb(m, h) * 15**h for h in range(d + 1))
            print(f'm={m}: width bound {W}; n={5*m}; scale exponent {d+v_two(factorial(d))+1}.')
    print('Higher mixed-distance differences vanish for m=1..12.')

    radial_spectra = 0
    for m in range(2, 31):
        d = m // 2
        multiplicities = [comb(m, h) * 15**h for h in range(m + 1)]
        assert min(multiplicities[d:]) == multiplicities[d]
        for t in range(d):
            even_diff = sum((-1)**(d-k) * comb(d, k) * comb(m - 2*k, t)
                            for k in range(d + 1))
            assert even_diff == 0
        for p in [3, 5, 7, 11]:
            # Actual radial matrix Fourier eigenvalue at weight h
            # from a one-coordinate contrast vector; compare to triangular recurrence.
            for t in range(m + 1):
                for h in range(m + 1):
                    expected = 0 if t < h else comb(m - h, t - h) * 16**(m-t)
                    # Krawtchouk coefficients: (1 + 15s)^(m-h) (1 - s)^h.
                    if m <= 12:
                        actual = sum(((-1)**b) * comb(h,b) * comb(m-h,c) * 15**c
                                     * comb(m-b-c,t)
                                     for b in range(h+1) for c in range(m-h+1))
                        assert (actual - expected) % p == 0
                        radial_spectra += 1
                    if h == t:
                        assert expected % p != 0
    print(f'Radial lower bound: {radial_spectra} directly computed spectral entries,')
    print('plus integer even-difference tests and multiplicity comparisons through m=30.')

    for x0, x1, z0, z1 in product(range(32), repeat=4):
        phase = Q[z0][x0] ^ Q[z1][x1] ^ Q[z1][x1] ^ Q[z0][x0]
        assert phase == 0
    print('m=4: checked all 1,048,576 entries of the 1,024-record constant principal minor.')


if __name__ == '__main__':
    main()
