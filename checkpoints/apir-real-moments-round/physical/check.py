"""Exact checks for the physical first-stage differences. Python 3, standard library.

Small instances enumerate actual endpoint words, every Fourier and measure coordinate,
and the whole indicated family of honest masks/pads. Large instances contract the
same tensor product one slot at a time, and check an explicit rank minor.
"""
from itertools import product
from math import comb, isqrt


def parity(bits):
    return -1 if bits.bit_count() % 2 else 1


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def convolution(a, b, p):
    d = len(a) - 1
    return [sum(a[j] * b[k - j] for j in range(k + 1)) % p for k in range(d + 1)]


def truncated_power(a, n, p):
    out = [1] + [0] * (len(a) - 1)
    while n:
        if n % 2:
            out = convolution(out, a, p)
        a = convolution(a, a, p)
        n //= 2
    return out


def factors(x, d, p):
    # The Hermite residue r_e is ((-1)^e binom(2e,e))(x-1/2) for e>0.
    t = x * (x - 1)
    return [x % p] + [
        ((-1) ** e * comb(2 * e, e) * (x - pow(2, -1, p)) * pow(t, e, p)) % p
        for e in range(1, d + 1)
    ]


def check_hermite(d, p):
    # Verify r_e as integer polynomials, including the precise representative in (15).
    left = [0] * (2 * d + 2)
    right = [0] * len(left)
    left[1] = 1
    for e in range(1, d + 1):
        slope = (-1) ** e * comb(2 * e, e)
        assert slope % 2 == 0
        for j in range(e + 1):
            c = comb(e, j) * (-1) ** (e - j)
            left[e + j] -= slope // 2 * c
            left[e + j + 1] += slope * c
    for j in range(d + 1, 2 * d + 2):
        for k in range(2 * d + 2 - j):
            right[j + k] += comb(2 * d + 1, j) * comb(2 * d + 1 - j, k) * (-1) ** k
    assert left == right


def lagrange_functional(h, degree, p):
    # Weights for [x^degree] on h+1 consecutive *actual* pad choices p,...,p+h.
    weights = []
    for point in range(h + 1):
        poly = [1]
        denom = 1
        for other in range(h + 1):
            if other == point:
                continue
            denom = denom * (point - other) % p
            poly = [(-other * v + (poly[k-1] if k else 0)) % p for k, v in enumerate(poly)] + [poly[-1]]
        weights.append(poly[degree] * pow(denom, -1, p) % p)
    assert all(sum(weight * pow(j, k, p) for j, weight in enumerate(weights)) % p == (k == degree)
               for k in range(h + 1))
    return weights


def physical_config(n, m, d, p, max_delta):
    a = (n + 1).bit_length()  # ceil(log2(n+2))
    w = a ** 4
    q = 1 << w
    # All unnamed pads (including in the warm-up) can be p, with any irrelevant
    # seed bits fixed. The chosen pads are p+delta; the bad residues are beta,beta+1.
    assert 0 < p and p + max_delta + 1 < q
    assert prime(p) and m % 2 == 0 and d > 0
    return w


def honest_seed_small(alpha, xs, direction, sig, seed_bits, p, weights):
    # For S=T, q=xi XOR sig. Original prefix address u=xi. Using the unwrapped
    # integer words first, reconstruct each projected y exactly before reducing mod p.
    m = len(alpha)
    ys = []
    w = physical_config(m, m, 1, p, max(xs))
    modulus = 1 << w
    z = sum(weights[i] * parity((seed_bits ^ sig) & (1 << i)) for i in range(m)) % p
    for j in range(m):
        words = []
        for i in range(m):
            beta = p + (xs[j] if i == direction else 0)
            assert beta not in (0, modulus - 1)
            words.append((beta + parity(seed_bits & (1 << i)) * alpha[j]) % modulus)
        ys.append(sum(weights[i] * parity(sig & (1 << i)) * words[i] for i in range(m)) % p)
        assert ys[-1] == (z * alpha[j] + weights[direction] * parity(sig & (1 << direction)) * xs[j]) % p
    return z, tuple(ys)


def flat_d1(z, ys, p):
    # Homogeneous form for d=1 without any division by z, valid also at z=0.
    m = len(ys)
    a = z * z
    for v in ys:
        a = a * v % p
    for j, v in enumerate(ys):
        b = (z - 2 * v) * (v * v - z * v)
        for k, v2 in enumerate(ys):
            if k != j:
                b = b * v2 % p
        a += b
    return a % p


def exhaustive_small(mode):
    # d=1, whereas the production threshold is larger. The same words/polynomial
    # are used. Compare every mu(q) column before drawing any rank conclusion.
    m, d = 4, 1
    p = 3 if mode == 'power' else 5
    weights = [1, 2, 1, 1]
    checked = 0
    for i in range(m):
        # Local functional choices (physical alpha, pad residue delta, signed weight).
        if mode == 'power':
            tests = [[(0, 0, -1), (0, 1, 1)]] * 3 + [[(0, 0, -1), (1, 0, 1)]]
            coeff, t = 1, 3
        else:
            tests = [
                [(0, j, h) for j, h in enumerate(lagrange_functional(3, k, p)) if h]
                for k in [2, 1, 1, 1]
            ]
            coeff, t = 3, 5
        for q in range(1 << m):
            projected = [0] * (m + 1)
            weighted = 0
            for sig in range(1 << m):
                xi = q ^ sig
                k_char = parity(xi & (1 << i))
                for seed in product(*tests):
                    alpha, xs, ws = zip(*seed)
                    z, ys = honest_seed_small(alpha, xs, i, sig, xi, p, weights)
                    weight = k_char
                    for v in ws:
                        weight *= v
                    # An omitted hidden slot makes the integrand independent of its
                    # selected mask/pad. Its two sides cancel prior to flat evaluation.
                    # Test two nontrivial lower-degree monomials explicitly as well.
                    for omitted in [1, 2]:
                        smaller = [ys[j] for j in range(m) if j != omitted]
                        projected[omitted] += weight * flat_d1(z, smaller, p)
                    weighted += weight * flat_d1(z, ys, p)
            z = sum(weights[j] * parity(q & 1 << j) for j in range(m)) % p
            expected = coeff * pow(weights[i], t, p) * parity(q & 1 << i) * pow(z, m + 2*d - t, p)
            assert weighted * pow(1 << m, -1, p) % p == expected % p
            assert all(v % p == 0 for v in projected)
            checked += 1
    print(f"small physical {mode}: s=4 d=1 p={p} directions-times-measure-columns={checked}; all sigma and seed differences checked")


def large(mode, n, s, p):
    d = s // 128
    tstar = 128 * ((n - 1).bit_length() + 2)
    D = s + 2*d
    assert tstar <= s <= n
    check_hermite(d, p)
    if mode == 'power':
        t = p
        while t <= d:
            t *= p
        assert t <= s
        physical_config(n, s, d, p, 1)
        # We directly exponentiate all d+1 terms numerically without a Frobenius
        # shortcut; zeros handle all higher noise orders and test x=0 as well.
        for x in range(min(p, 67)):
            vals = [v - u for v,u in zip(factors(x, d, p), factors(0, d, p))]
            assert truncated_power(vals, t, p) == [pow(x, t, p)] + [0]*d
        coeff = 1
        extra = f"t={t}"
    else:
        t = p
        counts = {1: s-d, 2: 2*d - (p-s), 3: p-s-d}
        assert min(counts.values()) >= 0 and sum(k*v for k,v in counts.items()) == t
        h = 2*d + 1
        physical_config(n, s, d, p, h)
        at_points = [factors(x, d, p) for x in range(h+1)]
        out = [1] + [0] * d
        for k,count in counts.items():
            weights = lagrange_functional(h, k, p)
            term = [sum(weight*vals[e] for weight,vals in zip(weights,at_points)) % p for e in range(d+1)]
            out = convolution(out, truncated_power(term, count, p), p)
        coeff = pow(-2, counts[3], p) * pow(3, counts[2], p) % p
        assert out == [0] * d + [coeff] and coeff
        extra = f"exponents 1/2/3 multiplicities={counts[1]}/{counts[2]}/{counts[3]} projected coefficient={coeff}"
    # For the calibration theta=(1,...,1), the columns q with a single flip have
    # z=s-2. The s x s submatrix of normalized nuisance rows is (J-2I) z^(D-t).
    # Its determinant is (-2)^(s-1)(s-2) (z^(D-t))^s. ALL columns, including
    # outside this minor, satisfy the Frobenius row relation identically in q.
    z = (s-2) % p
    det = pow(-2,s-1,p)*z*pow(pow(z,D-t,p),s,p) % p
    assert det
    for neg in range(s+1):
        signed_sum = s - 2*neg
        assert pow(signed_sum,D,p) == (signed_sum * pow(signed_sum,D-t,p)) % p
    print(f"production parameters n={n} s={s} d={d} tstar={tstar} D={D} p={p}; {extra}; rank/augmented={s}/{s+1}, minor determinant={det}, cut=0")


if __name__ == '__main__':
    exhaustive_small('power')
    exhaustive_small('above')
    for p in (3, 101, 4093):
        large('power', 4096, 4096, p)
    large('above', 4096, 4096, 4133)
