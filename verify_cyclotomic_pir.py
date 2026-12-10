"""Exact finite checks for the private cyclotomic arithmetic-PIR construction.

Uses only Python's standard library. The n=2 check deliberately lowers full
support in one block so that it tests an active transition at a small size.
Large-n bounds and uniform generation require the proof in the companion note.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import prod


class Cyclotomic:
    """Z[X]/Phi_(ell^k), coefficient tuples in the power basis."""

    def __init__(self, ell, k):
        self.ell = ell
        self.K = ell**k
        self.step = self.K // ell
        self.d = self.K - self.step
        self.zero = (0,) * self.d
        self.one = self.integer(1)

    def integer(self, value):
        return (value,) + (0,) * (self.d - 1)

    @lru_cache(None)
    def root(self, exponent):
        e = exponent % self.K
        result = [0] * self.d
        if e < self.d:
            result[e] = 1
        else:
            for j in range(self.ell - 1):
                result[e - self.d + j * self.step] = -1
        return tuple(result)

    def add(self, x, y):
        return tuple(a + b for a, b in zip(x, y))

    def sub(self, x, y):
        return tuple(a - b for a, b in zip(x, y))

    def scale(self, x, scalar):
        return tuple(a * scalar for a in x)

    def mul(self, x, y):
        terms = [0] * (2 * self.d - 1)
        for j, a in enumerate(x):
            for k, b in enumerate(y):
                terms[j + k] += a * b
        for e in range(len(terms) - 1, self.d - 1, -1):
            for j in range(self.ell - 1):
                terms[e - self.d + j * self.step] -= terms[e]
        return tuple(terms[:self.d])

    def character(self, t, u):
        return self.root(self.step * sum(a * b for a, b in zip(t, u)))

    def fourier(self, values):
        """Unnormalized negative-sign character transform along each axis."""
        out = dict(values)
        dim = len(next(iter(values)))
        for axis in range(dim):
            transformed = {}
            for t in out:
                value = self.zero
                for letter in range(self.ell):
                    point = t[:axis] + (letter,) + t[axis + 1:]
                    weight = self.root(-self.step * t[axis] * letter)
                    value = self.add(value, self.mul(weight, out[point]))
                transformed[t] = value
            out = transformed
        return out


def cube(base, length):
    return product(range(base), repeat=length)


def weight(t):
    return sum(a != 0 for a in t)


def cut_for(words, modulus):
    words = tuple(words)
    assert modulus > 2 * len(words)
    excluded = set(words) | {(b + 1) % modulus for b in words}
    return next(c for c in range(2 * len(words) + 1) if c not in excluded)


def lift(a, c, modulus):
    return a + modulus * (a < c)


def block_index(ring, pattern, point):
    # Both small code matrices have at least one cancellation for every
    # nonzero row-space word. H_2 = I_2 and H_3 = (1, -1).
    a, b = (x * y % ring.ell for x, y in zip(pattern, point))
    return a + 2*b if ring.ell == 2 else (a - b) % 3


def check_block_moments(ring):
    checked = 0
    for t in product(range(1, ring.ell), repeat=2):
        for r in range(1, ring.K):
            table = {}
            for u in cube(ring.ell, 2):
                table[u] = ring.mul(ring.character(t, u),
                                    ring.root(-r * block_index(ring, t, u)))
            spec = ring.fourier(table)
            assert all(v == ring.zero for f, v in spec.items() if weight(f) == 2)
            assert any(v != ring.zero for v in spec.values())
            checked += 1
    return checked


def check_majority(ring):
    patterns = [(1, 1), (1, ring.ell - 1), (ring.ell - 1, 1)]
    full = sum(patterns, ())
    highests = []
    for old_bits in [(1, 1), (0, 1)]:
        table = {}
        for u in cube(ring.ell, 6):
            ys = []
            for j, t in enumerate(patterns):
                point = u[2 * j:2 * j + 2]
                inverse = ring.root(-block_index(ring, t, point))
                d = [ring.add(ring.integer(bit), ring.mul(inverse, ring.integer(j + 2 + h)))
                     for h, bit in enumerate(old_bits)]
                y = ring.mul(d[0], d[1])
                ys.append(ring.mul(y, d[0]) if ring.ell == 2 else y)
            a, b, c = ys
            # J_3(a,b,c) = ab + ac + bc - 2abc.
            ab = ring.mul(a, b)
            majority = ring.sub(ring.add(ab, ring.add(ring.mul(a, c), ring.mul(b, c))),
                                ring.scale(ring.mul(ab, c), 2))
            table[u] = ring.mul(ring.character(full, u),
                                ring.sub(majority, ring.integer(prod(old_bits))))
        spec = ring.fourier(table)
        highest = max(weight(t) for t, value in spec.items() if value != ring.zero)
        assert highest <= 4  # Every surviving term loses at least two of six positions.
        highests.append(highest)
    return highests


def initial_column(ring, t, z, hidden):
    """The numerator ell^n C^0_t for a single database column, at an arbitrary point."""
    val = ring.one
    for tj, zj, x in zip(t, z, hidden):
        c0 = ring.root(-ring.step * tj * zj)
        c1 = ring.root(-ring.step * tj * (1 - zj))
        val = ring.mul(val, ring.add(c0, ring.mul(ring.sub(c1, c0), x)))
    return val


def make_pads(ring, salt, modulus):
    pads = {}
    seq = 0
    for t in product(range(1, ring.ell), repeat=2):
        masks = []
        for _ in range(2):
            vector = []
            for _ in range(ring.d):
                candidates = (0, modulus - 1, 1, 2, modulus - 2,
                              (7 * seq + 19 * salt) % modulus)
                vector.append(candidates[(seq + salt) % len(candidates)])
                seq += 1
            masks.append(tuple(vector))
        pads[t] = masks
    return pads


def mask_prefix(ring, pads, old, u, modulus):
    prefix = {}
    for t, masks in pads.items():
        theta = ring.root(block_index(ring, t, u))
        prefix[t] = [tuple((a + b * bit) % modulus for a, b in zip(mask, theta))
                     for mask, bit in zip(masks, old)]
    return prefix


def public_at_cut(ring, z, u, prefix, cut, modulus):
    acc = ring.zero
    for t, public_masks in prefix.items():
        inv = ring.root(-block_index(ring, t, u))
        values = [ring.mul(inv, tuple(lift(word, cut, modulus) for word in word_vec))
                  for word_vec in public_masks]
        acc = ring.add(acc, ring.mul(ring.character(t, u), initial_column(ring, t, z, values)))
    return ring.scale(acc, ring.ell**2)


def second_answer(ring, z, old, pads, c, modulus):
    old_as_ring = [ring.integer(bit) for bit in old]
    coefficients = {t: ring.scale(initial_column(ring, t, z, old_as_ring), ring.ell**2)
                    for t in cube(ring.ell, 2) if weight(t) < 2}
    for t, masks in pads.items():
        table = {}
        ct = initial_column(ring, t, z, old_as_ring)
        for xi in cube(ring.ell, 2):
            inverse = ring.root(-block_index(ring, t, xi))
            values = [ring.add(bit, ring.mul(inverse, tuple(lift(word, c, modulus)
                                                           for word in mask)))
                      for bit, mask in zip(old_as_ring, masks)]
            err = ring.sub(ct, initial_column(ring, t, z, values))
            table[xi] = ring.mul(ring.character(t, xi), err)
        for eta, val in ring.fourier(table).items():
            if weight(eta) == 2:
                assert val == ring.zero
            else:
                coefficients[eta] = ring.add(coefficients[eta], val)
    return coefficients


def check_columns(ring):
    modulus = 128
    count = 0
    observed_bad_cuts = 0
    sample = {}
    for salt in range(5):
        pads = make_pads(ring, salt, modulus)
        c = cut_for((b for masks in pads.values() for v in masks for b in v), modulus)
        for old in cube(2, 2):
            for z in cube(2, 2):
                coefficients = second_answer(ring, z, old, pads, c, modulus)
                for u in cube(ring.ell, 2):
                    prefix = mask_prefix(ring, pads, old, u, modulus)
                    first = public_at_cut(ring, z, u, prefix, c, modulus)
                    other = ring.zero
                    for t, ct in coefficients.items():
                        other = ring.add(other, ring.mul(ring.character(t, u), ct))
                    restored = ring.add(first, other)
                    expected = ring.ell**4 * (u == tuple(a ^ b for a, b in zip(old, z)))
                    assert restored == ring.integer(expected)
                    if c and public_at_cut(ring, z, u, prefix, 0, modulus) != first:
                        observed_bad_cuts += 1
                    if salt == 1 and old == (1, 0) and all(x < 2 for x in u):
                        i = tuple(a ^ b for a, b in zip(old, u))
                        sample[i, z] = restored[0]
                    count += 1
    assert observed_bad_cuts > 0
    return count, observed_bad_cuts, sample


def check_cuts():
    modulus = 8
    checked = 0
    for words in cube(modulus, 3):
        cut = cut_for(words, modulus)
        for word in words:
            for step in (-1, 0, 1):
                assert lift((word + step) % modulus, cut, modulus) == lift(word, cut, modulus) + step
                checked += 1
    return checked


def check_joint_privacy():
    # Two-stage scalar slice. The second offset uses an actual first-stage pad bit.
    modulus = 8
    first_distributions = []
    second_distributions = []
    for i in (0, 1):
        first, second = Counter(), Counter()
        for alpha in (0, 1):
            for b0, b1 in cube(modulus, 2):
                u = alpha ^ i
                v0 = (b0 + alpha * (-1)**u) % modulus
                v1 = (b1 + (b0 % 2) * (-1)**u) % modulus
                first[u, v0, v1] += 1
                second[alpha, b0, b1] += 1
        first_distributions.append(first)
        second_distributions.append(second)
    assert first_distributions[0] == first_distributions[1] == second_distributions[0] == second_distributions[1]
    assert set(first_distributions[0].values()) == {1}
    return len(first_distributions[0])



def check_two_active_stages():
    """Full three-bit Gaussian example with two active reductions and cut zero.

    Here every active frequency uses one block. Cut zero makes every formal pad
    lift linear in its digit variables, so hidden degree stays <= 3 < K=4.
    The second layer evaluates first-layer coefficient polynomials at non-bit
    Gaussian coordinates. This checks the recursion omitted by a one-stage toy.
    """
    ring = Cyclotomic(2, 2)
    n, w = 3, 13
    modulus = 2**w
    blocks = tuple(combinations(range(n), 2))
    frequencies = tuple(cube(2, n))
    small = tuple(t for t in frequencies if weight(t) <= 1)
    middle = tuple(t for t in frequencies if weight(t) == 2)
    all_active = tuple(t for t in frequencies if weight(t) >= 2)
    old = (1, 0, 1)

    def block_of(t):
        return tuple(j for j, bit in enumerate(t) if bit)[:2]

    def theta_index(t, u):
        j, k = block_of(t)
        return u[j] + 2 * u[k]

    def layer(count, offset):
        return {b: [tuple(17 + (offset + 43 * j + 71 * h + 7 * k) % 4081
                          for k in range(ring.d)) for h in range(count)]
                for j, b in enumerate(blocks)}

    p0 = layer(n, 0)
    extended = list(old)
    for b in blocks:
        for row in p0[b]:
            for word in row:
                extended.extend((word >> bit) & 1 for bit in range(w))
    p1 = layer(len(extended), 131)
    all_pads = [val for pads in (p0, p1) for b in blocks for row in pads[b] for val in row]
    assert cut_for(all_pads, modulus) == 0
    labels1 = list(map(ring.integer, extended))

    def public_point(t, u, bits, pad):
        idx = theta_index(t, u)
        theta, inv = ring.root(idx), ring.root(-idx)
        return [ring.mul(inv, tuple((x + bit * y) % modulus for x, y in zip(row, theta)))
                for bit, row in zip(bits, pad[block_of(t)])]

    def formal_point(t, u, values, mask_values):
        inv = ring.root(-theta_index(t, u))
        return [ring.add(y, ring.mul(inv, a)) for y, a in zip(values, mask_values[block_of(t)])]

    def decode_formal_pads(extended_point):
        # Coefficients of the two basis vectors of a pad may now themselves be
        # Gaussian numbers. The pad equals sum_e (sum_b 2^b X_b) * i^e.
        out = {}
        j = n
        for b in blocks:
            out[b] = []
            for _ in range(n):
                total = ring.zero
                for e in range(ring.d):
                    scalar = ring.zero
                    for bit in range(w):
                        scalar = ring.add(scalar, ring.scale(extended_point[j], 2**bit))
                        j += 1
                    total = ring.add(total, ring.mul(scalar, ring.root(e)))
                out[b].append(total)
        return out

    tested = 0
    for z in frequencies:
        def base(t, point):
            return initial_column(ring, t, z, point)

        def c1(eta, point):
            old_point = point[:n]
            total = ring.scale(base(eta, old_point), 2**n) if eta in small else ring.zero
            masks = decode_formal_pads(point)
            for t in all_active:
                if weight(eta) >= weight(t) or any(a and not b for a, b in zip(eta, t)):
                    continue
                keep = base(t, old_point)
                for xi in frequencies:
                    corrected = formal_point(t, xi, old_point, masks)
                    term = ring.sub(keep, base(t, corrected))
                    sign = (-1)**sum((x-y)*v for x, y, v in zip(t, eta, xi))
                    total = ring.add(total, ring.scale(term, sign))
            return total

        # p1 contains integer coefficients of elements of Z[i], so its rows
        # already represent the ring-valued mask at the actual second seed.
        second = {t: ring.scale(c1(t, labels1), 2**n) for t in small}
        for t in middle:
            kept = c1(t, labels1)
            table = {}
            for xi in frequencies:
                point = formal_point(t, xi, labels1, p1)
                table[xi] = ring.mul(ring.character(t, xi), ring.sub(kept, c1(t, point)))
            for eta, val in ring.fourier(table).items():
                if eta in small:
                    second[eta] = ring.add(second[eta], val)
                else:
                    assert val == ring.zero

        for u in frequencies:
            a0, a1 = ring.zero, ring.zero
            for t in all_active:
                first_point = public_point(t, u, old, p0)
                a0 = ring.add(a0, ring.mul(ring.character(t, u), base(t, first_point)))
            for t in middle:
                first_point = public_point(t, u, extended, p1)
                a1 = ring.add(a1, ring.mul(ring.character(t, u), c1(t, first_point)))
            decoded = ring.add(ring.scale(a0, 2**(2*n)), ring.scale(a1, 2**n))
            for t in small:
                decoded = ring.add(decoded, ring.mul(ring.character(t, u), second[t]))
            assert decoded == ring.integer(2**(3*n) * (u == tuple(a ^ b for a, b in zip(z, old))))
            tested += 1
    return tested


def main():
    print("Common-cut scalar identities:", check_cuts())
    print("Two-stage scalar slice, distinct equiprobable full queries:", check_joint_privacy())
    print("Two active Gaussian stages, all unit columns and indices:", check_two_active_stages())
    samples = {}
    for ell, k in ((2, 2), (3, 1)):
        ring = Cyclotomic(ell, k)
        moments = check_block_moments(ring)
        maximum_weights = check_majority(ring)
        count, bad, samples[ell] = check_columns(ring)
        print(f"ell={ell}, K={ring.K}: {moments} local moment transforms; "
              f"three-block residual maximum weights {maximum_weights} (out of 6); "
              f"{count} one-stage column identities; {bad} selected-vs-cut-zero discrepancies.")
    # -5*16 + 81 = 1. Use the server/decoder-produced coordinates, not a preset delta.
    records = dict(zip(cube(2, 2), (-3, 2, 14, 37)))
    for i in records:
        native = sum((-5 * samples[2][i, z] + samples[3][i, z]) * value for z, value in records.items())
        assert native == records[i]
        for modulus in (2, 3, 5, 7, 8, 9, 15):
            assert native % modulus == records[i] % modulus
    print("Combined integer decoding: 4 indices; reductions checked modulo 2, 3, 5, 7, 8, 9, 15.")


if __name__ == "__main__":
    main()
