"""Exact examples for the private quadratic-upload PIR note. Python 3.10+, standard library."""
from functools import lru_cache
from itertools import product
from random import Random
from math import comb, prod


@lru_cache(None)
def choose_threshold(budgets, depth):
    """Return a verified feasible threshold or None, with -2 meaning a leaf."""
    if sum(b >= 0 for b in budgets) <= 1:
        return -2
    if depth == 0:
        return None
    for threshold in range(len(budgets) - 1):
        yes = tuple(max(-1, b - int(h > threshold)) for h, b in enumerate(budgets))
        no = tuple(max(-1, b - int(h <= threshold)) for h, b in enumerate(budgets))
        if (choose_threshold(yes, depth - 1) is not None and
                choose_threshold(no, depth - 1) is not None):
            return threshold
    return None


def rank_jet(ell, k, H, d, prime, seed):
    """Row-reduce the actual scalar specializations modulo a prime."""
    assert (prime - 1) % ell == 0
    omega = next(x for x in range(2, prime)
                 if pow(x, ell, prime) == 1)
    rng = Random(seed)
    z = [rng.randrange(1, prime) for _ in range(k)]
    if ell == 2:
        z = [x*x % prime for x in z]
    eta = [e for e in product(range(ell), repeat=k)
           if sum(bool(i) for i in e) < d]
    col = [(h, e) for h in range(H + 1) for e in eta]
    piv = {}
    for g in product(range(ell), repeat=k):
        weight = 1
        for s, x in zip(g, z):
            weight = weight*pow(x, s, prime) % prime
        row = [pow(weight, h, prime)
               *pow(omega, -sum(a*b for a, b in zip(g, e)) % ell, prime)
               % prime for h, e in col]
        for pos, x in enumerate(row):
            if not x:
                continue
            if pos not in piv:
                inv = pow(x, -1, prime)
                piv[pos] = [r*inv % prime for r in row[pos:]]
                break
            lead = piv[pos]
            for j in range(pos, len(row)):
                row[j] = (row[j] - x*lead[j-pos]) % prime
        if len(piv) == len(col):
            break
    return len(piv), len(col)


def ordered_rank_examples():
    H, d = 3, 2
    k = next(t for t in range(2, 12)
             if choose_threshold((d-1,) * (H+1), t) is not None)
    print('ordered comparisons, four values and one lie:', k)
    for ell, p in ((2, 97), (2, 193), (3, 97), (3, 193)):
        achieved, total = rank_jet(ell, k, H, d, p, 20261211)
        print('ell, p, coordinates, rank, columns:', ell, p, k, achieved, total)
        assert achieved == total


def add(left, right):
    return tuple(x + y for x, y in zip(left, right, strict=True))


def scale(scalar, vector):
    return tuple(scalar * x for x in vector)


def alternating_sum(values, degree):
    return sum((-1) ** (degree - mask.bit_count()) * value
               for mask, value in enumerate(values))


def boolean_rows(r):
    return list(product(range(2), repeat=r))


def verify_homogeneous(r, center):
    """D_j:(h,B) -> (h+1,B-v_j). The lookup is an arbitrary integer table."""
    rows = boolean_rows(r)
    count = len(rows)
    dim = len(center)
    velocities = [tuple(((1 + mask) * (2 + axis) + mask * mask) % 5 - 2
                        for axis in range(dim))
                  for mask in range(count)]
    visited = {}
    for coefficient, velocity in enumerate(velocities):
        row_values = []
        for mask in range(1 << count):
            noise = tuple(center)
            for j, shift in enumerate(velocities):
                if mask >> j & 1:
                    noise = add(noise, scale(-1, shift))
            argument = add(noise, scale(mask.bit_count(), velocity))
            key = (coefficient, argument)
            if key not in visited:
                # A deterministic, irregular finite table; no stochastic tests.
                code = sum((v + 17 * (i + 1)) ** (i + 2)
                           for i, v in enumerate(argument))
                visited[key] = ((code + coefficient * 11) ** 3) % 1009 - 504
            row_values.append(visited[key])
        assert alternating_sum(row_values, count) == 0
    delta = alternating_sum([int(mask.bit_count() == 0)
                             for mask in range(1 << count)], count)
    assert delta == (-1) ** count
    return count, delta


def verify_separate_bits(r, center):
    """Toggle a distinct hidden bit for each physical Boolean point."""
    rows = boolean_rows(r)
    count = len(rows)
    dim = len(center)

    def velocity(bit, physical):
        return tuple(((bit + 2) * (physical + 1) + axis * physical + axis ** 2)
                     % 7 - 3 for axis in range(dim))

    probes = [[velocity(bit, u) for bit in range(count)] for u in range(count)]
    public = [0] * (1 << count)
    target = [0] * (1 << count)
    for u, row in enumerate(rows):
        row_values = []
        for mask in range(1 << count):
            # Simultaneous x_i -> 1 and B -> B-v_{i,i} for each chosen i.
            argument = tuple(center)
            for bit in range(count):
                if mask >> bit & 1:
                    argument = add(argument, add(probes[u][bit],
                                                 scale(-1, probes[bit][bit])))
            marker = sum((idx + 3) * val ** (idx + 2)
                         for idx, val in enumerate(argument))
            row_values.append(((marker + 13 * u) ** 3) % 4099 - 2049)
        assert all(value == row_values[mask ^ (1 << u)]
                   for mask, value in enumerate(row_values))
        assert alternating_sum(row_values, count) == 0

        # Apply the top mixed difference in the physical variables u as well.
        sign = (-1) ** (r - sum(row))
        parent = prod((j + 2) ** row[j] for j in range(r))
        for mask, value in enumerate(row_values):
            public[mask] += sign * value
            target[mask] += sign * parent * int(mask.bit_count() == count)
    mixed_public = alternating_sum(public, count)
    mixed_target = alternating_sum(target, count)
    assert mixed_public == 0
    assert mixed_target == prod(j + 1 for j in range(r))
    return count, dim, mixed_public, mixed_target


def signed_binom(x, k):
    if x < 0:
        return (-1) ** k * comb(k - x - 1, k)
    return comb(x, k) if k <= x else 0


def verify_mahler(p=5, exponent=1, d=2):
    """Check the Lucas step and two-group translated Newton products mod p."""
    step = p ** exponent
    cases = 0
    for shift in (-2, -1, 1, 2):
        for k in range(1, step * d + 1):
            value = signed_binom(step * shift, k)
            if k % step:
                assert value % p == 0
            cases += 1

    def shifted_difference(degree, base, signed_step):
        return (signed_binom(base + signed_step, degree)
                - signed_binom(base, degree)) % p

    products = 0
    for a in range(step * d):
        for b in range(step * d - a):
            for x, y in product(range(-2, 3), repeat=2):
                assert (shifted_difference(a, x, step)
                        * shifted_difference(b, y, -step)) % p == 0
                products += 1
    return cases, products


def terminal_examples():
    print("homogeneous (physical rows, difference on delta_0)")
    for r in (1, 2, 3):
        print("r =", r, tuple(verify_homogeneous(r, (7, -4, 2))))
    print("separate bits (physical rows, probe dimension, public derivative, target derivative)")
    for r in (1, 2, 3):
        print("r =", r, tuple(verify_separate_bits(r, (-2, 3, 11))))
    print("Lucas shift and two-group Newton checks", verify_mahler())



def check_search_path(value, height, lies, bad_positions):
    """Run the interval verification walk; flip answers at the chosen indices."""
    low, high = 0, (1 << height) - 1
    stack = [(low, high)]
    turn = 0

    def response(truth):
        nonlocal turn
        out = bool(truth) ^ (turn in bad_positions)
        turn += 1
        return out

    for _ in range(height + 2 * lies):
        low, high = stack[-1]
        too_low = response(value < low)
        too_high = response(value > high)
        mid = (low + high) // 2
        left = response(value <= mid)
        if too_low or too_high:
            if len(stack) > 1:
                stack.pop()
        elif low == high:
            stack.append((low, high))
        else:
            stack.append((low, mid) if left else (mid + 1, high))
    assert stack[-1] == (value, value)


if __name__ == "__main__":
    ordered_rank_examples()
    height, lies = 3, 1
    steps = 3 * (height + 2 * lies)
    for value in range(1 << height):
        for lie_pos in [None, *range(steps)]:
            check_search_path(value, height, lies, {lie_pos})
    print("verified interval walks for eight targets:", (1 << height) * (steps + 1))
    terminal_examples()
