"""Finite calibration of the generic-trace integer-root implication."""

from math import prod


MASK_COUNT = 32
BITS = 5


def integral_name(mask, shared_coin):
    return shared_coin + shared_coin * (shared_coin - 1) * mask


def read_bit(field_prime, name, shared_coin, position):
    scale = (shared_coin * (shared_coin - 1)) % field_prime
    zero = int(scale == 0)
    inverse = (1 - zero) * pow(scale + zero, -1, field_prime)
    recovered = (name - shared_coin) * inverse % field_prime
    # The constant set is enumerated only to calibrate the converse for m=5.
    roots = [m for m in range(MASK_COUNT) if m & (1 << position)]
    return int(prod((recovered-m) % field_prime for m in roots) % field_prime == 0)


def finite_check(p):
    worst = 0
    total = 0
    for mask in range(MASK_COUNT):
        failures = 0
        for t in range(p):
            name = integral_name(mask, t) % p
            output = sum(read_bit(p, name, t, j) << j for j in range(BITS))
            failures += int(output != mask)
            total += 1
        worst = max(worst, failures)
        assert failures == (0 if mask == 0 else 2)
    print(f"F_{p}: {total} complete mask/sample runs, worst wrong samples {worst}/{p}")


def integer_trace_check():
    t = 3
    labels = [integral_name(mask, t) for mask in range(MASK_COUNT)]
    assert len(set(labels)) == MASK_COUNT
    # Off the roots of this guard, the indeterminate-name decoder outputs zero.
    # Fractions (z-t)/(t*(t-1)) are cleared in its test numerator.
    witness_roots = [labels[mask] for mask in range(MASK_COUNT) if mask & 1]
    for mask, label in enumerate(labels):
        value = prod(label-root for root in witness_roots)
        assert (value == 0) == bool(mask & 1)
    assert prod(-root for root in witness_roots)
    print(f"Integer specialization t={t}: {len(set(labels))} distinct labels; "
          f"nonzero trace polynomial vanishes at exactly {len(witness_roots)} odd-mask labels")


if __name__ == "__main__":
    for prime in (67, 131):
        finite_check(prime)
    integer_trace_check()
