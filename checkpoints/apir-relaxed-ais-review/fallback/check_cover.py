"""Small exact fixtures for the non-resampling power-window fallback."""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "small"))
from check import Field


def coordinates(field, basis, x):
    if not basis:
        return () if x == 0 else None
    values = field.solve(basis, x)
    assert values is not None
    # The test is the native prime-subfield test, also for negative fixtures.
    if any(field.power(v, field.p) != v for v in values):
        return None
    assert field.dot(basis, values) == x
    return values


def basis_of(field, values):
    basis = ()
    for x in values:
        if coordinates(field, basis, x) is None:
            basis += (x,)
    return basis


def named_basis(field, heads, length):
    # Zero padding contributes just 1 to the list of spans.
    return basis_of(field, (field.power(x, k) for x in heads for k in range(length)))


def greedy(field, db, length, budget):
    remaining = set(range(len(db)))
    heads = []
    covers = []
    for h in db:
        basis = named_basis(field, (h,), length)
        covers.append({i for i, x in enumerate(db) if coordinates(field, basis, x) is not None})
    while remaining and len(heads) < budget:
        i = max(range(len(db)), key=lambda j: len(remaining & covers[j]))
        assert covers[i] & remaining
        heads.append(db[i])
        remaining -= covers[i]
    if remaining:
        return None
    return tuple(heads + [0] * (budget - len(heads)))


def test(field, db, budget, should_pass):
    length = len(db)
    heads = greedy(field, db, length, budget)
    old_rank = len(basis_of(field, (y for x in db for y in field.orbit(x, field.e))))
    assert (heads is not None) == should_pass
    if heads is None:
        print(f"p={field.p}, e={field.e}, X={db}, old rank={old_rank}, H={budget}: cover overflow")
        return old_rank
    basis = named_basis(field, heads, length)
    coeffs = tuple(coordinates(field, basis, x) for x in db)
    assert all(c is not None for c in coeffs)
    masks = tuple(product(range(2), repeat=length))
    group_bits = field.p.bit_length() - 1
    low_mask = (1 << group_bits) - 1

    @lru_cache(None)
    def answer(mask):
        # The local Boolean reply in each coordinate/digit is XOR-dot on bits.
        # XOR on a whole prime residue is exactly simultaneous per-digit XOR.
        words = [0] * len(basis)
        for j, selected in enumerate(mask):
            if selected:
                for t, val in enumerate(coeffs[j]):
                    words[t] ^= val
        return (heads, field.dot(basis, [v & low_mask for v in words]),
                field.dot(basis, [v >> group_bits for v in words]))

    @lru_cache(None)
    def unpack(packet):
        headers, p0, p1 = packet
        named = named_basis(field, headers, length)
        first = coordinates(field, named, p0)
        second = coordinates(field, named, p1)
        return named, tuple(lo + (hi << group_bits) for lo, hi in zip(first, second))

    laws = []
    for i in range(length):
        L, R = Counter(), Counter()
        for m in masks:
            m2 = tuple(b ^ int(i == j) for j, b in enumerate(m))
            L[("fallback", "L", m)] += 1
            R[("fallback", "R", m2)] += 1
            named, u = unpack(answer(m))
            named2, v = unpack(answer(m2))
            assert named == named2
            assert field.dot(named, [a ^ b for a, b in zip(u, v)]) == db[i]
        laws.append((L, R))
    assert all(law == laws[0] for law in laws)
    print(f"p={field.p}, e={field.e}, X={db}, old rank={old_rank}, H={budget}: "
          f"headers={heads}, joint basis size={len(basis)}, {length*len(masks)} "
          "low-mode target/mask decodes, both marginal TVs=0")
    return old_rank


if __name__ == "__main__":
    fixtures = [
        (2, (1,0,1,0,0), (1,3)),
        (2, (1,0,1,0,0,0,0,0,0,0,0), (1,2,4,8)),
        (3, (2,0,1,0,0,0,0), (1,3,9)),
    ]
    for p, modulus, db in fixtures:
        f = Field(p, modulus)
        assert all(f.power(c, f.order-1) == 1 for c in range(1, f.order))
        assert test(f, db, 1, True) > 2*len(db)
    f = Field(2, (1,0,0,1,0,0,0,0,0,0))
    assert all(f.power(c, f.order-1) == 1 for c in range(1,f.order))
    def element(degree):
        return next(x for x in range(2,f.order)
                    if f.power(x, 2**degree) == x and f.power(x, 2) != x)
    db = (element(2), element(5))
    assert test(f, db, 1, False) > 4
    assert test(f, db, 2, True) > 4
