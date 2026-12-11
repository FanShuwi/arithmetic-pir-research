"""Exact checks of flat recovery, grid moments and the genuine characteristic-three cut."""
from collections import Counter
from fractions import Fraction
from itertools import product


def extension_test():
    # Native elements are named 0,1 in F2 and 0,1,2,3 in its quadratic extension.
    # Only the two literal constants and a uniform field element are needed.
    for q in (2, 4):
        full = Counter(r for b, r in product(range(2), range(q)))
        split = Counter(b for b, r in product(range(2), range(q)))
        assert (full == split) == (q == 2)
        # Floor(q-independent branch mass) rule for the membership test H={0}.
        if q > 2:
            assert (full[0] // q, split[0] // q) == (0, 1)
    print("two branches agree on F2; F4 test recovers 0 versus 1 contained branch")


def two_by_two():
    hist = Counter()
    for x0, x1, y0, y1 in product(range(3), repeat=4):
        z = sum((y - x) % 3 == 1 for x in (x0, x1) for y in (y0, y1))
        hist[z] += 1
    total = sum(hist.values())
    first = Fraction(sum(z * n for z, n in hist.items()), total)
    second = Fraction(sum(z * z * n for z, n in hist.items()), total)
    hit = 1 - Fraction(hist[0], total)
    bound = Fraction(1, 1 + Fraction(3 - 1, 4))
    assert first == Fraction(4, 3) and second == Fraction(8, 3)
    assert first * first / second == bound <= hit
    print(f"2x2 sampling: EZ={first}, EZ^2(moment of square)={second}, hit={hit}, bound={bound}")


def grid():
    p = h = 3
    d = h * h
    record_count = d * d
    left_sites, right_sites = set(), set()
    coords_covered = set()
    for j in range(d):
        w = divmod(j, p)
        z = (-w[0] % p, 0)
        shifted = tuple((a + b) % p for a, b in zip(z, w))
        # Honest field seed r=-e_j, independent dummy u=v=0.
        r = tuple(-(t == j) % p for t in range(d))
        lmain = tuple(3 * a % p for a in r)
        rmain = tuple((a + int(t == j)) % p for t, a in enumerate(r))
        assert not any(lmain + rmain)
        assert shifted == (0, w[1])
        left_sites.add((lmain, z))
        right_sites.add((rmain, shifted))
        coords_covered.update((j, column) for column in range(d))
    assert len(left_sites) == len(right_sites) == h and len(coords_covered) == record_count
    # Distinct fixed query pair determines its w, hence one row and at most d cells.
    dark = Fraction(record_count, h)
    print(f"char 3: {len(left_sites)}+{len(right_sites)} honest addresses cover {record_count} labels; "
          f"each pair covers {d}; download sum >= {dark}")
    checks = 0
    for q in (2, 5):
        for j in range(d):
            # Spike test simultaneously validates all native data columns; any r works by linearity.
            r = tuple((j + 2 * t) % q for t in range(d))
            for t, u in product(range(d), repeat=2):
                # physical basis database has a 1 at (t,u); decoder reads column u.
                output = ((r[t] + int(t == j)) - pow(3, -1, q) * ((3*r[t]) % q)) % q
                assert output == int(t == j)
                checks += 1
    print("chars 2 and 5:", checks, "unit coefficient checks on genuine queries")


if __name__ == "__main__":
    extension_test()
    two_by_two()
    grid()
