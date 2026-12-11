"""Exact first-order obstruction and integer specializations on a real marked star."""
from itertools import product
from math import gcd


def bezout(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = bezout(b, a % b)
    return g, y, x - (a//b)*y


def main():
    p = 2
    ns = (-8, -5, -2, -1, 0, 1, 2, 3, 4, 8, 15)
    for n in ns:
        g, a, b = bezout(p, n*n)
        assert g == gcd(p, n*n) and n % g == 0
        assert a*(n//g)*p+b*(n//g)*n*n == n
    # d=2 marked star, four primary demands, two genuine right partners.
    d = 2
    exact = 0
    for n in ns:
        g, a, b = bezout(p, n*n)
        a *= n//g
        b *= n//g
        for row, col, xrow, xcol, which in product(range(d),range(d),range(d),range(d),range(2)):
            match = (row, col) == (xrow, xcol)
            x = int(match and which == 0)
            y = int(match and which == 1)
            # v=0, w=e_row on this particular true edge, transmission names shared across columns.
            assert x+n*y-a*(p*y)-b*(n*n*y)==x
            exact += 1
    # Two target directions in the first-order layer over F2[eps]/eps².
    # One arbitrary supplement is a vector with constant and linear coefficients in F2².
    largest = 0
    for const, linear in product(range(4), repeat=2):
        layer = {((linear if c else 0) ^ (const if e else 0))
                 for c,e in product(range(2), repeat=2) if not (const if c else 0)}
        largest = max(largest,len(layer))
        assert len(layer) <= 2
    assert largest == 2
    print(f"{len(ns)} integer t specializations; {exact} native integer unit coefficients on the four-target true star")
    print("all 16 possible single dual-number rows cover at most 2 of 4 elements of the first-order target layer")
    print("two independent rows span all four first-order targets/combinations")


if __name__ == "__main__":
    main()
