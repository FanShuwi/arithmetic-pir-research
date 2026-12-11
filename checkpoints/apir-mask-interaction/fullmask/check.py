"""Exact checks of honest native seeds, Hasse interpolation and query-wise ranks."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod


def directional(seed, direction, column, k):
    return sum(prod(seed[a] for a in column if a not in A)
               for A in combinations(column, k) if set(A) <= direction)


def gaussian(rows, prime=None):
    a = [[Fraction(x) if prime is None else x % prime for x in r] for r in rows]
    r = 0
    for j in range(len(a[0])):
        u = next((i for i in range(r, len(a)) if a[i][j]), None)
        if u is None:
            continue
        a[r], a[u] = a[u], a[r]
        inv = 1/a[r][j] if prime is None else pow(a[r][j], -1, prime)
        a[r] = [x*inv if prime is None else x*inv % prime for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][j]:
                f = a[i][j]
                a[i] = [u-f*v if prime is None else (u-f*v) % prime
                        for u, v in zip(a[i], a[r])]
        r += 1
    return r


def honest_cubic(prime):
    sites = list(product(range(prime), repeat=4))
    labels = list(combinations(range(4), 3))
    checks = 0
    for target in labels:
        direction = set(target)
        rights = set()
        for first in sites:
            last = tuple((x + int(a in direction)) % prime for a, x in enumerate(first))
            rights.add(last)
            for column in labels:
                l0, l1 = [directional(first, direction, column, k) for k in (0, 1)]
                r0, r1 = [directional(last, direction, column, k) for k in (0, 1)]
                assert (l1 + r1 - 2*(r0-l0)) % prime == (target == column)
                checks += 1
        assert rights == set(sites)
    return checks


def integer_weights(d, l, r):
    """Coefficient of t^d in the interpolant, from the integral CRT formula."""
    assert l+r+1 == d
    # Coefficient of t^d in t^(l+1) G(t-1) is coefficient of u^r in G(u).
    # G(u) = (1+u)^(-l-1) (right jet minus left jet at t=1+u) mod u^(r+1).
    inv = [(-1)**j*comb(l+j, j) for j in range(r+1)]
    right = [inv[r-k] for k in range(r+1)]
    left = [-sum(inv[r-j]*comb(k,j) for j in range(min(r,k)+1)) for k in range(l+1)]
    for power in range(d+1):
        lc = left[power] if power <= l else 0
        rc = sum(w*comb(power, k) for k,w in enumerate(right) if k <= power)
        assert lc+rc == (power == d)
    return left, right


def main():
    for p in [2, 3]:
        print("F_%d: %d column identities over every honest cubic seed; both query marginals uniform"
              % (p, honest_cubic(p)))
    i, z = {0,1,2}, (0,1,3)
    q = (1,1,1,1)
    qp = tuple(x+int(j in i) for j,x in enumerate(q))
    left = 2*directional(q,i,z,0)+directional(q,i,z,1)
    right = -2*directional(qp,i,z,0)+directional(qp,i,z,1)
    assert (left, right) == (4,-4)
    print("nonzero honest F3 mask, wrong column: rolewise contractions", (left%3,right%3))
    lc, rc = integer_weights(7, 3, 3)
    print("degree seven, integral endpoint contractions", lc, rc)
    lc2, rc2 = integer_weights(7, 4, 2)
    print("degree seven, unequal packets", lc2, rc2)
    labels = list(map(set, combinations(range(6),3)))
    mat = [[len(i & j) for j in labels] for i in labels]
    results = [gaussian(mat, p) for p in [None, 2, 3, 5]]
    print("six-axis cubic at all ones, rank of the demanded first jet over Q,F2,F3,F5:", results)
    assert results[0] == 6
    assert results[2] < results[0]


if __name__ == "__main__":
    main()
