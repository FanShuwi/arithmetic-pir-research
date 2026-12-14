"""Finite checks for SLICES and LATTICE. Python standard library."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, prod
from guards import rank


def test_slice():
    # x=(r,u), y=(r^2+i,v), over Q.  Pick A=x1+x2, B=y1+2y2.
    # After fixing A,B, x2=A-r, y2=(B-i-r^2)/2 is a parametrization.
    assert rank([[2, 0, 0], [0, 0, 1], [1, 1, 0]], 101) == 3
    assert rank([[1, 0, 0], [0, 1, 0], [2, 0, 2]], 101) == 3
    for a, b, i, r in product(range(4), repeat=4):
        u, v = a-r, Q(b-i-r*r, 2)
        assert (r+u, r*r+i+2*v) == (a, b)
        assert v == Q(b-i-(a-u)**2, 2)
    # Realize the H_v(k) bound at c=1 and 2 with all monomials.
    for c, d, k in [(1, 3, 4), (2, 2, 3), (2, 3, 2)]:
        e = [x for x in product(range(d+1), repeat=c) if sum(x) <= d]
        exps = sorted({tuple(map(sum, zip(*m))) for m in combinations_with_replacement(e, k)})
        grid = product(range(k*d+1), repeat=c)
        r = rank([[prod(t**j for t, j in zip(x, y)) % 101 for y in exps] for x in grid], 101)
        assert r == comb(c+k*d, c)
        print("sliced monomial rank c D k H", c, d, k, r)
    # For b rows of degree d in one variable z, compare evaluations of Phi_k
    # over all row coefficients and z against the separated coefficient count.
    p, n, d, b, k = 11, 9, 2, 2, 3
    from random import Random
    rng = Random(736)
    poly = [[[rng.randrange(p) for _ in range(d+1)] for _ in range(n)] for _ in range(b)]
    from itertools import combinations
    ev = []
    for z, r in product(range(p), repeat=2):
        v = [sum((r**a)*sum(t*z**i for i,t in enumerate(poly[a][j]))
                 for a in range(b)) % p for j in range(n)]
        ev.append([prod(m) % p for m in combinations(v, k)])
    upper = comb(b+k-1, k)*comb(1+k*d, 1)
    assert rank(ev, p) == upper
    print("local terminal bound attained", upper)
    checked = 0
    for b, k, logN in product(range(1,9), range(1,10), range(1,42)):
        n = 2**logN
        # If the budget fails, the desired lower bound on H can be
        # covered (up to a k-dependent factor) by that for the prior step.
        if 16*k*(k+1)*comb(b+k-1, k) > n:
            assert Q(n, b**k) < 16*k*(k+1)
            checked += 1
    print("failed-budget descents", checked)


def moments():
    # All nonempty affine subspaces of F2^2 x F2^2.  Direct enumeration
    # of pairs of left samples and pairs of right samples with replacement.
    lin = {frozenset([0])}
    for v in range(1,16):
        lin |= {a | {x ^ v for x in a} for a in lin}
    flats = sorted({tuple(sorted(z ^ x for x in a)) for a in lin for z in range(16)})
    seen = set()
    for flat in flats:
        rel = {(u >> 2, u & 3) for u in flat}
        pa = 4 // len({x for x, y in rel})
        pb = 4 // len({y for x, y in rel})
        pz = 16 // len(rel)
        seen.add((pa, pb, pz))
        for s,t in ((1,1),(1,2),(2,1),(2,2)):
            counts = [sum((x,y) in rel for x in vals[:s] for y in vals[s:])
                      for vals in product(range(4), repeat=s+t)]
            ratio = Q(len(counts)*sum(z*z for z in counts), sum(counts)**2)
            rhs = 1+Q(pa-1,s)+Q(pb-1,t)+Q(pz-pa-pb+1,s*t)
            assert ratio == rhs and Q(sum(bool(z) for z in counts), len(counts))*rhs >= 1
    print("affine binary relations and loss triples", len(flats), len(seen))


def examples():
    for p in (2,3,5,7,11):
        for r,x in product(range(p),repeat=2):
            assert (r*2*x-(2*r-1)*x-x) % p == 0
        # (r,u) -> (r+i,u+M v), losses in the actual joint directions.
        M = 2*3*5*7*11
        for d in (1,5,11):
            n = 2*d+1
            rows = [[int(j==i) for j in range(n)] for i in range(d+1)]
            cols = [rows[0]]+[[int(j==i)+M*int(j==i+d) for j in range(n)]
                            for i in range(1,d+1)]
            assert rank(rows,p) == rank(cols,p) == d+1
            assert 2*(d+1)-rank(rows+cols,p)==d+1
            assert 2*(d+1)-rank(rows+cols,13)==1
    assert {(2*r % 2,2*r % 2) for r in range(2)} == {(0,0)}
    assert all(((1-1)*x,2*x % 2)==(0,0) for x in range(2))
    print("hidden register fails at (1,1); joint defect 1 -> d+1 over five primes")


if __name__ == "__main__":
    test_slice()
    moments()
    examples()
