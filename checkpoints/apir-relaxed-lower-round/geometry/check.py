"""Finite checks of two honest-query families and the interpolation obstructions."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt, prod


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def rank(matrix, add, mul, neg, inv):
    matrix = [r[:] for r in matrix]
    pivots = 0
    for j in range(len(matrix[0])):
        i = next((i for i in range(pivots, len(matrix)) if matrix[i][j]), None)
        if i is None:
            continue
        matrix[pivots], matrix[i] = matrix[i], matrix[pivots]
        c = inv(matrix[pivots][j])
        matrix[pivots] = [mul(c, x) for x in matrix[pivots]]
        for row in range(pivots + 1, len(matrix)):
            c = neg(matrix[row][j])
            if c:
                matrix[row] = [add(x, mul(c,y)) for x,y in zip(matrix[row],matrix[pivots])]
        pivots += 1
        if pivots == len(matrix):
            break
    return pivots


def torus_packet(primes, p, exhaustive=True):
    m = prod(primes)
    exponents = [m // q for q in primes]
    n = len(primes)
    assert prime(p) and pow(m, m, p) == 1
    assert all(pow(m, e, p) != 1 for e in exponents)
    inputs = range(p) if exhaustive else [0,1,2,3,37,p-1]
    checked = 0
    for i, exp in enumerate(exponents):
        zeta = pow(m, exp, p)
        partners = []
        for t in (inputs if exhaustive else [*inputs, zeta]):
            other = zeta*zeta % p if t == 0 else (0 if t == zeta else zeta*t % p)
            partners.append(other)
            row = [pow(t or 1, e, p) for e in exponents]
            right = [pow(other or 1, e, p) for e in exponents]
            diff = [(x-y) % p for x,y in zip(right, row)]
            assert diff[i] and all(j == i or x == 0 for j,x in enumerate(diff))
            inv = pow(diff[i], -1, p)
            assert [(x*inv) % p for x in diff] == [int(j==i) for j in range(n)]
            checked += 1
        if exhaustive:
            assert Counter(partners) == Counter(range(p))
    upto = min(n, min(primes)-1)
    sums = [sum(qs) for k in range(upto+1)
            for qs in combinations_with_replacement(exponents,k)]
    assert len(set(sums)) == len(sums) == comb(n+upto,upto)
    print(f"F_{p}, orders {primes}, {checked} native edges: "
          f"unit row at every checked edge; {len(sums)} distinct powers to degree {upto}"
          + ("; all target marginals uniform" if exhaustive else "; selected seeds incl both repairs"))


def test_shattering(p):
    # Use the prime field when large enough and GF(8)=F2[x]/(x^3+x+1) at p=2.
    if p != 2:
        d = 2 if p == 3 else 3
        add = lambda x,y: (x+y) % p
        neg = lambda x: -x % p
        mul = lambda x,y: x*y % p
        inv = lambda x: pow(x,-1,p)
    else:
        d = 3
        add = lambda x,y: x^y
        neg = lambda x: x
        def mul(x,y):
            result = 0
            while y:
                if y & 1:
                    result ^= x
                x <<= 1
                if x & 8:
                    x ^= 0b1011
                y >>= 1
            return result
        inv = lambda x: next(y for y in range(1,8) if mul(x,y)==1)
    k = 2
    def power(x,j):
        y = 1
        for _ in range(j):
            y = mul(x,y)
        return y
    m = [[power(z,d+j) for j in range(d)] for z in range(1,d+1)] * k
    mons = list(combinations(range(d),k))
    values = []
    for bits in range(1 << (k*d)):
        # H={(b,parity(b))}; last column has specialized xi=0.
        z = [0]*d
        for i, v in enumerate(m):
            if bits >> i & 1:
                z = [add(x,y) for x,y in zip(z,v)]
        values.append([mul(z[i],z[j]) for i,j in mons])
    rk = rank(values,add,mul,neg,inv)
    assert rk == len(mons)
    print(f"Characteristic {p}: mask projection shatters {k*d} positions; "
          f"degree-{k} exact interpolation rank {rk} of {len(mons)}")


if __name__ == "__main__":
    torus_packet((5,7),281)
    torus_packet((3,5,7),211)
    torus_packet((11,13,17),20984393,exhaustive=False)
    for characteristic in (2,3,5):
        test_shattering(characteristic)
