"""Finite checks for ORDERS-OF-GROUPS. Uses rationals, no sampled inputs."""
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm


def valuation(x, p):
    if not x:
        return float('inf')
    v, a, b = 0, x.numerator, x.denominator
    while a % p == 0:
        v += 1
        a //= p
    while b % p == 0:
        v -= 1
        b //= p
    return v


def test_local():
    primes = (2, 3, 5, 7)
    # Each side divided by the joint target coefficient may have a pole.
    for p in primes:
        a = [Q(1,p*p), Q(p*p+1,p*p)]
        b = [Q(p-1,p*p), Q(-1,p*p)]
        joint = [x+y for x,y in zip(a,b)]
        assert joint == [Q(1,p), 1]
        for row in (a, b):
            assert min(valuation(t/joint[0], p) for t in row) == -1
        assert valuation(joint[1]/joint[0], p) == 1
    cases = [0, 0, 0]
    for s,t in product((2,3,4,5,6,7,8,9,10,12,14,15), repeat=2):
        for x,y in product(range(s),range(t)):
            u,v = Q(x,s),Q(y,t)
            target = u+v
            if target.denominator == 1:
                continue
            for z in range(s):
                w = (-Q(z,s)*t)%t
                if w.denominator != 1:
                    continue
                off = Q(z,s) + w/t
                assert off.denominator == 1
                for p in primes:
                    if target.denominator % p:
                        continue
                    assert valuation(off/target,p)>0
                    if s%p:
                        cases[0] += 1
                        assert min(valuation(a/target,p) for a in (u,Q(z,s)))>0
                    elif t%p:
                        cases[1] += 1
                        assert min(valuation(b/target,p) for b in (v,w/t))>0
                    else:
                        cases[2] += 1
    assert min(cases) > 0
    print('poles',list(primes),'one-sided A-integral, B-integral, common',cases)


def test_mass():
    A = [(4,1),(15,2),(14,3),(20,4)]
    B = [(6,2),(5,3),(7,4),(21,1)]
    primes = (2,3,5,7)
    weights = [[Q(sum(w for d,w in L if d%p==0),10) for p in primes]
               for L in (A,B)]
    assert all(lcm(*(p for p in primes if d%p==0))>=2 for d,w in A+B)
    cap = max(sum(d%p==0 for p in primes) for d,w in A+B)
    total = sum(max(x,y) for x,y in zip(*weights))
    assert total <= 2*cap
    print('prime weights, total of maxima, incidence bound',
          [[str(x) for x in row] for row in weights], str(total), 2*cap)


def test_concentration():
    N,t = 1024,128
    m = 2*t
    assert t*t==16*N
    n = N-1
    # Twice the distance to the correct centre n/2, modulo 2t.
    errors = sum(comb(n,k) for k in range(n+1)
                 if abs((2*k-n+2*t)%(4*t)-2*t)>t)
    assert 0 < errors * t*t <= n*(1<<n)
    useful = [a for a in range(m) if t*a % m]
    assert useful == list(range(1,m,2))
    assert min(min(a,m-a) for a in useful)==1
    print('noisy scalar, N, modulus, floor(10^6 error), min off support',
          N,m,errors*10**6//(1<<n),n)


if __name__ == '__main__':
    test_local()
    test_mass()
    test_concentration()
