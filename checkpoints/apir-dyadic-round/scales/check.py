"""Exact finite calibration of the deterministic subgroup hitting lemma."""
from itertools import product
from math import prod

def binrank(rows):
    pivots = {}
    for x in rows:
        while x:
            p = x.bit_length()-1
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
    return len(pivots)

def remainder(x, r):
    while x.bit_length() >= r.bit_length():
        x ^= r << (x.bit_length()-r.bit_length())
    return x

def first_irred(s):
    for f in range((1<<s)+1, 1<<(s+1), 2):
        if all(remainder(f, g) != 0 for e in range(1, s//2+1)
               for g in range(1<<e, 1<<(e+1))):
            return f

def field_arithmetic(u):
    f = first_irred(u)
    assert f is not None
    def mul(a, b):
        c = 0
        while b:
            if b&1:
                c ^= a
            a = remainder(a<<1, f)
            b >>= 1
        return c
    def trace(a):
        b, c = a, a
        for _ in range(u-1):
            b = mul(b, b)
            c ^= b
        assert c in (0,1)
        return c
    return mul, trace

def test(matrix, orders):
    r = len(matrix[0])
    b = sum(o.bit_length()-1 for o in orders)
    u = b+r.bit_length()+1
    ell = max(o.bit_length()-1 for o in orders)
    h = [sum(order > 1<<t for order in orders) for t in range(ell)]
    assert binrank([sum((c%2)<<i for i,c in enumerate(row)) for row in matrix]) == len(orders)
    mul, trace = field_arithmetic(u)
    k = [min(u, 2*h_i+2) for h_i in h]
    def image(vec):
        return tuple(sum(x*y for x,y in zip(row, vec)) % modulus
                     for row,modulus in zip(matrix, orders))
    def per_level(rows):
        for t in range(ell):
            active = [j for j,o in enumerate(orders) if o > 1<<t]
            mat = [sum(((c[j] % 2)<<i) for i,j in enumerate(active)) for c in rows[:k[t]]]
            if binrank(mat) != h[t]:
                return False
        return True
    def check_reached(rows):
        now = {tuple(0 for _ in orders)}
        for t in range(ell):
            for g in rows[:k[t]]:
                now |= {tuple((c+((1<<t)*d))%o for c,d,o in zip(v,g,orders)) for v in now}
        assert now == set(product(*(range(o) for o in orders)))
        return len(now)
    # First find a that gives injectivity before searching the scalar.
    for a in range(1<<u):
        powers = [1]
        for _ in range(r-1):
            powers.append(mul(powers[-1],a))
        evaluations=[]
        for row in matrix:
            v=0
            for c,pwr in zip(row,powers):
                if c%2: v ^= pwr
            evaluations.append(v)
        if binrank(evaluations)==len(orders):
            break
    for lam in range(1,1<<u):
        projected=[]
        for j in range(max(k)):
            scale = mul(lam,1<<j)
            vec = [trace(mul(scale,c)) for c in powers]
            projected.append(image(vec))
        if per_level(projected):
            reached = check_reached(projected)
            print('orders',orders,'profile',h,'r',r,'a',a,'lambda',lam,'projected elements reached',reached)
            return
    raise AssertionError('no condenser found')

test([[1,0,0,1], [0,1,0,1]], (4,4))
test([[1,2,0,1], [2,1,0,3], [1,1,1,0]], (8,4,2))
test([[2,3,1,6], [1,2,0,3], [3,0,0,2]], (8,4,2))

# Actual moment directions for one Boolean label bit, registers (1,z).
# A scalar row has coordinate g(l_z(x)) where l_0=(1,-1), l_1=(0,1).
import math
g=(0,2,5,3)
def vals(x):
    a,b=x
    return (g[(a-b)%4],g[b])
def add(x,v):
    return tuple((a+b)%4 for a,b in zip(x,v))
single = set()
for x in product(range(4),repeat=2):
    for i in range(2):
        v=(1,i)
        scales=[]
        for t in ((0,0),(0,1)):
            l=vals(add(x,t)); rr=vals(add(add(x,v),t))
            diff=tuple(b-a for a,b in zip(l,rr))
            assert diff[1-i] == 0
            scales.append(diff[i])
            single.add(abs(diff[i]))
        assert math.gcd(*scales)==1
print('one-label-bit actual moment support: 32 edges; single-difference absolute scales',sorted(single),'; two common offsets give gcd one on every edge')
