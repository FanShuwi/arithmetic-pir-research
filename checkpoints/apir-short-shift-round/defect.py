"""Formal coefficient checks for DEFECT. CPython, no dependencies or network."""
from functools import cache
from itertools import product
from math import log2, ceil
from carries import flip, sub, evaluate
from row_poly import transfer


def anf(k, value):
    table = [int(value(i)) for i in range(1 << k)]
    for t in range(k):
        for i in range(1 << k):
            if i >> t & 1:
                table[i] ^= table[i ^ (1 << t)]
    return {i for i,v in enumerate(table) if v}


@cache
def local(j):
    """(0,exponent) for a C term and (1,exponent) for a v term."""
    n = 2*j+2
    m = anf(n, lambda i: i.bit_count() > j+1 or (i.bit_count() == j+1 and i & 1))
    g = anf(n, lambda i: i.bit_count() > j+1 and not (i & 1))
    H = {(0,0)} | {(0,i) for i in m} | {(1,i) for i in g}
    assert all(z.bit_count()-v >= j+1 for v,z in H if z)
    # Formal difference, not just values at binary inputs.
    diff = set(H)
    for v,z in H:
        for t in sub(z):
            flip(diff,(v,t))
            if not v:
                flip(diff,(1,t))
    assert diff == {(0,0),(1,1)}
    return H


@cache
def ordinary(f,s):
    if not f:
        return {()}
    if not s:
        return {(1,)*f}
    if f == 2 and s == 1:
        # An actual recursive input from the Boolean invariant, no stored coefficients.
        return transfer(4,2,2,0b10011)
    result = set()
    prev = set()
    for j in range(s+1):
        n = 2*j+1
        maj = anf(n, lambda i: i.bit_count() >= j+1)
        for first in prev ^ maj:
            for rest in ordinary(f-1,s-j):
                flip(result,(first,)+tuple(x << n for x in rest))
        prev = maj
    return result


@cache
def shifted(f,s,a):
    out = set()
    for z in ordinary(f,s):
        for e in product(*(sub(n) if a >> i & 1 else [n] for i,n in enumerate(z))):
            flip(out,e)
    assert {x for x in out if sum(x).bit_count() <= s} == (
        {(0,)*f} if a == (1<<f)-1 else set())
    assert all(sum(j.bit_count() for j in z) <= f+4*s for z in out)
    return out


def build(d,q):
    total = set()
    b = 0
    paths = 0
    for js in product(range(q+1),repeat=d):
        s = q-sum(js)
        if s < 0:
            continue
        paths += 1
        k = d
        J = []
        pol = [None]*d
        for i,j in enumerate(js):
            if not j:
                J.append(i)
                continue
            pol[i] = {(v,((z&1)<<i)+((z>>1)<<k)) for v,z in local(j) ^ local(j-1)}
            k += 2*j+1
        f = len(J)
        b = max(b,k+max(map(sum,ordinary(f,s))).bit_length())
        for a in range(1 << f):
            for u,i in enumerate(J):
                pol[i] = {(0,0),(0,1<<i)}  # L_0
                if not a >> u & 1:
                    pol[i] ^= {(0,0),(1,1<<i)}  # add M
            for z in shifted(f,s,a):
                for terms in product(*pol):
                    mask = sum(v << i for i,(v,t) in enumerate(terms))
                    powers = [t for v,t in terms]
                    for i,x in zip(J,z):
                        powers[i] += x << k
                    flip(total,(mask,tuple(powers)))
    H = (1<<b)-1
    poly = {(H-sum(E),v,E) for v,E in total}
    assert all(x>=0 for x,v,E in poly)
    assert {(x,v,E) for x,v,E in poly if x.bit_count()+v.bit_count()>=b-q} == {
        (H,0,(0,)*d)}
    degree = max(d-v.bit_count()+sum(e.bit_count() for e in E) for x,v,E in poly)
    assert degree<=3*d+4*q
    for i in range(d):
        diff = set(poly)
        for x,v,E in poly:
            for z in sub(E[i]):
                F = E[:i]+(z,)+E[i+1:]
                y = x+E[i]-z
                flip(diff,(y,v,F))
                if not v >> i & 1:
                    flip(diff,(y,v|(1<<i),F))
        assert not diff
    assert b >= d+2*q+1
    print('formal d q paths b terms row',d,q,paths,b,len(poly),degree,flush=True)
    if (d,q) in [(1,0),(1,1),(1,2),(2,0)]:
        test = evaluate(d,b,poly,True)
        assert test[-1]<=b-q-1
        print('field',test)


def parameters(J):
    M = 2*(J+1)**2+4*J*(1+(3*(J-1).bit_length()+3)**2)+6
    cap = 5
    D = 32
    N = weight = 0
    for i in range(6,J+1):
        cap = cap*2+1
        D *= 2
        while cap > J**3:
            dec = ((cap-M)*J+3*J+11)//(3*J+12)
            assert dec>0
            assert cap+1 >= (3+12/J)*dec+log2(D)/log2(1+1/J)+4*J*(1+dec.bit_length()**2)
            cap -= dec
            D += 4*dec
            assert D < 1 << (i+1)
            N += 1
            weight += i
    print('J M passes cap sum(j*nu)/J^2', J, M, N, cap, '%.9f' % (weight/J**2))


if __name__ == '__main__':
    print('local terms', [len(local(j)) for j in range(7)])
    for d,q in ((1,0),(1,1),(1,2),(2,0),(2,1),(2,2),(3,1),(4,1),(3,2),(5,0)):
        build(d,q)
    for J in (64,128,256,512,1024,4096,16384):
        parameters(J)
    print('beta %.12f' % (1/(2*log2(3/2))))
