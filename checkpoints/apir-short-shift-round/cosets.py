"""Finite checks of the two scalar covers, the class-three switch and flat tests."""
from itertools import product
from functools import lru_cache


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def translate(t, offset):
    answer = 0
    while t:
        x = t & -t
        t ^= x
        answer ^= 1 << ((x.bit_length()-1) ^ offset)
    return answer


def scalar(p, q, address):
    P, Q = 1 << p, 1 << q

    def encode(a, b):
        return a ^ b if address else a*Q + b

    def mixed(a, b):
        return 1 ^ (1 << encode(a, 0)) ^ (1 << encode(0, b)) ^ (1 << encode(a, b))

    D = (1 << p)-p-1 if address else (P-1)*(Q-1)
    assert rank(mixed(a,b) for a in range(P) for b in range(Q)) == D
    if D > 5:
        return D

    kernels = {0}
    for a,b in product(range(P), range(Q)):
        kernels |= {t ^ mixed(a,b) for t in kernels}
    assert len(kernels) == (1 << D)
    group = set(product(range(P), range(Q), kernels))

    def multiply(g, h):
        u,v,C = g
        a,b,E = h
        return (a^u, b^v, C ^ translate(E,encode(u,v)) ^ translate(mixed(a,v),encode(u,0)))

    assoc = 0
    test = group if len(group) < 256 else {(a,b,0) for a,b in product(range(P),range(Q))}
    for g,h in product(test, repeat=2):
        k = multiply(g,h)
        assert k in group
        for z in test:
            assert multiply(k,z) == multiply(g,multiply(h,z))
            assoc += 1

    for u,v,C in group:
        left = C ^ (1 << encode(u,0)) ^ 1
        right = C ^ mixed(u,v) ^ (1 << encode(0,v))
        assert left ^ right == (1 << encode(u,v))
        for a in range(P):
            x,y,D0 = multiply((u,v,C),(a,0,0))
            assert D0 ^ mixed(x,y) == C ^ mixed(u,v)
        for b in range(Q):
            assert multiply((u,v,C),(0,b,0)) == (u,v^b,C)
    print("scalar",p,q,"sum" if address else "rect",
          "kernel bits",D,"whole group",len(group),"associativities",assoc)
    return D


def bit(x,i):
    return (x >> i) & 1


def symmetric(p):
    P = 1 << p
    pairs = [(i,j) for i in range(p) for j in range(i+1,p)]
    W = 1 << (p+len(pairs))

    @lru_cache(None)
    def cross(a,b):
        return (a & b) | (sum(((bit(a,i)*bit(b,j)) ^ (bit(a,j)*bit(b,i))) << k
                              for k,(i,j) in enumerate(pairs)) << p)

    @lru_cache(None)
    def quad(a):
        return sum((bit(a,i)*bit(a,j)) << k for k,(i,j) in enumerate(pairs))

    @lru_cache(None)
    def embed(a,C,first):
        return tuple(bit(a,i)+2*bit((C^a if first else C),i) for i in range(p)), (C>>p) ^ quad(a)

    def multiply(g,h):
        a,b,C,t = g
        x,y,D,s = h
        if t:
            x,y,D = y,x,D ^ cross(x,y)
        return a^x,b^y,C^D^cross(x,b),t^s

    if p <= 2:
        group = list(product(range(P),range(P),range(W),range(2)))
        table = {g:{h:multiply(g,h) for h in group} for g in group}
        for g in group:
            for h in group:
                r = table[table[g][h]]
                for k in group:
                    assert r[k] == table[g][table[h][k]]
    points = 0
    for first in (True,False):
        assert len({embed(a,C,first) for a in range(P) for C in range(W)}) == P*W
    for a,b,C in product(range(P),range(P),range(W)):
        D = C ^ cross(a,b)
        A,e = embed(a,C,True)
        B,f = embed(b,D,False)
        x = a ^ b
        assert all((B[i]-A[i]) % 4 == bit(x,i) for i in range(p))
        assert e ^ f == quad(x)
        for d in range(P):
            aa,bb,cc,t = multiply((a,b,C,0),(d,0,0,0))
            assert bb == b and cc ^ cross(aa,bb) == D
            aa,bb,cc,t = multiply((a,b,C,1),(d,0,0,0))
            assert (aa,cc) == (a,C)
        points += 1
    print("class 3",p,"all switch identities",points,"address bits up/site",p+p*(p+1)//2)


def section(m):
    # Class-three group, l=1.  In H* make a right U0 and U1 section.
    p = m + m*(1<<m)
    bases = [1 << (m+a*m) for a in range(1<<m)]
    seen = set()
    rows = {}
    for b in range(1<<(p-m)):
        mask = b<<m
        def bilinear(a,y):
            return sum(1 << (i*p+j) for i in range(m) if bit(a,i)
                       for j in range(m,p) if bit(y,j))
        C = 0
        for h,base in enumerate(bases):
            C ^= bilinear(h,mask & (base*((1<<m)-1)))
        for a in range(1<<m):
            # F=E U0, H* coordinates (a,mask,C + a odot mask).
            seen.add(a^mask)
            D = C ^ bilinear(a,mask)
            key = a,mask & ~(bases[a]*((1<<m)-1)),D
            rows[key] = rows.get(key,0) + 1
    assert set(rows.values()) == {1<<m} and len(seen) == 1<<p
    print("section m",m,"row directions",p,"U1 subcubes",len(rows),
          "full rectangular support",len(seen)*2)


if __name__ == '__main__':
    scalar(1,2,False)
    scalar(2,2,True)
    scalar(3,3,True)
    print("address kernel ranks",[(n,scalar(n,n,True)) for n in range(4,9)])
    for p in (1,2,3,4):
        symmetric(p)
    for m in (1,2):
        section(m)
