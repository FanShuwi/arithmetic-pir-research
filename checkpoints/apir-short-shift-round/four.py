"""Exhaustive checks for FOUR. Only the Python standard library."""
from functools import lru_cache
from itertools import product
from math import comb


def cap(p, h):
    return max(p, (4*p-h+1)//2, (7*p-4*h+1)//2, 4*p-3*h)


def rank(M, p, h):
    cols = {}
    for j in range(p):
        a = (M >> (j*h)) & ((1 << h)-1)
        while a:
            k = a.bit_length()
            if k not in cols:
                cols[k] = a
                break
            a ^= cols[k]
    return len(cols)


def all_balls(p, h):
    # Invertible row and column operations on all three matrices at once
    # allow normalization of A by rank. No quotienting on B or the center.
    n = 1 << (p*h)
    ranks = [rank(x,p,h) for x in range(n)]
    counts = [0]*(p+1)
    for t in range(p+1):
        A = sum(1 << (j*(h+1)) for j in range(t))
        remain = list(range(n))
        for r in range(p+1):
            near = bytearray(max(k,ranks[x^A]) <= r for x,k in enumerate(ranks))
            ts = [x for x,b in enumerate(near) if b]
            fail = [b for b in remain if not any(near[x^b] for x in ts)]
            counts[r] += len(remain) - len(fail)
            remain = fail
            if not remain:
                break
        assert not remain
    value = max(j for j,c in enumerate(counts) if c)
    assert value == p-cap(p,h)//4
    print('radius',p,h,'max',value,'histogram after normalizing A',counts)


# F4 in binary basis 1,t, t^2 = t+1. Coefficients in increasing order.
F = range(4)
mul = [[(a if b&1 else 0) ^ (((a<<1) ^ (7 if a&2 else 0)) if b&2 else 0)
        for b in F] for a in F]


def power(x, d):
    r = 1
    for _ in range(d):
        r = mul[x][r]
    return r


def prod(f, g):
    a = [0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            a[i+j] ^= mul[x][y]
    return tuple(a)


def hasse(f, z, j):
    a = 0
    for i in range(j,len(f)):
        if comb(i,j)&1:
            a ^= mul[f[i]][power(z,i-j)]
    return a


def degree(a):
    b = list(a)
    d = 1
    while d < len(b):
        for j in range(len(b)):
            if d&j:
                b[j] ^= b[j^d]
        d *= 2
    return max((i.bit_count() for i,x in enumerate(b) if x), default=-1)


# Types are numbered in table order, starting with one.
WIDTH = (None,(1,2,1),(2,2,3),(1,1,2),(2,1,5),(1,0,4))


def kinds(p,h):
    if h >= 2*p:
        return [1]*p
    if p <= h:
        j,e = divmod(2*p-h,2)
        return [2]*j+[3]*e+[1]*(p-2*j-e)
    if p <= 2*h:
        j,e = divmod(2*h-p,2)
        return [4]*(p-h)+[2]*j+[3]*e
    return [4]*h+[5]*(p-2*h)


def shift(i,a,z):
    v = mul[a][z]
    return v if i < 3 else v^mul[v][v] if i < 5 else 0


def poly(i,a,y):
    if i == 1:
        return (y,a)
    if i == 2:
        return prod((y,a),prod((y,a),(y,a)))
    if i == 3:
        return (y,a,a)
    W = (0,1,0,0,1)
    if i == 4:
        return prod(W,(mul[mul[a][a]][y],power(a,3)))
    return prod(W,(a,))


def factors():
    for i,(p,h,c) in enumerate(WIDTH[1:],1):
        mx = [-1]*(c+1)
        for z,d in product(F,range(1<<h)):
            values = []
            for a in range(1<<p):
                y = d^shift(i,a,z)
                assert y < 1<<h
                f = poly(i,a,y)
                assert len(f) == c+1 and f[c] == int(a!=0)
                values.append([hasse(f,z,j) for j in range(c+1)])
            for j in range(c+1):
                mx[j] = max(mx[j],degree([w[j] for w in values]))
                assert mx[j] <= j
        print('block',i,'max degrees at fixed right masks',mx)


@lru_cache(None)
def weights(c,s):
    # Solve all monomial interpolation equations over F4, including
    # degrees above the requested coefficient.
    n = 4*(s+1)
    assert c < n
    M = [[hasse((0,)*i+(1,),z,j) for z in F for j in range(s+1)] +
         [int(i==c)] for i in range(n)]
    for t in range(n):
        u = next(j for j in range(t,n) if M[j][t])
        M[t],M[u] = M[u],M[t]
        inv = power(M[t][t],2)
        M[t] = [mul[x][inv] for x in M[t]]
        for j in range(n):
            if j == t:
                continue
            f = M[j][t]
            M[j] = [x^mul[f][y] for x,y in zip(M[j],M[t])]
    return tuple(r[-1] for r in M)


def evalG(indices,u,d,z,s,c):
    w = weights(c,s)
    f = (1,)
    for i in indices:
        p,h,_ = WIDTH[i]
        a = u & ((1<<p)-1)
        y = (d & ((1<<h)-1))^shift(i,a,z)
        f = prod(f,poly(i,a,y))
        u >>= p
        d >>= h
    out = 0
    for j in range(s+1):
        out ^= mul[w[z*(s+1)+j]][hasse(f,z,j)]
    return out & 1


def whole(p,h):
    idx = kinds(p,h)
    c = cap(p,h)
    s = c//4
    # For a two-bit group, u1*u2 = 1 + nz(a+3). Expand this
    # constant by using nz(1) with its two row bits set to a fixed 1.
    # Instead the equivalent translation sum nz(a)+nz(a+1)+nz(a+2)
    # is used, preserving the number and sizes of the input blocks.
    translates = [0]
    mapping = []
    for u in range(1<<p):
        a,y = u,[0]*4
        b = 0
        for i in idx:
            np,nh,_ = WIDTH[i]
            for z in F:
                y[z] ^= shift(i,a&((1<<np)-1),z)<<b
            a >>= np
            b += nh
        mapping.append(y)
    j = 0
    for i in idx:
        if WIDTH[i][0] == 2:
            translates = [w^(t<<j) for w in translates for t in [0,1,2]]
        j += WIDTH[i][0]
    target = (1<<p)-1
    G = {}
    dg = -1
    for d,z in product(range(1<<h),F):
        row = [evalG(idx,u,d,z,s,c) for u in range(1<<p)]
        dg = max(dg,degree(row))
        for u,a in enumerate(row):
            G[d,z,u] = a
    df = -1
    for y,u in product(range(1<<h),range(1<<p)):
        f = []
        for z in F:
            d = y^mapping[u][z]
            g = 0
            for t in translates:
                g ^= G[d^mapping[t][z],z,u^t]
            f.append(g^int(u==target and z==3))
        df = max(df, degree(f))
    assert df <= 1 and dg <= s
    print('rectangle',p,h,'blocks',idx,'checked',1<<(p+h+2),
          'actual degrees',dg,df,'s',s)


def main():
    for p,h in product(range(101),repeat=2):
        idx = kinds(p,h)
        a,b,c = [sum(WIDTH[i][k] for i in idx) for k in range(3)]
        assert a == p and b == min(h,2*p)
        assert c == cap(p,h) and c-cap(h,p)==4*(p-h)
    for s in range(4):
        table = [next(h for h in range(2*p+1) if cap(p,h)<4*(s+1))
                 for p in range(s+1,4*(s+1))]
        print('s',s,'minimum widths starting at p=s+1',table)
    for p in range(1,4):
        for h in range(p,min(2*p,12//p)+1):
            all_balls(p,h)
    factors()
    for p,h in [(2,1),(3,1),(3,2),(3,3),(3,6),(4,2),(4,4),
                (5,3),(5,5),(5,6),(6,6),(7,4)]:
        whole(p,h)


if __name__ == '__main__':
    main()
