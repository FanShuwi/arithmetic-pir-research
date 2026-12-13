"""Check ONE-MORE on all seeds and units, using actual separate local tables."""
from itertools import combinations
from math import comb


def masks(d, t):
    return [sum(1 << i for i in S) for S in combinations(range(d), t)]


def subs(a):
    b = a
    while True:
        yield b
        if b == 0:
            break
        b = (b-1) & a


def zeta(vals, d):
    vals = vals[:]
    for i in range(d):
        h = 1 << i
        for b in range(1 << d):
            if b & h:
                vals[b] ^= vals[b ^ h]
    return vals


def put(dic, key, v):
    dic[key] = dic.get(key, 0) ^ v


def algebra(w, r):
    s = w-2-r
    d = w+2
    assert w >= 4 and w & (w-1) == 0 and s >= 0 and r % 2 == 0
    size = 1 << d
    full = size-1
    ball = [i for j in range(w-1) for i in masks(d, j)]
    tail = [full ^ (1 << j) for j in range(d)] + [full]
    points = ball + tail
    N = len(points)
    index = {p:i for i,p in enumerate(points)}
    coeff = {b:sum(1 << index[a] for a in subs(b)) for b in ball}
    err = [(1 << index[a]) for a in tail]
    for b, c in coeff.items():
        for i,a in enumerate(tail):
            if a & b == b:
                err[i] ^= c

    # Tail value columns of weight w-1. The final extra column is e_w.
    piv = {}
    for b in masks(d, w-1) + [0]:
        v = sum(1 << i for i,a in enumerate(tail) if a & b == b)
        z = 1 << b
        while v and (i := v.bit_length()-1) in piv:
            v0, z0 = piv[i]
            v ^= v0
            z ^= z0
        if not b:
            assert len(piv) == d
        if v:
            piv[v.bit_length()-1] = v,z
    assert len(piv) == d+1
    base, aug = {}, {}
    for i in range(d, -1, -1):
        v,z = piv[i]
        for b in range(size):
            if z >> b & 1:
                if b:
                    put(coeff, b, err[i])
                else:
                    put(aug, 'H', err[i])
        for j in range(i):
            if v >> j & 1:
                err[j] ^= err[i]
    assert len(aug) == 1 and aug['H']
    for b,c in coeff.items():
        for A in subs(b):
            put(base, (A, b ^ A), c)
    for b in masks(d,w):
        for A in subs(b):
            if A.bit_count() % 2 == 0:
                put(base, (A,b ^ A), aug['H'])
    # Expand the mixed products at the local site in powers of a.
    L,R = {},{}
    for (A,B),c in base.items():
        if B.bit_count() <= r:
            for t in subs(B):
                put(L, (A | (B ^ t), t), c)
        else:
            assert A.bit_count() <= s
            for t in subs(A):
                put(R, (B | (A ^ t), t), c)
    return points, L, R


def local(d, cap, terms):
    n = 1 << d
    keys = [b for k in range(cap+1) for b in masks(d,k)]
    # Each nonzero element of tables[b][local_query] is a bitset of DB units.
    tables = {b:[0]*n for b in keys}
    for (a,b),v in terms.items():
        tables[b][a] ^= v
    return {b:zeta(v,d) for b,v in tables.items()}


def at(tables, x, count):
    ans = [0]*count
    for b,vec in tables.items():
        if b & x == b and any(vec):
            for i,v in enumerate(vec):
                ans[i] ^= v
    return ans


def run(w,r,seed,target):
    d, s = w+2,w-2-r
    points, L, R = algebra(w,r)
    N = len(points)
    n = 1 << d
    left, right = local(d,r,L),local(d,s,R)
    for j,x in enumerate(points):
        a,b = at(left,x,n),at(right,x,n)
        assert all(u ^ b[y ^ x] == 1 << j for y,u in enumerate(a))
    print('w,d,r,s,N',w,d,r,s,N,'masks',n,'targets*masks',N*n,'unit checks',N*N*n)
    print('upload bits each',d,'download words',len(left),len(right))
    for e in (1,3):
        V = len(left) + len(right)
        print('e',e,'raw bits',2*d + e*V, 'native words',2*((d+e-1)//e)+V,
              'padded bits',2*((d+e-1)//e)*e+e*V)

    db = [((i*73) ^ (i*i >> 3) ^ (i//7) ^ 6) & 7 for i in range(N)]
    planes = [sum(((v >> i) & 1) << j for j,v in enumerate(db)) for i in range(3)]
    def word(v):
        return sum(((v & pl).bit_count() & 1) << i for i,pl in enumerate(planes))
    def serve(query, tables):
        return {k:word(t[query]) for k,t in tables.items()}
    def project(packet,a):
        v = 0
        for b,t in packet.items():
            if b & a == b:
                v ^= t
        return v
    a = points[target]
    x = serve(seed, left)
    z = serve(seed ^ a, right)
    v1,v2 = project(x,a),project(z,a)
    assert v1 ^ v2 == db[target]
    print('dense F8 target',target,'address',a,'queries',seed,seed^a)
    print('word streams', ''.join(map(str,x.values())), ''.join(map(str,z.values())))
    print('local contractions', v1,v2,'record',db[target])


if __name__ == '__main__':
    run(4,2,41,24)
    run(8,2,345,853)
