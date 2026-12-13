"""Exact first-layer interpolation and the independent affine-corner check."""
from functools import cache
from itertools import combinations
from hashlib import sha256
from random import Random


def bits(x):
    return tuple(i for i in range(x.bit_length()) if x >> i & 1)


def xor(xs):
    r = 0
    for x in xs:
        r ^= x
    return r


@cache
def majority(j):
    # ANF of majority on 2j+1 slots.
    n = 2*j+1
    f = [int(i.bit_count() > j) for i in range(1 << n)]
    for i in range(n):
        for h in range(len(f)):
            if h >> i & 1:
                f[h] ^= f[h ^ (1 << i)]
    return [h for h,c in enumerate(f) if c]


def symdiff(s,x):
    if x in s:
        s.remove(x)
    else:
        s.add(x)


@cache
def interp(k,d):
    # Nonzero variable of a slot is a row index plus 1. A zero means unused.
    if not k:
        return {(0,)*(2*d)}
    poly = set()
    for j in range(d+1):
        for h in majority(j) + (majority(j-1) if j else []):
            pre = tuple((h >> i) & 1 for i in range(2*j+1))
            for w in interp(k-1,d-j):
                symdiff(poly,pre + tuple(a+int(a!=0) for a in w))
    return poly


def jets(n):
    checks = 0
    for k in range(1,n+1):
        for d in range((n-k)//2+1):
            s = k+2*d
            poly = interp(k,d)
            assert all(len(w)==s and max(w)<=k for w in poly)
            # All derivatives up to d, including choices of center that are zero.
            for c in range(1<<k):
                small = set()
                for w in poly:
                    yes = [i for i,j in enumerate(w) if j and c>>(j-1)&1]
                    forced = [i for i,j in enumerate(w) if j and not (c>>(j-1)&1)]
                    for size in range(d+1-len(forced)):
                        for add in combinations(yes,size):
                            symdiff(small,tuple(sorted((i,w[i]) for i in forced+list(add))))
                assert small == ({()} if c+1==1<<k else set())
                checks += 1
    print('jets up to slots',n,'triples (k,d,c)',checks)


def descriptors(n):
    r = (n-1)//2
    N = 1<<n
    low = [i for i in range(N) if i.bit_count()<=r]
    # Basis of the database is X_x=x^S, one lane per S.
    tags = []
    for u in range(N):
        s = u.bit_count()
        if s <= r:
            continue
        cols = bits(u)
        for t in range(N):
            if u & t:
                continue
            rows = bits(t)
            pol = interp(len(rows),s-r-1)
            tag = []
            for w in pol:
                mask = 0
                for i,c in enumerate(cols):
                    row = rows[w[i]-1] if i<len(w) and w[i] else c
                    # Position c of word row. Diagonal holds the u bit.
                    mask |= 1 << (row*n+c)
                tag.append(mask)
            tags.append((1<<(u|t),tag))
    return low,tags


def anftable(row,n):
    out = row.copy()
    for i in range(n):
        for k in range(len(row)):
            if k >> i & 1:
                out[k] ^= out[k^(1<<i)]
    return out


def lift(n,x):
    return sum(1 << (n*i+i) for i in bits(x))


def offset(n,a,u):
    return lift(n,u) ^ sum((u & ~(1<<i)) << (n*i) for i in bits(a))


def right(y,tags):
    out = 0
    for bit,terms in tags:
        for h in terms:
            if h & y == h:
                out ^= bit
    return out


def network(n,rng):
    N = 1 << n
    low,tags = descriptors(n)
    inputs = [sum(1<<i for i in range(N) if i & x == i) for x in range(N)]
    db = [sha256(str(i).encode()).digest()[0]&7 for i in range(N)]
    anf = anftable(db,n)
    def word(v):
        return xor(anf[i] for i in bits(v))
    if n==4:
        masks = range(1<<(n*n))
        right_cache = [right(y,tags) for y in masks]
    else:
        masks = [rng.randrange(1<<(n*n)) for a in range(25 if n==6 else 1)]
        right_cache = None
    count = 0
    for w,y in enumerate(masks):
        a = sum(((y>>(i*n+i))&1)<<i for i in range(n))
        beta = y ^ lift(n,a)
        Y = [beta ^ offset(n,a,u) for u in range(N)]
        answers = [right_cache[z] if right_cache is not None else right(z,tags) for z in Y]
        # This is the left algorithm, evaluating on all dummy public inputs.
        row = anftable([inputs[a^u] ^ answers[u] for u in range(N)],n)
        assert not any(row[k] for k in range(N) if k.bit_count()>(n-1)//2)
        actual = anftable([row[i] if i in low else 0 for i in range(N)],n)
        for x in range(N):
            u = a^x
            assert Y[u]^offset(n,x^u,u)^lift(n,x^u) == y
            assert actual[u] ^ answers[u] == inputs[x]
            count += N
            if w==0 and x==min(N-1,331):
                l = xor(word(row[h]) for h in low if h & u == h)
                z = word(answers[u])
                assert l^z==db[x]
                print('example x,left query,right query,L,R,value',x,hex(y),hex(Y[u]),l,z,db[x])
    V=len(low)
    print('n',n,'r',(n-1)//2,'seeds',len(masks),'basis checks',count)
    print('U,V_L,V_R',n*n,V,1,'raw bits e=1',2*n*n+V+1,
          'e=3',2*n*n+3*V+3,'full GF8 words',2*((n*n+2)//3)+V+1)


def corner(r,rng):
    # Attain the error lower bound on the specified bad database:
    # return zero everywhere. One corner per sample is wrong.
    n=2*r+3
    N=1<<n
    h=1<<(n-1)
    m=13
    q=1<<m
    test=0
    for _ in range(60):
        a = rng.randrange(N)
        u0 = rng.randrange(N)
        b = rng.randrange(q)
        P,R = [[rng.randrange(q) for _ in range(n+1)] for j in range(2)]
        def lin(L,x):
            return xor(L[i] for i in bits(x))
        def D(x):
            return lin(P,x)^lin(R,x)
        bad = 0
        for x in range(1<<(r+1)):
            for j in range(1<<(r+1)):
                y=j<<(r+1)
                u = u0^x^y
                beta = b^D(y)
                other = b^D(x^u0)^P[n]^R[n]
                assert beta^lin(P,u)^P[n] == other^lin(R,u)^R[n]
                bad += int(a^u==N-1)+int(a^h^u==N-1)
                test += 1
        assert bad==1
    print('corner n,r',n,r,'pairs',test,'one error per',N,'tests')


if __name__ == '__main__':
    rng=Random(21907)
    jets(10)
    for r in (0,1,2,3,4):
        corner(r,rng)
    for n in (4,6,10):
        network(n,rng)
