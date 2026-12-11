"""Exact native test in F_3[X]/(X^6+X+2), using int labels only inside field implementation."""
from functools import lru_cache
from itertools import product
from collections import Counter
from math import lcm, factorial, comb

P, DEG = 3, 6
SIZE = P**DEG
digits = [tuple((x//(P**j)) % P for j in range(DEG)) for x in range(SIZE)]
def encode(cs):
    return sum((v % P)*P**j for j,v in enumerate(cs))

@lru_cache(None)
def add(x,y):
    return encode(a+b for a,b in zip(digits[x], digits[y]))

@lru_cache(None)
def neg(x):
    return encode(-v for v in digits[x])

@lru_cache(None)
def mul(x,y):
    cs = [0]*(2*DEG-1)
    for i,a in enumerate(digits[x]):
        for j,b in enumerate(digits[y]):
            cs[i+j] += a*b
    for j in range(2*DEG-2, DEG-1,-1):
        cs[j-DEG] -= 2*cs[j]
        cs[j-DEG+1] -= cs[j]
    return encode(cs[:DEG])

@lru_cache(None)
def power(x,r):
    if r == 0: return 1
    y = power(x,r//2)
    return mul(mul(y,y), x if r%2 else 1)

def dot(x,y):
    result=0
    for a,b in zip(x,y):
        result=add(result,mul(a,b))
    return result

def period(x):
    cur=x
    for j in range(1,DEG+1):
        cur=power(cur,P)
        if cur==x: return j
    raise AssertionError(x)

def tower(xs):
    d=1
    basis=[1]
    metadata=[]
    for x in xs:
        nex=lcm(d,period(x))
        if nex>d:
            h=nex//d
            metadata.append((x,h))
            basis=[mul(base,power(x,i)) for i in range(h) for base in basis]
            d=nex
    return basis,metadata

def inverse(mat):
    n=len(mat)
    rows=[list(row)+[int(i==j) for j in range(n)] for i,row in enumerate(mat)]
    for j in range(n):
        i=next(k for k in range(j,n) if rows[k][j])
        rows[j],rows[i]=rows[i],rows[j]
        scale=power(rows[j][j],SIZE-2) # evaluator's native inverse
        rows[j]=[mul(scale,v) for v in rows[j]]
        for k in range(n):
            if k==j: continue
            z=neg(rows[k][j])
            rows[k]=[add(v,mul(z,b)) for v,b in zip(rows[k],rows[j])]
    return [row[n:] for row in rows]

def run():
    assert all(mul(x,power(x,SIZE-2))==1 for x in range(1,SIZE))
    x1=next(x for x in range(SIZE) if period(x)==2)
    x2=next(x for x in range(SIZE) if period(x)==3)
    basis,meta=tower([x1,x2])
    d=len(basis)
    mat=[[power(b,P**j) for b in basis] for j in range(d)]
    mi=inverse(mat)
    def pack(cs): return dot(basis,cs)
    @lru_cache(None)
    def unpack(x):
        b=[power(x,P**j) for j in range(d)]
        return tuple(dot(row,b) for row in mi)
    for x in range(SIZE):
        cs=unpack(x)
        assert all(v in (0,1,2) for v in cs) and pack(cs)==x
    for bits in product(range(2),repeat=d):
        assert unpack(pack(bits))==bits
    print(f'field F3^6, nonzero inverse tests={SIZE-1}; metadata (element ids, relative degrees)={meta}; tower basis={basis}')
    print(f'Moore round trips={SIZE}; all {2**d} bit-plane packs recovered')
    # A complete two-record auxiliary F5 readout. Input opaque F729.
    # L_c(z)=z+16[ z<c ]; among 0,1,2 avoid the sole wrap boundary.
    def lift(c,z): return z + 16*(z<c)
    def at_seed(db,target,alpha,beta):
        u=target^alpha
        y=(beta+alpha*(1-2*u))%16
        c=next(c for c in range(3) if c not in {beta,(beta+1)%16})
        assert lift(c,y)-lift(c,beta)==alpha*(1-2*u)
        coeffs=[unpack(x) for x in db]
        out=[0]*d
        for qbit in range(2):
            f,g=[[v>>qbit&1 for v in col] for col in coeffs]
            def emit(weights):
                return [pack([v>>b&1 for v in weights]) for b in range(3)]
            left=[emit([(a+(t-a)*(u+lift(cc,y)))%5 for a,t in zip(f,g)]) for cc in range(3)]
            right=emit([(-(t-a)*lift(c,beta))%5 for a,t in zip(f,g)])
            for j in range(d):
                a=sum(unpack(z)[j]<<b for b,z in enumerate(left[c]))
                b=sum(unpack(z)[j]<<i for i,z in enumerate(right))
                val=(a+b)%5
                assert val in (0,1)
                out[j]+=val<<qbit
        assert pack(out)==db[target]
        return (u,y),(alpha,beta),c
    hist=Counter()
    for db in [(x1,x2),(x2,x1)]:
        marg=[]
        for i in range(2):
            pairs=[at_seed(db,i,a,b) for a,b in product(range(2),range(16))]
            marg.append(tuple(Counter(p[side] for p in pairs) for side in (0,1)))
            hist.update(p[2] for p in pairs)
        assert marg[0]==marg[1] and all(len(h)==32 for h in marg[0])
    print(f'opaque field two-record tests=128, both marginals uniform on 32 physical queries, honest-cut counts={dict(sorted(hist.items()))}')
    # Strong denominator obstruction test. mu=top Walsh character, s=D.
    for p,d,D in [(3,2,7),(5,2,11)]:
        t=p
        while t<=d: t*=p
        b=min(d,D//t)
        norm=0
        raised=0
        for k in range(D+1):
            z=D-2*k
            measure=(-1)**k*comb(D,k)
            norm+=measure*z**D
            raised+=measure*z**(D-b*t)*(z**t-z)**b
        assert raised==norm==2**D*factorial(D) and norm % p**b==0
        for i,e in product(range(d+1),range(D-d)):
            # evaluate against one character of weight i; symmetry covers all
            moment=sum((-1)**v*comb(D-i,v)*comb(i,u)*(D-2*(u+v))**e
                       for v in range(D-i+1) for u in range(i+1))
            assert moment==0
        print(f'p={p}, logical d={d}, D={D}, all lower moments zero; normalization={norm}, forced divisor={p**b}')
if __name__=='__main__':
    run()
