"""Exact tests of compressed star interpolation; standard library only."""
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
from math import prod
import hashlib

def edges(S):
    return list(combinations(S, 2))

# Sparse F2 polynomials. One monomial is a sorted tuple with repetitions.
ONE = frozenset([()])
ZERO = frozenset()

def join(*p):
    out = {()}
    for f in p:
        out2 = set()
        for a in out:
            for b in f:
                out2.symmetric_difference_update([tuple(sorted(a+b))])
        out = out2
    return frozenset(out)

def variable(edge, j):
    return frozenset([((edge, j),)])

@lru_cache(None)
def unary(S,j):
    seen=dict()
    def tree(left, right):
        if not left or not right:
            return ONE if right else ZERO
        v=left[0]
        w=right[0]
        e=tuple(sorted((v,w))) if v!=w else next(e for e in edges(S) if v in e)
        def walk(b):
            return tree(left[1:],right) if b else tree(left,right[1:])
        if e in seen:
            return walk(seen[e])
        seen[e]=0
        p=walk(0)
        seen[e]=1
        q=walk(1)
        del seen[e]
        return p ^ join(variable(e,j),p ^ q)
    return tree(S,S)

@lru_cache(None)
def glue(S,J,parent):
    if not J:
        return ONE
    if len(S)<=2:
        e=S if len(S)==2 else next(e for e in edges(parent) if S[0] in e)
        return join(*(variable(e,j) for j in J))
    if len(J)==1:
        return unary(S,J[0])
    A=S[:len(S)//2]
    B=S[len(A):]
    def l(k):return glue(A,J[:k],S)
    p=l(len(J))
    for b,j in enumerate(J):
        p ^=join(l(b+1)^join(l(b),unary(S,j)),glue(B,J[b+1:],S))
    return p

def restrict(P, v, x):
    out=set()
    for m in P:
        if all(x[j] for e,j in m if v in e):
            out.symmetric_difference_update([tuple((e,j) for e,j in m if v not in e)])
    return frozenset(out)

def powered(P,q):
    def transform(m):
        used=set()
        ans=[]
        for e,j in m:
            ans.extend([(e,j)] * (q if e in used else 1))
            used.add(e)
        return tuple(ans)
    return frozenset(transform(m) for m in P)

def translate(P,x):
    ans=ZERO
    for m in P:
        ans ^= join(*(variable(e,j) ^ (ONE if x[j] else ZERO) for e,j in m))
    return ans ^ (ONE if all(x) else ZERO)

def load(S,m):
    return [sum(v in e for e,j in m) for v in S]

def stars(s,h,q):
    S=tuple(range(s))
    J=tuple(range(h))
    P=glue(S,J,())
    lmax=max(map(len,P))
    assert lmax<=h+2*s*(s-1).bit_length()
    for pp in [P,powered(P,q)]:
        mult=False
        for x in product((0,1),repeat=h):
            for v in S:
                assert restrict(pp,v,x)==(ONE if all(x) else ZERO)
            if len(pp)<3000 and h<=4:
                residual=translate(pp,x)
                for m in residual:
                    degrees=load(S,m)
                    assert min(degrees)>0
                    if all(d%q==0 for d in degrees):
                        mult=True
        if len(pp)<3000 and h<=4 and h>s*(q-1):
            assert mult
    print("star",s,h,"power",q,"monomials",len(P),"degree",lmax)

def remove():
    # F_4 = F_2[w]/(w^2+w+1). Test repetition and all partial removals.
    def mul(x,y):
        return 0 if not x*y else 1+(x+y-2)%3
    def I(C,t,d):
        a=[1]+[0]*d
        for c in C:
            for k in range(1,d+1):
                a[k]^=mul(c,a[k-1])
        if not C:
            for k in range(1,d+1):
                a[k]=mul(t,a[k-1])
        for _ in range(len(C)-1):
            for k in range(d,0,-1):
                a[k]^=mul(t,a[k-1])
        return a[d]
    count=0
    for n in range(6):
        for C in product(range(4),repeat=n):
            for t in range(4):
                for mask in range(1<<n):
                    if any(c!=t and (mask>>j&1) for j,c in enumerate(C)):
                        continue
                    B=tuple(c for j,c in enumerate(C) if not (mask>>j&1))
                    for d in range(4):
                        assert I(C,t,d)==I(B,t,d)
                        count+=1
    print("GF4 tests, including repeated labels and empty lists",count)

# Independent exact model for s=3, g=1: polynomial arithmetic modulo Z_i^2
def multiply(x,y):
    s=0
    for i in range(8):
        for j in range(8):
            if (x>>i)&(y>>j)&1 and not (i&j):
                s^=1<<(i|j)
    return s
M=[[multiply(x,y) for y in range(256)] for x in range(256)]

def pack(e, ia):
    v,w=e
    return sum((ia>>j&1)<<( (j&1)<<v | (j>>1)<<w ) for j in range(4))
S=(0,1,2)
E=edges(S)
def moment(e, t):
    v,w=e
    x=t>>v&1
    y=t>>w&1
    return 1+2*x+4*y+8*x*y
def mask(t):
    return sum(moment(e,t)<<(4*k) for k,e in enumerate(E))
def actual(P):
    def polynomial(t,raw,translated):
        values={}
        for k,e in enumerate(E):
            m=moment(e,t)
            b=raw>>(4*k)&15
            values[e]=M[pack(e,m)][pack(e,b)] ^ translated
        result=translated
        for term in P:
            c=1
            for e,j in term:
                c=M[c][values[e]]
            result^=c
        denominator=1
        for v in S:
            if (t>>v)&1:
                denominator=M[denominator][1^(1<<(1<<v))]
        return M[denominator][result]
    def table(raw,trans):
        q=[polynomial(t,raw,trans) for t in range(8)]
        for k in range(3):
            for a in range(8):
                if (a>>k)&1:
                    q[a]^=q[a^(1<<k)]
        return q
    L=[table(r,0) for r in range(4096)]
    R=[table(r,1) for r in range(4096)]
    for t in range(8):
        assert sorted(i^mask(t) for i in range(4096))==list(range(4096))
        count=0
        for i in range(4096):
            c=0
            for j in range(8):
                if (j&t)==j:
                    c^=L[i^mask(t)][j]^R[i][j]
            assert c==sum(1<<j for j in range(8) if (j&t)==j)
            count+=1
    print("one-letter s=3, all targets * full seeds * monomial basis",8*4096*8)

def probe():
    S0=(0,1)
    P=powered(glue(S0,(0,1,2),()),2)
    target=1<<3
    psi=15
    assert M[psi][psi]==1
    def val(z):
        c=0
        for m in P:
            term=1
            for e,j in m:
                term=M[term][z]
            c^=term
        return c
    assert M[val(1^psi)^1][psi]&target
    assert not M[val(psi)][psi]&target
    print("repeated edge power, s=2 h=3 g=1: left high coefficient 0, right 1")

if __name__=="__main__":
    for a in [(2,3,2),(2,7,4),(3,2,4),(3,4,2),(4,3,2),(5,3,2),(6,2,2),(7,1,2)]:
        stars(*a)
    remove()
    probe()
    actual(glue(S,(0,),()))
