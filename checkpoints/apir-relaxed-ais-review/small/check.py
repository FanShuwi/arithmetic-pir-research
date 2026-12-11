"""Independent classroom-size Moore and bit-plane splice. No external dependencies."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod


class Field:
    def __init__(self, p, lower):
        self.p, self.e, self.lower = p, len(lower), lower
        self.order = p ** self.e
        self.digits = [tuple((i // p**j) % p for j in range(self.e))
                       for i in range(self.order)]

    def native(self, digits):
        return sum(v % self.p * self.p**j for j, v in enumerate(digits))

    @lru_cache(None)
    def add(self, a, b):
        return self.native([x+y for x,y in zip(self.digits[a],self.digits[b])])

    def neg(self, a):
        return self.native([-x for x in self.digits[a]])

    @lru_cache(None)
    def mul(self, a, b):
        c = [0] * (2*self.e-1)
        for i,x in enumerate(self.digits[a]):
            for j,y in enumerate(self.digits[b]):
                c[i+j] += x*y
        for i in range(len(c)-1,self.e-1,-1):
            for j,v in enumerate(self.lower):
                c[i-self.e+j] -= v*c[i]
        return self.native(c[:self.e])

    @lru_cache(None)
    def power(self, x, k):
        if k == 0: return 1
        y = self.power(x,k//2)
        z = self.mul(y,y)
        return self.mul(z,x) if k%2 else z

    def dot(self, x, y):
        v = 0
        for a,b in zip(x,y): v=self.add(v,self.mul(a,b))
        return v

    def orbit(self,x,n):
        ans = []
        for _ in range(n):
            ans.append(x)
            x=self.power(x,self.p)
        return tuple(ans)

    @lru_cache(None)
    def solve(self,basis,z):
        rows = [list(r) for r in zip(*(self.orbit(c,len(basis)) for c in basis+(z,)))]
        for j in range(len(basis)):
            i=next((i for i in range(j,len(rows)) if rows[i][j]),None)
            if i is None: return None
            rows[j],rows[i]=rows[i],rows[j]
            inv=self.power(rows[j][j],self.order-2)
            rows[j]=[self.mul(c,inv) for c in rows[j]]
            for i in range(len(rows)):
                if i!=j and rows[i][j]:
                    m=self.neg(rows[i][j])
                    rows[i]=[self.add(a,self.mul(m,b)) for a,b in zip(rows[i],rows[j])]
        return tuple(row[-1] for row in rows)

    def prime_span(self,X):
        # An independent finite oracle computes a canonical cyclic header by exhaustive
        # search in V. The polynomial-time theorem uses coprime annihilator merging.
        V={0}
        for x in X:
            for y in self.orbit(x,self.e):
                V={self.add(v,self.mul(c,y)) for v in V for c in range(self.p)}
        r=next(i for i in range(self.e+1) if self.p**i==len(V))
        for g in sorted(V):
            b=self.orbit(g,r)
            if self.solve(b,0) is not None: return b
        raise AssertionError("no cyclic header")


def trial(p, mod, X):
    f=Field(p,mod)
    assert all(f.power(c,f.order-1)==1 for c in range(1,f.order))
    n=len(X); cap=2*n
    basis=f.prime_span(X)
    r=len(basis); overflow=r>cap
    h=(p-1).bit_length(); chunk=p.bit_length()-1
    assert h<=2*chunk
    masks=[tuple((s>>j)&1 for j in range(n)) for s in range(1<<n)]
    digits=None if overflow else [f.solve(basis,x) for x in X]
    if digits is not None:
        assert all(c<p for t in digits for c in t)

    @lru_cache(None)
    def fallback(mask):
        if overflow or not basis: return (0,0,0)
        lo=[]; hi=[]
        for j in range(r):
            raw=0
            for t in range(h):
                bit=sum(b*((vec[j]>>t)&1) for b,vec in zip(mask,digits))%2
                raw |= bit<<t
            lo.append(raw% (1<<chunk)); hi.append(raw>>chunk)
        return basis[0],f.dot(basis,lo),f.dot(basis,hi)

    @lru_cache(None)
    def unpack(answer):
        g,*rest=answer
        if g==0: return ()
        length=1
        while length<=cap and f.solve(f.orbit(g,length),0) is not None:
            length+=1
        bs=f.orbit(g,length-1)
        lo,hi=(f.solve(bs,z) for z in rest)
        assert all(c<p for c in lo+hi)
        return tuple(x+(y<<chunk) for x,y in zip(lo,hi))

    good={t for t in range(f.order) if all(f.power(t,p**j)!=t for j in range(1,n))}
    bas={t:tuple(f.power(t,j) for j in range(n)) for t in good}
    laws=[]; errs=[]
    for i in range(n):
        L,R=Counter(),Counter()
        err=0
        for t in range(f.order):
            for mask in masks:
                right=tuple(b^(i==j) for j,b in enumerate(mask))
                if t in good:
                    vals=[]
                    for m,cnt in ((mask,L),(right,R)):
                        z=f.dot(bas[t],m); cnt[('dot',t,z)]+=1
                        recovered=f.solve(bas[t],z)
                        assert recovered==m
                        vals.append(f.dot(X,recovered))
                    out=f.add(vals[1],f.neg(vals[0]))
                    if mask[i]: out=f.neg(out)
                else:
                    L[('planes',0,mask)]+=1; R[('planes',1,right)]+=1
                    x,y=unpack(fallback(mask)),unpack(fallback(right))
                    out=f.dot(basis,[u^v for u,v in zip(x,y)]) if x else 0
                err+=out!=X[i]
        errs.append(Fraction(err,f.order*len(masks)))
        laws.append((L,R))
    assert all(law==laws[0] for law in laws)
    assert max(errs)<=Fraction(1,2**n)
    print(f"p={p}, e={f.e}, N={n}, X={X}, rank={r}, cap={cap}, high={len(good)}/{f.order}, "
          f"errors={list(map(str,errs))}, labelled tests={n*len(masks)*f.order}, both full marginal TVs=0")
    return r,max(errs)

if __name__=='__main__':
    assert trial(2,(1,0,1,0,0),(1,3))==(5,Fraction(1,16))
    assert trial(2,(1,0,1,0,0),(1,1))==(1,0)
    assert trial(2,(1,0,1,0,0),(0,0))==(0,0)
    assert trial(3,(1,2,0),(1,3,7))[1]==0
    assert trial(5,(2,0),(1,2,6,8,0))[1]==0
