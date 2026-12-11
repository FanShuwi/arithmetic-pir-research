"""Deterministic black-box field codec with a common data-generated finite subfield."""
from itertools import product
from math import lcm
from collections import Counter

class Field:
    # Polynomial-basis implementation used only by the harness.  The protocol
    # below consumes add/sub/mul, prime constants, equality and legal division.
    def __init__(self, p, mod):
        self.p = p
        self.mod = mod
        self.e = len(mod)-1
        self.size = p**self.e

    def digits(self, x):
        out = []
        for _ in range(self.e):
            x, digit = divmod(x, self.p)
            out.append(digit)
        return out

    def enc(self, vals):
        ans = 0
        for x in reversed(vals):
            ans = ans*self.p + x%self.p
        return ans

    def add(self, a, b):
        return self.enc([x+y for x, y in zip(self.digits(a),self.digits(b))])

    def sub(self, a, b):
        return self.enc([x-y for x, y in zip(self.digits(a),self.digits(b))])

    def mul(self, a, b):
        if self.e==1:
            return (a*b) % self.p
        c = [0]*(2*self.e-1)
        for i,x in enumerate(self.digits(a)):
            for j,y in enumerate(self.digits(b)):
                c[i+j] += x*y
        for i in range(len(c)-1,self.e-1,-1):
            for h in range(self.e):
                c[i-self.e+h] -= c[i]*self.mod[h]
        return self.enc(c[:self.e])

    def power(self, x, n):
        out = 1
        while n:
            if n&1:
                out = self.mul(out,x)
            x = self.mul(x,x)
            n >>= 1
        return out

    def inv(self, x):
        assert x != 0
        y = self.power(x,self.size-2)
        assert self.mul(x,y)==1
        return y

    def total(self, terms):
        out = 0
        for t in terms:
            out=self.add(out,t)
        return out


def period(F,x,E):
    y=x
    for j in range(1,E+1):
        y=F.power(y,F.p)
        if y==x:
            return j
    raise ValueError('record beyond degree cap')


def prime_powers(n):
    factors=[]
    for p in range(2,n+1):
        if n%p==0:
            q=1
            while n%p==0:
                n//=p
                q*=p
            factors.append((p,q))
    return factors


def primitive(F, db, E):
    ds=[period(F,x,E) for x in db]
    D=lcm(*ds)
    if D>E:
        raise ValueError('generated subfield beyond cap')
    g=0
    for prime, q in prime_powers(D):
        t=next(j for j,d in enumerate(ds) if d%q==0)
        d=ds[t]
        for j in range(d):
            v=F.power(db[t],j)
            u=F.total(F.power(v,F.p**(q*h)) for h in range(d//q))
            if F.power(u,F.p**(q//prime))!=u:
                g=F.add(g,u)
                break
        else:
            raise RuntimeError('trace generators failed')
    assert period(F,g,E)==D
    return g,D


def basis(F,g,d):
    return [F.power(g,j) for j in range(d)]


def pack(F,g,coords):
    return F.total(F.mul(x,b) for x,b in zip(coords,basis(F,g,len(coords))))


def moore(F,power_basis,x):
    d=len(power_basis)
    a=[[F.power(v,F.p**j) for v in power_basis+[x]] for j in range(d)]
    for h in range(d):
        k=next(k for k in range(h,d) if a[k][h]!=0)
        a[h],a[k] = a[k],a[h]
        iv=F.inv(a[h][h])
        a[h]=[F.mul(iv,v) for v in a[h]]
        for r in range(d):
            if r==h:
                continue
            z=a[r][h]
            a[r]=[F.sub(v,F.mul(w,z)) for v,w in zip(a[r],a[h])]
    return [row[-1] for row in a]


def unpack(F,g,d,x):
    cs=moore(F,basis(F,g,d),x)
    ds=[next(t for t in range(F.p) if t==v) for v in cs]
    assert pack(F,g,ds)==x
    return ds


def test_rank(F):
    # Both basis records have unbounded-degree analogues, even when the rank is two.
    y=next(t for t in range(F.size) if period(F,t,F.e)==F.e)
    db=[y,F.power(y,2),F.add(y,F.power(y,2)),F.sub(y,F.power(y,2))]
    base=[]
    for x in db:
        if not base:
            if x!=0:
                base.append(x)
            continue
        c=moore(F,base,x)
        if any(F.power(z,F.p)!=z for z in c):
            base.append(x)
    assert len(base)==2
    coord=[moore(F,base,x) for x in db]
    assert all(all(z<F.p for z in v) for v in coord)
    h=(F.p-1).bit_length()
    n=len(db)
    seeds=list(product(range(2),repeat=n))
    def one(r):
        planes=[]
        for j in range(h):
            bit=[sum(r[i]*((coord[i][t]>>j)&1) for i in range(n))%2
                 for t in range(len(base))]
            planes.append(F.total(F.mul(v,k) for v,k in zip(base,bit)))
        return planes
    packets={r:[moore(F,base,y) for y in one(r)] for r in seeds}
    for i in range(n):
        for r in seeds:
            s=tuple(z^int(j==i) for j,z in enumerate(r))
            co=[sum((packets[r][j][t]^packets[s][j][t])<<j for j in range(h))
                for t in range(len(base))]
            assert F.total(F.mul(v,k) for v,k in zip(base,co))==db[i]
    print(f"p={F.p}, rank 2, generator degrees {[period(F,b,F.e) for b in base]}, "
          f"native header 2, packed reply {h}; all {n*len(seeds)} honest target-seed tests")


def test(F, db, E, bit_width):
    g,d=primitive(F,db,E)
    coords=[unpack(F,g,d,x) for x in db]
    n=len(db)
    def reply(r):
        planes=[]
        for j in range(bit_width):
            bits=[sum(((row[h]>>j)&1)*z for row,z in zip(coords,r))%2 for h in range(d)]
            planes.append(pack(F,g,bits))
        return (g,*planes)
    seeds=list(product((0,1),repeat=n))
    answers={r:reply(r) for r in seeds}
    # The client reconstructs the data-dependent degree from the sent generator.
    decoded={}
    for r,ans in answers.items():
        deg=period(F,ans[0],E)
        decoded[r]=[unpack(F,ans[0],deg,y) for y in ans[1:]]
    marg=Counter(seeds)
    for i,want in enumerate(db):
        partners=[]
        for r in seeds:
            s=tuple(v^(h==i) for h,v in enumerate(r))
            partners.append(s)
            native_coords=[sum((decoded[r][j][k]^decoded[s][j][k])<<j for j in range(bit_width))
                           for k in range(d)]
            assert all(x<F.p for x in native_coords)
            assert pack(F,g,native_coords)==want
        assert Counter(partners)==marg
    print(f"p={F.p}, ambient degree {F.e}, data degrees {[period(F,x,E) for x in db]}, joint {d}; "
          f"four widths {n},{n},{1+bit_width},{1+bit_width}; {n*len(seeds)} exact target-seed tests")


if __name__=='__main__':
    # x^6+x+1 over F2; x^6+x+2 over F3; x^2+2 over F5.
    cases=[(Field(2,[1,1,0,0,0,0,1]),[2,3,2,1]),
           (Field(3,[2,1,0,0,0,0,1]),[2,3,1,2]),
           (Field(5,[2,0,1]),[1,2,2,1]),
           (Field(7,[0,1]),[1,1,1,1])]
    for F,desired in cases:
        by_degree={}
        for t in range(F.size):
            d=period(F,t,F.e)
            by_degree.setdefault(d,[]).append(t)
        db=[by_degree[d][(j+1)%len(by_degree[d])] for j,d in enumerate(desired)]
        test(F,db,6,3)
    F=cases[0][0]
    test(F,[0,1,1,0],6,3)
    db=[next(x for x in range(F.size) if period(F,x,6)==d) for d in [2,3]]
    try:
        primitive(F,db,3)
    except ValueError as exc:
        print("Smallest joint-degree overflow test:",str(exc))
    else:
        raise AssertionError("degree cap failed")

    test_rank(cases[1][0])
