"""Exact field, true-edge, and covering checks for the diffuse-row wrapper."""
from collections import Counter
from functools import reduce
from itertools import product
from operator import xor


class Field:
    def __init__(self, q):
        self.q = q
        self.p = 2 if q == 64 else q

        def product_of(a, b):
            if self.p != 2:
                return a*b % q
            v = 0
            while b:
                if b & 1:
                    v ^= a
                b >>= 1
                a <<= 1
                if a & 64:
                    a ^= 0x43  # x^6+x+1
            return v

        self.products = [[product_of(a,b) for b in range(q)] for a in range(q)]
        self.inverses = [None] + [row.index(1) for row in self.products[1:]]

    def add(self,a,b):
        return a^b if self.p == 2 else (a+b)%self.q

    def neg(self,a):
        return a if self.p == 2 else (-a)%self.q

    def mul(self,a,b):
        return self.products[a][b]

    def power(self,a,e):
        v=1
        while e:
            if e&1:
                v=self.mul(v,a)
            e>>=1
            a=self.mul(a,a)
        return v

    def dot_add(self,a,b):
        return tuple(self.add(x,y) for x,y in zip(a,b))

    def scale(self,s,a):
        return tuple(self.mul(s,x) for x in a)

    def sub(self,a,b):
        return self.dot_add(a,self.scale(self.neg(1),b))


def basis_rows(field, vectors):
    basis={}
    for row in vectors:
        v=list(row)
        for k in sorted(basis):
            c=field.neg(v[k])
            if c:
                v=[field.add(x,field.mul(c,y)) for x,y in zip(v,basis[k])]
        pivot=next((k for k,elem in enumerate(v) if elem),None)
        if pivot is not None:
            basis[pivot]=field.scale(field.inverses[v[pivot]],v)
    return [basis[p] for p in sorted(basis)]


def contains(f,basis,v):
    u=v
    for row in basis:
        k=next(j for j,x in enumerate(row) if x)
        if u[k]:
            u=f.sub(u,f.scale(u[k],row))
    return not any(u)


def check(q):
    f=Field(q)
    n,m,g=6,5,2
    coords=[tuple(int(i==j) for j in range(m)) for i in range(n)]
    zero=coords[-1]
    def curve(t):
        if f.p == 2:
            return tuple(f.power(t,2**j) for j in range(m))
        return tuple(f.power(t,j) for j in range(m))
    lines=[curve(t) for t in range(q)]
    shifts=[f.power(g,i) if f.p==2 else 0 for i in range(n)]
    transformed=[f.dot_add(e,lines[s]) if f.p==2 else e for e,s in zip(coords,shifts)]
    old=[]
    for mask in range(1<<n):
        r=zero
        for j,row in enumerate(transformed):
            if (mask>>j)&1:
                r=f.dot_add(r,row)
        old.append(r)
    menu=basis_rows(f,[f.dot_add(coords[0],coords[1]),
                       f.dot_add(coords[2],coords[4])])
    max_hits=[0,0]
    triples=0
    for i,shift in enumerate(shifts):
        left_names,right_names=Counter(),Counter()
        for mask,wl in enumerate(old):
            partner=mask^(1<<i)
            wr=old[partner]
            sign=f.neg(1) if ((mask>>i)&1) else 1
            old_result=f.scale(sign,f.sub(wr,wl))
            assert old_result==transformed[i]
            bad=basis_rows(f,[wl,wr,transformed[i]])
            left_menu=basis_rows(f,[wl]+menu)
            right_menu=basis_rows(f,[wr]+menu)
            bad_count=0
            left_hits=right_hits=0
            for t,wt in enumerate(lines):
                tp=f.add(t,shift)
                left_names[mask,t]+=1
                right_names[partner,tp]+=1
                # Difference of the two supplementary D rows; RHS additionally has a unit Z.
                assert f.dot_add(old_result,f.sub(wt,lines[tp]))==coords[i]
                b=contains(f,bad,wt)
                bad_count+=int(b)
                left_hits+=int(b or contains(f,left_menu,wt))
                right_hits+=int(contains(f,right_menu,lines[tp]))
                triples+=1
            bound=(lambda r:2**r) if f.p==2 else (lambda r:r)
            assert bad_count<=bound(len(bad))
            assert left_hits<=bound(len(bad))+bound(len(left_menu))
            assert right_hits<=bound(len(right_menu))
            max_hits=[max(max_hits[0],left_hits),max(max_hits[1],right_hits)]
        assert len(left_names)==len(right_names)==q*(1<<n)
        assert set(left_names.values())==set(right_names.values())=={1}
    print(f'F_{q}: {triples} true target/old-mask/native-t edges; full local marginals uniform at fixed g')
    print(f'F_{q}: largest possible covered-set estimates for one test 2-plane: {max_hits}, among {q} scalar masks')
    if f.p==2:
        delta=[s^shifts[0] for s in shifts[1:]]
        orbit={reduce(xor,(v for v,bit in zip(delta,bits) if bit),0) for bits in product((0,1),repeat=len(delta))}
        assert len(orbit)==2**(n-1)
        assert all({v^d for v in orbit}==orbit for d in delta)
        assert len({t^shifts[0] for t in orbit})==len(orbit)
        print(f'F_{q}: six target shifts at full-degree g force scalar orbits of size {len(orbit)}')


if __name__=='__main__':
    check(64)
    check(101)
    from restriction import main as check_restrictions
    check_restrictions()
