"""Finite checks for RECTANGLE. No third-party imports. This is not a PIR server."""
from itertools import product
from functools import lru_cache
from math import comb
from random import Random
from collections import Counter

rng = Random(356)

def check(q, s, samples):
    p = 2 if q == 4 else q
    add = [[(i ^ j) if q == 4 else (i+j)%q for j in range(q)] for i in range(q)]
    neg = [i if q==4 else (-i)%q for i in range(q)]
    times = ([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]] if q==4 else
             [[(i*j)%q for j in range(q)] for i in range(q)])
    def mul(a,b):
        return times[a][b]
    def power(a,b):
        k=1
        for _ in range(b): k=mul(k,a)
        return k
    def value(v,d):
        x=1
        for y,m in zip(v,d): x=mul(x,power(y,m))
        return x
    indices=list(product(range(q),repeat=s))
    low=sorted((e for e in indices if sum(e)<s),key=lambda e:(sum(e),e))
    zero=(0,)*(2*s)
    Id={zero:1}
    def term(d,i,j,co=1):
        return {tuple(i if pos==d else 0 for pos in range(2*s)):mul(j,co)} if j else {}
    def plus(a,b,sub=False):
        z=a.copy()
        for d,k in b.items():
            t=add[z.get(d,0)][neg[k] if sub else k]
            if t: z[d]=t
            else: z.pop(d,None)
        return z
    def minus(a,b): return plus(a,b,True)
    @lru_cache(None)
    def combine(d,e):
        v=tuple(i+j for i,j in zip(d,e))
        return v if all(i<q for i in v) else ()
    def prod(a,b):
        res={}
        for d,y in a.items():
            for e,x in b.items():
                f=combine(d,e)
                if not f: continue
                res[f]=add[res.get(f,0)][mul(y,x)]
        return {k:t for k,t in res.items() if t}
    def fold(seq):
        z=Id
        for a in seq: z=prod(z,a)
        return z
    def P(A):
        # Candidate row, column. Remove the row at zero, column at one.
        @lru_cache(None)
        def visit(i,j):
            if i==s:return {}
            if j==s:return Id
            b=visit(i+1,j)
            return plus(b,prod(A[i,j],minus(visit(i,j+1),b)))
        return visit(0,0)
    def dual(A):
        return minus(Id,P({ij:minus(Id,v) for ij,v in A.items()}))
    @lru_cache(None)
    def linear(k,h): return minus(Id,term(k,1,h))
    @lru_cache(None)
    def inv(k,h):
        z=Id
        for i in range(1,q): z=plus(z,term(k,i,power(h,i)))
        assert prod(z,linear(k,h))==Id
        return z
    def rank(rows):
        pivots={}
        for row in rows:
            r=row[:]
            for k in range(len(r)):
                if r[k] and k in pivots:
                    r=[add[a][neg[mul(r[k],b)]] for a,b in zip(r,pivots[k])]
                elif r[k]:
                    pivots[k]=[mul(x,power(r[k],q-2)) for x in r]
                    break
        return len(pivots)
    cells=list(product(range(s),repeat=2))
    def randomcell(i,j):
        t={}
        for u,v in product(range(q),repeat=2):
            e=tuple(u if k==i else v if k==s+j else 0 for k in range(2*s))
            r=rng.randrange(q)
            if r:t[e]=r
        return t
    counts=Counter()
    for side in [0,1]:
        for case in range(samples+1):
            own=rng.choice(indices)
            def new(i,j):
                if case: return randomcell(i,j)
                return inv(i,own[i]) if not side else minus({},inv(s+j,own[j]))
            local={ij:new(*ij) for ij in cells}
            # Compute the diagonal independently from the true pad constants.
            A={}
            for i,j in cells:
                c=local[i,j].get(zero,0)
                A[i,j]=prod(linear(j if side==0 else i,1),{zero:c if not side else neg[c]} if c else {})
            pivots=prod(fold(inv(i,1) for i in range(s)),(P if not side else dual)(A))
            num=sum(pivots.get(e+(0,)*s,0)!=0 for e in low)
            if not case: assert num==len(low)
            rows=[]
            for vother in indices:
                u,v=(own,vother) if not side else (vother,own)
                h=u+v
                geom=fold(inv(k,x) for k,x in enumerate(h))
                mask={(i,j):prod(inv(i,u[i]),inv(s+j,v[j])) for i,j in cells}
                B=local if side else {ij:minus(local[ij],mask[ij]) for ij in cells}
                Y=local if not side else {ij:plus(local[ij],mask[ij]) for ij in cells}
                den={(i,j):prod(linear(i,u[i]),linear(s+j,v[j])) for i,j in cells}
                l=prod(geom,P({ij:prod(den[ij],Y[ij]) for ij in cells}))
                r=prod(geom,dual({ij:minus({},prod(den[ij],B[ij])) for ij in cells}))
                assert plus(l,r)==geom
                # Pass from U^d V^e to the genuine database polynomials (U+V)^j.
                got=[]
                for t in low:
                    x=0
                    for d in product(*(range(m+1) for m in t)):
                        e=tuple(k-i for k,i in zip(t,d))
                        c=1
                        for k,i in zip(t,d): c=mul(c,comb(k,i)%p)
                        x=add[x][mul(c,(r if side else l).get(d+e,0))]
                    if not case:
                        assert x==value(tuple(add[i][j] for i,j in zip(u,v)),t)
                    got.append(x)
                rows.append(got)
            rk=rank(rows)
            assert num<=rk
            counts[(num,rk)]+=1
    print(q,s,len(low),'pivots,actual rank',sorted(counts.items()),'series identities',len(indices)*sum(counts.values()))
if __name__ == '__main__':
    for par in [(2,2,32),(2,3,14),(3,2,12),(4,2,10)]:
        check(*par)
