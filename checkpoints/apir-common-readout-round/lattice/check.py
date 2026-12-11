"""Exact integral rational-readout and genuine finite-group query checks."""
from math import prod
from itertools import combinations, product

def rational():
    names = (-5,-2,0,3,4,8)
    calc = lambda v: [prod(v-x for x in names if x != z) for z in names]
    count = 0
    for t,u in product(range(-5,10),repeat=2):
        D,E = (prod(v-z for z in names) for v in (t,u))
        for a,b in zip(calc(t),calc(u)):
            lhs = E*a-D*b
            rhs = (u-t)*a*b
            assert lhs==rhs
            for p in [2,3,5,13]:
                assert (lhs-rhs)%p==0
            count+=1
    print(f'{count} exact mixed coefficients with nodes at and away from poles, specializing in characteristics 2,3,5,13')

def rank(rows,p):
    pivots={}
    for a in rows:
        a=[x%p for x in a]
        for j in sorted(pivots):
            if a[j]:
                a=[(b-a[j]*c)%p for b,c in zip(a,pivots[j])]
        if any(a):
            j=next(i for i,x in enumerate(a) if x)
            pivots[j]=[(x*pow(a[j],-1,p))%p for x in a]
    return len(pivots)

def partialfractions():
    p=17
    pts=list(range(10))
    for d,e in product(range(6),repeat=2):
        rows=[[1]*len(pts)] + [[pow((z-a)%p,-k,p) for z in pts] for a,m in [(12,d),(15,e)] for k in range(1,m+1)]
        r=rank(rows,p)
        assert r==min(1+d+e,len(pts))
        for i in pts:
            unit=[int(x==i) for x in pts]
            assert (rank(rows+[unit],p)==r) == (d+e>=len(pts)-1)
        for a in range(1,d+1):
            for b in range(1,e+1):
                mixed=[pow(z-12,-a,p)*pow(z-15,-b,p)%p for z in pts]
                assert rank(rows+[mixed],p)==r
    print('F17 rational line: 36 disjoint divisor degree pairs; all mixed powers available; impulse threshold d+e >= 9 on ten points')

def curve():
    p=7
    # E: y^2=x^3+3, over F7.
    pts=[None]+[(x,y) for y in range(p) for x in range(p) if (y*y-x**3-3)%p==0]
    def add(A,B):
        if A is None:return B
        if B is None:return A
        x,y=A; u,v=B
        if x==u and (y+v)%p==0:return None
        slope=((v-y)*pow(u-x,-1,p) if x!=u else 3*x*x*pow(2*y,-1,p))%p
        X=(slope*slope-x-u)%p
        return X,(slope*(x-X)-y)%p
    h=len(pts)
    assert h==13
    width=(h-1).bit_length()
    M=1<<width
    for V in pts[1:]:
        trans=[]
        for s in range(M):
            v=pts[s%h]
            out=s
            for _ in range(2):
                z=out%h
                if out<h and z+h<M:
                    out=z+h
                else:
                    out=pts.index(add(pts[z],V))
            assert pts[out%h] in (add(v,V),add(add(v,V),V))
            assert pts[out%h]!=v
            trans.append(out)
        assert sorted(trans)==list(range(M))
    print(f'E(F7) of order {h}: every nonzero direction permutes all {M} fair slots by two steps; all shifts nonzero')

if __name__=='__main__':
    rational()
    partialfractions()
    curve()
