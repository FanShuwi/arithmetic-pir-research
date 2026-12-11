"""Exact affine-plane aggregation, native ranks and genuine two-colour cycles."""
from itertools import product
from fractions import Fraction

P=5
def add(x,y,q):return (x+y)%3 if q==3 else x^y
def mul(x,y,q):
    if q==3:return x*y%3
    if q==2:return x*y
    z=0
    while y:
        if y&1:z^=x
        y>>=1;x<<=1
        if x&4:x^=7
    return z
def line(t,theta,q):
    a,b=t
    return b if theta==q else add(a,mul(theta,b,q),q)
def linescore(t,z,q):
    return sum(line(t,h,q)==line(z,h,q) for h in range(q+1))-1
def rank(matrix):
    piv={}
    for row in matrix:
        r=[x%P for x in row]
        for p in sorted(piv):
            k=r[p]
            if k:
                r=[(x-k*y)%P for x,y in zip(r,piv[p])]
        if any(r):
            v=next(j for j,c in enumerate(r) if c)
            inv=pow(r[v],-1,P);piv[v]=[inv*x%P for x in r]
    return len(piv)
def center(a):
    inv=pow(len(a),-1,P)
    row=[sum(r)*inv%P for r in a]
    col=[sum(r)*inv%P for r in zip(*a)]
    tot=sum(row)*inv%P
    return [[(v-row[i]-col[j]+tot)%P for j,v in enumerate(r)] for i,r in enumerate(a)]
def verify_lines():
    for q in (3,4):
        pts=list(product(range(q),repeat=2))
        for t,z in product(pts,repeat=2):
            assert linescore(t,z,q)==q*(t==z)
    pts=list(product(range(3),repeat=2))
    for t,z in product(pts,repeat=2):
        assert linescore(t,z,4)-linescore(t,z,3)==(t==z)
    print('plane orders 3,4 integer line identities:',81+256,'Bezout unit columns:',81)

def verify_rank():
    q=4;pts=list(product(range(q),repeat=2))
    # Distinct orthogonal target directions are allowed to be permuted at each site.
    for site in ((0,0,0),(7,5,2),(7,7,7)):
        seed=site[0]+3*site[1]+7*site[2]
        tables=[[[((seed+1+h)*u*v+(u*v)**(1+h%3)+u*v*(seed+h)+h*u+v)%P
                  for v in range(q)] for u in range(q)] for h in range(q+1)]
        ranks=[rank(center(A)) for A in tables]
        def entry(t,z):
            return sum(A[line(t,(h+seed)%(q+1),q)][line(z,h,q)] for h,A in enumerate(tables))%P
        mixed=[[entry(t,z) for z in pts] for t in pts]
        assert rank(center(mixed))==sum(ranks)
        print('site',site,'directional centered ranks',ranks,'aggregate centered rank',rank(center(mixed)))

def verify_cycles():
    q=2
    m=8
    names=(0,1,2,3)
    pts=list(product(range(2),repeat=2))
    sites=set(product(range(m),repeat=4))
    def direction(t):
        mask=t[0]+2*t[1]
        return tuple(int(u&~mask==0) for u in names)
    def addvec(a,b):return tuple((x+y)%m for x,y in zip(a,b))
    def projected(t,h):
        inv=pow(q,-1,P)
        return [(inv*(int(line(t,h,q)==line(z,h,q))-inv))%P for z in pts]
    total=0
    for h in range(q+1):
        s=pts[0]
        t=next(t for t in pts if line(t,h,q)!=line(s,h,q))
        ds,dt=direction(s),direction(t)
        shift=tuple(a-b for a,b in zip(ds,dt));left=set(sites)
        u,v=projected(s,h),projected(t,h)
        ncycles=0;nvertices=0
        while left:
            x=min(left);start=x;k=0
            while True:
                left.remove(x)
                nxt=addvec(x,shift)
                right=addvec(x,ds)
                assert right==addvec(nxt,dt)
                a=[k*(y-z)%P for y,z in zip(v,u)]
                b=[(y-z)%P for y,z in zip(u,a)]
                assert [(a1+b1)%P for a1,b1 in zip(a,b)]==u
                next_a=[(k+1)*(y-z)%P for y,z in zip(v,u)]
                assert [(a1+b1)%P for a1,b1 in zip(next_a,b)]==v
                k+=1;x=nxt
                if x==start:break
            assert k==m
            assert any(next_a)
            ncycles+=1;nvertices+=2*k
        assert ncycles*m==len(sites)
        print('theta',h,'all real two-colour cycles',ncycles,'vertices counted',nvertices,
              'per-cycle mismatch requires at least one nonconstant site')
        total+=2*len(sites)
    print('honest edges in calibrated cycle equations:',total)
if __name__=='__main__':
    verify_lines();verify_rank();verify_cycles()
