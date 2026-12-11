"""Check Euler annihilation and physical sparse moments with private node queries."""
from fractions import Fraction as Q

def step(poly, a, shift):
    out={}
    for j,b in poly.items():
        out[j]=out.get(j,0)+(j-a)*b
        out[j-1]=out.get(j-1,0)+j*shift*b
    return {j:b for j,b in out.items() if b}

def evaluate(poly,y):
    return sum(b*Q(y)**j for j,b in poly.items())

def ops():
    I=[-11,0,23]
    for j in I:
        poly={j:1}
        for a in I: poly=step(poly,a,0)
        assert not poly
    for delta in [-7,0,6]:
        for j in [-43,-1,0,17,58]:
            p={j:1}
            for k,a in enumerate(I,1):
                nxt=step(p,a,delta)
                assert all(j-k<=d<=j for d in nxt)
                for y in [-8,-1,1,7]:
                    deriv=sum(b*d*Q(y)**(d-1) for d,b in p.items())
                    assert evaluate(nxt,y)==(y+delta)*deriv-a*evaluate(p,y)
                p=nxt
    print('Euler annihilation, triangular shifted supports, and signed rational evaluations verified')

def rank(rows,p):
    basis={}
    for v in rows:
        a=[d%p for d in v]
        for j in sorted(basis):
            c=a[j]
            if c: a=[(u-c*w)%p for u,w in zip(a,basis[j])]
        if any(a):
            j=next(k for k,b in enumerate(a) if b)
            basis[j]=[u*pow(a[j],-1,p)%p for u in a]
    return len(basis)

def residual():
    p=1009
    N,M=49,64
    names=[x+100 for x in range(N)]
    def rows(t):
        return [[pow(c-t,j,p) for c in names] for j in [-17-t,329+t*t]]
    count=0
    for x in range(N):
        assert sorted(t^x for t in range(M))==list(range(M))
        for t in [5,17,43]:
            R=rows(t)+rows(t^x)
            e=[int(x==i) for i in range(N)]
            assert rank(R+[e],p)==rank(R,p)+1
            count+=1
    print(f'N=49, four messages 6,6,2,2: all full query permutations exact; {count} honest target/seed sparse banks fail the native F1009 unit test')

if __name__=='__main__':
    ops()
    residual()
