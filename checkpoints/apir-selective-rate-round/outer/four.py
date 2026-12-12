"""Check the radial dyadic rule and the pair-private translation, exactly."""
from fractions import Fraction
from math import comb, prod, gcd
from itertools import product


def q(x):
    r=x.bit_count()
    return (r*(r+1)//2)&1


def polar(x,d):
    return x^(((1<<d)-1)*(x.bit_count()&1))


def fwht(a):
    a=list(a)
    k=1
    while k<len(a):
        for i in range(0,len(a),2*k):
            for j in range(i,i+k):
                x,y=a[j],a[j+k]
                a[j],a[j+k]=x+y,x-y
        k*=2
    return a


def radial(d,R):
    D=1<<d
    l=(d-2)//4
    G=[prod((1-Fraction(j+(j&1),4*k) for k in range(1,l+1)),start=Fraction(1))
           for j in range(d+1)]
    assert all((1<<(2*l))%x.denominator==0 for x in G)
    c=[sum(G[j]*sum((-1)**s*comb(h,s)*comb(d-h,j-s)
              for s in range(min(h,j)+1)) for j in range(d+1))/D
          for h in range(d+1)]
    assert all((1<<(d+2*l))%x.denominator==0 for x in c)
    def val(z):
        return z.numerator*pow(z.denominator,-1,R)%R
    if d==70:
        # An actual packing width B=4 ceil(log2(n+2)) has a bad factor.
        # This checks the Fourier lemma, without constructing a 2^70 table.
        assert R%17==0 and gcd(4*l,R)==17
        assert not any(c[l+1:d-l+1])
        for r in range(d+1):
            result=sum(val(c[j])*sum((-1)**t*comb(r,t)*comb(d-r,j-t)
                       for t in range(min(j,r)+1)) for j in range(d+1))
            assert result%R==val(G[r])
            if r%4 in (0,3):
                assert val(G[d-r if r%2 else r])==int(r==0)
        print("packing B=324, d=70, 17 divides 4l and R, all 71 radial identities")
        return
    A=fwht(G[x.bit_count()] for x in range(D))
    assert A==[D*c[x.bit_count()] for x in range(D)]
    cw=[val(c[w.bit_count()]) for w in range(D)]
    W=[w for w in range(D) if w.bit_count()<=l or w.bit_count()>=d-l+1]
    assert len(W)==sum(comb(d+1,j) for j in range(l+1))
    assert all(w in W for w,t in enumerate(cw) if t)
    mask=[cw[polar(x,d)] for x in range(D)]
    Gcalc=fwht(mask)
    assert all(Gcalc[x]%R==int(x==0) for x in range(D) if q(x)==0)
    return cw,W


def sign(w,u,d):
    # Local parities of the partner. No full-precision Fourier table in the client.
    b=(d+1).bit_length()
    m=(1<<b)-1
    h=polar(w,d)
    return prod((-1)**(((h>>r)&m & (u>>r)).bit_count()) for r in range(0,d,b))


def check(d,R):
    cw,W=radial(d,R)
    D=1<<d
    if d==6:
        terms=[(r,i,v) for r,i,v in product(range(D),repeat=3)]
        signs={(w,r):sign(w,r,d) for w,r in product(W,range(D))}
        assert all((-1)**q(w^r)==signs[w,r]*(-1)**(q(w)+q(r)) for w,r in signs)
        for r,i,v in terms:
            recovered=sum(cw[w]*(-1)**(q(w)+q(r^i))*signs[w,r^i]*(
              (-1)**q(r^w^v)+(-1)**(q(r^w^v)+q(i^v))) for w in W)
            raw=sum(cw[w]*((-1)**(q(r^i^w)+q(r^w^v))+
                  (-1)**(q(r^w)+q(i)+q(r^i^w^v)+q(v))) for w in W)
            assert (recovered-raw)%R==0
            assert recovered%R==2*(v==i)
        print("d=6, all seed-target-unit triples",len(terms))
    if d==14:
        assert gcd(R,3)==3 # directly dividing by 12 fails in this ring
    db=[(x*x+13*x+2)%(R-1) for x in range(D)]
    table=[]
    for t in range(2):
        y=fwht((-1)**((1+t)*q(v))*db[v] for v in range(D))
        table.append([(-1)**q(x)*y[polar(x,d)]%R for x in range(D)])
    for r,i in [(D-1,0),(0,13),(2,D-1),(D//2+1,D//4+3)]:
        z=[r,r^i]
        total=0
        for t in range(2):
            acc=sum(cw[w]*(-1)**q(w)*sign(w,z[1-t],d)*table[t][z[t]^w] for w in W)
            assert abs(acc)<=D*R**2
            total+=(-1)**(q(z[1-t])+t*q(i))*acc
        assert total*pow(2,-1,R)%R==db[i]
    print("d",d,"ring",R,"Fourier coordinates",D,"list",len(W),"whole database tapes",4)


if __name__=='__main__':
    check(6,33)
    check(14,33)

    n=1<<80
    B=4*(n+1).bit_length()
    assert B==324 and 1<=((n//B)>>70)<16
    radial(70,1+(1<<B))
