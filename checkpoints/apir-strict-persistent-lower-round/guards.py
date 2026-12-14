"""Sanity checks for guard specialization, and fixed-X row ranks."""
from itertools import product

def mul(x,y,mod):
    a=0
    while y:
        if y&1: a ^= x
        x<<=1
        if x>=1<<(mod.bit_length()-1):x^=mod
        y>>=1
    return a

def frob(x,b,mod):
    for _ in range(b): x=mul(x,x,mod)
    return x

def rank(rows,p):
    basis={}
    for v in rows:
        v=[x%p for x in v]
        while any(v):
            j=next(j for j,c in enumerate(v) if c)
            if j not in basis:
                basis[j]=[x*pow(v[j],-1,p)%p for x in v]
                break
            v=[(x-v[j]*y)%p for x,y in zip(v,basis[j])]
    return len(basis)

def check():
    from math import gcd
    for k,mod in enumerate((3,7,11,19,37,67),start=1):
        # G_1 = X^M + R^(2^b)-R always has leading coefficient 1.
        # G_2 = (R^(2^b)-R) X^M. Count identically zero specializations.
        bad=[]
        for b in range(1,13):
            z=sum(frob(r,b,mod)==r for r in range(1<<k))
            assert z==1<<gcd(b,k) and (z==1<<k)==(b%k==0)
            bad.append(z)
        print("k",k,"zero specializations of second guard:",*bad)
    # Rational mixed messages at fixed X. Server sends
    # (f0+z*f1)/(1+z^3*f2) + (z^2+z)*f0. fi=X_{2i} X_{2i+1}.
    p=17
    ranks=[]
    for t in range(1,7):
        x=[(j*t+1)%p for j in range(6)]
        f=[x[j]*x[j+1]%p for j in (0,2,4)]
        basis=[[x[j^1] if (j//2)==k else 0 for j in range(6)] for k in range(3)]
        rows=[]
        for z in range(p):
            den=(1+z**3*f[2])%p
            if not den: continue
            inv=pow(den,-1,p)
            num=(f[0]+z*f[1])%p
            row=[]
            for j in range(6):
                df=[v[j] for v in basis]
                row.append(((df[0]+z*df[1])*inv-num*z**3*df[2]*inv**2+(z*z+z)*df[0])%p)
            rows.append(row)
        assert rank(basis+rows,p)==rank(basis,p)
        ranks.append(rank(rows,p))
    print("ranks of the mixed derivatives:",*ranks)
    assert rank([[pow(x,j,17) for j in range(17)] for x in range(17)],17)==17
    print("one native coordinate, full Vandermonde rank: 17")

if __name__=="__main__":
    check()
