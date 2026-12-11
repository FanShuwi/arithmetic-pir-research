"""Integer sections and finite-precision repairs on all roots of a native fixture."""
from math import comb
from itertools import product
from collections import Counter

def coeffs(b,n):
    values=[int(j%3==b) for j in range(n+1)]
    c=[]
    while values:
        c.append(values[0])
        values=[r-l for l,r in zip(values,values[1:])]
    return c

def newton(c,x):
    return sum(a*comb(x,j) for j,a in enumerate(c) if j<=x)

def ordinary(mom,i,z):
    # Native four-record design: three grouped H_A, chosen as 0,1,2.
    e,s,t=mom
    p = s if z[0] else e-s
    q = t if z[1] else e-t
    h = (2*e-p-q)%3
    return (e-2*h)%3 + (int(i[0]==z[0])+int(i[1]==z[1]))*h

def main():
    bank={(b,t):coeffs(b,2*t) for b in range(3) for t in range(1,9)}
    for (b,t),c in bank.items():
        assert c[-1]%(3**t)!=0 and c[-1]%(3**(t-1))==0
        assert all((newton(c,x)-int(x%3==b))%3**t==0 for x in range(8*t+5))
    pts=list(product(range(2),repeat=2))
    gaps=[Counter(),Counter()]
    prec=0
    for x in product(range(4),repeat=3):
        for i in pts:
            v=(1,*i)
            y=tuple((a+b)%4 for a,b in zip(x,v))
            cut=next(c for c in range(4) if all(not d or (w+c)%4!=3 for w,d in zip(x,v)))
            l=tuple((a+cut)%4 for a in x)
            r=tuple((a+cut)%4 for a in y)
            color=ordinary(r,i,i)%3
            for z in pts:
                s,t=ordinary(l,i,z),ordinary(r,i,z)
                bit=int(i==z)
                assert (t-s-bit)%3==0
                gaps[bit][t-s]+=1
                for h in range(1,6):
                    c=bank[color,h]
                    assert (newton(c,t)-newton(c,s)-bit)%3**h==0
                    prec+=1
    print("ordinal gaps, off target:",sorted(gaps[0].items()))
    print("ordinal gaps, on target:",sorted(gaps[1].items()))
    print("all 64 physical roots, 4 targets, 4 columns; prime-power checks:",prec)
    print("24 period-three Newton sections, precision 1..8; highest coefficient valuation exact")
if __name__ == "__main__":
    main()
