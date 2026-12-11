"""Check both physical branches jointly on one complete nonzero right query."""
from itertools import product
from math import factorial, prod
from random import Random
from check import active, column_coefficients, digits, mate, names, rank_mod, valuation

rng=Random(423)
m,q=4,3
points=list(product(range(q),repeat=m))
x=(0,1,0,2)
banks=[[],[]]
slots=[]
for ell,P in [(2,2),(3,3)]:
    K=m//P
    S=P**K*ell**valuation(factorial(K),ell)
    def B(j):
        a,b=S*prod(P*h-j for h in range(1,K+1)),P**K*factorial(K)
        assert a%b==0
        return a//b
    tin,tout=names(m,q,P-1),names(m,q,K)
    col=[column_coefficients(m,z,tin,lambda j:int(j%P==0)) for z in points]
    row=[column_coefficients(m,z,tout,B) for z in points]
    cap=1 << (ell**len(tin)-1).bit_length()
    slot=rng.randrange(1,cap)
    partner=mate(slot,[int(active(x,t)) for t in tin],ell)
    slots.append((slot,partner))
    for side,a in enumerate((slot,partner)):
        rr=digits(a % (ell**len(tin)),ell,len(tin))
        keys=[sum(p*c for p,c in zip(rr,co))%ell for co in col]
        banks[side].extend([[int(key==t)*b[h] for key,b in zip(keys,row)]
                            for h in range(len(tout)) for t in range(1,ell)])
print(f'Complete honest branch slot pairs for target {x}: {slots}')
unit=[int(z==x) for z in points]
for p in (2,3,5):
    for label,M in [('right',banks[0]),('left',banks[1]),('joint',banks[0]+banks[1])]:
        r,r1=rank_mod(M,p),rank_mod(M+[unit],p)
        print(f'F{p} {label} {r}->{r1}')
        assert r1==r+int(label!='joint')
