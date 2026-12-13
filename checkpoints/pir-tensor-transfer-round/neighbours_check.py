"""Interactive tape coupling calibration for NEIGHBOURS.md, no dependencies."""
from collections import Counter
from fractions import Fraction
from itertools import product

def ip(U,X):
    return (U & X).bit_count()&1

def run(X,i,pad,dummy,a,t):
    # A first. Dummy comes from two fair bits, zero in three of four cases.
    first = (i&1)^int(dummy==3)
    s = a ^ (X&1)
    u = pad ^ (15*s)
    # Make the A response depend on the first request too.
    av = ip(X,u)^s^first
    v = u ^ (1<<i)
    data = t^((X>>1)&1)
    last = v ^ (15*data)
    bv = ip(X,v)^last.bit_count()%2
    A=(first,s,u,av)
    B=(v,data,last,bv)
    out=av^s^first^bv^(last.bit_count()&1)
    return A,B,out

def tv(A,B):
    return sum(abs(A[x]-B[x]) for x in A.keys() | B.keys())/2

def compatible(t,i):
    return [d for d in range(4) if (i&1)^int(d==3)==t[0]]

cases=matches=0
worst=Fraction(0)
for X in range(16):
    views=[]
    for i in range(4):
        A=Counter()
        B=Counter()
        local=Counter()
        for pad,dummy,a,t in product(range(16),range(4),range(2),range(2)):
            U,V,out=run(X,i,pad,dummy,a,t)
            assert out==(X>>i)&1
            A[a,U]+=Fraction(1,256)
            B[t,V]+=Fraction(1,256)
            local[U,V,t,pad,dummy]+=1
            cases+=1
        views.append((A,B,local))
    for i,j in product(range(4),repeat=2):
        A,B,T=views[i]
        A2,B2,_=views[j]
        assert tv(B,B2)==0
        assert tv(A,A2)==Fraction((i^j)&1,2)
        mass=Fraction()
        for (U,V,t,pad,dummy),freq in T.items():
            a=U[1]^(X&1)
            old=compatible(U,i)
            new=compatible(U,j)
            # The client draws the old tape conditional on *both* transcripts.
            # Here this leaves all compatible dummy values with equal mass.
            assert all(T[U,V,t,pad,d]==freq for d in old)
            keep=min(1,Fraction(len(new),len(old)))
            mass+=keep*Fraction(freq,256)
            for d in new:
                Up,Vp,out=run(X,j,pad,d,a,t)
                assert Up==U and out==(X>>j)&1
                diff=(1<<i)^(1<<j)
                assert (Vp[0],Vp[2]) == (V[0]^diff,V[2]^diff)
                matches+=1
        assert mass==1-tv(A,A2)
        worst=max(worst,1-mass)
print("true anchors",cases,"matched continuations",matches)
print("worst first TV = thinning loss",worst,"second TV = error = 0")
# Why not choose each of the two pairings separately?
X=0
Ua,Va,_=run(X,0,0,0,0,0)
Ub,Vb,_=run(X,1,0,3,0,0)
Uc,Vc,_=run(X,1,3,3,0,0)
assert Ua==Ub and Va!=Vb and Va==Vc and Ua!=Uc
assert not any(run(X,1,p,d,a,t)[:2]==(Ua,Va) for p,d,a,t in product(range(16),range(4),range(2),range(2)))
print("two separate endpoint matches exist, a common exact match does not")
