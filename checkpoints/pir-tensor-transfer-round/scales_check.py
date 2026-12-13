"""Exact finite part of SCALES, plus rigorous elementary integral checks."""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod


def moments(k):
    # Coefficients multiplied by two.  Sum over a complete character group
    # reduces to integer cyclic autocorrelation of this zero-padded list.
    seq=[1]+[2]*k+[1]+[0]*k
    n=len(seq)
    num=[sum(a*seq[(l+d)%n] for l,a in enumerate(seq)) for d in range(n)]
    assert num[0]==4*k+2 and n==2*k+2
    assert all((2*k+1)*(F(num[d],num[0])-1)==1-2*d
               for d in range(1,k+1))
    # At order k+1 there is a wrap. Do not use that moment.
    assert (2*k+1)*(F(num[k+1],num[0])-1)!=1-2*(k+1)
    return num


def characters(k):
    # Independent signs realizing a product of complex numbers.
    # Test all components, including the client, on Gaussian integers.
    z=[(2*j-3,4-j) for j in range(k+1)]
    re,im=1,0
    for a,b in z:re,im=a*re-b*im,a*im+b*re
    w=[v for v in product([0,1],repeat=k+1) if not sum(v)%2]
    assert len(w)==2**k
    assert re==sum((-1)**(sum(v)//2)*prod(a[t] for a,t in zip(z,v)) for v in w)
    # Check local rounding probabilities for the two components
    # of every selected number, including negative values.
    for j,a in enumerate(z):
        for t in (0,1):
            p=(1+F(a[t],2*k+5))/2
            assert 0<=p<=1 and 2*p-1==F(a[t],2*k+5)
    return re


def heights(k,num):
    # For each word/site tuple, integrate the intersection, union and
    # phase compensation over the exact subdivision by acceptance heights.
    laws=[[F(w,12) for w in u] for u in [
        (12,0,0,0),(1,2,4,5),(2,1,4,5),(3,3,3,3),(0,4,8,0)]]
    count=distinct=0
    for q in product(laws,repeat=k):
        U=I=correction=F(0)
        for y in range(4):
            heights=[p[y] for p in q]
            t=sorted(set([F(0),F(1)]+heights))
            for u,v in zip(t,t[1:]):
                d=sum(h>=v for h in heights)
                U+=(v-u)*int(d>0)
                I+=(v-u)*int(d==k)
                correction+=(v-u)*(2*k+1)*(F(num[d],num[0])-1)
        assert U==sum(map(max,zip(*q)))
        assert I==sum(map(min,zip(*q)))
        assert -U+correction==-2*k
        assert 0<=I<=1 and 1<=U<=k
        distinct+=int(len(set(tuple(t) for t in q))>1 and I>0)
        count+=1
    print('roles',k,'tested unions',count,'unequal with overlap',distinct,
          'net exponent',-2*k)


def triangular():
    # Test the integral for m/t0=e^q via rational enclosures.
    # On [-2,-1] the antiderivative is exp(s)(s+1); on [-1,0]
    # it is exp(s)(1-s).  Include both endpoints and both plateaux.
    def exp(s):
        z=sum(F(s**j,factorial(j)) for j in range(48))
        r=F(abs(s)**48,factorial(48))
        return (z,z+r)
    e=exp(-1)
    e2=exp(-2)
    bounds=[]
    for i in range(-12,6):
        u=F(i,4)
        if u<=-2:b=(F(0),F(0))
        elif u<=-1:
            r,t=exp(u)
            b=(e2[0]+t*(1+u),e2[1]+r*(1+u))
        else:
            u=min(u,F(0))
            r,t=exp(u)
            b=(e2[0]+r*(1-u)-2*e[1],e2[1]+t*(1-u)-2*e[0])
        bounds.append(b)
    assert all(a[1]<=b[0] or a==b for a,b in zip(bounds,bounds[1:]))
    assert bounds[0]==(0,0)
    assert all(b==bounds[-1] for b in bounds[12:])
    lo,hi=bounds[-1]
    assert hi-lo<F(1,10**44)
    assert lo<=(1-e[1])**2 and hi>=(1-e[0])**2
    assert F(3995,10000)<lo<hi<F(3996,10000)
    print('relative threshold cutoffs',len(bounds),'full integral in (0.3995,0.3996)')


if __name__=='__main__':
    for k in range(2,10):
        m=moments(k)
        print('roles',k,'integer moments',m[:k+1],'real projection',characters(k))
        if k<=5:heights(k,m)
    triangular()
