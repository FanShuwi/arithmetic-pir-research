"""Build one public generator from a tuple, including mixed subfields.
The protocol algorithm calls only add, mul, equality, prime, and degree tests.
Small-field indexing and exhaustive loops below belong to the independent check.
"""
from math import lcm
from itertools import product
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"apir-two-front-round"/"upper"))
from check import K


class Binary:
    p=2
    def __init__(self,d,poly):
        self.size=1<<d
        self.poly=self.size+poly
        assert len({self.power(2,i) for i in range(self.size-1)})==self.size-1 and self.power(2,self.size-1)==1
    def add(self,*xs):
        z=0
        for x in xs:z^=x
        return z
    @lru_cache(2**16)
    def mul(self,a,b):
        ans=0
        while b:
            if b&1:ans^=a
            b>>=1
            a<<=1
            if a>=self.size:a^=self.poly
        return ans
    @lru_cache(2**16)
    def power(self,a,n):
        x=1
        while n:
            if n%2:x=self.mul(a,x)
            a=self.mul(a,a)
            n//=2
        return x


def prime_powers(n):
    for l in range(2,n+1):
        if n%l==0:
            r=1
            while n%l==0:n//=l;r*=l
            yield l,r


@lru_cache(None)
def degree(F,a,limit):
    y=a
    for j in range(1,limit+1):
        y=F.power(y,F.p)
        if y==a:return j
    return limit+1


def primitive(F,X,D):
    if D==1:return 1,()
    d=1
    history=[]
    for x in X:
        l=degree(F,x,D-1)
        if l==D:return x,()
        history.append((x,l))
        d=lcm(d,l)
        if d>=D:break
    if d<D:return None,()
    assert d<D*D
    g=0; terms=[]
    for pwr_base,r in prime_powers(d):
        x,h=next((x,h) for x,h in history if h%r==0)
        # Relative traces of the actual power basis. Trace(1) alone
        # or even Trace(x) need not produce a generator.
        for j in range(h):
            t=F.add(*(F.power(x,j*F.p**(k*r)) for k in range(h//r)))
            if F.power(t,F.p**(r//pwr_base))!=t:
                assert degree(F,t,d)==r
                g=F.add(g,t)
                terms.append((r,j))
                break
        else:raise AssertionError((r,d))
    assert degree(F,g,d)==d
    return g,tuple(terms)


def merge_test(F,e,D):
    bydeg={}
    for x in range(F.size):
        d=degree(F,x,e)
        assert d<=e and e%d==0
        bydeg.setdefault(d,[]).append(x)
    low=[x for d,row in bydeg.items() if d<D for x in row]
    both=miss=later=0
    witness=None
    for x,y in product(low,repeat=2):
        z,tag=primitive(F,[x,y],D)
        a,b=degree(F,x,e),degree(F,y,e)
        assert (z is not None)==(lcm(a,b)>=D)
        if z is None:
            miss+=1
            continue
        both+=1
        assert degree(F,z,e)==lcm(a,b)
        if any(j>1 for r,j in tag):
            later+=1
            witness=witness or (a,b,x,y,tag,z)
    print('p,e,D, pairs rescued, pairs actually bad, higher trace powers needed',
          F.p,e,D,both,miss,later)
    if witness:print('example degrees / inputs / (piece,power) / generator',witness)
    if e==12:assert both and later
    for x in range(F.size):
        z,_=primitive(F,[x],D)
        assert (z is not None)==(degree(F,x,e)>=D)


def main():
    merge_test(Binary(6,3),6,4)
    merge_test(Binary(12,0x53),12,7)
    # Pick an F3 irreducible sextic by the Frobenius test.
    for cs in product(range(3),repeat=6):
        if not cs[0]:continue
        F=K(3,cs)
        if F.power(3,3**6)==3 and all(F.power(3,3**d)!=3 for d in (2,3)):
            print('ternary monic polynomial, ascending non-leading coefficients',cs)
            merge_test(F,6,4)
            break
    else:raise AssertionError


if __name__=='__main__':main()
