"""MELLIN. Exhaustive small carry counts and direct field checks. No external packages."""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import log2

def parameters(h):
    # positive rational left and right weights
    D=h*h+h+1
    return F(1,D),F(h*h,D)

def exact_bound(n,h):
    X,Y=parameters(h)
    c=X*Y**h
    return ((1+c)**n-c**n)/(1+(X+Y)**n)

def matrices(n,x,y,k):
    a,b,c,d=1,0,0,1
    for j in range(n):
        if k>>j&1:
            a,b,c,d=a*(x+y)+b,b*x*y,c*(x+y)+d,d*x*y
        else:
            a,b,c,d=a,a*x*y+b*(x+y),c,c*x*y+d*(x+y)
    return a+d

def carries():
    count=weights=0
    for h in (1,2,4):
        x,y=parameters(h)
        for n in range(2,10):
            M=(1<<n)-1
            xs=[x**k.bit_count() for k in range(M+1)]
            ys=[y**k.bit_count() for k in range(M+1)]
            t=[(x*y**h)**k.bit_count() for k in range(M+1)]
            for k in range(M):
                # Pairs of canonical nonnegative residues
                exact=sum(xs[a]*ys[(k-a)%M] for a in range(M))
                bound=matrices(n,x,y,k)
                weak=sum(t[a] for a in range(M) if ((k-a)%M).bit_count()<=h*a.bit_count())
                assert weak<=exact<=bound<=1+(x+y)**n
                # For nonzero k the trace also counts all-ones operands.
                # For k=0 it omits (M,M) and counts (0,0),(0,M),(M,0).
                assert bound==exact+xs[M]*ys[k]+xs[k]*ys[M]
                count+=1
                weights+=M
    print('carry intervals checked',count,'ordered canonical pairs',weights)
    for h in (1,2,4):
        numbers=[exact_bound(n,h) for n in (64,128,256,1024)]
        print('h',h,'ceilings n=64,128,256,1024',[-(-v.numerator//v.denominator) for v in numbers])

irr=[0,3,7,11,19,37,67,131,285,529,1033,2053,4179]
class Field:
    def __init__(self,n):
        self.n=n;self.q=1<<n;self.m=self.q-1
        self.powers=[[1] for _ in range(self.q)]
        for z,row in enumerate(self.powers):
            for _ in range(self.m):
                row.append(self.mul(z,row[-1]))
        assert all(self.powers[z][-1]==int(z>0) for z in range(self.q))
    def mul(self,x,y):
        r=0
        while y:
            if y&1:r^=x
            y>>=1
            x<<=1
            if x&self.q:x^=irr[self.n]
        return r
    def power(self,x,e):
        return self.powers[x][e%self.m] if x else int(e==0)

def xor(values):
    z=0
    for x in values:z^=x
    return z

def permutation(n,d,rng):
    # elementary shears, then optionally an additional quadratic shear
    values=list(range(1<<n))
    for mode in (0,1):
        for _ in range(3*n):
            i,j=rng.sample(range(n),2)
            values=[v^(((v>>i)&1)<<j) for v in values]
        if mode==0 and d==2:
            values=[v^(4*int(v&3==3)) for v in values]
    assert sorted(values)==list(range(1<<n)) and values[0]==0
    return values

def direct():
    rng=Random(897)
    cases=checks=0
    for n,d in product(range(3,10),(1,2)):
        K=Field(n)
        m=K.m
        for _ in range(16):
            maps=[permutation(n,d,rng) for _ in (0,1)]
            # Using a single nonlinear permutation opposite the identity.
            if d==2:maps[0]=list(range(K.q))
            # Pick a witness then take all allowed characters.
            a=rng.randrange(1,m)
            w=[K.mul(K.power(maps[0][z],a),K.power(maps[1][z],a)) for z in range(1,K.q)]
            assert all(w)
            for p in maps:
                for b in range(m):
                    if ((-b-a)%m).bit_count()<=d*a.bit_count():continue
                    assert xor(K.mul(w[z-1],K.power(p[z],b)) for z in range(1,K.q))==0
                    checks+=1
            cases+=1
    print('field checks of nonzero witnesses',cases,'vanishing character sums',checks)
    assert checks>1000

def projective():
    rng=Random(610)
    cases=checks=0
    for n,b in ((4,2),(6,2),(6,3),(8,4),(9,3)):
        K=Field(n)
        M=K.m
        Q=1<<b
        D=n//b
        scalars=[z for z in range(1,K.q) if K.power(z,Q)==z]
        points=[z for z in range(1,K.q) if z==min(K.mul(r,z) for r in scalars)]
        assert len(points)==M//(Q-1)
        def linear():
            while True:
                coeffs=[rng.randrange(K.q) for _ in range(D)]
                p=[xor(K.mul(v,K.power(z,Q**i)) for i,v in enumerate(coeffs)) for z in range(K.q)]
                if len(set(p))==K.q:return p
        for _ in range(30):
            maps=[linear(),linear()]
            k=[sum(1<<(j+b*rng.randrange(D)) for j in range(i,b,2)) for i in (0,1)]
            w=[K.mul(K.power(maps[0][z],k[0]),K.power(maps[1][z],k[1])) for z in points]
            assert all(w)
            for pi,a in zip(maps,k):
                for e in range(0,M,Q-1):
                    if e and ((M-e).bit_count()==b and ((M-e)&a)==a):continue
                    assert xor(K.mul(v,K.power(pi[z],e)) for v,z in zip(w,points))==0
                    checks+=1
            cases+=1
    print('projective witnesses',cases,'vanishing character sums',checks)

if __name__=='__main__':
    carries()
    direct()
    projective()
