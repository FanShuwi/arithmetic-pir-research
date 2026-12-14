"""Exact small checks for the checksum, changes of basis and prefix ranks."""
from itertools import combinations, product
from random import Random
from functools import reduce
from operator import xor

def total(v):
    return reduce(xor,v,0)

def dot(x,y):
    return (x&y).bit_count()&1

def apply(rows,x):
    return sum(dot(z,x)<<j for j,z in enumerate(rows))

def combine(rows,c):
    return total(r for j,r in enumerate(rows) if c>>j&1)

def solve(rows,t):
    # Coefficient solution and a basis of the whole ambiguity space.
    piv={}
    ker=[]
    for j,r in enumerate(rows):
        c=1<<j
        while r:
            i=r.bit_length()-1
            if i not in piv:
                piv[i]=r,c
                break
            r^=piv[i][0]
            c^=piv[i][1]
        if r==0: ker.append(c)
    x=0
    while t:
        i=t.bit_length()-1
        if i not in piv:return None,ker
        t^=piv[i][0]
        x^=piv[i][1]
    return x,ker

def rank(rows):return len(rows)-len(solve(rows,0)[1])

def arithmetic():
    n=0
    for a,v,h in product(product((0,1),repeat=2),repeat=3):
        for j in product(range(-2,3),repeat=2):
            target=sum(x*z for x,z in zip(v,j))
            l=27+sum(x*z for x,z in zip(a,j))
            r=27+sum((x^y)*z for x,y,z in zip(a,v,j))
            assert r-l+sum(x*y*2*z for x,y,z in zip(a,v,j))==target
            l=27+sum(x*z for x,z in zip(h,j))
            r=27+sum((x+y)*z for x,y,z in zip(h,v,j))
            assert r-l==target
            n+=1
    print("integer correction pairs:",n)

def lift():
    rng=Random(107331)
    # Three one-hot blocks encode the eight labels including 0.
    b,p,k=6,6,3
    s=2*b+p+1
    block=35
    K=block*k
    N=K+2
    mask=(1<<K)-1
    labels=range(8)
    pr=lambda x:x&mask
    T=[sum((i>>j&1==bit)<<i for i in range(N)) for j in range(k) for bit in (0,1)]
    cuts=[((1<<block)-1)<<(j*block) for j in range(k)]
    tested=solutions=without=0
    for it in range(16):
        u=rng.getrandbits(N)
        hidden=1<<K
        U=[u,hidden,rng.getrandbits(N)]
        V=[[u^(1<<i),hidden,rng.getrandbits(N)] for i in labels]
        while True:
            H=[rng.getrandbits(N) for _ in range(p)]
            if all(rank([apply(H,z) for z in U+v])==rank(U+v) for v in V):break
        while True:
            R=[rng.getrandbits(N) for _ in range(s)]
            if all(rank([z&cut for z in U+v+R])==s+rank([z&cut for z in U+v])
                   for v in V for cut in cuts):break
        R0,R1,Rc,Rs=R[:b],R[b:2*b],R[2*b:2*b+p],R[-1]
        h=rng.randrange(1<<p)
        def change(z):
            t=apply(T,z)
            return z^combine(R0,t)^combine(R1,t)^combine(Rc,apply(H,z))
        lrows=[change(z) for z in U]+R0+[Rs^combine(Rc,h)]
        def read(c):
            return (c>>len(U))&((1<<b)-1)
        sample=[]
        for i,v in enumerate(V):
            target=1<<i
            right=h^apply(H,target)
            rrows=[change(z) for z in v]+R1+[Rs^combine(Rc,right)]
            rows=list(map(pr,lrows+rrows))
            c,ker=solve(rows,target)
            assert c is not None
            left=None
            for j in range(1<<len(ker)):
                coef=c^combine(ker,j)
                cl=coef&((1<<len(lrows))-1)
                cr=coef>>len(lrows)
                raw=combine(U,cl)^combine(v,cr)
                assert raw==target
                assert cl>>(len(lrows)-1)==cr>>(len(rrows)-1)==1
                assert read(cl)==read(cr)==apply(T,target)
                lc=pr(combine(lrows,cl))
                assert lc^pr(combine(rrows,cr))==target
                for cut in cuts:
                    # Read the two coefficient blocks in duplicate disjoint coordinates.
                    sol,_=solve([z&cut for z in U+R],lc&cut)
                    assert sol is not None
                    assert read(sol)^read(sol>>b)==apply(T,target)
                left=lc
                solutions+=1
            sample.append(left)
            tested+=1
            # Dropping the checksum and its change term allows the hidden lift.
            def old(z):
                tag=apply(T,z)
                return z^combine(R0,tag)^combine(R1,tag)
            alt=target^hidden
            tag=apply(T,alt)
            assert tag != apply(T,target)
            assert pr(old(u)^old(u^target)^old(hidden)^combine(R0,tag)^combine(R1,tag))==target
            without+=1
        # Project actual coordinates to three separate copies of T and check products.
        for j in range(1,k+1):
            projected=[]
            for val in sample:
                prefix=[1]
                for cut in cuts[:j]:
                    c,_=solve([z&cut for z in U+R],val&cut)
                    tag=read(c)^read(c>>b)
                    prefix=[x*((tag>>(2*(len(prefix).bit_length()-1)+t))&1) for x in prefix for t in (0,1)]
                projected.append(sum(x<<f for f,x in enumerate(prefix)))
            assert rank(projected)==2**j
    print("projected edges:",tested,"all decompositions:",solutions,
          "unlocked alternative lifts:",without)
    print("ranks of disjoint-block prefix projections: 2 4 8")

def collision():
    # Multiplication in F_16 by a uniform bit vector, 0 replaced by 1.
    def mul(a,b):
        c=0
        while b:
            if b&1:c^=a
            a<<=1
            if a&16:a^=19
            b>>=1
        return c
    for j in range(1,5):
        mod=(1<<j)-1
        for x,y in combinations(range(16),2):
            hits=sum((mul(a or 1,x)&mod)==(mul(a or 1,y)&mod) for a in range(16))
            assert hits*(1<<j)<=32
            if j==4: assert hits==0
    print("prefix collision tests:",4*120)

if __name__=="__main__":
    arithmetic()
    lift()
    collision()
