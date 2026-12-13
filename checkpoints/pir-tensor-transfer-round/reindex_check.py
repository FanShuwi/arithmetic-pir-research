"""Exact interaction, word-dependent renaming and independently split sites for REINDEX."""
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product

n=6
V=range(8)
words=range(64)
def setup(x):
    p,y=x&7,x>>3
    w=(p^y)&1
    for j in (1,2):
        w|=(((p>>j)^(y>>((j+(w&1))%3)))&1)<<j
    return w,y

def coord(w,i):
    return (i-3 if i>=3 else 0 if i==0 else (i+(w&1))%3)

def parity(s,y): return (s&y).bit_count()&1

def traffic(x,i,random):
    w,y=setup(x)
    coins=range(1+random)
    for s,z,l in product(V,coins,coins):
        u=s^z
        t=u^(1<<coord(w,i))
        r=t^w^(l<<1)
        A=(w,z,s,parity(u,y))
        B=(l,r,parity(r^w^(l<<1),y))
        yield A,B

def signed(i,A,B):
    w,z,s,a=A
    l,r,b=B
    ok=(s^z^r^w^(l<<1))==(1<<coord(w,i))
    val=(a^b)^(((w>>i)&1) if i<3 else 0)
    return (1-2*val if ok else 0)

def site(x,a,role,kind):
    w,_=setup(x)
    if role==0:
        s=a[2] if kind=='raw' else a[2]^a[1]
    else:
        s=a[1] if kind=='raw' else a[1]^w^(a[0]<<1)
    if kind=='split':
        return ((s,F(1,2)),(s^4,F(1,2)))
    return ((s,F(1)),)

def verify(random,kind):
    p=F(1,8*(1+random)) # transcript marginals at fixed word
    transition=F(1,8*(1+random)**2)
    P=defaultdict(Counter)
    runs=0
    for x in words:
        first,second=None,None
        for i in range(n):
            edges=list(traffic(x,i,random))
            ca=Counter(a for a,b in edges)
            cb=Counter(b for a,b in edges)
            if i==0: first,second=ca,cb
            assert ca==first and cb==second
            assert all(count*transition==p for count in list(ca.values())+list(cb.values()))
            sm,tm=Counter(),Counter()
            for A,B in edges:
                runs+=1
                assert signed(i,A,B)==1-2*((x>>i)&1)
                for (s,u),(t,v) in product(site(x,A,0,kind),site(x,B,1,kind)):
                    P[i][s,t]+=transition*u*v/64
                    sm[s]+=transition*u*v
                    tm[t]+=transition*u*v
            assert list(sm.values())==list(tm.values())==[F(1,8)]*8
            # Cartesian pairs not on the path must be killed by the public user test.
            assert {(a,b) for a,b in product(ca,cb) if signed(i,a,b)}==set(edges)
    hist=Counter()
    inv=0
    for i in range(n):
        for s,t in P[i]:
            # W(s,t)=8 Pr[S=s,T=t|i] since the two sites are uniform.
            W=8*P[i][s,t]
            Z=transition*F(1,8)/(p*p*W)
            hist[Z]+=P[i][s,t]/n
            inv+=P[i][s,t]/(n*Z)
    assert sum(hist.values())==1 and inv<=1
    D=max(hist)
    if kind=='raw': assert min(hist)>=4
    if kind=='aligned': assert D==2
    # w = t_A sqrt(rho)/p = sqrt(8). Independently bracket by 2 and 4.
    # For each outcome check expected cap via arithmetic in Q(sqrt 2).
    def mul(a,b):
        c,d=a
        e,f=b
        return (c*e+2*d*f,c*f+d*e)
    choices={2:(2,-1),4:(-1,1)}
    for i in range(n):
        for s,t in P[i]:
            W=8*P[i][s,t]
            avg=[F(),F()]
            for a,b in product(choices,repeat=2):
                wt=mul(choices[a],choices[b])
                coefficient=min(W,F(a*b,8)/(4*D))
                assert coefficient==F(a*b,8)/(4*D)
                for d in (0,1):
                    avg[d]+=wt[d]*coefficient
            assert avg==[1/(4*D),0]
            assert avg[0]*p**2*8==transition/(4*D)
    print('coins',random,'sites',kind,'paths',runs,'law of Z',
          [(str(z),str(hist[z])) for z in sorted(hist)],'mean reciprocal',inv)

if __name__=='__main__':
    assert len(set(map(setup,words)))==64
    for random in (False,True):
        for kind in ('raw','aligned','split'): verify(random,kind)
