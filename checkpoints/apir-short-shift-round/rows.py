"""Deletion weights, direct Fourier interpolation and a two-sided prime-five step."""
from collections import Counter
from itertools import product,combinations
from operator import xor
from functools import reduce
from math import prod

def chi(x,y):
    return (-1)**((x&y).bit_count())

def inv_fourier(a):
    n=len(a)
    b=a[:];j=1
    while j<n:
        for i in range(n):
            if i&j==0:
                t=b[i]+b[i+j];b[i+j]=b[i]-b[i+j];b[i]=t
        j*=2
    return b

def check(table,s,w,d,p,loss,path):
    for j in range(d):
        m=Counter()
        for a,b in table.items():
            m[a[:j]+a[j+1:]]+=b
        assert all(v%p==int(u==(0,)*(d-1)) for u,v in m.items())
        assert m.get((0,)*(d-1),0)%p==1
    assert all((s^reduce(xor,a,0)).bit_count()<=loss for a in table)
    if path:
        assert all(sum(z.bit_count() for z in a)==reduce(xor,a,0).bit_count() for a in table)
    print('tree' if path else 'Fourier','width',w,'rows',d,'prime',p,
          'terms',len(table),'max missing',max((s^reduce(xor,a,0)).bit_count() for a in table))

def by_list(w,d,s,p):
    n=1<<w;loss=d.bit_length()-1
    vals=[0]*n**d
    for tail in product(range(n),repeat=d-1):
        c=(0,)+tail
        # solve by characters of Hamming weight <= loss
        h=[v for v in range(n) if v.bit_count()<=loss]
        eq={};z=sorted(set(c))
        for t in z:
            a=[chi(t,i)%p for i in h]+[chi(t,s)%p]
            for i in sorted(eq):
                a=[(x-a[i]*y)%p for x,y in zip(a,eq[i])]
            j=next(i for i,x in enumerate(a) if x)
            assert j<len(h)
            eq[j]=[x*pow(a[j],-1,p)%p for x in a]
        sol=[0]*len(h)
        for j in sorted(eq,reverse=True):
            sol[j]=(eq[j][-1]-sum(b*x for b,x in zip(eq[j],sol)))%p
        for u in range(n):
            idx=sum((t^u)<<(j*w) for j,t in enumerate(c))
            vals[idx]=chi(u,s)*sum(b*chi(u,t) for t,b in zip(h,sol))%p
            if u in z:assert vals[idx]==1
    return {tuple((i>>(j*w))%(1<<w) for j in range(d)):v*pow(n**d,-1,p)%p
            for i,v in enumerate(inv_fourier(vals)) if v%p}

def tree(s,d):
    if d==1 or s==0:return {(s,)*d:1}
    t=Counter()
    a=0
    for j in range(s.bit_length()):
        if not (s>>j&1):continue
        prev=a
        a^=1<<j
        for u,c in [(prev,1)]+([(a,-1)] if a!=s else []):
            for x,v in tree(u,d//2).items():
                for y,b in tree(a^s,d-d//2).items():
                    t[x+y]+=c*v*b
    return {a:b for a,b in t.items() if b}


from odd import solve

def check_lift():
    w=5;s=(1<<w)-1;D=2;p=5
    d=[j for j in range(1<<w) if j.bit_count()<=3]
    z4=solve(4,3,5,4);z5=solve(5,3,5,5)
    W=tree(s,D)
    def decode(x,y,t):
        if t in d:return chi(x,t)*y[t]%p
        B=[1<<j for j in range(w) if t>>j&1]
        H={i:sum(v for j,v in enumerate(B) if i>>j&1) for i in range(1<<len(B))}
        val=0
        for A,c in (z4 if len(B)==4 else z5).items():
            L=[H[j] for j in A]
            v=[y[i] for i in L]
            val+=c*(prod(v)-y[0]*sum(chi(x,i)*prod(v[:j]+v[j+1:]) for j,i in enumerate(L)))
        return chi(t,x)*val%p
    def solve_at(x,Y):
        return chi(s,x)*sum(b*decode(x,Y[0],a)*decode(x,Y[1],c)
                            for (a,c),b in W.items())%p
    y=[{t:(j*(t^3)+(t+1)**2+3*j+2)%p for t in d} for j in range(D)]
    ntest=0
    for x in range(1<<w):
        ref=solve_at(x,y)
        for c in range(p):
            u=(c,(3*c+2)%p)
            q=[{t:(r[t]+b*chi(x,t))%p for t in d} for b,r in zip(u,y)]
            other=solve_at(x,q)
            assert (other-ref)%p==chi(x,s)*((y[0][0]+u[0])*(y[1][0]+u[1])
                                            -y[0][0]*y[1][0])%p
            ntest+=1
    print('joint difference checks',ntest)

for w,d,p in [(3,3,3),(3,4,5),(4,3,7),(2,6,3)]:
    s=(1<<w)-1
    check(by_list(w,d,s,p),s,w,d,p,d.bit_length()-1,False)
for w,d in [(8,4),(5,2),(4,6)]:
    s=(1<<w)-1
    check(tree(s,d),s,w,d,5,d-1,True)
check_lift()
print('PASS')
