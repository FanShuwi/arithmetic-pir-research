"""Reconstruct prime-five weights, check all marginals, and send two actual messages."""
from itertools import combinations, combinations_with_replacement, permutations
from functools import reduce
from operator import xor
from collections import Counter
from hashlib import sha256
from math import prod

def sx(t):
    return reduce(xor,t,0)

def act(perm,t):
    return tuple(sorted(perm[v] for v in t))

def pgroup(n,w,p):
    chunks=[]
    for a,b in [(0,w),(w,n)]:
        for j in range(a,b,p-1):
            chunks.append(tuple(permutations(range(j,min(b,j+p-1)))))
    from itertools import product
    out=[]
    for parts in product(*chunks):
        idx=sum(parts,())
        out.append(tuple(sum(1<<idx[j] for j in range(n) if x>>j&1)
                             for x in range(1<<n)))
    return out

def retained(t,p):
    return Counter(tuple(t[i] for i in S) for S in combinations(range(p), p-2))

def solve(n,k,p,w):
    d=[v for v in range(1<<n) if v.bit_count()<=k]; dset=set(d)
    s=(1<<w)-1; gp=pgroup(n,w,p)
    # unknown is total weight of an orbit
    piv={}
    seen=set()
    vi={}
    reps=[]
    def var(t):
        if t not in vi:
            for g in gp:vi[act(g,t)]=len(reps)
            reps.append(t)
        return vi[t]
    orbs=[]
    # Lower marginals of an orbit are uniform within each output orbit.
    # Their totals therefore suffice since |gp| is prime to p.
    def pivadd(row,recover):
        while row:
            i=min(row); a=row[i]
            if i not in piv:
                z=pow(a,-1,p)
                piv[i]=({t:b*z%p for t,b in row.items()},
                        {t:b*z%p for t,b in recover.items()})
                return False
            r,c=piv[i]
            for v,y in [(row,r),(recover,c)]:
                for j,b in y.items():
                    v[j]=(v.get(j,0)-a*b)%p
                    if not v[j]:del v[j]
        return True
    for sub in combinations_with_replacement(d,p-1):
        z=s^sx(sub)
        if z<sub[-1] or z not in dset:continue
        t=sub+(z,)
        if t in seen:continue
        orb=sorted(set(act(g,t) for g in gp))
        seen.update(orb)
        row=Counter({-1:1})
        for v,h in retained(t,p).items():row[var(v)]+=h
        pivadd({v:b%p for v,b in row.items() if b%p},{len(orbs):1})
        orbs.append(orb)
        rr={-1:1};c={}
        while rr:
            i=min(rr)
            if i not in piv:break
            a=rr[i]; r,cc=piv[i]
            for v,y in [(rr,r),(c,cc)]:
                for j,b in y.items():
                    v[j]=(v.get(j,0)-a*b)%p
                    if not v[j]:del v[j]
        if not rr:
            out={}
            for j,v in sorted(c.items()):
                for a in orbs[j]:out[a]=(-v*pow(len(orbs[j]),-1,p))%p
            print("SUCCESS",n,k,p,w,'seen',len(seen),'orbits',len(orbs),'rows',len(reps),'rank',len(piv),'used',len(c),len(out),flush=True)
            return out
    raise AssertionError("missing witness")

def check(P,s,p,d):
    # Every nontrivial mixed coefficient, with no symmetry reduction.
    co=Counter()
    for T,c in P.items():
        assert sx(T)==s and len(T)==p and set(T)<=set(d)
        for k in range(p-1):
            for J in combinations(range(p),k):
                co[tuple(T[i] for i in J)]+=c
    assert all(x%p==(J==()) for J,x in co.items())
    print('weight',s.bit_count(),'terms',len(P),'all marginal keys',len(co),
          'sha256',sha256(repr(sorted(P.items())).encode()).hexdigest())

def chi(t,x):
    return (-1)**((t&x).bit_count())

def mix(n,p,d):
    pol={}
    for w in range(n+1):
        s=(1<<w)-1
        P={(s,)*p:1} if s in d else solve(w,3,p,w)
        check(P,s,p,d)
        for t in range(1<<n):
            if t.bit_count()==w:
                bits=[i for i in range(n) if t>>i&1]
                g=[sum(1<<b for j,b in enumerate(bits) if a>>j&1)
                   for a in range(1<<w)]
                pol[t]={act(g,U):a for U,a in P.items()}
    return pol

# F25 has basis 1,i with i^2=2 over F5. Only base-field scalars are needed.
if __name__=='__main__':
    n=5
    p=5
    d=[v for v in range(1<<n) if v.bit_count()<=3]
    N=1<<n
    pol=mix(n,p,d)
    db=[((x*x+3*x+(x>>1)+3)%p,((x^13)**3+2*x+1)%p) for x in range(N)]
    def server(y,original):
        acc=[0,0]
        grad={j:[0,0] for j in d}
        for s,P in pol.items():
            ft=[pow(N,-1,p)*sum(db[x][k]*chi(s,x) for x in range(N))%p for k in (0,1)]
            for T,c in P.items():
                v=[y[t] for t in T]
                b=c*prod(v)
                for k in (0,1):
                    acc[k]+=ft[k]*b
                if original:
                    for i,j in enumerate(T):
                        z=c*prod(v[:i]+v[i+1:])
                        for k in (0,1):
                            grad[j][k]+=ft[k]*z
        if original:
            for k in (0,1):
                grad[0][k]+=acc[k]
            return {j:tuple(u%p for u in g) for j,g in grad.items()}
        return tuple(u%p for u in acc)
    
    for seed in range(3):
        y={t:(t*t+seed**2+(t>>(seed+1))+3*t*seed)%p for t in d}
        R=server(y,True)
        for x in range(N):
            Y={t:(y[t]+chi(t,x))%p for t in d}
            assert all((Y[t]-chi(t,x))%p==y[t] for t in d)
            L=server(Y,False)
            dot=tuple(sum(chi(t,x)*R[t][k] for t in d)%p for k in (0,1))
            val=tuple((L[k]-dot[k])%p for k in (0,1))
            assert val==db[x]
            if x==23 and seed==2:
                print('N',N,'x',x,'shifted scalar',L,'original dot',dot,'decoded',val)
    def width(z):
        return (p**z-1).bit_length()
    m=len(d)
    lens=[width(z) for z in (m,m,2,2*m)]
    words=2*((m+1)//2)+1+m
    print('F5 up/site',m,'F25 down',1,m,'raw bit lengths',lens,'sum',sum(lens),
          'padded words',words,'width',width(2),'bits',words*width(2))
    print('PASS formal identity for every mask and every address, 96 physical decodings')
