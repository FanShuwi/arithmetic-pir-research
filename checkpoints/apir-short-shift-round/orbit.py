"""Exact finite tests for a homogeneous Walsh design of degree p."""
from pathlib import Path
from math import prod
from hashlib import sha256
from itertools import permutations, combinations, product
from functools import cache
from collections import Counter
def graphs(n,r,p,loop):
    assert p>n
    edges=[()]+list(combinations(range(n),2))
    if loop:edges += [(i,) for i in range(n)]
    nums={a:i for i,a in enumerate(edges)}
    @cache
    def lab(perm):
        return tuple(nums[tuple(sorted(perm[i] for i in a))] for a in edges)
    @cache
    def canon(e):
        adj=[[] for i in range(n)]
        mark=[0]*n
        for t in e:
            if t:
                E=edges[t]
                if len(E)==2:
                    i,j=E;adj[i].append(j);adj[j].append(i)
                else:mark[E[0]]+=1
        part=[0]*n
        while True:
            z=[(part[i],mark[i],tuple(sorted(part[j] for j in adj[i]))) for i in range(n)]
            d={k:j for j,k in enumerate(sorted(set(z)))}
            new=[d[k] for k in z]
            if new==part:break
            part=new
        gs=[[j for j in range(n) if part[j]==t] for t in sorted(set(part))]
        def plist(g):
            if all(sorted(adj[i])==sorted(adj[g[0]]) for i in g):return [g]
            return permutations(g)
        best=None
        for R in product(*(plist(g) for g in gs)):
            h=sum((list(u) for u in R),[])
            m=lab(tuple(h.index(j) for j in range(n)))
            T=tuple(sorted(m[k] for k in e))
            if best is None or best>T:best=T
        return best
    ebit=[sum(1<<i for i in a) for a in edges]
    def high(E):
        v=0
        for i in E:v ^= ebit[i]
        return v.bit_count()>=n-r
    # The exact minimum under the residual permutations is unnecessary.
    # Any invariant canonical representative in the orbit works.
    ag=[()]
    for q in range(1,p+1):
        ng=set()
        for E in ag:
            for i in range(len(edges)):
                T=tuple(sorted(E+(i,)))
                if q==p and not high(T):continue
                ng.add(canon(T))
        ag=sorted(ng)
    ids={}
    M=[[ids.setdefault(canon(E[:i]+E[i+1:]),len(ids)) for i in range(p)]
       for E in ag]
    print('n r p singletons',n,r,p,loop,'orbits',len(ag),'deleted orbits',len(ids),flush=True)
    if not loop:
        dual=Path(__file__).with_name('dual8.txt').read_text().strip()
        assert len(dual)==len(ids)
        a=[int(c,16) for c in dual]
        assert all(x<p for x in a)
        assert all(sum(a[i] for i in row)%p==1 for row in M)
        print('infeasible by dual, all',len(M),'equations, sha256',
              sha256(dual.encode()).hexdigest(),flush=True)
        return
    # Each unknown is the total mass in an orbit, in the prime field.
    piv={}
    for z,row in enumerate(M):
        eq=Counter(row)
        eq[-1]=1
        left={a:b%p for a,b in eq.items() if b%p};right={z:1}
        while left:
            j=max(left)
            if j==-1:
                inv=pow(left[-1],-1,p)
                weights={ag[i]:b*inv%p for i,b in right.items()}
                return expand(weights,p,n,lab,ebit)
            if j not in piv:
                inv=pow(left[j],-1,p)
                piv[j]=[{a:b*inv%p for a,b in t.items()} for t in (left,right)]
                break
            c=left[j]
            for v,y in zip((left,right),piv[j]):
                for h,b in y.items():
                    v[h]=(v.get(h,0)-c*b)%p
                    if not v[h]:del v[h]
    raise AssertionError("missing primal")

def expand(weights,p,n,lab,ebit):
    maps=[lab(g) for g in permutations(range(n))]
    out={}
    for E,a in weights.items():
        orb={tuple(sorted(ebit[m[j]] for j in E)) for m in maps}
        b=a*pow(len(orb),-1,p)%p
        assert b
        for T in orb:
            assert T not in out
            out[T]=b
    assert sum(out.values())%p==1
    # Ignore orbit classes and check every ordinary derivative coefficient.
    deriv=Counter()
    grouped=[]
    for E,a in sorted(out.items()):
        f=0
        for j,v in enumerate(E):
            f^=v
            deriv[E[:j]+E[j+1:]]+=a
        assert f.bit_count()>=n-2
        grouped.append((E,a,f))
    assert all(x%p==0 for x in deriv.values())
    print('primal orbits',len(weights),'monomials',len(out),'derivative words',len(deriv),
          'sha256',sha256(repr(grouped).encode()).hexdigest(),flush=True)
    return grouped

def chi(s,x):
    return (-1)**((s&x).bit_count())

def demonstration(P):
    n,p=6,7
    N=1<<n
    d=[i for i in range(N) if i.bit_count()<=2]
    # A dense database with no assumption on the values.
    db=[(i*i+(i^27)**3+1+(i>>2))%p for i in range(N)]
    wt=[pow(N,-1,p)*sum(chi(s,i)*v for i,v in enumerate(db))%p for s in range(N)]
    assert all(sum(b*chi(s,i) for s,b in enumerate(wt))%p==v for i,v in enumerate(db))
    x=51
    q={t:(2*t+t*t+3+(t>>1))%p for t in d}
    z={t:(q[t]+chi(t,x))%p for t in d}
    a=Counter();b=Counter()
    for s,c in enumerate(wt):
        if not c:continue
        tmp=Counter()
        for E,v,f in P:
            E1=tuple(t&s for t in E)
            tmp[E1]+=v
        for E,v in tmp.items():
            if not v%p:continue
            t=s
            for j in E:t^=j
            assert t in d
            a[t]+=c*v*prod(q[j] for j in E)
            b[t]+=c*v*prod(z[j] for j in E)
    A=sum(chi(t,x)*a[t] for t in d)%p
    B=sum(chi(t,x)*b[t] for t in d)%p
    assert (B-A)%p==db[x]
    m=len(d)
    print('N',N,'prime',p,'target',x,'dots',A,B,'record',db[x],
          'symbols per message',m,'dense bits',4*(p**m-1).bit_length(),
          'padded bits',4*m*(p-1).bit_length(),flush=True)

if __name__=='__main__':
    demonstration(graphs(6,2,7,1))
    graphs(8,2,11,0)
    print('PASS')
