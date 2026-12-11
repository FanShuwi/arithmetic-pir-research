"""Smith calculations on integer menus and exact prime-by-prime shared flow repair."""
from functools import cache
from itertools import combinations
from math import gcd, lcm
from collections import Counter
from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp

def smith(M):
    return [x.to_Matrix() for x in smith_normal_decomp(DomainMatrix.from_Matrix(M).convert_to(ZZ))]

def sat(rows,N):
    if not rows:
        return []
    M=Matrix(rows)
    d,s,t=smith(M)
    assert s*M*t==d
    rank=sum(bool(d[j,j]) for j in range(min(d.shape)))
    return [tuple(int(q) for q in t.inv().row(j)) for j in range(rank)]

def stream(rows1,rows2,i,N):
    rows=rows1+rows2
    if not rows:return None
    M=Matrix(rows).T
    d,s,t=smith(M)
    e=Matrix([int(z==i) for z in range(N)])
    rhs=s*e
    rank=sum(bool(d[j,j]) for j in range(min(d.shape)))
    if any(rhs[j] for j in range(rank,N)):return None
    m=lcm(*(int(abs(d[j,j]))//gcd(int(d[j,j]),int(rhs[j])) for j in range(rank)))
    x=[0]*M.cols
    for j in range(rank):x[j]=int(m*rhs[j]//d[j,j])
    x=t*Matrix(x)
    assert M*x==m*e
    A=Matrix([0]*N)
    for j,v in enumerate(rows1): A+=x[j]*Matrix(v)
    return m,tuple(map(int,A)),tuple(map(int,m*e-A))

def rowmod(rows,p):
    B={}
    for v in rows:
        a=[int(x)%p for x in v]
        for i in sorted(B):
            t=a[i]
            a=[(x-t*y)%p for x,y in zip(a,B[i])]
        for i,x in enumerate(a):
            if x:
                B[i]=[(z*pow(x,-1,p))%p for z in a]
                break
    return B

def residual(v,B,p):
    a=[x%p for x in v]
    for j in sorted(B):
        t=a[j]
        a=[(x-t*y)%p for x,y in zip(a,B[j])]
    return tuple(a)

def partition(rows,p,N):
    H=rowmod(rows,p)
    basis=[tuple(int(i==j) for i in range(N)) for j in range(N+1)]
    bins={}
    for j,e in enumerate(basis):
        bins.setdefault(residual(e,H,p),[]).append(j)
    classes=list(bins.values())
    swaps=[]
    for C in classes:
        for j in C[1:]:
            swaps.append(tuple(x-y for x,y in zip(basis[j],basis[C[0]])))
    assert len(swaps)<=len(H)
    return classes,swaps

def flow(L,R,a,p):
    N=len(a);cols=list(range(N+1))
    vals=[x%p for x in a]+[(-sum(a))%p]
    if any(sum(vals[z] for z in C)%p for C in L+R):return None
    side1={z:j for j,C in enumerate(L) for z in C}
    side2={z:len(L)+j for j,C in enumerate(R) for z in C}
    v=len(L)+len(R)
    adj=[[] for _ in range(v)]
    for z in cols:
        i,j=side1[z],side2[z]
        adj[i].append((j,z,1));adj[j].append((i,z,-1))
    imbalance=[sum(sign*vals[z] for _,z,sign in A) for A in adj]
    seen=set()
    for u in range(v):
        if u in seen:continue
        seen.add(u);order=[u];parents={}
        for x in order:
            for y,z,sgn in adj[x]:
                if y not in seen:
                    parents[y]=(x,z,sgn);order.append(y);seen.add(y)
        for y in reversed(order[1:]):
            x,z,sgn=parents[y]
            add=imbalance[y]*sgn
            assert add%p==0
            vals[z]+=add;imbalance[x]+=imbalance[y];imbalance[y]=0
        assert imbalance[u]==0
    assert all(sum(vals[z] for z in C)==0 for C in L+R)
    assert all((u-v)%p==0 for u,v in zip(vals,a))
    return tuple(vals[:N])

def signedsquare():
    L=sat([(1,-1,0,0),(0,0,1,-1)],4)
    R=sat([(1,0,-1,0),(0,1,0,1)],4)
    P,ls=partition(L,2,4);Q,rs=partition(R,2,4)
    assert all(len(set(C)&set(D))<=1 for C in P for D in Q)
    for i in range(4):
        m,a,b=stream(L,R,i,4)
        assert m==2 and all(x%2 for x in a)
        h=flow(P,Q,a,2); assert h
        for j in range(4):assert (a[j]-h[j])%2==0 and (b[j]+h[j])%2==0
        assert stream(sat(L+ls,4),sat(R+rs,4),i,4)[0]==1
    print('Signed square: all 4 targets have Smith order 2 then 1; every residual is (1,1,1,1) mod two, and the two partitions have no common pair.')

def native2():
    N=4
    def q(b):
        return tuple(sum(1 for z in range(N) if b>>z&1 and (j==0 or ((z>>(j-1)//2)&1)==(j-1)%2)) %3 for j in range(5))
    @cache
    def bank(t):
        rows=[[0]*4 for _ in range(5)]
        for z in range(4):
            c,d=1+(z&1),3+((z>>1)&1)
            v=(2*t[0]-t[c]-t[d])%3
            rows[0][z]=(t[0]-2*v)%3
            rows[c][z]=v;rows[d][z]=v
        return sat(rows,4)
    result=Counter()
    for b in range(16):
        for i in range(4):
            tl,tr=q(b),q(b^1<<i)
            L,R=bank(tl),bank(tr)
            sol=stream(L,R,i,4)
            if sol is None: result[('rational obstruction',)]+=1;continue
            m,a,bb=sol
            if m==1:result[(1,)]+=1;continue
            P,dl=partition(L,2,4);Q,dr=partition(R,2,4)
            h=flow(P,Q,a,2)
            after=stream(sat(L+dl,N),sat(R+dr,N),i,N)
            result[(m,h is not None,after[0])]+=1
    print('Original two-input local integer representatives, actual full support 16 seeds x 4 targets; saturated edge results:',dict(result))
if __name__=='__main__':
    signedsquare();native2()
