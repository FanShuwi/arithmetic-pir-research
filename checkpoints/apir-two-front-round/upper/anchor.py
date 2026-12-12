"""Exact tests of the one-zero-reply sampler. Aggregate deterministic slot intervals."""
from collections import Counter
from math import prod,lcm
from itertools import product


def dyadic(n):
    return 1 << (n-1).bit_length()


def graph(N,p):
    E=list(product(range(p),repeat=N))
    M=len(E);H=dyadic(2*N*M**2)
    K,D=divmod(H,M)
    assert (N-1)*D<K
    # raw r on the right, r+unit_i on the left; raw zero is an anchor.
    def pairs(i):
        out=[]
        for r in E:
            l=tuple((x+(i==j))%p for j,x in enumerate(r))
            assert all((x-y)%p==(j==i) for j,(x,y) in enumerate(zip(l,r)))
            if any(r):
                out.append((l,r,K,False))
            else:
                assert l==tuple(int(i==j) for j in range(N))
                out.extend((l,('tag',j),D,False) for j in range(N) if j!=i)
                out.append((l,r,K-(N-1)*D-1,False))
                out.append((l,r,1,True))
        out.append((('dummy',),('tag',i),D,False))
        return out
    tables=[pairs(i) for i in range(N)]
    def marg(P):
        c=[Counter(),Counter()]
        for l,r,k,a in P:
            c[0][l]+=k;c[1][r]+=k
        assert all(x.total()==H for x in c)
        return c
    assert all(marg(T)==marg(tables[0]) for T in tables)
    print('dyadic directional: N p M H K D',N,p,M,H,K,D)
    return tables,H


def check(N,p,Q,E,r=None):
    tables,F=graph(N,p)
    M={};s={};B={}
    for j in range(1,max(2*E,r*Q if r else 0)+1):
        M[j]=p**j-sum(v for h,v in M.items() if j%h==0)
        B[j]=sum(v for h,v in M.items() if j%h==0 and h<Q)
    if r:
        s=Counter()
        for j in range(1,Q):s[lcm(j,r)]+=M[j]
    else:
        for j in range(Q,E+1):
            s[j]=B[j]-sum(v for d,v in s.items() if j%d==0)
    G=prod(M[j] for j,v in s.items() if v)
    H=dyadic(2*G)
    c=-(-H//(2*G))*G
    u={j:2*c*F*abs(v)//M[j] for j,v in s.items() if v}
    assert all(0<k and (N-1)*k<=H and k*M[j]==2*c*F*abs(s[j]) for j,k in u.items())
    def law(e,i):
        out=[Counter(),Counter()]
        for d in range(1,e+1):
            if e%d:continue
            mass=M[d]
            if d<Q:
                for l,b,w in ((i,i,2*c-H),(i,-1,H-c),(-1,i,H-c)):
                    assert i in (l,b) and w>=0
                    out[0]['marker',l]+=mass*2*F*w
                    out[1]['marker',b]+=mass*2*F*w
                continue
            # For each fixed good g the mapping to actual messages is
            # injective in the ordinary logical name. Only aggregate by
            # degree for counting the marker masses.
            for raw in (0,1):
                for l,b,count,anchor in tables[i]:
                    out[raw^1]['packed',d,'L',l]+=mass*count*H
                    remain=count*H
                    if anchor and d in u:
                        assert count==1 and b==(0,)*N and l==tuple(int(i==j) for j in range(N))
                        for j in (range(N) if s[d]>0 else [i]):
                            if s[d]>0 and j==i:continue
                            remain-=u[d]
                            out[raw]['marker',j]+=mass*u[d]
                    assert remain>=0
                    out[raw]['packed',d,'R',b]+=mass*remain
        return out
    exact=0
    for e in range(1,2*E+1):
        laws=[law(e,i) for i in range(N)]
        for h in (0,1):
            a=laws[0][h]
            assert a.total()==2*F*H*p**e
            for i in range(1,N):
                b=laws[i][h]
                assert b.total()==a.total()
                assert all(a[k]==b[k] for k in a.keys()|b.keys() if k[0]=='packed')
                assert (a-b).total()==(b-a).total()==2*c*F*abs(B[e]-sum(v for k,v in s.items() if e%k==0))
        if (r and e%r==0) or (not r and Q<=e<=E):
            assert all(a==laws[0] for a in laws)
            exact+=1
    print('Q E r promise degrees checked, positive/negative corrections',
          Q,E,r,exact,sum(v>0 for v in s.values()),sum(v<0 for v in s.values()))


if __name__=='__main__':
    assert __debug__
    # Moderately sized calibrations use the actual capacity test rather
    # than the asymptotically sufficient threshold Q' in the proof.
    check(2,3,19,132)
    check(2,3,19,105,21)
