"""Two exact sampling checks.  Python 3.10+ standard library only."""
from collections import Counter
from itertools import product
from math import lcm,prod


def dualslots(i,N,c,H):
    return [(i,i,2*c-H),(i,-1,H-c),(-1,i,H-c)]


def mixedslots(i,N,H,u):
    # True bit word / ordinary tag, or an explicit query omitting that word.
    L=[]
    for j in range(N):
        if i==j:continue
        L.extend([(0,j,1,i,u),(1,i,0,j,u),(1,j,1,j,(N-1)*u)])
    L.append((1,-1,1,-1,H-sum(z[-1] for z in L)))
    assert min(z[-1] for z in L)>=0
    return L


def fair():
    N=3; p=3
    # Ideal client uses 27 equiprobable masks.
    masks=list(product(range(p),repeat=N))
    M=len(masks)
    F=1<<(4*N*N*M-1).bit_length()
    A=F//M*M
    H=1<<(2*A-1).bit_length()
    c=-(-H//(2*A))*A
    u=c*(F-A)//A
    assert u*A==(F-A)*c
    def explicit(j):
        return (0, (0,)*N, j)
    def distribution(i):
        marginal=[Counter(),Counter()]
        mass=0
        for k in range(F):
            if k>=A:
                for l,r,w in dualslots(i,N,c,H):
                    assert min(w,H-w)>=0 and i in (l,r)
                    marginal[0][explicit(l)]+=w
                    marginal[1][explicit(r)]+=w
                    mass+=w
                continue
            alpha=masks[k%M]
            beta=tuple((a+int(j==i))%p for j,a in enumerate(alpha))
            for l,j,r,t,w in mixedslots(i,N,H,u):
                if l and r:
                    assert all((b-a)%p==int(k==i) for k,(a,b) in enumerate(zip(alpha,beta)))
                else:
                    assert int(l)+int(r)==1 and (j if l else t)==i
                left=(1,alpha,j) if l else explicit(j)
                right=(1,beta,t) if r else explicit(t)
                marginal[0][left]+=w
                marginal[1][right]+=w
                mass+=w
        assert mass==F*H
        return marginal
    laws=[distribution(i) for i in range(N)]
    assert all(law==laws[0] for law in laws)
    assert all(law.total()==F*H for law in laws[0])
    print("ideal ternary masks, F A H c u, raw seeds/target, names/side",
          M,F,A,H,c,u,F*H,[len(law) for law in laws[0]])


def multiples(p,Q,r,N):
    # For each degree d, packed names/tag counts are checked for each fixed g.
    # The previous logical word is independent and conditionally private.
    bound=12*r
    M={}
    for d in range(1,max(r*Q,bound)+1):
        M[d]=p**d-sum(v for j,v in M.items() if d%j==0)
    s=Counter()
    for j in range(1,Q):s[lcm(j,r)]+=M[j]
    G=prod(M[d] for d in s)
    H=1<<(2*G-1).bit_length()
    c=-(-H//(2*G))*G
    u={d:c*v//M[d] for d,v in s.items()}
    assert all(u[d]*M[d]==c*s[d] for d in s)
    def law(i,e):
        result=[Counter(),Counter()]
        for d in range(1,e+1):
            if e%d:continue
            if d<Q:
                for l,t,w in dualslots(i,N,c,H):
                    assert w>=0 and i in (l,t)
                    result[0]['explicit',l]+=M[d]*w
                    result[1]['explicit',t]+=M[d]*w
            else:
                for l,j,z,t,w in mixedslots(i,N,H,u.get(d,0)):
                    assert l and z or ((j if l else t)==i)
                    result[0][('packed',d,j) if l else ('explicit',j)]+=M[d]*w
                    result[1][('packed',d,t) if z else ('explicit',t)]+=M[d]*w
        return result
    ok=[]
    for e in range(1,bound+1):
        B=sum(M[d] for d in range(1,Q) if e%d==0)
        diff=c*(B-sum(v for d,v in s.items() if e%d==0))
        laws=[law(i,e) for i in range(N)]
        for role in range(2):
            A=laws[0][role]
            assert A.total()==H*p**e
            for i in range(1,N):
                other=laws[i][role]
                assert all(A[k]==other[k] for k in A.keys()|other.keys() if k[0]=='packed')
                assert (A-other).total()==(other-A).total()==abs(diff)
        if e%r==0:
            assert not diff
            ok.append(e)
    assert len(ok)==12
    print('p,Q,r,N, finite correction degrees, exact through degree',p,Q,r,N,sorted(s),ok[-1])


if __name__=='__main__':
    assert __debug__
    fair()
    multiples(2,5,6,2)
    multiples(3,32,48,3)
