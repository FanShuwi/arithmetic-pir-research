"""Solve the signed word constraints mod 3. Standard library, no numerical rank."""
from itertools import product,combinations
from math import prod
from collections import Counter
from functools import lru_cache


def words(m,H,d):
    alphabet=range(m+1)   # zero is blank
    def support(u):
        return (sum(1<<(v-1) for v in range(1,m+1) if u.count(v)%2)).bit_count()
    W=[w for w in product(alphabet,repeat=H) if w.count(0)<=d]
    n=len(W)
    def constraints():
        yield (0,)*H,1
        for I in product(alphabet,repeat=H):
            if not any(I) or support(I)>d:continue
            yield I,0
    @lru_cache(None)
    def row(j,k):return sum(1<<i for i,w in enumerate(W) if w[j]==k)
    full=(1<<n)-1
    def minus(x,y,u,v):
        # Bits of x,y represent coefficients 1,2. Subtract u+2v.
        return (x&~(u|v))|(v&~(x|y))|(y&u),(y&~(u|v))|(u&~(x|y))|(x&v)
    B={}
    for r,(I,c) in enumerate(constraints()):
        h,l=1<<r,0
        x=full
        for j,k in enumerate(I):
            if k:x&=row(j,k)
        y=0
        while x|y:
            k=(x|y).bit_length()-1
            if y>>k&1:x,y,c,h,l=y,x,-c%3,l,h
            if k not in B:
                B[k]=(x,y,c,h,l)
                break
            u,v,z,f,g=B[k]
            h,l=minus(h,l,f,g)
            x,y=minus(x,y,u,v)
            c=(c-z)%3
        else:
            if c:
                dual={pat:c*((h>>j&1)-(l>>j&1))%3 for j,(pat,_) in enumerate(constraints()) if ((h|l)>>j)&1}
                assert dual[(0,)*H]==1
                # Rebuild every dot product directly, no use of the elimination.
                for w in W:
                    assert sum(dual.get(pat,0) for pat in
                               product(*(([j,0] if j else [0]) for j in w)))%3==0
                print('m H d infeasible, rank, witness support, dot products',m,H,d,len(B),len(dual),len(W))
                if H==5:
                    print('dual, pats lexicographic among constrained marginals, blank first:',
                          ''.join(str(dual.get(i,0)) for i,_ in constraints()))
                return
    a=b=0
    for k,(x,y,c,_,_) in sorted(B.items()):
        z=(c-(a&x).bit_count()+(b&x).bit_count()+(a&y).bit_count()-(b&y).bit_count())%3
        if z==1:a|=1<<k
        if z==2:b|=1<<k
    wts={w:1 if (a>>i)&1 else -1 for i,w in enumerate(W) if ((a|b)>>i)&1}
    # independent check of every marginal via each weighted word's restrictions
    sums=Counter()
    for w,t in wts.items():
        for I in product(*(([j,0] if j else [0]) for j in w)):
            sums[I]+=t
    assert all(sums[I]%3==c for I,c in constraints())
    print("m H d variables, rank, support, checked equations",m,H,d,n,len(B),len(wts),sum(1 for _ in constraints()))
    return wts


if __name__=='__main__':
    assert __debug__
    words(3,5,1)
    words(4,5,1)
    words(3,6,1)
