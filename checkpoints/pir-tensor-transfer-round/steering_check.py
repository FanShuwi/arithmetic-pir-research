"""Verify the likelihood replay, posterior tapes and restriction identities on tiny inputs."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from voltage_check import mul

def bit(x,i):
    return (x>>i)&1

def inn(x,r):
    return (x&r).bit_count()%2

def h(x):
    return bit(x,1)&bit(x,2)

def prob4(t,d):
    return (3 if d else 1) if t else (0 if d else 4)

def path(x,i,tape,r,u):
    t=tape^h(x)
    d=t and u<3
    s=r^(1<<i)^d
    l=(tape,t,r,inn(x,r),x&1)
    return d,l,(s,inn(x,s))

def replay():
    count=0
    agree=overlap=on_support=0
    affinity=Q(0)
    for x,y in product(range(16),repeat=2):
        base=None
        for i in range(4):
            A,B=Counter(),Counter()
            for tape,r,u in product(range(2),range(16),range(4)):
                d,a,b=path(y,i,tape,r,u)
                # Only t and r go to A. Only s goes to B.
                _,t,_,_,_=a
                s=b[0]
                # Draw a private tape conditioned on Y and A's local records.
                tapes=[z for z in (0,1) if z^h(y)==t]
                assert tapes==[tape]
                tx=tapes[0]^h(x)
                A[t,r,tapes[0],tx,inn(x,r),x&1]+=1
                B[s,inn(x,s)]+=1
                # Use only the two replies and user's requests for the fresh tape test.
                consistent=[j for j in range(4) if r^(1<<i)^(tx and j<3)==s]
                assert len(consistent)==prob4(tx,d)
                for j in consistent:
                    assert inn(x,r)^inn(x,s)^((tx and j<3)&x)==bit(x,i)
                if x==6 and y==0:
                    count+=1
                    agree+=u in consistent
                    on_support+=bool(consistent)
                    overlap+=min(Q(1),Q(len(consistent),prob4(t,d)))
                    affinity+=Q(1,2) if tx!=t else Q(1)
            if base is None: base=A,B
            assert (A,B)==base
    stats=Q(agree,count),overlap/count,Q(on_support,count),affinity/count
    assert stats==(Q(1,4),Q(1,4),Q(5,8),Q(1,2))
    print('4-bit all reference and physical words, private tapes, exact TV=0')
    print('different steering states: same tape, overlap, support, affinity',stats)

def fourier():
    # Omit the independent r and keep two relative masks. The only
    # irrational number is sqrt(3), cancelling in each inner product.
    def inner(x,y):
        return Q(1) if h(x)==h(y) else Q(1,2)
    nums=range(16)
    spectrum=[sum((-1)**inn(s,x^y)*inner(x,y) for x,y in product(nums,repeat=2))/256
              for s in nums]
    assert min(spectrum)>=0 and sum(spectrum)==1
    assert sum(s.bit_count()*spectrum[s] for s in nums)==Q(1,4)
    result=[]
    for m in range(1,5):
        mean=Q(0)
        for i in range(4):
            val=sum(spectrum[s]*comb(3-s.bit_count(),m-1)/comb(3,m-1)
                    for s in nums if not bit(s,i))
            J=[sum(1<<j for j in z) for z in combinations(range(4),m) if i in z]
            direct=sum(inner(x,y) for x,y,j in product(nums,nums,J) if (x^y)&~j==0)
            assert direct/(len(J)*16*(1<<m))==val
            without=sum(spectrum[s]*comb(3-(s&~(1<<i)).bit_count(),m-1)/comb(3,m-1)
                        for s in nums)
            assert 2*val>=without
            mean+=val/4
        result.append(mean)
    print('affinities for m=1,2,3,4',result)

def fix_seed():
    # Two linear sign bits at arbitrary fixed evaluation and dot masks.
    N=6
    def row(r,u):
        x=1
        v=0
        for i in range(N):
            v+=inn(u,x)<<i
            x=mul(x,r)
        return v
    dims=Counter()
    for r,u,s,v in product(range(4),repeat=4):
        a,b=row(r,u),row(s,v)
        H=[x for x in range(1<<N) if inn(x,a)==inn(x,b)==0]
        m=len(H).bit_length()-1
        assert m>=N-2 and len(H)==2**m
        assert any(len({tuple(bit(x,j) for j in J) for x in H})==2**m
                   for J in combinations(range(N),m))
        dims[m]+=1
    print('information set dimensions after fixing the two digest evaluations',sorted(dims.items()))

if __name__=='__main__':
    replay()
    fourier()
    fix_seed()
