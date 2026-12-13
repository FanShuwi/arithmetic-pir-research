"""Rebuild support-truncated unit witnesses for the affine/one-scalar theorem."""
from itertools import product
from random import Random
from math import comb

def subsets(mask):
    y=mask
    while True:
        yield y
        if not y:return
        y=(y-1)&mask

def verify(k,L,trials=None):
    n=k+1
    D=1<<k
    N=1<<n
    cap=1<<L
    assert D<=n*(cap//2)
    point=list(range(N))
    full=N-1
    width={t:min(k+1-t.bit_count(),L-t.bit_count()+t.bit_count().bit_length())
           for t in range(1,full)}
    assert min(width.values())>0
    # Keep only one full-support exponent vector and its divisors.
    goal=[D]
    while len(goal)<n:
        z=max(goal)
        goal.remove(z)
        goal.extend([z//2]*2)
    assert sum(goal)==D and max(goal)<cap
    goal=tuple(sorted(goal))
    zero=(0,)*n
    I={zero}
    E=[tuple(int(i==j) for j in range(n)) for i in range(n)]
    def mul(a,b):
        out=set()
        for x in a:
            for y in b:
                z=tuple(i+j for i,j in zip(x,y))
                if all(i<=j for i,j in zip(z,goal)):out^={z}
        return out
    def powr(a,t):
        z=I
        while t:
            if t&1:z=mul(z,a)
            t>>=1
            if t:a=mul(a,a)
        return z
    # Multiplicative inversion by increasing cardinality, not the product formula.
    R={0:I}
    for t in range(1,N):
        U=I|{E[i] for i in range(n) if t>>i&1}
        B=I
        for b in subsets(t):
            if b!=t:B=mul(B,R[b])
        R[t]=mul(U,powr(B,cap-1))
        assert mul(B,R[t])==U
    assert R[full]==I|{goal}
    for t,w in width.items():
        assert powr(R[t],1<<w)==I
        # Every order (k+1) Boolean group derivative vanishes, since
        # monomial support size plus digit width is at most k+1.
        assert w+t.bit_count()-1<=k
    top={t:sum(1<<z for z in subsets(t)) for t in point}
    size=[1<<w for w in width.values()]
    power=[[powr(R[t],j) for j in range(1<<w)] for t,w in width.items()]
    def local(y,affine):
        v=0
        W=I
        for i,(t,j) in enumerate(zip(width,y)):
            if j&1:v^=top[t]
            W=mul(W,power[i][j])
        if goal in W:v^=top[full]
        if not affine:return v
        return [v^top[0]]+[top[full] if goal in mul(W,{x}) else 0 for x in E]
    rng=Random(11+n+L)
    if trials is None:
        masks=product(*(range(s) for s in size))
        seen=[set() for _ in point]
    else:
        masks=[(0,)*len(size),tuple(s-1 for s in size)]
        masks.extend(tuple(rng.randrange(s) for s in size) for _ in range(trials))
    wraps=cnt=0
    for y in masks:
        v=local(y,True)
        for x in point:
            z=tuple((a+(t&x==t))%b for a,b,t in zip(y,size,width))
            if trials is None:seen[x].add(z)
            wraps+=sum(a>b for a,b in zip(y,z))
            out=v[0]^local(z,False)
            for i in range(n):
                if x>>i&1:out^=v[i+1]
            assert out==1<<x
            cnt+=N
    U=sum(width.values())
    if trials is None:assert all(len(S)==1<<U for S in seen)
    print('k L n U left right bits tests wraps',k,L,n,U,n+1,1,2*U+n+2,cnt,wraps)

def operator_test():
    # Random polynomial directions with high-order cyclic carries, and arbitrary
    # scalar masks. The telescope holds even when affine reconstruction fails.
    rng=Random(190913)
    for k in range(1,6):
        d=k+2
        p=1<<k
        full=(1<<d)-1
        for _ in range(128):
            terms=[(i,rng.randrange(p)) for i in range(1,full+1) if i.bit_count()<=k]
            T=[sum(v for a,v in terms if i&a==a)%p for i in range(full+1)]
            # F_2[C_p] as bits indexed by group elements
            def prod(a,b):
                z=0
                while b:
                    j=(b&-b).bit_length()-1
                    b&=b-1
                    z^=((a<<j)&((1<<p)-1))^(a>>(p-j))
                return z
            U=[]
            for t in range(full+1):
                v=1
                for i in range(d):
                    if t>>i&1:v^=1^(1<<T[1<<i])
                U.append(v)
            for S in (full>>1,full):
                x=y=P=1
                for j in subsets(S):
                    if j.bit_count()&1:
                        x=prod(x,U[j])
                        P=prod(P,U[j]^1)
                    else:y=prod(y,U[j])
                assert x^y==P
                assert sum((-1)**j.bit_count()*T[j] for j in subsets(S))%p==0
        print('difference identities k cases',k,256)
if __name__=='__main__':
    operator_test()
    verify(1,1)
    verify(2,2)
    verify(3,2,9)
    verify(3,3,9)
    verify(4,3,2)
