"""Exact integer arithmetic for the optional unit-spaced register."""
from math import gcd


def quotient(numerator, monic):
    rem = numerator.copy()
    out = [0] * (len(rem)-len(monic)+1)
    for j in reversed(range(len(out))):
        out[j] = rem[j+len(monic)-1]
        for k,a in enumerate(monic):
            rem[j+k] -= out[j]*a
    assert not any(rem)
    return out


def trial(p,q,d):
    N = p*q
    def one_minus(k):
        return [1]+[0]*(k-1)+[-1]
    def conv(a,b):
        out=[0]*(len(a)+len(b)-1)
        for i,ai in enumerate(a):
            if ai:
                for j,bj in enumerate(b):
                    out[i+j] += ai*bj
        return out
    phi=quotient(conv(one_minus(N),one_minus(1)),conv(one_minus(p),one_minus(q)))
    assert sum(phi)==1 and phi[-1]==1
    degree=len(phi)-1
    def reduce(poly):
        out=poly.copy()+[0]*max(degree-len(poly),0)
        for j in reversed(range(len(out)-degree)):
            t=out[j+degree]
            if t:
                for k,c in enumerate(phi):
                    out[j+k]-=t*c
        return out[:degree]
    def mul(a,b):
        return reduce(conv(a,b))
    def plus(a,b):
        return [x+y for x,y in zip(a,b)]
    zero=reduce([0]);one=reduce([1])
    powers=[reduce([0]*i+[1]) for i in range(N)]
    # (1-X) h(X) = 1-Phi(X).
    h=[]; cur=0
    for j in range(degree):
        cur+=int(j==0)-phi[j]
        h.append(cur)
    def inverse_gap(i,j):
        # 1/(Z^i-Z^j) = Z^{-i} h(Z^{j-i}).
        v=zero.copy()
        for k,c in enumerate(h):
            if c:
                v=plus(v,[c*x for x in powers[((j-i)*k-i)%N]])
        return v
    cases=0
    for step in range(1,N):
        if gcd(step,N)!=1: continue
        nodes=[step*i%N for i in range(d+1)]
        weights=[]
        for i in nodes:
            w=one
            for j in nodes:
                if j==i: continue
                v=inverse_gap(i,j)
                assert mul([x-y for x,y in zip(powers[i],powers[j])],v)==one
                w=mul(w,v)
            weights.append(w)
        for k in range(d+1):
            val=zero
            for i,w in zip(nodes,weights):
                val=plus(val,mul(w,powers[(i*k)%N]))
            assert val==(one if k==d else zero)
        cases+=1
    print(f'order {N}, rank {degree}, degrees 0..{d}: exact Lagrange top coefficient for all {cases} CRT-unit steps')


def direct_lookup_failure(k,N):
    # The target is the all-zero word. For every r, one off-target word has
    # J=0 and right bucket r, and one other has J=1 and the same right bucket.
    # In block one choose the nonzero symbol r+1 with pad value r; elsewhere
    # use pad zero. Choose the remaining symbols to realize J=0 or 1.
    # Path R0 -> Lstep -> Rstep -> ... -> L(k*step) cancels the target.
    for step in range(1,N):
        if gcd(step,N)!=1: continue
        right=[0]*N; left=[0]*N
        def put(r,j,weight):
            right[r]+=weight;left[(r+step*j)%N]+=weight
        put(0,k,1)
        for i in range(k):
            put(i*step % N,1,-1)
            if i>0: put(i*step % N,0,1)
        assert not any(right) and not any(left)
    print(f'order {N}: explicit invisible database for bucket-only attempted packet on a nonzero pad for all unit steps (k={k})')


if __name__=='__main__':
    for p,q,d in [(2,3,1),(3,5,2),(5,7,4),(7,11,5)]:
        trial(p,q,d)
    direct_lookup_failure(3,35)
