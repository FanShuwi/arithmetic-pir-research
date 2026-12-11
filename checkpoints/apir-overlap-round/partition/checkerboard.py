"""Full honest replay in 2 and 3 physical index bits; boundary replay in 4,5 bits."""
from collections import Counter
from random import Random

def weights(b,n):
    d = 1<<n
    return tuple(((b>>i) & 1) - int(i.bit_count()%2==0) for i in range(d))

def addr(b,n):
    d=1<<n
    return tuple(tuple(((b>>i)&1)+((b>>(i^(1<<j)))&1) for i in range(d) if not(i&(1<<j))) for j in range(n))

def canonical(q,n):
    d=1<<n
    offsets = [{i:k for k,i in enumerate(i for i in range(d) if not(i & (1<<j)))} for j in range(n)]
    for bzero in (0,1):
        b=[bzero]
        for i in range(1,d):
            low=i & -i
            j=low.bit_length()-1
            v=i^low
            b.append(q[j][offsets[j][v]]-b[v])
        if not all(z in (0,1) for z in b):
            continue
        mask=sum(z<<i for i,z in enumerate(b))
        if addr(mask,n)==q:
            return mask
    raise AssertionError("unreachable address")

def run(n):
    d=1<<n
    h=1<<d
    b_even=sum(1<<i for i in range(d) if i.bit_count()%2==0)
    b_odd=(h-1)^b_even
    if n<=3:
        test=list(range(h))
    else:
        rng=Random(4*n)
        ball = lambda b: [b^sum(1<<j for j in J) for J in [()] + [(i,) for i in range(d)]]
        test=sorted(set(ball(b_even)+ball(b_odd)+[rng.randrange(h) for _ in range(10)]))
    seen={}
    from functools import lru_cache
    @lru_cache(None)
    def row(b):
        q=addr(b,n)
        canonical_seed=canonical(q,n)
        assert canonical_seed==(b_odd if b==b_even else b)
        seen[b]=q
        return weights(canonical_seed,n)
    methods=Counter()
    for b in test:
        for i in range(d):
            bp=b^(1<<i)
            a,c=row(b),row(bp)
            sign=1-2*((b>>i)&1)
            if b==b_even:
                vals=[sign*x for x in c]
                methods['right-only']+=1
            elif bp==b_even:
                vals=[-sign*x for x in a]
                methods['left-only']+=1
            else:
                vals=[sign*(y-x) for x,y in zip(a,c)]
                methods['difference']+=1
            assert vals==[int(i==j) for j in range(d)]
    distinct=len(set(seen.values()))
    assert distinct==len(seen)-1
    print("n, audited seed sources, addresses encountered, decoder counts =",n,len(test),distinct,dict(methods))

if __name__=='__main__':
    for n in [2,3,4,5]:
        run(n)
