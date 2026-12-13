"""Exact small ball tests and integer checks for the two asymptotic rates."""
from itertools import combinations
from math import comb
from collections import defaultdict

def rank(rows):
    pivots = {}
    for a in rows:
        while a and a.bit_length() in pivots:
            a ^= pivots[a.bit_length()]
        if a:
            pivots[a.bit_length()] = a
    return len(pivots)

def bound(p,h):
    return sum(comb(p,j)**2 for j in range(min(h,p)+1))

def sharp():
    A = [22,14,13,22,20]
    columns = []
    for k in range(3):
        # A new selector per point change (k=1) or pair of changes (k=2).
        for pos in combinations(range(25),k):
            a = A.copy()
            for j in pos:
                a[j//5] ^= 1<<(j%5)
            v = 0
            for x in range(32):
                if rank(b^(x&(1<<i)) for i,b in enumerate(a))==5:
                    v |= 1<<x
            columns.append(v)
        r = rank(columns)
        assert r==[1,22,32][k] and r<=bound(5,k)
        print("selector rank up to",k,"columns",len(columns),
              "actual rank",r,"bound",bound(5,k))
    assert r>bound(5,1)

def exponent(n,s,d,goal,unilateral):
    # 2^(n G) = (s^s/(d^d(s-d)^(s-d)))^2, similarly for n w.
    m = n-s
    Gn,Gd = s**(2*s),d**(2*d)*(s-d)**(2*(s-d))
    Wn,Wd = m**m,d**d*(m-d)**(m-d)
    assert 2*d<min(s,m)
    assert (Gd<<s) > (Gn<<(goal*(1+unilateral)))
    assert Gd*Wn > (Gn*Wd<<goal)
    print("unilateral" if unilateral else "paired","rate greater than",
           str(goal)+"/"+str(n),"at",s,d)

def masks(V,k):
    return [sum(1<<i for i in items) for items in combinations(V,k)]

def bits(x):
    return [i for i in range(x.bit_length()) if x>>i&1]

def average():
    # n=11, w=(5,3,2,1,0,...,0), k=1. Use eta=1/4 to see several
    # nonempty categories. Only the finite counting step is tested here.
    A = [5,19,8,26,5]
    terms = [[1,2,4,8,16],[0,5,18,5,7],[7,12,7,12,0],
             [2,2,0,2,2]]+[[0]*5 for _ in range(7)]
    w = list(map(rank,terms))
    n = len(w)
    s,d = 4,2
    assert w[:4]==[5,3,2,1] and sum(w)==n
    H = sum(1<<i for i,r in enumerate(w) if r>4)
    F = (1<<n)-1
    light = lambda m:sum(w[i] for i in bits(m&~H))
    def good(m):
        return (2*(m&H).bit_count()<=m.bit_count()
                and 4*light(m)<=5*m.bit_count())
    values = []
    for x in range(1<<n):
        a=A.copy()
        for i in bits(x):
            a=[u^v for u,v in zip(a,terms[i])]
        values.append(int(rank(a)==len(a)))
    count = bad = total = blocks = small = 0
    for S in masks(range(n),s):
        colors = defaultdict(list)
        for j in range(1<<s):
            x = sum(1<<i for b,i in enumerate(bits(S)) if j>>b&1)
            colors[x&H].append(x)
        cuts = masks(bits(F^S),d)
        ctr = (S*17+105)&(F^S)
        byheavy = defaultdict(list)
        for T in cuts:
            count += 1
            if good(S) and good(T):
                byheavy[T&H].append(T)
            else:
                bad += 1
        def rr(xs,ts):
            return rank(sum(values[x^ctr^T]<<i for i,x in enumerate(xs)) for T in ts)
        whole=rr(sum(colors.values(),[]),cuts)
        raw=len(cuts)-len(sum(byheavy.values(),[]))
        for X in colors.values():
            for family in byheavy.values():
                p = light(S)
                h = max(map(light,family))
                R = bound(p,h)
                r = rr(X,family)
                assert r<=R
                blocks += 1
                small += R<min(len(X),len(family))
                raw += r
        assert whole<=raw
        total += whole
    assert count==comb(n,s)*comb(n-s,d)
    assert small and 0<bad<count
    print("partitions",comb(n,s),"selector sets",count,"bad",bad,
          "tested good blocks",blocks,"nontrivial block bounds",small,"rank sum",total)

if __name__=="__main__":
    sharp()
    exponent(100000,1814,171,179,False)
    exponent(100000,1889,164,140,True)
    average()
