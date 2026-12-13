"""Finite tests for STARS-OF-TRAJECTORIES and BATCH. Python 3.10+, exact ratios."""
from fractions import Fraction as F
from itertools import product, permutations
from collections import defaultdict, Counter
from math import prod


def prod_ratio(rows, func):
    # Return 2^(number of tickets times the averaged log loss).
    return prod(func(key)**w for key, w in rows.items())


def posterior(rows, given, value):
    bucket = Counter()
    all_ = Counter()
    for data, w in rows.items():
        key = given(*data)
        bucket[(key,value(*data))] += w
        all_[key] += w
    def prob(*data):
        key = given(*data)
        return F(bucket[(key,value(*data))],all_[key])
    return prob


def adaptive():
    # A has an independent, uniform incoming bit. The user gets the whole
    # word from A. The B request is the XOR of this bit and the true answer.
    # B's answer is empty. Sharing the A transcript reveals selected parities.
    n=3
    rows = Counter()
    for x,a,i,j in product(range(1<<n),range(2),range(n),range(n)):
        t = (i,j)
        y = tuple(a^(x>>z&1) for z in t)
        rows[(x,t,(a,x),y)] += 1
    for x in range(1<<n):
        for i in range(n):
            assert sorted(a^(x>>i&1) for a in range(2))==[0,1]
    def one(j):
        return posterior(rows,lambda x,t,a,y:(y,x%(1<<j)),lambda x,t,a,y:x>>j&1)
    bit = list(map(one,range(n)))
    tx = posterior(rows,lambda x,t,a,y:(y,t),lambda x,t,a,y:tuple(x>>j&1 for j in t))
    post = lambda w:posterior(rows,w,lambda x,t,a,y:t)
    pg = post(lambda x,t,a,y:(x,y))
    pg0 = post(lambda x,t,a,y:y)
    pga = post(lambda x,t,a,y:(x,y,a))
    pga0 = post(lambda x,t,a,y:(y,a))
    ph = posterior(rows,lambda x,t,a,y:(y,a),lambda x,t,a,y:x)
    px = posterior(rows,lambda x,t,a,y:y,lambda x,t,a,y:x)
    assert all(pga(*r)==pga0(*r) for r in rows)
    H = prod_ratio(rows,lambda r:1/tx(*r))
    MI = prod_ratio(rows,lambda r:pg(*r)/pg0(*r))
    b = prod_ratio(rows,lambda r:ph(*r)/px(*r))
    cross = prod_ratio(rows,lambda r:prod(1/bit[j](*r) for j in set(r[1])))
    assert MI>1 and H < cross <= H*MI <= b
    print("adaptive tickets",rows.total(),"strict failure without the I term",
          "H < cross <= H*MI <= b",H<cross,cross<=H*MI,H*MI<=b)
    print("exact powered excess of cross / entropy",cross/H)


def bit(z,k):
    return z>>k&1


def rotation():
    m,n=4,2
    seen=defaultdict(Counter)
    known=defaultdict(Counter)
    total=0
    for x in range(1<<(m+n)):
        z=x>>m
        word=sum(bit(x,j)<<((j+z)%m) for j in range(m))
        # one-arm distributions including the Z download
        marg=[]
        for j in range(m+n):
            left,right=Counter(),Counter()
            for a,unused in product(range(1<<m),range(m)):
                r=(j+z)%m if j<m else unused
                b=a^(1<<r)
                va=(word&a).bit_count()%2
                vb=(word&b).bit_count()%2
                assert (va^vb if j<m else bit(z,j-m))==bit(x,j)
                left[(a,va,z)]+=1
                right[(b,vb)]+=1
            marg.append((left,right))
        assert all(u==marg[0] for u in marg)
        # three arms, conditional on all three being data positions
        for a in range(1<<m):
            for tup in product(range(m),repeat=3):
                masks=tuple(a^(1<<((i+z)%m)) for i in tup)
                y=tuple((b,(word&b).bit_count()%2) for b in masks)
                seen[y][tup[0]]+=1
                known[(x,y)][tup[0]]+=1
                total+=1
    assert all(len(c)==m and len(set(c.values()))==1 for c in seen.values())
    def top(d):
        return F(sum(max(c.values()) for c in d.values()),total)
    assert top(seen)==F(1,4)<top(known)
    print("rotation, all three are data positions",total,"top-one without X",top(seen),
          "with X",top(known))


def independent():
    v=2
    n=(1<<v)-1
    for t in (1,2,3):
        totals=defaultdict(Counter)
        cnt=hit=0
        for i in permutations(range(n),t):
            names=Counter()
            for r in product(range(1<<n),repeat=v):
                q=tuple((1<<j)^(r[0] if (j+1)&1 else 0)^(r[1] if (j+1)&2 else 0)
                        for j in i)
                for m,j in zip(q,i):
                    # equality of binary coefficient vectors proves decode on every word
                    assert m^(r[0] if (j+1)&1 else 0)^(r[1] if (j+1)&2 else 0)==1<<j
                names[q]+=1
                totals[q].update(i)
                cnt+=1
            if t<=v:
                assert len(names)==(1<<n)**t and len(set(names.values()))==1
        for q,c in totals.items():
            hit+=sum(z for _,z in c.most_common(len(set(q))))
        assert hit>=(t-v)*cnt
        print("mask family",t,"arms",cnt,"tickets",
              "each tuple uniform" if t<=v else "over budget",
              "best list hits per tuple",F(hit,cnt))


def dot():
    p=3
    vec=list(product(range(p),repeat=2))
    a=vec[1:]
    def lab(a,b):
        return sum(x*y for x,y in zip(a,b))%p
    c=Counter(lab(u,b) for u in a for b in vec)
    assert list(c.values())==[len(a)*p]*p
    assert all(Counter(lab(u,b) for b in vec)=={0:p,1:p,2:p} for u in a)
    per=defaultdict(Counter)
    for u in a:
        for b in product(vec,repeat=2):
            per[b][lab(u,b[0])]+=1
    assert all(z==Counter(lab(u,b[0]) for u in a) for b,z in per.items())
    print("dot example best top-one posterior mass",F(sum(max(d.values()) for d in per.values()),
                                                       len(per)*len(a)))

adaptive()
rotation()
independent()
dot()
