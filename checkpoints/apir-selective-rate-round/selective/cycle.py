"""Exact four-record nonlinear mask trial. Standard library, no search."""
from itertools import product
from collections import Counter


def encode(j,x):
    # Pair of native 3-bit symbols, high part is the second symbol.
    f = 4 if x & 3 == 3 else 0
    return x | ((f ^ (x if j % 2 else 0)) << 3)


def invert(z):
    s,t = z & 7,z >> 3
    y = t ^ (4 if t & 3 == 3 else 0) ^ (4 if (s ^ t) & 3 == 3 else 0)
    return s ^ y,y


def respond(q,db):
    out=0
    for j,x in enumerate(db):
        if q >> j & 1:
            out ^= encode(j,x)
    return out


def main():
    # Three random bits unpack to the even-weight word.
    words=[r | ((r.bit_count() & 1) << 3) for r in range(8)]
    assert len(set(words))==8 and all(w.bit_count()%2==0 for w in words)
    shifts=[(1 << j) | (1 << ((j+1) % 4)) for j in range(4)]
    labels=Counter(words)
    edges=[]
    for i,d in enumerate(shifts):
        edges.extend((i,w,w^d) for w in words)
        assert Counter(w^d for w in words)==labels
    assert all(invert(encode(0,x)^encode(1,y))==(x,y)
               for x,y in product(range(8),repeat=2))
    seen={}
    count=0
    for db in product(range(8),repeat=4):
        replies={q:respond(q,db) for q in words}
        for i,l,r in edges:
            a,b=replies[l],replies[r]
            assert invert(a^b)[i%2]==db[i]
            count+=1
            if i==0 and l==12:
                assert r==15 and (a,b) not in seen
                seen[a,b]=db[i]
    assert len(seen)==64**2
    fiber=[b for b in range(64) if seen[0,b]==0]
    fail=next((x,y,x^y) for x in fiber for y in fiber if x^y not in fiber)
    assert fiber==sorted(encode(1,j) for j in range(8))
    print("labels with same complete marginals / queries per role",len(shifts),len(labels))
    print("all target,seed,database triples",count)
    print("edge 0:12->15, answer pairs",len(seen))
    print("zero fiber / nonclosure witnesses",fiber,fail)
    print("mixed difference test",[(a,b,seen[a,b]) for a in (0,fail[0]) for b in (0,fail[1])])


if __name__=="__main__":
    main()
