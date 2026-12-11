"""Honest unwrapped count queries, every index. No field reduction in the comparisons."""
from itertools import combinations

def parity(z):
    return z.bit_count() % 2

def span(basis):
    s={0}
    for v in basis:
        s |= {x^v for x in s}
    return frozenset(s)

n=6
N=1<<n
labels=[0]+[1<<j for j in range(n)]
cells=[(m,s) for m in labels for s in range(N) if s&m==s]
directions=[[int((z&m)==s) for m,s in cells] for z in range(N)]
base=[parity(z) for z in range(N)]
def query(b):
    return tuple(sum(x*row[k] for x,row in zip(b,directions)) for k in range(len(cells)))
qstar=query(base)
# Lexicographically first greedy packing of 2-planes certified by their restrictions.
planes=sorted({tuple(sorted(span((a,b)))) for a,b in combinations(range(1,N),2)})
used={0}
chosen=[]
for plane in planes:
    v=set(plane)
    if (used&v)!={0}: continue
    if any(all(parity(z)==parity(m&z) for z in v) for m in labels): continue
    chosen.append(plane)
    used|=v
assert len(chosen)>1
# w=unshifted raw table; flipping i itself gives the opposite endpoint on the same line.
edges=steps=0
for i in range(N):
    seed=base[:]
    sign=1-2*base[i]
    previous=None
    for j in range(len(chosen)+1):
        raw=query(seed)
        assert seed[i]==base[i]
        assert raw==tuple(c-j*sign*d for c,d in zip(qstar,directions[i]))
        neighbor=seed[:]
        neighbor[i]^=1
        shifted=query(neighbor)
        assert shifted==tuple(c+sign*d for c,d in zip(raw,directions[i]))
        if previous is not None:
            assert shifted==previous
            steps+=1
        edges+=1
        previous=raw
        if j<len(chosen):
            for z in chosen[j]:
                if z: seed[i^z]^=1
print("n, indices, actual table cells, disjoint punctured planes:",n,N,len(cells),len(chosen))
print("chosen planes:",chosen)
print("q_star:",qstar)
print("target-flip edge checks:",edges,"adjacent raw-query equalities:",steps,"integer coordinate comparisons per equality:",len(cells))
