"""Full small dyadic tables, pair-law, physical cuts and Gaussian phases."""
from collections import Counter
from itertools import combinations, product
from math import comb


def parity(x):
    return x.bit_count() % 2


def build(n,w):
    return [(a, 1 << (w-a.bit_count())) for a in range(2**n) if a.bit_count()<w]


def synth(coef, coords, n, B):
    return [sum((-2)**a.bit_count()*v for (a,_),v in zip(coords,coef) if a&m==a)%B
            for m in range(2**n)]


def full(n,w):
    B=1<<w
    coords=build(n,w)
    universe=list(product(*(range(q) for _,q in coords)))
    h=sum((w-d)*comb(n,d) for d in range(min(n,w-1)+1))
    assert len(universe)==2**h
    tables={b:tuple(synth(b,coords,n,B)) for b in universe}
    assert len(set(tables.values()))==len(universe)
    joint=[]
    count=0
    for target in range(2**n):
        hist=Counter()
        for alpha in range(2**n):
            bit=alpha&1
            u=target^alpha
            for beta in universe:
                y=tuple((c+bit*(a&u==a))%q for (a,q),c in zip(coords,beta))
                hist[u,y]+=1
                for M,(left,right) in enumerate(zip(tables[y],tables[beta])):
                    assert (left-right-bit*(-1)**parity(M&u))%B==0
                    if w==2:
                        b=sum(val*(1<<(a.bit_length()-1)) for (a,_),val in zip(coords,beta) if a)
                        phase=(beta[0]+2*parity(M&b)
                               +bit*(1+2*parity(M&u)))%4
                        assert phase==left
                count+=1
        if joint: assert joint[0]==hist
        else: joint.append(hist)
    print(f"n={n} w={w}: {len(universe)} distinct full tables, h={h}; {count} whole-query/seed states verified")
    return tables


def catalog(tables,n,w):
    B=1<<w
    masks=range(1,1<<n)
    L=len(masks)
    roots=[beta for beta in tables if beta[0]%2==0]
    q=B//2
    for i,j in combinations(masks,2):
        freq=Counter((tables[beta][i],tables[beta][j]) for beta in roots)
        assert len(freq)==q*q and len(set(freq.values()))==1
    for jumps in [0,1,5,19]:
        cuts={m:(m*jumps+m.bit_count())%B for m in masks}
        z=[]; zactual=[]
        for beta in roots:
            table=tables[beta]
            z.append(sum((cuts[m]-table[m])%B in (0,1) for m in masks))
            for u in range(1<<n):
                zactual.append(sum((cuts[m]-table[m])%B == (1-parity(m&u)) for m in masks))
        for xs,denom in [(z,q),(zactual,B)]:
            assert sum(xs)*denom==L*len(xs)
            assert sum(x*(x-1) for x in xs)*denom**2==L*(L-1)*len(xs)
            assert xs.count(0)*(L+denom-1)<=len(xs)*(denom-1)
    print(f"n={n} w={w}: all mask pairs exact; four varying cut templates, conservative and actual-sign moments")


def failures(w):
    n=w
    B=1<<w
    coords=build(n,w)
    beta=[]
    for a,q in coords:
        if a.bit_count()==1 and a.bit_length()<w:
            beta.append((-2**(a.bit_length()-1))%q)
        else:
            beta.append(0)
    table=synth(beta,coords,n,B)
    u=1<<(w-1)
    cuts={(v+1-parity(m&u))%B for m,v in enumerate(table)}
    assert cuts==set(range(B))
    # b_1=0, with the other n-1 prototype slots the coordinate vectors e_1,...,e_(n-1).
    row_masks=[0]+[1<<j for j in range(n-1)]
    aligned=[m for m in range(1<<n) if len({parity(m&row) for row in row_masks})==1]
    assert len(aligned)==2
    print(f"w={w}: all {B} scalar cuts fail on one physical edge; aligned masks form dimension one")


if __name__=="__main__":
    for n,w in [(3,2),(2,3)]:
        catalog(full(n,w),n,w)
    for w in range(2,8):
        failures(w)
