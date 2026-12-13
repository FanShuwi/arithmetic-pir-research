"""Exact finite tests of the strong-hybrid argument in ROBUST, on toy sizes only."""
from itertools import combinations
from collections import Counter
from fractions import Fraction
from voltage_check import D, mul

def signs():
    code=[]
    for x in range(8):
        row=[]
        for z in range(16):
            r,u=z&3,z>>2
            value=(x&1) ^ mul(r,(x>>1)&1) ^ mul(mul(r,r),(x>>2)&1)
            row.append((u&value).bit_count()%2)
        code.append(row)
    corr=Counter()
    for a,b in combinations(code,2):
        rho=Fraction(sum(1 if i==j else -1 for i,j in zip(a,b)),16)
        assert 0<=rho<=Fraction(2,4)
        corr[rho]+=1
    print('pair correlations',sorted(corr.items()))
    return code

def test():
    code=signs()
    # Four polynomial graphs over F4, x or x+1 and constants.
    graphs=[[4*r+((j&1)^mul(r,j>>1)) for r in D] for j in D]
    assert max(len(set(a)&set(b)) for a,b in combinations(graphs,2))==1
    print('graphs',graphs)
    def select(seed,graph):
        return sum(((seed>>i)&1)<<s for s,i in enumerate(graph))
    # A deliberately nonuniform law on words, with zeros.
    weights=[3,0,2,1,0,1,3,2]
    denom=(1<<16)*sum(weights)
    step=[0]*4
    full=0
    chosen={}
    for seed in range(1<<16):
        sl=[select(seed,g) for g in graphs]
        vals=[sum(c[r]<<j for j,r in enumerate(sl)) for c in code]
        counts=Counter()
        for x,w in enumerate(weights): counts[vals[x]]+=w
        full+=sum(abs(16*counts[y]-sum(weights)) for y in range(16))
        for j in D:
            c=[0]*(1<<j)
            for x,w in enumerate(weights):
                y=vals[x]
                c[y%len(c)]+=(-1 if (y>>j)&1 else 1)*w
            t=sum(map(abs,c))
            step[j]+=t
            # Sum prediction bias with the seed outside the graph fixed.
            rem=seed & ~sum(1<<s for s in graphs[j])
            chosen[j,rem]=chosen.get((j,rem),0)+t
    assert full<=16*sum(step)
    j=max(D,key=lambda j:step[j])
    v,rem=max((v,s) for (i,s),v in chosen.items() if i==j)
    assert v*(1<<12)>=step[j]
    print('joint l1',Fraction(full,16*denom),'hybrid biases',[Fraction(s,denom) for s in step])
    print('chosen step',j,'fixed-complement bias',Fraction(v,16*sum(weights)))
    for c in code:
        for g in graphs[:j]:
            # Every old output described by a truth table on intersection bits.
            table={}
            for z in range(16):
                seed=rem+sum(((z>>t)&1)<<i for t,i in enumerate(graphs[j]))
                key=tuple((seed>>i)&1 for i in g if i in graphs[j])
                y=c[select(seed,g)]
                assert table.setdefault(key,y)==y
            assert len(table)<=2

if __name__=='__main__':
    test()
