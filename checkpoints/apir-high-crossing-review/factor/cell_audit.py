"""Two full-word mod-4 halves of a toy honest query, checking the core-gating lemma.
This verifies the conditional marginal, adaptive zero path, a fixed second
seed, and the rank on good targets. The zero-table layer is proved separately.
"""
from itertools import product
from collections import Counter
from fractions import Fraction

def query(target, seed):
    alpha, masks = seed
    u=target^alpha
    y=tuple((masks[j]+((alpha>>j)&1)*(-1)**((u>>((j+1)%4))&1))%4 for j in range(4))
    return u,y

def probes(q, db):
    u,y=q
    high=sum(((v>>1)&1)<<j for j,v in enumerate(y))
    idx=(u^high)&15
    first=db[idx]
    # A second adaptive index uses the first database value as well as all received words.
    second=(u+sum((2*j+1)*v for j,v in enumerate(y))+5*first)&15
    return (idx,second),(first,db[second])

def rank3(rows):
    piv={}
    for row in rows:
        a=[h%3 for h in row]
        for i,x in enumerate(a):
            if x:
                if i not in piv:
                    piv[i]=[u*pow(x,-1,3)%3 for u in a]
                    break
                a=[(u-x*v)%3 for u,v in zip(a,piv[i])]
    return len(piv)

def run():
    masks=list(product(range(4),repeat=4)); zeros=[0]*16
    raw=[(al,mask) for al in range(16) for mask in masks]
    common=Counter((u,y) for u in (0,4,8,12) for y in masks)
    for i in range(16):
        dist=Counter(query(i,s) for s in raw if s[0]%4==i%4)
        assert dist==common
    hit=[sum(count for q,count in common.items()
             if c in {z%4 for z in probes(q,zeros)[0]}) for c in range(4)]
    c=min(range(4),key=hit.__getitem__)
    expected=1-Fraction(hit[c],sum(common.values()))
    assert expected>=Fraction(1,2)
    groups=[]
    for seed in raw:
        if seed[0]%4!=c: continue
        good=[t for t in range(4) if c not in
              {z%4 for z in probes(query(c+4*t,seed),zeros)[0]}]
        groups.append((good,seed))
    assert Fraction(sum(len(g) for g,s in groups),4*len(groups))==expected
    good,seed=max(groups,key=lambda pair:len(pair[0]))
    evals=[]
    for co in product(range(3),repeat=3):
        def g(t): return (co[0]+co[1]*(t%2)+co[2]*(t>>1))%3
        db=[int(z%4==c)*g(z//4) for z in range(16)]
        v=[g(t) for t in good]; evals.append(tuple(v))
        for t in good:
            q=query(c+4*t,seed)
            assert probes(q,db)==probes(q,zeros)
    rk=rank3([[1,t%2,t//2] for t in good])
    assert len(set(evals))==3**rk and rk>=expected*3
    print('16 conditioned first-query marginal tables exactly equal, 1024 states each')
    print('zero-path hits per core cell',hit,'chosen',c,'mean good fraction',expected)
    print('fixed-seed good tails',good,'evaluation rank',rk,'distinct target tuples',len(set(evals)))
if __name__=='__main__': run()
