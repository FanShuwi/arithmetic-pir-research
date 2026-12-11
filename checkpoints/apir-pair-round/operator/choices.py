"""Exact layer-cake weights with cross-target selection of genuine child transitions."""
from collections import Counter
from fractions import Fraction
from itertools import product

def run():
    sites=list(product(range(4),repeat=2)); labs=range(4)
    N=len(sites)
    edges={}
    left=Counter(sites)
    for i,j in product(labs,repeat=2):
        edges[i,j]=set()
        for u,v in sites:
            a,b=u^i,v^j
            # Swap just the low bits of the privately shifted addresses.
            r=((a&~1)|(b&1),(b&~1)|(a&1))
            edges[i,j].add(((u,v),r))
        assert Counter(r for l,r in edges[i,j])==left
    total=Fraction(0);total_left=Fraction(0);total_right=Fraction(0);bins=[]
    for a,b in sites:
        possL={i:[(u,b) for u in labs if a in (u^i,u^i^1)] for i in labs}
        possR={j:[(a,v) for v in labs if v in (b^j,b^j^1)] for j in labs}
        cr={i:Fraction(len(L),N) for i,L in possL.items()}
        cc={j:Fraction(len(R),N) for j,R in possR.items()}
        probs={(i,j):Fraction(sum(r[0]==a and l[1]==b for l,r in E),N) for (i,j),E in edges.items()}
        assert all(p<=min(cr[i],cc[j]) for (i,j),p in probs.items())
        levels=sorted(set([Fraction(0)]+list(cr.values())+list(cc.values())))
        counted=0
        for low,high in zip(levels,levels[1:]):
            counted+=(high-low)*sum(cr[i]>=high and cc[j]>=high and p>0 for (i,j),p in probs.items())
        assert counted>=sum(probs.values())
        total+=counted
        total_left+=sum(cr[i]*len(L) for i,L in possL.items())
        total_right+=sum(cc[j]*len(R) for j,R in possR.items())
        bins.append(sum(bool(p) for p in probs.values()))
    assert set(bins)=={8} and total>=len(edges)
    assert total_left==total_right==4*2**2
    print('16 true private permutations of 16 sites; allowed child degrees 2/2')
    print('colors per physical midpoint',sorted(set(bins)),'of',len(edges))
    print('integrated positive-edge mass',total,'left/right native-width multipliers',total_left,total_right)
if __name__=='__main__':run()
