"""All integer table cells, both roles, and the components prediction in a 4-index-bit cube."""
from itertools import combinations
from collections import defaultdict,Counter

def main():
 d=4;n=2**d
 for name,extra in [('singletons',[]),('path',[3,6,12]),('all-pairs',[sum(1<<j for j in js) for js in combinations(range(d),2)])]:
    tables=[0,1,2,4,8]+extra
    def vec(x):return tuple(int(x&u==g) for u in tables for g in range(n) if g&~u==0)
    left=[vec(x) for x in range(n)]
    right=defaultdict(list)
    for x,y in combinations(range(n),2):
        add=tuple(a+b for a,b in zip(left[x],left[y]))
        right[add].append((x,y))
    for r,pairs in right.items():
        x0,y0=pairs[0];k=x0^y0
        comp=[1<<j for j in range(d) if k&(1<<j)]
        for table in tables:
            group=[c for c in comp if c&table]
            if group: comp=[c for c in comp if c not in group]+[sum(group)]
        assert len(pairs)==2**(len(comp)-1)
        for x,y in pairs:
            for a,b in [(x,y),(y,x)]:
                assert all(l+x==s for l,x,s in zip(vec(a),vec(b),r))
                assert all((int(t in (a,b))-int(t==a))==int(t==b) for t in range(n))
    print(name,'honest projected pair sites',len(right),'histogram of #unordered pairs per site',sorted(Counter(map(len,right.values())).items()))
if __name__=='__main__': main()
