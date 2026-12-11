"""Birole genuine Bernoulli count subgraph, sparse Z-codes, and optimal uncoded placement."""
from itertools import combinations
from collections import Counter,defaultdict
from pathlib import Path
import json,math

def run(d,k,save):
    n=1<<d
    masks=[sum(1<<j for j in ks) for ks in combinations(range(d),k)]
    def bit(x,j):return (x>>j)&1
    def direct(*xs):
        return (len(xs),)+tuple(sum(bit(x,j) for x in xs) for j in range(d))
    dirs={direct(x):x for x in range(n)}
    data={}; ends={}; edges={}
    for x in range(n):
        a=direct(x); data[a]=[[x]]; ends[a]=('single',x)
    for K in masks:
        for o in range(n):
            if o&K:continue
            b=direct(o,o^K); pairs=[]
            for x in range(n):
                if (x & ~K)!=o:continue
                y=x^K
                assert direct(x,y)==b
                if x<y:pairs.append([x,y])
                edges[(direct(x),b)]=y
            data[b]=pairs
            ends[b]=('pair',K,o)
    induced={(a,b):dirs[delta] for a in data for b in data if (delta:=tuple(t-s for s,t in zip(a,b))) in dirs}
    assert induced==edges
    degrees=Counter(p for e in edges for p in e)
    nvert=len(data); ne=len(edges); route=(ne+nvert-1)//nvert
    slots={}; edge_list=sorted(edges)
    def augment(j,seen):
        for u in edge_list[j]:
            for t in range(route):
                slot=u,t
                if slot in seen:continue
                seen.add(slot)
                if slot not in slots or augment(slots[slot],seen):
                    slots[slot]=j;return True
        return False
    for j in range(ne):assert augment(j,set())
    route_data=defaultdict(list)
    for (u,t),j in slots.items():route_data[u].append(edges[edge_list[j]])
    assert max(map(len,route_data.values()))==route and all( len(set(u))==len(u) for u in route_data.values())
    cert=[]
    for (a,b),y in edges.items():
        x=ends[a][1]; row=next(j for j,pair in enumerate(data[b]) if x in pair)
        for u,v in [(a,b),(b,a)]:
            # Use the same row bank in either role. Check every exact integer coefficient.
            for z in range(n):
                assert (int(z in data[b][row])-int(z in data[a][0]))==int(z==y)
            assert y in route_data[u] or y in route_data[v]
            lo={x} if u==a else {x,y}
            hi=lo^{y}; assert direct(*lo)==u and direct(*hi)==v
            cert.append({'left':u,'right':v,'target':y,'left_seed':sorted(lo),'right_seed':sorted(hi),'pair_row':row})
    if save:
        path=Path(__file__).parent/'gadget.json'
        path.write_text(json.dumps({'d':d,'k':k,'addresses':[{'u':a,'type':ends[a],'linear_forms':data[a],'routing':sorted(route_data[a])} for a in sorted(data)],'edges':cert},indent=1)+'\n')
    print('d k =',d,k,'sites=',nvert,'undirected edges=',ne,'role-labeled edges=',len(cert),'targets=',n,'each target multiplicity=',set(Counter(edges.values()).values()),'routing=',route,'integer coding=',max(map(len,data.values())),'exact coefficient checks=',len(cert)*n)

if __name__=='__main__':
    run(4,2,True)
    run(5,2,False)
