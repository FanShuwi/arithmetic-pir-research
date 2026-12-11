"""Two shared integer selectors on two parity-ambiguous components, including all true local flips."""
from collections import defaultdict
from itertools import combinations,product


def run():
    tags=[0,7]; groups=[[(1,2),(3,4),(5,6)],[(8,9),(10,11),(12,13)]]
    names=[(j,) for j in range(14)]+[(g[j][0],g[k][1]) for g in groups for j,k in combinations(range(3),2)]
    def key(z,u): return sum(((z>>a)&1)<<j for j,a in enumerate(u))
    def score(z):
        errs=[sum((z>>t)&1 for t in tags)-1]
        for t,g in zip(tags,groups): errs.extend(((z>>x)&1)+((z>>y)&1)-((z>>t)&1) for x,y in g)
        return sum(x*8**j for j,x in enumerate(errs))
    fixed=[z for z in range(1<<14) if score(z)>0]
    faces=[[1<<t|sum(1<<(x if cell>>j&1 else y) for j,(x,y) in enumerate(g)) for cell in range(8)] for t,g in zip(tags,groups)]
    def hist(xs):
        buckets=[[0]*(1<<len(u)) for u in names]
        for z in xs:
            for t,u in enumerate(names): buckets[t][key(z,u)]+=1
        return tuple(tuple(row) for row in buckets)
    base=hist(fixed)
    def plus(a,b,sign=1):return tuple(tuple(i+sign*j for i,j in zip(row,col)) for row,col in zip(a,b))
    # Within each component use its physical tag and the three cross-pair tables; subtract outside counts.
    maps=[]; partials=[]
    for ci,face in enumerate(faces):
        ids=range(14+3*ci,17+3*ci); options=defaultdict(list); seq=[]
        for mask in range(256):
            obs=hist([z for j,z in enumerate(face) if mask>>j&1]);seq.append(obs)
            signature=(obs[tags[ci]][1],*(v for j in ids for v in obs[j][1:]))
            options[signature].append(mask)
        assert sum(len(x)==2 for x in options.values())==1
        maps.append(options);partials.append(seq)
    def menu(q):
        local=plus(q,base,-1); both=[]
        for ci in range(2):
            ids=range(14+3*ci,17+3*ci)
            sig=(local[tags[ci]][1],*(v for j in ids for v in local[j][1:]))
            opts=maps[ci][sig];both.append((opts[0],opts[-1]))
        return tuple(both[0][t]|(both[1][t]<<8) for t in (0,1))
    parity=sum(1<<z for z in range(8) if z.bit_count()%2)
    # Cover every state of the affected component and both a fixed and ambiguous state of the other;
    # also test both latent representatives of the same ambiguous state.
    seen={}; used=0; count=0
    for c in (0,1):
        for stable in (19,parity,255^parity):
            for mask in range(256):
                for j in range(8):
                    seeds=[0,0];seeds[c]=mask;seeds[1-c]=stable
                    def query(ss):return plus(plus(base,partials[0][ss[0]]),partials[1][ss[1]])
                    q=query(seeds);seeds[c]^=1<<j;r=query(seeds)
                    l=menu(q);rr=menu(r); assert seen.setdefault(q,l)==l and seen.setdefault(r,rr)==rr
                    i=c*8+j;sgn=1-2*((mask>>j)&1)
                    ok=[t for t in (0,1) if all(((rr[t]>>z)&1)-((l[t]>>z)&1)==sgn*(z==i) for z in range(16))]
                    assert ok;used+=len(ok)==1;count+=1
    print('actual exposed dictionary:',len(names),'names;',len(fixed),'public positive records;',len(seen),'named endpoints;',count,'honest edge occurrences; exactly one admissible common selector on',used)
if __name__=='__main__':run()
