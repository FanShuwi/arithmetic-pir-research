"""Enlarge the literal archived eight-address certificate at its original dense counts."""
from collections import Counter
from itertools import product
from pathlib import Path
import json


def run():
    n=11; N=2**n
    # x uses physical bit 0 plus bits 3..6. y uses 1,2,7..10.
    X=(0,3,4,5,6); Y=(1,2,7,8,9,10); A=2**len(X); B=2**len(Y)
    def physical(word,places):return sum(((word>>d)&1)<<p for d,p in enumerate(places))
    Xs=[physical(j,X) for j in range(A)]; Ys=[physical(j,Y) for j in range(B)]; b=1
    bitmasks=[sum(1<<z for z in range(N) if z&(1<<j)) for j in range(n)]
    def full(s):
        total=s.bit_count(); out=[total]
        for mask in bitmasks:
            ones=(s&mask).bit_count();out.extend((total-ones,ones))
        return tuple(out)
    def compressed(s):
        t=full(s);return (t[0],*t[2::2])
    def add(u,v):return tuple(x+y for x,y in zip(u,v))
    def sub(u,v):return tuple(x-y for x,y in zip(u,v))
    D=[compressed(1<<i) for i in range(N)]; dlookup={d:i for i,d in enumerate(D)}
    mid=(N//2,)+(N//4,)*n
    parity_cache={}
    def balanced(mask,point,value):
        assert mask.bit_count()>=2
        const=value^((mask&point).bit_count()%2)
        key=mask,const
        if key not in parity_cache:
            parity_cache[key]=sum(1<<z for z in range(N) if ((z&mask).bit_count()%2)^const)
            assert compressed(parity_cache[key])==mid
        return parity_cache[key]
    left={x:add(mid,sub(D[b],D[x])) for x in Xs};right={y:add(mid,D[b|y]) for y in Ys}
    edges={}; owners={}; W=(A*B+A+B-1)//(A+B)
    def put(lo,hi,i,seed,owner):
        assert not seed&(1<<i) and compressed(seed)==lo and compressed(seed^(1<<i))==hi
        assert full(seed)==full((seed^(1<<i))^(1<<i))
        edges[lo,hi]=(i,seed);owners[lo,hi]=owner
    for ix,x in enumerate(Xs):
        for iy,y in enumerate(Ys):
            i=x|y
            if x==b:
                s=balanced((1<<X[0])|(1<<Y[0]),i,0)
            else:
                xbit=(x^b)&-(x^b);ybit=y&-y if y else 1<<Y[0]
                s=balanced(xbit|ybit,x,1)
                assert s&(1<<x) and not s&(1<<b)
                s ^= (1<<x)|(1<<b)
            owner=left[x] if (iy-ix*W)%B<W else right[y]
            put(left[x],right[y],i,s,owner)
    old=json.loads((Path(__file__).resolve().parents[1]/'baseline/unwrapped-linear/certificate.json').read_text())
    oldsites={add(mid,tuple(e[k])+(0,)*8) for e in old for k in ('q','end')}
    tops=oldsites-set(left.values())-set(right.values());assert len(tops)==2
    for entry in old:
        lo=add(mid,tuple(entry['q'])+(0,)*8);hi=add(mid,tuple(entry['end'])+(0,)*8)
        i=sum(bit<<j for j,bit in enumerate(entry['i']))
        if (lo,hi) in edges:
            assert edges[lo,hi][0]==i;continue
        # lo = mid + delta_v. Both v and i must be absent in a seed with balanced counts.
        v=dlookup[sub(lo,mid)]
        assert i!=v
        mask=next((1<<a)|(1<<c) for a in range(n) for c in range(a+1,n)
                  if (((v^i)&((1<<a)|(1<<c))).bit_count()%2)==0)
        s=balanced(mask,v,0)|(1<<v)
        put(lo,hi,i,s,hi)
    allsites=set(left.values())|set(right.values())|tops
    actual={(lo,hi):dlookup[sub(hi,lo)] for lo in allsites for hi in allsites if sub(hi,lo) in dlookup}
    assert actual=={e:label for e,(label,_) in edges.items()}
    assert oldsites<=allsites and len(oldsites)==8
    occupancy=Counter(owners.values());assert max(occupancy.values())<=W
    multi=Counter(Counter(actual.values()).values())
    print('old balanced center=',mid,'; all 8 absolute addresses and 16 original undirected edges retained')
    print(f'actual induced sites={len(allsites)} edges={len(edges)} role-labelled edges={2*len(edges)} colors={len(set(actual.values()))}; multiplicity histogram={dict(sorted(multi.items()))}')
    print(f'32-by-64 subrectangle enforces width >= {W}; fixed routing of every real edge, including both upper attachments, has load {max(occupancy.values())}; exact optimum {W}')

if __name__=='__main__':run()
