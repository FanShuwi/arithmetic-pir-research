"""Independent finite checks of the self-bounding, path and net operations in EVERY."""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction as Q
from math import factorial
from voltage_check import D, mul

def check_spread():
    # 4 directions on 4 anchor bits. Their pair sums are distinct. A weighted
    # walk has multiple possible transitions for a given colour.
    directions=[1,2,4,8]
    m=16
    assert len({x^y for x,y in combinations(directions,2)})==6
    ps=[Q(1,3),Q(2,3)]
    qs=[Q(1,4),Q(3,4)]
    p=lambda a:ps[a[1]]/m
    # Keep all or half of a transition depending on the two site names and colour.
    def transitions(a,side):
        x,r=a
        for i,delta in enumerate(directions):
            y=x^delta
            for s in (0,1):
                ratio=Q(1,1+((x^y^r^s^i)&1))
                yield (y,s),i,ratio*(ps[s] if side else qs[s])/4
    masses=Counter()
    reverse=Counter()
    total=Q(0)
    for a in product(range(m),range(2)):
        for b,i,w in transitions(a,0):
            for c,j,t in transitions(b,1):
                if i==j: continue
                f=p(a)*w*t
                v,=[x for d,h,x in transitions(c,0) if d==b and h==j]
                u,=[x for d,h,x in transitions(b,1) if d==a and h==i]
                assert f==p(c)*v*u
                total+=f
                masses[a[0]]+=f
                reverse[c,a[0]]+=f
    assert max(masses.values())<=Q(factorial(2),4**2)
    assert all(t<=p(c)*Q(factorial(2),4**2) for (c,_),t in reverse.items())
    print('weighted reverse walk',total,'max fixed-anchor mass',max(masses.values()))

def check_cap():
    # Small four-anchor instances. B=1/4 is chosen by hand to make a binding
    # cap. Maximise with abstentions on a subgraph with three left sites.
    # Each active anchor is used at most once. Right choices are free.
    caps=[]
    for ds in product((1,2,3),repeat=4):
        best=[0]*5
        for a in product(range(-1,4),repeat=3):
            used=[x for x in a if x>=0]
            if len(set(used))!=len(used): continue
            for zs in product(range(4),repeat=3):
                count=0
                for t in D:
                    wants=Counter()
                    for s,x in enumerate(a):
                        if x<0: continue
                        b=x^t^s
                        wants[b,zs[s]^mul(b,ds[x])]+=1
                    count+=max(wants.values(),default=0)
                best[4]=max(best[4],count)
                for x in D:
                    if x not in used: best[x]=max(best[x],count)
        diffs=[best[4]-b for b in best[:4]]
        assert min(diffs)>=0 and max(diffs)<=4 and sum(diffs)<=best[4]
        caps.append((best[4],sum(diffs)))
    print('self-bounding scores and summed drops (in units 1/16)',sorted(Counter(caps).items()))

def check_alias():
    # Tiny exact alias sampling law with mass trimmed to the first marginal.
    # Three possible labels include missing. Reference p=(1/2,1/2).
    dist=(Q(1,2),Q(1,3),Q(1,6))
    mean=Q(0)
    raw=Q(0)
    for sample in product(range(3),repeat=6):
        prob=Q(1)
        for s in sample: prob*=dist[s]
        raw+=prob*(6-sample.count(2))/6
        mean+=prob*sum(min(3,sample.count(s)) for s in (0,1))/6
    assert raw==sum(dist[:2])
    assert (raw-mean)**2<=Q(2,6)
    print('raw and retained alias mass',raw,mean)

if __name__=='__main__':
    check_spread()
    check_cap()
    check_alias()
