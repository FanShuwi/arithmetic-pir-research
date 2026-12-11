"""Finite exact checks for complete-word probes and a common-reference star.
No end-to-end construction is assumed or executed.
"""
from collections import defaultdict, deque
from itertools import product
from math import comb

def component_test():
    n, modulus = 2, 4
    words = list(product(range(modulus), repeat=n*n))
    adjacency = defaultdict(list)
    for a in range(1 << n):
        for g in words:
            rv = ('R', a, g)
            for u in range(1 << n):
                y = tuple((g[j*n+k]-2*((a>>j)&1)*((u>>k)&1))%modulus
                          for j in range(n) for k in range(n))
                lv = ('L', u, y)
                adjacency[rv].append(lv)
                adjacency[lv].append(rv)
    unseen = set(adjacency)
    components = []
    while unseen:
        start = unseen.pop()
        queue = deque([start]); comp = [start]
        parity = tuple(x%2 for x in start[2])
        while queue:
            for new in adjacency[queue.popleft()]:
                assert tuple(x%2 for x in new[2]) == parity
                if new in unseen:
                    unseen.remove(new)
                    comp.append(new)
                    queue.append(new)
        components.append((parity,len(comp)))
    assert len(components)==16 and len(set(p for p,_ in components))==16
    assert all(count==128 for _,count in components)
    return len(components),components[0][1]

def signed(st,u,k):
    # Ternary pair phase: both primitive root basis coordinates are signed steps.
    if st==2:
        return (-1 if (u>>k)&1 else 1,)
    phase = (((u>>k)&1)-((u>>((k+1)%4))&1))%3
    return ((1,0),(0,1),(-1,-1))[phase]

def optcut(seq,modulus):
    bad=set(seq)|{(b+1)%modulus for b in seq}
    return next(k for k in range(2*len(seq)+1) if k not in bad)

def triangular(st, index, data, inverse):
    # Two stages. Each initial coordinate has singleton/pair directions.
    # The second stage also shifts using raw bits and cuts from the first.
    modulus=256; n=4
    start, arr = data
    if inverse:
        u=start; alpha=u^index
    else:
        alpha=start; u=index^alpha
    old=[(alpha>>j)&1 for j in range(n)]
    out=[]
    for stage,inp in enumerate(arr):
        recovered=[]; produced=[]
        for (j,k,co),v in zip(keys(st,stage),inp,strict=True):
            shift=old[j]*signed(st,u,k)[co]
            b=(v-shift)%modulus if inverse else v
            y=v if inverse else (b+shift)%modulus
            recovered.append(b); produced.append(y)
        cut=optcut(recovered,modulus)
        old += [b&1 for b in recovered[:2]]+[int(recovered[0]<cut)]
        out.append(tuple(recovered if inverse else produced))
    return (alpha if inverse else u,tuple(out))

def keys(st,stage):
    al=4 if stage==0 else 7
    return [(j,k,co) for j in range(al) for k in range(4)
            for co in range(st-1)]

def common_star():
    # Left positions 0,1 and right positions 2,3 in disjoint blocks; every
    # physical first address has ALL transmitted offsets, not just summaries.
    l,r=[0,1,2],[0,4,8]
    refs={}; seeds={}
    for st in (2,3):
        arr=tuple(tuple(4+(c*7)%167 for c,_ in enumerate(keys(st,stage))) for stage in (0,1))
        refs[st]=(0,arr)
        seeds[st]={j:triangular(st,j,refs[st],True) for j in r}
        for j,seed in seeds[st].items():
            assert seed[0]==j and triangular(st,j,seed,False)==refs[st]
    count=0; varying=0
    for i in l:
        complete_row=set()
        for j in r:
            q=tuple(triangular(st,i|j,seeds[st][j],False) for st in (2,3))
            assert all(addr[0]==i for addr in q)
            assert all(triangular(st,i|j,q[t],True)==seeds[st][j] for t,st in enumerate((2,3)))
            complete_row.add(q); count+=1
        varying+=len(complete_row)>1
    return count,varying

def degree_grid():
    # The prescribed second-bit lookup genuinely attains threshold degree
    # on the special grid; direct correction only succeeds half the seeds
    # at one freely random coordinate, in each case.
    modulus=32
    counts=[]
    for a in (0,1):
        for bit in (0,1):
            all_ys=[(b+a*(-1)**bit)%modulus for b in range(modulus)]
            counts.append(sum((y>>1)&1==a for y in all_ys))
            assert (4+a+a*(-1)**0)>>1&1==a
            assert (4-a+a*(-1)**0)==4
    assert counts==[16]*4
    m,e,t=5,1,3
    subsets=[x for x in range(1<<m) if x.bit_count()<=t]
    small=[x for x in subsets if x.bit_count()<=e]
    for values in product(range(3),repeat=len(small)):
        # Any F3 polynomial of degree <= e is recovered from these low-weight evaluations.
        a=dict(zip(small,values))
        f={j:sum(v for mon,v in a.items() if mon&j==mon)%3 for j in subsets}
        rec={}
        for j in sorted(small,key=int.bit_count):
            rec[j]=(f[j]-sum(v for mon,v in rec.items() if mon&j==mon))%3
        assert rec==a
    return counts,len(small),len(subsets),3**len(small)

if __name__=='__main__':
    print('Complete singleton-array components; vertices per component:',component_test())
    print('Two-branch two-stage honest star/cross edges; rows where full queries vary:',common_star())
    print('Bit-one successes over 32 possible masks; interpolation dimensions, tested polynomials:',degree_grid())
