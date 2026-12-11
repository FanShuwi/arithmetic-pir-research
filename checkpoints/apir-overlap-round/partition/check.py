"""Exact checks of shared-root rectangles, forest cut duals, and the nonlinear charge."""
from itertools import combinations
from math import ceil

def balanced_test(K,Z):
    # Secondary tables expose the overlap identifier, the total, and arbitrary redundant bits.
    labs = [(s,x,y) for s in range(Z) for x in range(K) for y in range(K)]
    names = [
        lambda s,x,y: (s,x),
        lambda s,x,y: (s,y),
        lambda s,x,y: (s,),
        lambda s,x,y: (),
        lambda s,x,y: (x%2,s%2),
        lambda s,x,y: (y//2,),
    ]
    domains=[sorted({name(*i) for i in labs}) for name in names]
    def counts(seed):
        return tuple(sum(name(*i)==val for i in seed) for name,dom in zip(names,domains) for val in dom)
    ds = {i: counts({i}) for i in labs}
    q0 = counts({(s,j,j) for s in range(Z) for j in range(K)})
    lefts,rights=set(),set()
    for s,x,y in labs:
        permutation=list(range(K))
        if x:
            permutation[x],permutation[0]=permutation[0],permutation[x]
        elif y==0:
            permutation[1],permutation[0]=permutation[0],permutation[1]
        seed={(t,j,permutation[j] if t==s else j) for t in range(Z) for j in range(K)}
        assert counts(seed)==q0
        if x:
            seed.remove((s,x,0))
            seed.add((s,0,0))
        i=(s,x,y)
        assert i not in seed
        ql=counts(seed)
        assert ql==tuple(v+a-b for v,a,b in zip(q0,ds[s,0,0],ds[s,x,0]))
        seed.add(i)
        qr=counts(seed)
        assert qr==tuple(v+a for v,a in zip(q0,ds[s,0,y]))
        assert qr==tuple(v+a for v,a in zip(ql,ds[i]))
        lefts.add(ql)
        rights.add(qr)
    assert len(lefts)==1+Z*(K-1)
    assert len(rights)==Z*K
    w=ceil(Z*K*K/(len(lefts)+len(rights)))
    assert w==ceil(K*K/(2*K-1))
    print("K,Z,labels,left/right sites,certified width",K,Z,len(labs),len(lefts),len(rights),w)

def forests(L,R):
    E=[(x,L+y) for x in range(L) for y in range(R)]
    width=ceil(L*R/(L+R-1))
    groups=[set() for _ in range(width)]
    def component(g,x):
        seen={x}
        front=[x]
        while front:
            a=front.pop()
            for u,v in g:
                if a!=u and a!=v:
                    continue
                other=u^v^a
                if other not in seen:
                    front.append(other)
                    seen.add(other)
        return seen
    from collections import deque
    for edge in E:
        predecessor = {edge: None}
        queue = deque([edge])
        while queue:
            current = queue.popleft()
            x,y = current
            accepting = None
            for color, group in enumerate(groups):
                if current in group:
                    continue
                if y not in component(group,x):
                    accepting = color
                    break
                for evicted in sorted(group):
                    if evicted in predecessor or y in component(group-{evicted},x):
                        continue
                    predecessor[evicted] = (current,color)
                    queue.append(evicted)
            if accepting is not None:
                break
        else:
            raise AssertionError("no augmenting path")
        while predecessor[current] is not None:
            prev,old = predecessor[current]
            groups[old].remove(current)
            groups[accepting].add(current)
            current,accepting = prev,old
        groups[accepting].add(current)
    checks=0
    for g in groups:
        for e in g:
            left_side=component(g-{e},e[0])
            for x,y in g:
                c=int(x in left_side)-int(y in left_side)
                assert c==int((x,y)==e)
                checks+=1
    print("L,R,partition sizes,exact integer cut-duality checks",L,R,list(map(len,groups)),checks)

def truth_tables():
    # Three independent bits; every pair of Boolean server truth tables, all targets.
    c=3
    m=1<<c
    mask=(1<<m)-1
    targets=[sum(((X>>i)&1)<<X for X in range(m)) for i in range(c)]
    def corr(f,t):
        return m-2*(f^t).bit_count()
    ans=[0,0,0]
    for f in range(1<<m):
        rho=[corr(f,t) for t in targets]
        assert sum(a*a for a in rho)<=m*m
        for g in range(f+1):
            parts=(f&g,f&(mask^g),(mask^f)&g,(mask^f)&(mask^g))
            for i,t in enumerate(targets):
                if any((x&t) and (x&(mask^t)) for x in parts):
                    continue
                if f^g in (t,mask^t):
                    ans[0]+=1
                elif f in (t,mask^t) or g in (t,mask^t):
                    ans[1]+=1
                else:
                    assert abs(rho[i])+abs(corr(g,t))>=m
                    assert 2*(rho[i]**2+corr(g,t)**2)>=m*m
                    ans[2]+=1
    print("3-bit databases, all unordered scalar truth-table pairs; XOR, projection-only, nonlinear-only recoveries",ans)

if __name__=='__main__':
    for k,z in [(2,2),(4,2),(4,4)]:
        balanced_test(k,z)
    for l,r in [(2,2),(2,4),(4,4),(4,8)]:
        forests(l,r)
    truth_tables()
