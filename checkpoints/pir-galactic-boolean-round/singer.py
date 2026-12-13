"""Positive certificates with odd rotations. No numerical library required."""
from itertools import combinations
from collections import defaultdict
from random import Random

def closure(w, reps):
    m = (1<<w)-1
    return {e*(1<<j)%m for e in reps for j in range(w)}

def submasks(z):
    a = z
    while a:
        yield a
        a = (a-1)&z
    yield 0

def down(E):
    return {s for e in E for s in submasks(e)}

def solve(w,allowed,controls,degree,skip=0):
    assert w%2==1
    m = (1<<w)-1
    E = sorted(closure(w,allowed))
    A = closure(w,controls)|{0}
    images = [tuple((e<<j)%m for e in E) for j in range(w)]
    def canonical(T):
        return min(tuple(sorted(p[i] for i in T)) for p in images)
    cols, pivots = [], {}
    ids, cache = {():0}, {}
    def equation(T):
        if T not in cache:
            h = (-sum(E[i] for i in T))%m
            if h in A and h!=0:
                cache[T]=0
            else:
                cache[T]=1<<ids.setdefault(canonical(T),len(ids))
        return cache[T]
    for d in range(1+skip,degree+1):
        for T in combinations(range(len(E)),d):
            S = tuple(E[i] for i in T)
            if (-sum(S))%m not in A or canonical(T)!=S:
                continue
            col = 1
            for l in range(1,d):
                for R in combinations(T,l):
                    col ^= equation(R)
            hint = 1<<len(cols)
            cols.append(S)
            while col:
                j = col.bit_length()-1
                if not j:
                    return [s for idx,s in enumerate(cols) if hint>>idx&1]
                if j not in pivots:
                    pivots[j]=(col,hint)
                    break
                c,u = pivots[j]
                col ^= c
                hint ^= u
    return None

def verify(w,allowed,controls,degree,reps):
    # Expand the full set of rotations and check all coefficients directly.
    m = (1<<w)-1
    assert reps
    R = set()
    for S in reps:
        assert len(S)==len(set(S)) and 1<=len(S)<=degree
        for j in range(w):
            R ^= {tuple(sorted((e<<j)%m for e in S))}
    Z = set()
    for S in R:
        for selector in range(1<<len(S)):
            T = tuple(v for j,v in enumerate(S) if selector>>j&1)
            Z ^= {T}
    assert () in Z
    Z.remove(())
    L = Z
    h = lambda S:(-sum(S))%m
    assert {S for S in L if h(S)==0}=={S for S in R if h(S)==0}
    masks = {e for S in R|L for e in S}
    assert masks<=closure(w,allowed)
    H = [{h(S) for S in U} for U in (L,R)]
    assert H[0]|H[1]<=closure(w,controls)|{0}
    keys = down(masks)
    parts = [len(down(B)|{0}) for B in H]
    print("w",w,"query orbit representatives",sorted(allowed),
          "controls",sorted(controls),"table degree",max(map(len,R)))
    print("representatives",len(reps),"terms L R",len(L),len(R),
          "masks",len(masks),"widths",len(keys),len(keys),*parts,
          "total",2*len(keys)+sum(parts))
    return (L,R),keys

def field9(banks,keys):
    # Concrete field F_2[t]/(t^9+t^4+1) and query/answer bit packing.
    m = 511
    power = [1]
    for _ in range(m):
        x = power[-1]<<1
        power.append(x^(529 if x&512 else 0))
    assert power[m]==1 and set(power)==set(range(1,512))
    lg = {a:j for j,a in enumerate(power[:m])}
    def powf(a,e):
        if e==0:
            return 1
        return power[lg[a]*e%m] if a else 0
    def mul(a,b):
        return power[(lg[a]+lg[b])%m] if a and b else 0
    def code(E):
        orbits = {}
        for e in sorted(E):
            O = tuple(sorted(closure(9,[e])))
            assert set(O)<=E
            orbits[O[0]]=O
        assert sum(map(len,orbits.values()))==len(E)
        return orbits
    def from_reps(B,E):
        out = {}
        for j,O in code(E).items():
            v=B[j]
            a=j
            for _ in O:
                out[a]=v
                v=mul(v,v)
                a=2*a%m
            assert v==B[j] and a==j
        return out
    def checkpack(B):
        # Each representative lies in the subfield of its orbit length.
        assert from_reps(B,set(B))==B
    random=Random(1213)
    def masks():
        Q={}
        for j,O in code(keys).items():
            r=random.randrange(1<<len(O))
            Q[j]=power[(r-1)*m//((1<<len(O))-1)] if r else 0
        return from_reps(Q,keys)
    def evalp(C,i):
        z=0
        for h,a in C.items():
            z^=mul(a,powf(i,h))
        return z
    def answer(B,Q,X,offset):
        R={v:0 for v in down({-sum(S)%m for S in B})|{0}}
        for z in X:
            if offset:
                R[0]^=1
            lookup={}
            for e in keys:
                h=0
                for d in submasks(e):
                    h^=mul(Q[d],powf(z,e-d))
                lookup[e]=h
            checkpack(lookup)
            parts=defaultdict(int)
            for S in B:
                t=1
                for j in S:
                    t=mul(t,lookup[j])
                parts[-sum(S)%m]^=t
            for h,b in parts.items():
                for d in submasks(h):
                    R[d]^=mul(b,powf(z,h-d))
        checkpack(R)
        return R
    tests=0
    for i,X in [(0,{0,4,42}),(511,{17,511}),(33,{0,1,2,3})]+[
        (random.randrange(512),set(random.sample(range(512),j))) for j in ((5,21,54,512) if len(banks[0])<10000 else (5,))]:
        Q=masks()
        Q2={h:v^powf(i,h) for h,v in Q.items()}
        checkpack(Q2)
        f=evalp(answer(banks[0],Q,X,True),i)
        g=evalp(answer(banks[1],Q2,X,False),i)
        assert f in (0,1) and g in (0,1) and (f^g)==(i in X)
        tests+=1
    print("GF(512) protocol tests",tests)

if __name__=="__main__":
    for k,r,A,H,d in [
        (2,2,{3,9,17},{1,3,5,9,17},4),
        (2,2,{1,9,17},{1,3,5,9,17},5),
        (3,1,{1,3,5,7,9,11,13,19,21,25,37},{1},4),
    ]:
        assert max(map(int.bit_count,A))==k
        assert max(map(int.bit_count,H))==r
        sol=solve(9,A,H,d,(8-r)//k)
        tables,keys=verify(9,A,H,d,sol)
        field9(tables,keys)
