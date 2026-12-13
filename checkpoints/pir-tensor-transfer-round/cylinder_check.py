"""Exact small consistency checks for CYLINDERS and FANOUT. Stdlib only."""
from itertools import combinations, product
import random
from collections import Counter
rng=random.Random(8816)

def rank(rows,p):
    base={}
    for row in rows:
        w=[x%p for x in row]
        for j in range(len(w)):
            c=w[j]
            if not c: continue
            if j in base:
                w=[(u-c*v)%p for u,v in zip(w,base[j])]
            else:
                b=pow(c,-1,p)
                base[j]=[(u*b)%p for u in w]
                break
    return len(base)

def masks(n,k):
    return [sum(1<<i for i in S) for S in combinations(range(n),k)]

def subs(M):
    u=M
    while True:
        yield u
        if not u: break
        u=(u-1)&M

def cylinders():
    # In a tree alignment each observation omits a whole block. Test ALL
    # cylinder generators instead of a particular protocol.
    for m,h in [(2,3),(4,2),(8,1)]:
        n=m*h
        d=1<<n
        row=[[int(i&~(((1<<h)-1)<<(b*h))==j)
              for b in range(m) for j in subs((d-1)^(((1<<h)-1)<<(b*h)))]
             for i in range(d)]
        dim=d-((1<<h)-1)**m
        for p in [2,3,7]:
            assert rank(row,p)==dim
        print('all cylinder indicators',m,h,'points',d,'exact rank',dim,'crude',m*(d>>h))

def layering():
    # The messages are independent.  The Boolean mixed difference must work
    # with no hypotheses on the carry bits of their integer sum.
    p,k=4,2
    J=masks(p,k)
    ell=len(J).bit_length()
    count=0
    for g in product([0,1],repeat=len(J)):
        W=[sum(b for j,b in zip(J,g) if j&z==j) for z in range(1<<p)]
        layers=[[v>>j&1 for v in W] for j in range(ell)]
        for j,b in zip(J,g):
            for t in range(1<<p):
                Z=[sum((-1)**s.bit_count() * lay[t^s] for s in subs(j))
                   for lay in layers]
                z=sum(v<<d for d,v in enumerate(Z))
                assert z==b*(-1)**(k-(t&j).bit_count())
                for q in [2,3,5,7]:
                    assert (Z[0] if q==2 else z)%q==z%q
                count+=1
    print('integer bit layers',ell,'signed corner tests',count)

def directed():
    # Verify the conditional-mode error argument by exact integer counting
    # without any floating point entropy computations.
    L=4
    cases=0
    for _ in range(240):
        d=[rng.randrange(1<<L)|(1<<i) for i in range(L)]
        Z=[]
        for D in d:
            tab={j:rng.randrange(3) for j in subs(D)}
            Z.append([tab[x&D] for x in range(1<<L)])
        dep=[sum(1<<i for i in range(L) if i!=j and
                 any(z[x]!=z[x^(1<<i)] for x in range(1<<L))) for j,z in enumerate(Z)]
        # denominators 16 for prediction error
        e=[sum(z[x]!=z[x^(1<<j)] for x in range(1<<L) if not x&(1<<j))
           for j,z in enumerate(Z)]
        for A in range(1<<L):
            R=A
            while R:
                sources=sum(1<<j for j in range(L) if R>>j&1 and not (dep[j]&R))
                if not sources: break
                R^=sources
            if R: continue
            result=Counter(tuple(z[x] for j,z in enumerate(Z) if A>>j&1)
                           for x in range(1<<L))
            # H=log2(16)-(sum_c c log2 c)/16. Compare after exponentiation.
            prod=1
            for c in result.values(): prod*=c**c
            assert prod<<(sum(b for j,b in enumerate(e) if A>>j&1))<=16**16
            cases+=1
    print('acyclic subsets, exact entropy checks',cases)

def saturated():
    # Column rank of D signed tests across q hidden coordinates.
    # A deliberately mixing left accumulator, calculated AFTER coupling.
    for p in [2,5]:
        n,k,h=4,1,3
        m=1<<k
        d=1<<(m*h)
        b=m*(d>>h)
        D=len(masks(n,k))
        Z=[]
        for j in range(D):
            # Make an arbitrary linear cylinder for each t. The entire
            # vector for a given corner is shared across missing bits.
            shifts=[rng.randrange(d) for _ in range(D)]
            C=[]
            for t in range(m):
                C.append([[rng.randrange(p) for _ in range(d)] for v in range(d>>h)])
            rows=[]
            for i in range(d):
                row=[int((i^shifts[j])==z) for z in range(d)]
                for t in range(m):
                    idx=(i&((1<<(h*t))-1)) | ((i>>((t+1)*h))<<(h*t))
                    row=[(z+v)%p for z,v in zip(row,C[t][idx])]
                rows.append(row)
            Z.append(rank(rows,p))
        assert min(Z)>=d-b
        print('on-block ranks char',p, Z,'theory requires at least',d-b)

if __name__=='__main__':
    cylinders()
    layering()
    directed()
    saturated()
