"""Minimum directed-coordinate libraries for affine rectangular retrieval."""
from functools import lru_cache
from itertools import combinations, product, permutations
from random import Random
from collections import defaultdict
from hashlib import sha256
from matrices import bits, toggle, translate, recover
from find_matrices import solve


def trivial(p,q):
    yield list(range(p)),list(range(q))


def triples(p,q):
    for a,b in product(range(3),range(3) if q==4 else range(1)):
        yield ([(i+a)%3 if i<3 else i for i in range(p)],
               [(j+b)%3 if j<3 else j for j in range(q)])


def permute(e,p,q,x,y):
    return sum(1<<(q*x[i//q]+y[i%q]) for i in bits(e))


def build(p,q,missing,group,limit):
    try:
        data = solve(p,q,limit,holes=missing,symmetry=group)
    except ValueError as e:
        if str(e) != 'No certificate in search space':
            raise
        return None
    M = set()
    for e,a,b in data:
        for x,y in group(p,q):
            f = permute(e,p,q,x,y)
            assert not f&missing
            toggle(M,(f,sum(1<<x[j] for j in bits(a)),sum(1<<y[j] for j in bits(b))))
    F = {t for t in translate(M,q) if t[2].bit_count()<=1}
    goal = {(0,(1<<p)-1,(1<<q)-1)}
    G = translate(F,q)^goal
    assert all(a.bit_count()<=1 and not e&missing for e,a,b in G)
    assert all(b.bit_count()<=1 and not e&missing for e,a,b in F)
    assert translate(G,q)^F==goal
    if p+q>6:
        print('table',p,q,'reps',len(data),'M F G',len(M),len(F),len(G))
    return F,G


@lru_cache(None)
def tables(p,q,missing):
    assert p>=q>=2
    if p+q==8:
        assert missing==1
        # The cyclic search fixes the last entry. Move it to (0,0).
        F,G=build(p,q,1<<(p*q-1),triples,p+1)
        x,y=[(i+1)%p for i in range(p)],[(j+1)%q for j in range(q)]
        return tuple({(permute(e,p,q,x,y),sum(1<<x[i] for i in bits(a)),
                       sum(1<<y[i] for i in bits(b))) for e,a,b in side}
                     for side in (F,G))
    if p+q==7:
        assert missing==sum(1<<(i*q+i) for i in range(q))
        return build(p,q,missing,trivial,p+2)
    assert p+q<=6
    return build(p,q,missing,trivial,p*q)


@lru_cache(None)
def forbids(p,q):
    good = {}
    for e in range(1<<(p*q)):
        if e in good:
            continue
        ok = tables(p,q,e) is not None
        for x,y in product(permutations(range(p)),permutations(range(q))):
            good[permute(e,p,q,x,y)] = ok
    bad = [e for e in sorted(good) if not good[e] and all(good[e^(1<<i)] for i in bits(e))]
    assert all(good[x]==(not any((x&t)==t for t in bad)) for x in good)
    print('cuts',p,q,'good',sum(good.values()),'minimal forbidden labeled subsets',len(bad))
    return bad


def arcs(n):
    return [(i,j) for i,j in product(range(n),repeat=2) if i!=j]


def optimum(n):
    if n==7:
        return {(i,(i+1)%n) for i in range(n)}
    if n==8:
        return {(i,(i+1)%3) for i in range(3)}
    if n==9:
        return set()
    edges = arcs(n)
    N = len(edges)
    bad = set()
    for p in range(2,n-1):
        q=n-p
        for x in combinations(range(n),p):
            y=sorted(set(range(n))-set(x))
            order=list(product(x,y)) if p>=q else [(a,b) for b,a in product(y,x)]
            for t in forbids(max(p,q),min(p,q)):
                bad.add(sum(1<<edges.index(order[j]) for j in bits(t)))
    blockers=[[] for _ in edges]
    for t in bad:
        for i in bits(t):
            blockers[i].append(t^(1<<i))
    best = count = 0

    def visit(selected,available):
        nonlocal count,best
        if selected.bit_count()>best.bit_count():
            best=selected
        while (selected|available).bit_count()>best.bit_count():
            count+=1
            v=available&-available
            available^=v
            choices=available
            for residual in blockers[v.bit_length()-1]:
                y=residual&~selected
                if not y:
                    break
                if not y&(y-1):
                    choices &= ~y
            else:
                visit(selected|v,choices)
    # A nonempty missing graph can be renamed to contain (0,1).
    visit(1,(1<<N)-2)
    assert not any((t&best)==t for t in bad)
    print('enumeration n',n,'bad patterns',len(bad),'branches',count,'best mask',best)
    return {edges[i] for i in bits(best)}


def library(n,missing):
    for p in range(2,n-1):
        q=n-p
        for x in combinations(range(n),p):
            y=sorted(set(range(n))-set(x))
            absent=[(i,j) for i,j in product(x,y) if (i,j) in missing]
            if n==7:
                assert len(set(i for i,j in absent))==len(set(j for i,j in absent))==len(absent)
            if n==8:
                assert len(absent)<=1
    for e in (1,3):
        u=n*n-len(missing)
        print('n',n,'omitted',len(missing),'up bits each',u,'return words each',n+1,
              'e',e,'bits',2*(u+e*(n+1)),'padded words',2*((u+e-1)//e+n+1))

def compile_pir(n,missing):
    N = 1<<n
    left,right = defaultdict(int),defaultdict(int)
    keep = [e for e in arcs(n) if e not in missing]
    where = {e:n+i for i,e in enumerate(keep)}
    # Each machine instruction tests a conjunction of known query bits.
    # Its output packs n+1 words, each with all N unit databases in parallel.
    coeff = [sum(1<<j for j in range(N) if j|i==i) for i in range(N)]
    jobs = 0
    for I in range(N):
        J = N-1-I
        while True:
            jobs += 1
            a,b = list(bits(I)),list(bits(J))
            swap = len(a)<len(b)
            if swap:
                a,b = b,a
            P,Q=(right,left) if swap else (left,right)
            c=coeff[I|J]
            if len(b)<=1:
                P[sum(1<<i for i in a)] ^= c << (N*(b[0]+1 if b else 0))
            else:
                def edge(i,j):
                    return (j,i) if swap else (i,j)
                holes = [(i,j) for i,j in product(a,b) if edge(i,j) in missing]
                p,q=len(a),len(b)
                if n>=7:
                    p=max((n+1)//2,p)
                    q=n-p
                    x,y=[i for i,j in holes],[j for i,j in holes]
                    assert len(x)==len(set(x)) and len(y)==len(set(y))
                    a=x+[i for i in a if i not in x]
                    b=y+[j for j in b if j not in y]
                    absent=1 if n==8 else sum(1<<(i*q+i) for i in range(q))
                else:
                    absent=sum(1<<(q*a.index(i)+b.index(j)) for i,j in holes)
                F,G=tables(p,q,absent)
                assert len(a)<=p and len(b)<=q
                localL,localR=[],[]
                for i,j in product(range(p),range(q)):
                    if i<len(a) and j<len(b):
                        # An unavailable cell may not occur in any monomial.
                        key=where.get(edge(a[i],b[j]),-3)
                        localL.append(key)
                        localR.append(key)
                    elif i<len(a):
                        localL.append(a[i])
                        localR.append(-2)
                    else:
                        localL.append(-2)
                        localR.append(b[j] if j<len(b) else -1)
                for S,prog,loc,local,opp,rr in [(F,P,localL,a,b,False),(G,Q,localR,b,a,True)]:
                    for E,A,B in S:
                        known,hidden=(B,A) if rr else (A,B)
                        select=sum(1<<local[i] for i in bits(known) if i<len(local))
                        index=hidden.bit_length()-1
                        assert hidden.bit_count()<=1
                        word=opp[index]+1 if 0<=index<len(opp) else 0
                        for i in bits(E):
                            assert loc[i]!=-3
                            if loc[i]==-2:
                                break
                            if loc[i]>=0:
                                select |= 1<<loc[i]
                        else:
                            prog[select] ^= c<<(N*word)
            if J==0:
                break
            J=(J-1)&(N-1-I)
    assert jobs==3**n
    a,b=[[(k,v) for k,v in t.items() if v] for t in (left,right)]
    print('compiled',n,'jobs',jobs,'nonzero local instruction counts',len(a),len(b))
    return where,a,b


def answer(n,query,prog):
    z=0
    for m,y in prog:
        if query&m==m:
            z^=y
    N=1<<n
    return [(z>>(j*N))&((1<<N)-1) for j in range(n+1)]


def run(n,missing):
    where,P,Q=compile_pir(n,missing)
    rng=Random(123321+n)
    N=1<<n
    width=n+len(where)
    count=0
    for x in range(N):
        seeds=range(1<<width) if n==4 else [rng.getrandbits(width)]
        for L in seeds:
            a=L&(N-1)
            b=a^x
            shift=sum(1<<r for (i,j),r in where.items() if a>>i&1 and b>>j&1)
            R=L^x^shift
            assert R&(N-1)==b and R.bit_length()<=width and (R^x^shift)==L
            l=answer(n,L,P)
            r=answer(n,R,Q)
            assert recover(a,b,l,r)==1<<x
            count+=N
            if n==8 and x==197:
                data=[sha256(str(v).encode()).digest()[0]&7 for v in range(N)]
                def contract(y):
                    t=0
                    for i in bits(y):
                        t ^= data[i]
                    return t
                f,g=list(map(contract,l)),list(map(contract,r))
                z=recover(a,b,f,g)
                assert z==data[x]
                print('GF(8), target',x,'queries',hex(L),hex(R),'replies',
                      ''.join(map(str,f)),''.join(map(str,g)),'value',z)
    print('all targets, unit checks',n,count,'all seeds' if n==4 else 'one sampled seed each')


if __name__=='__main__':
    for n in range(4,10):
        missing=optimum(n)
        library(n,missing)
        if n<9:
            run(n,missing)
    print('PASS')
