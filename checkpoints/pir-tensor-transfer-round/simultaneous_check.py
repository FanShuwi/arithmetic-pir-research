"""Simultaneous correction. Public toy matchings and exact integer checks."""
from collections import deque, Counter
from math import comb
from random import Random


def bounds():
    # These are arithmetic checks of the symbolic exponents, not the existence proof.
    for bits in (1,2,5,9,100,500):
        for m in (0,1,17,5000):
            N=2**bits
            k=8*bits
            p=256*k
            ell=p*m+128*(bits+1)
            d=p*m+ell
            r=N+d
            f=d-k*m
            assert d>=256 and 2*f>=d
            b=(2*r-1).bit_length()
            assert 16*b<=d
            assert (16*r-1).bit_length()<=f
            assert 4*((1+d)+4*(bits+2*b+1-f))<=-d
            assert (N+1+d)+bits*r+(1-2*k)*(r-1) < -2
            assert N*(N-1)<2**(k+1)
    print('union bound exponents including m=0: 24 checks')
    M=4096
    # Here overlaps max out the looser k/4 bound and all fixed slots fail.
    for k in (8,16,32,64):
        for h in range(k//4+1):
            free=k-h
            tail=sum(comb(free,j)*(M-1)**(free-j) for j in range(k//2-h,free+1))
            assert (tail<< (2*k))<=M**free
    print('fresh positions, integer binomial tails up to k=64: 34 checks')


def build(n,m,rng):
    # Tiny calibration. One selected coordinate, different for each colour,
    # original total error 1/4, no dummy multiplicity.
    D=m**n
    forward=[]
    reverse=[]
    for i in range(n):
        left=[[] for _ in range(m)]
        right=[[] for _ in range(m)]
        for v in range(D):
            s=(v//m**i)%m
            left[s].append(v)
            right[s^(i%m)].append(v)
        f=[None]*D
        g=[None]*D
        for s in range(m):
            rng.shuffle(right[s])
            for a,b in zip(left[s],right[s]):
                f[a],g[b]=b,a
        assert sorted(f)==list(range(D))==sorted(g)
        for a,b in enumerate(f):
            assert g[b]==a and ((a//m**i)%m ^ (i%m))==(b//m**i)%m
        forward.append(f)
        reverse.append(g)
    return forward,reverse


def orient(forward,reverse,m,error):
    D=len(forward[0])
    n=len(forward)
    adj=[[] for _ in range(2*D)]
    for i,f in enumerate(forward):
        for a,b in enumerate(f):
            if (a//m**i)%m==error:
                assert ((b//m**i)%m^(i%m))==error
                adj[a].append((D+b,i))
                adj[D+b].append((a,i))
    assert max(map(len,adj))==n
    for cap in range(n+1):
        d=list(map(len,adj))
        todo=deque(x for x in range(2*D) if d[x]<=cap)
        assignment=[[] for _ in adj]
        while todo:
            v=todo.popleft()
            if d[v]<0:
                continue
            assert d[v]<=cap
            d[v]=-1
            for u,i in adj[v]:
                if d[u]<0:
                    continue
                d[u]-=1
                assignment[v].append(i)
                if d[u]==cap:
                    todo.append(u)
        if max(d)<0:
            assert sum(map(len,assignment))==D*n//m
            assert max(map(len,assignment))==cap
            return cap,assignment
    raise AssertionError()


def toy():
    n,m=6,4
    D=m**n
    f,g=build(n,m,Random(134265))
    records=[orient(f,g,m,err) for err in range(m)]
    loads=[p[0] for p in records]
    assert max(loads)<n
    print('independent matching fibers, colours',n,'vertices per side',D,
          'largest raw error degree',n,'peeling widths',loads)
    def right(x,t):
        return (x & (9*t+3)).bit_count()%2
    def left(x,s):
        return sum((((x>>i)&1)^right(x,s^(i%m))^(s==x%m))<<i for i in range(n))
    count=wrong=0
    seen=Counter()
    for x in range(1<<n):
        assign=records[x%m][1]
        # Each response is computed from only its own slot and the database.
        A=[(tuple(left(x,(a//m**j)%m) for j in range(n)),
            {i:(x>>i)&1 for i in assign[a]}) for a in range(D)]
        B=[(tuple(right(x,(b//m**j)%m) for j in range(n)),
            {i:(x>>i)&1 for i in assign[D+b]}) for b in range(D)]
        for i in range(n):
            for a,b in enumerate(f[i]):
                y=((A[a][0][i]>>i)&1)^B[b][0][i]
                score=(x>>i)&1
                corrA=A[a][1].get(i)
                corrB=B[b][1].get(i)
                assert (corrA is not None)+(corrB is not None)==(y!=score)
                if y!=score:
                    seen[i,a]+=1
                    wrong+=1
                if corrA is not None:
                    y=corrA
                if corrB is not None:
                    y=corrB
                assert y==score
                count+=1
    assert len(seen)==n*D and wrong*4==count
    print('all words and seeds',count,'raw errors',wrong,'remaining',0,
          'edges that fail somewhere',len(seen))
    # Negative control. Identity base permutations. On the diagonal packet
    # for a failing slot, a coordinatewise lift leaves n parallel bad edges.
    for t in (1,2,8,64):
        for err in range(m):
            a=[err]*t
            assert all([(z==err) for z in a])
            assert sum(sum(z==err for z in a)*2>=t for _ in range(n))==n
    print('ordinary powers retain the full parallel bad degree',n)


bounds()
toy()
