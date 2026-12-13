"""BPP tree replay. Only stdlib. This checks query compatibility, not BPP's theorem."""
from itertools import permutations, product
from collections import Counter
from fractions import Fraction
from random import Random
from math import prod
from flat_check import rank


def digits(z, which):
    return [(z >> j) & 1 for j in which]


def second(b, step, which, p):
    return [(v-2*u+t) % p for v,u,t in zip(
        *(digits((b+j*step)%p,which) for j in range(3)))]


def pattern(h,d):
    return [-2]+[(-1 if j<h else int(j==h)) for j in range(1,d)]


def coeff(j,d):
    D=2**d
    C=Counter()
    if j==0:
        if d>1:
            C.update(coeff(1,d))
        C[1]-=D
        assert not any(t%2 for t in C.values())
        return {h:t//2 for h,t in C.items()}
    for l in range(j,d):
        c=2**(d-1-l+j)
        C[l]+=c
        C[l+1]-=c
    return dict(C)


def short_shifts(b,d,p):
    D=2**d
    step=2*D
    def pos(h):
        k=(2**h-2-b//step)%D
        return k if 2*b<p else (k+1)%D-D-1
    return {h:pos(h) for h in range(1,d+1)}


def test_digits():
    # Full digit list has exactly one missing direction
    for p in (3,5,11,29,257):
        w=p.bit_length()
        L=[second(b,1,range(w),p) for b in range(p)]
        assert rank(L,p)==rank([row[:-1] for row in L],p)==w-1
        assert all(sum((1<<i)*c for i,c in enumerate(row))%p==0 for row in L)
    print("full second-difference rank is w-1 for primes 3 5 11 29 257")
    # The no-wrap ranges and integer combinations are tested independently
    cnt=0
    for d in range(1,13):
        D=1<<d
        for j in range(d):
            C=coeff(j,d)
            assert sum(map(abs,C.values()))<=2*D
            for i in range(d):
                assert sum(c*pattern(h,d)[i] for h,c in C.items())==D*(i==j)
    for d,p in [(1,131),(2,521),(3,2053),(4,8209)]:
        D=2**d
        assert p>32*D**2
        for b in range(p):
            for h,l in short_shifts(b,d,p).items():
                z=b+2*D*l
                assert 0<=z<=z+4*D<p
                assert second(z,2*D,range(d+1,2*d+1),p)==[x%p for x in pattern(h,d)]
                cnt+=1
    print("bounded no-wrap tests",cnt,"integer coefficient reconstructions through d=12")


def make_nodes(n,R,bits):
    # All root, player-order and digit choices of the tested projection
    nodes=[(j,) for j in range(n)]
    for k in range(1,R+1):
        for j in range(n):
            for path in permutations(range(n),k):
                for choices in product(bits,repeat=k-1):
                    nodes.append((j,)+tuple(zip(path,(-1,)+choices)))
    ix={path:i for i,path in enumerate(nodes)}
    order=[(ix[path[:-1]],*path[-1]) for path in nodes[n:]]
    return ix,order


def flip(s,z,root,n,p,order):
    # One actual preservation of all prefix words, without relying on the
    # formula for the final change of any path
    news=z[:n]
    news[root]^=1
    for a,(parent,i,bit) in enumerate(order,n):
        prev=z[parent] if bit<0 else (z[parent]>>bit)&1
        curr=news[parent] if bit<0 else (news[parent]>>bit)&1
        sign=1-2*((s>>i)&1)
        word=(z[a]+sign*prev)%p
        news.append((word-sign*curr)%p)
    return news


def inv(seq):
    return list(reversed(seq))


def power(seq,c):
    return (seq if c>=0 else inv(seq))*abs(c)


def exact_combination(b,which,p,j):
    # Small exact search in the selected child group, separate from
    # the integer construction for the high-digit version
    d=len(which)
    table=[second((b+l)%p,1,which,p) for l in range(p)]
    for c in product(range(p),repeat=p):
        if all(2*sum(u*row[k] for u,row in zip(c,table))%p==(k==j) for k in range(d)):
            return {l:r for l,r in enumerate(c) if r}
    raise AssertionError


def expand(s,path,z,ix,bits,p,short):
    # Executable, fully expanded elementary involutions. The selected
    # conjugation at a node is allowed to see strict ancestors only.
    root=path[0]
    i=path[1][0]
    sg=1-2*((s>>i)&1)
    D=2**len(bits)
    delta=2*D if short else 1
    base=D if short else pow(2,-1,p)
    A=power([s,s^(1<<i)],sg*(2*z[root]-1)*base)
    for h,(i,k) in enumerate(path[2:],2):
        b=z[ix[path[:h]]]
        j=bits.index(k)
        sg=1-2*((s>>i)&1)
        other=[w^(1<<i) for w in A]
        comm=A+other+inv(A)+inv(other)
        if short:
            shifts=short_shifts(b,len(bits),p)
            co={shifts[g]:c for g,c in coeff(j,len(bits)).items()}
        else:
            co=exact_combination(b,bits,p,j)
        nxt=[]
        for l,c in co.items():
            nxt+=power(A,l)+power(comm,sg*c)+power(A,-l)
        A=nxt
    return A,delta


def word_checks():
    rng=Random(12345)
    for p,bits,short,count in [(3,[0],False,8),(5,[0,1],False,6),
                                (131,[2],True,8),(521,[3,4],True,2)]:
        n=3
        ix,order=make_nodes(n,3,bits)
        paths=[k for k in ix if len(k)==4]
        moves=0
        for sample in range(count):
            path=rng.choice(paths)
            z=[rng.randrange(2 if i<n else p) for i in range(len(ix))]
            if sample<2:
                for k in range(2,len(path)):
                    z[ix[path[:k]]]=(p-1)*sample
            s=sample%8
            seq,step=expand(s,path,z,ix,bits,p,short)
            start=z
            for sign in seq:
                z=flip(sign,z,path[0],n,p,order)
            assert [i for i in range(len(z)) if z[i]!=start[i]]==[ix[path]]
            assert (z[ix[path]]-start[ix[path]])%p==step
            moves+=len(seq)
        print("prime",p,"bit positions",bits,"projected names",len(ix),
              "full depth-three words",count,"elementary involutions",moves)


def pruning():
    # Small forked tree, non-asymptotic threshold to force honest fallbacks.
    # The incoming player, digit at parent (none at root), and parent name.
    # Node 1 has a digit-1 link and is kept. At node 2, sum=2, it is cut.
    n,p,T=2,5,1
    parents=[(-1,0,None),(0,1,1),(1,0,1),(1,1,0),(2,1,0)]
    kept=[]
    depth=[]
    score=[]
    for v,(a,i,k) in enumerate(parents):
        score.append(0 if a<0 else score[a]+k)
        depth.append(1 if a<0 else depth[a]+1)
        if score[v]<=T:
            kept.append(v)
    queries=[Counter() for _ in range(4)]
    raw=[Counter() for _ in range(4)]
    plain=[Counter() for _ in range(4)]
    flags=[0]*4
    boundary_errors=Counter()
    for x in range(4):
        for a in range(4):
            u=x^a
            for Bs in product(range(p),repeat=len(kept)):
                B=[]; V=[]; predicted=[]; hat=[]
                for v,(par,i,k) in enumerate(parents):
                    sign=1-2*((u>>i)&1)
                    inp=(a&1) if par<0 else (B[par]>>k)&1
                    phi=0 if par<0 else (hat[par]>>k)&1
                    word=Bs[kept.index(v)] if v in kept else 0
                    B.append(word)
                    V.append((word+sign*inp)%p)
                    hat.append((V[-1]-sign*phi)%p if v in kept else 0)
                    predicted.append((hat[-1]+sign*phi)%p)
                    if v not in kept and par in kept and predicted[-1]!=V[-1]:
                        boundary_errors[x,a,v]+=1
                bad=V!=predicted
                flags[x]+=bad
                core=(u,tuple(V[j] for j in kept))
                plain[x][core]+=1
                raw[x][a,Bs]+=1
                queries[x][core,x if bad else -1]+=1
    M=sum(raw[0].values())
    assert all(m==plain[0] for m in plain)
    assert all(m==raw[0] for m in raw)
    assert len(plain[0])==M and 0<max(flags)<M
    tv=max(Fraction(sum(abs(h[k]-g[k]) for k in set(h)|set(g)),2*M)
           for g in queries for h in queries)
    assert tv<=2*Fraction(max(flags),M)
    for (x,a,v),value in boundary_errors.items():
        assert Fraction(value, M//4) <= Fraction(2**(depth[v]-1),2**score[v])
    print("forked pruning cases",4*M,"fallback counts",flags,
          "left TV after fallback",tv,"right TV 0","unflagged TVs 0")


if __name__=='__main__':
    test_digits()
    word_checks()
    pruning()
