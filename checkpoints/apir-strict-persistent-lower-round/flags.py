"""Exact F2 subspace enumeration and numerical asymptotic checks for FLAGS."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import inf, log2
from random import Random
from envelope import A, fseq


@lru_cache(None)
def spaces(n):
    out = {frozenset([0])}
    for x in range(1,1<<n):
        out |= {a | {t^x for t in a} for a in out}
    return sorted(out, key=lambda a: (len(a), sorted(a)))


def dim(U):
    assert len(U) and not (len(U)&(len(U)-1))
    return len(U).bit_length()-1


def top(opts):
    U = max(opts,key=len)
    assert all(V<=U for V in opts)
    return U


def weight(rng,n):
    # A random flag, including a possible layer of weight zero.
    bas = [1<<i for i in range(n)]
    if n>=2:
        for i in range(10*n):
            j,k = rng.sample(range(n),2)
            bas[j] ^= bas[k]
    val = [Q(rng.randrange(6),rng.randrange(1,5)) for i in range(n)]
    w = {0:inf}
    for x,v in zip(bas,val):
        w.update({z^x:min(t,v) for z,t in w.items()})
    return w


def norm(w):
    old,s = 0,Q(0)
    for t in sorted(set(w.values())-{inf,0}):
        B = {x for x,u in w.items() if u>=t}
        assert all((x^y) in B for x in B for y in B)
        s += (t-old)*dim(B)
        old = t
    return s


def coords(n,j):
    return [sum(1<<a for a in s) for s in combinations(range(n),j)]


def star(E,i):
    return {x for x in range(1<<len(E)) if all((not (x>>k)&1) or ((z>>i)&1) for k,z in enumerate(E))}


def test_A(n,j,w,T):
    E = coords(n,j)
    H = [star(E,i) for i in range(n)]
    S = spaces(len(E))
    score = {U:sum(dim(U&h) for h in H)-T*dim(U) for U in S}
    h = dict.fromkeys(w,Q(0))
    h[0]=inf
    old = S[-1]
    for t in sorted(set(w.values())-{inf,0}):
        W = {x for x,z in w.items() if z>=t}
        score0 = max(score[U] for U in S if W<=U)
        C = top([U for U in S if W<=U and score[U]==score0])
        assert W<=C<=old
        old = C
        for x in C-{0}: h[x]=t
    assert all(h[x]>=w[x] for x in w)
    assert norm(h)*(1-j/T)<=norm(w)
    bad = [{y for y in w if any(w[y^z]>h[y] for z in hi)} for hi in H]
    for U in S:
        assert sum(bool(U&b) for b in bad)<=T*dim(U)
    return sum(map(len,bad)),sum(h[x]>w[x] for x in w)


def test_B(n,j,w,R):
    E,G = coords(n,j),coords(n,j+1)
    S = spaces(len(E))
    def D(x,i):
        return sum(1<<G.index(a|(1<<i)) for k,a in enumerate(E) if (x>>k)&1 and not (a>>i)&1)
    q = [{x:w[D(x,i)] for x in S[-1]} for i in range(n)]
    cuts = [Q(0)]+sorted(set(w.values())-{inf,0})
    # On every interval in Rt compute every affine function F_t(U).
    score = {U:Q(0) for U in S}
    b = dict.fromkeys(S[-1],Q(0))
    b[0]=inf
    old = S[-1]
    for lo,hi in zip(cuts,cuts[1:]+[inf]):
        t0 = lo/R
        V = [{x for x,a in qi.items() if a>lo} for qi in q]
        slopes = {U:R*sum(dim(U&v) for v in V)-dim(U) for U in S}
        lines = {(score[U],slopes[U]) for U in S}
        at = {t0}
        if hi<inf: at.add(hi/R)
        for (a,m),(u,v) in combinations(lines,2):
            if m!=v:
                z = t0+(u-a)/(m-v)
                if t0<z<hi/R: at.add(z)
        if hi==inf:
            assert all(slopes[U]<0 for U in S if dim(U))
            at.add(max(at)+1)
        for t in sorted(at):
            y = max(a+m*(t-t0) for a,m in lines)
            M = top([U for U in S if score[U]+slopes[U]*(t-t0)==y])
            assert M<=old
            old = M
            for x in M-{0}: b[x]=t
        if hi<inf:
            score = {U:score[U]+slopes[U]*(hi-lo)/R for U in S}
    assert old==S[0]
    assert norm(b)*(1-j*R)<=(j+1)*norm(w)
    def ratio(i,x):
        if not x or not q[i][x]: return Q(0)
        if not b[x] or q[i][x]==inf: return R
        return min(R,q[i][x]/b[x])
    for U in S:
        assert sum(max(ratio(i,x) for x in U) for i in range(n))<=dim(U)
    clipped = sum(ratio(i,x)==R for i in range(n) for x in b)
    return b,clipped,sum(wt==0 for wt in b.values())


def exact():
    rng = Random(51113)
    tests = sub = clipped = zeros = crossed = enlarged = 0
    for n,j in [(2,0),(2,1),(3,0),(3,1),(3,2),(4,1),(4,3)]:
        for _ in range(18):
            w = weight(rng,len(coords(n,j+1)))
            R = Q(rng.randrange(1,6),5*max(1,j)+1)
            T = j+Q(rng.randrange(1,11),4)
            b,c,z = test_B(n,j,w,R)
            assert all(b[x^y]>=min(b[x],b[y]) for x in b for y in b)
            c1,e1 = test_A(n,j,b,T)
            c2,e2 = test_A(n,j,weight(rng,len(coords(n,j))),T)
            tests += 1
            sub += len(spaces(len(coords(n,j))))
            clipped += c
            zeros += z
            crossed += c1+c2
            enlarged += e1+e2
    print("flag trials, subspaces per lemma pass",tests,sub)
    print("clipped, zero weights, mismatched label-points, enlarged",clipped,zeros,crossed,enlarged)
    assert min(clipped,zeros,crossed,enlarged)>0


def budget():
    from math import log
    count=0
    losses=[]
    for sign in (-1,1):
        for r in range(30,400,5):
            L=r*(log2(r)+A)
            d=round(r*r/(2*log(2)))
            for D in (round(.9*d),d,round(1.2*d)):
                F,B=fseq(L,D,2*r,sign)
                k=F.index(max(F))
                assert 2**(B[k]-L)<=1/k**2
                lost=2*k*2**(B[k]-L)+2*k*k*sum(2**(x-L) for x in B[:k])
                assert lost<1
                # j=0 omitted from the T losses in the proof. Overcharge here.
                l=-k*log2(1-lost)+1-2*sum(log2(1-j/k**2) for j in range(k))
                losses.append(l)
                count+=1
    print("parameter tests, largest single-name loss relative to F+k log k",count,round(max(losses),6))


if __name__=="__main__":
    exact()
    budget()
