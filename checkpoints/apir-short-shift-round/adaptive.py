"""An adaptive check of CUTS with nonlinear reversible encoding, over F2."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
from functools import cache


def dot(x,y):
    return (x & y).bit_count()&1


def span(words):
    vals = [0]
    for w in words:
        if w not in vals:
            vals += [x^w for x in vals]
    return frozenset(vals)


def dim(A):
    s = len(A)
    assert s and s&(s-1)==0
    return s.bit_length()-1


def outer(u,v):
    return sum(v<<(3*i) for i in range(3) if u>>i&1)


def mv(M,u):
    return sum(dot(M,outer(u,1<<i))<<i for i in range(3))


points = tuple(range(1,8))
space = frozenset(range(8))
planes = [frozenset(x for x in space if not dot(x,u)) for u in points]
allsubs = [frozenset([0])]+[span([x]) for x in points]+planes+[space]


def basis():
    invertibles = [M for M in range(512) if all(mv(M,u) for u in points)]
    start = next(M for M in invertibles if M^1 in invertibles)
    L = [start,start^1]
    for M in invertibles:
        if M not in span(L):
            L.append(M)
    assert len(L)==9
    return L


M = basis()
def address(x,b):
    return x^int(x in (2,3) and b)
def data(Y):
    return sum(dot(M[address(x,Y&1)],Y)<<x for x in range(9))


@cache
def plan(x,b,u,full):
    target=M[address(x,b)]
    P=tuple(sorted(mv(target,a) for a in points if not dot(a,u)))
    assert len(set(P))==3 and P[0]^P[1]==P[2]
    # First test (bit 0 of the array) was already taken by L.
    if full:
        L=tuple(outer(u,z) for z in (1,2,4))
        R=tuple(outer(z,v) for z in (1,2,4) for v in P[:2])
        assert target in span(L+R)
        D=next(i for i in range(512)
               if xor((L+R)[j] for j in range(9) if i>>j&1)==target)
    else:
        L=(outer(u,1),)
        R=(outer(2,P[0]),)
        D=None
    return P,L,R,D


def xor(it):
    a=0
    for b in it:a^=b
    return a


def output(tests,Y):
    return sum(dot(Y,z)<<i for i,z in enumerate(tests))


def actual():
    values=[data(Y) for Y in range(512)]
    assert len(set(values))==512
    assert all(dot(X,3)==(Y&1) for Y,X in enumerate(values))
    assert any(values[a]^values[b]!=values[a^b] for a,b in product(range(512),repeat=2))
    print('target basis',M,'bijective nonlinear',len(set(values)))
    costs=Counter()
    checked=0
    for Y,X in enumerate(values):
        base=None
        for x in range(9):
            left,right=Counter(),Counter()
            bad=0
            for u,full in product(points,(0,1)):
                b=Y&1
                P,L,R,D=plan(x,b,u,full)
                row=output(L,Y)
                col=output(R,Y)
                left[b,u,full,row]+=1
                right[P[:2],full,col]+=1
                if full:
                    assert dot(D,row+(col<<3))==(X>>x)&1
                else:
                    bad+=sum(int(guess!=(X>>x)&1) for guess in (0,1))
                # First query is fixed, L replies with b.
                # Next requests 3+1 and 6+1 bits, then answers 3+6 or 1+1.
                costs[1+4+7+len(L)+len(R)]+=1
                checked+=1
            assert F(bad,28)==F(1,4)
            if base is None:base=left,right
            assert base==(left,right)
    print('all addresses, arrays and (u,full)',checked,'TV=0,0',
          'error=1/4','bits',sorted(costs.items()))


def intersections():
    # Before conditioning the fixed first row direction is too dense.
    A=span([1])
    Us=[span((1,u)) for u in points]
    assert all(V>=A for V in Us)
    # All remaining candidate left subspaces are W/A for W containing A.
    left=max(F(sum(dim(V&W)-1 for V in Us),7*(dim(W)-1))
             for W in allsubs if W>A)
    right=max(F(sum(dim(V&W) for V in planes),7*dim(W))
              for W in allsubs if dim(W))
    assert (left,right)==(F(3,7),F(2,3))
    print('after 3 exposed bits, maximum densities',str(left),str(right))
    disjoint=hit=leafpairs=0
    # Cells with equal first bit have equal coefficients but may have different
    # answer labels, so evaluate all eight cells.
    for prefix,x in product(range(8),range(9)):
        databases=range(prefix,512,8)
        assert len(databases)==64
        leaves=[]
        for u,full in product(points,(0,1)):
            _,L,R,_=plan(x,prefix&1,u,full)
            A=span(w>>3 for w in L+R)
            outputs=tuple(output(L+R,Y) for Y in databases)
            counts=Counter(outputs)
            assert set(counts.values())=={64>>dim(A)}
            leaves.append((A,outputs,counts))
        for (A,xs,C),(B,ys,D) in product(leaves,repeat=2):
            m=dim(A&B)
            pairs=Counter(zip(xs,ys))
            # All positive-probability joint leaves have the same ratio
            # 2^m to their probabilities on independent data.
            for (a,b),k in pairs.items():
                assert 64*k == (C[a]*D[b])<<m
            if m:
                hit+=1
                assert len(pairs)<len(C)*len(D)
            else:
                disjoint+=1
                assert len(pairs)==len(C)*len(D)
                leafpairs+=len(pairs)
    assert disjoint and hit
    print('tape pairs with zero, positive intersection',disjoint,hit,
          'leaf pairs on disjoint tapes',leafpairs)


if __name__=='__main__':
    actual()
    intersections()
