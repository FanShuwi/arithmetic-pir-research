"""Exact finite stress tests of BALANCED and MOVES. Only standard library."""
from collections import Counter
from itertools import combinations, permutations, product
from fractions import Fraction

def products(v,A):
    return sum(v[z] for z in A)

def labels(w,flip):
    """All anchors. Keep both lists and the untouched bits."""
    out=[]
    for x in range(1<<w):
        L=[[x],[]]
        for d in flip:
            L=[L[0]+[y^d for y in L[1]],L[1]+[y^d for y in L[0]]]
        out.append(L)
    return out

def integers():
    # Enumerating *all independent key functions* through a basis.
    count=0
    for k,w in [(1,4),(2,5),(3,5)]:
        n=1<<w
        for assign in product(range(k+2), repeat=w):
            if not all(j in assign for j in range(1,k+2)):
                continue
            D=tuple(sum((1<<i) for i in range(w) if assign[i]==j) for j in range(1,k+2))
            a,b=labels(w,D)[0]
            assert len(set(a+b))==2**(k+1)
            for J in combinations(range(w),k):
                mask=sum(1<<i for i in J)
                A=Counter(x&mask for x in a)
                assert A==Counter(x&mask for x in b)
                # Equality of histograms on J at zero implies equality at
                # every anchor by xoring that anchor into both histograms.
                count+=1
    print('disjoint-flip integer histogram identities',count)
    # A dependent or intersecting axis is not a free shortcut.
    x=0
    a,b=labels(2,[1,3])[x]
    v=[z&1 for z in range(4)]
    assert set(a).isdisjoint(b) and len(set(a+b))==4
    assert products(v,a)==0 and products(v,b)==2
    print('overlapping directions, independent but unequal sums',a,b,products(v,a),products(v,b))

def density():
    # A planted real permutation protocol; not a small-bandwidth claim.
    # Test the double indexing using every public domain. G=Z/7.
    Q=range(7)
    U=range(2)
    a=[1,5]
    b=[2,3]
    for i in U:
        assert sorted((r+a[i])%7 for r in Q)==list(Q)
        assert sorted((r+b[i])%7 for r in Q)==list(Q)
    count=0
    wrong=0
    for mask in range(1<<(len(Q)*2)):
        D=lambda p,x:(mask>>(2*(p%7)+x))&1
        target=sum((D(p,0)+D(p,1))**2 for p in Q)
        right=sum(D(r+a[x]+b[y],x)*D(r+a[x]+b[y],y) for r in Q for x in U for y in U)
        minus=sum(D(r+b[x]+a[y],x)*D(r+b[x]+a[y],y) for r in Q for x in U for y in U)
        bad=sum(D(r+a[x]+b[y],x)*D(r+b[x]+a[y],y) for r in Q for x in U for y in U)
        assert target==right==minus
        wrong+=bad!=target
        assert target*7>=mask.bit_count()**2
        count+=1
    print('two-sign left-domain tests',count,'incorrect common-right counts',wrong)
    assert wrong>0

def seeds():
    # Check (1) over F5 with a nonconstant multiplier, palette, nonlinear H
    # and arbitrary total lookup on each of seven right addresses.
    # n=3, actual singleton sum v in Z/7, all 256 databases.
    v=[(2*(x&1)+4*((x>>1)&1)+3*((x>>2)&1))%7 for x in range(8)]
    Q=range(7)
    for x in range(8):
        assert sorted((r+v[x])%7 for r in Q)==list(Q)
    H=lambda p,c,X: (((X>>(p+c))&1)+(X&1)*((X>>p)&1)+p+c)%5
    a=lambda p,x: 1+(p*p+x)%4
    c=lambda p,x: (x//4+p)%2
    def right(r,X):
        return tuple((a((r+v[x])%7,x)*((X>>x)&1)+H((r+v[x])%7,c((r+v[x])%7,x),X))%5 for x in range(8))
    nw=0
    for X in range(256):
        Y=[right(r,X) for r in Q]
        for r in Q:
            for x in range(8):
                p=(r+v[x])%7
                z=(Y[r][x]-H(p,c(p,x),X))*pow(a(p,x),-1,5)%5
                assert z==(X>>x)&1
            # First axis 1, second axis 2, free bit 4.
            for a0,b0 in labels(3,[1,2]):
                p=(r+products(v,a0))%7
                assert p==(r+products(v,b0))%7
                assert len(set(c(p,x) for x in a0+b0))==1
                get=lambda l: Y[(r+v[l[0]])%7][l[1]]+a(p,l[0])*((X>>l[0])&1)
                for l in (a0,b0):
                    assert get(l)%5==get(l[::-1])%5
                target=lambda l: sum(a(p,x)*((X>>x)&1) for x in l)
                assert (get(a0)-get(b0))%5==(target(a0)-target(b0))%5
                nw+=1
    print('scaled F5, genuine paired parities including both signs',nw)
    for w,L in [(4,2),(5,3)]:
        # count histories by anchor and by freeze assignments, with weights
        hist=Counter()
        for choices in product(range(L+1),repeat=w):
            n=choices.count(L)
            e=sum(min(x+1,L) for x in choices)
            hist[n]+=Fraction(1,2**e)
        from math import comb
        assert sum(hist.values())==1
        assert all(hist[t]==comb(w,t)*Fraction(1,1<<L)**t*(1-Fraction(1,1<<L))**(w-t) for t in hist)

E=(0,0,0)
A=(1,0,0)
B=(0,1,0)
G=list(product(range(2),repeat=3))
def mul(X,Y):
    x,y,z=X
    a,b,c=Y
    return (x^a,y^b,z^c^(x&b))
def inv(X):
    x,y,z=X
    return x,y,z^(x&y)
def move(g,x,ds,wrong=False):
    if not ds:
        return g[x],E
    a,b=move(g,x,ds[:-1],wrong)
    c,d=move(g,x^ds[-1],ds[:-1],wrong)
    return mul(a,d), (mul(c,b) if wrong else mul(b,c))
def noncommuting():
    calls=0
    for a,b,r in product(G,repeat=3):
        p=mul(mul(a,b),r)
        aseed=mul(b,r)
        bseed=mul(mul(inv(b),a),aseed)
        assert p==mul(a,aseed)==mul(b,bseed)
        calls+=1
    assert all(len(set(mul(mul(inv(x),y),x) for x in G))<=2 for y in G)
    print('noncommuting row and column seeds checked',calls)
    assert move([E,A,B,mul(A,B)],0,[1,2])==(mul(A,B),mul(A,B))
    short=move([E,A,B,mul(B,A)],0,[1,2])
    assert short==(mul(B,A),mul(A,B)) and short[0]!=short[1]
    print('failure with only two flips and reversed move order',short)
    total=bad=0
    for w in product((A,B,E),repeat=4):
        g=[]
        for x in range(16):
            r=E
            for j,y in enumerate(w):
                if (x>>j)&1:
                    r=mul(r,y)
            g.append(r)
        for D in permutations([1,2,4,8]):
            for x in range(16):
                a,b=move(g,x,D)
                assert a==b
                c,d=move(g,x,D,True)
                bad+=c!=d
                total+=1
    print('class 2, four flips, passed',total,'transpose failures',bad)
if __name__=='__main__':
    integers()
    density()
    seeds()
    noncommuting()
