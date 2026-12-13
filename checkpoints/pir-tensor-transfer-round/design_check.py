"""Boolean and projective checks. Exact arithmetic, no external packages."""
from itertools import product
from collections import Counter
from math import prod
from carry import gf, gfrank, xs


def bits(x):
    while x:
        yield x & -x
        x &= x-1


def subs(x):
    s = x
    while True:
        yield s
        if not s:
            break
        s = (s-1) & x


def xor_family(members):
    out=set()
    for obj in members:
        out.symmetric_difference_update((obj,))
    return out


def cover_test(w,keys,L,R):
    n=len(keys)
    # Terms are (point set,mask set) binary tuples.
    full=(1 << w)-1
    U=[0]*(1<<n)
    for j in range(1,1<<n):
        U[j]=U[j&(j-1)] | keys[(j&-j).bit_length()-1]
    def expand():
        yield from L
        for x,y in R:
            for j in subs(y):
                yield x|U[y^j], j
    assert xor_family(expand())=={(full,0)}
    def C(F):
        return xor_family(y for x,y in F if (x|U[y])==full)
    cl,cr=C(L),C(R)
    rL=max(x.bit_count() for x,y in L)
    rR=max(x.bit_count() for x,y in R)
    assert rL<w and rR<w
    def covers(c):
        return lambda x: sum(1 for y in c if y & ~x == 0) % 2
    assert all(covers(cl)(z)^covers(cr)(z^((1<<n)-1)) for z in range(1<<n))
    for f,g in ((cl,cr),(cr,cl)):
        assert 0 not in f and len(g)%2
        for j in range(1,1<<n):
            assert (sum(1 for y in g if j&~y==0)&1) == (j in f)
        for j in f:
            if not any(i&~j==0 for i in f if i!=j):
                h=Counter(i&j for i in g)
                assert all(h[b]%2==(b!=0) for b in subs(j))
    d=(w-rL+max(map(int.bit_count,keys))-1)//max(map(int.bit_count,keys))
    test=0
    for weights in product([1<<j for j in range(d.bit_length())],repeat=w):
        if sum(weights)-w>=d:
            continue
        test+=1
        assert sum(all(sum(1 for b in bits(I) if keys[b.bit_length()-1] & (1<<j))%t==0
              for j,t in enumerate(weights)) for I in cr)%2
    print('design w keys rL rR covering terms d tests',w,n,rL,rR,len(cl),len(cr),d,test)


def design_tests():
    # Sharp cyclic singleton lift.
    L={(j,7^j) for j in (1,2,4)}
    cover_test(3,[1,2,4],L,L)
    # One more lift with independent replicas.
    sub=lambda p,i:1<<((i+p+1)%7)
    F=xor_family((1<<p|sub(p,i)|sub(p+3,j),
              sum(sub(p,k) for k in range(3) if i!=k)|
              sum(sub(p+3,k) for k in range(3) if j!=k))
              for p,i,j in product(range(7),range(3),range(3)))
    cover_test(7,[1<<i for i in range(7)],F,F)
    # Unbalanced roles: add y_S on one side, y_S+x^S on the other.
    cover_test(7,[1<<i for i in range(7)]+[11,12],F^{(0,128),(0,256)},
               F^{(0,128),(11,0),(0,256),(12,0)})
    # More stringently, replace a single output on the linear cube with
    # a nontrivial orientation of each mixed monomial between two roles.
    L=set(); R=set()
    for z in range(16):
        f,side=(L,z) if z.bit_count()<=1 else (R,z^15)
        for b in subs(side):
            f.symmetric_difference_update(((b,15^b),))
    cover_test(4,[1,2,4,8],L,R)
    # Fake top-only example, K4.
    keys=[3,5,9,6,10,12]
    def cover(y):
        return all(any(1<<i & e and 1<<j & y for j,e in enumerate(keys)) for i in range(4))
    def fun(y):
        return int(cover(y) and (not cover(63^y) or (y&1)))
    mon=[s for s in range(64) if sum(map(fun,subs(s)))%2]
    assert all(cover(s) for s in mon)
    assert all(fun(y)^fun(63^y)==1 for y in range(64))
    # x=1 at precisely positions 0,1. Full identity with r=0 would
    # require invariance under edge 01.
    bad=next(y for y in range(64) if fun(y)^fun(y^1))
    print('K4 only top passes, monomials, witness y',len(mon),bad)


def pgl(n=3):
    q=1<<n
    mul,powf=gf(n)
    line=range(q+1)  # q stands for infinity
    def apply(a,b,c,d,z):
        if z==q:
            top,bot=a,c
        else:
            top,bot=mul(a,z)^b,mul(c,z)^d
        return mul(top,powf(bot,q-2)) if bot else q
    G={tuple(apply(a,b,c,d,z) for z in line)
       for a,b,c,d in product(range(q), repeat=4) if mul(a,d)!=mul(b,c)}
    assert all(len(set(g))==q+1 for g in G)
    assert len(G)==q*(q-1)*(q+1)
    # Inversion together with the two exceptions is a legal T.
    def Tx(x,z):
        if x in (0,q):
            return z
        if z in (0,q):
            return q-z
        return mul(mul(x,x),powf(z,q-2))
    for i in line:
        assert {tuple(Tx(g[i],z) for z in g) for g in G}==G
    counter=Counter()
    def col(z,R,i):
        return int(i==R) if z==q else powf(z,i)
    for R in range(q):
        S=q-1-R
        mats=[[[mul(col(z,R,i),col(z,S,j)) for z in line] for j in subs(S)] for i in subs(R)]
        for e in line:
            def power(x):
                return int(x==q) if e==q else (0 if x==q else powf(x,e))
            ranks=set()
            for g in G:
                row=[power(x) for x in g]
                M=[[xs(mul(a,b) for a,b in zip(entry,row)) for entry in rr] for rr in mats]
                rank=gfrank(M,mul,powf,q)
                ranks.add(rank)
                counter[rank]+=1
            assert len(ranks)==1 and max(ranks)<=2
    print('group permutations, ranks of moment matrices',len(G),sorted(counter.items()))


def normalized(n,D,rL,rR):
    # ARC averaged formal system in the binary slot basis.
    # Each coefficient has binary incidence, so solvability over GF(2^n)
    # is equivalent to solvability over GF(2).
    M=2**n-1
    piv={}
    def add(x):
        while x:
            j=x.bit_length()-1
            if j not in piv:
                piv[j]=x
                return True
            x^=piv[j]
        return False
    for k in range(1,1<<(n*len(D))):
        e=-sum(d*((k>>(j*n))&M) for j,d in enumerate(D)) % M
        if e>max(rL,rR):
            continue
        U=1<<k
        V=sum(1<<j for j in subs(k))
        if e==0:  # also require equality at t=0
            add(U^V)
        else:
            if e<=rL: add(U)
            if e<=rR: add(V)
    return not add(1)


def arc_tests():
    for n,D,top in [(4,(1,),14),(5,(1,),30),(4,(1,3),8),(5,(1,3),8)]:
        count=Counter()
        mincap=None
        for l,r in product(range(top+1),repeat=2):
            M=(1<<n)-1
            guard=all(max(D)*(a+1+sum(D))+b>=M for a,b in ((l,r),(r,l)))
            ok=normalized(n,D,l,r)
            assert guard or not ok
            if ok:
                mincap=max(l,r) if mincap is None else min(mincap,max(l,r))
            count[guard,ok]+=1
        print('arc n,D, bound allows/system solves, min observed cap',
              n,D,sorted(count.items()),mincap)


if __name__=='__main__':
    design_tests()
    arc_tests()
    pgl()
